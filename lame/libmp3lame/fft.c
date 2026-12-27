/*
 *  The FFT of the psychoacoustic model
 *
 *  Copyright (c) 2026 SANS Incorporated
 *  Copyright (c) 2026 The LAME project
 *
 *  Based on the transform contributed by SANS Incorporated.
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */

/* $Id$ */

/**
 * \file
 * \internal
 * \brief The windowed FFTs of the psychoacoustic model.
 *
 * The n real samples are transformed as n / 2 complex values: the even samples
 * are the real parts, the odd ones the imaginary parts. The transform
 * decimates in time. Its first pass loads the samples in bit-reversed order
 * and does 8 points at once. Each later pass does the work of two radix-2
 * passes. The last step separates the spectra of the even and the odd samples
 * and joins them to the spectrum of the input.
 *
 * With X[k] the DFT of the windowed samples, output line k is
 * Re(X[k]) - Im(X[k]), for k from 0 to n - 1. For k from 1 to n / 2 - 1, the
 * squares of lines k and n - k add up to 2 |X[k]|^2.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "fft.h"

#include "vector/lame_intrin.h"

#ifdef HAVE_C11_ATOMICS
# include <stdatomic.h>
#endif

/**
 * \internal
 * \brief The tables of the FFTs, shared by all encoders.
 *
 * init_fft() fills them without a lock, so two threads can fill them at the
 * same time, also while an encoder uses them. This is a known and accepted
 * race: the values are the same every time, and each element is written once,
 * with its final value. A thread reads the same value before and after the
 * write of another one.
 */
static FftConst_t fft_tables;

#ifdef HAVE_C11_ATOMICS
/**
 * \internal
 * \brief Not 0 when #fft_tables is complete.
 *
 * It is stored with release and loaded with acquire order, so a thread that
 * reads it as set also sees the complete tables. A build without C11 atomics
 * fills the tables for every encoder.
 */
static atomic_int fft_tables_ready;
#endif


/**
 * \internal
 * \brief The first pass: the 8 point transform of one group of samples.
 * \param s     the first sample of the group.
 * \param w     the window at that sample.
 * \param step  the distance between two pairs of samples of the group.
 * \param re    receives the real parts of 8 lines.
 * \param im    receives the imaginary parts.
 */
static inline void
fft_load8(sample_t const *s, FLOAT const *w, int step, FLOAT *LAME_RESTRICT re,
          FLOAT *LAME_RESTRICT im)
{
    FLOAT const c = (FLOAT) (SQRT2 * 0.5);
    FLOAT sr[4], si[4], dr[4], di[4];
    FLOAT pr, pi, qr, qi, tr, ti, ur, ui;
    int i;

    for (i = 0; i < 4; i++) {
        int const a = i * step;
        int const b = a + 4 * step;
        FLOAT const ar = s[a] * w[a], ai = s[a + 1] * w[a + 1];
        FLOAT const br = s[b] * w[b], bi = s[b + 1] * w[b + 1];

        sr[i] = ar + br;
        si[i] = ai + bi;
        dr[i] = ar - br;
        di[i] = ai - bi;
    }

    /* the even lines */
    pr = sr[0] + sr[2];
    pi = si[0] + si[2];
    qr = sr[1] + sr[3];
    qi = si[1] + si[3];
    re[0] = pr + qr;
    im[0] = pi + qi;
    re[4] = pr - qr;
    im[4] = pi - qi;
    pr = sr[0] - sr[2];
    pi = si[0] - si[2];
    qr = sr[1] - sr[3];
    qi = si[1] - si[3];
    re[2] = pr + qi;
    im[2] = pi - qr;
    re[6] = pr - qi;
    im[6] = pi + qr;

    /* the odd lines */
    qr = c * (dr[1] + di[1]);
    qi = c * (di[1] - dr[1]);
    tr = c * (di[3] - dr[3]);
    ti = c * (dr[3] + di[3]);
    ur = qr + tr;
    ui = qi - ti;
    qr -= tr;
    qi += ti;
    pr = dr[0] + di[2];
    pi = di[0] - dr[2];
    re[1] = pr + ur;
    im[1] = pi + ui;
    re[5] = pr - ur;
    im[5] = pi - ui;
    pr = dr[0] - di[2];
    pi = di[0] + dr[2];
    re[3] = pr + qi;
    im[3] = pi - qr;
    re[7] = pr - qi;
    im[7] = pi + qr;
}


/**
 * \internal
 * \brief One pass that joins each four transforms of h points to one of 4 h.
 * \param re  the real parts of all lines.
 * \param im  the imaginary parts.
 * \param m   the number of lines.
 * \param h   the length of the transforms that the pass joins.
 * \param tw  the roots of unity of the pass, see FftConst_t.
 */
static inline void
fft_pass(FLOAT *re, FLOAT *im, int m, int h, FLOAT const *LAME_RESTRICT tw)
{
    FLOAT const *LAME_RESTRICT w1r = tw, *LAME_RESTRICT w1i = tw + h;
    FLOAT const *LAME_RESTRICT w2r = tw + 2 * h, *LAME_RESTRICT w2i = tw + 3 * h;
    FLOAT const *LAME_RESTRICT w3r = tw + 4 * h, *LAME_RESTRICT w3i = tw + 5 * h;
    int i, j;

    for (i = 0; i < m; i += 4 * h) {
        /* in bit-reversed order, the transform at 2 h belongs to w^1 and the
           one at h to w^2 */
        FLOAT *LAME_RESTRICT ar = re + i, *LAME_RESTRICT ai = im + i;
        FLOAT *LAME_RESTRICT br = ar + h, *LAME_RESTRICT bi = ai + h;
        FLOAT *LAME_RESTRICT cr = br + h, *LAME_RESTRICT ci = bi + h;
        FLOAT *LAME_RESTRICT dr = cr + h, *LAME_RESTRICT di = ci + h;

        for (j = 0; j < h; j++) {
            FLOAT const xr = br[j] * w2r[j] - bi[j] * w2i[j];
            FLOAT const xi = br[j] * w2i[j] + bi[j] * w2r[j];
            FLOAT const yr = cr[j] * w1r[j] - ci[j] * w1i[j];
            FLOAT const yi = cr[j] * w1i[j] + ci[j] * w1r[j];
            FLOAT const zr = dr[j] * w3r[j] - di[j] * w3i[j];
            FLOAT const zi = dr[j] * w3i[j] + di[j] * w3r[j];
            FLOAT const p0r = ar[j] + xr, p0i = ai[j] + xi;
            FLOAT const p1r = ar[j] - xr, p1i = ai[j] - xi;
            FLOAT const q0r = yr + zr, q0i = yi + zi;
            FLOAT const q1r = yr - zr, q1i = yi - zi;

            ar[j] = p0r + q0r;
            ai[j] = p0i + q0i;
            br[j] = p1r + q1i;
            bi[j] = p1i - q1r;
            cr[j] = p0r - q0r;
            ci[j] = p0i - q0i;
            dr[j] = p1r - q1i;
            di[j] = p1i + q1r;
        }
    }
}


/**
 * \internal
 * \brief The windowed FFT of n real samples.
 * \param cst  the tables, for the roots of the passes.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length.
 * \param w    the window.
 * \param rev  the bit-reversed group numbers.
 * \param wr   the real parts of the roots of the last step.
 * \param wi   the imaginary parts.
 */
static inline void
fft_block(FftConst_t const *cst, sample_t const *s, FLOAT *x, int n, FLOAT const *w,
          unsigned char const *rev, FLOAT const *wr, FLOAT const *wi)
{
    int const m = n / 2;
    int const q = n / 4;
    FLOAT re[BLKSIZE / 2], im[BLKSIZE / 2];
    int k;

    for (k = 0; k < m / 8; k++) {
        fft_load8(s + 2 * rev[k], w + 2 * rev[k], q / 2, re + 8 * k, im + 8 * k);
    }
    fft_pass(re, im, m, 8, cst->pass8);
    fft_pass(re, im, m, 32, cst->pass32);
    if (n == BLKSIZE) {
        fft_pass(re, im, m, 128, cst->pass128);
    }

    x[0] = re[0] + im[0];
    x[m] = re[0] - im[0];
    x[q] = re[q] + im[q];
    x[m + q] = re[q] - im[q];
    for (k = 1; k < q; k++) {
        /* e: the even samples, o: the odd ones, v: o times the root */
        FLOAT const er = 0.5f * (re[k] + re[m - k]), ei = 0.5f * (im[k] - im[m - k]);
        FLOAT const or = 0.5f * (im[k] + im[m - k]), oi = 0.5f * (re[m - k] - re[k]);
        FLOAT const vr = or * wr[k] - oi * wi[k], vi = or * wi[k] + oi * wr[k];
        FLOAT const pr = er + vr, pi = ei + vi;
        FLOAT const qr = er - vr, qi = vi - ei;

        x[k] = pr - pi;
        x[n - k] = pr + pi;
        x[m - k] = qr - qi;
        x[m + k] = qr + qi;
    }
}


/**
 * \internal
 * \brief The windowed FFT of a long or a short block.
 * \param cst  the tables.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length, #BLKSIZE or #BLKSIZE_s.
 */
static void
fft_real_c(FftConst_t const *cst, sample_t const *s, FLOAT *x, int n)
{
    if (n == BLKSIZE) {
        fft_block(cst, s, x, BLKSIZE, cst->window, cst->rev, cst->split[0], cst->split[1]);
    } else {
        fft_block(cst, s, x, BLKSIZE_s, cst->window_s, cst->rev_s, cst->split_s[0],
                  cst->split_s[1]);
    }
}


/**
 * \internal
 * \brief The FFTs of the three short blocks of a granule.
 * \param gfc     the encoder.
 * \param x_real  receives the output lines of each block.
 * \param chn     the channel.
 * \param buffer  the samples of both channels.
 */
void
fft_short(lame_internal_flags const *const gfc,
          FLOAT x_real[3][BLKSIZE_s], int chn, const sample_t *const buffer[2])
{
    int b;

    for (b = 0; b < 3; b++) {
        gfc->fft_real(&fft_tables, buffer[chn] + (SAMPLES_PER_GRANULE / 3) * (b + 1), x_real[b],
                      BLKSIZE_s);
    }
}


/**
 * \internal
 * \brief The FFT of a long block.
 * \param gfc     the encoder.
 * \param x       receives the output lines.
 * \param chn     the channel.
 * \param buffer  the samples of both channels.
 */
void
fft_long(lame_internal_flags const *const gfc,
         FLOAT x[BLKSIZE], int chn, const sample_t *const buffer[2])
{
    gfc->fft_real(&fft_tables, buffer[chn], x, BLKSIZE);
}


/**
 * \internal
 * \brief Fill a table with powers of a root of unity.
 * \param re    receives cos(2 pi step i / n) for i from 0 to len - 1.
 * \param im    receives -sin(2 pi step i / n).
 * \param len   the number of entries.
 * \param step  the step from one entry to the next.
 * \param n     the order of the root.
 */
static void
fft_init_roots(FLOAT *re, FLOAT *im, int len, int step, int n)
{
    int i;

    for (i = 0; i < len; i++) {
        re[i] = (FLOAT) cos(2 * PI * step * i / n);
        im[i] = (FLOAT) -sin(2 * PI * step * i / n);
    }
}


/**
 * \internal
 * \brief Fill the roots of unity of one fft_pass().
 * \param tw  receives them, 6 h values.
 * \param h   the length of the transforms that the pass joins.
 */
static void
fft_init_pass(FLOAT *tw, int h)
{
    int p;

    for (p = 1; p < 4; p++, tw += 2 * h) {
        fft_init_roots(tw, tw + h, h, p, 4 * h);
    }
}


/**
 * \internal
 * \brief Fill a table with the numbers from 0 to len - 1, their bits reversed.
 * \param rev  receives them.
 * \param len  the number of entries, a power of two.
 */
static void
fft_init_rev(unsigned char *rev, int len)
{
    int i, bit;

    for (i = 0; i < len; i++) {
        int r = 0;

        for (bit = 1; bit < len; bit <<= 1) {
            r = 2 * r + ((i & bit) != 0);
        }
        rev[i] = (unsigned char) r;
    }
}


/**
 * \internal
 * \brief Fill #fft_tables.
 */
static void
fft_init_tables(void)
{
    FftConst_t *const cst = &fft_tables;
    int i;

    for (i = 0; i < BLKSIZE; i++) {
        cst->window[i] = (FLOAT) (0.42 - 0.5 * cos(2 * PI * (i + .5) / BLKSIZE)
                                  + 0.08 * cos(4 * PI * (i + .5) / BLKSIZE));
    }
    for (i = 0; i < BLKSIZE_s; i++) {
        cst->window_s[i] = (FLOAT) (0.5 * (1.0 - cos(2.0 * PI * (i + 0.5) / BLKSIZE_s)));
    }
    fft_init_pass(cst->pass8, 8);
    fft_init_pass(cst->pass32, 32);
    fft_init_pass(cst->pass128, 128);
    fft_init_roots(cst->split[0], cst->split[1], BLKSIZE / 4 + 1, 1, BLKSIZE);
    fft_init_roots(cst->split_s[0], cst->split_s[1], BLKSIZE_s / 4 + 1, 1, BLKSIZE_s);
    fft_init_rev(cst->rev, BLKSIZE / 16);
    fft_init_rev(cst->rev_s, BLKSIZE_s / 16);
}


/**
 * \internal
 * \brief Fill the tables if needed, and select the implementation.
 * \param gfc  the encoder.
 */
void
init_fft(lame_internal_flags * const gfc)
{
#ifdef HAVE_C11_ATOMICS
    if (!atomic_load_explicit(&fft_tables_ready, memory_order_acquire)) {
        fft_init_tables();
        atomic_store_explicit(&fft_tables_ready, 1, memory_order_release);
    }
#else
    fft_init_tables();
#endif

    gfc->fft_real = fft_real_c;
#if defined( HAVE_SSE2_INTRINSICS )
    if (vector_implementation(gfc) >= VECTOR_IMPL_SSE2) {
        gfc->fft_real = fft_real_sse2;
    }
#endif
#if defined( HAVE_AVX2_INTRINSICS )
    if (vector_implementation(gfc) >= VECTOR_IMPL_AVX2) {
        gfc->fft_real = fft_real_avx2;
    }
#endif
}

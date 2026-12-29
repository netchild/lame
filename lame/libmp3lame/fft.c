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
 * decimates in time. Its first pass does 8 points at once and stores the
 * lines in bit-reversed order. Each later pass does the work of two radix-2
 * passes. The last step separates the spectra of the even and the odd samples
 * and joins them to the spectrum of the input. fft_kernel.h holds the
 * transform for the C form and for the vector forms.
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
#include "shared_tables.h"

#include "vector/lame_intrin.h"

/**
 * \internal
 * \brief The tables of the FFTs, shared by all encoders, see shared_tables.h.
 */
static FftConst_t fft_tables;

/** \internal \brief The flag of #fft_tables. */
static shared_tables_flag_t fft_tables_flag;


/* the operations of fft_kernel.h for the C form: a vector is one float */
#define FFT_FUNCTION
#define FFT_LANES 1
#define V_ADD(a, b) ((a) + (b))
#define V_SUB(a, b) ((a) - (b))
#define V_MUL(a, b) ((a) * (b))
#define V_SET1(a) (a)
#define V_LOAD(p) (*(p))
#define V_LOADU(p) (*(p))
#define V_STORE(p, a) (*(p) = (a))
#define V_STOREU(p, a) (*(p) = (a))
#define V_REVERSE(a) (a)
#define V_EVEN(a, b) (a)
#define V_ODD(a, b) (b)

typedef FLOAT fft_vec;

/** \internal \brief Stores the 8 lines of the group that x holds. */
#define fft_scatter(re, im, x, rev)                                                                \
    do {                                                                                           \
        int line;                                                                                  \
        for (line = 0; line < 8; line++) {                                                         \
            (re)[8 * (rev)[0] + line] = (x)[line].r;                                               \
            (im)[8 * (rev)[0] + line] = (x)[line].i;                                               \
        }                                                                                          \
    } while (0)

#include "vector/fft_kernel.h"

/**
 * \internal
 * \brief The C form of the FFT, see fft_real_block().
 * \param cst  the tables.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length, #BLKSIZE or #BLKSIZE_s.
 */
static void
fft_real_c(FftConst_t const *cst, sample_t const *s, FLOAT *x, int n)
{
    fft_real_block(cst, s, x, n);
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
 * \brief Fill the roots of unity of one fft_pass_v().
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
    if (!shared_tables_ready(&fft_tables_flag)) {
        fft_init_tables();
        shared_tables_set_ready(&fft_tables_flag);
    }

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

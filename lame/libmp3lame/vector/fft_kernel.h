/*
 *  The FFT of the psychoacoustic model, C and vector form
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

/**
 * \file
 * \internal
 * \brief The FFT that fft.c describes, on vectors of \c FFT_LANES floats.
 *
 * Each vector holds neighboring lines, in the first pass neighboring groups of
 * samples. The C form in fft.c has vectors of one float.
 *
 * The file that includes this one defines the vector type and its operations
 * first:
 * - \c FFT_FUNCTION: the target of the functions;
 * - \c FFT_LANES: the number of floats in a vector, 1, 4 or 8;
 * - fft_vec: the vector type;
 * - V_ADD, V_SUB, V_MUL, V_SET1, V_LOAD (aligned), V_LOADU, V_STORE (aligned),
 *   V_STOREU: the usual operations;
 * - V_REVERSE(a): the lanes in reverse order;
 * - V_EVEN(a, b) and V_ODD(a, b): the even and the odd elements of two vectors
 *   that hold neighboring samples, in any order of the lanes;
 * - fft_scatter(): stores the first pass, and undoes that order.
 */

#ifndef LAME_FFT_KERNEL_H
#define LAME_FFT_KERNEL_H

/** \internal \brief A vector of complex values. */
typedef struct {
    fft_vec r, i;
} fft_cvec;

/** \internal \brief The real or the imaginary parts of all lines. */
typedef union {
    fft_vec v[BLKSIZE / 2 / FFT_LANES];
    FLOAT f[BLKSIZE / 2];
} fft_lines;

/** \internal \brief x = a + b, for complex vectors. */
#define C_ADD(x, a, b) ((x).r = V_ADD((a).r, (b).r), (x).i = V_ADD((a).i, (b).i))
/** \internal \brief x = a - b, for complex vectors. */
#define C_SUB(x, a, b) ((x).r = V_SUB((a).r, (b).r), (x).i = V_SUB((a).i, (b).i))
/** \internal \brief x = a - j b, for complex vectors. */
#define C_SUB_J(x, a, b) ((x).r = V_ADD((a).r, (b).i), (x).i = V_SUB((a).i, (b).r))
/** \internal \brief x = a + j b, for complex vectors. */
#define C_ADD_J(x, a, b) ((x).r = V_SUB((a).r, (b).i), (x).i = V_ADD((a).i, (b).r))
/** \internal \brief x = a * (wr + j wi), for complex vectors. */
#define C_MUL(x, a, wr, wi)                                                                        \
    ((x).r = V_SUB(V_MUL((a).r, wr), V_MUL((a).i, wi)),                                            \
     (x).i = V_ADD(V_MUL((a).r, wi), V_MUL((a).i, wr)))


/**
 * \internal
 * \brief The first pass: the 8 point transforms of \c FFT_LANES groups of samples.
 * \param s     the first sample of the first group.
 * \param w     the window at that sample.
 * \param step  the distance between two pairs of samples of a group.
 * \param x     receives lines 0 to 7, one group per lane.
 */
static inline FFT_FUNCTION void
fft_load8_v(sample_t const *s, FLOAT const *w, int step, fft_cvec x[8])
{
    fft_vec const c = V_SET1((FLOAT) (SQRT2 * 0.5));
    fft_cvec a, b, sum[4], dif[4], p, q, t, u, v;
    int i;

    for (i = 0; i < 4; i++, s += step, w += step) {
        fft_vec lo = V_MUL(V_LOADU(s), V_LOADU(w));
        fft_vec hi = V_MUL(V_LOADU(s + FFT_LANES), V_LOADU(w + FFT_LANES));

        a.r = V_EVEN(lo, hi);
        a.i = V_ODD(lo, hi);
        lo = V_MUL(V_LOADU(s + 4 * step), V_LOADU(w + 4 * step));
        hi = V_MUL(V_LOADU(s + 4 * step + FFT_LANES), V_LOADU(w + 4 * step + FFT_LANES));
        b.r = V_EVEN(lo, hi);
        b.i = V_ODD(lo, hi);
        C_ADD(sum[i], a, b);
        C_SUB(dif[i], a, b);
    }

    /* the even lines */
    C_ADD(p, sum[0], sum[2]);
    C_ADD(q, sum[1], sum[3]);
    C_ADD(x[0], p, q);
    C_SUB(x[4], p, q);
    C_SUB(p, sum[0], sum[2]);
    C_SUB(q, sum[1], sum[3]);
    C_SUB_J(x[2], p, q);
    C_ADD_J(x[6], p, q);

    /* the odd lines */
    q.r = V_MUL(c, V_ADD(dif[1].r, dif[1].i));
    q.i = V_MUL(c, V_SUB(dif[1].i, dif[1].r));
    t.r = V_MUL(c, V_SUB(dif[3].i, dif[3].r));
    t.i = V_MUL(c, V_ADD(dif[3].r, dif[3].i));
    u.r = V_ADD(q.r, t.r);
    u.i = V_SUB(q.i, t.i);
    v.r = V_SUB(q.r, t.r);
    v.i = V_ADD(q.i, t.i);
    C_SUB_J(p, dif[0], dif[2]);
    C_ADD(x[1], p, u);
    C_SUB(x[5], p, u);
    C_ADD_J(p, dif[0], dif[2]);
    C_SUB_J(x[3], p, v);
    C_ADD_J(x[7], p, v);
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
static inline FFT_FUNCTION void
fft_pass_v(FLOAT *re, FLOAT *im, int m, int h, FLOAT const *tw)
{
    int i, j;

    /* in bit-reversed order, the transform at 2 h belongs to w^1 and the one
       at h to w^2 */
    for (i = 0; i < m; i += 4 * h) {
        for (j = 0; j < h; j += FFT_LANES) {
            FLOAT *const r = re + i + j;
            FLOAT *const s = im + i + j;
            FLOAT const *const w = tw + j;
            fft_cvec a, b, c, d, x, y, z, p, q;

            a.r = V_LOAD(r);
            a.i = V_LOAD(s);
            b.r = V_LOAD(r + h);
            b.i = V_LOAD(s + h);
            c.r = V_LOAD(r + 2 * h);
            c.i = V_LOAD(s + 2 * h);
            d.r = V_LOAD(r + 3 * h);
            d.i = V_LOAD(s + 3 * h);
            C_MUL(x, b, V_LOADU(w + 2 * h), V_LOADU(w + 3 * h));
            C_MUL(y, c, V_LOADU(w), V_LOADU(w + h));
            C_MUL(z, d, V_LOADU(w + 4 * h), V_LOADU(w + 5 * h));

            C_ADD(p, a, x);
            C_ADD(q, y, z);
            C_SUB(x, a, x);
            C_SUB(y, y, z);
            C_ADD(a, p, q);
            C_SUB(c, p, q);
            C_SUB_J(b, x, y);
            C_ADD_J(d, x, y);
            V_STORE(r, a.r);
            V_STORE(s, a.i);
            V_STORE(r + h, b.r);
            V_STORE(s + h, b.i);
            V_STORE(r + 2 * h, c.r);
            V_STORE(s + 2 * h, c.i);
            V_STORE(r + 3 * h, d.r);
            V_STORE(s + 3 * h, d.i);
        }
    }
}


/**
 * \internal
 * \brief The windowed FFT of n real samples.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length.
 * \param w    the window.
 * \param rev  the bit-reversed group numbers.
 * \param wr   the real parts of the roots of the last step.
 * \param wi   the imaginary parts.
 * \param cst  the tables, for the roots of the passes.
 */
static inline FFT_FUNCTION void
fft_real_v(sample_t const *s, FLOAT *x, int n, FLOAT const *w, unsigned char const *rev,
           FLOAT const *wr, FLOAT const *wi, FftConst_t const *cst)
{
    fft_vec const half = V_SET1(0.5f);
    int const m = n / 2;
    int const q = n / 4;
    fft_lines re_lines, im_lines;
    FLOAT *const re = re_lines.f;
    FLOAT *const im = im_lines.f;
    int k = 0;

    do {
        fft_cvec g[8];

        fft_load8_v(s + 2 * k, w + 2 * k, q / 2, g);
        fft_scatter(re, im, g, rev + k);
        k += FFT_LANES;
    } while (k < m / 8);
    fft_pass_v(re, im, m, 8, cst->pass8);
    fft_pass_v(re, im, m, 32, cst->pass32);
    if (n == BLKSIZE) {
        fft_pass_v(re, im, m, 128, cst->pass128);
    }

    x[0] = re[0] + im[0];
    x[m] = re[0] - im[0];
    /* the last vector ends at line q, which is stored again below */
    for (k = 1; k < q; k += FFT_LANES) {
        int const l = m - k - FFT_LANES + 1;
        fft_vec const ar = V_LOADU(re + k), ai = V_LOADU(im + k);
        fft_vec br = V_LOADU(re + l), bi = V_LOADU(im + l);
        fft_vec er, ei, sum;
        fft_cvec o, v, a, b;

        br = V_REVERSE(br);
        bi = V_REVERSE(bi);
        er = V_MUL(half, V_ADD(ar, br));
        ei = V_MUL(half, V_SUB(ai, bi));
        o.r = V_MUL(half, V_ADD(ai, bi));
        o.i = V_MUL(half, V_SUB(br, ar));
        C_MUL(v, o, V_LOADU(wr + k), V_LOADU(wi + k));
        a.r = V_ADD(er, v.r);
        a.i = V_ADD(ei, v.i);
        b.r = V_SUB(er, v.r);
        b.i = V_SUB(v.i, ei);

        V_STOREU(x + k, V_SUB(a.r, a.i));
        V_STOREU(x + m + k, V_ADD(b.r, b.i));
        sum = V_ADD(a.r, a.i);
        V_STOREU(x + m + l, V_REVERSE(sum));
        sum = V_SUB(b.r, b.i);
        V_STOREU(x + l, V_REVERSE(sum));
    }
    x[q] = re[q] + im[q];
    x[m + q] = re[q] - im[q];
}


/**
 * \internal
 * \brief The windowed FFT of a long or a short block.
 * \param cst  the tables.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length, #BLKSIZE or #BLKSIZE_s.
 */
static inline FFT_FUNCTION void
fft_real_block(FftConst_t const *cst, sample_t const *s, FLOAT *x, int n)
{
    if (n == BLKSIZE) {
        fft_real_v(s, x, BLKSIZE, cst->window, cst->rev, cst->split[0], cst->split[1], cst);
    } else {
        fft_real_v(s, x, BLKSIZE_s, cst->window_s, cst->rev_s, cst->split_s[0], cst->split_s[1],
                   cst);
    }
}

#endif /* LAME_FFT_KERNEL_H */

/*
 *  The FFT of the psychoacoustic model, SSE2 intrinsics functions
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
 * \brief The SSE2 form of the FFT (fft_real_sse2()).
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "lame_intrin.h"

#ifdef HAVE_SSE2_INTRINSICS

#include <emmintrin.h>

#define FFT_FUNCTION SSE_FUNCTION
#define FFT_LANES 4
#define V_ADD _mm_add_ps
#define V_SUB _mm_sub_ps
#define V_MUL _mm_mul_ps
#define V_SET1 _mm_set1_ps
#define V_LOAD _mm_load_ps
#define V_LOADU _mm_loadu_ps
#define V_STORE _mm_store_ps
#define V_STOREU _mm_storeu_ps
#define V_REVERSE(a) _mm_shuffle_ps(a, a, _MM_SHUFFLE(0, 1, 2, 3))
#define V_EVEN(a, b) _mm_shuffle_ps(a, b, _MM_SHUFFLE(2, 0, 2, 0))
#define V_ODD(a, b) _mm_shuffle_ps(a, b, _MM_SHUFFLE(3, 1, 3, 1))

typedef __m128 fft_vec;

/**
 * \internal
 * \brief Stores four neighboring lines of the four groups of the first pass.
 * \param f    the parts of all lines, offset by the first of the four lines.
 * \param a    the first line of each group.
 * \param b    the second one.
 * \param c    the third one.
 * \param d    the fourth one.
 * \param rev  the bit-reversed numbers of the groups.
 */
static inline SSE_FUNCTION void
fft_store4x4(FLOAT *f, __m128 const *a, __m128 const *b, __m128 const *c, __m128 const *d,
             unsigned char const *rev)
{
    __m128 r0 = *a, r1 = *b, r2 = *c, r3 = *d;

    _MM_TRANSPOSE4_PS(r0, r1, r2, r3);
    _mm_store_ps(f + 8 * rev[0], r0);
    _mm_store_ps(f + 8 * rev[1], r1);
    _mm_store_ps(f + 8 * rev[2], r2);
    _mm_store_ps(f + 8 * rev[3], r3);
}

/** \internal \brief Stores the 8 lines of the four groups that x holds. */
#define fft_scatter(re, im, x, rev)                                                                \
    do {                                                                                           \
        fft_store4x4(re, &x[0].r, &x[1].r, &x[2].r, &x[3].r, rev);                                 \
        fft_store4x4(re + 4, &x[4].r, &x[5].r, &x[6].r, &x[7].r, rev);                             \
        fft_store4x4(im, &x[0].i, &x[1].i, &x[2].i, &x[3].i, rev);                                 \
        fft_store4x4(im + 4, &x[4].i, &x[5].i, &x[6].i, &x[7].i, rev);                             \
    } while (0)

#include "fft_kernel.h"

/**
 * \internal
 * \brief The windowed FFT of n real samples, with SSE2.
 * \param cst  the tables.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length, #BLKSIZE or #BLKSIZE_s.
 */
SSE_FUNCTION void
fft_real_sse2(FftConst_t const *cst, sample_t const *s, FLOAT *x, int n)
{
    fft_real_block(cst, s, x, n);
}

#endif /* HAVE_SSE2_INTRINSICS */

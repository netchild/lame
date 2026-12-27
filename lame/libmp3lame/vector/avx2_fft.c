/*
 *  The FFT of the psychoacoustic model, AVX2 intrinsics functions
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
 * \brief The AVX2 form of the FFT (fft_real_avx2()).
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "lame_intrin.h"

#ifdef HAVE_AVX2_INTRINSICS

#include <immintrin.h>

#define FFT_FUNCTION AVX2_FUNCTION
#define FFT_LANES 8
#define V_ADD _mm256_add_ps
#define V_SUB _mm256_sub_ps
#define V_MUL _mm256_mul_ps
#define V_SET1 _mm256_set1_ps
#define V_LOAD _mm256_load_ps
#define V_LOADU _mm256_loadu_ps
#define V_STORE _mm256_store_ps
#define V_STOREU _mm256_storeu_ps
#define V_REVERSE(a) _mm256_permutevar8x32_ps(a, _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0))
/* These work within the 128-bit halves: the lanes hold the groups 0, 1, 4, 5,
 * 2, 3, 6, 7. */
#define V_EVEN(a, b) _mm256_shuffle_ps(a, b, _MM_SHUFFLE(2, 0, 2, 0))
#define V_ODD(a, b) _mm256_shuffle_ps(a, b, _MM_SHUFFLE(3, 1, 3, 1))

typedef __m256 fft_vec;

/**
 * \internal
 * \brief Stores the 8 lines of the 8 groups of the first pass.
 * \param f    the real or the imaginary parts of all lines.
 * \param x    line 0 of each group; line i is at x[2 i].
 * \param rev  the bit-reversed numbers of the groups.
 */
static inline AVX2_FUNCTION void
fft_store8x8(FLOAT *f, __m256 const *x, unsigned char const *rev)
{
    __m256 const a0 = _mm256_unpacklo_ps(x[0], x[2]), a1 = _mm256_unpackhi_ps(x[0], x[2]);
    __m256 const a2 = _mm256_unpacklo_ps(x[4], x[6]), a3 = _mm256_unpackhi_ps(x[4], x[6]);
    __m256 const a4 = _mm256_unpacklo_ps(x[8], x[10]), a5 = _mm256_unpackhi_ps(x[8], x[10]);
    __m256 const a6 = _mm256_unpacklo_ps(x[12], x[14]), a7 = _mm256_unpackhi_ps(x[12], x[14]);
    /* lines 0 to 3 of the lanes 0 and 4, 1 and 5, 2 and 6, 3 and 7 */
    __m256 const b0 = _mm256_shuffle_ps(a0, a2, _MM_SHUFFLE(1, 0, 1, 0));
    __m256 const b1 = _mm256_shuffle_ps(a0, a2, _MM_SHUFFLE(3, 2, 3, 2));
    __m256 const b2 = _mm256_shuffle_ps(a1, a3, _MM_SHUFFLE(1, 0, 1, 0));
    __m256 const b3 = _mm256_shuffle_ps(a1, a3, _MM_SHUFFLE(3, 2, 3, 2));
    /* lines 4 to 7 */
    __m256 const b4 = _mm256_shuffle_ps(a4, a6, _MM_SHUFFLE(1, 0, 1, 0));
    __m256 const b5 = _mm256_shuffle_ps(a4, a6, _MM_SHUFFLE(3, 2, 3, 2));
    __m256 const b6 = _mm256_shuffle_ps(a5, a7, _MM_SHUFFLE(1, 0, 1, 0));
    __m256 const b7 = _mm256_shuffle_ps(a5, a7, _MM_SHUFFLE(3, 2, 3, 2));

    _mm256_store_ps(f + 8 * rev[0], _mm256_permute2f128_ps(b0, b4, 0x20));
    _mm256_store_ps(f + 8 * rev[1], _mm256_permute2f128_ps(b1, b5, 0x20));
    _mm256_store_ps(f + 8 * rev[4], _mm256_permute2f128_ps(b2, b6, 0x20));
    _mm256_store_ps(f + 8 * rev[5], _mm256_permute2f128_ps(b3, b7, 0x20));
    _mm256_store_ps(f + 8 * rev[2], _mm256_permute2f128_ps(b0, b4, 0x31));
    _mm256_store_ps(f + 8 * rev[3], _mm256_permute2f128_ps(b1, b5, 0x31));
    _mm256_store_ps(f + 8 * rev[6], _mm256_permute2f128_ps(b2, b6, 0x31));
    _mm256_store_ps(f + 8 * rev[7], _mm256_permute2f128_ps(b3, b7, 0x31));
}

/** \internal \brief Stores the 8 lines of the 8 groups that x holds. */
#define fft_scatter(re, im, x, rev)                                                                \
    do {                                                                                           \
        fft_store8x8(re, &x[0].r, rev);                                                            \
        fft_store8x8(im, &x[0].i, rev);                                                            \
    } while (0)

#include "fft_kernel.h"

/**
 * \internal
 * \brief The windowed FFT of n real samples, with AVX2.
 * \param cst  the tables.
 * \param s    the samples.
 * \param x    receives the n output lines.
 * \param n    the length, #BLKSIZE or #BLKSIZE_s.
 */
AVX2_FUNCTION void
fft_real_avx2(FftConst_t const *cst, sample_t const *s, FLOAT *x, int n)
{
    fft_real_block(cst, s, x, n);
}

#endif /* HAVE_AVX2_INTRINSICS */

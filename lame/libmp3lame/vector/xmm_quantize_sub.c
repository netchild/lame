/*
 * MP3 quantization, intrinsics functions
 *
 *      Copyright (c) 2005-2006 Gabriel Bouvigne
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Library General Public
 * License as published by the Free Software Foundation; either
 * version 2 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.     See the GNU
 * Library General Public License for more details.
 *
 * You should have received a copy of the GNU Library General Public
 * License along with this library; if not, write to the
 * Free Software Foundation, Inc., 59 Temple Place - Suite 330,
 * Boston, MA 02111-1307, USA.
 */

/**
 * \file
 * \internal
 * \brief The SSE2 form of init_xrpow_core().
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

#include <xmmintrin.h>

typedef union {
    int32_t _i_32[4]; /* unions are initialized by its first member */
    float   _float[4];
    __m128  _m128;
} vecfloat_union;



/* Coefficients below 2^-80 are set to zero before the roots: from 2^-84 down,
   x * sqrt(x) is a denormal, and a square root evaluated from a reciprocal
   estimate, as a compiler may do under -ffast-math, makes a NaN of a denormal;
   the margin keeps the estimate's error away from that edge. They quantize to
   zero at every step size. */
#define XRPOW_SMALLEST_ROOTED 8.271806125530277e-25f

/**
 * \internal
 * \brief The xrpow values of four coefficients: |xr|^(3/4), and 0 for a
 *        coefficient below #XRPOW_SMALLEST_ROOTED.
 * \param x          the four coefficients.
 * \param fabs_mask  the mask that clears the sign bit.
 * \param smallest   #XRPOW_SMALLEST_ROOTED in every lane.
 * \param sum        adds |xr| of each lane.
 * \param max        keeps the largest xrpow value of each lane.
 * \return the four xrpow values.
 */
static inline SSE_FUNCTION __m128
xrpow_block(__m128 x, __m128 fabs_mask, __m128 smallest, __m128 * sum, __m128 * max)
{
    x = _mm_and_ps(x, fabs_mask);
    *sum = _mm_add_ps(*sum, x);
    x = _mm_and_ps(x, _mm_cmpge_ps(x, smallest));
    x = _mm_sqrt_ps(_mm_mul_ps(x, _mm_sqrt_ps(x)));
    *max = _mm_max_ps(*max, x);
    return x;
}

SSE_FUNCTION void
init_xrpow_core_sse(gr_info * const cod_info, FLOAT xrpow[SAMPLES_PER_GRANULE], int max_nz, FLOAT * sum)
{
    int     i;
    float   tmp_max = 0;
    float   tmp_sum = 0;
    int     upper = max_nz + 1;
    int     upper4 = (upper / 4) * 4;
    int     rest = upper-upper4;

    const vecfloat_union fabs_mask = {{ 0x7FFFFFFF, 0x7FFFFFFF, 0x7FFFFFFF, 0x7FFFFFFF }};
    const __m128 vec_fabs_mask = _mm_loadu_ps(&fabs_mask._float[0]);
    const __m128 vec_smallest = _mm_set_ps1(XRPOW_SMALLEST_ROOTED);
    vecfloat_union vec_xrpow_max;
    vecfloat_union vec_sum;
    vecfloat_union vec_tmp;

    _mm_prefetch((char const *) cod_info->granule.xr, _MM_HINT_T0);
    _mm_prefetch((char const *) xrpow, _MM_HINT_T0);

    vec_xrpow_max._m128 = _mm_set_ps1(0);
    vec_sum._m128 = _mm_set_ps1(0);

    for (i = 0; i < upper4; i += 4) {
        vec_tmp._m128 = _mm_loadu_ps(&(cod_info->granule.xr[i])); /* load */
        vec_tmp._m128 = xrpow_block(vec_tmp._m128, vec_fabs_mask, vec_smallest,
                                    &vec_sum._m128, &vec_xrpow_max._m128);
        _mm_storeu_ps(&(xrpow[i]), vec_tmp._m128); /* store into xrpow[] */
    }
    vec_tmp._m128 = _mm_set_ps1(0);
    switch (rest) {
        case 3: vec_tmp._float[2] = cod_info->granule.xr[upper4+2]; /* fall through */
        case 2: vec_tmp._float[1] = cod_info->granule.xr[upper4+1]; /* fall through */
        case 1: vec_tmp._float[0] = cod_info->granule.xr[upper4+0];
            vec_tmp._m128 = xrpow_block(vec_tmp._m128, vec_fabs_mask, vec_smallest,
                                        &vec_sum._m128, &vec_xrpow_max._m128);
            switch (rest) {
                case 3: xrpow[upper4+2] = vec_tmp._float[2]; /* fall through */
                case 2: xrpow[upper4+1] = vec_tmp._float[1]; /* fall through */
                case 1: xrpow[upper4+0] = vec_tmp._float[0];
                default:
                    break;
            }
        default:
            break;
    }
    tmp_sum = vec_sum._float[0] + vec_sum._float[1] + vec_sum._float[2] + vec_sum._float[3];
    {
        float ma = vec_xrpow_max._float[0] > vec_xrpow_max._float[1]
                ? vec_xrpow_max._float[0] : vec_xrpow_max._float[1];
        float mb = vec_xrpow_max._float[2] > vec_xrpow_max._float[3]
                ? vec_xrpow_max._float[2] : vec_xrpow_max._float[3];
        tmp_max = ma > mb ? ma : mb;
    }
    cod_info->quant.xrpow_max = tmp_max;
    *sum = tmp_sum;
}

#endif	/* HAVE_SSE2_INTRINSICS */


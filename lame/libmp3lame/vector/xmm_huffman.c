/*
 *  The search for the smallest Huffman coding of a granule, SSE2 form
 *
 *  Copyright (c) 2026 The LAME project
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Library General Public
 *  License as published by the Free Software Foundation; either
 *  version 2 of the License, or (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Library General Public License for more details.
 *
 *  You should have received a copy of the GNU Library General Public
 *  License along with this library; if not, write to the
 *  Free Software Foundation, Inc., 59 Temple Place - Suite 330,
 *  Boston, MA 02111-1307, USA.
 */

/**
 * \file
 * \internal
 * \brief The SSE2 form of the search for the Huffman regions of a granule
 *        (huffman_divide_sse2()).
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "huffman_search.h"
#include "lame_intrin.h"

#ifdef HAVE_SSE2_INTRINSICS

#include <emmintrin.h>

/** \internal \brief The target of the functions in this file. */
#define SEARCH_FUNCTION TARGET("sse2")

/** \internal \brief One value per column of the sums. */
typedef struct {
    __m128i lo, hi;
} search_row;

/**
 * \internal
 * \brief Load a row.
 * \param p  its values, one per column.
 * \return the row.
 */
SEARCH_FUNCTION inline static search_row
row_load(int16_t const *p)
{
    search_row r;

    r.lo = _mm_loadu_si128((__m128i const *) p);
    r.hi = _mm_loadu_si128((__m128i const *) (p + SUM_COLS / 2));
    return r;
}

/**
 * \internal
 * \brief Store a row.
 * \param p  receives the values, one per column.
 * \param a  the row.
 */
SEARCH_FUNCTION inline static void
row_store(int16_t * p, search_row a)
{
    _mm_storeu_si128((__m128i *) p, a.lo);
    _mm_storeu_si128((__m128i *) (p + SUM_COLS / 2), a.hi);
}

/**
 * \internal
 * \brief A row with the same value in every column.
 * \param x  the value.
 * \return the row.
 */
SEARCH_FUNCTION inline static search_row
row_set1(int x)
{
    search_row r;

    r.lo = r.hi = _mm_set1_epi16((short) x);
    return r;
}

/**
 * \internal
 * \brief Add two rows, column by column.
 * \param a  the first row.
 * \param b  the second row.
 * \return a + b.
 */
SEARCH_FUNCTION inline static search_row
row_add(search_row a, search_row b)
{
    a.lo = _mm_add_epi16(a.lo, b.lo);
    a.hi = _mm_add_epi16(a.hi, b.hi);
    return a;
}

/**
 * \internal
 * \brief Add two rows, column by column; a sum stops at 0x7fff.
 * \param a  the first row.
 * \param b  the second row.
 * \return a + b.
 */
SEARCH_FUNCTION inline static search_row
row_add_sat(search_row a, search_row b)
{
    a.lo = _mm_adds_epi16(a.lo, b.lo);
    a.hi = _mm_adds_epi16(a.hi, b.hi);
    return a;
}

/**
 * \internal
 * \brief Subtract two rows, column by column.
 * \param a  the first row.
 * \param b  the second row.
 * \return a - b.
 */
SEARCH_FUNCTION inline static search_row
row_sub(search_row a, search_row b)
{
    a.lo = _mm_sub_epi16(a.lo, b.lo);
    a.hi = _mm_sub_epi16(a.hi, b.hi);
    return a;
}

/**
 * \internal
 * \brief Multiply two rows, column by column.
 * \param a  the first row.
 * \param b  the second row.
 * \return a * b.
 */
SEARCH_FUNCTION inline static search_row
row_mul(search_row a, search_row b)
{
    a.lo = _mm_mullo_epi16(a.lo, b.lo);
    a.hi = _mm_mullo_epi16(a.hi, b.hi);
    return a;
}

/**
 * \internal
 * \brief Combine the bits of two rows.
 * \param a  the first row.
 * \param b  the second row.
 * \return a | b.
 */
SEARCH_FUNCTION inline static search_row
row_or(search_row a, search_row b)
{
    a.lo = _mm_or_si128(a.lo, b.lo);
    a.hi = _mm_or_si128(a.hi, b.hi);
    return a;
}

/**
 * \internal
 * \brief The smaller value of two rows, per column.
 * \param a  the first row.
 * \param b  the second row.
 * \return the smaller values.
 */
SEARCH_FUNCTION inline static search_row
row_min(search_row a, search_row b)
{
    a.lo = _mm_min_epi16(a.lo, b.lo);
    a.hi = _mm_min_epi16(a.hi, b.hi);
    return a;
}

/**
 * \internal
 * \brief The smallest value of a row.
 * \param a  the row.
 * \return the value.
 */
SEARCH_FUNCTION inline static int
row_least(search_row a)
{
    __m128i m = _mm_min_epi16(a.lo, a.hi);

    m = _mm_min_epi16(m, _mm_shuffle_epi32(m, _MM_SHUFFLE(1, 0, 3, 2)));
    m = _mm_min_epi16(m, _mm_shuffle_epi32(m, _MM_SHUFFLE(2, 3, 0, 1)));
    m = _mm_min_epi16(m, _mm_shufflelo_epi16(m, _MM_SHUFFLE(2, 3, 0, 1)));
    return _mm_extract_epi16(m, 0);
}


#include "huffman_search_kernel.h"


/**
 * \internal
 * \brief The SSE2 form of best_huffman_divide().
 * \param rt   the tables of the search.
 * \param gfc  the encoder.
 * \param gi   the granule.
 */
SSE_FUNCTION void
huffman_divide_sse2(region_tables_t const *rt, lame_internal_flags const *gfc, gr_info * gi)
{
    divide_granule(rt, gfc, gi);
}

#endif /* HAVE_SSE2_INTRINSICS */

/*
 *	MP3 Huffman region search
 *
 *	Copyright (c) 1999-2005 Takehiro TOMINAGA
 *	Copyright (c) 2002-2005 Gabriel Bouvigne
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Library General Public
 * License as published by the Free Software Foundation; either
 * version 2 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.	 See the GNU
 * Library General Public License for more details.
 *
 * You should have received a copy of the GNU Library General Public
 * License along with this library; if not, write to the
 * Free Software Foundation, Inc., 59 Temple Place - Suite 330,
 * Boston, MA 02111-1307, USA.
 */

/* $Id$ */

/**
 * \file
 * \internal
 * \brief The search for the Huffman regions: its tables, its C form and the
 *        choice between the C and the SSE2 form.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif


#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "quantize_pvt.h"
#include "huffman_search.h"
#include "shared_tables.h"
#include "tables.h"

#if defined( HAVE_SSE2_INTRINSICS )
#include "vector/lame_intrin.h"
#endif


/**
 * \internal
 * \brief The tables of the region search, shared by all encoders, see
 *        shared_tables.h.
 */
static region_tables_t region_tables;

/** \internal \brief The flag of #region_tables. */
static shared_tables_flag_t region_tables_flag;


/**
 * \internal
 * \brief Whether a table can code a region.
 * \param t    the column.
 * \param max  the largest value of the region.
 * \return 1 if it can, else 0.
 */
static int
can_code(int t, int max)
{
    if (t == SUM_COL_LARGE)
        return 0;
    if (t == SUM_COL_ESC16 || t == SUM_COL_ESC24)
        return 1;
    return max < (int) ht[t].xlen;
}


/**
 * \internal
 * \brief Fill #region_tables.
 */
static void
region_tables_init(void)
{
    region_tables_t *const rt = &region_tables;
    int     x, y, t, c;

    for (x = 0; x <= ESC_VALUE; x++) {
        for (y = 0; y <= ESC_VALUE; y++) {
            int16_t *const len = rt->len[x * (ESC_VALUE + 1) + y];
            uint32_t const esc = largetbl[x * (ESC_VALUE + 1) + y];

            for (t = 0; t < SUM_COLS; t++) {
                int const n = (int) ht[t].xlen;

                if (t == SUM_COL_LARGE)
                    len[t] = (int16_t) ((x == ESC_VALUE) + (y == ESC_VALUE));
                else if (t == SUM_COL_ESC16)
                    len[t] = (int16_t) (esc >> 16);
                else if (t == SUM_COL_ESC24)
                    len[t] = (int16_t) (esc & 0xffffu);
                else
                    len[t] = x < n && y < n ? ht[t].hlen[x * n + y] : 0;
            }
        }
    }
    for (c = 0; c < MAX_CLASSES; c++) {
        int const max = c <= ESC_VALUE ? c : ESC_VALUE + linbits_max[c - ESC_VALUE - 1];
        int     t16 = 16, t24 = 24;

        while ((int) ht[t16].linmax < max - ESC_VALUE)
            t16++;
        while ((int) ht[t24].linmax < max - ESC_VALUE)
            t24++;
        rt->esc16[c] = (unsigned char) (c <= ESC_VALUE ? SUM_COL_ESC16 : t16);
        rt->esc24[c] = (unsigned char) t24;
        for (t = 0; t < SUM_COLS; t++) {
            rt->linbits[c][t] = (int16_t) (t == SUM_COL_ESC16 ? ht[t16].xlen
                                           : t == SUM_COL_ESC24 ? ht[t24].xlen : 0);
            rt->unfit[c][t] = can_code(t, max) ? 0 : TABLE_UNFIT;
        }
    }
}


/** \internal \brief One value per column of the sums. */
typedef struct {
    int16_t at[SUM_COLS];
} search_row;

/**
 * \internal
 * \brief Load a row.
 * \param p  its values, one per column.
 * \return the row.
 */
inline static search_row
row_load(int16_t const *p)
{
    search_row r;

    memcpy(r.at, p, sizeof(r.at));
    return r;
}

/**
 * \internal
 * \brief Store a row.
 * \param p  receives the values, one per column.
 * \param a  the row.
 */
inline static void
row_store(int16_t * p, search_row a)
{
    memcpy(p, a.at, sizeof(a.at));
}

/**
 * \internal
 * \brief A row with the same value in every column.
 * \param x  the value.
 * \return the row.
 */
inline static search_row
row_set1(int x)
{
    search_row r;
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        r.at[t] = (int16_t) x;
    return r;
}

/**
 * \internal
 * \brief Add two rows, column by column.
 * \param a  the first row.
 * \param b  the second row.
 * \return a + b.
 */
inline static search_row
row_add(search_row a, search_row b)
{
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        a.at[t] = (int16_t) (a.at[t] + b.at[t]);
    return a;
}

/**
 * \internal
 * \brief Add two rows, column by column; a sum stops at 0x7fff.
 * \param a  the first row.
 * \param b  the second row.
 * \return a + b.
 */
inline static search_row
row_add_sat(search_row a, search_row b)
{
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        a.at[t] = (int16_t) (Min(a.at[t] + b.at[t], 0x7fff));
    return a;
}

/**
 * \internal
 * \brief Subtract two rows, column by column.
 * \param a  the first row.
 * \param b  the second row.
 * \return a - b.
 */
inline static search_row
row_sub(search_row a, search_row b)
{
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        a.at[t] = (int16_t) (a.at[t] - b.at[t]);
    return a;
}

/**
 * \internal
 * \brief Multiply two rows, column by column.
 * \param a  the first row.
 * \param b  the second row.
 * \return a * b.
 */
inline static search_row
row_mul(search_row a, search_row b)
{
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        a.at[t] = (int16_t) (a.at[t] * b.at[t]);
    return a;
}

/**
 * \internal
 * \brief Combine the bits of two rows.
 * \param a  the first row.
 * \param b  the second row.
 * \return a | b.
 */
inline static search_row
row_or(search_row a, search_row b)
{
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        a.at[t] = (int16_t) (a.at[t] | b.at[t]);
    return a;
}

/**
 * \internal
 * \brief The smaller value of two rows, per column.
 * \param a  the first row.
 * \param b  the second row.
 * \return the smaller values.
 */
inline static search_row
row_min(search_row a, search_row b)
{
    int     t;

    for (t = 0; t < SUM_COLS; t++)
        a.at[t] = (int16_t) (Min(a.at[t], b.at[t]));
    return a;
}

/**
 * \internal
 * \brief The smallest value of a row.
 * \param a  the row.
 * \return the value.
 */
inline static int
row_least(search_row a)
{
    int16_t least = a.at[0];
    int     t;

    for (t = 1; t < SUM_COLS; t++)
        least = Min(least, a.at[t]);
    return least;
}


/** \internal \brief The C form of the search needs no special target. */
#define SEARCH_FUNCTION

#include "huffman_search_kernel.h"


/**
 * \internal
 * \brief The C form of best_huffman_divide().
 * \param gfc  the encoder.
 * \param gi   the granule.
 */
static void
huffman_divide_c(lame_internal_flags const *gfc, gr_info * gi)
{
    divide_granule(&region_tables, gfc, gi);
}


#if defined( HAVE_SSE2_INTRINSICS )
/**
 * \internal
 * \brief The SSE2 form of best_huffman_divide(), with the shared tables.
 * \param gfc  the encoder.
 * \param gi   the granule.
 */
static void
huffman_divide_sse2_v(lame_internal_flags const *gfc, gr_info * gi)
{
    huffman_divide_sse2(&region_tables, gfc, gi);
}
#endif


/**
 * \internal
 * \brief Find the smallest Huffman coding of a granule, see divide_granule().
 *
 * huffman_search_init() selects the C or the SSE2 form.
 *
 * \param gfc  the encoder.
 * \param gi   the granule.
 */
void
best_huffman_divide(const lame_internal_flags * const gfc, gr_info * const gi)
{
    gfc->huffman_divide(gfc, gi);
}


/**
 * \internal
 * \brief Fill the tables of the region search and select its C or SSE2 form.
 * \param gfc  the encoder.
 */
void
huffman_search_init(lame_internal_flags * const gfc)
{
    if (!shared_tables_ready(&region_tables_flag)) {
        region_tables_init();
        shared_tables_set_ready(&region_tables_flag);
    }

    gfc->huffman_divide = huffman_divide_c;
#if defined( HAVE_SSE2_INTRINSICS )
    if (vector_implementation(gfc) >= VECTOR_IMPL_SSE2)
        gfc->huffman_divide = huffman_divide_sse2_v;
#endif
}

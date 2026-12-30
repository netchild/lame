/*
 *  The search for the smallest Huffman coding of a granule: types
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
 * \brief The types and constants of the search for the Huffman regions
 *        (best_huffman_divide()), for its C form and its SSE2 form.
 */

#ifndef LAME_HUFFMAN_SEARCH_H
#define LAME_HUFFMAN_SEARCH_H

#include <assert.h>

#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "quantize_pvt.h"

/**
 * \internal
 * \brief The columns of the code length sums.
 *
 * A column has the number of the table whose code lengths it adds up. The
 * standard has no tables 0, 4 and 14, so these columns hold something else.
 */
enum {
    SUM_COLS = 16,
    SUM_COL_LARGE = 0,   /**< the values that need linbits, not a code length */
    SUM_COL_ESC24 = 4,   /**< tables 24 to 31, without the linbits */
    SUM_COL_ESC16 = 14   /**< tables 16 to 23, without the linbits */
};

/** \internal \brief The largest value without linbits in tables 16 to 31, plus one. */
#define ESC_VALUE 15

/** \internal \brief The largest number that the linbits of each table class hold. */
static const int linbits_max[] = { 1, 3, 7, 15, 31, 63, 127, 255, 511, 1023, 2047, 8191 };

/** \internal \brief The classes of region maxima: 0 to 15, and one per entry of linbits_max. */
#define MAX_CLASSES (ESC_VALUE + 1 + (int) dimension_of(linbits_max))

/** \internal \brief Added to the cost of a table that cannot code a region. */
#define TABLE_UNFIT 0x7fff

/**
 * \internal
 * \brief The tables of the region search, shared by all encoders.
 */
typedef struct {
    int16_t len[(ESC_VALUE + 1) * (ESC_VALUE + 1)][SUM_COLS]; /**< the code lengths of a pair */
    int16_t linbits[MAX_CLASSES][SUM_COLS]; /**< the linbits of a column, per class */
    int16_t unfit[MAX_CLASSES][SUM_COLS];   /**< 0, or TABLE_UNFIT if it cannot code them */
    unsigned char esc16[MAX_CLASSES];       /**< the table of SUM_COL_ESC16, per class */
    unsigned char esc24[MAX_CLASSES];       /**< the table of SUM_COL_ESC24, per class */
} region_tables_t;

/**
 * \internal
 * \brief The code length sums from the first value up to each pair.
 *
 * The longest code has 21 bits, so 16 bits hold the sum over a granule.
 */
typedef struct {
    int16_t at[SAMPLES_PER_GRANULE / 2 + 1][SUM_COLS];
} region_sums_t;

/**
 * \internal
 * \brief The input of the region search: the sums, and the largest value of each band.
 */
typedef struct {
    region_sums_t sums;
    int     band_max[SBMAX_l];
} region_search_t;

/**
 * \internal
 * \brief The class of a region maximum: the regions with the same tables.
 * \param max  the largest value of the region, IXMAX_VAL at most.
 * \return the class, 0 for a region of zeros.
 */
inline static int
max_class(int max)
{
    int     c = 0;

    assert(max <= IXMAX_VAL);
    if (max <= ESC_VALUE)
        return max;
    while (linbits_max[c] < max - ESC_VALUE)
        c++;
    return ESC_VALUE + 1 + c;
}


/**
 * \internal
 * \brief Marks a table that no start of the last region can use.
 *
 * A granule needs at most 13536 bits: 47 per pair, of which the code is 21. The
 * value is above that, and adding a sum of code lengths still fits into an
 * int16_t.
 */
#define NO_START 20000


/**
 * \internal
 * \brief The end of region 0 in a granule of short blocks, or of a block at a
 *        switch between long and short. The format fixes it.
 * \param gfc         the encoder.
 * \param block_type  the block type of the granule, not NORM_TYPE.
 * \return the first value after region 0.
 */
inline static int
switched_region_edge(lame_internal_flags const *gfc, int block_type)
{
    if (block_type == SHORT_TYPE)
        return 3 * gfc->scalefac_band.s[3];
    return gfc->scalefac_band.l[SWITCHED_REGION0_COUNT + 1];
}

void    huffman_search_init(lame_internal_flags * const gfc);

#endif /* LAME_HUFFMAN_SEARCH_H */

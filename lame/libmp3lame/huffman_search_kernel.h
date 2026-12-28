/*
 *  The search for the smallest Huffman coding of a granule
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
 * \brief The search for the Huffman regions of a granule (divide_granule()).
 *
 * The C form and the SSE2 form share this code. The file that includes this
 * one first includes huffman_search.h and defines:
 * - \c SEARCH_FUNCTION: the target of the functions;
 * - \c search_row, a row with one value per table, and the operations on it:
 *   row_load(), row_store(), row_set1(), row_add(), row_add_sat(), row_sub(),
 *   row_mul(), row_or(), row_min() and row_least().
 */

#ifndef LAME_HUFFMAN_SEARCH_KERNEL_H
#define LAME_HUFFMAN_SEARCH_KERNEL_H

#include "tables.h"

/**
 * \internal
 * \brief Add up the code lengths of the pairs, for all tables at once.
 * \param rt    the tables of the search.
 * \param ix    the quantized values.
 * \param n     how many of them, an even number.
 * \param sums  receives the sums up to each pair.
 */
SEARCH_FUNCTION inline static void
sum_code_lengths(region_tables_t const *rt, int const *ix, int n, region_sums_t * sums)
{
    search_row acc = row_set1(0);
    int     i;

    row_store(sums->at[0], acc);
    for (i = 0; i < n / 2; i++) {
        int const x = Min(ix[2 * i], ESC_VALUE);
        int const y = Min(ix[2 * i + 1], ESC_VALUE);

        acc = row_add(acc, row_load(rt->len[x * (ESC_VALUE + 1) + y]));
        row_store(sums->at[i + 1], acc);
    }
}


/**
 * \internal
 * \brief The bits that the best table needs for a region.
 * \param rt     the tables of the search.
 * \param sums   the code length sums.
 * \param begin  the first value of the region.
 * \param end    one past its last value.
 * \param c      the class of its largest value.
 * \return the bits.
 */
SEARCH_FUNCTION inline static int
region_bits(region_tables_t const *rt, region_sums_t const *sums, int begin, int end, int c)
{
    int16_t const *const a = sums->at[begin / 2];
    int16_t const *const b = sums->at[end / 2];
    int const large = b[SUM_COL_LARGE] - a[SUM_COL_LARGE];
    search_row bits;

    if (c == 0)
        return 0;
    bits = row_sub(row_load(b), row_load(a));
    bits = row_add(bits, row_mul(row_load(rt->linbits[c]), row_set1(large)));
    return row_least(row_or(bits, row_load(rt->unfit[c])));
}


/**
 * \internal
 * \brief Forget all starts of the last region.
 * \param least  the least costs, see add_start().
 */
SEARCH_FUNCTION inline static void
forget_starts(int16_t least[SUM_COLS])
{
    row_store(least, row_set1(NO_START));
}


/**
 * \internal
 * \brief Let the last region start at a band edge.
 *
 * With table t, a last region from a to b costs before(a) + sum(b) - sum(a)
 * bits. The best a does not depend on b, so it is enough to keep the least
 * before(a) - sum(a) of each table.
 *
 * \param rt      the tables of the search.
 * \param sums    the code length sums.
 * \param begin   the first value of the region.
 * \param before  the bits of the regions before it.
 * \param c       the class of the largest value of the region.
 * \param large   how many of its values need linbits.
 * \param least   the least cost per table; it changes if this start is better.
 */
SEARCH_FUNCTION inline static void
add_start(region_tables_t const *rt, region_sums_t const *sums, int begin, int before,
          int c, int large, int16_t least[SUM_COLS])
{
    search_row cost = row_sub(row_set1(before), row_load(sums->at[begin / 2]));

    cost = row_add(cost, row_mul(row_load(rt->linbits[c]), row_set1(large)));
    /* TABLE_UNFIT lifts a cost above NO_START, also a negative one */
    cost = row_add_sat(cost, row_load(rt->unfit[c]));
    row_store(least, row_min(row_load(least), cost));
}


/**
 * \internal
 * \brief The least bits of the big values, if they end at a given value.
 * \param sums   the code length sums.
 * \param end    one past the last of the big values.
 * \param least  the least costs, see add_start().
 * \return the bits, NO_START or more if there is no such division.
 */
SEARCH_FUNCTION inline static int
last_region_bits(region_sums_t const *sums, int end, int16_t const least[SUM_COLS])
{
    return row_least(row_add(row_load(least), row_load(sums->at[end / 2])));
}


/**
 * \internal
 * \brief The table that region_bits() found the bits of.
 *
 * If two tables need the same bits, it is the one with the lower number.
 *
 * \param rt     the tables of the search.
 * \param sums   the code length sums.
 * \param begin  the first value of the region.
 * \param end    one past its last value.
 * \param c      the class of its largest value.
 * \return the table.
 */
SEARCH_FUNCTION static int
region_table(region_tables_t const *rt, region_sums_t const *sums, int begin, int end, int c)
{
    int16_t const *const a = sums->at[begin / 2];
    int16_t const *const b = sums->at[end / 2];
    int const large = b[SUM_COL_LARGE] - a[SUM_COL_LARGE];
    int const want = region_bits(rt, sums, begin, end, c);
    int     t;

    if (c == 0)
        return 0;
    /* tables 24 to 31 come last */
    for (t = 1; t < SUM_COLS; t++) {
        if (t != SUM_COL_ESC24 && rt->unfit[c][t] == 0
            && b[t] - a[t] + large * rt->linbits[c][t] == want)
            return t == SUM_COL_ESC16 ? rt->esc16[c] : t;
    }
    return rt->esc24[c];
}


/**
 * \internal
 * \brief Set the tables of the three regions of a granule.
 * \param rt      the tables of the search.
 * \param gfc     the encoder.
 * \param sums    the code length sums.
 * \param gi      the granule; it receives the tables.
 * \param begin1  the first value of region 1.
 * \param begin2  the first value of region 2.
 */
SEARCH_FUNCTION static void
set_region_tables(region_tables_t const *rt, lame_internal_flags const *gfc,
                  region_sums_t const *sums, gr_info * gi, int begin1, int begin2)
{
    int     edge[4];
    int     r;

    edge[0] = 0;
    edge[3] = gi->huffman.big_values;
    edge[1] = Min(begin1, edge[3]);
    edge[2] = Min(begin2, edge[3]);
    for (r = 0; r < 3; r++) {
        int     c = 0;

        if (edge[r] < edge[r + 1])
            c = max_class(gfc->ix_max(gi->quant.l3_enc + edge[r], gi->quant.l3_enc + edge[r + 1]));
        gi->huffman.table_select[r] = region_table(rt, sums, edge[r], edge[r + 1], c);
    }
}


/**
 * \internal
 * \brief Entries of the tables kept per region0_count + region1_count.
 */
#define REGION_COUNT_SUMS (REGION0_COUNT_LIMIT - 1 + REGION1_COUNT_LIMIT - 1 + 1)

/**
 * \internal
 * \brief Divide the values below each band edge into regions 0 and 1.
 * \param rt        the tables of the search.
 * \param gfc       the encoder.
 * \param rs        the sums and the maxima of the bands below \a limit.
 * \param limit     the first value past the search.
 * \param bits      receives the least bits, per region0_count + region1_count.
 * \param r0_count  receives the region0_count that needs them.
 */
SEARCH_FUNCTION static void
divide_first_regions(region_tables_t const *rt, lame_internal_flags const *gfc,
                     region_search_t const *rs, int limit, int bits[REGION_COUNT_SUMS],
                     int r0_count[REGION_COUNT_SUMS])
{
    int const *const l = gfc->scalefac_band.l;
    int     r0, r1, max0 = 0;

    for (r0 = 0; r0 < REGION_COUNT_SUMS; r0++)
        bits[r0] = LARGE_BITS;

    for (r0 = 0; r0 < REGION0_COUNT_LIMIT; r0++) {
        int const a1 = l[r0 + 1];
        int     max1 = 0;
        int     bits0;

        if (a1 >= limit)
            break;
        max0 = Max(max0, rs->band_max[r0]);
        bits0 = region_bits(rt, &rs->sums, 0, a1, max_class(max0));
        for (r1 = 0; r1 < REGION1_COUNT_LIMIT; r1++) {
            int const a2 = l[r0 + r1 + 2];
            int     b;

            if (a2 >= limit)
                break;
            max1 = Max(max1, rs->band_max[r0 + r1 + 1]);
            b = bits0 + region_bits(rt, &rs->sums, a1, a2, max_class(max1));
            if (bits[r0 + r1] > b) {
                bits[r0 + r1] = b;
                r0_count[r0 + r1] = r0;
            }
        }
    }
}


/**
 * \internal
 * \brief Add up the bits of the quadruples from the end down.
 *
 * The count1 region can start at every pair, so there are two ways to group
 * the pairs into quadruples. The last quadruple can end one pair after the
 * last value that is not 0.
 *
 * \param ix      the quantized values.
 * \param lowest  the first value of the range where no value is above 1.
 * \param end     one past the last value that is not 0, rounded up to a pair.
 * \param bits    receives the bits, per pair at which the region starts.
 * \param table   receives the count1 table that needs them.
 */
SEARCH_FUNCTION static void
sum_quadruples(int const *ix, int lowest, int end, int bits[SAMPLES_PER_GRANULE / 2 + 1],
               unsigned char table[SAMPLES_PER_GRANULE / 2 + 1])
{
    int     sum[2][2] = { {0, 0}, {0, 0} };
    int     i;

    bits[end / 2] = 0;
    table[end / 2] = 0;
    for (i = end - 2; i >= lowest; i -= 2) {
        int const group = (end - i) / 2 % 2;
        int     p = (ix[i] * 2 + ix[i + 1]) * 4;

        if (group == 1 && end == SAMPLES_PER_GRANULE) {
            /* the last quadruple would not fit into the granule */
            bits[i / 2] = LARGE_BITS;
            table[i / 2] = 0;
            continue;
        }
        if (i + 2 < end)
            p += ix[i + 2] * 2 + ix[i + 3];
        sum[group][0] += t32l[p];
        sum[group][1] += t33l[p];
        table[i / 2] = sum[group][0] > sum[group][1];
        bits[i / 2] = sum[group][table[i / 2]];
    }
}


/**
 * \internal
 * \brief Find the division of a granule into Huffman regions that needs the
 *        fewest bits.
 *
 * It adds up the code lengths once, for all tables. The bits of a region are
 * then the difference between two sums. The search covers every division that
 * the format allows: every start of the count1 region, every edge of the
 * regions, and every table that can code the values.
 *
 * \param rt   the tables of the search.
 * \param gfc  the encoder.
 * \param gi   the granule, as noquant_count_bits() left it. The quantized
 *             values stay as they are.
 */
SEARCH_FUNCTION static void
divide_granule(region_tables_t const *rt, lame_internal_flags const *gfc, gr_info * gi)
{
    int const *const ix = gi->quant.l3_enc;
    int const *const l = gfc->scalefac_band.l;
    int const end = gi->huffman.count1;
    region_search_t rs;
    int     r01_bits[REGION_COUNT_SUMS];
    int     r0_count[REGION_COUNT_SUMS];
    int     quad_bits[SAMPLES_PER_GRANULE / 2 + 1];
    unsigned char quad_table[SAMPLES_PER_GRANULE / 2 + 1];
    int     start[SBMAX_l];     /* where the last region can start */
    int     before[SBMAX_l];    /* the bits of the regions before it */
    int16_t least[SUM_COLS];
    int     starts, lowest, k, b, max, bigv = -1;
    int     best = gi->huffman.part2_3_length;
    int     zeros = LARGE_BITS; /* the bits before a last region of zeros */
    int     begin1, begin2;

    if (end == 0)
        return;
    lowest = gi->huffman.big_values;
    while (lowest > 0 && (unsigned int) (ix[lowest - 1] | ix[lowest - 2]) <= 1)
        lowest -= 2;
    sum_quadruples(ix, lowest, end, quad_bits, quad_table);
    sum_code_lengths(rt, ix, end, &rs.sums);

    if (gi->granule.block_type == NORM_TYPE) {
        for (starts = 0; starts < SBMAX_l && l[starts] < end; starts++) {
            start[starts] = l[starts];
            rs.band_max[starts] = gfc->ix_max(ix + l[starts], ix + Min(l[starts + 1], end));
        }
        divide_first_regions(rt, gfc, &rs, end, r01_bits, r0_count);
        /* If the last region starts at band edge 0 or 1, it is region 0 or 1.
           From edge 2 on it is region 2: three regions are never worse. */
        before[0] = 0;
        if (starts > 1)
            before[1] = region_bits(rt, &rs.sums, 0, l[1], max_class(rs.band_max[0]));
        for (k = 2; k < starts; k++)
            before[k] = r01_bits[k - 2];
    }
    else {
        /* two regions, and the format fixes their edge */
        int const edge = switched_region_edge(gfc, gi->granule.block_type);

        starts = 1;
        start[0] = 0;
        before[0] = 0;
        rs.band_max[0] = gfc->ix_max(ix, ix + Min(edge, end));
        if (edge < end) {
            starts = 2;
            start[1] = edge;
            before[1] = region_bits(rt, &rs.sums, 0, edge, max_class(rs.band_max[0]));
            rs.band_max[1] = gfc->ix_max(ix + edge, ix + end);
        }
    }

    /* the starts at which the last region has a value above 1 */
    forget_starts(least);
    for (k = 0; k < starts && start[k] < lowest; k++);
    max = 0;
    for (b = k - 1; b >= 0; b--) {
        max = Max(max, rs.band_max[b]);
        if (gi->granule.block_type == NORM_TYPE || b == k - 1)
            add_start(rt, &rs.sums, start[b], before[b], max_class(max),
                      rs.sums.at[lowest / 2][SUM_COL_LARGE]
                      - rs.sums.at[start[b] / 2][SUM_COL_LARGE], least);
    }

    /* try every start of the count1 region */
    for (b = lowest; b <= end; b += 2) {
        int     bits;

        if (b > lowest && (ix[b - 2] | ix[b - 1]))
            zeros = LARGE_BITS;
        bits = b == 0 ? 0 : Min(last_region_bits(&rs.sums, b, least), zeros);
        bits += quad_bits[b / 2];
        if (bits < best) {
            best = bits;
            bigv = b;
        }
        if (k < starts && start[k] == b) {
            if (gi->granule.block_type != NORM_TYPE)
                forget_starts(least);
            add_start(rt, &rs.sums, b, before[k], 1, 0, least);
            zeros = Min(zeros, before[k]);
            k++;
        }
    }
    if (bigv < 0)
        return;

    gi->huffman.part2_3_length = best;
    gi->huffman.big_values = bigv;
    gi->huffman.count1 = bigv + ((end - bigv + 3) & ~3);
    gi->huffman.count1bits = quad_bits[bigv / 2];
    gi->huffman.count1table_select = quad_table[bigv / 2];
    if (bigv == 0)
        return;

    if (gi->granule.block_type == NORM_TYPE) {
        /* find the start of the last region again */
        best -= quad_bits[bigv / 2];
        max = 0;
        b = bigv;
        for (k = starts - 1; k > 0; k--) {
            if (start[k] >= bigv)
                continue;
            max = Max(max, gfc->ix_max(ix + start[k], ix + b));
            b = start[k];
            if (before[k] + region_bits(rt, &rs.sums, b, bigv, max_class(max)) == best)
                break;
        }
        assert(k >= 2 || bigv <= l[2]);
        gi->huffman.region0_count = k < 2 ? 1 - k : r0_count[k - 2];
        gi->huffman.region1_count = k < 2 ? 0 : k - 2 - r0_count[k - 2];
        begin1 = l[gi->huffman.region0_count + 1];
        begin2 = l[gi->huffman.region0_count + gi->huffman.region1_count + 2];
    }
    else {
        /* noquant_count_bits() leaves these alone if it finds no big values */
        gi->huffman.region0_count = SWITCHED_REGION0_COUNT;
        gi->huffman.region1_count = SBMAX_l - 1 - SWITCHED_REGION0_COUNT - 1;
        begin1 = switched_region_edge(gfc, gi->granule.block_type);
        begin2 = bigv;
    }
    set_region_tables(rt, gfc, &rs.sums, gi, begin1, begin2);
}

#endif /* LAME_HUFFMAN_SEARCH_KERNEL_H */

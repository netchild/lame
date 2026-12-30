/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for the search for the Huffman regions of a granule
 *        (best_huffman_divide() in libmp3lame/huffman_search.c).
 *
 * The bitstream-identity check only tests the values that the music happens
 * to produce. These tests make their own granules: every kind of block, the
 * band edges of several sample rates, no values at all, a granule that is
 * full to the last line, and every maximum at which the choice of the tables
 * changes.
 *
 * The tests check three things for each granule:
 *
 *   - The search does not change the quantized values.
 *   - The bits it promises are the bits that the chosen regions and tables
 *     need. The test counts them pair by pair, with the region edges that the
 *     bitstream writer uses.
 *   - No other division needs fewer bits. A reference search tries every
 *     division that the format allows.
 *
 * The test calls internal symbols, so it links the static archive.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <stdlib.h>
#include <string.h>

#include <cmocka.h>

#include "test_unused.h"

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "lame_global_flags.h"
#include "quantize_pvt.h"
#include "tables.h"

/** Granules per block type, sample rate and implementation. */
#define GRANULES 400

/** What lame_set_vector_routines() returns for a set that the processor cannot run. */
#define VECTOR_SET_NOT_RUNNABLE (-4)

/** The largest values of a stretch of the spectrum: all steps in the choice of the tables. */
static const int maxima[] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 13, 15, 16, 18, 30, 46, 200, 8206 };

/** The state of the pseudo-random numbers; the same granules in every run. */
static unsigned int seed;

/**
 * @brief The next pseudo-random number, from 0 to @p n - 1.
 * @param n  how many different numbers there are.
 * @return the number.
 */
static int
draw(int n)
{
    seed = seed * 1103515245u + 12345u;
    return (int) ((seed >> 16) % (unsigned int) n);
}

/**
 * @brief Fills a granule with values that get smaller with the frequency.
 *
 * Some granules are all zero, some have no zeros at the end, and some have
 * stretches of zeros between other values.
 * @param ix  receives the values.
 */
static void
fill_granule(int ix[SAMPLES_PER_GRANULE])
{
    int     i = 0;
    int     level = draw((int) dimension_of(maxima));
    int const used = draw(8) == 0 ? SAMPLES_PER_GRANULE : draw(SAMPLES_PER_GRANULE + 1);

    memset(ix, 0, SAMPLES_PER_GRANULE * sizeof(ix[0]));
    while (i < used) {
        int     n = 1 + draw(120);
        int const max = draw(8) == 0 ? 0 : maxima[level];

        for (; n > 0 && i < used; n--, i++)
            ix[i] = draw(3) == 0 ? max : draw(max + 1);
        if (level > 0)
            level -= draw(level < 3 ? 2 : 4);
        if (level < 0)
            level = 0;
    }
}

/**
 * @brief The bits of a run of quadruples with a count1 table.
 * @param ix  the quantized values.
 * @param i  the first value.
 * @param end  one past the last value.
 * @param table  the count1 table, 0 or 1.
 * @return the bits.
 */
static int
count_quadruples(int const *ix, int i, int end, int table)
{
    uint8_t const *const hlen = table ? t33l : t32l;
    int     bits = 0;

    for (; i < end; i += 4) {
        int     k, p = 0;

        for (k = 0; k < 4; k++) {
            assert_true(ix[i + k] >= 0 && ix[i + k] <= 1);
            p = 2 * p + ix[i + k];
        }
        bits += hlen[p];
    }
    return bits;
}

/**
 * @brief The bits of a run of pairs with one table; fails if it cannot code them.
 * @param ix  the quantized values.
 * @param i  the first value.
 * @param end  one past the last value.
 * @param select  the table.
 * @return the bits.
 */
static int
count_pairs(int const *ix, int i, int end, unsigned int select)
{
    unsigned int const table = resolve_huffman_table(select);
    struct huffcodetab const *const h = &ht[table];
    int     bits = 0;

    if (table == 0) {
        for (; i < end; i++)
            assert_int_equal(ix[i], 0);
        return 0;
    }
    assert_true(table < 32 && h->table != NULL);
    for (; i < end; i += 2) {
        int     v[2], k;

        for (k = 0; k < 2; k++) {
            v[k] = ix[i + k];
            if (table > 15) {
                if (v[k] >= 15) {
                    assert_true((unsigned int) v[k] - 15 <= h->linmax);
                    bits += (int) h->xlen;
                    v[k] = 15;
                }
            }
            else
                assert_true((unsigned int) v[k] < h->xlen);
        }
        bits += h->hlen[v[0] * (table > 15 ? 16 : (int) h->xlen) + v[1]];
    }
    return bits;
}

/**
 * @brief The bits that the bitstream writer needs for the granule as it is divided now.
 * @param gfc  the encoder.
 * @param gi  the granule.
 * @return the bits.
 */
static int
count_granule(lame_internal_flags const *gfc, gr_info const *gi)
{
    int const *const ix = gi->quant.l3_enc;
    int const *const l = gfc->scalefac_band.l;
    int const bigv = gi->huffman.big_values;
    int const count1 = gi->huffman.count1;
    int     edge[4];
    int     r, i, bits;

    assert_true(0 <= bigv && bigv <= count1 && count1 <= SAMPLES_PER_GRANULE);
    assert_int_equal(bigv % 2, 0);
    assert_int_equal((count1 - bigv) % 4, 0);
    for (i = count1; i < SAMPLES_PER_GRANULE; i++)
        assert_int_equal(ix[i], 0);
    bits = count_quadruples(ix, bigv, count1, gi->huffman.count1table_select);
    assert_int_equal(gi->huffman.count1bits, bits);
    if (bigv == 0)
        return bits;

    edge[0] = 0;
    edge[3] = bigv;
    if (gi->granule.block_type == SHORT_TYPE) {
        edge[1] = 3 * gfc->scalefac_band.s[3];
        edge[2] = bigv;
    }
    else {
        assert_true(gi->huffman.region0_count >= 0 && gi->huffman.region0_count < REGION0_COUNT_LIMIT);
        if (gi->granule.block_type == NORM_TYPE)
            assert_true(gi->huffman.region1_count >= 0 && gi->huffman.region1_count < REGION1_COUNT_LIMIT);
        assert_true(gi->huffman.region0_count + gi->huffman.region1_count + 2 <= SBMAX_l);
        edge[1] = l[gi->huffman.region0_count + 1];
        edge[2] = l[gi->huffman.region0_count + gi->huffman.region1_count + 2];
    }
    for (r = 1; r < 3; r++)
        edge[r] = Min(edge[r], bigv);
    for (r = 0; r < 3; r++) {
        if (edge[r] < edge[r + 1])
            bits += count_pairs(ix, edge[r], edge[r + 1],
                                (unsigned int) gi->huffman.table_select[r]);
    }
    return bits;
}

/** @brief The bits of the pairs up to each pair, per table; more than LARGE_BITS if it cannot code them. */
static int sums[32][SAMPLES_PER_GRANULE / 2 + 1];

/**
 * @brief Fills #sums: a pair that a table cannot code adds LARGE_BITS.
 * @param ix  the quantized values.
 */
static void
reference_sums(int const *ix)
{
    int     t, i;

    for (t = 1; t < 32; t++) {
        struct huffcodetab const *const h = &ht[t];

        for (i = 0; i < SAMPLES_PER_GRANULE; i += 2) {
            int const max = t > 15 ? 15 + (int) h->linmax : (int) h->xlen - 1;
            int const fits = h->table != NULL && ix[i] <= max && ix[i + 1] <= max;

            sums[t][i / 2 + 1] = sums[t][i / 2]
                + (fits ? count_pairs(ix, i, i + 2, (unsigned int) t) : LARGE_BITS);
        }
    }
}

/**
 * @brief The least bits of a region: every table of the standard is tried.
 * @param ix  the quantized values.
 * @param begin  the first value.
 * @param end  one past the last value.
 * @return the bits, LARGE_BITS if no table can code the values.
 */
static int
reference_region(int const *ix, int begin, int end)
{
    int     t, i, best = LARGE_BITS;

    for (i = begin; i < end && ix[i] == 0; i++);
    if (i >= end)
        return 0;
    for (t = 1; t < 32; t++) {
        /* a sum over the whole granule stays far below the largest int */
        int const bits = sums[t][end / 2] - sums[t][begin / 2];

        best = Min(best, bits);
    }
    return best;
}

/**
 * @brief The least bits of the big values, over every division that the side information can hold.
 * @param gfc  the encoder.
 * @param ix  the quantized values.
 * @param block_type  the block type.
 * @param bigv  one past the last of the big values.
 * @return the bits.
 */
static int
reference_big_values(lame_internal_flags const *gfc, int const *ix, int block_type, int bigv)
{
    int const *const l = gfc->scalefac_band.l;
    int     r0, r1, best = LARGE_BITS;

    if (block_type != NORM_TYPE) {
        int const edge = Min(bigv, block_type == SHORT_TYPE ? 3 * gfc->scalefac_band.s[3] : l[8]);

        return reference_region(ix, 0, edge) + reference_region(ix, edge, bigv);
    }
    for (r0 = 0; r0 < 16; r0++) {
        int const a1 = Min(l[r0 + 1], bigv);
        int const bits0 = reference_region(ix, 0, a1);

        for (r1 = 0; r1 < 8 && r0 + r1 + 2 <= SBMAX_l; r1++) {
            int const a2 = Min(l[r0 + r1 + 2], bigv);

            best = Min(best, bits0 + reference_region(ix, a1, a2) + reference_region(ix, a2, bigv));
        }
    }
    return best;
}

/**
 * @brief Checks that no division of the granule needs fewer bits.
 *
 * The reference tries every start of the count1 region, every pair of region
 * counts and every table.
 * @param gfc  the encoder.
 * @param gi  the granule after the search.
 * @param start  the granule before it.
 */
static void
check_against_reference(lame_internal_flags const *gfc, gr_info const *gi, gr_info const *start)
{
    int const *const ix = start->quant.l3_enc;
    int     b, end = SAMPLES_PER_GRANULE;
    int     best = LARGE_BITS;

    while (end > 0 && (ix[end - 1] | ix[end - 2]) == 0)
        end -= 2;
    reference_sums(ix);
    for (b = end; b >= 0; b -= 2) {
        int const count1 = b + (end - b + 3) / 4 * 4;

        if (b < end && (ix[b] > 1 || ix[b + 1] > 1))
            break;
        if (count1 <= SAMPLES_PER_GRANULE) {
            int const quads = Min(count_quadruples(ix, b, count1, 0),
                                  count_quadruples(ix, b, count1, 1));

            best = Min(best, quads + reference_big_values(gfc, ix, gi->granule.block_type, b));
        }
    }
    assert_int_equal(gi->huffman.part2_3_length, best);
}

/**
 * @brief Runs the search over many granules of one block type.
 * @param gfc  the encoder.
 * @param block_type  the block type.
 */
static void
check_granules(lame_internal_flags const *gfc, int block_type)
{
    gr_info *const gi = calloc(1, sizeof(*gi));
    gr_info *const start = calloc(1, sizeof(*start));
    int     i, smaller = 0;

    assert_non_null(gi);
    assert_non_null(start);
    for (i = 0; i < GRANULES; i++) {
        memset(gi, 0, sizeof(*gi));
        gi->granule.block_type = block_type;
        gi->granule.max_nonzero_coeff = SAMPLES_PER_GRANULE - 1;
        fill_granule(gi->quant.l3_enc);
        gi->huffman.part2_3_length = noquant_count_bits(gfc, gi, NULL);
        assert_int_equal(count_granule(gfc, gi), gi->huffman.part2_3_length);
        *start = *gi;

        best_huffman_divide(gfc, gi);

        assert_memory_equal(gi->quant.l3_enc, start->quant.l3_enc, sizeof(gi->quant.l3_enc));
        assert_int_equal(count_granule(gfc, gi), gi->huffman.part2_3_length);
        check_against_reference(gfc, gi, start);
        smaller += gi->huffman.part2_3_length < start->huffman.part2_3_length;
    }
    /* a search that never finds anything has not been tested */
    assert_true(smaller > GRANULES / 20);
    free(start);
    free(gi);
}

/**
 * @brief Checks all block types at one sample rate, with the C code and with each set of
 *        vector routines that this processor can run.
 * @param rate  the sample rate in Hz.
 */
static void
check_rate(int rate)
{
    static const int types[] = { NORM_TYPE, START_TYPE, SHORT_TYPE, STOP_TYPE };
    int     set, t;
#ifdef HAVE_SSE2_INTRINSICS
    void    (*c_form) (lame_internal_flags const *gfc, gr_info * gi) = NULL;
#endif

    for (set = -1; set < lame_get_num_vector_routines(); set++) {
        char const *const name = set < 0 ? "none" : lame_get_vector_routines_name(set);
        lame_t const gf = lame_init();
        int     rc;

        assert_non_null(gf);
        assert_int_equal(lame_set_in_samplerate(gf, rate), 0);
        assert_int_equal(lame_set_out_samplerate(gf, rate), 0);
        rc = lame_set_vector_routines(gf, name);
        if (rc == VECTOR_SET_NOT_RUNNABLE) {
            print_message("%s: not on this processor\n", name);
            lame_close(gf);
            continue;
        }
        assert_int_equal(rc, 0);
        assert_int_equal(lame_init_params(gf), 0);
        assert_string_equal(lame_get_vector_routines(gf), name);
#ifdef HAVE_SSE2_INTRINSICS
        if (set < 0)
            c_form = gf->internal_flags->huffman_divide;
        else
            assert_true(gf->internal_flags->huffman_divide != c_form);
#endif
        seed = (unsigned int) rate;
        for (t = 0; t < (int) dimension_of(types); t++)
            check_granules(gf->internal_flags, types[t]);
        lame_close(gf);
    }
}

/**
 * @brief MPEG-1.
 * @param state  the cmocka state, unused.
 */
static void
test_mpeg1(LAME_UNUSED void **state)
{
    check_rate(32000);
    check_rate(44100);
    check_rate(48000);
}

/**
 * @brief MPEG-2, with other band edges.
 * @param state  the cmocka state, unused.
 */
static void
test_mpeg2(LAME_UNUSED void **state)
{
    check_rate(16000);
    check_rate(22050);
    check_rate(24000);
}

/**
 * @brief MPEG-2.5; at 8 kHz region 0 of a short block has 72 lines.
 * @param state  the cmocka state, unused.
 */
static void
test_mpeg25(LAME_UNUSED void **state)
{
    check_rate(8000);
    check_rate(11025);
}

/** A global gain with the step size 1: a line keeps its value. */
#define GAIN_OF_STEP_1 210

/**
 * @brief Counts the bits of a granule for a limit, and checks what the search did.
 * @param gfc  the encoder.
 * @param xr  the spectrum, raised to the power 3/4.
 * @param start  the granule before the count.
 * @param limit  the limit.
 * @param searched  whether the search has to run.
 * @return the bits.
 */
static int
check_limit(lame_internal_flags const *gfc, FLOAT const *xr, gr_info const *start, int limit,
            int searched)
{
    gr_info *const gi = calloc(1, sizeof(*gi));
    gr_info *const want = calloc(1, sizeof(*want));
    int     bits;

    assert_non_null(gi);
    assert_non_null(want);
    *want = *start;
    want->huffman.part2_3_length = count_bits(gfc, xr, want, NULL);
    if (searched)
        best_huffman_divide(gfc, want);

    *gi = *start;
    bits = count_bits_to_limit(gfc, xr, gi, NULL, limit);
    assert_int_equal(bits, want->huffman.part2_3_length);
    gi->huffman.part2_3_length = bits;
    assert_int_equal(count_granule(gfc, gi), bits);
    assert_int_equal(gi->huffman.big_values, want->huffman.big_values);
    free(want);
    free(gi);
    return bits;
}

/**
 * @brief The search inside the loop runs a little above the limit, and only at quality 0.
 * @param state  the cmocka state, unused.
 */
static void
test_near_limit(LAME_UNUSED void **state)
{
    static const int quality[] = { 0, 3 };
    static FLOAT xr[SAMPLES_PER_GRANULE];
    int     q, i, k, below = 0;

    for (q = 0; q < (int) dimension_of(quality); q++) {
        lame_t const gf = lame_init();
        gr_info *const start = calloc(1, sizeof(*start));
        lame_internal_flags const *gfc;

        assert_non_null(gf);
        assert_non_null(start);
        assert_int_equal(lame_set_quality(gf, quality[q]), 0);
        assert_int_equal(lame_init_params(gf), 0);
        gfc = gf->internal_flags;
        start->granule.block_type = NORM_TYPE;
        start->granule.max_nonzero_coeff = SAMPLES_PER_GRANULE - 1;
        start->granule.sfbmax = start->granule.psymax = SBMAX_l;
        for (k = 0; k < SBMAX_l; k++)
            start->granule.width[k] = gfc->scalefac_band.l[k + 1] - gfc->scalefac_band.l[k];
        start->quant.global_gain = GAIN_OF_STEP_1;
        seed = 1;
        for (i = 0; i < GRANULES; i++) {
            int     bits, near;

            fill_granule(start->quant.l3_enc);
            start->quant.xrpow_max = 0;
            for (k = 0; k < SAMPLES_PER_GRANULE; k++) {
                /* the largest value needs room for the rounding */
                xr[k] = (FLOAT) Min(start->quant.l3_enc[k], 8190);
                start->quant.xrpow_max = Max(start->quant.xrpow_max, xr[k]);
            }
            bits = check_limit(gfc, xr, start, LARGE_BITS, 0);
            (void) check_limit(gfc, xr, start, bits, 0);
            (void) check_limit(gfc, xr, start, bits / 2, 0);
            near = bits - bits / 50;
            if (near < bits)
                below += check_limit(gfc, xr, start, near, quality[q] == 0) <= near;
        }
        if (quality[q] == 0)
            assert_true(below > 0);
        free(start);
        lame_close(gf);
    }
}

int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_mpeg1),
        cmocka_unit_test(test_mpeg2),
        cmocka_unit_test(test_mpeg25),
        cmocka_unit_test(test_near_limit),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

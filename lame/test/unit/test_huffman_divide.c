/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for the search for the Huffman regions of a granule
 *        (best_huffman_divide() in libmp3lame/takehiro.c).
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
 *   - The result is the one of a plain reference search, which counts each
 *     region from the start.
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

/**
 * @brief The least bits of regions 0 and 1.
 * @param gfc  the encoder.
 * @param ix  the quantized values.
 * @param r2  the band edge at which region 1 ends.
 * @param r0_count  receives their region0_count.
 * @return the bits.
 */
static int
reference_first_regions(lame_internal_flags const *gfc, int const *ix, int r2, int *r0_count)
{
    int const *const l = gfc->scalefac_band.l;
    int     r0, best = LARGE_BITS;

    for (r0 = 0; r0 < REGION0_COUNT_LIMIT && r0 <= r2 - 2; r0++) {
        int     bits = 0;

        if (r2 - 2 - r0 >= REGION1_COUNT_LIMIT)
            continue;
        (void) gfc->choose_table(ix, ix + l[r0 + 1], &bits);
        (void) gfc->choose_table(ix + l[r0 + 1], ix + l[r2], &bits);
        if (best > bits) {
            best = bits;
            *r0_count = r0;
        }
    }
    return best;
}

/**
 * @brief Tries every start of region 2 with one count1 region.
 * @param gfc  the encoder.
 * @param ix  the quantized values.
 * @param trial  the granule with that count1 region.
 * @param limit  one past the last value that region 2 can start at.
 * @param best  the best division so far; it changes if one is better.
 */
static void
reference_last_region(lame_internal_flags const *gfc, int const *ix, gr_huffman const *trial,
                      int limit, gr_huffman * best)
{
    int const *const l = gfc->scalefac_band.l;
    int     r2;

    for (r2 = 2; r2 <= SBMAX_l && l[r2] < trial->big_values; r2++) {
        int     r0 = 0;
        int     bits = trial->count1bits;

        bits += l[r2] < limit ? reference_first_regions(gfc, ix, r2, &r0) : LARGE_BITS;
        if (best->part2_3_length <= bits)
            break;
        (void) gfc->choose_table(ix + l[r2], ix + trial->big_values, &bits);
        if (best->part2_3_length <= bits)
            continue;
        *best = *trial;
        best->part2_3_length = bits;
        best->region0_count = r0;
        best->region1_count = r2 - 2 - r0;
        bits = 0;
        best->table_select[0] = gfc->choose_table(ix, ix + l[r0 + 1], &bits);
        best->table_select[1] = gfc->choose_table(ix + l[r0 + 1], ix + l[r2], &bits);
        best->table_select[2] = gfc->choose_table(ix + l[r2], ix + trial->big_values, &bits);
    }
}

/**
 * @brief Whether the search does anything for a block type.
 * @param gfc  the encoder.
 * @param block_type  the block type.
 * @return 1 if it does, else 0.
 */
static int
search_runs(lame_internal_flags const *gfc, int block_type)
{
    (void) gfc;
    return block_type == NORM_TYPE;
}

/**
 * @brief Compares the result for a long block with the one of the reference search.
 * @param gfc  the encoder.
 * @param gi  the granule after the search.
 * @param start  the granule before it.
 */
static void
check_against_reference(lame_internal_flags const *gfc, gr_info const *gi, gr_info const *start)
{
    int const *const ix = start->quant.l3_enc;
    int const bigv = start->huffman.big_values;
    gr_huffman best = start->huffman;
    gr_huffman trial = start->huffman;

    if (gi->granule.block_type != NORM_TYPE)
        return;
    reference_last_region(gfc, ix, &trial, bigv, &best);
    if (bigv > 0 && ix[bigv - 1] <= 1 && ix[bigv - 2] <= 1
        && best.count1 + 2 <= SAMPLES_PER_GRANULE) {
        int     bits[2], k;

        /* start the count1 region one pair earlier */
        trial = best;
        trial.count1 += 2;
        trial.big_values -= 2;
        for (k = 0; k < 2; k++)
            bits[k] = count_quadruples(ix, trial.big_values, trial.count1, k);
        trial.count1table_select = bits[0] > bits[1];
        trial.count1bits = Min(bits[0], bits[1]);
        reference_last_region(gfc, ix, &trial, bigv, &best);
    }
    assert_memory_equal(&gi->huffman, &best, sizeof(best));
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
    assert_true(smaller > GRANULES / 20 || !search_runs(gfc, block_type));
    free(start);
    free(gi);
}

/**
 * @brief Checks all block types at one sample rate, with and without vector routines.
 * @param rate  the sample rate in Hz.
 */
static void
check_rate(int rate)
{
    static const int types[] = { NORM_TYPE, START_TYPE, SHORT_TYPE, STOP_TYPE };
    int     vector, t;

    for (vector = 0; vector < 2; vector++) {
        lame_t const gf = lame_init();

        assert_non_null(gf);
        assert_int_equal(lame_set_in_samplerate(gf, rate), 0);
        assert_int_equal(lame_set_out_samplerate(gf, rate), 0);
        if (!vector)
            (void) lame_set_asm_optimizations(gf, SSE, 0);
        assert_int_equal(lame_init_params(gf), 0);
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

int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_mpeg1),
        cmocka_unit_test(test_mpeg2),
        cmocka_unit_test(test_mpeg25),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

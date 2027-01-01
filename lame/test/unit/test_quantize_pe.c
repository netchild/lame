/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for turning perceptual entropy into bits
 *        (libmp3lame/quantize_pvt.c).
 *
 * The encoder multiplies the perceptual entropy by a factor. This factor
 * divides by a smoothed sum, and the sum can be near zero. So the entropy
 * that the bit allocation gets can be far outside the range of an int. These
 * tests call internal symbols, so the test links the static archive.
 *
 * The file also tests the masking adjustment, which changes the entropy, the
 * masking level of a VBR quality, the weights of the highpass on the MDCT
 * lines, and the search for the step size of the VBR code. That search is
 * static, so the file includes vbrquantize.c.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <float.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include <cmocka.h>

#include "test_unused.h"

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "lame_global_flags.h"
#include "quantize_pvt.h"
#include "reservoir.h"

#include "vbrquantize.c"

/**
 * @brief Checks that bits_in_range() truncates a count inside the range. It
 *        clamps a count outside the range, however far outside.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_bits_in_range(LAME_UNUSED void **state)
{
    assert_int_equal(bits_in_range(12.9f, 0, 100), 12);
    assert_int_equal(bits_in_range(99.99f, 0, 100), 99);
    assert_int_equal(bits_in_range(100.0f, 0, 100), 100);
    assert_int_equal(bits_in_range(-0.5f, 0, 100), 0);
    assert_int_equal(bits_in_range(5.5f, 10, 20), 10);
    assert_int_equal(bits_in_range(1e10f, 0, 100), 100);
    assert_int_equal(bits_in_range(-1e10f, 0, 100), 0);
}

/**
 * @brief Checks the extra bits that on_pe() gives a channel for extreme
 *        entropy values.
 *
 * For an entropy far above any real one, on_pe() gives the most extra bits
 * that it allows. For an entropy far below, it gives none. For an entropy of
 * 700, on_pe() adds no bits, so 700 is the reference. A much higher entropy
 * must add bits. A much lower entropy must not take bits away.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_on_pe_extreme_entropy(LAME_UNUSED void **state)
{
    static const FLOAT neutral[2][2] = { {700, 700}, {700, 700} };
    static const FLOAT high[2][2] = { {1e10f, 1e10f}, {1e10f, 1e10f} };
    static const FLOAT low[2][2] = { {-1e10f, -1e10f}, {-1e10f, -1e10f} };
    lame_t  gf = lame_init();
    lame_internal_flags *gfc;
    int     mean_bits = 0, ch;
    int     t_neutral[2], t_high[2], t_low[2];

    assert_non_null(gf);
    assert_int_equal(lame_set_in_samplerate(gf, 44100), 0);
    assert_int_equal(lame_set_num_channels(gf, 2), 0);
    assert_int_equal(lame_set_brate(gf, 128), 0);
    assert_true(lame_init_params(gf) >= 0);
    gfc = gf->internal_flags;
    (void) ResvFrameBegin(gfc, &mean_bits);

    (void) on_pe(gfc, neutral, t_neutral, mean_bits, 0, 1);
    (void) on_pe(gfc, high, t_high, mean_bits, 0, 1);
    (void) on_pe(gfc, low, t_low, mean_bits, 0, 1);
    for (ch = 0; ch < 2; ++ch) {
        assert_true(t_high[ch] > t_neutral[ch]);
        assert_true(t_high[ch] <= MAX_BITS_PER_CHANNEL);
        assert_int_equal(t_low[ch], t_neutral[ch]);
    }
    lame_close(gf);
}

/**
 * @brief Asserts that two factors are equal up to the rounding of a float.
 *
 * In an x87 build one of the two can have more digits than a float keeps.
 *
 * @param got   the factor of the encoder.
 * @param want  the factor that the test calculated.
 */
static void
assert_factor(FLOAT got, FLOAT want)
{
    assert_true(fabs(got - want) <= FLT_EPSILON * want);
}

/**
 * @brief Checks that a session applies its masking adjustment from the first
 *        frame on.
 *
 * The psychoacoustic model reads the adjustment as a factor, one for long and
 * one for short blocks. Both must hold the values of the session before the
 * first frame, and encoding must not change them.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_masking_adjustment_before_the_first_frame(LAME_UNUSED void **state)
{
    static short pcm[4 * 1152];
    static unsigned char mp3buf[LAME_MAXMP3BUFFER];
    static const vbr_mode modes[] = { vbr_off, vbr_abr, vbr_rh, vbr_mtrh };
    size_t  i, k;

    for (i = 0; i < dimension_of(pcm); i++) {
        pcm[i] = (short) (12000 - 24 * (int) (i % 1000));
    }
    for (k = 0; k < dimension_of(modes); k++) {
        lame_t  gf = lame_init();
        lame_internal_flags *gfc;
        FLOAT   factor_l, factor_s;

        assert_non_null(gf);
        assert_int_equal(lame_set_in_samplerate(gf, 44100), 0);
        assert_int_equal(lame_set_num_channels(gf, 1), 0);
        assert_int_equal(lame_set_VBR(gf, modes[k]), 0);
        assert_int_equal(lame_set_brate(gf, 256), 0);
        assert_int_equal(lame_set_VBR_mean_bitrate_kbps(gf, 256), 0);
        assert_true(lame_init_params(gf) >= 0);
        gfc = gf->internal_flags;
        factor_l = pow(10.0, gfc->sv_qnt.mask_adjust * 0.1);
        factor_s = modes[k] == vbr_mtrh ? factor_l : pow(10.0, gfc->sv_qnt.mask_adjust_short * 0.1);
        if (modes[k] == vbr_off || modes[k] == vbr_abr) {
            assert_true(factor_l < 1);
        }
        assert_factor(gfc->sv_qnt.masking_lower_l, factor_l);
        assert_factor(gfc->sv_qnt.masking_lower_s, factor_s);
        assert_true(lame_encode_buffer(gf, pcm, pcm, (int) dimension_of(pcm), mp3buf, (int) sizeof mp3buf) > 0);
        assert_factor(gfc->sv_qnt.masking_lower_l, factor_l);
        assert_factor(gfc->sv_qnt.masking_lower_s, factor_s);
        lame_close(gf);
    }
}

/**
 * @brief Checks the weights of a highpass for one block type.
 *
 * @param weights the weights that the encoder calculated.
 * @param used    how many of them it uses.
 * @param lines   the number of lines from 0 to half the sample rate.
 * @param rate    the sample rate in Hz.
 * @param lo      the frequency in Hz up to which a line is removed.
 * @param hi      the frequency in Hz from which on a line is kept.
 */
static void
check_highpass_weights(double const *weights, int used, int lines, int rate, double lo, double hi)
{
    double  last = 0;
    int     i;

    assert_true(used >= 0 && used <= lines);
    for (i = 0; i < lines; i++) {
        double const freq = (i + 0.5) * rate / (2.0 * lines);
        double const w = i < used ? weights[i] : 1;

        if (freq <= lo) {
            assert_true(w == 0);
        }
        else if (freq >= hi) {
            assert_true(w == 1);
        }
        else {
            assert_true(w > 0 && w < 1);
        }
        assert_true(w >= last);
        last = w;
    }
}

/**
 * @brief Checks that a highpass at any frequency works on the MDCT lines, cuts
 *        at the frequency it is given and leaves the polyphase bands alone.
 *
 * The cases without a width check the default: half the cutoff, at most the
 * width of a polyphase band. The last cases reach half the sample rate and
 * lie above it.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_highpass_weights(LAME_UNUSED void **state)
{
    static const struct {
        int     rate, freq, width;
        double  hi;
    } cases[] = {
        {44100, 100, -1, 150}, {44100, 1000, -1, 1500}, {44100, 3000, -1, 3000 + 44100 / 64.},
        {44100, 1000, 0, 1000}, {44100, 1378, 50, 1428}, {8000, 200, 50, 250},
        {11025, 118, 50, 168}, {44100, 21000, 5000, 26000}, {44100, 30000, -1, 31000}
    };
    size_t  k;
    int     band;

    for (k = 0; k < dimension_of(cases); k++) {
        lame_t  gf = lame_init();
        EncStateVar_t const *esv;

        assert_non_null(gf);
        assert_int_equal(lame_set_in_samplerate(gf, cases[k].rate), 0);
        assert_int_equal(lame_set_out_samplerate(gf, cases[k].rate), 0);
        assert_int_equal(lame_set_lowpassfreq(gf, -1), 0);
        assert_int_equal(lame_set_highpassfreq(gf, cases[k].freq), 0);
        assert_int_equal(lame_set_highpasswidth(gf, cases[k].width), 0);
        assert_true(lame_init_params(gf) >= 0);
        esv = &gf->internal_flags->sv_enc;
        check_highpass_weights(esv->mdct_highpass_l, esv->mdct_highpass_nl, MDCT_LINES_L,
                               cases[k].rate, cases[k].freq, cases[k].hi);
        check_highpass_weights(esv->mdct_highpass_s, esv->mdct_highpass_ns, MDCT_LINES_S,
                               cases[k].rate, cases[k].freq, cases[k].hi);
        for (band = 0; band < SBLIMIT; band++)
            assert_true(esv->amp_filter[band] == 1);
        lame_close(gf);
    }
}

/**
 * @brief Checks which step size search each quality setting selects in the
 *        current VBR mode.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_step_search_of_quality(LAME_UNUSED void **state)
{
    static const step_search_t expected[] = {
        STEP_SEARCH_FULL, STEP_SEARCH_FULL, STEP_SEARCH_FULL, STEP_SEARCH_FULL, STEP_SEARCH_FULL,
        STEP_SEARCH_FROM_GUESS, STEP_SEARCH_FROM_GUESS,
        STEP_GUESS_ONLY, STEP_GUESS_ONLY, STEP_GUESS_ONLY
    };
    int     q;

    for (q = 0; q < (int) dimension_of(expected); q++) {
        lame_t  gf = lame_init();

        assert_non_null(gf);
        assert_int_equal(lame_set_VBR(gf, vbr_mtrh), 0);
        assert_int_equal(lame_set_quality(gf, q), 0);
        assert_true(lame_init_params(gf) >= 0);
        assert_int_equal(gf->internal_flags->cfg.vbr_step_search, expected[q]);
        lame_close(gf);
    }
}

/**
 * @brief Returns the masking level that a VBR quality sets for the lowest
 *        partition.
 *
 * The output rate is given, so the encoder uses the quality as it is.
 *
 * @param quality the VBR quality.
 * @return the level in dB.
 */
static double
masking_level(float quality)
{
    lame_t  gf = lame_init();
    double  level;

    assert_non_null(gf);
    assert_int_equal(lame_set_out_samplerate(gf, 44100), 0);
    assert_int_equal(lame_set_VBR(gf, vbr_default), 0);
    assert_int_equal(lame_set_VBR_quality(gf, quality), 0);
    assert_true(lame_init_params(gf) >= 0);
    level = 10 * log10(gf->internal_flags->cd_psy->l.masking_lower[0]);
    lame_close(gf);
    return level;
}

/**
 * @brief Checks that a VBR quality with a fraction sets a masking level
 *        between the levels of the two whole numbers.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_masking_level_of_fraction(LAME_UNUSED void **state)
{
    int     q;

    for (q = 4; q < 7; q++) {
        double const from = masking_level((float) q);
        double const to = masking_level((float) (q + 1));

        assert_true(to > from + 0.1);
        assert_true(fabs(masking_level(q + 0.5f) - (from + to) / 2) < 0.01);
        assert_true(fabs(masking_level(q + 0.999f) - to) < 0.01);
    }
}

/** @brief The number of lines of the bands in the step size search test. */
#define SEARCH_LINES 32

/**
 * @brief Checks the step size that the search from the guess finds.
 *
 * The bands are random, over a wide range of levels and allowed noise. The
 * result must not lie below the smallest step size. Above it, it must be
 * without distortion, and the next larger step size must have distortion.
 * The test counts the cases where the result lies between the limits, so that
 * it cannot pass on the limits alone.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_search_from_guess(LAME_UNUSED void **state)
{
    lame_t  gf = lame_init();
    vector_impl_t impl;
    int     k, inside = 0;

    assert_non_null(gf);
    assert_true(lame_init_params(gf) >= 0); /* fills the tables of the noise calculation */
    impl = vector_implementation(gf->internal_flags);
    srand(1);
    for (k = 0; k < 20000; k++) {
        FLOAT   xr[SEARCH_LINES], xr34[SEARCH_LINES], max_xr34 = 0, xmin;
        unsigned int const bw = 3 + (unsigned int) rand() % (SEARCH_LINES - 2);
        double const level = pow(10.0, rand() % 9 - 3);
        uint8_t lowest, found;
        unsigned int i;

        for (i = 0; i < bw; i++) {
            xr[i] = (FLOAT) (level * (rand() / (double) RAND_MAX - 0.5));
            xr34[i] = (FLOAT) pow(fabs(xr[i]), 0.75);
            max_xr34 = Max(max_xr34, xr34[i]);
        }
        xmin = (FLOAT) (level * level * bw * pow(10.0, -(rand() % 80) / 10.0));
        lowest = find_lowest_scalefac(max_xr34);
        found = find_scalefac_from_guess_x34(xr, xr34, xmin, bw, lowest, impl);
        assert_true(found >= lowest);
        if (found > lowest) {
            calc_noise_cache_t cache[GLOBAL_GAIN_MAX + 1];

            memset(cache, 0, sizeof cache);
            assert_false(tri_calc_sfb_noise_x34(xr, xr34, xmin, bw, found, cache, impl));
            if (found < GLOBAL_GAIN_MAX) {
                assert_true(tri_calc_sfb_noise_x34(xr, xr34, xmin, bw, (uint8_t) (found + 1), cache,
                                                   impl));
                inside++;
            }
        }
    }
    assert_true(inside > 5000);
    lame_close(gf);
}

/** @brief Runs the perceptual entropy tests. */
int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_bits_in_range),
        cmocka_unit_test(test_on_pe_extreme_entropy),
        cmocka_unit_test(test_masking_adjustment_before_the_first_frame),
        cmocka_unit_test(test_highpass_weights),
        cmocka_unit_test(test_step_search_of_quality),
        cmocka_unit_test(test_search_from_guess),
        cmocka_unit_test(test_masking_level_of_fraction),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

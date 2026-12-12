/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for resampling: the decision to resample
 *        (libmp3lame/util.c), the rates a build accepts, and the size and
 *        length of resampled output.
 *
 * Sample rates are integers. So the question "does this session need
 * resampling" is a test for equality. Any input rate other than the output
 * rate goes through the resampler, even when the two rates are very close.
 *
 * LAME resamples with libsoxr. A build without libsoxr does not resample:
 * lame_init_params() rejects every session whose output rate differs from
 * its input rate, and an input rate that MP3 does not have.
 *
 * The tests check:
 *
 *   - the decision itself, over rate pairs on both sides of a tolerance of
 *     about 0.05 percent, including the two rates on its edges.
 *   - an encode across a one-hertz mismatch, end to end through the public
 *     API. Without libsoxr, lame_init_params() rejects it.
 *   - the output rate that each build chooses or rejects: a few common
 *     sessions, and a formula for each build at the rates on both sides of
 *     each boundary.
 *   - that no flush of an upsampling session returns more than the 7200
 *     bytes that lame.h asks for, and no encode call more than the formula
 *     there.
 *   - that the stream holds as many samples as the input, at the output rate.
 *
 * The tests also encode a pass-through session with equal rates. This case
 * must keep working. A decision that returns "resample" for every pair would
 * pass the mismatch cases alone.
 *
 * @c isResamplingNecessary() is internal. @c include/libmp3lame.sym does not
 * export it from the shared library. So this test links the static archive,
 * as @c test_vector_ladder.c does.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <cmocka.h>

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"

/** @brief Samples per channel that the test passes to the encoder in one call. */
#define NSAMPLES 4608
/** @brief Size of the output buffer, per the worst case in lame.h. */
#define MP3BUF_SIZE (NSAMPLES * 5 / 4 + 7200)

/** @brief One row of the decision table. */
struct rate_pair {
    int     in;              /**< input sample rate, Hz */
    int     out;             /**< output sample rate, Hz */
    int     expected;        /**< 1 if the session must resample */
    const char *what;        /**< what the row stands for */
};

/**
 * @brief Checks that the decision for each rate pair uses equality, not
 *        proximity.
 *
 * The 44077 and 44122 rows are the outermost rates that a tolerance of about
 * 0.05 percent calls equal to 44100. Both are mismatches and must be
 * resampled.
 */
static void
test_decision_is_exact(LAME_UNUSED void **state)
{
    static const struct rate_pair pairs[] = {
        { 44100, 44100, 0, "equal rates need no resampling" },
        { 44101, 44100, 1, "one hertz above the output rate" },
        { 44099, 44100, 1, "one hertz below the output rate" },
        { 44122, 44100, 1, "the upper edge of the old tolerance" },
        { 44077, 44100, 1, "the lower edge of the old tolerance" },
        { 48000, 44100, 1, "an ordinary downsample" },
        { 22050, 44100, 1, "an ordinary upsample" },
        {  8000,  8000, 0, "equal rates at the low end of the table" },
        {  8001,  8000, 1, "one hertz apart at the low end of the table" }
    };
    size_t  i;

    for (i = 0; i < dimension_of(pairs); ++i) {
        SessionConfig_t cfg;

        memset(&cfg, 0, sizeof(cfg));
        cfg.samplerate_in = pairs[i].in;
        cfg.samplerate_out = pairs[i].out;

        assert_int_equal(isResamplingNecessary(&cfg), pairs[i].expected);
    }
}

/**
 * @brief Encodes silence through a session with the given rates.
 * @param in_rate   input sample rate, Hz.
 * @param out_rate  output sample rate, Hz.
 * @return the number of MP3 bytes, or a negative value on failure. The value
 *         is -1 if the session cannot be set up. A failed encode call returns
 *         its own negative code.
 */
static int
encode_across(int in_rate, int out_rate)
{
    static short int pcm[2 * NSAMPLES];
    unsigned char mp3buf[MP3BUF_SIZE];
    lame_global_flags *gf;
    int     total = 0, n, i;

    gf = lame_init();
    if (gf == 0) {
        return -1;
    }
    lame_set_num_channels(gf, 2);
    lame_set_in_samplerate(gf, in_rate);
    lame_set_out_samplerate(gf, out_rate);
    lame_set_brate(gf, 128);
    lame_set_quality(gf, 7);
    if (lame_init_params(gf) < 0) {
        lame_close(gf);
        return -1;
    }

    memset(pcm, 0, sizeof(pcm));
    for (i = 0; i < 3; ++i) {
        n = lame_encode_buffer_interleaved(gf, pcm, NSAMPLES, mp3buf, sizeof(mp3buf));
        if (n < 0) {
            lame_close(gf);
            return n;
        }
        total += n;
    }
    n = lame_encode_flush(gf, mp3buf, sizeof(mp3buf));
    if (n > 0) {
        total += n;
    }
    lame_close(gf);
    return total;
}

/**
 * @brief Checks that an encode with a one-hertz mismatch runs to the end.
 *
 * This pair goes through the resampler with a ratio near 1. The purpose of the
 * test is to run the resampler. The byte count only shows that the encode
 * ran. Without libsoxr, lame_init_params() rejects both pairs.
 */
static void
test_near_equal_rates_encode(LAME_UNUSED void **state)
{
#ifdef HAVE_SOXR
    assert_true(encode_across(44101, 44100) > 0);
    assert_true(encode_across(44099, 44100) > 0);
#else
    assert_int_equal(encode_across(44101, 44100), -1);
    assert_int_equal(encode_across(44099, 44100), -1);
#endif
}

/**
 * @brief Drops a report of the library. This is a report callback, for the
 *        sessions that the tests expect lame_init_params() to reject.
 * @param format  the printf format string (unused).
 * @param ap      the arguments for @p format (unused).
 */
static void
quiet(LAME_UNUSED const char *format, LAME_UNUSED va_list ap)
{
}

/**
 * @brief Sets up a stereo session and returns it, or NULL if
 *        lame_init_params() rejects the settings.
 * @param in_rate   input sample rate, Hz.
 * @param out_rate  output sample rate, Hz; 0 lets LAME choose.
 * @param kbps      CBR bitrate; 0 keeps LAME's default.
 * @param id3v1     1 to write an ID3v1 tag at the flush.
 * @return the session, or NULL.
 */
static lame_global_flags *
open_session(int in_rate, int out_rate, int kbps, int id3v1)
{
    lame_global_flags *gf = lame_init();

    assert_non_null(gf);
    assert_int_equal(lame_set_errorf(gf, quiet), 0);
    assert_int_equal(lame_set_num_channels(gf, 2), 0);
    assert_int_equal(lame_set_in_samplerate(gf, in_rate), 0);
    assert_int_equal(lame_set_out_samplerate(gf, out_rate), 0);
    assert_int_equal(lame_set_quality(gf, 7), 0);
    if (kbps)
        assert_int_equal(lame_set_brate(gf, kbps), 0);
    if (id3v1) {
        id3tag_init(gf);
        id3tag_v1_only(gf);
        id3tag_set_title(gf, "a title");
    }
    if (lame_init_params(gf) < 0) {
        lame_close(gf);
        return NULL;
    }
    return gf;
}

/** @brief The output rate of a session that lame_init_params() rejects. */
#define REJECTED 0

/** @brief The lowest input rate that LAME raises to a higher output rate, Hz. */
#define LOWEST_UPSAMPLED_RATE 4000

/** @brief The sample rates of MP3, in Hz, from the lowest to the highest. */
static const int mp3_rates[] = { 8000, 11025, 12000, 16000, 22050, 24000, 32000, 44100, 48000 };

/** @brief How a session chooses its bitrate. */
enum bitrate_mode {
    MODE_CBR,                /**< constant bitrate */
    MODE_ABR,                /**< average bitrate */
    MODE_VBR_NEW,            /**< variable bitrate, @c vbr_mtrh */
    MODE_VBR_OLD             /**< variable bitrate, @c vbr_rh */
};

/** @brief The settings of a session that decide its output rate. */
struct encoder_setup {
    enum bitrate_mode mode;  /**< how the session chooses its bitrate */
    int     kbps;            /**< CBR or ABR bitrate; 0 for CBR: no bitrate */
    float   quality;         /**< VBR quality */
    int     channels;        /**< 1 or 2 */
};

/**
 * @brief Sets up a session and returns its output rate.
 * @param in_rate      input sample rate, Hz.
 * @param out_rate     output sample rate asked for, Hz; 0 lets LAME choose.
 * @param setup        the bitrate mode and the channels.
 * @param lowpass_off  1 to turn the lowpass off.
 * @return the output rate, Hz, or @c REJECTED if lame_init_params() rejects
 *         the session.
 */
static int
output_rate_of(int in_rate, int out_rate, const struct encoder_setup *setup, int lowpass_off)
{
    lame_global_flags *gf = lame_init();
    int     rate = REJECTED;

    assert_non_null(gf);
    assert_int_equal(lame_set_errorf(gf, quiet), 0);
    assert_int_equal(lame_set_msgf(gf, quiet), 0);
    assert_int_equal(lame_set_num_channels(gf, setup->channels), 0);
    assert_int_equal(lame_set_in_samplerate(gf, in_rate), 0);
    assert_int_equal(lame_set_out_samplerate(gf, out_rate), 0);
    switch (setup->mode) {
    case MODE_CBR:
        assert_int_equal(lame_set_brate(gf, setup->kbps), 0);
        break;
    case MODE_ABR:
        assert_int_equal(lame_set_VBR(gf, vbr_abr), 0);
        assert_int_equal(lame_set_VBR_mean_bitrate_kbps(gf, setup->kbps), 0);
        break;
    case MODE_VBR_NEW:
        assert_int_equal(lame_set_VBR(gf, vbr_mtrh), 0);
        assert_int_equal(lame_set_VBR_quality(gf, setup->quality), 0);
        break;
    case MODE_VBR_OLD:
        assert_int_equal(lame_set_VBR(gf, vbr_rh), 0);
        assert_int_equal(lame_set_VBR_quality(gf, setup->quality), 0);
        break;
    }
    if (lowpass_off)
        assert_int_equal(lame_set_lowpassfreq(gf, -1), 0);
    if (lame_init_params(gf) >= 0)
        rate = lame_get_out_samplerate(gf);
    lame_close(gf);
    return rate;
}

/** @brief A stereo CBR session at 128 kbps. */
static const struct encoder_setup stereo_cbr_128 = { MODE_CBR, 128, 0, 2 };

/** @brief One row of the table of rates a build accepts. */
struct accepted_rate {
    int     in;              /**< input sample rate, Hz */
    int     kbps;            /**< CBR bitrate */
    int     with_soxr;       /**< output rate with libsoxr, Hz */
    int     without_soxr;    /**< output rate without libsoxr, Hz; 0: rejected */
};

/**
 * @brief Checks the output rate that each build chooses at common bitrates,
 *        with the rate left to LAME.
 * @param state cmocka fixture state (unused).
 *
 * Without libsoxr, an MP3 input rate is kept, also where LAME with libsoxr
 * picks a lower rate for a low bitrate.
 */
static void
test_rates_a_build_accepts(LAME_UNUSED void **state)
{
    static const struct accepted_rate rows[] = {
        { 44100, 128, 44100, 44100 },
        { 44100, 32, 16000, 44100 },
        { 96000, 128, 48000, REJECTED },
        { 88200, 128, 48000, REJECTED }
    };
    size_t  i;

    for (i = 0; i < dimension_of(rows); ++i) {
        struct encoder_setup const setup = { MODE_CBR, rows[i].kbps, 0, 2 };
        int const got = output_rate_of(rows[i].in, 0, &setup, 0);
#ifdef HAVE_SOXR
        int const expected = rows[i].with_soxr;
#else
        int const expected = rows[i].without_soxr;
#endif

        if (got != expected)
            fail_msg("%d Hz, %d kbps: output rate %d, expected %d", rows[i].in, rows[i].kbps, got,
                     expected);
    }
}

/** @brief How many rates boundary_rates() collects. */
#define BOUNDARY_RATES (2 * 41 + 9 * 5)

/**
 * @brief Collects the input rates that the formula tests check: 4000 and
 *        8000 Hz with 20 Hz on each side, and each MP3 rate with 2 Hz on
 *        each side.
 * @param rates  receives the rates; room for @c BOUNDARY_RATES.
 * @return the number of rates.
 */
static size_t
boundary_rates(int rates[BOUNDARY_RATES])
{
    size_t  n = 0, i;
    int     d;

    for (d = -20; d <= 20; ++d) {
        rates[n++] = LOWEST_UPSAMPLED_RATE + d;
        rates[n++] = mp3_rates[0] + d;
    }
    for (i = 0; i < dimension_of(mp3_rates); ++i)
        for (d = -2; d <= 2; ++d)
            rates[n++] = mp3_rates[i] + d;
    assert_int_equal(n, BOUNDARY_RATES);
    return n;
}

#ifndef HAVE_SOXR

/**
 * @brief Tells whether a rate is a sample rate of MP3.
 * @param rate  a sample rate, Hz.
 * @return 1 if MP3 has @p rate, else 0.
 */
static int
is_mp3_rate(int rate)
{
    size_t  i;

    for (i = 0; i < dimension_of(mp3_rates); ++i)
        if (mp3_rates[i] == rate)
            return 1;
    return 0;
}

/**
 * @brief The output rate of a build without libsoxr.
 * @param in_rate   input sample rate, Hz.
 * @param out_rate  output sample rate asked for, Hz; 0 lets LAME choose.
 * @return @p in_rate if it is an MP3 rate and @p out_rate is 0 or
 *         @p in_rate, else @c REJECTED.
 */
static int
rate_without_soxr(int in_rate, int out_rate)
{
    return (out_rate == 0 || out_rate == in_rate) && is_mp3_rate(in_rate) ? in_rate : REJECTED;
}

/** @brief The highest input rate that the test without libsoxr checks one by one, Hz. */
#define HIGHEST_CHECKED_RATE 200000

/**
 * @brief Checks rate_without_soxr() against the library.
 * @param state cmocka fixture state (unused).
 *
 * Every input rate up to @c HIGHEST_CHECKED_RATE at 128 kbps with the rate
 * left to LAME, and the boundary rates with each MP3 rate asked for.
 */
static void
test_rate_formula(LAME_UNUSED void **state)
{
    int     rates[BOUNDARY_RATES];
    size_t  n = boundary_rates(rates), i, r;
    int     in;

    for (in = 1; in <= HIGHEST_CHECKED_RATE; ++in) {
        int const got = output_rate_of(in, 0, &stereo_cbr_128, 0);

        if (got != rate_without_soxr(in, 0))
            fail_msg("%d Hz: output rate %d, formula %d", in, got, rate_without_soxr(in, 0));
    }
    for (i = 0; i < n; ++i)
        for (r = 0; r < dimension_of(mp3_rates); ++r) {
            int const asked = mp3_rates[r];
            int const got = output_rate_of(rates[i], asked, &stereo_cbr_128, 0);

            if (got != rate_without_soxr(rates[i], asked))
                fail_msg("%d Hz, %d asked: output rate %d, formula %d", rates[i], asked, got,
                         rate_without_soxr(rates[i], asked));
        }
}

#else

/**
 * @brief Returns the highest MP3 rate that is not above a rate.
 * @param rate  a sample rate, Hz.
 * @return the MP3 rate, Hz. 0 when @p rate is below 8000.
 */
static int
highest_mp3_rate_up_to(int rate)
{
    int     found = 0;
    size_t  i;

    for (i = 0; i < dimension_of(mp3_rates); ++i)
        if (mp3_rates[i] <= rate)
            found = mp3_rates[i];
    return found;
}

/**
 * @brief Returns the lowest MP3 rate that is not below a rate.
 * @param rate  a sample rate, Hz.
 * @return the MP3 rate, Hz. 48000 when @p rate is above 48000.
 */
static int
lowest_mp3_rate_from(int rate)
{
    size_t  i;

    for (i = 0; i + 1 < dimension_of(mp3_rates); ++i)
        if (rate <= mp3_rates[i])
            return mp3_rates[i];
    return mp3_rates[dimension_of(mp3_rates) - 1];
}

/**
 * @brief The output rate LAME chooses with the lowpass off.
 * @param in_rate  input sample rate, Hz.
 * @return 8000 from @c LOWEST_UPSAMPLED_RATE up to 8000, the highest MP3 rate
 *         not above @p in_rate from there, @c REJECTED below
 *         @c LOWEST_UPSAMPLED_RATE.
 */
static int
rate_with_lowpass_off(int in_rate)
{
    if (in_rate < LOWEST_UPSAMPLED_RATE)
        return REJECTED;
    if (in_rate < mp3_rates[0])
        return mp3_rates[0];
    return highest_mp3_rate_up_to(in_rate);
}

/**
 * @brief The output rate LAME chooses from a lowpass.
 * @param lowpass  the lowpass, Hz, at most half of @p in_rate.
 * @param in_rate  input sample rate, Hz.
 * @return the rate for the lowpass, or the lowest MP3 rate not below
 *         @p in_rate if that is lower.
 */
static int
rate_for_lowpass(int lowpass, int in_rate)
{
    /* the highest lowpass for each rate, from the highest rate down */
    static const struct { int lowpass, rate; } steps[] = {
        { 15960, 44100 }, { 15250, 32000 }, { 11220, 24000 }, { 9970, 22050 },
        { 7230, 16000 }, { 5420, 12000 }, { 4510, 11025 }, { 3970, 8000 }
    };
    int     rate = highest_mp3_rate_up_to(in_rate);
    size_t  i;

    if (rate == 0)
        rate = lowest_mp3_rate_from(in_rate);
    for (i = 0; i < dimension_of(steps); ++i)
        if (lowpass <= steps[i].lowpass)
            rate = steps[i].rate;
    return in_rate < rate ? lowest_mp3_rate_from(in_rate) : rate;
}

/**
 * @brief Interpolates a lowpass between two VBR qualities.
 * @param lowpass  the lowpass, Hz, at the qualities 0 to 10.
 * @param q        the whole part of the quality, 0 to 9.
 * @param q_frac   the fraction of the quality.
 * @return the lowpass, Hz.
 */
static double
vbr_lowpass(const int lowpass[11], int q, float q_frac)
{
    double const a = lowpass[q], b = lowpass[q + 1], m = q_frac;

    return a + m * (b - a);
}

/**
 * @brief The rate LAME picks for a session whose lowpass is on.
 *
 * CBR without a bitrate rounds 97 percent of the input rate up to an MP3
 * rate. The new VBR takes the rate of its quality from a table, for a quality
 * of 6.5 or more and an input rate not below that rate. Every other session
 * takes the rate from its lowpass.
 *
 * @param in_rate  input sample rate, Hz.
 * @param setup    the bitrate mode and the channels.
 * @return the output rate, Hz, or @c REJECTED.
 */
static int
rate_with_lowpass(int in_rate, const struct encoder_setup *setup)
{
    /* the lowpass, Hz, of each CBR and ABR bitrate */
    static const struct { int kbps, lowpass; } by_bitrate[] = {
        { 8, 2000 }, { 16, 3700 }, { 24, 3900 }, { 32, 5500 }, { 40, 7000 }, { 48, 7500 },
        { 56, 10000 }, { 64, 11000 }, { 80, 13500 }, { 96, 15100 }, { 112, 15600 },
        { 128, 17000 }, { 160, 17500 }, { 192, 18600 }, { 224, 19400 }, { 256, 19700 },
        { 320, 20500 }
    };
    /* the new VBR: the rate of a range of qualities, and how the quality maps into it */
    static const struct { int rate; float q_lo, q_hi, t_lo, t_hi; } by_quality[] = {
        { 32000, 6.5f, 8.0f, 5.2f, 6.5f }, { 24000, 8.0f, 8.5f, 5.2f, 6.0f },
        { 22050, 8.5f, 9.01f, 5.2f, 6.5f }, { 16000, 9.01f, 9.4f, 4.9f, 6.5f },
        { 12000, 9.4f, 9.6f, 4.5f, 6.0f }, { 11025, 9.6f, 9.9f, 5.1f, 6.5f },
        { 8000, 9.9f, 10.f, 4.9f, 6.5f }
    };
    /* the lowpass, Hz, of the VBR qualities 0 to 10 */
    static const int vbr_new_lowpass[11] =
        { 24000, 19500, 18500, 18000, 17500, 17000, 16500, 15600, 15200, 7230, 3950 };
    static const int vbr_old_lowpass[11] =
        { 19500, 19000, 18600, 18000, 17500, 16000, 15600, 14900, 12500, 10000, 3950 };
    int     rate = 0, q = (int) setup->quality, lowpass;
    float   q_frac = setup->quality - q;
    double  lp = 0;
    size_t  i;

    if (setup->mode == MODE_CBR && setup->kbps == 0)
        rate = lowest_mp3_rate_from((int) (0.97 * in_rate));
    if (setup->mode == MODE_VBR_NEW) {
        float const qval = q + q_frac;

        for (i = 0; i < dimension_of(by_quality); ++i) {
            if (in_rate == by_quality[i].rate && qval < by_quality[i].q_lo) {
                double const d = (double) (qval / by_quality[i].q_lo) * by_quality[i].t_lo;

                q = (int) d;
                q_frac = d - q;
            }
            if (in_rate >= by_quality[i].rate
                && by_quality[i].q_lo <= qval && qval < by_quality[i].q_hi) {
                rate = by_quality[i].rate;
                break;
            }
        }
    }
    if (rate == 0) {
        switch (setup->mode) {
        case MODE_CBR:
        case MODE_ABR:
            for (i = 0; i < dimension_of(by_bitrate); ++i)
                if (by_bitrate[i].kbps == setup->kbps)
                    lp = by_bitrate[i].lowpass;
            assert_true(lp > 0);
            if (setup->channels == 1)
                lp *= 1.5;
            break;
        case MODE_VBR_NEW:
            lp = vbr_lowpass(vbr_new_lowpass, q, q_frac);
            break;
        case MODE_VBR_OLD:
            lp = vbr_lowpass(vbr_old_lowpass, q, q_frac);
            break;
        }
        lowpass = (int) lp;
        if (lowpass > in_rate / 2)
            lowpass = in_rate / 2;
        rate = rate_for_lowpass(lowpass, in_rate);
    }
    if (rate > in_rate && in_rate < LOWEST_UPSAMPLED_RATE)
        return REJECTED;
    return rate;
}

/**
 * @brief Checks rate_with_lowpass_off() and rate_with_lowpass() against the
 *        library, at the boundary rates.
 * @param state cmocka fixture state (unused).
 *
 * With the rate left to LAME: the formula with the lowpass off, and the
 * formula with the lowpass on in ten settings. With a rate asked for: it is
 * kept or the session is rejected, an input below @c LOWEST_UPSAMPLED_RATE is
 * never raised, and a rate not above the input's, or up to twice the input's,
 * is always accepted.
 */
static void
test_rate_formula(LAME_UNUSED void **state)
{
    static const struct encoder_setup setups[] = {
        { MODE_CBR, 0, 0, 2 }, { MODE_CBR, 32, 0, 2 }, { MODE_CBR, 128, 0, 2 },
        { MODE_CBR, 320, 0, 2 }, { MODE_CBR, 128, 0, 1 }, { MODE_ABR, 128, 0, 2 },
        { MODE_VBR_NEW, 0, 2, 2 }, { MODE_VBR_NEW, 0, 6.5f, 2 }, { MODE_VBR_NEW, 0, 9.5f, 2 },
        { MODE_VBR_OLD, 0, 4, 2 }
    };
    int     rates[BOUNDARY_RATES];
    size_t  n = boundary_rates(rates), i, s, r;

    for (i = 0; i < n; ++i) {
        int const in = rates[i];
        int     got = output_rate_of(in, 0, &stereo_cbr_128, 1);

        if (got != rate_with_lowpass_off(in))
            fail_msg("%d Hz, lowpass off: output rate %d, formula %d", in, got,
                     rate_with_lowpass_off(in));
        for (s = 0; s < dimension_of(setups); ++s) {
            got = output_rate_of(in, 0, &setups[s], 0);
            if (got != rate_with_lowpass(in, &setups[s]))
                fail_msg("%d Hz, setting %u: output rate %d, formula %d", in, (unsigned) s, got,
                         rate_with_lowpass(in, &setups[s]));
        }
        for (r = 0; r < dimension_of(mp3_rates); ++r) {
            int const asked = mp3_rates[r];

            got = output_rate_of(in, asked, &stereo_cbr_128, 0);
            if (got != REJECTED && got != asked)
                fail_msg("%d Hz, %d asked: output rate %d", in, asked, got);
            if (in < LOWEST_UPSAMPLED_RATE && asked > in && got != REJECTED)
                fail_msg("%d Hz, %d asked: raised", in, asked);
            if ((asked <= in || (in >= LOWEST_UPSAMPLED_RATE && asked <= 2 * in)) && got != asked)
                fail_msg("%d Hz, %d asked: rejected", in, asked);
        }
    }
}

#endif

/**
 * @brief Checks that a build without libsoxr keeps LAME's automatic VBR
 *        settings where the automatic choice keeps the input's rate.
 * @param state cmocka fixture state (unused).
 *
 * At 32 kHz, VBR quality 2 with the output rate left to LAME becomes VBR
 * quality 1 at 32 kHz: 2 / 6.5 * 5.2 = 1.6, in the table that
 * lame_init_params() uses for that choice. A caller who asks for 32 kHz gets
 * quality 2. Both builds must give 1 for the automatic choice, or the build
 * without libsoxr encodes differently where nothing is resampled.
 */
static void
test_kept_rate_keeps_automatic_vbr(LAME_UNUSED void **state)
{
    lame_global_flags *gf = lame_init();

    assert_non_null(gf);
    assert_int_equal(lame_set_in_samplerate(gf, 32000), 0);
    assert_int_equal(lame_set_VBR(gf, vbr_mtrh), 0);
    assert_int_equal(lame_set_VBR_q(gf, 2), 0);
    assert_int_equal(lame_init_params(gf), 0);
    assert_int_equal(lame_get_out_samplerate(gf), 32000);
    assert_int_equal(lame_get_VBR_q(gf), 1);
    lame_close(gf);

    gf = lame_init();
    assert_non_null(gf);
    assert_int_equal(lame_set_in_samplerate(gf, 32000), 0);
    assert_int_equal(lame_set_out_samplerate(gf, 32000), 0);
    assert_int_equal(lame_set_VBR(gf, vbr_mtrh), 0);
    assert_int_equal(lame_set_VBR_q(gf, 2), 0);
    assert_int_equal(lame_init_params(gf), 0);
    assert_int_equal(lame_get_VBR_q(gf), 2);
    lame_close(gf);
}

/** @brief Input samples per channel for the flush and length tests. */
#define NOISE_SAMPLES 40000
/** @brief Left and right white noise for the flush and length tests. */
static short int noise_l[NOISE_SAMPLES], noise_r[NOISE_SAMPLES];
/** @brief Output buffer for the flush and length tests; larger than any call needs. */
static unsigned char big_mp3buf[1 << 20];

/** @brief Fills #noise_l and #noise_r with white noise, the same every run. */
static void
fill_noise(void)
{
    unsigned int s = 1;
    int     i;

    for (i = 0; i < NOISE_SAMPLES; ++i) {
        s = s * 1103515245u + 12345u;
        noise_l[i] = (short int) (s >> 16);
        s = s * 1103515245u + 12345u;
        noise_r[i] = (short int) (s >> 16);
    }
}

/**
 * @brief Checks the buffer sizes that lame.h asks for, for every upsampling
 *        session that lame_init_params() accepts.
 * @param state cmocka fixture state (unused).
 *
 * The input rates include those for which libsoxr holds back the most input.
 * Each accepted session encodes white noise in calls of 1152 samples, with an
 * ID3v1 tag. No call may return more than 1.25 * n * out/in + 7200 bytes, and
 * the flush no more than 7200 bytes. Every setting up to twice the input rate
 * must be accepted. Without libsoxr, no setting may be accepted.
 */
static void
test_upsampled_flush_fits(LAME_UNUSED void **state)
{
    static const int in_rates[] = { 4000, 5416, 7350, 7886, 8000, 9542, 11025, 16000, 22050, 33075 };
    static const int out_rates[] = { 8000, 11025, 12000, 16000, 22050, 24000, 32000, 44100, 48000 };
    static const int kbps_mpeg1[] = { 32, 64, 96, 128, 160, 192, 224, 256, 320 };
    static const int kbps_mpeg2[] = { 8, 32, 64, 96, 128, 160 };
    size_t  a, b, k;
    int     accepted = 0;

    fill_noise();
    for (a = 0; a < dimension_of(in_rates); ++a)
        for (b = 0; b < dimension_of(out_rates); ++b) {
            int const in = in_rates[a], out = out_rates[b];
            double const ratio = (double) out / in;
            int const mpeg1 = out >= 32000;
            size_t const nk = mpeg1 ? dimension_of(kbps_mpeg1) : dimension_of(kbps_mpeg2);
            int const total = (int) (8 * 1152 / ratio) + 1500;

            if (out <= in)
                continue;
            for (k = 0; k < nk; ++k) {
                int const kbps = mpeg1 ? kbps_mpeg1[k] : kbps_mpeg2[k];
                lame_global_flags *gf = open_session(in, out, kbps, 1);
                int     pos, n;

                if (gf == NULL) {
#ifdef HAVE_SOXR
                    if (ratio <= 2)
                        fail_msg("%d Hz to %d Hz at %d kbps: rejected, up to 2 times is always accepted",
                                 in, out, kbps);
#endif
                    continue;
                }
                accepted++;
                for (pos = 0; pos < total; pos += 1152) {
                    int const m = total - pos < 1152 ? total - pos : 1152;
                    int const limit = (int) (1.25 * m * ratio + 7200);

                    n = lame_encode_buffer(gf, noise_l + pos, noise_r + pos, m, big_mp3buf,
                                           sizeof big_mp3buf);
                    if (n < 0 || n > limit)
                        fail_msg("%d Hz to %d Hz at %d kbps: an encode call returned %d, the limit is %d",
                                 in, out, kbps, n, limit);
                }
                n = lame_encode_flush(gf, big_mp3buf, sizeof big_mp3buf);
                if (n < 0 || n > 7200)
                    fail_msg("%d Hz to %d Hz at %d kbps: the flush returned %d bytes", in, out, kbps, n);
                lame_close(gf);
            }
        }
#ifdef HAVE_SOXR
    assert_true(accepted > 0);
#else
    assert_int_equal(accepted, 0);
#endif
}

/**
 * @brief Checks that a resampled stream holds the input's length, at the
 *        output rate.
 * @param state cmocka fixture state (unused).
 *
 * The stream's length is its frames, less the encoder delay and the padding
 * that LAME reports. For @p in input samples it must be in * out / in, to
 * one sample.
 */
static void
test_resampled_length(LAME_UNUSED void **state)
{
    static const struct {
        int     in, out, kbps;
    } pairs[] = {
        { 44100, 44100, 128 },
#ifdef HAVE_SOXR
        { 22050, 44100, 128 },
        { 8000, 16000, 64 },
        { 4000, 48000, 96 },
        { 48000, 16000, 64 },
        { 44100, 32000, 128 },
#endif
    };
    size_t  i;

    fill_noise();
    for (i = 0; i < dimension_of(pairs); ++i) {
        lame_global_flags *gf = open_session(pairs[i].in, pairs[i].out, pairs[i].kbps, 0);
        int const in_samples = NOISE_SAMPLES - 7;
        double const expected = (double) in_samples * pairs[i].out / pairs[i].in;
        int     pos, n, frames, length;

        assert_non_null(gf);
        for (pos = 0; pos < in_samples; pos += 1000) {
            int const m = in_samples - pos < 1000 ? in_samples - pos : 1000;
            n = lame_encode_buffer(gf, noise_l + pos, noise_r + pos, m, big_mp3buf, sizeof big_mp3buf);
            assert_true(n >= 0);
        }
        assert_true(lame_encode_flush(gf, big_mp3buf, sizeof big_mp3buf) >= 0);
        frames = lame_get_frameNum(gf);
        length = frames * lame_get_framesize(gf) - lame_get_encoder_delay(gf)
            - lame_get_encoder_padding(gf);
        lame_close(gf);
        if (fabs(length - expected) > 1)
            fail_msg("%d Hz to %d Hz: the stream holds %d samples, expected %.1f", pairs[i].in,
                     pairs[i].out, length, expected);
    }
}

/**
 * @brief Checks that equal rates encode on the pass-through path.
 */
static void
test_equal_rates_encode(LAME_UNUSED void **state)
{
    assert_true(encode_across(44100, 44100) > 0);
}

/**
 * @brief Runs the resampling-decision tests.
 * @return the number of failed tests.
 */
int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_decision_is_exact),
        cmocka_unit_test(test_near_equal_rates_encode),
        cmocka_unit_test(test_equal_rates_encode),
        cmocka_unit_test(test_rates_a_build_accepts),
        cmocka_unit_test(test_rate_formula),
        cmocka_unit_test(test_kept_rate_keeps_automatic_vbr),
        cmocka_unit_test(test_upsampled_flush_fits),
        cmocka_unit_test(test_resampled_length)
    };

    return cmocka_run_group_tests(tests, NULL, NULL);
}

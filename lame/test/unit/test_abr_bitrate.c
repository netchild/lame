/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for the average bitrate of ABR (libmp3lame/quantize.c).
 *
 * ABR counts the bits that recent frames left unused or used too many, and
 * corrects the next frames by them. The tests encode simple tones and silence
 * and check the bitrate of the stream and the limits of that count. The count
 * is internal, so the test links the static archive.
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

/** The samples per channel of one encode call. */
#define CALL_SAMPLES 1152

/** The size of the buffer for the output of one call. */
#define CALL_BYTES LAME_MAXMP3BUFFER

/** The seconds after which the bitrate has to be settled. */
#define SETTLE_SECONDS 3

/** The peak of the signals. */
#define PEAK 12000

/** The length of one pulse in samples. */
#define PULSE_SAMPLES 8

/** What an encoder gets as input. */
typedef enum {
    SILENCE,
    SAWTOOTH,                /**< needs more bits than an average frame has */
    SLOW_PULSES              /**< leaves bits unused */
} signal_shape;

/** One encoder and the position in its signal. */
typedef struct {
    lame_t  gf;
    int     rate;
    long    pos;             /**< samples per channel encoded so far */
} abr_encoder;

/**
 * @brief Sets up a stereo ABR encoder.
 *
 * @param e    receives the encoder.
 * @param rate the sample rate of input and output in Hz.
 * @param kbps the average bitrate to ask for.
 */
static void
start(abr_encoder * e, int rate, int kbps)
{
    memset(e, 0, sizeof *e);
    e->rate = rate;
    e->gf = lame_init();
    assert_non_null(e->gf);
    assert_int_equal(lame_set_in_samplerate(e->gf, rate), 0);
    assert_int_equal(lame_set_out_samplerate(e->gf, rate), 0);
    assert_int_equal(lame_set_num_channels(e->gf, 2), 0);
    assert_int_equal(lame_set_bWriteVbrTag(e->gf, 0), 0);
    assert_int_equal(lame_set_VBR(e->gf, vbr_abr), 0);
    assert_int_equal(lame_set_VBR_mean_bitrate_kbps(e->gf, kbps), 0);
    assert_true(lame_init_params(e->gf) >= 0);
}

/**
 * @brief Encodes one block of a signal. The two channels have different tones.
 *
 * @param e     the encoder.
 * @param shape the signal.
 * @param out   receives the output, CALL_BYTES bytes.
 * @return the bytes of the output.
 */
static int
encode_block(abr_encoder * e, signal_shape shape, unsigned char *out)
{
    static const int tone_hz[2] = { 110, 147 };
    static const int pulse_hz[2] = { 20, 23 };
    short   pcm[2][CALL_SAMPLES];
    int     i, ch, n;

    for (ch = 0; ch < 2; ch++) {
        int const period = e->rate / (shape == SAWTOOTH ? tone_hz[ch] : pulse_hz[ch]);

        for (i = 0; i < CALL_SAMPLES; i++) {
            int const phase = (int) ((e->pos + i) % period);

            switch (shape) {
            case SAWTOOTH:
                pcm[ch][i] = (short) (2 * PEAK * phase / period - PEAK);
                break;
            case SLOW_PULSES:
                pcm[ch][i] = phase < PULSE_SAMPLES ? PEAK : 0;
                break;
            default:
                pcm[ch][i] = 0;
            }
        }
    }
    e->pos += CALL_SAMPLES;
    n = lame_encode_buffer(e->gf, pcm[0], pcm[1], CALL_SAMPLES, out, CALL_BYTES);
    assert_true(n >= 0);
    return n;
}

/**
 * @brief Encodes some seconds of a signal.
 *
 * @param e       the encoder.
 * @param shape   the signal.
 * @param seconds how long.
 * @return the average bitrate of the output in kbps.
 */
static double
encode_seconds(abr_encoder * e, signal_shape shape, int seconds)
{
    static unsigned char out[CALL_BYTES];
    int const calls = seconds * e->rate / CALL_SAMPLES;
    double  bytes = 0;
    int     i;

    for (i = 0; i < calls; i++) {
        bytes += encode_block(e, shape, out);
    }
    return bytes * 8 * e->rate / ((double) calls * CALL_SAMPLES) / 1000;
}

/**
 * @brief Checks that a signal that needs many bits and one that needs few both
 *        get the bitrate that was asked for.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_output_meets_the_bitrate(LAME_UNUSED void **state)
{
    static const struct {
        signal_shape shape;
        int     rate, kbps;
    } cases[] = {
        {SAWTOOTH, 44100, 128}, {SAWTOOTH, 44100, 192}, {SAWTOOTH, 48000, 160},
        {SAWTOOTH, 22050, 64}, {SLOW_PULSES, 44100, 128}, {SLOW_PULSES, 48000, 160}
    };
    size_t  k;

    for (k = 0; k < dimension_of(cases); k++) {
        abr_encoder e;
        double  kbps;

        start(&e, cases[k].rate, cases[k].kbps);
        (void) encode_seconds(&e, cases[k].shape, SETTLE_SECONDS);
        kbps = encode_seconds(&e, cases[k].shape, 10);
        print_message("signal %d, %d Hz, %d kbps: %.1f kbps\n", (int) cases[k].shape, cases[k].rate,
                      cases[k].kbps, kbps);
        assert_true(kbps > cases[k].kbps * 0.95);
        assert_true(kbps < cases[k].kbps * 1.05);
        lame_close(e.gf);
    }
}

/**
 * @brief Checks that silence saves up at most the bits of about one second,
 *        and that the music after it uses them up again.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_silence_saves_a_limited_credit(LAME_UNUSED void **state)
{
    int const kbps = 128;
    abr_encoder e;
    int     credit;
    double  after;

    start(&e, 44100, kbps);
    assert_int_equal(e.gf->internal_flags->sv_enc.abr_credit, 0);
    (void) encode_seconds(&e, SILENCE, 5);
    credit = e.gf->internal_flags->sv_enc.abr_credit;
    assert_true(credit > kbps * 1000 / 2);
    assert_true(credit < kbps * 1000 * 5 / 4);
    (void) encode_seconds(&e, SILENCE, 10);
    assert_int_equal(e.gf->internal_flags->sv_enc.abr_credit, credit);

    (void) encode_seconds(&e, SAWTOOTH, SETTLE_SECONDS);
    after = encode_seconds(&e, SAWTOOTH, 10);
    print_message("after silence: credit %d bits, then %.1f kbps\n", credit, after);
    assert_true(after > kbps * 0.95);
    assert_true(after < kbps * 1.05);
    lame_close(e.gf);
}

/**
 * @brief Checks that a new title of an album keeps the credit of the title
 *        before.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_new_bitstream_keeps_the_credit(LAME_UNUSED void **state)
{
    static unsigned char out[CALL_BYTES];
    abr_encoder e;
    int     credit;

    start(&e, 44100, 128);
    (void) encode_seconds(&e, SILENCE, 2);
    assert_true(lame_encode_flush_nogap(e.gf, out, (int) sizeof out) >= 0);
    credit = e.gf->internal_flags->sv_enc.abr_credit;
    assert_true(credit > 0);
    assert_int_equal(lame_init_bitstream(e.gf), 0);
    assert_int_equal(e.gf->internal_flags->sv_enc.abr_credit, credit);
    lame_close(e.gf);
}

/**
 * @brief Checks that two encoders that take turns do not change the output of
 *        each other.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_encoders_do_not_share_the_credit(LAME_UNUSED void **state)
{
    static unsigned char alone_out[CALL_BYTES], turn_out[CALL_BYTES], other_out[CALL_BYTES];
    abr_encoder alone, turn, other;
    int     i, total = 0;

    start(&alone, 44100, 128);
    start(&turn, 44100, 128);
    start(&other, 44100, 192);
    for (i = 0; i < 100; i++) {
        int const n = encode_block(&alone, SAWTOOTH, alone_out);

        (void) encode_block(&other, i % 20 < 10 ? SILENCE : SAWTOOTH, other_out);
        assert_int_equal(encode_block(&turn, SAWTOOTH, turn_out), n);
        assert_memory_equal(turn_out, alone_out, (size_t) n);
        total += n;
    }
    assert_true(total > 0);
    lame_close(alone.gf);
    lame_close(turn.gf);
    lame_close(other.gf);
}

/** @brief Runs the tests of the average bitrate. */
int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_output_meets_the_bitrate),
        cmocka_unit_test(test_silence_saves_a_limited_credit),
        cmocka_unit_test(test_new_bitstream_keeps_the_credit),
        cmocka_unit_test(test_encoders_do_not_share_the_credit),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

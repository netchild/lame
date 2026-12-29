/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for the bits that a CBR frame uses (libmp3lame/quantize.c).
 *
 * The tests encode a triangle wave, whose noise soon is below the masking
 * thresholds, and read the bits that each granule uses from the side
 * information of the stream.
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

/** The samples per channel of one encode call. */
#define CALL_SAMPLES 1152

/** The number of encode calls, about 5 s at 44.1 kHz. */
#define CALLS 200

/** The first frames, in which the reservoir fills. */
#define SETTLE_FRAMES 20

/** The peak of the signal. */
#define PEAK 12000

/** The bytes of the header and the side information of an MPEG-1 stereo frame. */
#define HEAD_BYTES (4 + 32)

/** The bits of the side information of one granule and channel in MPEG-1. */
#define GRANULE_INFO_BITS 59

/** The most bits that a granule and channel can use, part2_3_length has 12 bits. */
#define CHANNEL_MAX_BITS 4095

/** The most bits that the encoder gives to both channels of a granule. */
#define GRANULE_MAX_BITS 7680

/** The buffer of a decoder in bits with MDB_DEFAULT: the largest frame of the
    format. */
#define DECODER_BUFFER_BITS (8 * 1440)

/** What the frames of a stream use. */
typedef struct {
    int     frames;
    double  percent;         /**< used bits after SETTLE_FRAMES */
    int     max_main_data_begin; /**< the largest use of the reservoir in bytes */
} stream_use;

/** The output of one encode. */
static unsigned char stream[CALLS * CALL_SAMPLES * 2];

/**
 * @brief Reads an unsigned number from a bit field.
 *
 * @param p    the bytes.
 * @param pos  the first bit.
 * @param bits the number of bits.
 * @return the number.
 */
static int
read_bits(unsigned char const *p, int pos, int bits)
{
    int     value = 0;

    for (; bits > 0; bits--, pos++) {
        value = value * 2 + ((p[pos / 8] >> (7 - pos % 8)) & 1);
    }
    return value;
}

/**
 * @brief Encodes a triangle wave, with a different tone in each channel, to a CBR
 *        stream at 44.1 kHz.
 *
 * @param kbps         the bitrate.
 * @param quality      the quality setting, 0 to 9.
 * @param no_reservoir 1 to switch the bit reservoir off.
 * @return the bytes of the stream.
 */
static size_t
encode_triangle(int kbps, int quality, int no_reservoir)
{
    static const int period[2] = { 401, 300 };
    short   pcm[2][CALL_SAMPLES];
    size_t  bytes = 0;
    int     call, ch, i, n;
    lame_t  gf = lame_init();

    assert_non_null(gf);
    assert_int_equal(lame_set_in_samplerate(gf, 44100), 0);
    assert_int_equal(lame_set_out_samplerate(gf, 44100), 0);
    assert_int_equal(lame_set_num_channels(gf, 2), 0);
    assert_int_equal(lame_set_bWriteVbrTag(gf, 0), 0);
    assert_int_equal(lame_set_VBR(gf, vbr_off), 0);
    assert_int_equal(lame_set_brate(gf, kbps), 0);
    assert_int_equal(lame_set_quality(gf, quality), 0);
    assert_int_equal(lame_set_disable_reservoir(gf, no_reservoir), 0);
    assert_int_equal(lame_set_strict_ISO(gf, MDB_DEFAULT), 0);
    assert_true(lame_init_params(gf) >= 0);
    for (call = 0; call < CALLS; call++) {
        for (ch = 0; ch < 2; ch++) {
            for (i = 0; i < CALL_SAMPLES; i++) {
                int const phase = (call * CALL_SAMPLES + i) % period[ch];

                int const rising = phase * 2 < period[ch];
                int const x = 4 * PEAK * phase / period[ch];

                pcm[ch][i] = (short) (rising ? x - PEAK : 3 * PEAK - x);
            }
        }
        n = lame_encode_buffer(gf, pcm[0], pcm[1], CALL_SAMPLES, stream + bytes,
                               (int) (sizeof stream - bytes));
        assert_true(n >= 0);
        bytes += (size_t) n;
    }
    lame_close(gf);
    return bytes;
}

/**
 * @brief Reads the side information of all frames and checks the limits of
 *        the format.
 *
 * @param bytes the bytes of the stream.
 * @param kbps  the bitrate.
 * @return what the frames use.
 */
static stream_use
read_stream(size_t bytes, int kbps)
{
    stream_use use = { 0, 0, 0 };
    double  used = 0, offered = 0;
    size_t  pos = 0;

    while (pos + HEAD_BYTES <= bytes) {
        unsigned char const *const frame = stream + pos;
        unsigned char const *const side = frame + 4;
        int const length = 144000 * kbps / 44100 + read_bits(frame, 22, 1);
        int const main_data_begin = read_bits(side, 0, 9);
        int     gr, ch, sum = 0;

        assert_int_equal(read_bits(frame, 0, 16), 0xfffb);
        for (gr = 0; gr < 2; gr++) {
            int     granule = 0;

            for (ch = 0; ch < 2; ch++) {
                int const bits = read_bits(side, 20 + (2 * gr + ch) * GRANULE_INFO_BITS, 12);

                assert_true(bits <= CHANNEL_MAX_BITS);
                granule += bits;
            }
            assert_true(granule <= GRANULE_MAX_BITS);
            sum += granule;
        }
        assert_true(sum <= (length - HEAD_BYTES + main_data_begin) * 8);
        /* 8: this frame can be a byte longer than the one before it */
        assert_true((length + main_data_begin) * 8 <= DECODER_BUFFER_BITS + 8);
        if (main_data_begin > use.max_main_data_begin) {
            use.max_main_data_begin = main_data_begin;
        }
        if (use.frames >= SETTLE_FRAMES) {
            used += sum;
            offered += (length - HEAD_BYTES) * 8;
        }
        use.frames++;
        pos += (size_t) length;
    }
    assert_true(use.frames > CALLS - SETTLE_FRAMES);
    use.percent = 100 * used / offered;
    return use;
}

/**
 * @brief Checks that little of a frame is padding, with and without a
 *        reservoir.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_frames_use_their_bits(LAME_UNUSED void **state)
{
    static const struct {
        int     kbps, quality, no_reservoir;
    } cases[] = {
        {320, 2, 0}, {320, 3, 0}, {320, 5, 0}, {256, 3, 0},
        {320, 3, 1}, {256, 3, 1}, {192, 3, 0}
    };
    size_t  k;

    for (k = 0; k < sizeof cases / sizeof cases[0]; k++) {
        size_t const bytes = encode_triangle(cases[k].kbps, cases[k].quality, cases[k].no_reservoir);
        stream_use const use = read_stream(bytes, cases[k].kbps);

        print_message("%d kbps, quality %d%s: %.1f %% used, reservoir up to %d bytes\n",
                      cases[k].kbps, cases[k].quality,
                      cases[k].no_reservoir ? ", no reservoir" : "", use.percent,
                      use.max_main_data_begin);
        assert_true(use.percent > 98);
        assert_int_equal(use.max_main_data_begin == 0, cases[k].no_reservoir);
    }
}

/** @brief Runs the tests of the bits of CBR frames. */
int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_frames_use_their_bits),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

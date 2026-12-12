/**
 * @file
 * @ingroup unit_tests
 * @brief Tests the frontend's own resampling (@c frontend/get_audio.c).
 *
 * Where the output rate is more than 2 times the input rate, or the input
 * rate is below 4000 Hz and the output rate is left to LAME, the frontend
 * resamples the input itself. The library then gets the input at the output
 * rate. The tests read input files through @c init_infile() and
 * @c get_audio_float(), as @c lame does: the rates, the lengths, the input
 * formats and --nogap. In a build without libsoxr, one test checks that the
 * frontend leaves the rate to the library.
 *
 * The helpers of the reader are static. So the test compiles @c get_audio.c
 * directly, as @c test_get_audio_float.c does.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

/* The reader is independent of the bundled MP3 decoder, so compile
   get_audio.c's core reader without those code paths - see the note in
   test_get_audio_aiff.c, which does the same for the same reason. */
#undef HAVE_MPG123

#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <setjmp.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <cmocka.h>

#include <stdlib.h>

#include "test_bytes.h"

/* the code under test (pulls in the static helpers) */
#include "get_audio.c"

/** @brief The most samples per channel that one test reads. */
#define MAX_OUT (48000 * 2)
/** @brief The size of a WAVE file's header as write_input() writes it. */
#define WAVE_HEADER_BYTES 44
/** @brief The level of the impulse in the input files. */
#define IMPULSE 20000


/** @brief The gain write_input() gives the samples of a floating point file. */
static float float_gain = 1.0f;

/** @brief The kinds of input file write_input() writes. */
enum input_kind { WAVE_16_BIT, WAVE_FLOAT, RAW_16_BIT };

/**
 * @brief Writes an input file.
 *
 * @param path      the file name.
 * @param kind      the file format.
 * @param rate      the sample rate in the WAVE header.
 * @param channels  1 or 2.
 * @param left      the first channel.
 * @param right     the second channel. Not read for one channel.
 * @param frames    the number of samples per channel.
 */
static void
write_input(char const *path, enum input_kind kind, int rate, int channels, short const *left,
            short const *right, int frames)
{
    int const bytes_per_sample = kind == WAVE_FLOAT ? 4 : 2;
    uint32_t const data = (uint32_t) (frames * channels * bytes_per_sample);
    FILE   *f = fopen(path, "wb");
    int     i, ch;

    assert_non_null(f);
    if (kind != RAW_16_BIT) {
        unsigned char h[WAVE_HEADER_BYTES];
        memcpy(h, "RIFF", 4);
        put_le(h + 4, 36 + data, 4);
        memcpy(h + 8, "WAVEfmt ", 8);
        put_le(h + 16, 16, 4);
        put_le(h + 20, kind == WAVE_FLOAT ? 3 : 1, 2);  /* IEEE float or PCM */
        put_le(h + 22, (uint32_t) channels, 2);
        put_le(h + 24, (uint32_t) rate, 4);
        put_le(h + 28, (uint32_t) (rate * channels * bytes_per_sample), 4);
        put_le(h + 32, (uint32_t) (channels * bytes_per_sample), 2);
        put_le(h + 34, (uint32_t) (8 * bytes_per_sample), 2);
        memcpy(h + 36, "data", 4);
        put_le(h + 40, data, 4);
        assert_int_equal(fwrite(h, 1, sizeof h, f), sizeof h);
    }
    for (i = 0; i < frames; ++i)
        for (ch = 0; ch < channels; ++ch) {
            short const s = ch == 0 ? left[i] : right[i];
            unsigned char b[4];
            if (kind == WAVE_FLOAT) {
                float const v = float_gain * (float) s / 32768.0f;
                uint32_t bits;
                memcpy(&bits, &v, sizeof bits);
                put_le(b, bits, 4);
            }
            else
                put_le(b, (uint32_t) (uint16_t) s, 2);
            assert_int_equal(fwrite(b, 1, (size_t) bytes_per_sample, f), (size_t) bytes_per_sample);
        }
    assert_int_equal(fclose(f), 0);
}

/**
 * @brief Fills a channel with silence and one impulse.
 *
 * @param x       the channel.
 * @param n       the number of samples.
 * @param at      the impulse's position.
 * @param level   the impulse's level.
 */
static void
impulse(short *x, int n, int at, short level)
{
    memset(x, 0, (size_t) n * sizeof(*x));
    x[at] = level;
}

/** @brief An input of at most two seconds at 16 kHz, one channel. */
static short in_l[32000];
/** @brief The second channel of the input. */
static short in_r[32000];

#ifdef HAVE_SOXR

/** @brief The left channel of what read_through() read. */
static float out_l[MAX_OUT];
/** @brief The right channel of what read_through() read. */
static float out_r[MAX_OUT];
/** @brief A second read, for comparisons. */
static float other_l[MAX_OUT], other_r[MAX_OUT];

/**
 * @brief Reads input files through the frontend's reader, as @c lame does.
 *
 * The first file's reader comes before @c lame_init_params(), the others
 * after it, and each but the last is told that the next file continues it.
 * Raw input has one channel, at the rate that -s gave.
 *
 * @param paths     the input files.
 * @param files     the number of files.
 * @param out_rate  the output rate, as --resample gives it; 0 leaves it to
 *                  LAME.
 * @param lib_rate  receives the input rate the library got.
 * @param left      receives the first channel.
 * @param right     receives the second channel.
 * @return the number of samples per channel that were read.
 */
static int
read_through(char const *const *paths, int files, int out_rate, int *lib_rate, float *left,
             float *right)
{
    lame_t  gfp = lame_init();
    int     total = 0, i;

    assert_non_null(gfp);
    assert_int_equal(lame_set_out_samplerate(gfp, out_rate), 0);
    if (frontend_config.reader.input_format == sf_raw) {
        /* as -s and -m m set them */
        assert_int_equal(lame_set_in_samplerate(gfp, frontend_config.reader.input_samplerate), 0);
        assert_int_equal(lame_set_num_channels(gfp, 1), 0);
    }
    for (i = 0; i < files; ++i) {
        audio_reader *const r = init_infile(gfp, paths[i]);
        assert_non_null(r);
        if (i == 0) {
            assert_int_equal(lame_init_params(gfp), 0);
            *lib_rate = lame_get_in_samplerate(gfp);
        }
        if (i + 1 < files)
            input_continues_in_next_file(r);
        assert_int_equal(input_is_float(r), 1);
        for (;;) {
            float   buffer[2][FRAME_BUFFER_SAMPLES];
            int     n;
            /* NaN in every sample that the reader leaves alone */
            memset(buffer, 0xff, sizeof buffer);
            n = get_audio_float(r, gfp, buffer);
            assert_true(n >= 0);
            if (n == 0)
                break;
            assert_true(n <= lame_get_framesize(gfp));
            assert_true(total + n <= MAX_OUT);
            memcpy(left + total, buffer[0], (size_t) n * sizeof(float));
            memcpy(right + total, buffer[1], (size_t) n * sizeof(float));
            total += n;
        }
        close_infile(r);
    }
    lame_close(gfp);
    return total;
}

/**
 * @brief Returns the position of the largest magnitude.
 *
 * @param x  the samples.
 * @param n  the number of samples.
 * @return the index.
 */
static int
peak_at(float const *x, int n)
{
    int     i, at = 0;
    for (i = 1; i < n; ++i)
        if (fabsf(x[i]) > fabsf(x[at]))
            at = i;
    return at;
}

/**
 * @brief Checks which rate pairs the frontend resamples.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_which_pairs(void **state)
{
    static const struct {
        int     in, out, decode, analysis;
        sound_file_format format;
        int     want;
    } cases[] = {
        { 8000, 48000, 0, 0, sf_wave, 48000 },
        { 16000, 44100, 0, 0, sf_wave, 44100 },
        { 22050, 48000, 0, 0, sf_wave, 48000 },
        { 16000, 32000, 0, 0, sf_wave, 0 },     /* exactly 2 times: the library */
        { 22050, 44100, 0, 0, sf_wave, 0 },
        { 44100, 8000, 0, 0, sf_wave, 0 },      /* down: the library */
        { 3999, 0, 0, 0, sf_wave, 8000 },       /* below 4 kHz, rate left to LAME */
        { 4000, 0, 0, 0, sf_wave, 0 },
        { 3000, 16000, 0, 0, sf_wave, 16000 },
        { 8000, 48000, 1, 0, sf_wave, 0 },      /* --decode */
        { 8000, 48000, 0, 0, sf_mp3, 48000 },   /* MPEG input encoded by lame */
        { 8000, 48000, 0, 1, sf_mp3, 0 },       /* MPEG input in the analyzer */
        { 8000, 48000, 0, 1, sf_wave, 48000 },  /* PCM input in the analyzer */
    };
    size_t  c;
    (void) state;
    for (c = 0; c < sizeof cases / sizeof cases[0]; ++c) {
        lame_t  gfp = lame_init();
        assert_non_null(gfp);
        assert_int_equal(lame_set_out_samplerate(gfp, cases[c].out), 0);
        assert_int_equal(lame_set_decode_only(gfp, cases[c].decode), 0);
        assert_int_equal(lame_set_analysis(gfp, cases[c].analysis), 0);
        frontend_config.reader.input_format = cases[c].format;
        if (frontend_output_rate(gfp, cases[c].in) != cases[c].want)
            fail_msg("case %u, %d Hz to %d Hz: %d, expected %d", (unsigned) c, cases[c].in,
                     cases[c].out, frontend_output_rate(gfp, cases[c].in), cases[c].want);
        lame_close(gfp);
    }
}

/**
 * @brief Checks the position of an impulse and the length of the input at
 *        the output rate.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_impulse_and_length(void **state)
{
    static const struct {
        int     in, out, channels, want;
    } cases[] = {
        { 8000, 48000, 1, 48000 },
        { 16000, 44100, 2, 44100 },
        { 3000, 0, 1, 8000 },
    };
    static char const path[] = "test_frontend_resample_a.wav";
    char const *paths[1];
    size_t  c;
    (void) state;
    paths[0] = path;
    for (c = 0; c < sizeof cases / sizeof cases[0]; ++c) {
        int const frames = cases[c].in;     /* one second */
        int const at = frames / 3;
        double const ratio = (double) cases[c].want / cases[c].in;
        int     rate = 0, n, peak;

        impulse(in_l, frames, at, IMPULSE);
        impulse(in_r, frames, at, -IMPULSE);
        write_input(path, WAVE_16_BIT, cases[c].in, cases[c].channels, in_l, in_r, frames);
        n = read_through(paths, 1, cases[c].out, &rate, out_l, out_r);
        assert_int_equal(rate, cases[c].want);
        if (fabs(n - frames * ratio) > 1)
            fail_msg("%d Hz to %d Hz: %d samples, expected %.1f", cases[c].in, cases[c].want, n,
                     frames * ratio);
        peak = peak_at(out_l, n);
        if (fabs(peak - at * ratio) > 1)
            fail_msg("%d Hz to %d Hz: the impulse is at %d, expected %.1f", cases[c].in,
                     cases[c].want, peak, at * ratio);
        if (cases[c].channels == 2) {
            assert_int_equal(peak_at(out_r, n), peak);
            assert_true(out_l[peak] > 0 && out_r[peak] < 0);
        }
        else {
            int     i;
            for (i = 0; i < n; ++i)
                assert_true(out_r[i] == 0.0f);
        }
    }
    remove(path);
}

/**
 * @brief Checks that integer and floating point input give the same
 *        samples, and that a mono input gives the samples of the same channel
 *        in a stereo input.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_formats_and_channels_agree(void **state)
{
    static char const path[] = "test_frontend_resample_b.wav";
    char const *paths[1];
    int const frames = 8000;
    int     rate = 0, n, m, i;
    unsigned int s = 1;
    (void) state;
    paths[0] = path;
    for (i = 0; i < frames; ++i) {
        s = s * 1103515245u + 12345u;
        in_l[i] = (short) (s >> 16);
        in_r[i] = (short) -in_l[i];
    }
    write_input(path, WAVE_16_BIT, 8000, 2, in_l, in_r, frames);
    n = read_through(paths, 1, 48000, &rate, out_l, out_r);
    write_input(path, WAVE_FLOAT, 8000, 2, in_l, in_r, frames);
    m = read_through(paths, 1, 48000, &rate, other_l, other_r);
    assert_int_equal(m, n);
    assert_memory_equal(other_l, out_l, (size_t) n * sizeof(float));
    assert_memory_equal(other_r, out_r, (size_t) n * sizeof(float));
    write_input(path, WAVE_16_BIT, 8000, 1, in_l, in_r, frames);
    m = read_through(paths, 1, 48000, &rate, other_l, other_r);
    assert_int_equal(m, n);
    assert_memory_equal(other_l, out_l, (size_t) n * sizeof(float));
    remove(path);
}

/**
 * @brief Checks that an input shorter than one frame keeps its length.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_shorter_than_a_frame(void **state)
{
    static char const path[] = "test_frontend_resample_c.wav";
    char const *paths[1];
    int     rate = 0, n;
    (void) state;
    paths[0] = path;
    impulse(in_l, 100, 50, IMPULSE);
    write_input(path, WAVE_16_BIT, 8000, 1, in_l, in_r, 100);
    n = read_through(paths, 1, 48000, &rate, out_l, out_r);
    assert_int_equal(n, 600);
    assert_int_equal(peak_at(out_l, n), 300);
    remove(path);
}

/**
 * @brief Checks that the samples above full scale are counted in the input,
 *        before resampling.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_above_full_scale_before_resampling(void **state)
{
    static char const path[] = "test_frontend_resample_j.wav";
    lame_t  gfp = lame_init();
    audio_reader *r;
    int const frames = 4000;
    (void) state;
    memset(in_l, 0, (size_t) frames * sizeof(in_l[0]));
    memset(in_r, 0, (size_t) frames * sizeof(in_r[0]));
    in_l[1000] = IMPULSE;
    in_l[2000] = -IMPULSE;
    in_r[3000] = IMPULSE;
    float_gain = 2.0f;          /* the impulses reach 1.22 */
    write_input(path, WAVE_FLOAT, 8000, 2, in_l, in_r, frames);
    float_gain = 1.0f;
    assert_non_null(gfp);
    assert_int_equal(lame_set_out_samplerate(gfp, 48000), 0);
    r = init_infile(gfp, path);
    assert_non_null(r);
    assert_int_equal(lame_init_params(gfp), 0);
    for (;;) {
        float   buffer[2][FRAME_BUFFER_SAMPLES];
        int const n = get_audio_float(r, gfp, buffer);
        assert_true(n >= 0);
        if (n == 0)
            break;
    }
    assert_int_equal(samples_above_full_scale(r), 3);
    close_infile(r);
    lame_close(gfp);
    remove(path);
}

/**
 * @brief Checks that a chunk after the samples of a WAVE file is not read as
 *        samples.
 *
 * The reader stops at the input's own sample count, not at the count the
 * library gets at the output rate.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_chunk_after_the_samples(void **state)
{
    static char const path[] = "test_frontend_resample_i.wav";
    static unsigned char const chunk[16] = { 'L', 'I', 'S', 'T', 8, 0, 0, 0,
        0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f };
    char const *paths[1];
    int const frames = 800;
    int     rate = 0, n, i;
    FILE   *f;
    (void) state;
    paths[0] = path;
    memset(in_l, 0, (size_t) frames * sizeof(in_l[0]));
    write_input(path, WAVE_16_BIT, 8000, 1, in_l, in_r, frames);
    f = fopen(path, "ab");
    assert_non_null(f);
    assert_int_equal(fwrite(chunk, 1, sizeof chunk, f), sizeof chunk);
    assert_int_equal(fclose(f), 0);
    n = read_through(paths, 1, 48000, &rate, out_l, out_r);
    assert_int_equal(n, frames * 6);
    for (i = 0; i < n; ++i)
        if (out_l[i] != 0.0f)
            fail_msg("sample %d is %g, the input is silent", i, (double) out_l[i]);
    remove(path);
}

/**
 * @brief Checks that two files read with --nogap give the samples of one
 *        file that holds both.
 *
 * The impulse sits just before the joint, so its resampled output reaches
 * into the second file. The same holds for raw input whose rate comes from
 * -s, which the library replaces with the output rate after the first file.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_nogap_joins(void **state)
{
    static char const whole[] = "test_frontend_resample_d.wav";
    static char const first[] = "test_frontend_resample_e.wav";
    static char const second[] = "test_frontend_resample_f.wav";
    char const *paths[2];
    int const frames = 8000, joint = 3000;
    int     rate = 0, n, m, raw;
    (void) state;
    impulse(in_l, frames, joint - 10, IMPULSE);
    for (raw = 0; raw < 2; ++raw) {
        enum input_kind const kind = raw ? RAW_16_BIT : WAVE_16_BIT;
        int const in_rate = raw ? 3000 : 8000;
        int const out_rate = raw ? 0 : 48000;
        if (raw) {
            frontend_config.reader.input_format = sf_raw;
            frontend_config.reader.input_samplerate = in_rate;
        }
        write_input(whole, kind, in_rate, 1, in_l, in_r, frames);
        write_input(first, kind, in_rate, 1, in_l, in_r, joint);
        write_input(second, kind, in_rate, 1, in_l + joint, in_r, frames - joint);
        paths[0] = whole;
        n = read_through(paths, 1, out_rate, &rate, out_l, out_r);
        paths[0] = first;
        paths[1] = second;
        m = read_through(paths, 2, out_rate, &rate, other_l, other_r);
        if (m != n)
            fail_msg("%s: two files give %d samples, one gives %d", raw ? "raw" : "WAVE", m, n);
        assert_memory_equal(other_l, out_l, (size_t) n * sizeof(float));
        frontend_config = frontend_config_defaults;
    }
    remove(whole);
    remove(first);
    remove(second);
}

/**
 * @brief Checks that a second --nogap file at another rate is rejected.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_nogap_needs_one_rate(void **state)
{
    static char const first[] = "test_frontend_resample_g.wav";
    static char const second[] = "test_frontend_resample_h.wav";
    lame_t  gfp = lame_init();
    audio_reader *r;
    (void) state;
    impulse(in_l, 1000, 10, IMPULSE);
    write_input(first, WAVE_16_BIT, 8000, 1, in_l, in_r, 1000);
    write_input(second, WAVE_16_BIT, 11025, 1, in_l, in_r, 1000);
    assert_non_null(gfp);
    assert_int_equal(lame_set_out_samplerate(gfp, 48000), 0);
    r = init_infile(gfp, first);
    assert_non_null(r);
    assert_int_equal(lame_init_params(gfp), 0);
    input_continues_in_next_file(r);
    close_infile(r);
    assert_null(init_infile(gfp, second));
    assert_null(frontend_resampler.soxr);
    lame_close(gfp);
    remove(first);
    remove(second);
}

#else

/**
 * @brief Checks that a build without libsoxr leaves the rate to the library,
 *        which rejects it.
 *
 * @param state cmocka fixture state (unused).
 */
static void
test_without_soxr(void **state)
{
    static char const path[] = "test_frontend_resample_a.wav";
    lame_t  gfp = lame_init();
    audio_reader *r;
    (void) state;
    impulse(in_l, 1000, 10, IMPULSE);
    write_input(path, WAVE_16_BIT, 8000, 1, in_l, in_r, 1000);
    assert_non_null(gfp);
    assert_int_equal(lame_set_out_samplerate(gfp, 48000), 0);
    r = init_infile(gfp, path);
    assert_non_null(r);
    assert_int_equal(input_is_float(r), 0);
    assert_int_equal(lame_get_in_samplerate(gfp), 8000);
    assert_int_equal(lame_init_params(gfp), -1);
    close_infile(r);
    lame_close(gfp);
    remove(path);
}

#endif

/**
 * @brief Resets what a test leaves behind when it fails part way: the
 *        frontend's configuration, a resampler kept for --nogap, and the gain
 *        of floating point files.
 *
 * @param state cmocka fixture state (unused).
 * @return 0.
 */
static int
reset_state(void **state)
{
    (void) state;
#ifdef HAVE_SOXR
    delete_frontend_resampler();
#endif
    frontend_config = frontend_config_defaults;
    float_gain = 1.0f;
    return 0;
}

/**
 * @brief Runs the tests of the frontend's resampling.
 * @return the number of failed tests.
 */
int
main(void)
{
    const struct CMUnitTest tests[] = {
#ifdef HAVE_SOXR
        cmocka_unit_test_teardown(test_which_pairs, reset_state),
        cmocka_unit_test_teardown(test_impulse_and_length, reset_state),
        cmocka_unit_test_teardown(test_formats_and_channels_agree, reset_state),
        cmocka_unit_test_teardown(test_shorter_than_a_frame, reset_state),
        cmocka_unit_test_teardown(test_chunk_after_the_samples, reset_state),
        cmocka_unit_test_teardown(test_above_full_scale_before_resampling, reset_state),
        cmocka_unit_test_teardown(test_nogap_joins, reset_state),
        cmocka_unit_test_teardown(test_nogap_needs_one_rate, reset_state),
#else
        cmocka_unit_test_teardown(test_without_soxr, reset_state),
#endif
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

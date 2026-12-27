/**
 * @file
 * @ingroup unit_tests
 * @brief Unit tests for the FFTs of the psychoacoustic model.
 *
 * Every output line is compared with a sum over the samples in double
 * precision, for the long and the three short blocks, for both channels and
 * for every form of the transform that the build has and the CPU can run. The
 * reference is written in this file from the definition of the transform and
 * shares no code or table with fft.c.
 */

#ifdef HAVE_CONFIG_H
# include <config.h>
#endif

#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <cmocka.h>

#include "lame.h"
#include "machine.h"
#include "encoder.h"
#include "util.h"
#include "fft.h"
#include "test_cpu_probe.h"

/** Largest accepted error, relative to the root of the energy of all lines. */
#define MAX_REL_ERROR 5e-7

/** Samples before the first block, so that a block can start anywhere. */
#define LEAD 16

/** Value around the output, to catch stray writes. */
#define SENTINEL 12345.0f

/** The input signals. */
enum signal {
    SIG_IMPULSE,
    SIG_CONSTANT,
    SIG_ALTERNATING,
    SIG_SINE,
    SIG_TWO_SINES,
    SIG_NOISE,
    SIG_COUNT
};

/** The forms of the transform. */
static const struct {
    const char *name;
    vector_impl_t impl;
} forms[] = {
    { "C", VECTOR_IMPL_NONE },
#if defined( HAVE_SSE2_INTRINSICS )
    { "SSE2", VECTOR_IMPL_SSE2 },
#endif
#if defined( HAVE_AVX2_INTRINSICS )
    { "AVX2", VECTOR_IMPL_AVX2 },
#endif
};

/** The number of forms. */
#define FORM_COUNT ((int) (sizeof forms / sizeof forms[0]))

/**
 * @brief Checks whether the CPU can run a form.
 *
 * @param form  the index into #forms.
 * @return 1 if it can, 0 if not.
 */
static int
form_runs(LAME_UNUSED int form)
{
#if defined( HAVE_AVX2_INTRINSICS )
    if (forms[form].impl == VECTOR_IMPL_AVX2) {
        return have_avx2();
    }
#endif
    return 1;
}

/**
 * @brief Fills the samples of one channel.
 *
 * @param s    receives them.
 * @param len  the number of samples.
 * @param sig  the signal.
 */
static void
make_signal(sample_t *s, int len, enum signal sig)
{
    uint32_t seed = 1;
    int i;

    for (i = 0; i < len; i++) {
        double v = 0;

        switch (sig) {
        case SIG_IMPULSE:
            v = i % 256 == 100 ? 30000 : 0;
            break;
        case SIG_CONSTANT:
            v = 10000;
            break;
        case SIG_ALTERNATING:
            v = i & 1 ? 20000 : -20000;
            break;
        case SIG_SINE:
            v = 20000 * sin(0.33 * i);
            break;
        case SIG_TWO_SINES:
            v = 20000 * sin(0.0123 * i) + 0.5 * sin(2.1 * i);
            break;
        default:
            seed = seed * 1664525u + 1013904223u;
            v = (double) (seed >> 16) - 32768;
            break;
        }
        s[i] = (sample_t) v;
    }
}

/**
 * @brief The definition of the transform: Re(X[k]) - Im(X[k]) of the windowed
 *        samples, with a Blackman window for the long block and a Hann window
 *        for the short one.
 *
 * @param s  the samples.
 * @param n  the length.
 * @param x  receives the n lines.
 */
static void
reference(sample_t const *s, int n, double *x)
{
    static double wave[BLKSIZE], in[BLKSIZE];
    double const turn = 2 * 3.14159265358979323846;
    int i, k;

    for (i = 0; i < n; i++) {
        double const t = turn * (i + 0.5) / n;
        double const w = n == BLKSIZE ? 0.42 - 0.5 * cos(t) + 0.08 * cos(2 * t)
                                      : 0.5 - 0.5 * cos(t);

        in[i] = s[i] * w;
        wave[i] = cos(turn * i / n) + sin(turn * i / n);
    }
    for (k = 0; k < n; k++) {
        double sum = 0;

        for (i = 0; i < n; i++) {
            sum += in[i] * wave[i * k % n];
        }
        x[k] = sum;
    }
}

/**
 * @brief The error of a transform.
 *
 * @param x    its lines.
 * @param ref  the lines of the reference.
 * @param n    their number.
 * @return the root of the energy of the differences, relative to that of the
 *         reference.
 */
static double
rel_error(FLOAT const *x, double const *ref, int n)
{
    double err = 0, all = 0;
    int k;

    for (k = 0; k < n; k++) {
        double const d = x[k] - ref[k];

        err += d * d;
        all += ref[k] * ref[k];
    }
    return sqrt(err / all);
}

/**
 * @brief Creates the part of an encoder that the transforms need.
 *
 * @param impl  the vector routines to use.
 * @return the encoder; the caller frees it.
 */
static lame_internal_flags *
make_encoder(vector_impl_t impl)
{
    lame_internal_flags *gfc = calloc(1, sizeof *gfc);

    assert_non_null(gfc);
    gfc->vector_impl = impl;
    init_fft(gfc);
    return gfc;
}

/** @brief Every form gives the lines of the reference for every signal. */
static void
test_lines(LAME_UNUSED void **state)
{
    static sample_t samples[2][LEAD + 2 * BLKSIZE];
    static FLOAT out[BLKSIZE + 2], out_s[5][BLKSIZE_s];
    static double ref[BLKSIZE];
    int form, sig, chn, b, k;

    for (form = 0; form < FORM_COUNT; form++) {
        lame_internal_flags *gfc;

        if (!form_runs(form)) {
            print_message("the CPU cannot run the %s form\n", forms[form].name);
            continue;
        }
        gfc = make_encoder(forms[form].impl);
        for (sig = 0; sig < SIG_COUNT; sig++) {
            /* another signal in the other channel, and another alignment */
            sample_t const *buffer[2];

            make_signal(samples[0], LEAD + 2 * BLKSIZE, (enum signal) sig);
            make_signal(samples[1], LEAD + 2 * BLKSIZE, (enum signal) ((sig + 1) % SIG_COUNT));
            buffer[0] = samples[0] + sig;
            buffer[1] = samples[1] + sig + 3;
            for (chn = 0; chn < 2; chn++) {
                double err;

                out[0] = out[BLKSIZE + 1] = SENTINEL;
                fft_long(gfc, out + 1, chn, buffer);
                reference(buffer[chn], BLKSIZE, ref);
                err = rel_error(out + 1, ref, BLKSIZE);
                if (!(err < MAX_REL_ERROR)) {
                    fail_msg("%s, long block, signal %d, channel %d: error %g", forms[form].name,
                             sig, chn, err);
                }
                assert_true(out[0] == SENTINEL && out[BLKSIZE + 1] == SENTINEL);

                for (k = 0; k < BLKSIZE_s; k++) {
                    out_s[0][k] = out_s[4][k] = SENTINEL;
                }
                fft_short(gfc, out_s + 1, chn, buffer);
                for (b = 0; b < 3; b++) {
                    reference(buffer[chn] + 192 * (b + 1), BLKSIZE_s, ref);
                    err = rel_error(out_s[b + 1], ref, BLKSIZE_s);
                    if (!(err < MAX_REL_ERROR)) {
                        fail_msg("%s, short block %d, signal %d, channel %d: error %g",
                                 forms[form].name, b, sig, chn, err);
                    }
                }
                for (k = 0; k < BLKSIZE_s; k++) {
                    assert_true(out_s[0][k] == SENTINEL && out_s[4][k] == SENTINEL);
                }
            }
        }
        free(gfc);
    }
}

/** @brief Each set of vector routines selects its own form. */
static void
test_forms_differ(LAME_UNUSED void **state)
{
    int i, j;

    for (i = 0; i < FORM_COUNT; i++) {
        for (j = 0; j < i; j++) {
            lame_internal_flags *a = make_encoder(forms[i].impl);
            lame_internal_flags *b = make_encoder(forms[j].impl);

            if (a->fft_real == b->fft_real) {
                fail_msg("%s and %s use the same routine", forms[i].name, forms[j].name);
            }
            free(a);
            free(b);
        }
    }
}

/** @brief The comparison reports one line that is off by 1/100000 of the total. */
static void
test_error_is_found(LAME_UNUSED void **state)
{
    static sample_t samples[BLKSIZE];
    static FLOAT out[BLKSIZE];
    static double ref[BLKSIZE];
    double all = 0;
    int k;

    make_signal(samples, BLKSIZE, SIG_NOISE);
    reference(samples, BLKSIZE, ref);
    for (k = 0; k < BLKSIZE; k++) {
        out[k] = (FLOAT) ref[k];
        all += ref[k] * ref[k];
    }
    assert_true(rel_error(out, ref, BLKSIZE) < MAX_REL_ERROR);
    out[BLKSIZE - 1] += (FLOAT) (1e-5 * sqrt(all));
    assert_false(rel_error(out, ref, BLKSIZE) < MAX_REL_ERROR);
}

int
main(void)
{
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(test_lines),
        cmocka_unit_test(test_forms_differ),
        cmocka_unit_test(test_error_is_found),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}

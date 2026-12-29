/**
 * @file
 * @ingroup unit_tests
 * @brief Writes the fields of WAVE and AIFF test inputs, and hands the bytes
 *        to the reader as a stream.
 *
 * Each field is stored byte by byte in the order of its format, so an input
 * has the same bytes on big-endian and little-endian hosts.
 */
#ifndef LAME_TEST_BYTES_H
#define LAME_TEST_BYTES_H

#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <cmocka.h>

/** @brief The size of a canonical WAVE header with a 16 byte fmt chunk. */
#define WAVE_HEADER_BYTES 44
/** @brief The format tag of PCM samples in a WAVE header. */
#define WAVE_TAG_PCM 1
/** @brief The format tag of IEEE float samples in a WAVE header. */
#define WAVE_TAG_FLOAT 3

/**
 * @brief Stores a field, least significant byte first.
 * @param p  where to store the field.
 * @param v  the value of the field.
 * @param n  the width of the field in bytes.
 */
static inline void
put_le(unsigned char *p, uint32_t v, int n)
{
    int     i;

    for (i = 0; i < n; ++i)
        p[i] = (unsigned char) (v >> (8 * i));
}

/**
 * @brief Stores a field, most significant byte first.
 * @param p  where to store the field.
 * @param v  the value of the field.
 * @param n  the width of the field in bytes.
 */
static inline void
put_be(unsigned char *p, uint32_t v, int n)
{
    int     i;

    for (i = 0; i < n; ++i)
        p[i] = (unsigned char) (v >> (8 * (n - 1 - i)));
}

/**
 * @brief Writes a canonical WAVE header to a file.
 * @param f                 the file.
 * @param tag               ::WAVE_TAG_PCM or ::WAVE_TAG_FLOAT.
 * @param channels          the number of channels.
 * @param rate              the sample rate in Hz.
 * @param bytes_per_sample  the size of one sample.
 * @param data              the size of the data chunk in bytes.
 */
static inline void
write_wave_header(FILE *f, int tag, int channels, int rate, int bytes_per_sample, uint32_t data)
{
    unsigned char h[WAVE_HEADER_BYTES];

    memcpy(h, "RIFF", 4);
    put_le(h + 4, WAVE_HEADER_BYTES - 8 + data, 4);
    memcpy(h + 8, "WAVEfmt ", 8);
    put_le(h + 16, 16, 4);
    put_le(h + 20, (uint32_t) tag, 2);
    put_le(h + 22, (uint32_t) channels, 2);
    put_le(h + 24, (uint32_t) rate, 4);
    put_le(h + 28, (uint32_t) (rate * channels * bytes_per_sample), 4);
    put_le(h + 32, (uint32_t) (channels * bytes_per_sample), 2);
    put_le(h + 34, (uint32_t) (8 * bytes_per_sample), 2);
    memcpy(h + 36, "data", 4);
    put_le(h + 40, data, 4);
    assert_int_equal(fwrite(h, 1, sizeof h, f), sizeof h);
}

/**
 * @brief Writes @p bytes to a temporary stream and rewinds it.
 * @param bytes  the bytes.
 * @param n      the number of bytes.
 * @return an open temporary stream, positioned at its start.
 */
static inline FILE *
bytes_stream(const unsigned char *bytes, size_t n)
{
    FILE   *f = tmpfile();

    assert_non_null(f);
    if (n > 0)
        assert_int_equal(fwrite(bytes, 1, n, f), n);
    rewind(f);
    return f;
}

#endif /* LAME_TEST_BYTES_H */

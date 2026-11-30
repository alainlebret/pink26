/*
Copyright pink26 contributors (2026)

This software is an image processing library whose purpose is to be
used primarily for research and teaching.

This software is governed by the CeCILL  license under French law and
abiding by the rules of distribution of free software. You can  use,
modify and/ or redistribute the software under the terms of the CeCILL
license as circulated by CEA, CNRS and INRIA at the following URL
"http://www.cecill.info".

As a counterpart to the access to the source code and  rights to copy,
modify and redistribute granted by the license, users are provided only
with a limited warranty  and the software's author,  the holder of the
economic rights,  and the successive licensors  have only  limited
liability.

In this respect, the user's attention is drawn to the risks associated
with loading,  using,  modifying and/or developing or reproducing the
software by the user in light of its specific status of free software,
that may mean  that it is complicated to manipulate,  and  that  also
therefore means  that it is reserved for developers  and  experienced
professionals having in-depth computer knowledge. Users are therefore
encouraged to load and test the software's suitability as regards their
requirements in conditions enabling the security of their systems and/or
data to be ensured and,  more generally, to use and operate it in the
same conditions as regards security.

The fact that you are presently reading this means that you have had
knowledge of the CeCILL license. You don't have to accept the License,
but note that nothing other than this License grants you permission
to use, propagate or modify any covered work.
*/

/*
 * Reader of the Pink image formats (see pink26/pgm.h for the format).
 *
 * Unlike Pink's readimage(), this reader treats its input as untrusted:
 * every header field is validated, every announced size is checked for
 * overflow and against the bytes actually present before any allocation,
 * and the data section is never read past its end. It is fuzzed
 * (tests/fuzz/fuzz_pgm_read.c) and compared with Pink (tests/oracle/).
 *
 * Reading proceeds in three steps: parse the header (magic number,
 * comments, dimensions, maximum value), check the size, decode the pixels
 * (raw little-endian or ASCII).
 */

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cnum.h"
#include <pink26/pgm.h>

enum {
    /* Longest accepted header line, terminator excluded. Real headers are a
       few dozen bytes (Pink itself reads lines with a 10000-byte buffer);
       the bound keeps the line buffer on the stack. */
    P26_MAX_HEADER_LINE = 4096,
    /* Room for one ASCII pixel value, terminating NUL included. */
    P26_ASCII_VALUE_CAPACITY = 64,
    /* Largest maximum value of an 8-bit image; above it, PGM data is 16-bit. */
    P26_MAX_U8_VALUE = 255,
    /* A dimension line holds rs, cs and optionally ds; a fourth value would
       be a number of bands. */
    P26_MAX_DIMENSION_WORDS = 3
};

/* Read position in the input buffer. */
typedef struct {
    const uint8_t *bytes;
    size_t length;
    size_t position; /* index of the next byte to read */
} byte_cursor;

/* What the magic number "P<code>" announces. */
typedef struct {
    char code;
    p26_dtype dtype;
    int is_ascii;
} pink_format;

static const pink_format PINK_FORMATS[] = {
    {'2', P26_U8, 1},  /* P2: ASCII uint8 */
    {'5', P26_U8, 0},  /* P5: raw uint8 */
    {'7', P26_U8, 0},  /* P7: obsolete Pink variant of P5 for 3D images */
    {'8', P26_I32, 0}, /* P8: raw int32 */
    {'B', P26_I32, 1}, /* PB: ASCII int32 */
    {'9', P26_F32, 0}, /* P9: raw float */
    {'A', P26_F32, 1}, /* PA: ASCII float */
    {'C', P26_F64, 0}, /* PC: raw double */
    {'D', P26_F64, 1}, /* PD: ASCII double */
};

/* Everything the header says about the image. */
typedef struct {
    pink_format format;
    int ndim;
    p26_index shape[P26_MAX_NDIM]; /* NumPy order */
    long long max_value;           /* meaningful for 8-bit formats only */
    double voxel[P26_MAX_NDIM];
} pink_header;

static int is_blank(int c)
{
    return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == '\v' || c == '\f';
}

/* ---- Header ---------------------------------------------------------- */

/*
 * Copies the next header line (up to '\n') into line, without the '\n' and
 * without leading or trailing blanks; the trailing blanks include the '\r'
 * of a "\r\n" line end. line must hold P26_MAX_HEADER_LINE + 1 bytes.
 * what names the expected line in error messages.
 */
static p26_status read_header_line(byte_cursor *cursor, char *line, const char *what)
{
    size_t start = cursor->position;
    size_t end = start;
    while (end < cursor->length && cursor->bytes[end] != '\n')
        end++;
    if (end >= cursor->length)
        return p26_fail(P26_E_FORMAT, "truncated header: no line for %s", what);
    if (end - start > P26_MAX_HEADER_LINE)
        return p26_fail(P26_E_FORMAT, "header line for %s longer than %d bytes", what,
                        P26_MAX_HEADER_LINE);

    size_t first = start;
    size_t last = end; /* one past the last kept byte */
    while (last > first && is_blank(cursor->bytes[last - 1]))
        last--;
    while (first < last && is_blank(cursor->bytes[first]))
        first++;
    memcpy(line, cursor->bytes + first, last - first);
    line[last - first] = '\0';
    cursor->position = end + 1;
    return P26_OK;
}

/*
 * Splits line in place into blank-separated words. Stores pointers to the
 * first max_words words in words[] and returns the total number of words,
 * which may exceed max_words (so that callers can reject extra words).
 */
static int split_words(char *line, char **words, int max_words)
{
    int count = 0;
    char *p = line;
    while (*p != '\0') {
        while (*p != '\0' && is_blank((unsigned char)*p))
            p++;
        if (*p == '\0')
            break;
        if (count < max_words)
            words[count] = p;
        count++;
        while (*p != '\0' && !is_blank((unsigned char)*p))
            p++;
        if (*p != '\0')
            *p++ = '\0';
    }
    return count;
}

/* Returns 1 if the whole of text is a decimal integer within long long. */
static int parse_integer(const char *text, long long *value)
{
    char *end;
    errno = 0;
    *value = strtoll(text, &end, 10);
    return text[0] != '\0' && *end == '\0' && errno == 0;
}

/* Returns 1 if the whole of text is a real number (C locale). */
static int parse_real(const p26_cnum *numeric_ctx, const char *text, double *value)
{
    char *end;
    *value = p26_cnum_strtod(numeric_ctx, text, &end);
    /* errno is not checked: ERANGE on underflow is harmless, and overflow
       gives inf, which callers accept for pixels and reject for voxel sizes. */
    return text[0] != '\0' && *end == '\0';
}

/*
 * Applies a "#xdim v", "#ydim v" or "#zdim v" comment to voxel. Other
 * comments, and invalid or non-positive sizes, are ignored as Pink does.
 */
static void parse_voxel_size_comment(const p26_cnum *numeric_ctx, const char *line,
                                     double voxel[P26_MAX_NDIM])
{
    static const char *const keys[P26_MAX_NDIM] = {"#xdim", "#ydim", "#zdim"};
    for (int axis = 0; axis < P26_MAX_NDIM; axis++) {
        size_t key_length = strlen(keys[axis]);
        if (strncmp(line, keys[axis], key_length) != 0 ||
            !is_blank((unsigned char)line[key_length]))
            continue;
        const char *text = line + key_length;
        while (is_blank((unsigned char)*text))
            text++;
        double size;
        if (parse_real(numeric_ctx, text, &size) && isfinite(size) && size > 0.0)
            voxel[axis] = size;
        return;
    }
}

static p26_status parse_magic_line(const char *line, pink_format *format)
{
    if (line[0] == 'P' && line[1] != '\0' && line[2] == '\0') {
        size_t count = sizeof PINK_FORMATS / sizeof PINK_FORMATS[0];
        for (size_t entry = 0; entry < count; entry++) {
            if (PINK_FORMATS[entry].code == line[1]) {
                *format = PINK_FORMATS[entry];
                return P26_OK;
            }
        }
    }
    return p26_fail(P26_E_FORMAT, "bad magic number '%.16s'", line);
}

/*
 * "rs cs" (2D) or "rs cs ds" (3D). The file lists the sizes from x to z;
 * the shape is stored slowest axis first (NumPy order), hence reversed.
 */
static p26_status parse_dimensions_line(char *line, pink_header *header)
{
    char *words[P26_MAX_DIMENSION_WORDS + 1];
    int count = split_words(line, words, P26_MAX_DIMENSION_WORDS + 1);
    if (count > P26_MAX_DIMENSION_WORDS)
        return p26_fail(P26_E_UNSUPPORTED, "multi-band images are not supported");
    if (count < 2)
        return p26_fail(P26_E_FORMAT, "dimension line needs 2 or 3 values");

    header->ndim = count;
    header->shape[2] = 1; /* stays 1 for a 2D image */
    for (int axis = 0; axis < count; axis++) {
        long long size;
        if (!parse_integer(words[axis], &size) || size <= 0)
            return p26_fail(P26_E_FORMAT, "invalid dimension '%s'", words[axis]);
        header->shape[count - 1 - axis] = (p26_index)size;
    }
    return P26_OK;
}

/*
 * The maximum value matters only for 8-bit formats, where it must be in
 * 1..255 (larger values mean 16-bit PGM). Pink writes 4294967295 or 0 for
 * the other formats; pink26 does not check it there.
 */
static p26_status parse_max_value_line(char *line, const pink_format *format, long long *max_value)
{
    *max_value = P26_MAX_U8_VALUE;
    if (format->dtype != P26_U8)
        return P26_OK;

    char *words[1];
    if (split_words(line, words, 1) != 1 || !parse_integer(words[0], max_value))
        return p26_fail(P26_E_FORMAT, "invalid maximum value line");
    if (*max_value > P26_MAX_U8_VALUE)
        return p26_fail(P26_E_UNSUPPORTED, "maximum value %lld: only 8-bit data is supported",
                        *max_value);
    if (*max_value <= 0)
        return p26_fail(P26_E_FORMAT, "maximum value %lld must be positive", *max_value);
    return P26_OK;
}

/* Parses the four parts of the header; leaves cursor on the first data byte. */
static p26_status read_header(const p26_cnum *numeric_ctx, byte_cursor *cursor, pink_header *header)
{
    char line[P26_MAX_HEADER_LINE + 1];
    p26_status status;

    status = read_header_line(cursor, line, "the magic number");
    if (status != P26_OK)
        return status;
    status = parse_magic_line(line, &header->format);
    if (status != P26_OK)
        return status;

    /* Comment lines come before the dimensions; the first other line is
       the dimension line. */
    for (int axis = 0; axis < P26_MAX_NDIM; axis++)
        header->voxel[axis] = 1.0;
    for (;;) {
        status = read_header_line(cursor, line, "dimensions");
        if (status != P26_OK)
            return status;
        if (line[0] != '#')
            break;
        parse_voxel_size_comment(numeric_ctx, line, header->voxel);
    }
    status = parse_dimensions_line(line, header);
    if (status != P26_OK)
        return status;

    status = read_header_line(cursor, line, "the maximum value");
    if (status != P26_OK)
        return status;
    return parse_max_value_line(line, &header->format, &header->max_value);
}

/*
 * Rejects data shorter than announced, before anything is allocated. An
 * ASCII value takes at least one byte, so an ASCII file needs at least one
 * byte per pixel: a tiny file announcing a huge image is rejected here.
 */
static p26_status check_data_is_present(const pink_header *header, const byte_cursor *cursor,
                                        p26_index pixel_count, size_t byte_count)
{
    size_t remaining = cursor->length - cursor->position;
    if (header->format.is_ascii) {
        if ((uint64_t)pixel_count > (uint64_t)remaining)
            return p26_fail(P26_E_FORMAT,
                            "truncated data: %lld values announced, only %zu bytes left",
                            (long long)pixel_count, remaining);
    } else if (byte_count > remaining) {
        return p26_fail(P26_E_FORMAT, "truncated data: %zu bytes expected, only %zu present",
                        byte_count, remaining);
    }
    return P26_OK;
}

/* ---- Raw data -------------------------------------------------------- */

/* Assembling the value from its bytes reads little-endian data correctly on
   any host, whatever its own byte order. */
static inline uint32_t load_u32_little_endian(const uint8_t *bytes)
{
    return (uint32_t)bytes[0] | ((uint32_t)bytes[1] << 8) | ((uint32_t)bytes[2] << 16) |
           ((uint32_t)bytes[3] << 24);
}

static inline uint64_t load_u64_little_endian(const uint8_t *bytes)
{
    uint64_t value = 0;
    for (int k = 7; k >= 0; k--)
        value = (value << 8) | bytes[k];
    return value;
}

/* Two's complement interpretation of 32 bits. Converting an out-of-range
   uint32_t to int32_t with a cast is implementation-defined (C11 6.3.1.3),
   so values above INT32_MAX are computed instead: ~bits = -value - 1. */
static inline int32_t int32_from_bits(uint32_t bits)
{
    if (bits > (uint32_t)INT32_MAX)
        return -(int32_t)(~bits) - 1;
    return (int32_t)bits;
}

static p26_status decode_raw_little_endian(const uint8_t *source, p26_image *image,
                                           p26_index pixel_count)
{
    switch (image->dtype) {
    case P26_U8:
        memcpy(image->data, source, (size_t)pixel_count);
        break;
    case P26_I32: {
        int32_t *pixels = image->data;
        for (p26_index i = 0; i < pixel_count; i++, source += sizeof(int32_t))
            pixels[i] = int32_from_bits(load_u32_little_endian(source));
        break;
    }
    case P26_F32: {
        float *pixels = image->data;
        for (p26_index i = 0; i < pixel_count; i++, source += sizeof(float)) {
            uint32_t bits = load_u32_little_endian(source);
            memcpy(&pixels[i], &bits, sizeof bits); /* reinterpret the IEEE 754 bits */
        }
        break;
    }
    case P26_F64: {
        double *pixels = image->data;
        for (p26_index i = 0; i < pixel_count; i++, source += sizeof(double)) {
            uint64_t bits = load_u64_little_endian(source);
            memcpy(&pixels[i], &bits, sizeof bits);
        }
        break;
    }
    default:
        return p26_fail(P26_E_TYPE, "unknown data type");
    }
    return P26_OK;
}

/* ---- ASCII data ------------------------------------------------------ */

/* Copies the next blank-separated word of the data section into word
   (P26_ASCII_VALUE_CAPACITY bytes). index numbers the value in messages. */
static p26_status next_ascii_word(byte_cursor *cursor, char *word, p26_index index)
{
    while (cursor->position < cursor->length && is_blank(cursor->bytes[cursor->position]))
        cursor->position++;
    size_t length = 0;
    while (cursor->position < cursor->length && !is_blank(cursor->bytes[cursor->position])) {
        if (length + 1 >= P26_ASCII_VALUE_CAPACITY)
            return p26_fail(P26_E_FORMAT, "ASCII value %lld is too long", (long long)index);
        word[length++] = (char)cursor->bytes[cursor->position++];
    }
    if (length == 0)
        return p26_fail(P26_E_FORMAT, "truncated ASCII data: missing value %lld", (long long)index);
    word[length] = '\0';
    return P26_OK;
}

/* Parses word as pixel i of image, checking that it fits the pixel type
   (and max_value for 8-bit data). */
static p26_status store_ascii_value(const p26_cnum *numeric_ctx, const char *word, p26_index i,
                                    long long max_value, p26_image *image)
{
    if (image->dtype == P26_F32 || image->dtype == P26_F64) {
        double value;
        if (!parse_real(numeric_ctx, word, &value))
            return p26_fail(P26_E_FORMAT, "invalid number '%s' at value %lld", word, (long long)i);
        if (image->dtype == P26_F32)
            ((float *)image->data)[i] = (float)value;
        else
            ((double *)image->data)[i] = value;
        return P26_OK;
    }

    long long value;
    if (!parse_integer(word, &value))
        return p26_fail(P26_E_FORMAT, "invalid integer '%s' at value %lld", word, (long long)i);
    if (image->dtype == P26_U8) {
        if (value < 0 || value > max_value)
            return p26_fail(P26_E_FORMAT, "value %lld at index %lld outside 0..%lld", value,
                            (long long)i, max_value);
        ((uint8_t *)image->data)[i] = (uint8_t)value;
    } else {
        if (value < INT32_MIN || value > INT32_MAX)
            return p26_fail(P26_E_FORMAT, "value %lld at index %lld does not fit in int32", value,
                            (long long)i);
        ((int32_t *)image->data)[i] = (int32_t)value;
    }
    return P26_OK;
}

static p26_status decode_ascii(const p26_cnum *numeric_ctx, byte_cursor *cursor, p26_image *image,
                               p26_index pixel_count, long long max_value)
{
    char word[P26_ASCII_VALUE_CAPACITY];
    for (p26_index i = 0; i < pixel_count; i++) {
        p26_status status = next_ascii_word(cursor, word, i);
        if (status != P26_OK)
            return status;
        status = store_ascii_value(numeric_ctx, word, i, max_value, image);
        if (status != P26_OK)
            return status;
    }
    return P26_OK;
}

/* ---- Entry points ---------------------------------------------------- */

static p26_status read_pink(const p26_cnum *numeric_ctx, const uint8_t *bytes, size_t length,
                            p26_image **out)
{
    byte_cursor cursor = {bytes, length, 0};
    pink_header header;
    p26_index pixel_count;
    size_t byte_count;
    p26_image *image = NULL;
    p26_status status;

    status = read_header(numeric_ctx, &cursor, &header);
    if (status != P26_OK)
        return status;
    status = p26_checked_count(header.ndim, header.shape, header.format.dtype, &pixel_count,
                               &byte_count);
    if (status != P26_OK)
        return status;
    status = check_data_is_present(&header, &cursor, pixel_count, byte_count);
    if (status != P26_OK)
        return status;

    status = p26_image_alloc(header.ndim, header.shape, header.format.dtype, &image);
    if (status != P26_OK)
        return status;
    for (int axis = 0; axis < P26_MAX_NDIM; axis++)
        image->voxel[axis] = header.voxel[axis];

    if (header.format.is_ascii)
        status = decode_ascii(numeric_ctx, &cursor, image, pixel_count, header.max_value);
    else
        status = decode_raw_little_endian(cursor.bytes + cursor.position, image, pixel_count);
    if (status != P26_OK) {
        p26_image_free(image);
        return status;
    }
    *out = image;
    return P26_OK;
}

p26_status p26_read_pink_mem(const uint8_t *buf, size_t len, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL || (buf == NULL && len > 0))
        return p26_fail(P26_E_INVALID_ARG, "p26_read_pink_mem: NULL argument");

    p26_cnum numeric_ctx;
    p26_status status = p26_cnum_begin(&numeric_ctx);
    if (status != P26_OK)
        return status;
    status = read_pink(&numeric_ctx, buf, len, out);
    p26_cnum_end(&numeric_ctx);
    return status;
}

/* Size of an open file in bytes; leaves the file position at the start. */
static p26_status measure_file_size(FILE *file, const char *path, size_t *size)
{
    if (fseek(file, 0, SEEK_END) != 0)
        return p26_fail(P26_E_IO, "cannot determine size of '%s'", path);
    long end_position = ftell(file);
    if (end_position < 0 || fseek(file, 0, SEEK_SET) != 0)
        return p26_fail(P26_E_IO, "cannot determine size of '%s'", path);
    *size = (size_t)end_position;
    return P26_OK;
}

p26_status p26_read_pink_file(const char *path, p26_image **out)
{
    FILE *file = NULL;
    uint8_t *contents = NULL;
    size_t size = 0;
    size_t bytes_read = 0;
    p26_status status;

    if (out != NULL)
        *out = NULL;
    if (out == NULL || path == NULL)
        return p26_fail(P26_E_INVALID_ARG, "p26_read_pink_file: NULL argument");

    file = fopen(path, "rb");
    if (file == NULL)
        return p26_fail(P26_E_IO, "cannot open '%s': %s", path, strerror(errno));
    status = measure_file_size(file, path, &size);
    if (status != P26_OK)
        goto cleanup;

    /* malloc(0) may return NULL; an empty file still gets a valid buffer. */
    contents = (uint8_t *)malloc(size > 0 ? size : 1);
    if (contents == NULL) {
        status = p26_fail(P26_E_NOMEM, "cannot allocate %zu bytes to read '%s'", size, path);
        goto cleanup;
    }
    bytes_read = (size > 0) ? fread(contents, 1, size, file) : 0;
    if (bytes_read != size) {
        status = p26_fail(P26_E_IO, "short read on '%s': %zu of %zu bytes", path, bytes_read, size);
        goto cleanup;
    }
    status = p26_read_pink_mem(contents, size, out);

cleanup:
    free(contents);
    if (file != NULL)
        fclose(file);
    return status;
}

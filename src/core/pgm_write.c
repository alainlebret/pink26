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
 * Writer of the binary Pink image formats (see pink26/pgm.h).
 *
 * The output is built in memory: a text header, then the pixels in
 * little-endian byte order. p26_write_pink_file() writes that buffer.
 */

#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "cnum.h"
#include <pink26/pgm.h>

/* Room for the whole header. The longest one (magic, three voxel-size
   lines, three 19-digit dimensions, maximum value) is under 200 bytes. */
enum { P26_WRITE_HEADER_CAPACITY = 512 };

/* Binary format written for each pixel type. The maximum values follow
   Pink's writerawimage(): 4294967295 for int32, 0 for real types. */
typedef struct {
    p26_dtype dtype;
    const char *magic;
    const char *max_value;
} output_format;

static const output_format OUTPUT_FORMATS[] = {
    {P26_U8, "P5", "255"},
    {P26_I32, "P8", "4294967295"},
    {P26_F32, "P9", "0"},
    {P26_F64, "PC", "0"},
};

/* Header text under construction. overflowed records that some text did
   not fit, so that the appends can be chained and checked once. */
typedef struct {
    char text[P26_WRITE_HEADER_CAPACITY];
    size_t length;
    int overflowed;
} header_text;

static const output_format *find_output_format(p26_dtype dtype)
{
    size_t count = sizeof OUTPUT_FORMATS / sizeof OUTPUT_FORMATS[0];
    for (size_t entry = 0; entry < count; entry++) {
        if (OUTPUT_FORMATS[entry].dtype == dtype)
            return &OUTPUT_FORMATS[entry];
    }
    return NULL;
}

/* printf-style append. Integers and strings only: real numbers must go
   through p26_cnum_format_g17() to be independent of the locale. */
static void append_to_header(header_text *header, const char *format, ...) P26_PRINTF_LIKE(2, 3);

static void append_to_header(header_text *header, const char *format, ...)
{
    if (header->overflowed)
        return;
    size_t room = sizeof header->text - header->length;
    va_list arguments;
    va_start(arguments, format);
    int written = vsnprintf(header->text + header->length, room, format, arguments);
    va_end(arguments);
    if (written < 0 || (size_t)written >= room)
        header->overflowed = 1;
    else
        header->length += (size_t)written;
}

/*
 * Magic number, voxel-size comments (only for sizes other than 1.0, and
 * #zdim only in 3D), dimensions from x to z, maximum value.
 */
static p26_status build_header(const p26_image *img, const output_format *format,
                               header_text *header)
{
    static const char *const keys[P26_MAX_NDIM] = {"#xdim", "#ydim", "#zdim"};
    p26_cnum numeric_ctx;
    p26_status status = p26_cnum_begin(&numeric_ctx);
    if (status != P26_OK)
        return status;

    header->length = 0;
    header->overflowed = 0;
    append_to_header(header, "%s\n", format->magic);
    for (int axis = 0; axis < img->ndim; axis++) {
        /* keys[axis] is never null: the test only silences a gcc 13 -Wformat-overflow false
         * positive. */
        if (keys[axis] != NULL && img->voxel[axis] != 1.0) {
            char number[P26_G17_BUFFER_SIZE];
            p26_cnum_format_g17(&numeric_ctx, number, sizeof number, img->voxel[axis]);
            append_to_header(header, "%s %s\n", keys[axis], number);
        }
    }
    p26_cnum_end(&numeric_ctx);

    if (img->ndim == 2)
        append_to_header(header, "%lld %lld\n", (long long)p26_rs(img), (long long)p26_cs(img));
    else
        append_to_header(header, "%lld %lld %lld\n", (long long)p26_rs(img), (long long)p26_cs(img),
                         (long long)p26_ds(img));
    append_to_header(header, "%s\n", format->max_value);

    if (header->overflowed)
        return p26_fail(P26_E_OVERFLOW, "header too long");
    return P26_OK;
}

static int host_is_little_endian(void)
{
    const uint16_t one = 1;
    uint8_t first_byte;
    memcpy(&first_byte, &one, 1);
    return first_byte == 1;
}

/* Copies byte_count bytes of elements of element_size bytes, reversing the
   bytes of each element on a big-endian host. */
static void copy_as_little_endian(uint8_t *destination, const uint8_t *source, size_t byte_count,
                                  size_t element_size)
{
    if (element_size == 1 || host_is_little_endian()) {
        memcpy(destination, source, byte_count);
        return;
    }
    for (size_t start = 0; start < byte_count; start += element_size)
        for (size_t k = 0; k < element_size; k++)
            destination[start + k] = source[start + element_size - 1 - k];
}

p26_status p26_write_pink_mem(const p26_image *img, uint8_t **buf, size_t *len)
{
    if (buf != NULL)
        *buf = NULL;
    if (len != NULL)
        *len = 0;
    if (img == NULL || buf == NULL || len == NULL)
        return p26_fail(P26_E_INVALID_ARG, "p26_write_pink_mem: NULL argument");
    /* img comes from the caller: check it before reading its shape or data. */
    p26_status status = p26_image_validate(img);
    if (status != P26_OK)
        return status;

    const output_format *format = find_output_format(img->dtype);
    if (format == NULL)
        return p26_fail(P26_E_TYPE, "unknown data type %d", (int)img->dtype);
    size_t byte_count = 0;
    status = p26_checked_count(img->ndim, img->shape, img->dtype, NULL, &byte_count);
    if (status != P26_OK)
        return status;

    header_text header;
    status = build_header(img, format, &header);
    if (status != P26_OK)
        return status;
    if (byte_count > SIZE_MAX - header.length)
        return p26_fail(P26_E_OVERFLOW, "output size overflows");

    size_t total = header.length + byte_count;
    uint8_t *output = malloc(total);
    if (output == NULL)
        return p26_fail(P26_E_NOMEM, "cannot allocate %zu bytes", total);
    memcpy(output, header.text, header.length);
    copy_as_little_endian(output + header.length, img->data, byte_count,
                          p26_dtype_size(img->dtype));
    *buf = output;
    *len = total;
    return P26_OK;
}

void p26_buffer_free(uint8_t *buf)
{
    free(buf);
}

p26_status p26_write_pink_file(const char *path, const p26_image *img)
{
    uint8_t *buffer = NULL;
    size_t length = 0;
    FILE *file = NULL;
    size_t bytes_written = 0;
    int close_result = 0;
    p26_status status;

    if (path == NULL || img == NULL)
        return p26_fail(P26_E_INVALID_ARG, "p26_write_pink_file: NULL argument");
    status = p26_write_pink_mem(img, &buffer, &length);
    if (status != P26_OK)
        return status;

    file = fopen(path, "wb");
    if (file == NULL) {
        status = p26_fail(P26_E_IO, "cannot open '%s' for writing: %s", path, strerror(errno));
        goto cleanup;
    }
    bytes_written = fwrite(buffer, 1, length, file);
    if (bytes_written != length) {
        status = p26_fail(P26_E_IO, "short write on '%s': %zu of %zu bytes", path, bytes_written,
                          length);
        goto cleanup;
    }
    /* fclose flushes the stdio buffer: a full disk may only show up here. */
    close_result = fclose(file);
    file = NULL;
    if (close_result != 0)
        status = p26_fail(P26_E_IO, "cannot close '%s': %s", path, strerror(errno));

cleanup:
    if (file != NULL)
        fclose(file);
    p26_buffer_free(buffer);
    return status;
}

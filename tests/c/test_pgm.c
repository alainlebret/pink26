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
 * Unit tests of the Pink format reader and writer (pink26/pgm.h).
 * Differential tests against Pink itself are in tests/oracle/.
 */

#include <locale.h>
#include <string.h>
#include <pink26/pgm.h>
#include "p26_test_helpers.h"

/* Reads header followed by data_size bytes of data from an exact-size heap
   copy, so that ASan flags any read past the end of the input. */
static p26_status read_header_and_data(const char *header, const void *data, size_t data_size,
                                       p26_image **out)
{
    size_t header_size = strlen(header);
    uint8_t *file = malloc(header_size + data_size + 1);
    if (!file)
        abort();
    memcpy(file, header, header_size);
    if (data_size)
        memcpy(file + header_size, data, data_size);
    p26_status status = p26_read_pink_mem(file, header_size + data_size, out);
    free(file);
    return status;
}

/* Reads a file given entirely as text (ASCII formats, malformed headers). */
static p26_status read_text(const char *text, p26_image **out)
{
    return read_header_and_data(text, NULL, 0, out);
}

/* ---- Reader ---------------------------------------------------------- */

MU_TEST(read_p5_2d_gives_u8_image_in_numpy_order)
{
    const uint8_t d[6] = {0, 1, 2, 3, 4, 5};
    p26_image *img = (p26_image *)1;
    mu_assert_status(P26_OK, read_header_and_data("P5\n3 2\n255\n", d, 6, &img));
    mu_assert_i64_eq(2, img->ndim);
    mu_assert_i64_eq(P26_U8, img->dtype);
    mu_assert_i64_eq(2, img->shape[0]);
    mu_assert_i64_eq(3, img->shape[1]);
    mu_assert(memcmp(img->data, d, 6) == 0,
              "the 6 pixel bytes read should equal the 6 bytes of the file");
    p26_image_free(img);
}

MU_TEST(read_p5_with_three_dims_is_3d_even_when_ds_is_1)
{
    const uint8_t d[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P5\n2 2 2\n255\n", d, 8, &img));
    mu_assert_i64_eq(3, img->ndim);
    mu_assert_i64_eq(2, img->shape[0]);
    mu_assert(memcmp(img->data, d, 8) == 0,
              "the 8 pixel bytes read should equal the 8 bytes of the file");
    p26_image_free(img);
    img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P5\n2 2 1\n255\n", d, 4, &img));
    mu_assert_i64_eq(3, img->ndim);
    mu_assert_i64_eq(1, img->shape[0]);
    mu_assert_i64_eq(2, img->shape[1]);
    mu_assert_i64_eq(2, img->shape[2]);
    p26_image_free(img);
}

MU_TEST(read_p7_gives_3d_u8_image)
{
    const uint8_t d[12] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P7\n2 3 2\n255\n", d, 12, &img));
    mu_assert_i64_eq(3, img->ndim);
    mu_assert_i64_eq(P26_U8, img->dtype);
    mu_assert_i64_eq(2, img->shape[0]);
    mu_assert_i64_eq(3, img->shape[1]);
    mu_assert_i64_eq(2, img->shape[2]);
    p26_image_free(img);
}

MU_TEST(read_p2_decodes_ascii_bytes)
{
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_text("P2\n2 2\n255\n0 1\n2 255\n", &img));
    const uint8_t *d = img->data;
    mu_assert_i64_eq(P26_U8, img->dtype);
    mu_assert_i64_eq(0, d[0]);
    mu_assert_i64_eq(1, d[1]);
    mu_assert_i64_eq(2, d[2]);
    mu_assert_i64_eq(255, d[3]);
    p26_image_free(img);
}

MU_TEST(read_p8_decodes_little_endian_int32)
{
    const uint8_t d[8] = {0x01, 0, 0, 0, 0xFF, 0xFF, 0xFF, 0xFF};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P8\n2 1\n255\n", d, 8, &img));
    const int32_t *v = img->data;
    mu_assert_i64_eq(P26_I32, img->dtype);
    mu_assert_i64_eq(1, v[0]);
    mu_assert_i64_eq(-1, v[1]);
    p26_image_free(img);
}

MU_TEST(read_p9_decodes_little_endian_float)
{
    /* 1.5f = 0x3FC00000, -2.0f = 0xC0000000 */
    const uint8_t d[8] = {0, 0, 0xC0, 0x3F, 0, 0, 0, 0xC0};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P9\n2 1\n255\n", d, 8, &img));
    const float *v = img->data;
    mu_assert_i64_eq(P26_F32, img->dtype);
    mu_check(v[0] == 1.5f);
    mu_check(v[1] == -2.0f);
    p26_image_free(img);
}

MU_TEST(read_pc_decodes_little_endian_double)
{
    /* 0.5 = 0x3FE0000000000000, -2.25 = 0xC002000000000000 */
    const uint8_t d[16] = {0, 0, 0, 0, 0, 0, 0xE0, 0x3F, 0, 0, 0, 0, 0, 0, 0x02, 0xC0};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("PC\n2 1\n255\n", d, 16, &img));
    const double *v = img->data;
    mu_assert_i64_eq(P26_F64, img->dtype);
    mu_check(v[0] == 0.5);
    mu_check(v[1] == -2.25);
    p26_image_free(img);
}

MU_TEST(read_pd_decodes_ascii_double)
{
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_text("PD\n2 1\n255\n0.5 -2.25\n", &img));
    const double *v = img->data;
    mu_assert_i64_eq(P26_F64, img->dtype);
    mu_check(v[0] == 0.5);
    mu_check(v[1] == -2.25);
    p26_image_free(img);
}

MU_TEST(read_pa_and_pb_decode_ascii_float_and_int32)
{
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_text("PA\n2 1\n255\n0.5 -2.25\n", &img));
    const float *f32 = img->data;
    mu_assert_i64_eq(P26_F32, img->dtype);
    mu_check(f32[0] == 0.5f);
    mu_check(f32[1] == -2.25f);
    p26_image_free(img);
    img = NULL;
    mu_assert_status(P26_OK, read_text("PB\n2 1\n255\n-2147483648 2147483647\n", &img));
    const int32_t *i32 = img->data;
    mu_assert_i64_eq(P26_I32, img->dtype);
    mu_assert_i64_eq(INT32_MIN, i32[0]);
    mu_assert_i64_eq(INT32_MAX, i32[1]);
    p26_image_free(img);
    mu_assert_status(P26_E_FORMAT, read_text("PB\n1 1\n255\n2147483648\n", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_takes_voxel_sizes_from_comments)
{
    const uint8_t d[1] = {7};
    p26_image *img = NULL;
    mu_assert_status(P26_OK,
                     read_header_and_data("P5\n#xdim 0.5\n# other\n#ydim 0.25\n#zdim 2\n1 1\n255\n",
                                          d, 1, &img));
    mu_check(img->voxel[0] == 0.5);
    mu_check(img->voxel[1] == 0.25);
    mu_check(img->voxel[2] == 2.0);
    p26_image_free(img);
    img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P5\n1 1\n255\n", d, 1, &img));
    mu_check(img->voxel[0] == 1.0);
    mu_check(img->voxel[1] == 1.0);
    mu_check(img->voxel[2] == 1.0);
    p26_image_free(img);
}

MU_TEST(read_accepts_crlf_and_extra_blanks_in_header)
{
    const uint8_t d[2] = {9, 8};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P5\r\n2 1\r\n255\r\n", d, 2, &img));
    mu_assert_i64_eq(9, ((const uint8_t *)img->data)[0]);
    p26_image_free(img);
    img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P5 \n 2 1 \n255 \n", d, 2, &img));
    p26_image_free(img);
}

MU_TEST(read_ignores_bytes_after_data)
{
    const uint8_t d[5] = {1, 2, 3, 4, 5};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, read_header_and_data("P5\n2 1\n255\n", d, 5, &img));
    p26_image_free(img);
}

MU_TEST(read_independent_of_numeric_locale)
{
    char saved[128];
    if (!p26_test_use_comma_locale(saved, sizeof saved))
        return;
    p26_image *img = NULL;
    p26_status s = read_text("PD\n2 1\n255\n0.5 -2.25\n", &img);
    mu_assert_status(P26_OK, s);
    const double *v = img->data;
    mu_check(v[0] == 0.5);
    mu_check(v[1] == -2.25);
    p26_image_free(img);
    img = NULL;
    s = read_text("PA\n1 1\n255\n0.5\n", &img);
    mu_assert_status(P26_OK, s);
    mu_check(((const float *)img->data)[0] == 0.5f);
    p26_image_free(img);
    img = NULL;
    mu_assert_status(P26_E_FORMAT, read_text("PD\n1 1\n255\n0,5\n", &img));
    const uint8_t d[1] = {1};
    img = NULL;
    s = read_header_and_data("P5\n#xdim 0.5\n#zdim 2.5\n1 1\n255\n", d, 1, &img);
    mu_assert_status(P26_OK, s);
    mu_check(img->voxel[0] == 0.5);
    mu_check(img->voxel[1] == 1.0);
    mu_check(img->voxel[2] == 2.5);
    p26_image_free(img);
    setlocale(LC_NUMERIC, saved);
}

MU_TEST(read_rejects_dimensions_that_overflow_or_exceed_input)
{
    p26_image *img = NULL;
    p26_status s = read_text("P5\n65536 65536 65536\n255\n", &img);
    mu_assert(s == P26_E_FORMAT || s == P26_E_OVERFLOW,
              "status should be P26_E_FORMAT or P26_E_OVERFLOW");
    mu_assert(img == NULL, "img should be NULL");
    s = read_text("P5\n9223372036854775807 9223372036854775807 2\n255\n", &img);
    mu_assert(s == P26_E_FORMAT || s == P26_E_OVERFLOW,
              "status should be P26_E_FORMAT or P26_E_OVERFLOW");
    s = read_text("P5\n99999999999999999999 2\n255\n", &img);
    mu_assert_status(P26_E_FORMAT, s);
    /* tiny hostile ASCII file announcing a huge image */
    s = read_text("P2\n100000 100000\n255\n1 2 3\n", &img);
    mu_assert_status(P26_E_FORMAT, s);
    s = read_text("PD\n65536 65536 16\n255\n1 2 3\n", &img);
    mu_assert(s == P26_E_FORMAT || s == P26_E_OVERFLOW,
              "status should be P26_E_FORMAT or P26_E_OVERFLOW");
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_truncated_data)
{
    const uint8_t d[5] = {0, 1, 2, 3, 4};
    p26_image *img = NULL;
    mu_assert_status(P26_E_FORMAT, read_header_and_data("P5\n3 2\n255\n", d, 5, &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert(strstr(p26_last_error(), "truncated") != NULL,
              "the error message should contain \"truncated\"");
    mu_assert_status(P26_E_FORMAT, read_text("P5\n3 2\n255\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P2\n2 2\n255\n1 2 3\n", &img));
    mu_assert(strstr(p26_last_error(), "truncated") != NULL,
              "the error message should contain \"truncated\"");
    mu_assert_status(P26_E_FORMAT, read_header_and_data("P8\n2 1\n255\n", d, 5, &img));
}

MU_TEST(read_rejects_truncated_header)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_FORMAT, read_text("P5\n# c\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2\n255", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n#", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_long_header_line)
{
    char *s = malloc(8192);
    if (!s)
        abort();
    memcpy(s, "P5\n#", 4);
    memset(s + 4, 'a', 5000);
    memcpy(s + 5004, "\n1 1\n255\n\x01", 10);
    p26_image *img = NULL;
    mu_assert_status(P26_E_FORMAT, p26_read_pink_mem((const uint8_t *)s, 5014, &img));
    mu_assert(img == NULL, "img should be NULL");
    free(s);
}

MU_TEST(read_rejects_bad_magic)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_FORMAT, read_text("P1\n1 1\n255\n\x01", &img));
    mu_assert_status(P26_E_FORMAT, read_text("X5\n1 1\n255\n\x01", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P55\n1 1\n255\n\x01", &img));
    mu_assert_status(P26_E_FORMAT, read_text("", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_nonpositive_or_missing_dimensions)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_FORMAT, read_text("P5\n-3 2\n255\n\x01\x02", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n0 2\n255\n\x01\x02", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2 0\n255\n\x01\x02", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2\n255\n\x01\x02", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 x\n255\n\x01\x02", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_16bit_and_invalid_max_value)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_UNSUPPORTED, read_text("P5\n2 2\n65535\n\x01\x02\x03\x04", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2\n0\n\x01\x02\x03\x04", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2\n-1\n\x01\x02\x03\x04", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P5\n2 2\nabc\n\x01\x02\x03\x04", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_four_dimensions_as_unsupported)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_UNSUPPORTED, read_text("P5\n2 2 2 2\n255\n", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_invalid_or_out_of_range_ascii_values)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_FORMAT, read_text("P2\n2 1\n255\n12 abc\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P2\n2 1\n255\n12 300\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P2\n2 1\n255\n12 -1\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("P2\n2 1\n255\n12 3x\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("PD\n2 1\n255\n1.0 zz\n", &img));
    mu_assert_status(P26_E_FORMAT, read_text("PA\n2 1\n255\n1.0 1.0.0\n", &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(read_rejects_null_arguments_and_empty_input)
{
    p26_image *img = (p26_image *)1;
    mu_assert_status(P26_E_INVALID_ARG, p26_read_pink_mem(NULL, 5, &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert_status(P26_E_INVALID_ARG, p26_read_pink_mem((const uint8_t *)"P5", 2, NULL));
    mu_assert_status(P26_E_FORMAT, p26_read_pink_mem(NULL, 0, &img));
    mu_assert_status(P26_E_INVALID_ARG, p26_read_pink_file(NULL, &img));
}

MU_TEST(read_file_reports_missing_file_with_its_path)
{
    p26_image *img = NULL;
    mu_assert_status(P26_E_IO, p26_read_pink_file("/nonexistent/x.pgm", &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert(strstr(p26_last_error(), "/nonexistent/x.pgm") != NULL,
              "the error message should contain \"/nonexistent/x.pgm\"");
}

MU_TEST(read_file_reads_what_was_written)
{
    const char *path = "build/test_pgm_tmp.pgm";
    FILE *f = fopen(path, "wb");
    if (!f) {
        f = fopen("test_pgm_tmp.pgm", "wb");
        path = "test_pgm_tmp.pgm";
    }
    mu_assert(f != NULL, "f should not be NULL");
    fwrite("P5\n2 1\n255\n\x07\x08", 1, 13, f);
    fclose(f);
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_read_pink_file(path, &img));
    mu_assert_i64_eq(8, ((const uint8_t *)img->data)[1]);
    p26_image_free(img);
    remove(path);
}

/* ---- Writer ---------------------------------------------------------- */

/* Zeroed image, or NULL if the allocation fails. */
static p26_image *new_image(int ndim, const p26_index *shape, p26_dtype dtype)
{
    p26_image *img = NULL;
    if (p26_image_alloc(ndim, shape, dtype, &img) != P26_OK)
        return NULL;
    return img;
}

/* 1 if the text needle occurs in the bytes buffer[0 .. length). */
static int contains_text(const uint8_t *buffer, size_t length, const char *needle)
{
    size_t needle_length = strlen(needle);
    for (size_t i = 0; i + needle_length <= length; i++)
        if (memcmp(buffer + i, needle, needle_length) == 0)
            return 1;
    return 0;
}

MU_TEST(write_u8_2d_header_is_exact)
{
    const p26_index shape[3] = {2, 3, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    uint8_t *buf = NULL;
    size_t len = 99;
    mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
    mu_assert_i64_eq(17, len);
    mu_assert(buf != NULL, "the writer should return a buffer");
    mu_assert(memcmp(buf, "P5\n3 2\n255\n", 11) == 0,
              "the file should start with the expected header");
    p26_buffer_free(buf);
    p26_image_free(img);
}

MU_TEST(write_3d_with_ds_1_keeps_three_dimensions)
{
    const p26_index shape[3] = {1, 2, 3};
    p26_image *img = new_image(3, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    uint8_t *buf = NULL;
    size_t len = 0;
    mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
    mu_assert(buf != NULL, "the writer should return a buffer");
    mu_assert(memcmp(buf, "P5\n3 2 1\n255\n", 13) == 0,
              "the file should start with the expected header");
    mu_assert_i64_eq(13 + 6, len);
    p26_buffer_free(buf);
    p26_image_free(img);
}

MU_TEST(write_uses_pink_magic_and_max_value_per_type)
{
    static const struct {
        p26_dtype t;
        const char *hdr;
    } c[] = {
        {P26_I32, "P8\n1 1\n4294967295\n"}, {P26_F32, "P9\n1 1\n0\n"}, {P26_F64, "PC\n1 1\n0\n"}};
    const p26_index shape[3] = {1, 1, 1};
    for (int i = 0; i < 3; i++) {
        p26_image *img = new_image(2, shape, c[i].t);
        mu_assert(img != NULL, "img should not be NULL");
        uint8_t *buf = NULL;
        size_t len = 0;
        mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
        mu_assert(buf != NULL, "the writer should return a buffer");
        mu_assert(memcmp(buf, c[i].hdr, strlen(c[i].hdr)) == 0,
                  "the file should start with the expected header");
        p26_buffer_free(buf);
        p26_image_free(img);
    }
}

MU_TEST(write_i32_is_little_endian)
{
    const p26_index shape[3] = {1, 1, 1};
    p26_image *img = new_image(2, shape, P26_I32);
    mu_assert(img != NULL, "img should not be NULL");
    ((int32_t *)img->data)[0] = 1;
    uint8_t *buf = NULL;
    size_t len = 0;
    mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
    const size_t h = strlen("P8\n1 1\n4294967295\n");
    mu_assert_i64_eq(h + 4, len);
    mu_assert(buf != NULL, "the writer should return a buffer");
    mu_assert_i64_eq(1, buf[h]);
    mu_assert_i64_eq(0, buf[h + 1]);
    mu_assert_i64_eq(0, buf[h + 2]);
    mu_assert_i64_eq(0, buf[h + 3]);
    p26_buffer_free(buf);
    p26_image_free(img);
}

MU_TEST(write_then_read_roundtrips_every_type_and_ndim)
{
    static const p26_dtype types[] = {P26_U8, P26_I32, P26_F32, P26_F64};
    for (int ti = 0; ti < 4; ti++) {
        for (int nd = 2; nd <= 3; nd++) {
            const p26_index shape[3] = {nd == 3 ? 2 : 3, 4, 5};
            const p26_index shape2[3] = {3, 4, 1};
            p26_image *img = new_image(nd, nd == 3 ? shape : shape2, types[ti]);
            mu_assert(img != NULL, "img should not be NULL");
            p26_index n = 0;
            size_t nb = 0;
            mu_assert_status(P26_OK, p26_checked_count(img->ndim, img->shape, img->dtype, &n, &nb));
            for (size_t i = 0; i < nb; i++)
                ((uint8_t *)img->data)[i] = (uint8_t)(i * 7 + 3);
            if (types[ti] == P26_F32) {
                float *f = img->data;
                for (p26_index i = 0; i < n; i++)
                    f[i] = (float)i * 0.25f;
            } else if (types[ti] == P26_F64) {
                double *f = img->data;
                for (p26_index i = 0; i < n; i++)
                    f[i] = (double)i * 0.125 - 3.0;
            }
            img->voxel[0] = 0.5;
            img->voxel[1] = 1.0;
            img->voxel[2] = 2.0;
            uint8_t *buf = NULL;
            size_t len = 0;
            mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
            p26_image *back = NULL;
            mu_assert_status(P26_OK, p26_read_pink_mem(buf, len, &back));
            mu_assert_i64_eq(img->ndim, back->ndim);
            mu_assert_i64_eq(img->dtype, back->dtype);
            mu_assert(memcmp(back->shape, img->shape, sizeof img->shape) == 0,
                      "the round trip should keep the shape");
            mu_assert(memcmp(back->data, img->data, nb) == 0,
                      "the round trip should keep every pixel byte");
            mu_check(back->voxel[0] == 0.5);
            mu_check(back->voxel[1] == 1.0);
            mu_check(back->voxel[2] == (nd == 3 ? 2.0 : 1.0));
            p26_image_free(back);
            p26_buffer_free(buf);
            p26_image_free(img);
        }
    }
}

MU_TEST(write_omits_voxel_lines_for_unit_sizes)
{
    const p26_index shape[3] = {1, 1, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    uint8_t *buf = NULL;
    size_t len = 0;
    mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
    mu_assert_i64_eq(strlen("P5\n1 1\n255\n") + 1, len);
    p26_buffer_free(buf);
    p26_image_free(img);
}

MU_TEST(write_2d_never_writes_zdim_and_reads_back_unit_z)
{
    const p26_index shape[3] = {1, 1, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    img->voxel[2] = 3.0;
    uint8_t *buf = NULL;
    size_t len = 0;
    mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
    mu_assert(buf != NULL, "the writer should return a buffer");
    mu_assert(!contains_text(buf, len, "#zdim"), "a 2D file should not carry a #zdim comment");
    p26_image *back = NULL;
    mu_assert_status(P26_OK, p26_read_pink_mem(buf, len, &back));
    mu_check(back->voxel[2] == 1.0);
    p26_image_free(back);
    p26_buffer_free(buf);
    p26_image_free(img);
}

MU_TEST(write_rejects_null_arguments_and_unknown_type)
{
    const p26_index shape[3] = {1, 1, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    uint8_t *buf = (uint8_t *)1;
    size_t len = 5;
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_mem(NULL, &buf, &len));
    mu_assert(buf == NULL, "buf should be NULL");
    mu_assert_i64_eq(0, len);
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_mem(img, NULL, &len));
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_mem(img, &buf, NULL));
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_file(NULL, img));
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_file("build/x.pgm", NULL));
    img->dtype = (p26_dtype)99;
    mu_assert_status(P26_E_TYPE, p26_write_pink_mem(img, &buf, &len));
    mu_assert(buf == NULL, "buf should be NULL");
    mu_assert_i64_eq(0, len);
    img->dtype = P26_U8;
    p26_buffer_free(NULL);
    p26_image_free(img);
}

/* A descriptor without pixels or with a corrupted ndim must be rejected
   before the writer reads its shape or copies its data. */
MU_TEST(write_rejects_null_data_and_invalid_ndim)
{
    const p26_index shape[3] = {2, 3, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    uint8_t *buf = (uint8_t *)1;
    size_t len = 5;
    void *pixels = img->data;

    img->data = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_mem(img, &buf, &len));
    mu_assert(buf == NULL, "buf should be NULL");
    mu_assert_i64_eq(0, len);
    mu_assert(strstr(p26_last_error(), "data") != NULL,
              "the error message should contain \"data\"");
    img->data = pixels;

    img->ndim = 0;
    mu_assert_status(P26_E_INVALID_ARG, p26_write_pink_mem(img, &buf, &len));
    mu_assert(buf == NULL, "buf should be NULL");
    mu_assert_i64_eq(0, len);
    mu_assert(strstr(p26_last_error(), "ndim") != NULL,
              "the error message should contain \"ndim\"");
    img->ndim = 2;

    p26_image_free(img);
}

MU_TEST(write_file_reports_unwritable_path)
{
    const p26_index shape[3] = {1, 1, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    mu_assert_status(P26_E_IO, p26_write_pink_file("/nonexistent/dir/x.pgm", img));
    mu_assert(strstr(p26_last_error(), "/nonexistent/dir/x.pgm") != NULL,
              "the error message should contain \"/nonexistent/dir/x.pgm\"");
    p26_image_free(img);
}

MU_TEST(write_file_then_read_file_roundtrips)
{
    const p26_index shape[3] = {2, 2, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    ((uint8_t *)img->data)[3] = 9;
    const char *path = "build/test_pgm_wtmp.pgm";
    FILE *f = fopen(path, "wb");
    if (f)
        fclose(f);
    else
        path = "test_pgm_wtmp.pgm";
    mu_assert_status(P26_OK, p26_write_pink_file(path, img));
    p26_image *back = NULL;
    mu_assert_status(P26_OK, p26_read_pink_file(path, &back));
    mu_assert_i64_eq(9, ((uint8_t *)back->data)[3]);
    p26_image_free(back);
    remove(path);
    p26_image_free(img);
}

MU_TEST(write_independent_of_numeric_locale)
{
    char saved[128];
    if (!p26_test_use_comma_locale(saved, sizeof saved))
        return;
    const p26_index shape[3] = {1, 1, 1};
    p26_image *img = new_image(2, shape, P26_U8);
    mu_assert(img != NULL, "img should not be NULL");
    img->voxel[0] = 0.5;
    img->voxel[1] = 1.0;
    img->voxel[2] = 2.0;
    uint8_t *buf = NULL;
    size_t len = 0;
    mu_assert_status(P26_OK, p26_write_pink_mem(img, &buf, &len));
    mu_assert(buf != NULL, "the writer should return a buffer");
    mu_assert(contains_text(buf, len, "#xdim 0.5"),
              "the header should contain \"#xdim 0.5\" (decimal point, not comma)");
    p26_image *back = NULL;
    mu_assert_status(P26_OK, p26_read_pink_mem(buf, len, &back));
    mu_check(back->voxel[0] == 0.5);
    mu_check(back->voxel[1] == 1.0);
    p26_image_free(back);
    p26_buffer_free(buf);
    p26_image_free(img);
    setlocale(LC_NUMERIC, saved);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(read_p5_2d_gives_u8_image_in_numpy_order);
    MU_RUN_TEST(read_p5_with_three_dims_is_3d_even_when_ds_is_1);
    MU_RUN_TEST(read_p7_gives_3d_u8_image);
    MU_RUN_TEST(read_p2_decodes_ascii_bytes);
    MU_RUN_TEST(read_p8_decodes_little_endian_int32);
    MU_RUN_TEST(read_p9_decodes_little_endian_float);
    MU_RUN_TEST(read_pc_decodes_little_endian_double);
    MU_RUN_TEST(read_pd_decodes_ascii_double);
    MU_RUN_TEST(read_pa_and_pb_decode_ascii_float_and_int32);
    MU_RUN_TEST(read_takes_voxel_sizes_from_comments);
    MU_RUN_TEST(read_accepts_crlf_and_extra_blanks_in_header);
    MU_RUN_TEST(read_ignores_bytes_after_data);
    MU_RUN_TEST(read_independent_of_numeric_locale);
    MU_RUN_TEST(read_rejects_dimensions_that_overflow_or_exceed_input);
    MU_RUN_TEST(read_rejects_truncated_data);
    MU_RUN_TEST(read_rejects_truncated_header);
    MU_RUN_TEST(read_rejects_long_header_line);
    MU_RUN_TEST(read_rejects_bad_magic);
    MU_RUN_TEST(read_rejects_nonpositive_or_missing_dimensions);
    MU_RUN_TEST(read_rejects_16bit_and_invalid_max_value);
    MU_RUN_TEST(read_rejects_four_dimensions_as_unsupported);
    MU_RUN_TEST(read_rejects_invalid_or_out_of_range_ascii_values);
    MU_RUN_TEST(read_rejects_null_arguments_and_empty_input);
    MU_RUN_TEST(read_file_reports_missing_file_with_its_path);
    MU_RUN_TEST(read_file_reads_what_was_written);
    MU_RUN_TEST(write_u8_2d_header_is_exact);
    MU_RUN_TEST(write_3d_with_ds_1_keeps_three_dimensions);
    MU_RUN_TEST(write_uses_pink_magic_and_max_value_per_type);
    MU_RUN_TEST(write_i32_is_little_endian);
    MU_RUN_TEST(write_then_read_roundtrips_every_type_and_ndim);
    MU_RUN_TEST(write_omits_voxel_lines_for_unit_sizes);
    MU_RUN_TEST(write_2d_never_writes_zdim_and_reads_back_unit_z);
    MU_RUN_TEST(write_rejects_null_arguments_and_unknown_type);
    MU_RUN_TEST(write_rejects_null_data_and_invalid_ndim);
    MU_RUN_TEST(write_file_reports_unwritable_path);
    MU_RUN_TEST(write_file_then_read_file_roundtrips);
    MU_RUN_TEST(write_independent_of_numeric_locale);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

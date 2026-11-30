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
 * Unit tests of the pink26 shim for Pink's image allocation functions
 * (src/legacy/mcimage_shim.c).
 */

#include <stdint.h>
#include <string.h>
#include "p26_test_helpers.h"
#include "mccodimage.h"
#include "mcimage.h"

/* Bytes per pixel of the storage types the tests use. */
static size_t element_size(int32_t type)
{
    switch (type) {
    case VFF_TYP_1_BYTE:
        return 1;
    case VFF_TYP_4_BYTE:
        return 4;
    case VFF_TYP_FLOAT:
        return sizeof(float);
    default:
        return sizeof(double);
    }
}

MU_TEST(alloc_free_roundtrip_all_types)
{
    const int32_t types[] = {VFF_TYP_1_BYTE, VFF_TYP_4_BYTE, VFF_TYP_FLOAT, VFF_TYP_DOUBLE};
    for (size_t t = 0; t < sizeof types / sizeof types[0]; t++) {
        struct xvimage *image = allocimage("img", 5, 4, 3, types[t]);
        mu_assert(image != NULL, "allocimage must succeed");
        mu_assert_i64_eq(5, image->row_size);
        mu_assert_i64_eq(4, image->col_size);
        mu_assert_i64_eq(3, image->depth_size);
        mu_assert_i64_eq(1, image->time_size);
        mu_assert_i64_eq(1, image->num_data_bands);
        mu_assert_i64_eq(types[t], image->data_storage_type);
        mu_assert_i64_eq(1, image->memoryOwned);
        mu_assert(image->name != NULL && strcmp(image->name, "img") == 0,
                  "the name must be copied");
        /* Pixels are zeroed: every byte of the buffer is readable and 0. */
        const uint8_t *bytes = image->image_data;
        for (size_t i = 0; i < 60 * element_size(types[t]); i++)
            mu_assert_i64_eq(0, bytes[i]);
        freeimage(image);
    }
}

MU_TEST(alloc_without_name_and_free_null)
{
    struct xvimage *image = allocimage(NULL, 2, 2, 1, VFF_TYP_1_BYTE);
    mu_assert(image != NULL, "allocimage must succeed");
    mu_assert(image->name == NULL, "no name given, none stored");
    freeimage(image);
    freeimage(NULL);
}

MU_TEST(allocimage_rejects_bad_type_and_sizes)
{
    mu_assert(allocimage(NULL, 2, 2, 1, 12345) == NULL, "unknown type");
    mu_assert(allocimage(NULL, 0, 2, 1, VFF_TYP_1_BYTE) == NULL, "zero size");
    mu_assert(allocimage(NULL, 2, -1, 1, VFF_TYP_1_BYTE) == NULL, "negative size");
}

MU_TEST(allocimage_overflow_returns_null)
{
    const index_t huge = INT64_C(1) << 40;
    mu_assert(allocimage(NULL, huge, huge, huge, VFF_TYP_1_BYTE) == NULL, "pixel count overflows");
    mu_assert(allocimage(NULL, INT64_MAX, 2, 1, VFF_TYP_DOUBLE) == NULL, "byte count overflows");
    mu_assert(allocimage(NULL, INT64_C(1) << 62, 1, 1, VFF_TYP_DOUBLE) == NULL, "bytes overflow");
}

MU_TEST(copyimage_is_deep)
{
    struct xvimage *source = allocimage("src", 3, 2, 1, VFF_TYP_4_BYTE);
    mu_assert(source != NULL, "allocimage must succeed");
    int32_t *pixels = SLONGDATA(source);
    for (int i = 0; i < 6; i++)
        pixels[i] = 10 * i;

    struct xvimage *copy = copyimage(source);
    mu_assert(copy != NULL, "copyimage must succeed");
    mu_assert(copy != source && copy->image_data != source->image_data, "must not alias");
    mu_assert(copy->name != NULL && copy->name != source->name && strcmp(copy->name, "src") == 0,
              "the name is copied too");
    mu_assert_i64_eq(1, copy->memoryOwned);
    mu_assert_i64_eq(3, copy->row_size);
    mu_assert_i64_eq(2, copy->col_size);
    mu_assert_i64_eq(VFF_TYP_4_BYTE, copy->data_storage_type);
    mu_assert(memcmp(copy->image_data, source->image_data, 6 * sizeof(int32_t)) == 0,
              "same pixels");

    pixels[0] = 999;
    mu_assert_i64_eq(0, SLONGDATA(copy)[0]);
    freeimage(source);
    freeimage(copy);
}

MU_TEST(copyimage_without_name)
{
    struct xvimage *source = allocimage(NULL, 2, 2, 1, VFF_TYP_1_BYTE);
    mu_assert(source != NULL, "allocimage must succeed");
    UCHARDATA(source)[3] = 9;
    struct xvimage *copy = copyimage(source);
    mu_assert(copy != NULL, "copyimage must succeed");
    mu_assert(copy->name == NULL, "no name in, no name out");
    mu_assert_i64_eq(9, UCHARDATA(copy)[3]);
    freeimage(source);
    freeimage(copy);
}

MU_TEST(copy2image_copies_and_rejects_mismatches)
{
    struct xvimage *source = allocimage(NULL, 3, 2, 1, VFF_TYP_FLOAT);
    struct xvimage *dest = allocimage(NULL, 3, 2, 1, VFF_TYP_FLOAT);
    struct xvimage *other_size = allocimage(NULL, 2, 3, 1, VFF_TYP_FLOAT);
    struct xvimage *other_type = allocimage(NULL, 3, 2, 1, VFF_TYP_DOUBLE);
    mu_assert(source && dest && other_size && other_type, "allocimage must succeed");
    for (int i = 0; i < 6; i++)
        FLOATDATA(source)[i] = 0.5f * (float)i;

    mu_assert_i64_eq(1, copy2image(dest, source));
    mu_assert(memcmp(dest->image_data, source->image_data, 6 * sizeof(float)) == 0, "copied");
    mu_assert_i64_eq(0, copy2image(other_size, source));
    mu_assert_i64_eq(0, copy2image(other_type, source));
    /* Different time size or band count: the copy would overrun dest. */
    source->time_size = 2;
    mu_assert_i64_eq(0, copy2image(dest, source));
    source->time_size = 1;
    source->num_data_bands = 3;
    mu_assert_i64_eq(0, copy2image(dest, source));
    source->num_data_bands = 1;
    mu_assert_i64_eq(0, FLOATDATA(other_size)[0] != 0.0f);

    freeimage(source);
    freeimage(dest);
    freeimage(other_size);
    freeimage(other_type);
}

MU_TEST(razimage_zeroes)
{
    struct xvimage *image = allocimage(NULL, 4, 3, 2, VFF_TYP_DOUBLE);
    mu_assert(image != NULL, "allocimage must succeed");
    for (int i = 0; i < 24; i++)
        DOUBLEDATA(image)[i] = 1.0 + i;
    razimage(image);
    for (int i = 0; i < 24; i++)
        mu_assert(DOUBLEDATA(image)[i] == 0.0, "every pixel is zero");
    freeimage(image);
}

MU_TEST(convertfloat_converts_values)
{
    struct xvimage *bytes = allocimage("b", 3, 1, 1, VFF_TYP_1_BYTE);
    mu_assert(bytes != NULL, "allocimage must succeed");
    UCHARDATA(bytes)[0] = 0;
    UCHARDATA(bytes)[1] = 7;
    UCHARDATA(bytes)[2] = 255;
    mu_assert_i64_eq(1, convertfloat(&bytes));
    mu_assert_i64_eq(VFF_TYP_FLOAT, bytes->data_storage_type);
    mu_assert_i64_eq(3, bytes->row_size);
    mu_assert(FLOATDATA(bytes)[0] == 0.0f && FLOATDATA(bytes)[1] == 7.0f &&
                  FLOATDATA(bytes)[2] == 255.0f,
              "U8 values are preserved");
    /* Already float: nothing to do. */
    struct xvimage *same = bytes;
    mu_assert_i64_eq(1, convertfloat(&bytes));
    mu_assert(bytes == same, "a float image is left in place");
    freeimage(bytes);

    struct xvimage *longs = allocimage(NULL, 2, 2, 1, VFF_TYP_4_BYTE);
    mu_assert(longs != NULL, "allocimage must succeed");
    SLONGDATA(longs)[0] = -5;
    SLONGDATA(longs)[1] = 0;
    SLONGDATA(longs)[2] = 123456;
    SLONGDATA(longs)[3] = -1;
    mu_assert_i64_eq(1, convertfloat(&longs));
    mu_assert_i64_eq(VFF_TYP_FLOAT, longs->data_storage_type);
    mu_assert(FLOATDATA(longs)[0] == -5.0f && FLOATDATA(longs)[2] == 123456.0f &&
                  FLOATDATA(longs)[3] == -1.0f,
              "I32 values are preserved");
    freeimage(longs);
}

MU_TEST(convertfloat_rejects_unsupported_type_and_keeps_image)
{
    struct xvimage *doubles = allocimage(NULL, 2, 1, 1, VFF_TYP_DOUBLE);
    mu_assert(doubles != NULL, "allocimage must succeed");
    struct xvimage *before = doubles;
    mu_assert_i64_eq(0, convertfloat(&doubles));
    mu_assert(doubles == before, "the image is left untouched on failure");
    freeimage(doubles);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(alloc_free_roundtrip_all_types);
    MU_RUN_TEST(alloc_without_name_and_free_null);
    MU_RUN_TEST(allocimage_rejects_bad_type_and_sizes);
    MU_RUN_TEST(allocimage_overflow_returns_null);
    MU_RUN_TEST(copyimage_is_deep);
    MU_RUN_TEST(copyimage_without_name);
    MU_RUN_TEST(copy2image_copies_and_rejects_mismatches);
    MU_RUN_TEST(razimage_zeroes);
    MU_RUN_TEST(convertfloat_converts_values);
    MU_RUN_TEST(convertfloat_rejects_unsupported_type_and_keeps_image);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

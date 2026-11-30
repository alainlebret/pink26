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
 * Unit tests of image allocation, wrapping and geometry (pink26/image.h).
 */

#include <stdint.h>
#include <pink26/image.h>
#include "p26_test_helpers.h"

MU_TEST(alloc_2d_gives_zeroed_owned_image)
{
    p26_index shape[2] = {3, 4};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &img));
    mu_assert(img != NULL, "img should not be NULL");
    mu_assert_i64_eq(4, p26_rs(img));
    mu_assert_i64_eq(3, p26_cs(img));
    mu_assert_i64_eq(1, p26_ds(img));
    mu_assert_i64_eq(1, img->owns_data);
    mu_check(img->voxel[0] == 1.0);
    mu_check(img->voxel[1] == 1.0);
    mu_check(img->voxel[2] == 1.0);
    const uint8_t *pixels = img->data;
    for (int i = 0; i < 12; i++)
        mu_assert_i64_eq(0, pixels[i]);
    p26_image_free(img);
}

MU_TEST(alloc_3d_f64_has_numpy_shape_and_byte_count)
{
    p26_index shape[3] = {2, 3, 4};
    p26_image *img = NULL;
    p26_index pixel_count = 0;
    size_t byte_count = 0;
    mu_assert_status(P26_OK, p26_checked_count(3, shape, P26_F64, &pixel_count, &byte_count));
    mu_assert_i64_eq(24, pixel_count);
    mu_assert_i64_eq(24 * sizeof(double), byte_count);
    mu_assert_status(P26_OK, p26_image_alloc(3, shape, P26_F64, &img));
    mu_assert(img != NULL, "img should not be NULL");
    mu_assert_i64_eq(2, p26_ds(img));
    mu_assert_i64_eq(3, p26_cs(img));
    mu_assert_i64_eq(4, p26_rs(img));
    p26_image_free(img);
}

MU_TEST(checked_count_leaves_outputs_untouched_on_error)
{
    p26_index shape[2] = {0, 5};
    p26_index pixel_count = -7;
    size_t byte_count = 7;
    mu_assert_status(P26_E_INVALID_ARG,
                     p26_checked_count(2, shape, P26_U8, &pixel_count, &byte_count));
    mu_assert_i64_eq(-7, pixel_count);
    mu_assert_i64_eq(7, byte_count);
}

MU_TEST(alloc_rejects_ndim_other_than_2_or_3)
{
    p26_index shape[4] = {2, 2, 2, 2};
    p26_image *img = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_alloc(1, shape, P26_U8, &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert_status(P26_E_INVALID_ARG, p26_image_alloc(4, shape, P26_U8, &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(alloc_rejects_nonpositive_dimensions)
{
    p26_index zero_rows[2] = {0, 5}, negative_rows[2] = {-1, 5};
    p26_image *img = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_alloc(2, zero_rows, P26_U8, &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert_status(P26_E_INVALID_ARG, p26_image_alloc(2, negative_rows, P26_U8, &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(alloc_rejects_sizes_that_overflow)
{
    p26_index too_many_pixels[2] = {INT64_MAX / 2, 3};
    p26_index too_many_bytes[3] = {(p26_index)1 << 21, (p26_index)1 << 21, (p26_index)1 << 21};
    p26_image *img = NULL;
    mu_assert_status(P26_E_OVERFLOW, p26_image_alloc(2, too_many_pixels, P26_U8, &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert_status(P26_E_OVERFLOW, p26_image_alloc(3, too_many_bytes, P26_F64, &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(alloc_rejects_unknown_dtype_and_sizes_are_known)
{
    p26_index shape[2] = {2, 2};
    p26_image *img = NULL;
    mu_assert_status(P26_E_TYPE, p26_image_alloc(2, shape, (p26_dtype)2, &img));
    mu_assert(img == NULL, "img should be NULL");
    mu_assert_i64_eq(0, p26_dtype_size((p26_dtype)2));
    mu_assert_i64_eq(1, p26_dtype_size(P26_U8));
    mu_assert_i64_eq(4, p26_dtype_size(P26_I32));
    mu_assert_i64_eq(4, p26_dtype_size(P26_F32));
    mu_assert_i64_eq(8, p26_dtype_size(P26_F64));
}

MU_TEST(wrap_shares_caller_data_without_owning_it)
{
    uint8_t buffer[6] = {1, 2, 3, 4, 5, 6};
    p26_index shape[2] = {2, 3};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_U8, buffer, &img));
    mu_assert(img != NULL, "img should not be NULL");
    mu_assert(img->data == buffer, "wrap must share the caller's buffer, not copy it");
    mu_assert_i64_eq(0, img->owns_data);
    p26_image_free(img);
    mu_assert_i64_eq(6, buffer[5]);
}

/* Freeing NULL must be a silent no-op (and must not crash under ASan). */
MU_TEST(free_accepts_null_silently)
{
    p26_clear_error();
    p26_image_free(NULL);
    mu_assert_string_eq("", p26_last_error());
}

/* Like the readers, alloc and wrap empty *out first: a caller that ignores
   the status never sees a stale pointer. */
MU_TEST(alloc_and_wrap_set_out_to_null_on_error)
{
    uint8_t buffer[4] = {0};
    p26_index shape[2] = {2, 2}, bad_shape[2] = {0, 2};
    p26_image stale;
    p26_image *img = &stale;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_alloc(2, bad_shape, P26_U8, &img));
    mu_assert(img == NULL, "img should be NULL");
    img = &stale;
    mu_assert_status(P26_E_TYPE, p26_image_alloc(2, shape, (p26_dtype)2, &img));
    mu_assert(img == NULL, "img should be NULL");
    img = &stale;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_wrap(2, bad_shape, P26_U8, buffer, &img));
    mu_assert(img == NULL, "img should be NULL");
    img = &stale;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_wrap(2, shape, P26_U8, NULL, &img));
    mu_assert(img == NULL, "img should be NULL");
}

MU_TEST(validate_accepts_allocated_and_wrapped_images)
{
    uint8_t buffer[6] = {0};
    p26_index shape_2d[2] = {2, 3}, shape_3d[3] = {2, 3, 4};
    p26_image *wrapped = NULL, *allocated = NULL;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape_2d, P26_U8, buffer, &wrapped));
    mu_assert_status(P26_OK, p26_image_alloc(3, shape_3d, P26_F64, &allocated));
    mu_assert_status(P26_OK, p26_image_validate(wrapped));
    mu_assert_status(P26_OK, p26_image_validate(allocated));
    p26_image_free(wrapped);
    p26_image_free(allocated);
}

/* Each field of a corrupted descriptor is reported with its value. */
MU_TEST(validate_rejects_each_corrupted_field)
{
    p26_index shape[2] = {2, 3};
    p26_image *img = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_validate(NULL));
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &img));

    void *pixels = img->data;
    img->data = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_validate(img));
    mu_assert(strstr(p26_last_error(), "data") != NULL,
              "the error message should contain \"data\"");
    img->data = pixels;

    img->ndim = 0;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_validate(img));
    mu_assert(strstr(p26_last_error(), "ndim must be 2 or 3, got 0") != NULL,
              "the error message should contain \"ndim must be 2 or 3, got 0\"");
    img->ndim = 2;

    img->shape[1] = 0;
    mu_assert_status(P26_E_INVALID_ARG, p26_image_validate(img));
    mu_assert(strstr(p26_last_error(), "shape[1] = 0") != NULL,
              "the error message should contain \"shape[1] = 0\"");
    img->shape[1] = INT64_MAX;
    mu_assert_status(P26_E_OVERFLOW, p26_image_validate(img));
    img->shape[1] = 3;

    img->dtype = (p26_dtype)2;
    mu_assert_status(P26_E_TYPE, p26_image_validate(img));
    mu_assert(strstr(p26_last_error(), "dtype 2") != NULL,
              "the error message should contain \"dtype 2\"");
    img->dtype = P26_U8;

    mu_assert_status(P26_OK, p26_image_validate(img));
    p26_image_free(img);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(alloc_2d_gives_zeroed_owned_image);
    MU_RUN_TEST(alloc_3d_f64_has_numpy_shape_and_byte_count);
    MU_RUN_TEST(checked_count_leaves_outputs_untouched_on_error);
    MU_RUN_TEST(alloc_rejects_ndim_other_than_2_or_3);
    MU_RUN_TEST(alloc_rejects_nonpositive_dimensions);
    MU_RUN_TEST(alloc_rejects_sizes_that_overflow);
    MU_RUN_TEST(alloc_rejects_unknown_dtype_and_sizes_are_known);
    MU_RUN_TEST(wrap_shares_caller_data_without_owning_it);
    MU_RUN_TEST(free_accepts_null_silently);
    MU_RUN_TEST(alloc_and_wrap_set_out_to_null_on_error);
    MU_RUN_TEST(validate_accepts_allocated_and_wrapped_images);
    MU_RUN_TEST(validate_rejects_each_corrupted_field);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

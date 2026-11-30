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
 * Unit tests of the p26_image <-> struct xvimage adapter (src/include/xv.h).
 */

#include <stdint.h>
#include "p26_test_helpers.h"
#include <pink26/image.h>
#include "xv.h"

MU_TEST(to_xv_fills_every_field_and_shares_data)
{
    float pixels[24] = {0};
    p26_index shape[3] = {2, 3, 4};
    p26_image *img = NULL;
    struct xvimage xv;
    mu_assert_status(P26_OK, p26_image_wrap(3, shape, P26_F32, pixels, &img));
    img->voxel[0] = 0.5;
    img->voxel[1] = 1.5;
    img->voxel[2] = 2.5;
    mu_assert_status(P26_OK, p26_to_xv(img, &xv));
    mu_assert_i64_eq(4, xv.row_size);
    mu_assert_i64_eq(3, xv.col_size);
    mu_assert_i64_eq(2, xv.depth_size);
    mu_assert_i64_eq(1, xv.time_size);
    mu_assert_i64_eq(1, xv.num_data_bands);
    mu_assert_i64_eq(VFF_TYP_FLOAT, xv.data_storage_type);
    mu_check(xv.xdim == 0.5);
    mu_check(xv.ydim == 1.5);
    mu_check(xv.zdim == 2.5);
    mu_assert(xv.image_data == (void *)pixels, "xv must share the pixel buffer, not copy it");
    mu_assert(FLOATDATA(&xv) == pixels, "FLOATDATA must point to the pixel buffer");
    mu_assert(UCHARDATA(&xv) == (uint8_t *)pixels, "UCHARDATA must point to the pixel buffer");
    mu_assert_i64_eq(4, rowsize(&xv));
    mu_assert_i64_eq(0, xv.memoryOwned);
    mu_assert(xv.name == NULL, "xv.name should be NULL");
    mu_assert_i64_eq(0, xv.xmin);
    mu_assert_i64_eq(3, xv.xmax);
    mu_assert_i64_eq(0, xv.ymin);
    mu_assert_i64_eq(2, xv.ymax);
    mu_assert_i64_eq(0, xv.zmin);
    mu_assert_i64_eq(1, xv.zmax);
    p26_image_free(img);
}

MU_TEST(roundtrip_2d_f64_keeps_shape_data_and_voxel)
{
    double pixels[12] = {0};
    p26_index shape[3] = {3, 4, 1};
    p26_image *img = NULL, *back = NULL;
    struct xvimage xv;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_F64, pixels, &img));
    img->voxel[0] = 2.0;
    img->voxel[1] = 3.0;
    mu_assert_status(P26_OK, p26_to_xv(img, &xv));
    mu_assert_status(P26_OK, p26_from_xv(&xv, &back));
    mu_assert(back != NULL, "back should not be NULL");
    mu_assert_i64_eq(2, back->ndim);
    mu_assert_i64_eq(3, back->shape[0]);
    mu_assert_i64_eq(4, back->shape[1]);
    mu_assert_i64_eq(1, back->shape[2]);
    mu_assert_i64_eq(P26_F64, back->dtype);
    mu_assert(back->data == (void *)pixels, "the round trip must share the pixel buffer");
    mu_assert_i64_eq(0, back->owns_data);
    mu_check(back->voxel[0] == 2.0);
    mu_check(back->voxel[1] == 3.0);
    mu_check(back->voxel[2] == 1.0);
    p26_image_free(back);
    p26_image_free(img);
}

MU_TEST(roundtrip_3d_u8_keeps_shape_and_data)
{
    uint8_t pixels[24] = {0};
    p26_index shape[3] = {2, 3, 4};
    p26_image *img = NULL, *back = NULL;
    struct xvimage xv;
    mu_assert_status(P26_OK, p26_image_wrap(3, shape, P26_U8, pixels, &img));
    mu_assert_status(P26_OK, p26_to_xv(img, &xv));
    mu_assert_status(P26_OK, p26_from_xv(&xv, &back));
    mu_assert(back != NULL, "back should not be NULL");
    mu_assert_i64_eq(3, back->ndim);
    mu_assert_i64_eq(2, back->shape[0]);
    mu_assert_i64_eq(3, back->shape[1]);
    mu_assert_i64_eq(4, back->shape[2]);
    mu_assert(back->data == (void *)pixels, "the round trip must share the pixel buffer");
    p26_image_free(back);
    p26_image_free(img);
}

MU_TEST(from_xv_rejects_bands_time_and_unknown_types)
{
    int32_t pixels[6] = {0};
    p26_index shape[3] = {2, 3, 1};
    p26_image *img = NULL, *back = NULL;
    struct xvimage xv;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_I32, pixels, &img));
    mu_assert_status(P26_OK, p26_to_xv(img, &xv));
    xv.num_data_bands = 3;
    mu_assert_status(P26_E_UNSUPPORTED, p26_from_xv(&xv, &back));
    mu_assert(back == NULL, "back should be NULL");
    xv.num_data_bands = 1;
    xv.time_size = 2;
    mu_assert_status(P26_E_UNSUPPORTED, p26_from_xv(&xv, &back));
    mu_assert(back == NULL, "back should be NULL");
    xv.time_size = 1;
    xv.data_storage_type = VFF_TYP_2_BYTE;
    mu_assert_status(P26_E_TYPE, p26_from_xv(&xv, &back));
    mu_assert(back == NULL, "back should be NULL");
    p26_image_free(img);
}

/* A corrupted descriptor must be rejected before its shape is read
   (p26_rs() of an image with ndim 0 would read shape[-1]). */
MU_TEST(to_xv_rejects_invalid_descriptors)
{
    uint8_t pixels[6] = {0};
    p26_index shape[2] = {2, 3};
    p26_image *img = NULL;
    struct xvimage xv;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_U8, pixels, &img));

    img->ndim = 0;
    mu_assert_status(P26_E_INVALID_ARG, p26_to_xv(img, &xv));
    mu_assert(strstr(p26_last_error(), "ndim") != NULL,
              "the error message should contain \"ndim\"");
    img->ndim = 4;
    mu_assert_status(P26_E_INVALID_ARG, p26_to_xv(img, &xv));
    img->ndim = 2;

    img->data = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_to_xv(img, &xv));
    mu_assert(strstr(p26_last_error(), "data") != NULL,
              "the error message should contain \"data\"");
    img->data = pixels;

    img->dtype = (p26_dtype)2;
    mu_assert_status(P26_E_TYPE, p26_to_xv(img, &xv));
    img->dtype = P26_U8;

    p26_image_free(img);
}

MU_TEST(to_xv_maps_each_dtype_to_its_pink_storage_type)
{
    double pixels[6] = {0}; /* large enough for every pixel type */
    p26_index shape[2] = {2, 3};
    const p26_dtype dtypes[4] = {P26_U8, P26_I32, P26_F32, P26_F64};
    const int32_t pink_types[4] = {VFF_TYP_1_BYTE, VFF_TYP_4_BYTE, VFF_TYP_FLOAT, VFF_TYP_DOUBLE};
    for (int t = 0; t < 4; t++) {
        p26_image *img = NULL;
        struct xvimage xv;
        mu_assert_status(P26_OK, p26_image_wrap(2, shape, dtypes[t], pixels, &img));
        mu_assert_status(P26_OK, p26_to_xv(img, &xv));
        mu_assert_i64_eq(pink_types[t], xv.data_storage_type);
        p26_image_free(img);
    }
}

/* xv.h documents every size of xv as positive: a depth or time size of 0
   describes no pixel at all. */
MU_TEST(from_xv_rejects_zero_depth_or_time)
{
    uint8_t pixels[6] = {0};
    p26_index shape[2] = {2, 3};
    p26_image *img = NULL, *back = NULL;
    struct xvimage xv;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_U8, pixels, &img));
    mu_assert_status(P26_OK, p26_to_xv(img, &xv));

    xv.depth_size = 0;
    mu_assert_status(P26_E_INVALID_ARG, p26_from_xv(&xv, &back));
    mu_assert(back == NULL, "back should be NULL");
    mu_assert(strstr(p26_last_error(), "depth_size") != NULL,
              "the error message should contain \"depth_size\"");
    p26_image_free(back);
    back = NULL;
    xv.depth_size = 1;

    xv.time_size = 0;
    mu_assert_status(P26_E_INVALID_ARG, p26_from_xv(&xv, &back));
    mu_assert(back == NULL, "back should be NULL");
    mu_assert(strstr(p26_last_error(), "time_size") != NULL,
              "the error message should contain \"time_size\"");
    p26_image_free(back);

    p26_image_free(img);
}

MU_TEST(adapter_rejects_null_arguments)
{
    struct xvimage xv;
    p26_image *out = NULL;
    mu_assert_status(P26_E_INVALID_ARG, p26_to_xv(NULL, &xv));
    mu_assert_status(P26_E_INVALID_ARG, p26_from_xv(NULL, &out));
    mu_assert_status(P26_E_INVALID_ARG, p26_from_xv(&xv, NULL));
}

/* -DMC_64_BITS must make Pink's index_t 64-bit, like p26_index. */
MU_TEST(pink_index_t_is_64_bits)
{
    mu_assert_i64_eq(8, sizeof(index_t));
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(to_xv_fills_every_field_and_shares_data);
    MU_RUN_TEST(roundtrip_2d_f64_keeps_shape_data_and_voxel);
    MU_RUN_TEST(roundtrip_3d_u8_keeps_shape_and_data);
    MU_RUN_TEST(from_xv_rejects_bands_time_and_unknown_types);
    MU_RUN_TEST(to_xv_rejects_invalid_descriptors);
    MU_RUN_TEST(to_xv_maps_each_dtype_to_its_pink_storage_type);
    MU_RUN_TEST(from_xv_rejects_zero_depth_or_time);
    MU_RUN_TEST(adapter_rejects_null_arguments);
    MU_RUN_TEST(pink_index_t_is_64_bits);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

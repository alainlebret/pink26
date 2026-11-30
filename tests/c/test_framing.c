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
 * Unit tests of the framing helper (src/include/framing.h).
 */

#include <stdint.h>
#include <string.h>
#include <pink26/image.h>
#include "framing.h"
#include "p26_test_helpers.h"

/* Allocates a U8 image of the given interior shape holding the given values. */
static p26_image *make_u8(int ndim, const p26_index *shape, const uint8_t *values)
{
    p26_image *image = NULL;
    if (p26_image_alloc(ndim, shape, P26_U8, &image) != P26_OK)
        return NULL;
    p26_index count = 1;
    for (int axis = 0; axis < ndim; axis++)
        count *= shape[axis];
    memcpy(image->data, values, (size_t)count);
    return image;
}

MU_TEST(index_of_interior_points)
{
    /* 2D, 3 x 2 interior (rs = 3, cs = 2), width 2: framed rows of 7 pixels. */
    const p26_index shape_2d[2] = {2, 3};
    p26_image *image_2d = NULL;
    p26_framing frame;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape_2d, P26_U8, &image_2d));
    mu_assert_status(P26_OK, p26_frame_make(image_2d, 2, &frame));
    mu_assert_i64_eq(2, frame.width);
    mu_assert_i64_eq(6, frame.shape[0]); /* 2 + 2 * 2 */
    mu_assert_i64_eq(7, frame.shape[1]); /* 3 + 2 * 2 */
    mu_assert_i64_eq(42, p26_frame_pixel_count(&frame));
    mu_assert_i64_eq(16, p26_frame_index(&frame, 0, 0, 0)); /* 2 * 7 + 2 */
    mu_assert_i64_eq(18, p26_frame_index(&frame, 2, 0, 0));
    mu_assert_i64_eq(23, p26_frame_index(&frame, 0, 1, 0)); /* 3 * 7 + 2 */
    mu_assert_i64_eq(25, p26_frame_index(&frame, 2, 1, 0));
    p26_image_free(image_2d);

    /* 3D, 2 x 2 x 2 interior, width 1: a 4 x 4 x 4 frame. */
    const p26_index shape_3d[3] = {2, 2, 2};
    p26_image *image_3d = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(3, shape_3d, P26_U8, &image_3d));
    mu_assert_status(P26_OK, p26_frame_make(image_3d, 1, &frame));
    mu_assert_i64_eq(64, p26_frame_pixel_count(&frame));
    mu_assert_i64_eq(21, p26_frame_index(&frame, 0, 0, 0)); /* 16 + 4 + 1 */
    mu_assert_i64_eq(22, p26_frame_index(&frame, 1, 0, 0));
    mu_assert_i64_eq(25, p26_frame_index(&frame, 0, 1, 0));
    mu_assert_i64_eq(26, p26_frame_index(&frame, 1, 1, 0));
    mu_assert_i64_eq(37, p26_frame_index(&frame, 0, 0, 1));
    mu_assert_i64_eq(42, p26_frame_index(&frame, 1, 1, 1));
    p26_image_free(image_3d);
}

MU_TEST(frame_does_not_touch_the_z_axis_in_2d)
{
    const p26_index shape[2] = {2, 3};
    p26_image *image = NULL;
    p26_framing frame;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_frame_make(image, 1, &frame));
    mu_assert_i64_eq(2, frame.ndim);
    mu_assert_i64_eq(1, frame.ds);
    mu_assert_i64_eq(1, frame.shape[2]);
    p26_image_free(image);
}

MU_TEST(copy_round_trip)
{
    const p26_index shape[2] = {2, 3};
    const uint8_t values[6] = {1, 2, 3, 0, 5, 6};
    const uint8_t mask_values[6] = {1, 1, 0, 1, 0, 1};
    const uint8_t within_values[6] = {1, 0, 1, 1, 1, 1};
    p26_image *source = make_u8(2, shape, values);
    p26_image *mask = make_u8(2, shape, mask_values);
    p26_image *within = make_u8(2, shape, within_values);
    p26_image *out = NULL;
    p26_image *framed = NULL;
    p26_framing frame;
    mu_assert(source != NULL && mask != NULL && within != NULL, "allocation failed");
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &out));
    mu_assert_status(P26_OK, p26_frame_make(source, 2, &frame));

    /* values go in and out verbatim */
    mu_assert_status(P26_OK, p26_frame_alloc(&frame, 0, &framed));
    p26_frame_copy_values_in(source, &frame, framed);
    mu_assert_i64_eq(5, ((const uint8_t *)framed->data)[p26_frame_index(&frame, 1, 1, 0)]);
    p26_frame_copy_values_out(framed, &frame, out);
    mu_assert(memcmp(out->data, values, sizeof values) == 0, "values changed");
    p26_image_free(framed);

    /* mask without within: 0/1 out, on_value inside the frame */
    mu_assert_status(P26_OK, p26_frame_alloc(&frame, 0, &framed));
    p26_frame_copy_mask_in(mask, NULL, &frame, 255, framed);
    mu_assert_i64_eq(255, ((const uint8_t *)framed->data)[p26_frame_index(&frame, 0, 0, 0)]);
    p26_frame_copy_mask_out(framed, &frame, out);
    mu_assert(memcmp(out->data, mask_values, sizeof mask_values) == 0, "mask changed");
    p26_image_free(framed);

    /* mask restricted by within: mask AND within */
    const uint8_t expected[6] = {1, 0, 0, 1, 0, 1};
    mu_assert_status(P26_OK, p26_frame_alloc(&frame, 0, &framed));
    p26_frame_copy_mask_in(mask, within, &frame, 1, framed);
    p26_frame_copy_mask_out(framed, &frame, out);
    mu_assert(memcmp(out->data, expected, sizeof expected) == 0, "within ignored");
    p26_image_free(framed);

    p26_image_free(source);
    p26_image_free(mask);
    p26_image_free(within);
    p26_image_free(out);
}

MU_TEST(rejects_side_that_cannot_grow)
{
    p26_image image;
    p26_framing frame;
    memset(&image, 0, sizeof image);
    image.ndim = 2;
    image.dtype = P26_U8;
    image.shape[0] = 1;
    image.shape[1] = PTRDIFF_MAX - 3; /* + 2 * 2 wraps */
    image.shape[2] = 1;
    mu_assert_status(P26_E_OVERFLOW, p26_frame_make(&image, 2, &frame));
    /* each side fits, but the framed pixel count does not */
    image.shape[0] = PTRDIFF_MAX / 2;
    image.shape[1] = PTRDIFF_MAX / 2;
    mu_assert_status(P26_E_OVERFLOW, p26_frame_make(&image, 1, &frame));
}

MU_TEST(frame_keeps_fill_value)
{
    const p26_index shape[2] = {1, 2};
    const uint8_t values[2] = {7, 8};
    p26_image *source = make_u8(2, shape, values);
    p26_image *framed = NULL;
    p26_framing frame;
    mu_assert(source != NULL, "allocation failed");
    mu_assert_status(P26_OK, p26_frame_make(source, 1, &frame));
    mu_assert_status(P26_OK, p26_frame_alloc(&frame, 9, &framed));
    p26_frame_copy_values_in(source, &frame, framed);
    const uint8_t *pixels = framed->data;
    for (p26_index i = 0; i < p26_frame_pixel_count(&frame); i++) {
        const int interior =
            i == p26_frame_index(&frame, 0, 0, 0) || i == p26_frame_index(&frame, 1, 0, 0);
        if (!interior)
            mu_assert_i64_eq(9, pixels[i]);
    }
    p26_image_free(framed);
    p26_image_free(source);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(index_of_interior_points);
    MU_RUN_TEST(frame_does_not_touch_the_z_axis_in_2d);
    MU_RUN_TEST(copy_round_trip);
    MU_RUN_TEST(rejects_side_that_cannot_grow);
    MU_RUN_TEST(frame_keeps_fill_value);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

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
 * Tests of the topological numbers, simple points and point types
 * (include/pink26/topology.h). Expected values come from the definitions of
 * Bertrand 1994: T_n counts the n-components of X ∩ N*(p) adjacent to p and
 * T-bar the n-bar-components of X-bar ∩ N*(p) adjacent to p, where N* is the
 * 26-neighborhood for connectivity 26 and the 18-neighborhood for 6 (so
 * T-bar uses N*18 for a 26-object and N*26 for a 6-object); N*8 in 2D.
 */

#include <pink26/topology.h>
#include "p26_test_helpers.h"

/* Builds an owned U8 image from a (cs, rs) or (ds, cs, rs) shape; every pixel is 0. */
static p26_image *make_image(int ndim, p26_index d0, p26_index d1, p26_index d2)
{
    const p26_index shape[3] = {d0, d1, d2};
    p26_image *img = NULL;
    if (p26_image_alloc(ndim, shape, P26_U8, &img) != P26_OK)
        return NULL;
    return img;
}

static uint8_t *pixels(const p26_image *img)
{
    return (uint8_t *)img->data;
}

/* Index of pixel (x, y, z) in an image of row size rs and column size cs. */
static p26_index at(p26_index rs, p26_index cs, p26_index x, p26_index y, p26_index z)
{
    return (z * cs + y) * rs + x;
}

/* Fills the box [x0, x1] x [y0, y1] x [z0, z1] with 1. */
static void fill_box(p26_image *img, p26_index x0, p26_index x1, p26_index y0, p26_index y1,
                     p26_index z0, p26_index z1)
{
    for (p26_index z = z0; z <= z1; z++)
        for (p26_index y = y0; y <= y1; y++)
            for (p26_index x = x0; x <= x1; x++)
                pixels(img)[at(p26_rs(img), p26_cs(img), x, y, z)] = 1;
}

/* Type of one pixel; -1 if the call fails. */
static int type_at(const p26_image *img, int connectivity, p26_index index)
{
    p26_image *types = NULL;
    if (p26_point_types(img, connectivity, &types) != P26_OK)
        return -1;
    const int type = pixels(types)[index];
    p26_image_free(types);
    return type;
}

/* T (which = 0) or T-bar (which = 1) at one pixel via the image version; -1 on failure. */
static int number_at(const p26_image *img, int connectivity, p26_index index, int which)
{
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    if (p26_topological_numbers(img, connectivity, &t, &tbar) != P26_OK)
        return -1;
    const int value = pixels(which ? tbar : t)[index];
    p26_image_free(t);
    p26_image_free(tbar);
    return value;
}

MU_TEST(isolated_pixel_2d)
{
    p26_image *img = make_image(2, 5, 5, 0);
    fill_box(img, 2, 2, 2, 2, 0, 0);
    const p26_index center = at(5, 5, 2, 2, 0);
    const int connectivities[2] = {4, 8};
    for (int i = 0; i < 2; i++) {
        /* No object neighbor: T = 0; the 8 background neighbors form one component: T-bar = 1. */
        mu_assert_i64_eq(0, number_at(img, connectivities[i], center, 0));
        mu_assert_i64_eq(1, number_at(img, connectivities[i], center, 1));
        mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(img, connectivities[i], center));
    }
    p26_image_free(img);
}

MU_TEST(interior_pixel_2d)
{
    p26_image *img = make_image(2, 5, 5, 0);
    fill_box(img, 1, 3, 1, 3, 0, 0);
    const p26_index center = at(5, 5, 2, 2, 0);
    const int connectivities[2] = {4, 8};
    for (int i = 0; i < 2; i++) {
        /* All 8 neighbors are object: one component (T = 1), no background neighbor (T-bar = 0). */
        mu_assert_i64_eq(1, number_at(img, connectivities[i], center, 0));
        mu_assert_i64_eq(0, number_at(img, connectivities[i], center, 1));
        mu_assert_i64_eq(P26_POINT_INTERIOR, type_at(img, connectivities[i], center));
    }
    p26_image_free(img);
}

MU_TEST(line_middle_is_separating)
{
    p26_image *img = make_image(2, 5, 5, 0);
    fill_box(img, 1, 3, 2, 2, 0, 0);
    const int connectivities[2] = {4, 8};
    for (int i = 0; i < 2; i++) {
        const int n = connectivities[i];
        /* Middle: left and right neighbors are not adjacent: T = 2; above and below are two
           background components: T-bar = 2. */
        mu_assert_i64_eq(2, number_at(img, n, at(5, 5, 2, 2, 0), 0));
        mu_assert_i64_eq(2, number_at(img, n, at(5, 5, 2, 2, 0), 1));
        mu_assert_i64_eq(P26_POINT_SEPARATING, type_at(img, n, at(5, 5, 2, 2, 0)));
        /* Ends: one object neighbor (T = 1) and the background around is connected (T-bar = 1). */
        mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(img, n, at(5, 5, 1, 2, 0)));
        mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(img, n, at(5, 5, 3, 2, 0)));
        /* A background pixel is BACKGROUND whatever its numbers. */
        mu_assert_i64_eq(P26_POINT_BACKGROUND, type_at(img, n, at(5, 5, 0, 0, 0)));
    }
    p26_image_free(img);
}

MU_TEST(cross_center_is_multiple)
{
    /* Plus-shaped cross. With 8-connectivity the four arms touch by their corners (up and left
       differ by (1, 1)): T8 = 1, and no background pixel is 4-adjacent to the center: T-bar4 = 0,
       so the center is INTERIOR. The brief's "T = 4" holds for 4-connectivity only. */
    p26_image *img = make_image(2, 5, 5, 0);
    fill_box(img, 1, 3, 2, 2, 0, 0);
    fill_box(img, 2, 2, 1, 3, 0, 0);
    const p26_index center = at(5, 5, 2, 2, 0);
    /* 4-connectivity: the arms are 4 separate components: T4 = 4; the 4 corners are 4 separate
       background components 8-adjacent to the center: T-bar8 = 4. */
    mu_assert_i64_eq(4, number_at(img, 4, center, 0));
    mu_assert_i64_eq(4, number_at(img, 4, center, 1));
    mu_assert_i64_eq(P26_POINT_MULTIPLE, type_at(img, 4, center));
    mu_assert_i64_eq(1, number_at(img, 8, center, 0));
    mu_assert_i64_eq(0, number_at(img, 8, center, 1));
    mu_assert_i64_eq(P26_POINT_INTERIOR, type_at(img, 8, center));
    p26_image_free(img);
}

MU_TEST(t6_ignores_corner_voxels)
{
    /* Regression: T6 is taken over N*18, not N*26. Object around the center (1, 1, 1) of a
       3x3x3 image, at offsets (x, y, z): (0,0,1), (0,1,1), (1,0,0), (1,1,0) and the corner
       (1,1,1). In N*18 the corner does not exist; (0,0,1)-(0,1,1) and (1,0,0)-(1,1,0) are two
       6-components (no face contact between the pairs): T6 = 2. Were the corner counted, it
       would join (0,1,1) and (1,1,0) (6-adjacent to it): T = 1. */
    p26_image *img = make_image(3, 3, 3, 3);
    const p26_index offsets[5][3] = {{0, 0, 1}, {0, 1, 1}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}};
    for (int i = 0; i < 5; i++)
        pixels(img)[at(3, 3, 1 + offsets[i][0], 1 + offsets[i][1], 1 + offsets[i][2])] = 1;
    const p26_index center = at(3, 3, 1, 1, 1);
    mu_assert_i64_eq(2, number_at(img, 6, center, 0));
    /* With 26-connectivity all five voxels are 26-adjacent to each other: T26 = 1. */
    mu_assert_i64_eq(1, number_at(img, 26, center, 0));
    p26_image_free(img);
}

MU_TEST(isolated_voxel_3d)
{
    p26_image *img = make_image(3, 3, 3, 3);
    fill_box(img, 1, 1, 1, 1, 1, 1);
    const p26_index center = at(3, 3, 1, 1, 1);
    const int connectivities[2] = {6, 26};
    for (int i = 0; i < 2; i++) {
        /* No object neighbor: T = 0; the background of N*26 (6-object) or N*18 (26-object) is one
         * component: T-bar = 1. */
        mu_assert_i64_eq(0, number_at(img, connectivities[i], center, 0));
        mu_assert_i64_eq(1, number_at(img, connectivities[i], center, 1));
        mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(img, connectivities[i], center));
    }
    p26_image_free(img);
}

MU_TEST(interior_voxel_3d)
{
    p26_image *img = make_image(3, 5, 5, 5);
    fill_box(img, 1, 3, 1, 3, 1, 3);
    const p26_index center = at(5, 5, 2, 2, 2);
    const int connectivities[2] = {6, 26};
    for (int i = 0; i < 2; i++) {
        /* All neighbors are object: T = 1, no background neighbor in N*26 or N*18: T-bar = 0. */
        mu_assert_i64_eq(1, number_at(img, connectivities[i], center, 0));
        mu_assert_i64_eq(0, number_at(img, connectivities[i], center, 1));
        mu_assert_i64_eq(P26_POINT_INTERIOR, type_at(img, connectivities[i], center));
    }
    p26_image_free(img);
}

MU_TEST(simple_face_voxel_3d)
{
    p26_image *img = make_image(3, 5, 5, 5);
    fill_box(img, 1, 3, 1, 3, 1, 3);
    /* Center of the face x = 3: its 17 neighbors with x <= 3 are object (one component, T = 1).
       The background neighbors with x = 4 (9 in N*26 for a 6-object, the 5 of N*18 for a
       26-object) each form one component (T-bar = 1). */
    const p26_index face = at(5, 5, 3, 2, 2);
    const int connectivities[2] = {6, 26};
    for (int i = 0; i < 2; i++) {
        mu_assert_i64_eq(1, number_at(img, connectivities[i], face, 0));
        mu_assert_i64_eq(1, number_at(img, connectivities[i], face, 1));
        mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(img, connectivities[i], face));
    }
    p26_image_free(img);
}

MU_TEST(plane_voxel_is_other_3d)
{
    p26_image *img = make_image(3, 5, 5, 5);
    fill_box(img, 0, 4, 0, 4, 2, 2);
    /* Center of a one-voxel-thick plane z = 2: its 8 in-plane neighbors form one component
       (T = 1); the background above and below the plane are two components (T-bar = 2).
       Removing the voxel would pierce a hole through the surface: type OTHER. */
    const p26_index center = at(5, 5, 2, 2, 2);
    const int connectivities[2] = {6, 26};
    for (int i = 0; i < 2; i++) {
        mu_assert_i64_eq(1, number_at(img, connectivities[i], center, 0));
        mu_assert_i64_eq(2, number_at(img, connectivities[i], center, 1));
        mu_assert_i64_eq(P26_POINT_OTHER, type_at(img, connectivities[i], center));
    }
    p26_image_free(img);
}

MU_TEST(border_points_see_background_outside)
{
    /* One pixel at (0, 0) of a 3x3 image: the outside is background, so it is isolated. */
    p26_image *corner = make_image(2, 3, 3, 0);
    fill_box(corner, 0, 0, 0, 0, 0, 0);
    mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(corner, 4, 0));
    mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(corner, 8, 0));
    p26_image_free(corner);

    /* Full first row of a 3-row, 4-column image: each end has one object neighbor (T = 1) and the
       background around it (outside included) is one component (T-bar = 1): SIMPLE. */
    p26_image *row = make_image(2, 3, 4, 0);
    fill_box(row, 0, 3, 0, 0, 0, 0);
    mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(row, 4, at(4, 3, 0, 0, 0)));
    mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(row, 4, at(4, 3, 3, 0, 0)));
    mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(row, 8, at(4, 3, 0, 0, 0)));
    mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(row, 8, at(4, 3, 3, 0, 0)));
    /* An inner point of the row has two separated object neighbors: T = 2. */
    mu_assert_i64_eq(P26_POINT_SEPARATING, type_at(row, 8, at(4, 3, 1, 0, 0)));
    p26_image_free(row);
}

MU_TEST(tiny_images)
{
    p26_image *one = make_image(2, 1, 1, 0);
    p26_image *line = make_image(2, 1, 5, 0);
    p26_image *voxel = make_image(3, 1, 1, 1);
    /* A lone object pixel has no object neighbor: ISOLATED; a lone background pixel: BACKGROUND. */
    mu_assert_i64_eq(P26_POINT_BACKGROUND, type_at(one, 4, 0));
    pixels(one)[0] = 1;
    mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(one, 4, 0));
    mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(one, 8, 0));
    /* Full 1x5 row: ends have one neighbor (SIMPLE), inner pixels two separated ones (SEPARATING).
     */
    fill_box(line, 0, 4, 0, 0, 0, 0);
    mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(line, 8, 0));
    mu_assert_i64_eq(P26_POINT_SEPARATING, type_at(line, 8, 2));
    mu_assert_i64_eq(P26_POINT_SIMPLE, type_at(line, 8, 4));
    /* 1x1x1 object voxel: ISOLATED in both connectivities. */
    pixels(voxel)[0] = 1;
    mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(voxel, 6, 0));
    mu_assert_i64_eq(P26_POINT_ISOLATED, type_at(voxel, 26, 0));
    p26_image_free(one);
    p26_image_free(line);
    p26_image_free(voxel);
}

MU_TEST(simple_points_marks_only_simple_object_points)
{
    p26_image *img = make_image(2, 5, 5, 0);
    fill_box(img, 1, 3, 2, 2, 0, 0);
    p26_image *out = NULL;
    mu_assert_status(P26_OK, p26_simple_points(img, 8, &out));
    mu_assert_i64_eq(2, out->ndim);
    mu_assert_i64_eq(5, out->shape[0]);
    mu_assert_i64_eq(5, out->shape[1]);
    /* The two ends of the segment are simple; its middle (separating) and the background are not.
     */
    mu_assert_i64_eq(1, pixels(out)[at(5, 5, 1, 2, 0)]);
    mu_assert_i64_eq(1, pixels(out)[at(5, 5, 3, 2, 0)]);
    mu_assert_i64_eq(0, pixels(out)[at(5, 5, 2, 2, 0)]);
    mu_assert_i64_eq(0, pixels(out)[at(5, 5, 0, 0, 0)]);
    p26_image_free(out);
    p26_image_free(img);
}

MU_TEST(padded_shape_overflow)
{
    /* Unpadded: (INT64_MAX/2) * 2 bytes fits in PTRDIFF_MAX, so wrap accepts it. With the border:
       (INT64_MAX/2 + 2) * 4 exceeds it. The 16-byte buffer is never read. */
    uint8_t buffer[16] = {0};
    const p26_index shape[2] = {INT64_MAX / 2, 2};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_U8, buffer, &img));
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    mu_assert_status(P26_E_OVERFLOW, p26_topological_numbers(img, 8, &t, &tbar));
    mu_check(t == NULL && tbar == NULL);
    p26_image_free(img);
}

MU_TEST(rejects_bad_inputs)
{
    p26_image *img = make_image(2, 3, 3, 0);
    p26_image *cube = make_image(3, 3, 3, 3);
    p26_image *floats = NULL;
    const p26_index shape[2] = {3, 3};
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_I32, &floats));
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    p26_image *out = NULL;

    mu_assert_status(P26_E_TYPE, p26_topological_numbers(floats, 8, &t, &tbar));
    mu_check(t == NULL && tbar == NULL);
    mu_assert_status(P26_E_UNSUPPORTED, p26_topological_numbers(cube, 18, &t, &tbar));
    mu_check(t == NULL && tbar == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers(img, 6, &t, &tbar));
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers(cube, 8, &t, &tbar));
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers(img, 0, &t, &tbar));
    mu_check(t == NULL && tbar == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers(img, 8, NULL, &tbar));
    mu_check(tbar == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers(img, 8, &t, NULL));
    mu_check(t == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers(NULL, 8, &t, &tbar));

    mu_assert_status(P26_E_TYPE, p26_simple_points(floats, 8, &out));
    mu_check(out == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_simple_points(img, 6, &out));
    mu_check(out == NULL);
    mu_assert_status(P26_E_UNSUPPORTED, p26_point_types(cube, 18, &out));
    mu_check(out == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_point_types(img, 8, NULL));

    int number = 7;
    int number_bar = 7;
    mu_assert_status(P26_E_INVALID_ARG,
                     p26_topological_numbers_at(img, 9, 8, &number, &number_bar));
    mu_assert_status(P26_E_INVALID_ARG,
                     p26_topological_numbers_at(img, -1, 8, &number, &number_bar));
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_numbers_at(img, 0, 8, NULL, &number_bar));
    mu_assert_status(P26_E_UNSUPPORTED,
                     p26_topological_numbers_at(cube, 0, 18, &number, &number_bar));
    mu_assert_status(P26_E_TYPE, p26_topological_numbers_at(floats, 0, 8, &number, &number_bar));
    mu_assert_i64_eq(7, number);
    mu_assert_i64_eq(7, number_bar);

    p26_image_free(img);
    p26_image_free(cube);
    p26_image_free(floats);
}

/* Fills an image with pseudo-random 0/1 values (xorshift32, seed 26: reproducible). */
static void fill_random(p26_image *img, uint32_t seed)
{
    p26_index count = 1;
    for (int i = 0; i < img->ndim; i++)
        count *= img->shape[i];
    uint32_t state = seed;
    for (p26_index i = 0; i < count; i++) {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        pixels(img)[i] = (uint8_t)(state & 1u);
    }
}

/* Counts the points where the one-point version differs from the image version. */
static int count_mismatches(const p26_image *img, int connectivity)
{
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    if (p26_topological_numbers(img, connectivity, &t, &tbar) != P26_OK)
        return -1;
    p26_index count = 1;
    for (int i = 0; i < img->ndim; i++)
        count *= img->shape[i];
    int mismatches = 0;
    for (p26_index i = 0; i < count; i++) {
        int number = -1;
        int number_bar = -1;
        if (p26_topological_numbers_at(img, i, connectivity, &number, &number_bar) != P26_OK ||
            number != pixels(t)[i] || number_bar != pixels(tbar)[i])
            mismatches++;
    }
    p26_image_free(t);
    p26_image_free(tbar);
    return mismatches;
}

MU_TEST(numbers_at_matches_image_version)
{
    p26_image *flat = make_image(2, 7, 9, 0);
    p26_image *solid = make_image(3, 5, 6, 7);
    fill_random(flat, 26u);
    fill_random(solid, 26u);
    /* Both versions compute the same definition: they must agree on every point. */
    mu_assert_i64_eq(0, count_mismatches(flat, 4));
    mu_assert_i64_eq(0, count_mismatches(flat, 8));
    mu_assert_i64_eq(0, count_mismatches(solid, 6));
    mu_assert_i64_eq(0, count_mismatches(solid, 26));
    p26_image_free(flat);
    p26_image_free(solid);
}

MU_TEST_SUITE(topology_suite)
{
    MU_RUN_TEST(isolated_pixel_2d);
    MU_RUN_TEST(interior_pixel_2d);
    MU_RUN_TEST(line_middle_is_separating);
    MU_RUN_TEST(cross_center_is_multiple);
    MU_RUN_TEST(t6_ignores_corner_voxels);
    MU_RUN_TEST(isolated_voxel_3d);
    MU_RUN_TEST(interior_voxel_3d);
    MU_RUN_TEST(simple_face_voxel_3d);
    MU_RUN_TEST(plane_voxel_is_other_3d);
    MU_RUN_TEST(border_points_see_background_outside);
    MU_RUN_TEST(tiny_images);
    MU_RUN_TEST(simple_points_marks_only_simple_object_points);
    MU_RUN_TEST(padded_shape_overflow);
    MU_RUN_TEST(rejects_bad_inputs);
    MU_RUN_TEST(numbers_at_matches_image_version);
}

int main(void)
{
    MU_RUN_SUITE(topology_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

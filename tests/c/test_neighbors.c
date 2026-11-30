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
 * Unit tests of 2D and 3D neighborhoods (pink26/neighbors.h).
 */

#include <stdint.h>
#include <pink26/neighbors.h>
#include "p26_test_helpers.h"

/* Number of neighbors of pixel i that lie inside img; -1 if the
   neighborhood cannot be built. */
static int count_neighbors_inside(const p26_image *img, int connectivity, p26_index i)
{
    p26_neighborhood neighborhood;
    p26_index neighbor_index;
    int count = 0;
    if (p26_neighborhood_init(img, connectivity, &neighborhood) != P26_OK)
        return -1;
    for (int k = 0; k < neighborhood.n; k++)
        count += p26_neighbor(&neighborhood, img, i, k, &neighbor_index);
    return count;
}

MU_TEST(connectivity_must_match_ndim)
{
    p26_index shape_2d[2] = {5, 5}, shape_3d[3] = {4, 4, 4};
    p26_image *image_2d = NULL, *image_3d = NULL;
    p26_neighborhood neighborhood;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape_2d, P26_U8, &image_2d));
    mu_assert_status(P26_OK, p26_image_alloc(3, shape_3d, P26_U8, &image_3d));
    mu_assert_status(P26_OK, p26_neighborhood_init(image_2d, 4, &neighborhood));
    mu_assert_status(P26_OK, p26_neighborhood_init(image_2d, 8, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_2d, 6, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_2d, 18, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_2d, 26, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_2d, 5, &neighborhood));
    mu_assert_status(P26_OK, p26_neighborhood_init(image_3d, 6, &neighborhood));
    mu_assert_status(P26_OK, p26_neighborhood_init(image_3d, 18, &neighborhood));
    mu_assert_status(P26_OK, p26_neighborhood_init(image_3d, 26, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_3d, 4, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_3d, 8, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(NULL, 4, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image_2d, 4, NULL));
    p26_image_free(image_2d);
    p26_image_free(image_3d);
}

MU_TEST(failed_init_leaves_empty_neighborhood)
{
    p26_index shape[2] = {5, 5};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));

    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image, 6, &neighborhood));
    mu_assert_i64_eq(0, neighborhood.n);

    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(NULL, 8, &neighborhood));
    mu_assert_i64_eq(0, neighborhood.n);

    /* A corrupted descriptor must be rejected before its shape is read. */
    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    image->ndim = 4;
    mu_assert_status(P26_E_INVALID_ARG, p26_neighborhood_init(image, 8, &neighborhood));
    mu_assert_i64_eq(0, neighborhood.n);
    image->ndim = 2;

    p26_image_free(image);
}

MU_TEST(counts_2d_at_corner_border_and_center)
{
    p26_index shape[2] = {5, 5};
    p26_image *image = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));
    const p26_index corner = 0, border = 2, center = 12;
    mu_assert_i64_eq(3, count_neighbors_inside(image, 8, corner));
    mu_assert_i64_eq(5, count_neighbors_inside(image, 8, border));
    mu_assert_i64_eq(8, count_neighbors_inside(image, 8, center));
    mu_assert_i64_eq(2, count_neighbors_inside(image, 4, corner));
    mu_assert_i64_eq(3, count_neighbors_inside(image, 4, border));
    mu_assert_i64_eq(4, count_neighbors_inside(image, 4, center));
    p26_image_free(image);
}

MU_TEST(order_2d_matches_pink)
{
    p26_index shape[2] = {5, 5};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    p26_index neighbor_index = -1;
    const p26_index center = 12; /* (x, y) = (2, 2) */
    /* E, NE, N, NW, W, SW, S, SE of the center. */
    const p26_index expected_8[8] = {13, 8, 7, 6, 11, 16, 17, 18};
    const p26_index expected_4[4] = {13, 7, 11, 17};
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    mu_assert_i64_eq(8, neighborhood.n);
    for (int k = 0; k < 8; k++) {
        mu_assert_i64_eq(1, p26_neighbor(&neighborhood, image, center, k, &neighbor_index));
        mu_assert_i64_eq(expected_8[k], neighbor_index);
    }
    mu_assert_status(P26_OK, p26_neighborhood_init(image, 4, &neighborhood));
    mu_assert_i64_eq(4, neighborhood.n);
    for (int k = 0; k < 4; k++) {
        mu_assert_i64_eq(1, p26_neighbor(&neighborhood, image, center, k, &neighbor_index));
        mu_assert_i64_eq(expected_4[k], neighbor_index);
    }
    p26_image_free(image);
}

MU_TEST(counts_3d_at_corner_and_inside)
{
    p26_index shape[3] = {4, 4, 4};
    p26_image *image = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(3, shape, P26_U8, &image));
    const p26_index corner = 0;
    const p26_index inside = 1 + 4 + 16; /* (x, y, z) = (1, 1, 1) */
    mu_assert_i64_eq(3, count_neighbors_inside(image, 6, corner));
    mu_assert_i64_eq(6, count_neighbors_inside(image, 18, corner));
    mu_assert_i64_eq(7, count_neighbors_inside(image, 26, corner));
    mu_assert_i64_eq(6, count_neighbors_inside(image, 6, inside));
    mu_assert_i64_eq(18, count_neighbors_inside(image, 18, inside));
    mu_assert_i64_eq(26, count_neighbors_inside(image, 26, inside));
    p26_image_free(image);
}

/*
 * The tests below use images whose axes all have different sizes, so that
 * swapping rs, cs and ds (or x, y and z) changes the expected values.
 */

/* 2D image with cs = 3 rows of rs = 5 pixels. Offsets are dy * 5 + dx. */
MU_TEST(order_and_offsets_2d_non_square)
{
    p26_index shape[2] = {3, 5};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    p26_index neighbor_index = -1;
    const p26_index center = 7; /* (x, y) = (2, 1) */
    /* E, NE, N, NW, W, SW, S, SE. */
    const int expected_dx_8[8] = {1, 1, 0, -1, -1, -1, 0, 1};
    const int expected_dy_8[8] = {0, -1, -1, -1, 0, 1, 1, 1};
    const p26_index expected_offset_8[8] = {1, -4, -5, -6, -1, 4, 5, 6};
    /* E, N, W, S. */
    const int expected_dx_4[4] = {1, 0, -1, 0};
    const int expected_dy_4[4] = {0, -1, 0, 1};
    const p26_index expected_offset_4[4] = {1, -5, -1, 5};
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));

    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    mu_assert_i64_eq(8, neighborhood.n);
    for (int k = 0; k < 8; k++) {
        mu_assert_i64_eq(expected_dx_8[k], neighborhood.dx[k]);
        mu_assert_i64_eq(expected_dy_8[k], neighborhood.dy[k]);
        mu_assert_i64_eq(0, neighborhood.dz[k]);
        mu_assert_i64_eq(expected_offset_8[k], neighborhood.offset[k]);
        mu_assert_i64_eq(1, p26_neighbor(&neighborhood, image, center, k, &neighbor_index));
        mu_assert_i64_eq(center + expected_offset_8[k], neighbor_index);
    }

    mu_assert_status(P26_OK, p26_neighborhood_init(image, 4, &neighborhood));
    mu_assert_i64_eq(4, neighborhood.n);
    for (int k = 0; k < 4; k++) {
        mu_assert_i64_eq(expected_dx_4[k], neighborhood.dx[k]);
        mu_assert_i64_eq(expected_dy_4[k], neighborhood.dy[k]);
        mu_assert_i64_eq(0, neighborhood.dz[k]);
        mu_assert_i64_eq(expected_offset_4[k], neighborhood.offset[k]);
        mu_assert_i64_eq(1, p26_neighbor(&neighborhood, image, center, k, &neighbor_index));
        mu_assert_i64_eq(center + expected_offset_4[k], neighbor_index);
    }
    p26_image_free(image);
}

/* 3D image with ds = 3 planes of cs = 4 rows of rs = 5 voxels. */
enum { RS_3D = 5, CS_3D = 4, DS_3D = 3 };

/* 6-neighbors in lexicographic (dz, dy, dx) order, written out by hand:
   back, north, west, east, south, front. */
MU_TEST(order_and_offsets_3d_6_connectivity)
{
    p26_index shape[3] = {DS_3D, CS_3D, RS_3D};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    const int expected_dx[6] = {0, 0, -1, 1, 0, 0};
    const int expected_dy[6] = {0, -1, 0, 0, 1, 0};
    const int expected_dz[6] = {-1, 0, 0, 0, 0, 1};
    const p26_index expected_offset[6] = {-20, -5, -1, 1, 5, 20};
    mu_assert_status(P26_OK, p26_image_alloc(3, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_neighborhood_init(image, 6, &neighborhood));
    mu_assert_i64_eq(6, neighborhood.n);
    for (int k = 0; k < 6; k++) {
        mu_assert_i64_eq(expected_dx[k], neighborhood.dx[k]);
        mu_assert_i64_eq(expected_dy[k], neighborhood.dy[k]);
        mu_assert_i64_eq(expected_dz[k], neighborhood.dz[k]);
        mu_assert_i64_eq(expected_offset[k], neighborhood.offset[k]);
    }
    p26_image_free(image);
}

/*
 * Checks a 3D neighborhood against the documented order: dz, then dy, then
 * dx, each from -1 to 1, keeping the displacements with 1 to max_nonzero
 * non-zero coordinates (1 for 6-, 2 for 18-, 3 for 26-connectivity). Each
 * offset is dz * rs * cs + dy * rs + dx, and p26_neighbor() of the central
 * voxel must return the voxel at that offset.
 */
static void check_3d_order(int connectivity, int max_nonzero, int expected_count)
{
    p26_index shape[3] = {DS_3D, CS_3D, RS_3D};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    p26_index neighbor_index = -1;
    const p26_index center = 1 * RS_3D * CS_3D + 2 * RS_3D + 2; /* (x, y, z) = (2, 2, 1) */
    int k = 0;
    mu_assert_status(P26_OK, p26_image_alloc(3, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_neighborhood_init(image, connectivity, &neighborhood));
    mu_assert_i64_eq(expected_count, neighborhood.n);
    for (int dz = -1; dz <= 1; dz++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dx = -1; dx <= 1; dx++) {
                int nonzero = (dx != 0) + (dy != 0) + (dz != 0);
                if (nonzero == 0 || nonzero > max_nonzero || k >= neighborhood.n)
                    continue;
                p26_index offset = (p26_index)dz * RS_3D * CS_3D + (p26_index)dy * RS_3D + dx;
                mu_assert_i64_eq(dx, neighborhood.dx[k]);
                mu_assert_i64_eq(dy, neighborhood.dy[k]);
                mu_assert_i64_eq(dz, neighborhood.dz[k]);
                mu_assert_i64_eq(offset, neighborhood.offset[k]);
                mu_assert_i64_eq(1, p26_neighbor(&neighborhood, image, center, k, &neighbor_index));
                mu_assert_i64_eq(center + offset, neighbor_index);
                k++;
            }
        }
    }
    mu_assert_i64_eq(expected_count, k);
    p26_image_free(image);
}

MU_TEST(order_and_offsets_3d_follow_lexicographic_order)
{
    check_3d_order(6, 1, 6);
    check_3d_order(18, 2, 18);
    check_3d_order(26, 3, 26);
}

/* A voxel of the first or last plane (z = 0 or z = ds - 1), away from the
   other borders, loses the 1, 5 or 9 neighbors of the missing plane. */
MU_TEST(counts_3d_on_front_and_back_planes)
{
    p26_index shape[3] = {DS_3D, CS_3D, RS_3D};
    p26_image *image = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(3, shape, P26_U8, &image));
    const p26_index on_first_plane = 0 * RS_3D * CS_3D + 2 * RS_3D + 2; /* (2, 2, 0) */
    const p26_index on_last_plane = 2 * RS_3D * CS_3D + 2 * RS_3D + 2;  /* (2, 2, 2) */
    mu_assert_i64_eq(5, count_neighbors_inside(image, 6, on_first_plane));
    mu_assert_i64_eq(13, count_neighbors_inside(image, 18, on_first_plane));
    mu_assert_i64_eq(17, count_neighbors_inside(image, 26, on_first_plane));
    mu_assert_i64_eq(5, count_neighbors_inside(image, 6, on_last_plane));
    mu_assert_i64_eq(13, count_neighbors_inside(image, 18, on_last_plane));
    mu_assert_i64_eq(17, count_neighbors_inside(image, 26, on_last_plane));
    p26_image_free(image);
}

MU_TEST(neighbor_does_not_wrap_and_rejects_out_of_range)
{
    p26_index shape[2] = {5, 5};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    p26_index neighbor_index = -1;
    const int east = 0, west = 4;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    mu_assert_i64_eq(0, p26_neighbor(&neighborhood, image, 4, east, &neighbor_index)); /* row end */
    mu_assert_i64_eq(0,
                     p26_neighbor(&neighborhood, image, 5, west, &neighbor_index));  /* row start */
    mu_assert_i64_eq(0, p26_neighbor(&neighborhood, image, 12, 8, &neighbor_index)); /* k too big */
    mu_assert_i64_eq(0, p26_neighbor(&neighborhood, image, 12, -1, &neighbor_index));
    mu_assert_i64_eq(0,
                     p26_neighbor(&neighborhood, image, 25, west, &neighbor_index)); /* i too big */
    mu_assert_i64_eq(0, p26_neighbor(&neighborhood, image, -1, east, &neighbor_index));
    mu_assert_i64_eq(-1, neighbor_index);
    p26_image_free(image);
}

/* p26_neighbor() reads rs and cs from img: with a corrupted ndim it must
   answer 0 instead of reading outside img->shape. */
MU_TEST(neighbor_rejects_corrupted_ndim)
{
    p26_index shape[2] = {5, 5};
    p26_image *image = NULL;
    p26_neighborhood neighborhood;
    p26_index neighbor_index = -1;
    const p26_index center = 12;
    const int east = 0;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_neighborhood_init(image, 8, &neighborhood));
    image->ndim = 0;
    mu_assert_i64_eq(0, p26_neighbor(&neighborhood, image, center, east, &neighbor_index));
    image->ndim = 4;
    mu_assert_i64_eq(0, p26_neighbor(&neighborhood, image, center, east, &neighbor_index));
    image->ndim = 2;
    mu_assert_i64_eq(-1, neighbor_index);
    p26_image_free(image);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(connectivity_must_match_ndim);
    MU_RUN_TEST(failed_init_leaves_empty_neighborhood);
    MU_RUN_TEST(counts_2d_at_corner_border_and_center);
    MU_RUN_TEST(order_2d_matches_pink);
    MU_RUN_TEST(counts_3d_at_corner_and_inside);
    MU_RUN_TEST(order_and_offsets_2d_non_square);
    MU_RUN_TEST(order_and_offsets_3d_6_connectivity);
    MU_RUN_TEST(order_and_offsets_3d_follow_lexicographic_order);
    MU_RUN_TEST(counts_3d_on_front_and_back_planes);
    MU_RUN_TEST(neighbor_does_not_wrap_and_rejects_out_of_range);
    MU_RUN_TEST(neighbor_rejects_corrupted_ndim);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

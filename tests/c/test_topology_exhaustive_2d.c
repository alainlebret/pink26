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
 * Exhaustive 2D check of the topological numbers against the reference
 * implementation (tests/support/reference_topology.c), written from the
 * definitions of Bertrand 1994 and independent of Pink.
 *
 * Step 1 checks the reference itself on configurations computed by hand.
 * Step 2 compares p26_topological_numbers_at() with the reference on all 2^8
 * neighborhoods, both connectivities, with the center as an object point and
 * as a background point. The 3D counterpart, which has 2^26 neighborhoods,
 * is tests/exhaustive/exhaustive_3d.c.
 *
 * Cell layout of the neighborhoods (see reference_topology.h): index =
 * (dy + 1) * 3 + (dx + 1) in 2D, (dz + 1) * 9 + (dy + 1) * 3 + (dx + 1) in 3D.
 */

#include <pink26/topology.h>
#include "p26_test_helpers.h"
#include "reference_topology.h"
#include "topology_internal.h"

enum {
    CELLS_2D = 9,
    CENTER_2D = 4,
    NEIGHBORS_2D = 8,
    CELLS_3D = TOPOLOGY_CUBE_CELLS,
    CENTER_3D = TOPOLOGY_CUBE_CENTER
};

/* Cell index of offset (dx, dy) in a 3x3 neighborhood. */
static int cell_2d(int dx, int dy)
{
    return (dy + 1) * 3 + (dx + 1);
}

/* Cell index of offset (dx, dy, dz) in a 3x3x3 neighborhood. */
static int cell_3d(int dx, int dy, int dz)
{
    return (dz + 1) * 9 + (dy + 1) * 3 + (dx + 1);
}

/* Neighborhood whose object cells are listed (count of them), the center being background. */
static void set_cells(uint8_t *neighborhood, int size, const int *cells, int count)
{
    for (int i = 0; i < size; i++)
        neighborhood[i] = 0;
    for (int i = 0; i < count; i++)
        neighborhood[cells[i]] = 1;
}

/* Expected numbers of one configuration, for the object connectivity `connectivity`. */
typedef struct {
    int connectivity;
    int t;
    int tbar;
} expected_numbers;

/* ------------------------------------------------------------------ */
/* Step 1: the reference on configurations computed by hand            */
/* ------------------------------------------------------------------ */

/* Checks the reference on one 2D configuration; returns 0 if all expectations hold. */
static int reference_mismatches_2d(const int *cells, int count, const expected_numbers *expected,
                                   int expected_count)
{
    uint8_t neighborhood[CELLS_2D];
    set_cells(neighborhood, CELLS_2D, cells, count);
    int mismatches = 0;
    for (int i = 0; i < expected_count; i++) {
        int t = -1;
        int tbar = -1;
        reference_numbers_2d(neighborhood, expected[i].connectivity, &t, &tbar);
        mismatches += t != expected[i].t || tbar != expected[i].tbar;
    }
    return mismatches;
}

MU_TEST(reference_2d_empty_and_full_neighborhood)
{
    /* No object neighbor: T = 0; the 8 background neighbors form one component. */
    const expected_numbers empty[] = {{4, 0, 1}, {8, 0, 1}};
    mu_assert_i64_eq(0, reference_mismatches_2d(NULL, 0, empty, 2));

    /* All neighbors in X: one component (ring of 8); X-bar is empty: T-bar = 0. */
    int ring[NEIGHBORS_2D];
    int count = 0;
    for (int i = 0; i < CELLS_2D; i++)
        if (i != CENTER_2D)
            ring[count++] = i;
    const expected_numbers full[] = {{4, 1, 0}, {8, 1, 0}};
    mu_assert_i64_eq(0, reference_mismatches_2d(ring, count, full, 2));
}

MU_TEST(reference_2d_single_east_neighbor)
{
    /* One neighbor: T = 1 for both; X-bar is a ring of 7, connected for 8 and for 4. */
    const int cells[] = {cell_2d(1, 0)};
    const expected_numbers expected[] = {{4, 1, 1}, {8, 1, 1}};
    mu_assert_i64_eq(0, reference_mismatches_2d(cells, 1, expected, 2));
}

MU_TEST(reference_2d_opposite_4_neighbors)
{
    /* East and west: two components of X; X-bar is cut into a north and a south half. */
    const int cells[] = {cell_2d(1, 0), cell_2d(-1, 0)};
    const expected_numbers expected[] = {{4, 2, 2}, {8, 2, 2}};
    mu_assert_i64_eq(0, reference_mismatches_2d(cells, 2, expected, 2));
}

MU_TEST(reference_2d_opposite_corners)
{
    /*
     * North-east and south-west corners. 4-object: neither corner is a
     * 4-neighbor of p, so T4 = 0; 8-object: two separate corners, T8 = 2.
     * X-bar has 6 cells: one 8-component (T8 = 1) but two 4-components that
     * contain a 4-neighbor of p (T4 = 2).
     */
    const int cells[] = {cell_2d(1, -1), cell_2d(-1, 1)};
    const expected_numbers expected[] = {{4, 0, 1}, {8, 2, 2}};
    mu_assert_i64_eq(0, reference_mismatches_2d(cells, 2, expected, 2));
}

MU_TEST(reference_2d_north_and_east)
{
    /*
     * North and east neighbors: not 4-adjacent (T4 = 2) but 8-adjacent
     * (T8 = 1). The north-east corner of X-bar is cut off from the rest: it is
     * a separate 8-component (T8 of X-bar = 2) and a 4-component with no
     * 4-neighbor of p, which T4 ignores (T4 of X-bar = 1).
     */
    const int cells[] = {cell_2d(0, -1), cell_2d(1, 0)};
    const expected_numbers expected[] = {{4, 2, 2}, {8, 1, 1}};
    mu_assert_i64_eq(0, reference_mismatches_2d(cells, 2, expected, 2));
}

MU_TEST(reference_2d_ignores_the_center_cell)
{
    uint8_t with_center[CELLS_2D] = {0, 0, 0, 0, 1, 1, 0, 0, 0};
    uint8_t without_center[CELLS_2D] = {0, 0, 0, 0, 0, 1, 0, 0, 0};
    for (int connectivity = 4; connectivity <= 8; connectivity += 4) {
        int t1 = -1, tbar1 = -1, t2 = -2, tbar2 = -2;
        reference_numbers_2d(with_center, connectivity, &t1, &tbar1);
        reference_numbers_2d(without_center, connectivity, &t2, &tbar2);
        mu_assert_i64_eq(t2, t1);
        mu_assert_i64_eq(tbar2, tbar1);
    }
}

/* 3D, by hand: T6 over N*18, T26 over N*26, background with the other one. */
MU_TEST(reference_3d_hand_computed)
{
    uint8_t cube[CELLS_3D];
    int t = -1;
    int tbar = -1;

    /* No object neighbor: X-bar is the whole N*26 (one 26-component) and its N*18 part. */
    set_cells(cube, CELLS_3D, NULL, 0);
    reference_numbers_3d(cube, 6, &t, &tbar);
    mu_assert_i64_eq(0, t);
    mu_assert_i64_eq(1, tbar);
    reference_numbers_3d(cube, 26, &t, &tbar);
    mu_assert_i64_eq(0, t);
    mu_assert_i64_eq(1, tbar);

    /* One corner: outside N*18, so T6 = 0; T26 = 1. */
    const int corner[] = {cell_3d(1, 1, 1)};
    set_cells(cube, CELLS_3D, corner, 1);
    reference_numbers_3d(cube, 6, &t, &tbar);
    mu_assert_i64_eq(0, t);
    mu_assert_i64_eq(1, tbar);
    reference_numbers_3d(cube, 26, &t, &tbar);
    mu_assert_i64_eq(1, t);
    mu_assert_i64_eq(1, tbar);

    /* Two opposite face neighbors: two components for both connectivities. */
    const int faces[] = {cell_3d(0, 0, -1), cell_3d(0, 0, 1)};
    set_cells(cube, CELLS_3D, faces, 2);
    reference_numbers_3d(cube, 6, &t, &tbar);
    mu_assert_i64_eq(2, t);
    mu_assert_i64_eq(1, tbar);
    reference_numbers_3d(cube, 26, &t, &tbar);
    mu_assert_i64_eq(2, t);
    mu_assert_i64_eq(1, tbar);

    /* Two face neighbors sharing an edge: 18-adjacent but not 6-adjacent. */
    const int edge_pair[] = {cell_3d(0, 0, -1), cell_3d(-1, 0, 0)};
    set_cells(cube, CELLS_3D, edge_pair, 2);
    reference_numbers_3d(cube, 6, &t, &tbar);
    mu_assert_i64_eq(2, t);
    reference_numbers_3d(cube, 26, &t, &tbar);
    mu_assert_i64_eq(1, t);
}

/* ------------------------------------------------------------------ */
/* Cube layout of the private 3D entry point                           */
/* ------------------------------------------------------------------ */

MU_TEST(cube_layout_is_dz_dy_dx_with_center_13)
{
    mu_assert_i64_eq(13, cell_3d(0, 0, 0));
    mu_assert_i64_eq(14, cell_3d(1, 0, 0));
    mu_assert_i64_eq(16, cell_3d(0, 1, 0));
    mu_assert_i64_eq(22, cell_3d(0, 0, 1));
    mu_assert_i64_eq(26, cell_3d(1, 1, 1));
    mu_assert_i64_eq(CENTER_3D, cell_3d(0, 0, 0));
}

/*
 * The cube of the private function is the memory layout of a 3x3x3 image
 * (z * 9 + y * 3 + x): both must give the numbers of the public function at
 * the central voxel, and those of the reference. One object voxel at a time,
 * then pairs, so that a swapped axis would show.
 */
MU_TEST(cube_entry_point_matches_public_function_and_reference)
{
    const p26_index image_shape[3] = {3, 3, 3};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(3, image_shape, P26_U8, &img));
    uint8_t *cube = (uint8_t *)img->data;
    const int connectivities[2] = {6, 26};
    for (int first = 0; first < CELLS_3D; first++) {
        for (int second = first; second < CELLS_3D; second++) {
            set_cells(cube, CELLS_3D, NULL, 0);
            cube[first] = 1;
            cube[second] = 1;
            for (int k = 0; k < 2; k++) {
                int t_cube = -1, tbar_cube = -1, t_image = -2, tbar_image = -2;
                int t_ref = -3, tbar_ref = -3;
                /* The public function holds Pink's tables itself, outside the
                   begin/end region of the cube entry point. */
                mu_assert_status(P26_OK,
                                 p26_topological_numbers_at(img, CENTER_3D, connectivities[k],
                                                            &t_image, &tbar_image));
                mu_assert_status(P26_OK, topology_cube_begin());
                const p26_status status =
                    topology_numbers_3d_in_cube(cube, connectivities[k], &t_cube, &tbar_cube);
                topology_cube_end();
                mu_assert_status(P26_OK, status);
                reference_numbers_3d(cube, connectivities[k], &t_ref, &tbar_ref);
                mu_assert_i64_eq(t_image, t_cube);
                mu_assert_i64_eq(tbar_image, tbar_cube);
                mu_assert_i64_eq(t_ref, t_cube);
                mu_assert_i64_eq(tbar_ref, tbar_cube);
            }
        }
    }
    p26_image_free(img);
}

MU_TEST(cube_entry_point_rejects_bad_connectivity)
{
    mu_assert_status(P26_OK, topology_cube_begin());
    uint8_t cube[CELLS_3D] = {0};
    int t = 7;
    int tbar = 7;
    mu_assert_status(P26_E_INVALID_ARG, topology_numbers_3d_in_cube(cube, 4, &t, &tbar));
    mu_assert_status(P26_E_INVALID_ARG, topology_numbers_3d_in_cube(cube, 18, &t, &tbar));
    mu_assert_i64_eq(7, t);
    mu_assert_i64_eq(7, tbar);
    topology_cube_end();
}

/*
 * Pink's 3D tables are counted per thread: a public function called between
 * topology_cube_begin() and topology_cube_end() must not release the tables
 * that the cube entry point still uses.
 */
MU_TEST(public_call_inside_cube_region_keeps_the_tables)
{
    const p26_index image_shape[3] = {3, 3, 3};
    p26_image *img = NULL;
    p26_image *t_image = NULL;
    p26_image *tbar_image = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(3, image_shape, P26_U8, &img));
    uint8_t cube[CELLS_3D] = {0};
    cube[cell_3d(1, 0, 0)] = 1;
    int t = -1;
    int tbar = -1;

    mu_assert_status(P26_OK, topology_cube_begin());
    const p26_status public_status = p26_topological_numbers(img, 26, &t_image, &tbar_image);
    const p26_status cube_status = topology_numbers_3d_in_cube(cube, 26, &t, &tbar);
    topology_cube_end();
    p26_image_free(t_image);
    p26_image_free(tbar_image);
    p26_image_free(img);

    mu_assert_status(P26_OK, public_status);
    mu_assert_status(P26_OK, cube_status);
    /* One face neighbor: T26 = 1, and the background is one 6-component: T-bar6 = 1. */
    mu_assert_i64_eq(1, t);
    mu_assert_i64_eq(1, tbar);
}

/* Begin/end regions nest: leaving the inner one keeps the tables of the outer one. */
MU_TEST(nested_cube_regions_keep_the_tables)
{
    uint8_t cube[CELLS_3D] = {0};
    cube[cell_3d(1, 0, 0)] = 1;
    int t = -1;
    int tbar = -1;

    mu_assert_status(P26_OK, topology_cube_begin());
    mu_assert_status(P26_OK, topology_cube_begin());
    topology_cube_end();
    const p26_status cube_status = topology_numbers_3d_in_cube(cube, 6, &t, &tbar);
    topology_cube_end();

    mu_assert_status(P26_OK, cube_status);
    /* One face neighbor: T6 = 1; the background is one 26-component: T-bar26 = 1. */
    mu_assert_i64_eq(1, t);
    mu_assert_i64_eq(1, tbar);
}

/* ------------------------------------------------------------------ */
/* Step 2: exhaustive 2D                                               */
/* ------------------------------------------------------------------ */

/* Neighborhood of the 2^8 configuration `mask`: bit b is cell b below the center, b + 1 after. */
static void neighborhood_from_mask_2d(unsigned mask, uint8_t center, uint8_t *neighborhood)
{
    for (int bit = 0; bit < NEIGHBORS_2D; bit++)
        neighborhood[bit < CENTER_2D ? bit : bit + 1] = (mask >> bit) & 1u;
    neighborhood[CENTER_2D] = center;
}

MU_TEST(exhaustive_2d_matches_reference)
{
    const p26_index shape[2] = {3, 3};
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &img));
    const int connectivities[2] = {4, 8};
    for (int k = 0; k < 2; k++) {
        long simple = 0;
        for (unsigned mask = 0; mask < (1u << NEIGHBORS_2D); mask++) {
            for (uint8_t center = 0; center <= 1; center++) {
                neighborhood_from_mask_2d(mask, center, (uint8_t *)img->data);
                int t = -1, tbar = -1, t_ref = -2, tbar_ref = -2;
                mu_assert_status(P26_OK, p26_topological_numbers_at(img, CENTER_2D,
                                                                    connectivities[k], &t, &tbar));
                reference_numbers_2d((const uint8_t *)img->data, connectivities[k], &t_ref,
                                     &tbar_ref);
                mu_assert_i64_eq(t_ref, t);
                mu_assert_i64_eq(tbar_ref, tbar);
                simple += center == 1 && t == 1 && tbar == 1;
            }
        }
        printf("\n%d-connectivity: %ld simple configurations of %u (center in X) ",
               connectivities[k], simple, 1u << NEIGHBORS_2D);
    }
    p26_image_free(img);
}

MU_TEST_SUITE(topology_exhaustive_2d_suite)
{
    MU_RUN_TEST(reference_2d_empty_and_full_neighborhood);
    MU_RUN_TEST(reference_2d_single_east_neighbor);
    MU_RUN_TEST(reference_2d_opposite_4_neighbors);
    MU_RUN_TEST(reference_2d_opposite_corners);
    MU_RUN_TEST(reference_2d_north_and_east);
    MU_RUN_TEST(reference_2d_ignores_the_center_cell);
    MU_RUN_TEST(reference_3d_hand_computed);
    MU_RUN_TEST(cube_layout_is_dz_dy_dx_with_center_13);
    MU_RUN_TEST(cube_entry_point_matches_public_function_and_reference);
    MU_RUN_TEST(cube_entry_point_rejects_bad_connectivity);
    MU_RUN_TEST(public_call_inside_cube_region_keeps_the_tables);
    MU_RUN_TEST(nested_cube_regions_keep_the_tables);
    MU_RUN_TEST(exhaustive_2d_matches_reference);
}

int main(void)
{
    MU_RUN_SUITE(topology_exhaustive_2d_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

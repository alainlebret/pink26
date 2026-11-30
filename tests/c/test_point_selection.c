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
 * Tests of the point selectors of pink26/point_selection.h: end points
 * (exactly 1 object neighbor), curve points (T = 2 and exactly 2 object
 * neighbors) and junction points (at least 3 object neighbors), each in the
 * chosen connectivity. Coordinates are (x, y, z): x along the rows, y along
 * the columns, z along the planes. Every count below is worked out in the
 * comment next to it.
 */

#include <string.h>
#include <pink26/point_selection.h>
#include <pink26/topology.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"

/* The three selectors, in a fixed order. */
typedef enum { END, CURVE, JUNCTION, SELECTOR_COUNT } selector_id;

typedef p26_status (*selector_function)(const p26_image *binary, int connectivity, p26_image **out);

static const selector_function selectors[SELECTOR_COUNT] = {p26_end_points, p26_curve_points,
                                                            p26_junction_points};

/* Number of points selected by the selector in img; -1 if the call fails. */
static p26_index count_selected(selector_id which, const p26_image *img, int connectivity)
{
    p26_image *out = NULL;
    if (selectors[which](img, connectivity, &out) != P26_OK)
        return -1;
    p26_index count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(out); i++)
        count += p26_test_pixels(out)[i];
    /* the output is 0/1 */
    if (!p26_test_is_zero_one(out))
        count = -1;
    p26_image_free(out);
    return count;
}

/* 1 if the selector selects the point (x, y, z), 0 if not; -1 if the call fails. */
static int selected_at(selector_id which, const p26_image *img, int connectivity, p26_index x,
                       p26_index y, p26_index z)
{
    p26_image *out = NULL;
    if (selectors[which](img, connectivity, &out) != P26_OK)
        return -1;
    const int value = p26_test_pixels(out)[p26_test_index(img, x, y, z)];
    p26_image_free(out);
    return value;
}

/* Sets the point (x, y, z) to 1. */
static void set_point(p26_image *img, p26_index x, p26_index y, p26_index z)
{
    p26_test_pixels(img)[p26_test_index(img, x, y, z)] = 1;
}

MU_TEST(segment_ends_and_inside)
{
    /* A straight segment along x, x = 1 to 5: its two extreme points have 1 object neighbor
       (end points), its 3 inner points have 2 neighbors on either side (T = 2: curve points),
       and no point has 3 neighbors. The same holds in every connectivity. */
    p26_image *flat = p26_test_image_2d(7, 3);
    p26_test_shape_box(flat, 1, 5, 1, 1, 0, 0);
    p26_image *line = p26_test_image_3d(7, 3, 3);
    p26_test_shape_box(line, 1, 5, 1, 1, 1, 1);
    const int connectivities_2d[2] = {4, 8};
    const int connectivities_3d[2] = {6, 26};
    for (int c = 0; c < 2; c++) {
        mu_assert_i64_eq(2, count_selected(END, flat, connectivities_2d[c]));
        mu_assert_i64_eq(1, selected_at(END, flat, connectivities_2d[c], 1, 1, 0));
        mu_assert_i64_eq(1, selected_at(END, flat, connectivities_2d[c], 5, 1, 0));
        mu_assert_i64_eq(3, count_selected(CURVE, flat, connectivities_2d[c]));
        mu_assert_i64_eq(1, selected_at(CURVE, flat, connectivities_2d[c], 3, 1, 0));
        mu_assert_i64_eq(0, count_selected(JUNCTION, flat, connectivities_2d[c]));
        mu_assert_i64_eq(2, count_selected(END, line, connectivities_3d[c]));
        mu_assert_i64_eq(1, selected_at(END, line, connectivities_3d[c], 5, 1, 1));
        mu_assert_i64_eq(3, count_selected(CURVE, line, connectivities_3d[c]));
        mu_assert_i64_eq(1, selected_at(CURVE, line, connectivities_3d[c], 2, 1, 1));
        mu_assert_i64_eq(0, count_selected(JUNCTION, line, connectivities_3d[c]));
    }
    p26_image_free(flat);
    p26_image_free(line);

    /* A diagonal segment (k, k), k = 1 to 5: a curve for 8 (2 ends, 3 curve points), but its
       points have no 4-neighbor in the object: with 4, each point is isolated and none is
       selected. Same in 3D with (k, k, k), 26 and 6. */
    p26_image *diagonal = p26_test_image_2d(7, 7);
    p26_image *diagonal_3d = p26_test_image_3d(7, 7, 7);
    for (p26_index k = 1; k <= 5; k++) {
        set_point(diagonal, k, k, 0);
        set_point(diagonal_3d, k, k, k);
    }
    mu_assert_i64_eq(2, count_selected(END, diagonal, 8));
    mu_assert_i64_eq(3, count_selected(CURVE, diagonal, 8));
    mu_assert_i64_eq(2, count_selected(END, diagonal_3d, 26));
    mu_assert_i64_eq(3, count_selected(CURVE, diagonal_3d, 26));
    for (selector_id s = END; s < SELECTOR_COUNT; s++) {
        mu_assert_i64_eq(0, count_selected(s, diagonal, 4));
        mu_assert_i64_eq(0, count_selected(s, diagonal_3d, 6));
    }
    p26_image_free(diagonal);
    p26_image_free(diagonal_3d);
}

MU_TEST(curve_point_with_a_diagonal_neighbor)
{
    /* Pink's curve point is "T = 2 and exactly 2 object neighbors in the connectivity", not
       "each of the two components around the point is a single point". The two differ with
       4 (and 6), where T looks at the diagonal points but the count does not. Row 2,
       columns 1 to 3, plus the diagonal point at row 1, column 3: the point (2, 2) has the
       4-neighbors (1, 2) and (3, 2), and its components are {(1, 2)} and {(3, 2), (3, 1)}
       (T4 = 2): a 4-curve point. With 8, it has 3 object neighbors: not a curve point but a
       junction point. */
    p26_image *img = p26_test_image_2d(5, 4);
    p26_test_shape_box(img, 1, 3, 2, 2, 0, 0);
    set_point(img, 3, 1, 0);
    int t = -1;
    int tbar = -1;
    mu_assert_status(P26_OK,
                     p26_topological_numbers_at(img, p26_test_index(img, 2, 2, 0), 4, &t, &tbar));
    mu_assert_i64_eq(2, t);
    mu_assert_i64_eq(1, selected_at(CURVE, img, 4, 2, 2, 0));
    mu_assert_i64_eq(0, selected_at(CURVE, img, 8, 2, 2, 0));
    mu_assert_i64_eq(1, selected_at(JUNCTION, img, 8, 2, 2, 0));
    p26_image_free(img);
}

MU_TEST(cross_centre_is_a_junction)
{
    /* "+" cross, center (3, 3), arms of 3 points. With 4, the center has 4 object neighbors
       (a junction) and each arm point at most 2: 1 junction. With 8, the 4 points next to the
       center also see the two arms beside them by a corner: 4 neighbors each, so 5 junctions.
       The 4 tips are end points in both. */
    p26_image *plus = p26_test_image_2d(7, 7);
    p26_test_shape_box(plus, 0, 6, 3, 3, 0, 0);
    p26_test_shape_box(plus, 3, 3, 0, 6, 0, 0);
    mu_assert_i64_eq(1, count_selected(JUNCTION, plus, 4));
    mu_assert_i64_eq(1, selected_at(JUNCTION, plus, 4, 3, 3, 0));
    mu_assert_i64_eq(5, count_selected(JUNCTION, plus, 8));
    mu_assert_i64_eq(1, selected_at(JUNCTION, plus, 8, 3, 3, 0));
    mu_assert_i64_eq(4, count_selected(END, plus, 4));
    mu_assert_i64_eq(4, count_selected(END, plus, 8));
    p26_image_free(plus);

    /* "x" cross along the diagonals: the arms leave the center by its corners and do not
       touch each other, so with 8 only the center is a junction. */
    p26_image *x_cross = p26_test_image_2d(7, 7);
    for (p26_index k = 0; k <= 6; k++) {
        set_point(x_cross, k, k, 0);
        set_point(x_cross, k, 6 - k, 0);
    }
    mu_assert_i64_eq(1, count_selected(JUNCTION, x_cross, 8));
    mu_assert_i64_eq(1, selected_at(JUNCTION, x_cross, 8, 3, 3, 0));
    mu_assert_i64_eq(4, count_selected(END, x_cross, 8));
    p26_image_free(x_cross);

    /* 3D: three lines along the axes through (3, 3, 3). With 6, only the center (6 object
       neighbors) is a junction. With 26, each of its 6 neighbors also sees the 4 lines beside
       it: 6 neighbors, 7 junctions. The 6 tips are end points. */
    p26_image *axes = p26_test_image_3d(7, 7, 7);
    p26_test_shape_box(axes, 0, 6, 3, 3, 3, 3);
    p26_test_shape_box(axes, 3, 3, 0, 6, 3, 3);
    p26_test_shape_box(axes, 3, 3, 3, 3, 0, 6);
    mu_assert_i64_eq(1, count_selected(JUNCTION, axes, 6));
    mu_assert_i64_eq(1, selected_at(JUNCTION, axes, 6, 3, 3, 3));
    mu_assert_i64_eq(7, count_selected(JUNCTION, axes, 26));
    mu_assert_i64_eq(6, count_selected(END, axes, 6));
    mu_assert_i64_eq(6, count_selected(END, axes, 26));
    p26_image_free(axes);

    /* Three lines along the diagonals (1, 1, 1), (1, 1, -1) and (1, -1, 1) through (2, 2, 2):
       6 arms leaving the center by corners, pairwise 2 apart. With 26, the center is the only
       junction, and the 6 tips are end points. */
    p26_image *star = p26_test_image_3d(5, 5, 5);
    for (p26_index k = -2; k <= 2; k++) {
        set_point(star, 2 + k, 2 + k, 2 + k);
        set_point(star, 2 + k, 2 + k, 2 - k);
        set_point(star, 2 + k, 2 - k, 2 + k);
    }
    mu_assert_i64_eq(1, count_selected(JUNCTION, star, 26));
    mu_assert_i64_eq(1, selected_at(JUNCTION, star, 26, 2, 2, 2));
    mu_assert_i64_eq(6, count_selected(END, star, 26));
    p26_image_free(star);
}

MU_TEST(branch_counts_of_a_skeleton)
{
    /* A thin "Y", 8-connected: center (5, 5); a stem going down, (5, 6) to (5, 8); two arms
       going up along the diagonals, (4, 4) to (2, 2) and (6, 4) to (8, 2). The first points of
       the three branches are 2 apart from each other, so the center is the only point with 3
       neighbors: 3 end points (the tips), 1 junction (the center), and the 6 other points are
       curve points (2 neighbors, 2 apart: T = 2). */
    p26_image *y = p26_test_image_2d(11, 11);
    set_point(y, 5, 5, 0);
    for (p26_index k = 1; k <= 3; k++) {
        set_point(y, 5, 5 + k, 0);
        set_point(y, 5 - k, 5 - k, 0);
        set_point(y, 5 + k, 5 - k, 0);
    }
    mu_assert_i64_eq(3, count_selected(END, y, 8));
    mu_assert_i64_eq(1, count_selected(JUNCTION, y, 8));
    mu_assert_i64_eq(1, selected_at(JUNCTION, y, 8, 5, 5, 0));
    mu_assert_i64_eq(6, count_selected(CURVE, y, 8));
    p26_image_free(y);

    /* The same Y with its left arm horizontal, (4, 5) to (2, 5): this arm and the stem leave
       the center by sides of the pixel, so their first points (4, 5) and (5, 6) touch each
       other by a corner. Each of them has 3 neighbors (the center, the next point of its
       branch, the first point of the other branch): the branch point counts 3 junction points,
       the center, (4, 5) and (5, 6). This is still a thin skeleton (no simple point but the
       tips): a thinning may leave such a triangle. 3 end points, 3 junctions, and the 4 other
       points are curve points. */
    p26_image *triangle = p26_test_image_2d(11, 11);
    set_point(triangle, 5, 5, 0);
    for (p26_index k = 1; k <= 3; k++) {
        set_point(triangle, 5, 5 + k, 0);
        set_point(triangle, 5 - k, 5, 0);
        set_point(triangle, 5 + k, 5 - k, 0);
    }
    mu_assert_i64_eq(3, count_selected(END, triangle, 8));
    mu_assert_i64_eq(3, count_selected(JUNCTION, triangle, 8));
    mu_assert_i64_eq(1, selected_at(JUNCTION, triangle, 8, 4, 5, 0));
    mu_assert_i64_eq(1, selected_at(JUNCTION, triangle, 8, 5, 6, 0));
    mu_assert_i64_eq(4, count_selected(CURVE, triangle, 8));
    mu_assert_i64_eq(3, p26_test_simple_points_outside(triangle, 8, NULL));
    p26_image_free(triangle);

    /* 3D, 26-connected: center (4, 4, 4); a stem along z, (4, 4, 5) to (4, 4, 7); two arms
       along the diagonals, (3, 3, 3) to (1, 1, 1) and (5, 5, 3) to (7, 7, 1). The first points
       of the branches are 2 apart: 3 end points, 1 junction (the center), 6 curve points. */
    p26_image *y_3d = p26_test_image_3d(9, 9, 9);
    set_point(y_3d, 4, 4, 4);
    for (p26_index k = 1; k <= 3; k++) {
        set_point(y_3d, 4, 4, 4 + k);
        set_point(y_3d, 4 - k, 4 - k, 4 - k);
        set_point(y_3d, 4 + k, 4 + k, 4 - k);
    }
    mu_assert_i64_eq(3, count_selected(END, y_3d, 26));
    mu_assert_i64_eq(1, count_selected(JUNCTION, y_3d, 26));
    mu_assert_i64_eq(1, selected_at(JUNCTION, y_3d, 26, 4, 4, 4));
    mu_assert_i64_eq(6, count_selected(CURVE, y_3d, 26));
    p26_image_free(y_3d);
}

/* Number of points of img whose [MBA93] class is a junction (E, G, H or I); -1 on failure. */
static p26_index count_junction_classes(const p26_image *img)
{
    p26_image *classes = NULL;
    if (p26_point_classes_3d(img, 26, &classes) != P26_OK)
        return -1;
    p26_index count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(classes); i++) {
        const int value = p26_test_pixels(classes)[i];
        count += value == P26_CLASS_CURVES_JUNCTION || value == P26_CLASS_SURFACE_CURVE_JUNCTION ||
                 value == P26_CLASS_SURFACES_JUNCTION ||
                 value == P26_CLASS_SURFACES_CURVES_JUNCTION;
    }
    p26_image_free(classes);
    return count;
}

MU_TEST(junction_counts_neighbors_on_thick_objects)
{
    /* A full 3 x 3 square: with 8, all 9 points are junctions (3 object neighbors for a corner,
       5 for a side point, 8 for the center). With 4, a corner has 2 neighbors (and T = 1: its
       neighbors touch through the center, so not a curve point either); the 4 side points (3)
       and the center (4) are junctions: 5. */
    p26_image *square = p26_test_image_2d(5, 5);
    p26_test_shape_box(square, 1, 3, 1, 3, 0, 0);
    mu_assert_i64_eq(9, count_selected(JUNCTION, square, 8));
    mu_assert_i64_eq(5, count_selected(JUNCTION, square, 4));
    mu_assert_i64_eq(0, count_selected(CURVE, square, 4));
    mu_assert_i64_eq(0, count_selected(END, square, 8));
    p26_image_free(square);

    /* A full 3 x 3 x 3 cube, 26-connected: all 27 points are junctions in Pink's sense (a
       corner has 7 neighbors). In the topological classification of [MBA93], none is a
       junction: the 26 points of its surface are simple (BORDER) and the center INTERIOR. */
    p26_image *cube = p26_test_image_3d(5, 5, 5);
    p26_test_shape_box(cube, 1, 3, 1, 3, 1, 3);
    mu_assert_i64_eq(27, count_selected(JUNCTION, cube, 26));
    mu_assert_i64_eq(0, count_junction_classes(cube));
    p26_image_free(cube);
}

MU_TEST(objects_touching_the_border)
{
    /* The image is surrounded by an infinite background: a line that crosses the image from
       side to side has its two extreme points, on the border, as end points. Without the
       frame pink26 adds, Pink would select no point of the border. */
    p26_image *flat = p26_test_image_2d(6, 5);
    p26_test_shape_box(flat, 0, 5, 2, 2, 0, 0);
    const int connectivities_2d[2] = {4, 8};
    const int connectivities_3d[2] = {6, 26};
    for (int c = 0; c < 2; c++) {
        mu_assert_i64_eq(2, count_selected(END, flat, connectivities_2d[c]));
        mu_assert_i64_eq(1, selected_at(END, flat, connectivities_2d[c], 0, 2, 0));
        mu_assert_i64_eq(1, selected_at(END, flat, connectivities_2d[c], 5, 2, 0));
        mu_assert_i64_eq(4, count_selected(CURVE, flat, connectivities_2d[c]));
    }
    p26_image_free(flat);

    /* 3D: a line along z through the whole volume, and a line along x. The frame is along z
       too: the points on the planes z = 0 and z = 5 are end points. */
    p26_image *along_z = p26_test_image_3d(4, 4, 6);
    p26_test_shape_box(along_z, 1, 1, 2, 2, 0, 5);
    p26_image *along_x = p26_test_image_3d(6, 4, 4);
    p26_test_shape_box(along_x, 0, 5, 1, 1, 2, 2);
    for (int c = 0; c < 2; c++) {
        mu_assert_i64_eq(2, count_selected(END, along_z, connectivities_3d[c]));
        mu_assert_i64_eq(1, selected_at(END, along_z, connectivities_3d[c], 1, 2, 0));
        mu_assert_i64_eq(1, selected_at(END, along_z, connectivities_3d[c], 1, 2, 5));
        mu_assert_i64_eq(4, count_selected(CURVE, along_z, connectivities_3d[c]));
        mu_assert_i64_eq(2, count_selected(END, along_x, connectivities_3d[c]));
        mu_assert_i64_eq(1, selected_at(END, along_x, connectivities_3d[c], 0, 1, 2));
        mu_assert_i64_eq(4, count_selected(CURVE, along_x, connectivities_3d[c]));
    }
    p26_image_free(along_z);
    p26_image_free(along_x);
}

/*
 * 1 if selector(s(img)) equals s(selector(img)) for the symmetry s, 0 if not;
 * -1 if a call fails.
 */
static int commutes_with(selector_id which, const p26_image *img, int connectivity,
                         p26_test_symmetry s)
{
    p26_image *selected = NULL;
    p26_image *image_of_img = p26_test_transform(img, s);
    p26_image *selected_of_image = NULL;
    p26_image *image_of_selected = NULL;
    int result = -1;
    if (image_of_img != NULL && selectors[which](img, connectivity, &selected) == P26_OK &&
        selectors[which](image_of_img, connectivity, &selected_of_image) == P26_OK) {
        image_of_selected = p26_test_transform(selected, s);
        if (image_of_selected != NULL)
            result = p26_test_same_bytes(selected_of_image, image_of_selected);
    }
    p26_image_free(selected);
    p26_image_free(image_of_img);
    p26_image_free(selected_of_image);
    p26_image_free(image_of_selected);
    return result;
}

MU_TEST(selectors_commute_with_grid_symmetries)
{
    /* The selectors count neighbors and components: a rotation of 90 degrees or a mirror of
       the grid maps the neighborhood of a point to the neighborhood of its image, so the
       selection commutes with it. Random images (seed 26), density 20 % and 50 %. */
    const p26_test_symmetry symmetries_2d[3] = {P26_TEST_ROTATE_90, P26_TEST_MIRROR_X,
                                                P26_TEST_MIRROR_Y};
    const p26_test_symmetry symmetries_3d[5] = {P26_TEST_SWAP_XY, P26_TEST_MIRROR_Z,
                                                P26_TEST_MIRROR_X, P26_TEST_MIRROR_Y,
                                                P26_TEST_SWAP_YZ};
    const int connectivities_2d[2] = {4, 8};
    const int connectivities_3d[2] = {6, 26};
    const uint32_t densities[2] = {20, 50};
    p26_index selected_total[SELECTOR_COUNT] = {0, 0, 0};
    for (int d = 0; d < 2; d++) {
        p26_image *flat = p26_test_image_2d(24, 20);
        p26_image *volume = p26_test_image_3d(12, 10, 8);
        uint32_t state = 26u;
        p26_test_fill_random(flat, &state, densities[d]);
        p26_test_fill_random(volume, &state, densities[d]);
        for (selector_id which = END; which < SELECTOR_COUNT; which++)
            for (int c = 0; c < 2; c++) {
                for (int s = 0; s < 3; s++)
                    mu_assert_i64_eq(
                        1, commutes_with(which, flat, connectivities_2d[c], symmetries_2d[s]));
                for (int s = 0; s < 5; s++)
                    mu_assert_i64_eq(
                        1, commutes_with(which, volume, connectivities_3d[c], symmetries_3d[s]));
                selected_total[which] += count_selected(which, flat, connectivities_2d[c]) +
                                         count_selected(which, volume, connectivities_3d[c]);
            }
        p26_image_free(flat);
        p26_image_free(volume);
    }
    /* The images are varied enough for the check to mean something. */
    for (selector_id which = END; which < SELECTOR_COUNT; which++)
        mu_check(selected_total[which] > 0);
}

MU_TEST(empty_and_full_images)
{
    /* All background: no point is selected. */
    p26_image *empty_2d = p26_test_image_2d(5, 4);
    p26_image *empty_3d = p26_test_image_3d(4, 3, 2);
    const int connectivities_2d[2] = {4, 8};
    const int connectivities_3d[2] = {6, 26};
    for (selector_id which = END; which < SELECTOR_COUNT; which++)
        for (int c = 0; c < 2; c++) {
            mu_assert_i64_eq(0, count_selected(which, empty_2d, connectivities_2d[c]));
            mu_assert_i64_eq(0, count_selected(which, empty_3d, connectivities_3d[c]));
        }
    p26_image_free(empty_2d);
    p26_image_free(empty_3d);

    /* All object, 5 x 4 (the outside is background). No end or curve point. Junctions: with 8,
       all 20 points (a corner has 3 neighbors); with 4, all but the 4 corners (2 neighbors):
       16. */
    p26_image *full_2d = p26_test_image_2d(5, 4);
    p26_test_shape_box(full_2d, 0, 4, 0, 3, 0, 0);
    for (int c = 0; c < 2; c++) {
        mu_assert_i64_eq(0, count_selected(END, full_2d, connectivities_2d[c]));
        mu_assert_i64_eq(0, count_selected(CURVE, full_2d, connectivities_2d[c]));
    }
    mu_assert_i64_eq(16, count_selected(JUNCTION, full_2d, 4));
    mu_assert_i64_eq(20, count_selected(JUNCTION, full_2d, 8));
    p26_image_free(full_2d);

    /* All object, 4 x 4 x 4: every point has at least 3 neighbors (a corner has 3 with 6,
       7 with 26): 64 junctions, no end or curve point. */
    p26_image *full_3d = p26_test_image_3d(4, 4, 4);
    p26_test_shape_box(full_3d, 0, 3, 0, 3, 0, 3);
    for (int c = 0; c < 2; c++) {
        mu_assert_i64_eq(0, count_selected(END, full_3d, connectivities_3d[c]));
        mu_assert_i64_eq(0, count_selected(CURVE, full_3d, connectivities_3d[c]));
        mu_assert_i64_eq(64, count_selected(JUNCTION, full_3d, connectivities_3d[c]));
    }
    p26_image_free(full_3d);
}

MU_TEST(one_plane_3d_image)
{
    /* A full 3D image of shape (1, 5, 5): a plate one voxel thick, treated in 3D. Every point
       lies on the border plane z = 0, both first and last plane; the frame along z lets Pink
       select them.
       With 26, every point has at least 3 neighbors (a corner 3, the center 8): 25 junctions.
       With 6, a corner has 2 neighbors (and T = 1): 21 junctions. No end or curve point. */
    p26_image *plate = p26_test_image_3d(5, 5, 1);
    p26_test_shape_box(plate, 0, 4, 0, 4, 0, 0);
    mu_assert_i64_eq(25, count_selected(JUNCTION, plate, 26));
    mu_assert_i64_eq(1, selected_at(JUNCTION, plate, 26, 2, 2, 0));
    mu_assert_i64_eq(21, count_selected(JUNCTION, plate, 6));
    for (int c = 0; c < 2; c++) {
        const int connectivity = c == 0 ? 6 : 26;
        mu_assert_i64_eq(0, count_selected(END, plate, connectivity));
        mu_assert_i64_eq(0, count_selected(CURVE, plate, connectivity));
    }
    p26_image_free(plate);

    /* A full 3D image of shape (1, 1, 5): a line, 2 end points and 3 curve points. */
    p26_image *line = p26_test_image_3d(5, 1, 1);
    p26_test_shape_box(line, 0, 4, 0, 0, 0, 0);
    for (int c = 0; c < 2; c++) {
        const int connectivity = c == 0 ? 6 : 26;
        mu_assert_i64_eq(2, count_selected(END, line, connectivity));
        mu_assert_i64_eq(3, count_selected(CURVE, line, connectivity));
        mu_assert_i64_eq(0, count_selected(JUNCTION, line, connectivity));
    }
    p26_image_free(line);
}

/*
 * Calls the selector with out set to a non-NULL pointer first; returns the
 * status, and sets *out_cleared to 1 if out was set to NULL.
 */
static p26_status call_expecting_failure(selector_id which, const p26_image *img, int connectivity,
                                         int *out_cleared)
{
    static p26_image sentinel; /* any non-NULL value */
    p26_image *out = &sentinel;
    const p26_status status = selectors[which](img, connectivity, &out);
    *out_cleared = out == NULL;
    if (status == P26_OK)
        p26_image_free(out);
    return status;
}

MU_TEST(rejects_bad_arguments)
{
    p26_image *flat = p26_test_image_2d(3, 3);
    p26_image *cube = p26_test_image_3d(3, 3, 3);
    p26_image *integers = p26_test_image(3, 3, 3, 3, P26_I32);
    int cleared = 0;

    for (selector_id which = END; which < SELECTOR_COUNT; which++) {
        /* Connectivity 18: not supported, as in the rest of pink26/topology.h. */
        mu_assert_status(P26_E_UNSUPPORTED, call_expecting_failure(which, cube, 18, &cleared));
        mu_check(cleared);
        mu_check(strstr(p26_last_error(), "connectivity 18") != NULL);
        mu_assert_status(P26_E_UNSUPPORTED, call_expecting_failure(which, flat, 18, &cleared));
        mu_check(cleared);
        /* A connectivity of the other dimension, or no connectivity at all. */
        mu_assert_status(P26_E_INVALID_ARG, call_expecting_failure(which, flat, 6, &cleared));
        mu_check(cleared);
        mu_assert_status(P26_E_INVALID_ARG, call_expecting_failure(which, flat, 26, &cleared));
        mu_check(cleared);
        mu_assert_status(P26_E_INVALID_ARG, call_expecting_failure(which, cube, 4, &cleared));
        mu_check(cleared);
        mu_assert_status(P26_E_INVALID_ARG, call_expecting_failure(which, cube, 8, &cleared));
        mu_check(cleared);
        mu_assert_status(P26_E_INVALID_ARG, call_expecting_failure(which, cube, 0, &cleared));
        mu_check(cleared);
        /* Not a P26_U8 image, no image, no output. */
        mu_assert_status(P26_E_TYPE, call_expecting_failure(which, integers, 26, &cleared));
        mu_check(cleared);
        mu_assert_status(P26_E_INVALID_ARG, call_expecting_failure(which, NULL, 8, &cleared));
        mu_check(cleared);
        mu_assert_status(P26_E_INVALID_ARG, selectors[which](cube, 26, NULL));
    }

    p26_image_free(flat);
    p26_image_free(cube);
    p26_image_free(integers);
}

MU_TEST_SUITE(point_selection_suite)
{
    MU_RUN_TEST(segment_ends_and_inside);
    MU_RUN_TEST(curve_point_with_a_diagonal_neighbor);
    MU_RUN_TEST(cross_centre_is_a_junction);
    MU_RUN_TEST(branch_counts_of_a_skeleton);
    MU_RUN_TEST(junction_counts_neighbors_on_thick_objects);
    MU_RUN_TEST(objects_touching_the_border);
    MU_RUN_TEST(selectors_commute_with_grid_symmetries);
    MU_RUN_TEST(empty_and_full_images);
    MU_RUN_TEST(one_plane_3d_image);
    MU_RUN_TEST(rejects_bad_arguments);
}

int main(void)
{
    MU_RUN_SUITE(point_selection_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

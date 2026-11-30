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
 * Tests of the classification of 3D points of Malandain, Bertrand & Ayache
 * 1993 (p26_point_classes_3d(), include/pink26/topology.h). The class of an
 * object point depends only on T = C* (26-components of the object in N*26)
 * and T-bar = C-bar (6-components of the background in N*18 that are
 * 6-adjacent to the point), following Table 1 of the paper. Each reference
 * shape below states its T and T-bar, checked with p26_topological_numbers_at().
 */

#include <string.h>
#include <pink26/topology.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"

/* Class of the point (x, y, z), with connectivity 26; -1 if the call fails. */
static int class_at(const p26_image *img, p26_index x, p26_index y, p26_index z)
{
    p26_image *classes = NULL;
    if (p26_point_classes_3d(img, 26, &classes) != P26_OK)
        return -1;
    const int value = p26_test_pixels(classes)[p26_test_index(img, x, y, z)];
    p26_image_free(classes);
    return value;
}

/* T (which = 0) or T-bar (which = 1) of the point (x, y, z), connectivity 26; -1 on failure. */
static int number_at(const p26_image *img, p26_index x, p26_index y, p26_index z, int which)
{
    int t = -1;
    int tbar = -1;
    if (p26_topological_numbers_at(img, p26_test_index(img, x, y, z), 26, &t, &tbar) != P26_OK)
        return -1;
    return which ? tbar : t;
}

/* Sets the point (x, y, z) to 1. */
static void set_point(p26_image *img, p26_index x, p26_index y, p26_index z)
{
    p26_test_pixels(img)[p26_test_index(img, x, y, z)] = 1;
}

/*
 * Hollow pyramid with its apex (cx, cy, cz) on top: the points
 * (cx + dx, cy + dy, cz - |dx| - |dy|) for |dx| + |dy| <= depth. Each layer
 * is a diamond-shaped ring of points that touch by their corners, a surface
 * for the 26-connectivity: it separates the background inside the pyramid
 * from the background outside.
 */
static void set_pyramid_down(p26_image *img, p26_index cx, p26_index cy, p26_index cz,
                             p26_index depth)
{
    for (p26_index dy = -depth; dy <= depth; dy++)
        for (p26_index dx = -depth; dx <= depth; dx++) {
            const p26_index level = (dx < 0 ? -dx : dx) + (dy < 0 ? -dy : dy);
            if (level <= depth)
                set_point(img, cx + dx, cy + dy, cz - level);
        }
}

/* The same pyramid upside down: apex at the bottom, the points (.., cz + |dx| + |dy|). */
static void set_pyramid_up(p26_image *img, p26_index cx, p26_index cy, p26_index cz,
                           p26_index depth)
{
    for (p26_index dy = -depth; dy <= depth; dy++)
        for (p26_index dx = -depth; dx <= depth; dx++) {
            const p26_index level = (dx < 0 ? -dx : dx) + (dy < 0 ? -dy : dy);
            if (level <= depth)
                set_point(img, cx + dx, cy + dy, cz + level);
        }
}

MU_TEST(each_class_on_a_reference_shape)
{
    /* INTERIOR (A): center of a ball of radius 2. Its 6 face neighbors are object, so no
       background point of N*18 is 6-adjacent to it: T-bar = 0 (T = 1). */
    p26_image *ball = p26_test_image_3d(7, 7, 7);
    p26_test_shape_ball(ball, 3, 3, 3, 2);
    mu_assert_i64_eq(1, number_at(ball, 3, 3, 3, 0));
    mu_assert_i64_eq(0, number_at(ball, 3, 3, 3, 1));
    mu_assert_i64_eq(P26_CLASS_INTERIOR, class_at(ball, 3, 3, 3));
    p26_image_free(ball);

    /* ISOLATED (B): a voxel alone. No object neighbor: T = 0 (T-bar = 1). */
    p26_image *single = p26_test_image_3d(3, 3, 3);
    set_point(single, 1, 1, 1);
    mu_assert_i64_eq(0, number_at(single, 1, 1, 1, 0));
    mu_assert_i64_eq(1, number_at(single, 1, 1, 1, 1));
    mu_assert_i64_eq(P26_CLASS_ISOLATED, class_at(single, 1, 1, 1));
    p26_image_free(single);

    /* BORDER (C): corner of a full 3x3x3 cube. Its 7 object neighbors form one component and
       the background around it is one component: T = 1, T-bar = 1 (a simple point). */
    p26_image *cube = p26_test_image_3d(5, 5, 5);
    p26_test_shape_box(cube, 1, 3, 1, 3, 1, 3);
    mu_assert_i64_eq(1, number_at(cube, 1, 1, 1, 0));
    mu_assert_i64_eq(1, number_at(cube, 1, 1, 1, 1));
    mu_assert_i64_eq(P26_CLASS_BORDER, class_at(cube, 1, 1, 1));
    p26_image_free(cube);

    /* CURVE (D): inner point of a straight line. Its two neighbors are 2 apart: T = 2; the
       background around a line is connected: T-bar = 1. */
    p26_image *line = p26_test_image_3d(7, 3, 3);
    p26_test_shape_box(line, 1, 5, 1, 1, 1, 1);
    mu_assert_i64_eq(2, number_at(line, 3, 1, 1, 0));
    mu_assert_i64_eq(1, number_at(line, 3, 1, 1, 1));
    mu_assert_i64_eq(P26_CLASS_CURVE, class_at(line, 3, 1, 1));
    p26_image_free(line);

    /* CURVES_JUNCTION (E): center of a cross of three lines along the diagonals (1, 1, 1),
       (1, 1, -1) and (1, -1, 1) of the cube. Lines along the axes would not do: they would
       cover the 6 face neighbors and make the center INTERIOR. The 6 neighbors on the lines
       are corners of N26, pairwise 2 apart: T = 6; N*18 holds no object point: T-bar = 1. */
    p26_image *star = p26_test_image_3d(5, 5, 5);
    for (p26_index k = -2; k <= 2; k++) {
        set_point(star, 2 + k, 2 + k, 2 + k);
        set_point(star, 2 + k, 2 + k, 2 - k);
        set_point(star, 2 + k, 2 - k, 2 + k);
    }
    mu_assert_i64_eq(6, number_at(star, 2, 2, 2, 0));
    mu_assert_i64_eq(1, number_at(star, 2, 2, 2, 1));
    mu_assert_i64_eq(P26_CLASS_CURVES_JUNCTION, class_at(star, 2, 2, 2));
    p26_image_free(star);

    /* SURFACE (F): inner point of a plate one voxel thick. Its 8 neighbors in the plate form
       one component: T = 1; the background above and below are two components: T-bar = 2. */
    p26_image *plate = p26_test_image_3d(5, 5, 3);
    p26_test_shape_box(plate, 0, 4, 0, 4, 1, 1);
    mu_assert_i64_eq(1, number_at(plate, 2, 2, 1, 0));
    mu_assert_i64_eq(2, number_at(plate, 2, 2, 1, 1));
    mu_assert_i64_eq(P26_CLASS_SURFACE, class_at(plate, 2, 2, 1));
    p26_image_free(plate);

    /* SURFACE_CURVE_JUNCTION (G): apex of a hollow pyramid (a surface: T-bar = 2, inside and
       outside), with a line planted on the apex, straight up. The first voxel of the line is
       2 apart from the first layer of the pyramid: T = 2. On a flat plate the foot of a
       perpendicular line is only a BORDER point: the line voxel touches the plate voxels
       around the foot (T = 1) and fills the face neighbor above it (T-bar = 1). */
    p26_image *funnel = p26_test_image_3d(9, 9, 7);
    set_pyramid_down(funnel, 4, 4, 3, 3);
    p26_test_shape_box(funnel, 4, 4, 4, 4, 4, 6);
    mu_assert_i64_eq(2, number_at(funnel, 4, 4, 3, 0));
    mu_assert_i64_eq(2, number_at(funnel, 4, 4, 3, 1));
    mu_assert_i64_eq(P26_CLASS_SURFACE_CURVE_JUNCTION, class_at(funnel, 4, 4, 3));
    p26_image *flat = p26_test_image_3d(7, 7, 5);
    p26_test_shape_box(flat, 0, 6, 0, 6, 1, 1);
    p26_test_shape_box(flat, 3, 3, 3, 3, 2, 4);
    mu_assert_i64_eq(1, number_at(flat, 3, 3, 1, 0));
    mu_assert_i64_eq(1, number_at(flat, 3, 3, 1, 1));
    mu_assert_i64_eq(P26_CLASS_BORDER, class_at(flat, 3, 3, 1));
    p26_image_free(flat);
    p26_image_free(funnel);

    /* SURFACES_JUNCTION (H): common edge of three half-planes, all containing the line
       x = 2, z = 2 (along y): one towards -x, two along the diagonals (+1, 0, +1) and
       (+1, 0, -1). The line makes the object neighbors one component: T = 1. The half-planes
       cut the background in three parts, each holding a face neighbor (+z, +x, -z):
       T-bar = 3. */
    p26_image *planes = p26_test_image_3d(5, 5, 5);
    for (p26_index y = 0; y < 5; y++)
        for (p26_index k = 0; k <= 2; k++) {
            set_point(planes, 2 - k, y, 2);
            set_point(planes, 2 + k, y, 2 + k);
            set_point(planes, 2 + k, y, 2 - k);
        }
    mu_assert_i64_eq(1, number_at(planes, 2, 2, 2, 0));
    mu_assert_i64_eq(3, number_at(planes, 2, 2, 2, 1));
    mu_assert_i64_eq(P26_CLASS_SURFACES_JUNCTION, class_at(planes, 2, 2, 2));
    p26_image_free(planes);

    /* SURFACES_CURVES_JUNCTION (I): common apex of two hollow pyramids, one pointing up and
       one pointing down (an hourglass). The two first layers are 2 apart: T = 2; the
       background is cut in three parts, inside each pyramid and outside: T-bar = 3. */
    p26_image *hourglass = p26_test_image_3d(9, 9, 9);
    set_pyramid_down(hourglass, 4, 4, 4, 3);
    set_pyramid_up(hourglass, 4, 4, 4, 3);
    mu_assert_i64_eq(2, number_at(hourglass, 4, 4, 4, 0));
    mu_assert_i64_eq(3, number_at(hourglass, 4, 4, 4, 1));
    mu_assert_i64_eq(P26_CLASS_SURFACES_CURVES_JUNCTION, class_at(hourglass, 4, 4, 4));
    /* A background point keeps the code 0 (BACKGROUND). */
    mu_assert_i64_eq(P26_CLASS_BACKGROUND, class_at(hourglass, 0, 0, 0));
    p26_image_free(hourglass);
}

/* 1 if the class of a point is the one Table 1 of [MBA93] gives for (T, T-bar). */
static int follows_table_1(int is_object, int t, int tbar, int point_class)
{
    if (!is_object)
        return point_class == P26_CLASS_BACKGROUND;
    switch (point_class) {
    case P26_CLASS_INTERIOR:
        return tbar == 0;
    case P26_CLASS_ISOLATED:
        return t == 0;
    case P26_CLASS_BORDER:
        return tbar == 1 && t == 1;
    case P26_CLASS_CURVE:
        return tbar == 1 && t == 2;
    case P26_CLASS_CURVES_JUNCTION:
        return tbar == 1 && t > 2;
    case P26_CLASS_SURFACE:
        return tbar == 2 && t == 1;
    case P26_CLASS_SURFACE_CURVE_JUNCTION:
        return tbar == 2 && t >= 2;
    case P26_CLASS_SURFACES_JUNCTION:
        return tbar > 2 && t == 1;
    case P26_CLASS_SURFACES_CURVES_JUNCTION:
        return tbar > 2 && t >= 2;
    default:
        return 0;
    }
}

/* 1 if the class of a point agrees with its point type (p26_point_types) and simple mask. */
static int agrees_with_point_type(int point_class, int type, int is_simple)
{
    const int border = point_class == P26_CLASS_BORDER;
    const int interior = point_class == P26_CLASS_INTERIOR;
    const int isolated = point_class == P26_CLASS_ISOLATED;
    const int surface = point_class == P26_CLASS_SURFACE;
    const int surfaces = point_class == P26_CLASS_SURFACES_JUNCTION;
    const int background = point_class == P26_CLASS_BACKGROUND;
    /* OTHER is T = 1 and T-bar >= 2: a surface point or a junction of surfaces. */
    return border == is_simple && border == (type == P26_POINT_SIMPLE) &&
           interior == (type == P26_POINT_INTERIOR) && isolated == (type == P26_POINT_ISOLATED) &&
           (surface || surfaces) == (type == P26_POINT_OTHER) &&
           background == (type == P26_POINT_BACKGROUND);
}

/*
 * Number of points of img whose class breaks Table 1 or disagrees with
 * p26_point_types() and p26_simple_points(); -1 if a call fails.
 */
static p26_index count_inconsistent_points(const p26_image *img)
{
    p26_image *classes = NULL;
    p26_image *types = NULL;
    p26_image *simple = NULL;
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    p26_index count = -1;
    if (p26_point_classes_3d(img, 26, &classes) == P26_OK &&
        p26_point_types(img, 26, &types) == P26_OK &&
        p26_simple_points(img, 26, &simple) == P26_OK &&
        p26_topological_numbers(img, 26, &t, &tbar) == P26_OK) {
        count = 0;
        for (p26_index i = 0; i < p26_test_pixel_count(img); i++) {
            const int point_class = p26_test_pixels(classes)[i];
            if (!follows_table_1(p26_test_pixels(img)[i] != 0, p26_test_pixels(t)[i],
                                 p26_test_pixels(tbar)[i], point_class) ||
                !agrees_with_point_type(point_class, p26_test_pixels(types)[i],
                                        p26_test_pixels(simple)[i]))
                count++;
        }
    }
    p26_image_free(classes);
    p26_image_free(types);
    p26_image_free(simple);
    p26_image_free(t);
    p26_image_free(tbar);
    return count;
}

/* Number of distinct classes in a class image. */
static int distinct_classes(const p26_image *img)
{
    p26_image *classes = NULL;
    if (p26_point_classes_3d(img, 26, &classes) != P26_OK)
        return -1;
    int seen[P26_CLASS_SURFACES_CURVES_JUNCTION + 1] = {0};
    int count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(classes); i++) {
        const int value = p26_test_pixels(classes)[i];
        if (value <= P26_CLASS_SURFACES_CURVES_JUNCTION && !seen[value]) {
            seen[value] = 1;
            count++;
        }
    }
    p26_image_free(classes);
    return count;
}

MU_TEST(consistent_with_point_types)
{
    /* Random 12 x 10 x 8 images (seed 26) of density 30 % and 60 %. On every point: the class
       follows Table 1 for its (T, T-bar); BORDER <=> simple; INTERIOR, ISOLATED and BACKGROUND
       match the point types of the same name; SURFACE or SURFACES_JUNCTION <=> OTHER. */
    const uint32_t densities[2] = {30, 60};
    for (int i = 0; i < 2; i++) {
        p26_image *img = p26_test_image_3d(12, 10, 8);
        uint32_t state = 26u;
        p26_test_fill_random(img, &state, densities[i]);
        mu_assert_i64_eq(0, count_inconsistent_points(img));
        /* The images are varied enough for the check to mean something. */
        mu_check(distinct_classes(img) >= 6);
        p26_image_free(img);
    }
}

/* 1 if classes(s(img)) equals s(classes(img)) for the symmetry s; -1 if a call fails. */
static int commutes_with(const p26_image *img, p26_test_symmetry s)
{
    p26_image *classes = NULL;
    p26_image *image_of_img = p26_test_transform(img, s);
    p26_image *classes_of_image = NULL;
    p26_image *image_of_classes = NULL;
    int result = -1;
    if (image_of_img != NULL && p26_point_classes_3d(img, 26, &classes) == P26_OK &&
        p26_point_classes_3d(image_of_img, 26, &classes_of_image) == P26_OK) {
        image_of_classes = p26_test_transform(classes, s);
        if (image_of_classes != NULL)
            result = p26_test_same_bytes(classes_of_image, image_of_classes);
    }
    p26_image_free(classes);
    p26_image_free(image_of_img);
    p26_image_free(classes_of_image);
    p26_image_free(image_of_classes);
    return result;
}

MU_TEST(classes_commute_with_grid_symmetries)
{
    /* T and T-bar only count components: a symmetry of the grid maps the neighborhood of p to
       the neighborhood of its image and keeps both numbers, hence the class. */
    const p26_test_symmetry symmetries[5] = {P26_TEST_SWAP_XY, P26_TEST_MIRROR_Z, P26_TEST_MIRROR_X,
                                             P26_TEST_MIRROR_Y, P26_TEST_SWAP_YZ};
    const uint32_t densities[2] = {30, 60};
    for (int i = 0; i < 2; i++) {
        p26_image *img = p26_test_image_3d(12, 10, 8);
        uint32_t state = 26u;
        p26_test_fill_random(img, &state, densities[i]);
        for (int s = 0; s < 5; s++)
            mu_assert_i64_eq(1, commutes_with(img, symmetries[s]));
        p26_image_free(img);
    }
}

MU_TEST(objects_touching_the_border)
{
    /* A 5 x 5 plate one voxel thick on the face z = 0 of the volume. The image is surrounded
       by an infinite background, so the plate still separates the background below it (outside
       the image) from the background above: its center is SURFACE. */
    p26_image *img = p26_test_image_3d(7, 7, 4);
    p26_test_shape_box(img, 1, 5, 1, 5, 0, 0);
    mu_assert_i64_eq(1, number_at(img, 3, 3, 0, 0));
    mu_assert_i64_eq(2, number_at(img, 3, 3, 0, 1));
    mu_assert_i64_eq(P26_CLASS_SURFACE, class_at(img, 3, 3, 0));
    /* A corner of the plate: T = 1 (3 object neighbors) and T-bar = 1: BORDER. */
    mu_assert_i64_eq(P26_CLASS_BORDER, class_at(img, 1, 1, 0));
    p26_image_free(img);
}

/* Number of points of img of the given class; -1 if the call fails. */
static p26_index count_class(const p26_image *img, int point_class)
{
    p26_image *classes = NULL;
    if (p26_point_classes_3d(img, 26, &classes) != P26_OK)
        return -1;
    p26_index count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(classes); i++)
        count += p26_test_pixels(classes)[i] == point_class;
    p26_image_free(classes);
    return count;
}

MU_TEST(empty_and_full_images)
{
    /* All background: every point is BACKGROUND. */
    p26_image *empty = p26_test_image_3d(4, 3, 2);
    mu_assert_i64_eq(24, count_class(empty, P26_CLASS_BACKGROUND));
    p26_image_free(empty);

    /* All object, 4 x 4 x 4: the 8 inner points see no background (INTERIOR); each of the 56
       points of the surface of the box is simple (BORDER), the outside being background. */
    p26_image *full = p26_test_image_3d(4, 4, 4);
    p26_test_shape_box(full, 0, 3, 0, 3, 0, 3);
    mu_assert_i64_eq(8, count_class(full, P26_CLASS_INTERIOR));
    mu_assert_i64_eq(56, count_class(full, P26_CLASS_BORDER));
    p26_image_free(full);
}

MU_TEST(one_plane_3d_image)
{
    /* A 3D image of shape (1, 5, 5) full of object: a plate of thickness 1, treated in 3D
       (planes z = -1 and z = 1 are background outside the image). Its center is SURFACE. */
    p26_image *img = p26_test_image_3d(5, 5, 1);
    p26_test_shape_box(img, 0, 4, 0, 4, 0, 0);
    mu_assert_i64_eq(P26_CLASS_SURFACE, class_at(img, 2, 2, 0));
    p26_image_free(img);
}

MU_TEST(rejects_bad_arguments)
{
    p26_image *flat = p26_test_image_2d(3, 3);
    p26_image *cube = p26_test_image_3d(3, 3, 3);
    p26_image *integers = p26_test_image(3, 3, 3, 3, P26_I32);
    p26_image *out = NULL;

    /* 2D images are rejected whatever the connectivity. */
    mu_assert_status(P26_E_INVALID_ARG, p26_point_classes_3d(flat, 8, &out));
    mu_check(out == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_point_classes_3d(flat, 26, &out));
    mu_check(out == NULL);
    /* 6-connected objects: Table 1 is written for 26-connected objects. */
    mu_assert_status(P26_E_UNSUPPORTED, p26_point_classes_3d(cube, 6, &out));
    mu_check(out == NULL);
    mu_check(strstr(p26_last_error(), "the Malandain-Bertrand-Ayache classification is defined "
                                      "for 26-connected objects") != NULL);
    mu_assert_status(P26_E_UNSUPPORTED, p26_point_classes_3d(cube, 18, &out));
    mu_check(out == NULL);
    mu_check(strstr(p26_last_error(), "connectivity 18") != NULL);
    mu_check(strstr(p26_last_error(), "use 26") != NULL);
    /* Any other value: the message advises 26, the only connectivity accepted here. */
    mu_assert_status(P26_E_INVALID_ARG, p26_point_classes_3d(cube, 8, &out));
    mu_check(out == NULL);
    mu_check(strstr(p26_last_error(), "(use 26)") != NULL);
    mu_assert_status(P26_E_TYPE, p26_point_classes_3d(integers, 26, &out));
    mu_check(out == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_point_classes_3d(NULL, 26, &out));
    mu_check(out == NULL);
    mu_assert_status(P26_E_INVALID_ARG, p26_point_classes_3d(cube, 26, NULL));

    p26_image_free(flat);
    p26_image_free(cube);
    p26_image_free(integers);
}

MU_TEST_SUITE(point_classes_3d_suite)
{
    MU_RUN_TEST(each_class_on_a_reference_shape);
    MU_RUN_TEST(consistent_with_point_types);
    MU_RUN_TEST(classes_commute_with_grid_symmetries);
    MU_RUN_TEST(objects_touching_the_border);
    MU_RUN_TEST(empty_and_full_images);
    MU_RUN_TEST(one_plane_3d_image);
    MU_RUN_TEST(rejects_bad_arguments);
}

int main(void)
{
    MU_RUN_SUITE(point_classes_3d_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

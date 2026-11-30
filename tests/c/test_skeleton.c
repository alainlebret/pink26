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
 * Tests of the homotopic skeletons (include/pink26/skeleton.h).
 *
 * The topology of an image is checked by p26_topology_signature_of(), written
 * independently of the library (tests/include/p26_topology_signature.h):
 * components of the object and of the background and, in 3D, the Euler
 * characteristic. Pseudo-random images use the seed 26.
 */

#include <math.h>
#include <pink26/distance.h>
#include <pink26/skeleton.h>
#include <pink26/topology.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"
#include "p26_topology_signature.h"

enum { SEED = 26 };

/* Sizes of the random images: rs x cs in 2D, rs x cs x ds in 3D. */
enum { ROW_SIZE_2D = 20, COLUMN_SIZE_2D = 16, ROW_SIZE_3D = 10, COLUMN_SIZE_3D = 9, DEPTH_3D = 8 };

/* Densities of the random images, in percent. */
#define DENSITY_COUNT 2
static const uint32_t densities[DENSITY_COUNT] = {40, 60};

/* Both skeletons have the same signature. */
typedef p26_status (*skeleton_function)(const p26_image *binary, int connectivity,
                                        const p26_image *priority, const p26_image *inhibit,
                                        p26_image **out);

#define SKELETON_COUNT 2
static const skeleton_function skeletons[SKELETON_COUNT] = {p26_ultimate_skeleton,
                                                            p26_curvilinear_skeleton};

/* ------------------------------------------------------------------ */
/* Helpers                                                             */
/* ------------------------------------------------------------------ */

/* 1 if both images have the same topology signature. */
static int same_topology(const p26_image *a, const p26_image *b, int connectivity)
{
    return p26_topology_signature_equal(p26_topology_signature_of(a, connectivity),
                                        p26_topology_signature_of(b, connectivity));
}

/* ------------------------------------------------------------------ */
/* Checks on random images                                             */
/* ------------------------------------------------------------------ */

/* Outcome of a check on one image: 0 when everything holds. */
typedef enum {
    CHECK_OK = 0,
    CHECK_CALL_FAILED,
    CHECK_NOT_ZERO_ONE,
    CHECK_NOT_SUBSET,
    CHECK_TOPOLOGY_CHANGED,
    CHECK_SIMPLE_POINT_LEFT,
    CHECK_INHIBITED_POINT_REMOVED,
    CHECK_NOT_IDEMPOTENT
} check_result;

/* A random image of the dimension (ROW_SIZE_* and COLUMN_SIZE_* above), or NULL. */
static p26_image *random_image(int ndim, uint32_t *state, uint32_t density_percent)
{
    p26_image *img = ndim == 2 ? p26_test_image_2d(ROW_SIZE_2D, COLUMN_SIZE_2D)
                               : p26_test_image_3d(ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D);
    if (img != NULL)
        p26_test_fill_random(img, state, density_percent);
    return img;
}

/* Skeleton result is 0/1, a subset of binary, and has its topology. */
static check_result check_skeleton_basics(const p26_image *binary, int connectivity,
                                          const p26_image *skeleton)
{
    if (!p26_test_is_zero_one(skeleton))
        return CHECK_NOT_ZERO_ONE;
    if (!p26_is_subset(skeleton, binary))
        return CHECK_NOT_SUBSET;
    if (!same_topology(skeleton, binary, connectivity))
        return CHECK_TOPOLOGY_CHANGED;
    return CHECK_OK;
}

/* Subset and topology on one random image, for one skeleton function. */
static check_result check_random_subset_topology(skeleton_function skeleton, int ndim,
                                                 int connectivity, uint32_t *state,
                                                 uint32_t density_percent)
{
    p26_image *binary = random_image(ndim, state, density_percent);
    p26_image *out = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (binary != NULL && skeleton(binary, connectivity, NULL, NULL, &out) == P26_OK)
        result = check_skeleton_basics(binary, connectivity, out);
    p26_image_free(out);
    p26_image_free(binary);
    return result;
}

/* Runs a check on every skeleton, dimension, connectivity and density; first failure or 0. */
static check_result check_all_random(check_result (*check)(skeleton_function, int, int, uint32_t *,
                                                           uint32_t),
                                     int ultimate_only)
{
    static const int connectivities[2][2] = {{4, 8}, {6, 26}};
    uint32_t state = SEED;
    for (int s = 0; s < (ultimate_only ? 1 : SKELETON_COUNT); s++)
        for (int ndim = 2; ndim <= 3; ndim++)
            for (int c = 0; c < 2; c++)
                for (int d = 0; d < DENSITY_COUNT; d++) {
                    const check_result result = check(
                        skeletons[s], ndim, connectivities[ndim - 2][c], &state, densities[d]);
                    if (result != CHECK_OK) {
                        printf("(skeleton %d, %dD, connectivity %d, density %u) ", s, ndim,
                               connectivities[ndim - 2][c], (unsigned)densities[d]);
                        return result;
                    }
                }
    return CHECK_OK;
}

/* A random sparse inhibit image (about 10 % of the pixels) of the shape of binary. */
static p26_image *random_inhibit(const p26_image *binary, uint32_t *state)
{
    p26_image *inhibit = binary->ndim == 2
                             ? p26_test_image_2d(p26_rs(binary), p26_cs(binary))
                             : p26_test_image_3d(p26_rs(binary), p26_cs(binary), p26_ds(binary));
    if (inhibit != NULL)
        p26_test_fill_random(inhibit, state, 10);
    return inhibit;
}

/* Ultimate skeleton with inhibit: no simple point left outside inhibit. */
static check_result check_random_no_simple_point(skeleton_function skeleton, int ndim,
                                                 int connectivity, uint32_t *state,
                                                 uint32_t density_percent)
{
    p26_image *binary = random_image(ndim, state, density_percent);
    p26_image *inhibit = binary != NULL ? random_inhibit(binary, state) : NULL;
    p26_image *plain = NULL, *inhibited = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (inhibit != NULL && skeleton(binary, connectivity, NULL, NULL, &plain) == P26_OK &&
        skeleton(binary, connectivity, NULL, inhibit, &inhibited) == P26_OK) {
        result = check_skeleton_basics(binary, connectivity, inhibited);
        if (result == CHECK_OK &&
            (p26_test_simple_points_outside(plain, connectivity, NULL) != 0 ||
             p26_test_simple_points_outside(inhibited, connectivity, inhibit) != 0))
            result = CHECK_SIMPLE_POINT_LEFT;
    }
    p26_image_free(plain);
    p26_image_free(inhibited);
    p26_image_free(inhibit);
    p26_image_free(binary);
    return result;
}

/* The object points of inhibit are all in the skeleton. */
static check_result check_random_inhibited_kept(skeleton_function skeleton, int ndim,
                                                int connectivity, uint32_t *state,
                                                uint32_t density_percent)
{
    p26_image *binary = random_image(ndim, state, density_percent);
    p26_image *inhibit = binary != NULL ? random_inhibit(binary, state) : NULL;
    p26_image *out = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (inhibit != NULL && skeleton(binary, connectivity, NULL, inhibit, &out) == P26_OK) {
        result = check_skeleton_basics(binary, connectivity, out);
        for (p26_index i = 0; result == CHECK_OK && i < p26_test_pixel_count(binary); i++)
            if (p26_test_pixels(binary)[i] && p26_test_pixels(inhibit)[i] &&
                !p26_test_pixels(out)[i])
                result = CHECK_INHIBITED_POINT_REMOVED;
    }
    p26_image_free(out);
    p26_image_free(inhibit);
    p26_image_free(binary);
    return result;
}

/* Skeleton of the skeleton is the skeleton. */
static check_result check_random_idempotent(skeleton_function skeleton, int ndim, int connectivity,
                                            uint32_t *state, uint32_t density_percent)
{
    p26_image *binary = random_image(ndim, state, density_percent);
    p26_image *once = NULL, *twice = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (binary != NULL && skeleton(binary, connectivity, NULL, NULL, &once) == P26_OK &&
        skeleton(once, connectivity, NULL, NULL, &twice) == P26_OK)
        result = p26_test_same_bytes(once, twice) ? CHECK_OK : CHECK_NOT_IDEMPOTENT;
    p26_image_free(once);
    p26_image_free(twice);
    p26_image_free(binary);
    return result;
}

/* ------------------------------------------------------------------ */
/* Tests                                                               */
/* ------------------------------------------------------------------ */

MU_TEST(ultimate_of_disk_is_one_point)
{
    static const int connectivities[2] = {4, 8};
    for (int c = 0; c < 2; c++) {
        p26_image *disk = p26_test_image_2d(13, 13);
        p26_image *out = NULL;
        p26_test_shape_shell(disk, 6, 6, 0, -1, 16); /* radius 4 */
        mu_assert_status(P26_OK, p26_ultimate_skeleton(disk, connectivities[c], NULL, NULL, &out));
        mu_assert_i64_eq(1, p26_count_object_points(out));
        mu_assert(p26_is_subset(out, disk), "the skeleton must lie in the disk");
        mu_assert(p26_test_is_zero_one(out), "the skeleton must be 0/1");
        p26_image_free(out);
        p26_image_free(disk);
    }
}

MU_TEST(ultimate_of_annulus_is_closed_curve)
{
    static const int connectivities[2] = {4, 8};
    for (int c = 0; c < 2; c++) {
        p26_image *annulus = p26_test_image_2d(17, 17);
        p26_image *out = NULL;
        p26_topology_signature signature;
        p26_test_shape_shell(annulus, 8, 8, 0, 9, 49); /* radii 3 (excluded) to 7 */
        mu_assert_status(P26_OK,
                         p26_ultimate_skeleton(annulus, connectivities[c], NULL, NULL, &out));
        signature = p26_topology_signature_of(out, connectivities[c]);
        mu_assert(signature.object_components >= 0, "signature failed");
        mu_assert_i64_eq(1, signature.object_components);
        mu_assert_i64_eq(2, signature.background_components); /* the hole is kept */
        mu_assert_i64_eq(0, p26_test_simple_points_outside(out, connectivities[c], NULL));
        mu_assert(p26_is_subset(out, annulus), "the skeleton must lie in the annulus");
        mu_assert(p26_count_object_points(out) < p26_count_object_points(annulus),
                  "the annulus must be thinned");
        p26_image_free(out);
        p26_image_free(annulus);
    }
}

MU_TEST(ultimate_of_ball_is_one_voxel)
{
    static const int connectivities[2] = {6, 26};
    for (int c = 0; c < 2; c++) {
        p26_image *ball = p26_test_image_3d(11, 11, 11);
        p26_image *out = NULL;
        p26_test_shape_shell(ball, 5, 5, 5, -1, 16); /* radius 4 */
        mu_assert_status(P26_OK, p26_ultimate_skeleton(ball, connectivities[c], NULL, NULL, &out));
        mu_assert_i64_eq(1, p26_count_object_points(out));
        mu_assert(p26_is_subset(out, ball), "the skeleton must lie in the ball");
        p26_image_free(out);
        p26_image_free(ball);
    }
}

MU_TEST(ultimate_of_torus_keeps_its_tunnel)
{
    static const int connectivities[2] = {6, 26};
    for (int c = 0; c < 2; c++) {
        p26_image *torus = p26_test_image_3d(17, 17, 9);
        p26_image *out = NULL;
        p26_topology_signature before, after;
        p26_test_shape_torus(torus, 8.0, 8.0, 4.0, 5.0, 2.5);
        before = p26_topology_signature_of(torus, connectivities[c]);
        mu_assert(before.object_components >= 0, "signature failed");
        mu_assert_i64_eq(1, before.object_components);
        mu_assert_i64_eq(1, before.background_components);
        mu_assert_i64_eq(0, before.euler); /* 1 component - 1 tunnel + 0 cavity */
        mu_assert_status(P26_OK, p26_ultimate_skeleton(torus, connectivities[c], NULL, NULL, &out));
        after = p26_topology_signature_of(out, connectivities[c]);
        mu_assert(after.object_components >= 0, "signature failed");
        mu_assert_i64_eq(before.object_components, after.object_components);
        mu_assert_i64_eq(before.background_components, after.background_components);
        mu_assert_i64_eq(0, after.euler);
        mu_assert_i64_eq(0, p26_test_simple_points_outside(out, connectivities[c], NULL));
        mu_assert(p26_count_object_points(out) < p26_count_object_points(torus),
                  "the torus must be thinned");
        p26_image_free(out);
        p26_image_free(torus);
    }
}

MU_TEST(skeleton_is_subset_and_has_same_topology)
{
    mu_assert_i64_eq(CHECK_OK, check_all_random(check_random_subset_topology, 0));
}

MU_TEST(no_simple_point_left_outside_inhibit)
{
    mu_assert_i64_eq(CHECK_OK, check_all_random(check_random_no_simple_point, 1));
}

MU_TEST(inhibited_points_are_kept)
{
    mu_assert_i64_eq(CHECK_OK, check_all_random(check_random_inhibited_kept, 0));
}

/*
 * Ultimate skeleton only: it has no simple point left, so a second pass
 * removes nothing. The curvilinear skeleton is not idempotent (see
 * curvilinear_shortens_thin_curves).
 */
MU_TEST(idempotent)
{
    mu_assert_i64_eq(CHECK_OK, check_all_random(check_random_idempotent, 1));
}

/*
 * Pink's lskelcurv constrains the points with T > 1 at the start: on a curve
 * one pixel thick, the inner points are constrained but the two end points
 * (T = 1) are simple and not constrained, so they are removed. Each pass
 * therefore shortens every open curve by one pixel at each end.
 */
MU_TEST(curvilinear_shortens_thin_curves)
{
    for (int connectivity = 4; connectivity <= 8; connectivity += 4) {
        p26_image *segment = p26_test_image_2d(9, 3);
        p26_image *out = NULL;
        p26_test_shape_box(segment, 1, 7, 1, 1, 0, 0);
        mu_assert_status(P26_OK, p26_curvilinear_skeleton(segment, connectivity, NULL, NULL, &out));
        mu_assert_i64_eq(5, p26_count_object_points(out));
        mu_assert_i64_eq(0, p26_test_pixels(out)[p26_test_index(out, 1, 1, 0)]);
        mu_assert_i64_eq(0, p26_test_pixels(out)[p26_test_index(out, 7, 1, 0)]);
        p26_image_free(out);
        p26_image_free(segment);
    }
}

MU_TEST(curvilinear_keeps_the_arms_of_a_cross)
{
    /* Cross of width 3 centered on (10, 10), arms from 2 to 18. */
    static const int connectivities[2] = {4, 8};
    for (int c = 0; c < 2; c++) {
        p26_image *cross = p26_test_image_2d(21, 21);
        p26_image *curve = NULL, *point = NULL;
        p26_test_shape_cross(cross, 2, 18, 9, 11);
        mu_assert_status(P26_OK,
                         p26_curvilinear_skeleton(cross, connectivities[c], NULL, NULL, &curve));
        mu_assert_status(P26_OK,
                         p26_ultimate_skeleton(cross, connectivities[c], NULL, NULL, &point));
        mu_assert_i64_eq(1, p26_count_object_points(point));
        mu_assert(p26_is_subset(curve, cross), "the skeleton must lie in the cross");
        mu_assert(same_topology(curve, cross, connectivities[c]), "topology must be kept");
        mu_assert_i64_eq(4, p26_test_count_end_points(curve));
        /*
         * every arm keeps its end, within 2 pixels of the tip: the last
         * pixels of a 3-pixel-wide arm go with the first layer, before the
         * arm is thin enough for its middle line to be an isthmus
         */
        mu_assert(p26_test_has_point_in(curve, 2, 4, 9, 11, 0, 0), "left arm end kept");
        mu_assert(p26_test_has_point_in(curve, 16, 18, 9, 11, 0, 0), "right arm end kept");
        mu_assert(p26_test_has_point_in(curve, 9, 11, 2, 4, 0, 0), "top arm end kept");
        mu_assert(p26_test_has_point_in(curve, 9, 11, 16, 18, 0, 0), "bottom arm end kept");
        /* thin: no 2x2 block of object points */
        for (p26_index y = 0; y + 1 < 21; y++)
            for (p26_index x = 0; x + 1 < 21; x++) {
                const int block = p26_test_pixels(curve)[p26_test_index(curve, x, y, 0)] &&
                                  p26_test_pixels(curve)[p26_test_index(curve, x + 1, y, 0)] &&
                                  p26_test_pixels(curve)[p26_test_index(curve, x, y + 1, 0)] &&
                                  p26_test_pixels(curve)[p26_test_index(curve, x + 1, y + 1, 0)];
                mu_assert(!block, "the curvilinear skeleton must be thin");
            }
        p26_image_free(curve);
        p26_image_free(point);
        p26_image_free(cross);
    }
}

/*
 * 3D cross: three bars of section 3 x 3 through (10, 10, 10), from 2 to 18
 * along each axis. The curvilinear skeleton keeps six thin branches, each
 * ending within 2 voxels of its tip; the ultimate skeleton is one voxel.
 */
MU_TEST(curvilinear_3d_keeps_the_arms_of_a_cross)
{
    enum { SIDE = 21, LOW = 2, HIGH = 18, BAR_LOW = 9, BAR_HIGH = 11, REACH = 2 };
    /* every voxel on the three center lines: an upper bound for a thin skeleton */
    enum { CENTER_LINES = 3 * (HIGH - LOW + 1) - 2 };
    static const int connectivities[2] = {6, 26};
    for (int c = 0; c < 2; c++) {
        p26_image *cross = p26_test_image_3d(SIDE, SIDE, SIDE);
        p26_image *curve = NULL, *point = NULL;
        p26_test_shape_cross(cross, LOW, HIGH, BAR_LOW, BAR_HIGH);
        mu_assert_status(P26_OK,
                         p26_curvilinear_skeleton(cross, connectivities[c], NULL, NULL, &curve));
        mu_assert_status(P26_OK,
                         p26_ultimate_skeleton(cross, connectivities[c], NULL, NULL, &point));
        mu_assert_i64_eq(1, p26_count_object_points(point));
        mu_assert_i64_eq(CHECK_OK, check_skeleton_basics(cross, connectivities[c], curve));
        mu_assert_i64_eq(6, p26_test_count_end_points(curve));
        mu_assert(p26_count_object_points(curve) <= CENTER_LINES,
                  "the curvilinear skeleton must be thin");
        /* each branch reaches within REACH voxels of its tip, on both sides of each axis */
        for (int side = 0; side < 2; side++) {
            const p26_index tip_low = side == 0 ? LOW : HIGH - REACH;
            const p26_index tip_high = side == 0 ? LOW + REACH : HIGH;
            mu_assert(p26_test_has_point_in(curve, tip_low, tip_high, BAR_LOW, BAR_HIGH, BAR_LOW,
                                            BAR_HIGH),
                      "x branch end kept");
            mu_assert(p26_test_has_point_in(curve, BAR_LOW, BAR_HIGH, tip_low, tip_high, BAR_LOW,
                                            BAR_HIGH),
                      "y branch end kept");
            mu_assert(p26_test_has_point_in(curve, BAR_LOW, BAR_HIGH, BAR_LOW, BAR_HIGH, tip_low,
                                            tip_high),
                      "z branch end kept");
        }
        p26_image_free(curve);
        p26_image_free(point);
        p26_image_free(cross);
    }
}

/* Dense ranks of an I32 image, written for the test: number of distinct smaller values. */
static void dense_ranks_i32(const p26_image *values, p26_image *ranks)
{
    const int32_t *v = values->data;
    int32_t *r = ranks->data;
    for (p26_index i = 0; i < p26_test_pixel_count(values); i++) {
        int32_t smaller = 0;
        for (p26_index k = 0; k < p26_test_pixel_count(values); k++) {
            int first = v[k] < v[i]; /* count each smaller value once: at its first index */
            for (p26_index j = 0; first && j < k; j++)
                first = v[j] != v[k];
            smaller += first;
        }
        r[i] = smaller;
    }
}

/* 1 if skeleton(binary, connectivity, a) and skeleton(binary, connectivity, b) are equal; -1 on
 * error. */
static int same_skeleton(skeleton_function skeleton, const p26_image *binary, int connectivity,
                         const p26_image *a, const p26_image *b)
{
    p26_image *out_a = NULL, *out_b = NULL;
    int result = -1;
    if (skeleton(binary, connectivity, a, NULL, &out_a) == P26_OK &&
        skeleton(binary, connectivity, b, NULL, &out_b) == P26_OK)
        result = p26_test_same_bytes(out_a, out_b);
    p26_image_free(out_a);
    p26_image_free(out_b);
    return result;
}

/*
 * Integer priorities reach Pink unchanged. The 3D curvilinear skeleton
 * orders points by priority * 30 + d (d up to 44), so it depends on the
 * gaps between values: on this image, the distance map d and 100 d give
 * different skeletons (a ranking of both, as before, would make them equal).
 * The ultimate skeleton depends on the order only: d and 100 d agree. An
 * F32 copy of d (integer values) is the same as d; d + 0.5 (not integers) and
 * 3e7 d (out of the pass-through range) are ranked, like the ranks of d.
 */
MU_TEST(integer_priority_is_passed_unchanged)
{
    uint32_t state = SEED;
    p26_image *binary = random_image(3, &state, 85);
    p26_image *distance = NULL;
    mu_assert_status(P26_OK, p26_distance_map(binary, P26_DISTANCE_SQUARED_EUCLIDEAN, &distance));
    const p26_index count = p26_test_pixel_count(binary);
    const p26_index *shape = binary->shape;
    p26_image *scaled = p26_test_image(3, shape[0], shape[1], shape[2], P26_I32);
    p26_image *huge = p26_test_image(3, shape[0], shape[1], shape[2], P26_I32);
    p26_image *ranks = p26_test_image(3, shape[0], shape[1], shape[2], P26_I32);
    p26_image *as_float = p26_test_image(3, shape[0], shape[1], shape[2], P26_F32);
    p26_image *halves = p26_test_image(3, shape[0], shape[1], shape[2], P26_F64);
    const int32_t *d = distance->data;
    for (p26_index i = 0; i < count; i++) {
        ((int32_t *)scaled->data)[i] = 100 * d[i];
        ((int32_t *)huge->data)[i] = 30000000 * d[i];
        ((float *)as_float->data)[i] = (float)d[i];
        ((double *)halves->data)[i] = d[i] + 0.5;
    }
    dense_ranks_i32(distance, ranks);
    int32_t largest = 0;
    for (p26_index i = 0; i < count; i++)
        largest = d[i] > largest ? d[i] : largest;
    /* 3e7 * largest leaves the pass-through range (above 71582786) and still fits int32 */
    mu_assert(largest >= 3 && largest <= 71, "distance range of the test image");
    mu_assert_i64_eq(1, same_skeleton(p26_curvilinear_skeleton, binary, 26, NULL, distance));
    mu_assert_i64_eq(0, same_skeleton(p26_curvilinear_skeleton, binary, 26, distance, scaled));
    mu_assert_i64_eq(1, same_skeleton(p26_ultimate_skeleton, binary, 26, distance, scaled));
    mu_assert_i64_eq(1, same_skeleton(p26_curvilinear_skeleton, binary, 26, distance, as_float));
    mu_assert_i64_eq(1, same_skeleton(p26_curvilinear_skeleton, binary, 26, ranks, halves));
    mu_assert_i64_eq(1, same_skeleton(p26_curvilinear_skeleton, binary, 26, ranks, huge));
    p26_image_free(halves);
    p26_image_free(as_float);
    p26_image_free(ranks);
    p26_image_free(huge);
    p26_image_free(scaled);
    p26_image_free(distance);
    p26_image_free(binary);
}

/*
 * Regression: lskelcurv3d (connectivity 6) used FIFOs of N/2 points and
 * aborted with "Fifo full" on dense objects. In this lattice (background
 * where x + 2y + 3z is a multiple of 7) every object voxel has exactly one
 * background 6-neighbor: all 6/7 of the voxels enter the same batch.
 */
MU_TEST(curvilinear_3d_handles_dense_objects)
{
    enum { SIDE = 32 };
    p26_image *lattice = p26_test_image_3d(SIDE, SIDE, SIDE);
    p26_image *out = NULL;
    for (p26_index z = 0; z < SIDE; z++)
        for (p26_index y = 0; y < SIDE; y++)
            for (p26_index x = 0; x < SIDE; x++)
                p26_test_pixels(lattice)[p26_test_index(lattice, x, y, z)] =
                    (x + 2 * y + 3 * z) % 7 != 0;
    mu_assert_status(P26_OK, p26_curvilinear_skeleton(lattice, 6, NULL, NULL, &out));
    mu_assert_i64_eq(CHECK_OK, check_skeleton_basics(lattice, 6, out));
    p26_image_free(out);
    p26_image_free(lattice);
}

/* Vigilance point 1: the outside is background, the frame does not hold the object. */
MU_TEST(object_touching_border_is_shrunk)
{
    static const int connectivities_2d[2] = {4, 8};
    static const int connectivities_3d[2] = {6, 26};
    for (int c = 0; c < 2; c++) {
        p26_image *bar = p26_test_image_2d(15, 9);
        p26_image *out = NULL;
        p26_test_shape_box(bar, 0, 14, 3, 5, 0, 0); /* crosses the image from x = 0 to x = rs - 1 */
        mu_assert_status(P26_OK,
                         p26_ultimate_skeleton(bar, connectivities_2d[c], NULL, NULL, &out));
        mu_assert_i64_eq(1, p26_count_object_points(out));
        mu_assert(!p26_test_has_point_in(out, 0, 0, 0, 8, 0, 0) &&
                      !p26_test_has_point_in(out, 14, 14, 0, 8, 0, 0),
                  "the bar must not stay glued to the frame");
        p26_image_free(out);
        p26_image_free(bar);

        p26_image *rod = p26_test_image_3d(9, 5, 5);
        p26_test_shape_box(rod, 0, 8, 1, 3, 1, 3);
        mu_assert_status(P26_OK,
                         p26_ultimate_skeleton(rod, connectivities_3d[c], NULL, NULL, &out));
        mu_assert_i64_eq(1, p26_count_object_points(out));
        p26_image_free(out);
        p26_image_free(rod);
    }
}

/* Vigilance point 2: ties are broken in a fixed order. */
MU_TEST(constant_priority_is_deterministic)
{
    static const p26_dtype types[2] = {P26_F32, P26_U8};
    for (int s = 0; s < SKELETON_COUNT; s++)
        for (int t = 0; t < 2; t++) {
            uint32_t state = SEED;
            p26_image *binary = p26_test_image_2d(ROW_SIZE_2D, COLUMN_SIZE_2D);
            p26_image *priority = p26_test_image(2, COLUMN_SIZE_2D, ROW_SIZE_2D, 0, types[t]);
            p26_image *first = NULL, *second = NULL;
            p26_test_fill_random(binary, &state, 60);
            for (p26_index i = 0; i < p26_test_pixel_count(priority); i++) {
                if (types[t] == P26_F32)
                    ((float *)priority->data)[i] = 1.5f;
                else
                    p26_test_pixels(priority)[i] = 7;
            }
            mu_assert_status(P26_OK, skeletons[s](binary, 8, priority, NULL, &first));
            mu_assert_status(P26_OK, skeletons[s](binary, 8, priority, NULL, &second));
            mu_assert(p26_test_same_bytes(first, second), "two calls must give the same bytes");
            mu_assert_i64_eq(CHECK_OK, check_skeleton_basics(binary, 8, first));
            p26_image_free(first);
            p26_image_free(second);
            p26_image_free(priority);
            p26_image_free(binary);
        }
    /* 3D, and a constant priority on a disk-like object still gives one point */
    p26_image *ball = p26_test_image_3d(9, 9, 9);
    p26_image *priority = p26_test_image(3, 9, 9, 9, P26_F64);
    p26_image *first = NULL, *second = NULL;
    p26_test_shape_shell(ball, 4, 4, 4, -1, 9);
    for (p26_index i = 0; i < p26_test_pixel_count(priority); i++)
        ((double *)priority->data)[i] = -2.0;
    mu_assert_status(P26_OK, p26_ultimate_skeleton(ball, 26, priority, NULL, &first));
    mu_assert_status(P26_OK, p26_ultimate_skeleton(ball, 26, priority, NULL, &second));
    mu_assert(p26_test_same_bytes(first, second), "two calls must give the same bytes");
    mu_assert_i64_eq(1, p26_count_object_points(first));
    p26_image_free(first);
    p26_image_free(second);
    p26_image_free(priority);
    p26_image_free(ball);
}

/*
 * On a horizontal segment, the ultimate skeleton removes the end points in
 * priority order: the point of highest priority value is the one left. The
 * values differ by less than any cast to an integer could keep.
 */
MU_TEST(priority_order_is_kept_exactly)
{
    enum { LENGTH = 7, KEPT = 2 };
    p26_image *segment = p26_test_image_2d(LENGTH + 2, 3);
    p26_test_shape_box(segment, 1, LENGTH, 1, 1, 0, 0);
    p26_image *f64 = p26_test_image(2, 3, LENGTH + 2, 0, P26_F64);
    p26_image *f32 = p26_test_image(2, 3, LENGTH + 2, 0, P26_F32);
    p26_image *i32 = p26_test_image(2, 3, LENGTH + 2, 0, P26_I32);
    p26_image *u8 = p26_test_image(2, 3, LENGTH + 2, 0, P26_U8);
    for (p26_index i = 0; i < p26_test_pixel_count(segment); i++) {
        ((double *)f64->data)[i] = 1.0 + 1e-12 * (double)(i % 3);
        ((float *)f32->data)[i] = -INFINITY;
        ((int32_t *)i32->data)[i] = INT32_MIN + (int32_t)i;
        p26_test_pixels(u8)[i] = 200;
    }
    const p26_index kept = p26_test_index(segment, 1 + KEPT, 1, 0);
    ((double *)f64->data)[kept] = 1.0 + 3e-12;
    ((float *)f32->data)[kept] = INFINITY;
    ((int32_t *)i32->data)[kept] = INT32_MAX;
    p26_test_pixels(u8)[kept] = 255;
    const p26_image *priorities[4] = {f64, f32, i32, u8};
    for (int p = 0; p < 4; p++)
        for (int connectivity = 4; connectivity <= 8; connectivity += 4) {
            p26_image *out = NULL;
            mu_assert_status(
                P26_OK, p26_ultimate_skeleton(segment, connectivity, priorities[p], NULL, &out));
            mu_assert_i64_eq(1, p26_count_object_points(out));
            mu_assert_i64_eq(1, p26_test_pixels(out)[kept]);
            p26_image_free(out);
        }
    for (int p = 0; p < 4; p++)
        p26_image_free((p26_image *)priorities[p]);
    p26_image_free(segment);
}

MU_TEST(default_priority_is_squared_euclidean_distance)
{
    for (int s = 0; s < SKELETON_COUNT; s++)
        for (int ndim = 2; ndim <= 3; ndim++) {
            uint32_t state = SEED;
            const int connectivity = ndim == 2 ? 8 : 26;
            p26_image *binary = random_image(ndim, &state, 60);
            p26_image *distance = NULL, *by_default = NULL, *explicit_priority = NULL;
            mu_assert_status(P26_OK,
                             p26_distance_map(binary, P26_DISTANCE_SQUARED_EUCLIDEAN, &distance));
            mu_assert_status(P26_OK, skeletons[s](binary, connectivity, NULL, NULL, &by_default));
            mu_assert_status(
                P26_OK, skeletons[s](binary, connectivity, distance, NULL, &explicit_priority));
            mu_assert(p26_test_same_bytes(by_default, explicit_priority),
                      "NULL priority must be the squared Euclidean distance");
            p26_image_free(by_default);
            p26_image_free(explicit_priority);
            p26_image_free(distance);
            p26_image_free(binary);
        }
}

/* Vigilance point 3: a priority of the wrong shape or type is refused, nothing is read. */
MU_TEST(rejects_bad_priority)
{
    p26_image *binary = p26_test_image_2d(6, 5);
    p26_image *other_shape = p26_test_image(2, 5, 7, 0, P26_I32);
    p26_image *other_ndim = p26_test_image(3, 1, 5, 6, P26_I32);
    p26_image *nan64 = p26_test_image(2, 5, 6, 0, P26_F64);
    p26_image *nan32 = p26_test_image(2, 5, 6, 0, P26_F32);
    p26_image *unknown = p26_test_image(2, 5, 6, 0, P26_I32);
    p26_test_shape_box(binary, 1, 4, 1, 3, 0, 0);
    ((double *)nan64->data)[7] = NAN;
    ((float *)nan32->data)[0] = NAN;
    unknown->dtype = (p26_dtype)99;
    for (int s = 0; s < SKELETON_COUNT; s++) {
        p26_image *out = NULL;
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 8, other_shape, NULL, &out));
        mu_assert(out == NULL, "*out must stay NULL on error");
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 8, other_ndim, NULL, &out));
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 8, nan64, NULL, &out));
        mu_assert(strstr(p26_last_error(), "NaN") != NULL, "the message must name the NaN");
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 8, nan32, NULL, &out));
        mu_assert_status(P26_E_TYPE, skeletons[s](binary, 8, unknown, NULL, &out));
        mu_assert(out == NULL, "*out must stay NULL on error");
    }
    unknown->dtype = P26_I32;
    p26_image_free(unknown);
    p26_image_free(nan32);
    p26_image_free(nan64);
    p26_image_free(other_ndim);
    p26_image_free(other_shape);
    p26_image_free(binary);
}

MU_TEST(rejects_bad_inhibit_and_arguments)
{
    p26_image *binary = p26_test_image_2d(6, 5);
    p26_image *volume = p26_test_image_3d(6, 5, 4);
    p26_image *inhibit_i32 = p26_test_image(2, 5, 6, 0, P26_I32);
    p26_image *inhibit_shape = p26_test_image_2d(5, 6);
    p26_image *floats = p26_test_image(2, 5, 6, 0, P26_F32);
    for (int s = 0; s < SKELETON_COUNT; s++) {
        p26_image *out = NULL;
        mu_assert_status(P26_E_TYPE, skeletons[s](binary, 8, NULL, inhibit_i32, &out));
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 8, NULL, inhibit_shape, &out));
        mu_assert_status(P26_E_TYPE, skeletons[s](floats, 8, NULL, NULL, &out));
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](NULL, 8, NULL, NULL, &out));
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 8, NULL, NULL, NULL));
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](binary, 6, NULL, NULL, &out));
        mu_assert_status(P26_E_INVALID_ARG, skeletons[s](volume, 8, NULL, NULL, &out));
        mu_assert_status(P26_E_UNSUPPORTED, skeletons[s](volume, 18, NULL, NULL, &out));
        mu_assert(strstr(p26_last_error(), "18") != NULL, "the message must name 18");
        mu_assert(out == NULL, "*out must stay NULL on error");
    }
    p26_image_free(floats);
    p26_image_free(inhibit_shape);
    p26_image_free(inhibit_i32);
    p26_image_free(volume);
    p26_image_free(binary);
}

/* Vigilance point 4: empty image -> empty skeleton; full image -> one point (outside = background).
 */
MU_TEST(empty_and_full_images)
{
    static const int connectivities[2][2] = {{4, 8}, {6, 26}};
    for (int ndim = 2; ndim <= 3; ndim++)
        for (int c = 0; c < 2; c++) {
            const int connectivity = connectivities[ndim - 2][c];
            p26_image *img = ndim == 2 ? p26_test_image_2d(7, 6) : p26_test_image_3d(5, 4, 6);
            p26_image *out = NULL;
            for (int s = 0; s < SKELETON_COUNT; s++) {
                mu_assert_status(P26_OK, skeletons[s](img, connectivity, NULL, NULL, &out));
                mu_assert_i64_eq(0, p26_count_object_points(out));
                p26_image_free(out);
                out = NULL;
            }
            memset(img->data, 1, (size_t)p26_test_pixel_count(img));
            mu_assert_status(P26_OK, p26_ultimate_skeleton(img, connectivity, NULL, NULL, &out));
            mu_assert_i64_eq(1, p26_count_object_points(out));
            p26_image_free(out);
            out = NULL;
            mu_assert_status(P26_OK, p26_curvilinear_skeleton(img, connectivity, NULL, NULL, &out));
            mu_assert_i64_eq(CHECK_OK, check_skeleton_basics(img, connectivity, out));
            p26_image_free(out);
            p26_image_free(img);
        }
}

MU_TEST_SUITE(skeleton_suite)
{
    MU_RUN_TEST(ultimate_of_disk_is_one_point);
    MU_RUN_TEST(ultimate_of_annulus_is_closed_curve);
    MU_RUN_TEST(ultimate_of_ball_is_one_voxel);
    MU_RUN_TEST(ultimate_of_torus_keeps_its_tunnel);
    MU_RUN_TEST(skeleton_is_subset_and_has_same_topology);
    MU_RUN_TEST(no_simple_point_left_outside_inhibit);
    MU_RUN_TEST(inhibited_points_are_kept);
    MU_RUN_TEST(idempotent);
    MU_RUN_TEST(curvilinear_shortens_thin_curves);
    MU_RUN_TEST(curvilinear_keeps_the_arms_of_a_cross);
    MU_RUN_TEST(curvilinear_3d_keeps_the_arms_of_a_cross);
    MU_RUN_TEST(integer_priority_is_passed_unchanged);
    MU_RUN_TEST(curvilinear_3d_handles_dense_objects);
    MU_RUN_TEST(object_touching_border_is_shrunk);
    MU_RUN_TEST(constant_priority_is_deterministic);
    MU_RUN_TEST(priority_order_is_kept_exactly);
    MU_RUN_TEST(default_priority_is_squared_euclidean_distance);
    MU_RUN_TEST(rejects_bad_priority);
    MU_RUN_TEST(rejects_bad_inhibit_and_arguments);
    MU_RUN_TEST(empty_and_full_images);
}

int main(void)
{
    MU_RUN_SUITE(skeleton_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

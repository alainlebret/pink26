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
 * Tests of the distance maps (include/pink26/distance.h). Every expected
 * value comes from a brute-force reference written here: for each object
 * point, the minimum of the distance to every background point, the
 * background including the frame around the image. Pseudo-random images use
 * the seed 26.
 */

#include <pink26/distance.h>
#include "p26_test_helpers.h"

enum { SEED = 26 };

/* Image sizes: rs x cs in 2D, rs x cs x ds in 3D. */
enum { ROW_SIZE_2D = 9, COLUMN_SIZE_2D = 7, ROW_SIZE_3D = 5, COLUMN_SIZE_3D = 6, DEPTH_3D = 4 };

/* The distances compared with the reference. */
typedef enum { NORM_SQUARED_L2, NORM_L1, NORM_LINF, NORM_CHAMFER, NORM_D18 } norm_kind;

/* xorshift32 generator. */
static uint32_t rng_next(uint32_t *state)
{
    uint32_t x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

/* Allocates a U8 image of (cs, rs) or (ds, cs, rs) pixels, all 0. */
static p26_image *make_image(int ndim, p26_index d0, p26_index d1, p26_index d2)
{
    const p26_index shape[3] = {d0, d1, d2};
    p26_image *img = NULL;
    if (p26_image_alloc(ndim, shape, P26_U8, &img) != P26_OK)
        return NULL;
    return img;
}

/* Each pixel is 1 with probability about density_percent / 100. */
static void fill_random(p26_image *img, uint32_t *state, uint32_t density_percent)
{
    uint8_t *data = img->data;
    const p26_index count = p26_rs(img) * p26_cs(img) * p26_ds(img);
    for (p26_index i = 0; i < count; i++)
        data[i] = rng_next(state) % 100 < density_percent;
}

static p26_index absolute(p26_index v)
{
    return v < 0 ? -v : v;
}

static p26_index minimum(p26_index a, p26_index b)
{
    return a < b ? a : b;
}

static p26_index maximum(p26_index a, p26_index b)
{
    return a > b ? a : b;
}

/* Distance between two points given their offsets, for the chosen norm. */
static p26_index norm_of(norm_kind norm, p26_index dx, p26_index dy, p26_index dz)
{
    dx = absolute(dx);
    dy = absolute(dy);
    dz = absolute(dz);
    switch (norm) {
    case NORM_SQUARED_L2:
        return dx * dx + dy * dy + dz * dz;
    case NORM_L1:
        return dx + dy + dz;
    case NORM_LINF:
        return maximum(dx, maximum(dy, dz));
    case NORM_D18: /* unit steps between 18-neighbors */
        return maximum(maximum(dx, maximum(dy, dz)), (dx + dy + dz + 1) / 2);
    default: /* NORM_CHAMFER, 2D: 5 per straight step, 7 per diagonal step */
        return 5 * maximum(dx, dy) + 2 * minimum(dx, dy);
    }
}

/*
 * Brute-force map: min over every background point of the interior and over
 * the frame (the points just outside the image, one layer is enough because
 * a farther point is never nearer) of norm_of(); 0 on the background.
 */
static p26_index reference_at(const p26_image *img, norm_kind norm, p26_index x, p26_index y,
                              p26_index z)
{
    const uint8_t *data = img->data;
    const p26_index rs = p26_rs(img), cs = p26_cs(img), ds = p26_ds(img);
    if (data[(z * cs + y) * rs + x] == 0)
        return 0;
    const p26_index z_low = ds == 1 ? 0 : -1, z_high = ds == 1 ? 0 : ds;
    p26_index best = -1;
    for (p26_index qz = z_low; qz <= z_high; qz++)
        for (p26_index qy = -1; qy <= cs; qy++)
            for (p26_index qx = -1; qx <= rs; qx++) {
                const int inside = qx >= 0 && qx < rs && qy >= 0 && qy < cs && qz >= 0 && qz < ds;
                if (inside && data[(qz * cs + qy) * rs + qx] != 0)
                    continue; /* object point */
                const p26_index d = norm_of(norm, qx - x, qy - y, qz - z);
                if (best < 0 || d < best)
                    best = d;
            }
    return best;
}

/* Number of pixels of dist that differ from the brute-force reference. */
static p26_index count_mismatches(const p26_image *img, const p26_image *dist, norm_kind norm)
{
    const int32_t *values = dist->data;
    const p26_index rs = p26_rs(img), cs = p26_cs(img), ds = p26_ds(img);
    p26_index bad = 0;
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++)
                if (values[(z * cs + y) * rs + x] != reference_at(img, norm, x, y, z))
                    bad++;
    return bad;
}

/* Compares p26_distance_map(kind) with the reference on random images. */
static void check_against_reference(int ndim, p26_distance_kind kind, norm_kind norm)
{
    static const uint32_t densities[] = {30, 60, 90};
    uint32_t state = SEED;
    for (size_t k = 0; k < sizeof densities / sizeof densities[0]; k++) {
        p26_image *img = ndim == 2 ? make_image(2, COLUMN_SIZE_2D, ROW_SIZE_2D, 0)
                                   : make_image(3, DEPTH_3D, COLUMN_SIZE_3D, ROW_SIZE_3D);
        p26_image *dist = NULL;
        mu_assert(img != NULL, "cannot allocate the image");
        fill_random(img, &state, densities[k]);
        mu_assert_status(P26_OK, p26_distance_map(img, kind, &dist));
        mu_assert(dist != NULL && dist->dtype == P26_I32, "result must be an I32 image");
        mu_assert_i64_eq(ndim, dist->ndim);
        for (int axis = 0; axis < ndim; axis++)
            mu_assert_i64_eq(img->shape[axis], dist->shape[axis]);
        mu_assert_i64_eq(0, count_mismatches(img, dist, norm));
        p26_image_free(dist);
        p26_image_free(img);
    }
}

MU_TEST(squared_euclidean_matches_brute_force)
{
    check_against_reference(2, P26_DISTANCE_SQUARED_EUCLIDEAN, NORM_SQUARED_L2);
    check_against_reference(3, P26_DISTANCE_SQUARED_EUCLIDEAN, NORM_SQUARED_L2);
}

MU_TEST(d4_d8_d6_d26_match_brute_force)
{
    check_against_reference(2, P26_DISTANCE_D4, NORM_L1);
    check_against_reference(2, P26_DISTANCE_D8, NORM_LINF);
    check_against_reference(3, P26_DISTANCE_D6, NORM_L1);
    check_against_reference(3, P26_DISTANCE_D26, NORM_LINF);
}

/*
 * D18 steps between 18-neighbors: a path of unit steps (face and edge
 * neighbors) has length max(max(|dx|, |dy|, |dz|), ceil((|dx| + |dy| + |dz|) / 2)).
 */
MU_TEST(d18_matches_brute_force)
{
    check_against_reference(3, P26_DISTANCE_D18, NORM_D18);
}

/* The 5-7 chamfer distance equals 5 * max + 2 * min of the offset to the nearest background. */
MU_TEST(chamfer_matches_brute_force)
{
    check_against_reference(2, P26_DISTANCE_CHAMFER, NORM_CHAMFER);
}

MU_TEST(background_is_zero)
{
    static const p26_distance_kind kinds_2d[] = {
        P26_DISTANCE_SQUARED_EUCLIDEAN, P26_DISTANCE_CHAMFER, P26_DISTANCE_D4, P26_DISTANCE_D8};
    uint32_t state = SEED;
    p26_image *img = make_image(2, COLUMN_SIZE_2D, ROW_SIZE_2D, 0);
    mu_assert(img != NULL, "cannot allocate the image");
    fill_random(img, &state, 50);
    const uint8_t *data = img->data;
    for (size_t k = 0; k < sizeof kinds_2d / sizeof kinds_2d[0]; k++) {
        p26_image *dist = NULL;
        mu_assert_status(P26_OK, p26_distance_map(img, kinds_2d[k], &dist));
        const int32_t *values = dist->data;
        for (p26_index i = 0; i < ROW_SIZE_2D * COLUMN_SIZE_2D; i++) {
            if (data[i] == 0)
                mu_assert_i64_eq(0, values[i]);
            else
                mu_assert(values[i] >= 1, "an object point is at distance 1 at least");
        }
        p26_image_free(dist);
    }
    p26_image_free(img);
}

MU_TEST(single_object_pixel_has_distance_one)
{
    static const p26_distance_kind kinds_2d[] = {P26_DISTANCE_SQUARED_EUCLIDEAN, P26_DISTANCE_D4,
                                                 P26_DISTANCE_D8};
    for (size_t k = 0; k < sizeof kinds_2d / sizeof kinds_2d[0]; k++) {
        p26_image *img = make_image(2, 5, 5, 0);
        p26_image *dist = NULL;
        mu_assert(img != NULL, "cannot allocate the image");
        ((uint8_t *)img->data)[2 * 5 + 2] = 1;
        mu_assert_status(P26_OK, p26_distance_map(img, kinds_2d[k], &dist));
        mu_assert_i64_eq(1, ((const int32_t *)dist->data)[2 * 5 + 2]);
        p26_image_free(dist);
        p26_image_free(img);
    }
    /* chamfer: the nearest background point is a 4-neighbor, at cost 5 */
    p26_image *img = make_image(2, 5, 5, 0);
    p26_image *dist = NULL;
    mu_assert(img != NULL, "cannot allocate the image");
    ((uint8_t *)img->data)[2 * 5 + 2] = 1;
    mu_assert_status(P26_OK, p26_distance_map(img, P26_DISTANCE_CHAMFER, &dist));
    mu_assert_i64_eq(5, ((const int32_t *)dist->data)[2 * 5 + 2]);
    p26_image_free(dist);
    p26_image_free(img);

    static const p26_distance_kind kinds_3d[] = {P26_DISTANCE_SQUARED_EUCLIDEAN, P26_DISTANCE_D6,
                                                 P26_DISTANCE_D18, P26_DISTANCE_D26};
    for (size_t k = 0; k < sizeof kinds_3d / sizeof kinds_3d[0]; k++) {
        p26_image *volume = make_image(3, 3, 3, 3);
        mu_assert(volume != NULL, "cannot allocate the image");
        ((uint8_t *)volume->data)[1 * 9 + 1 * 3 + 1] = 255; /* any nonzero value */
        mu_assert_status(P26_OK, p26_distance_map(volume, kinds_3d[k], &dist));
        mu_assert_i64_eq(1, ((const int32_t *)dist->data)[1 * 9 + 1 * 3 + 1]);
        p26_image_free(dist);
        p26_image_free(volume);
    }
}

/* A full image: only the outside is background, so distances are those to the frame. */
MU_TEST(object_touching_border_counts_outside_as_background)
{
    enum { SIDE = 7 };
    p26_image *img = make_image(2, SIDE, SIDE, 0);
    p26_image *dist = NULL;
    mu_assert(img != NULL, "cannot allocate the image");
    memset(img->data, 1, SIDE * SIDE);
    mu_assert_status(P26_OK, p26_distance_map(img, P26_DISTANCE_D4, &dist));
    const int32_t *values = dist->data;
    mu_assert_i64_eq(1, values[0]);            /* corner */
    mu_assert_i64_eq(1, values[3]);            /* top edge */
    mu_assert_i64_eq(2, values[1 * SIDE + 1]); /* one pixel in */
    mu_assert_i64_eq(4, values[3 * SIDE + 3]); /* center */
    p26_image_free(dist);

    mu_assert_status(P26_OK, p26_distance_map(img, P26_DISTANCE_SQUARED_EUCLIDEAN, &dist));
    values = dist->data;
    mu_assert_i64_eq(1, values[0]);
    mu_assert_i64_eq(16, values[3 * SIDE + 3]); /* 4^2 */
    p26_image_free(dist);
    p26_image_free(img);

    /* a bar crossing the image: its ends touch the border and are not "stuck" to it */
    p26_image *bar = make_image(2, 3, 5, 0);
    mu_assert(bar != NULL, "cannot allocate the image");
    for (p26_index x = 0; x < 5; x++)
        ((uint8_t *)bar->data)[1 * 5 + x] = 1;
    mu_assert_status(P26_OK, p26_distance_map(bar, P26_DISTANCE_D4, &dist));
    for (p26_index x = 0; x < 5; x++)
        mu_assert_i64_eq(1, ((const int32_t *)dist->data)[1 * 5 + x]);
    p26_image_free(dist);
    p26_image_free(bar);
}

MU_TEST(rejects_bad_kind_for_dimension)
{
    p26_image *flat = make_image(2, 3, 3, 0);
    p26_image *volume = make_image(3, 3, 3, 3);
    p26_image *dist = NULL;
    mu_assert(flat != NULL && volume != NULL, "cannot allocate the images");
    static const p26_distance_kind only_3d[] = {P26_DISTANCE_D6, P26_DISTANCE_D18,
                                                P26_DISTANCE_D26};
    for (size_t k = 0; k < sizeof only_3d / sizeof only_3d[0]; k++) {
        mu_assert_status(P26_E_INVALID_ARG, p26_distance_map(flat, only_3d[k], &dist));
        mu_assert(dist == NULL, "*out must stay NULL on error");
    }
    static const p26_distance_kind only_2d[] = {P26_DISTANCE_CHAMFER, P26_DISTANCE_D4,
                                                P26_DISTANCE_D8};
    for (size_t k = 0; k < sizeof only_2d / sizeof only_2d[0]; k++) {
        mu_assert_status(P26_E_INVALID_ARG, p26_distance_map(volume, only_2d[k], &dist));
        mu_assert(dist == NULL, "*out must stay NULL on error");
    }
    mu_assert_status(P26_E_INVALID_ARG, p26_distance_map(flat, (p26_distance_kind)5, &dist));
    mu_assert_status(P26_E_INVALID_ARG, p26_distance_map(volume, (p26_distance_kind)-1, &dist));
    mu_assert_status(P26_E_INVALID_ARG, p26_distance_map(flat, P26_DISTANCE_D4, NULL));
    mu_assert_status(P26_E_INVALID_ARG, p26_distance_map(NULL, P26_DISTANCE_D4, &dist));
    p26_image_free(flat);
    p26_image_free(volume);
}

MU_TEST(rejects_non_u8_image)
{
    const p26_index shape[2] = {3, 3};
    p26_image *wide = NULL;
    p26_image *dist = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_I32, &wide));
    mu_assert_status(P26_E_TYPE, p26_distance_map(wide, P26_DISTANCE_D4, &dist));
    mu_assert(dist == NULL, "*out must stay NULL on error");
    p26_image_free(wide);
}

MU_TEST_SUITE(distance_suite)
{
    MU_RUN_TEST(squared_euclidean_matches_brute_force);
    MU_RUN_TEST(d4_d8_d6_d26_match_brute_force);
    MU_RUN_TEST(d18_matches_brute_force);
    MU_RUN_TEST(chamfer_matches_brute_force);
    MU_RUN_TEST(background_is_zero);
    MU_RUN_TEST(single_object_pixel_has_distance_one);
    MU_RUN_TEST(object_touching_border_counts_outside_as_background);
    MU_RUN_TEST(rejects_bad_kind_for_dimension);
    MU_RUN_TEST(rejects_non_u8_image);
}

int main(void)
{
    MU_RUN_SUITE(distance_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

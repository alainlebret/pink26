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
 * Tests of the parallel thinnings (include/pink26/parallel_skeleton.h):
 * critical kernels (MK2, NK2b, CK2 in 2D; MK3, AMK3, CK3a, ACK3a, SK3 in 3D)
 * and the classic 2D thinnings of Zhang-Wang and Guo-Hall.
 *
 * The topology of an image is checked by p26_topology_signature_of(), written
 * independently of the library (tests/include/p26_topology_signature.h).
 * Pseudo-random images use the seed 26. Sizes: 24 x 20 in 2D and 14 x 12 x 10
 * in 3D for the random images, a few hundred to a few thousand pixels for
 * the shapes, so that the whole file runs in about a second under ASan.
 */

#include <limits.h>
#include <string.h>
#include <pink26/parallel_skeleton.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"
#include "p26_topology_signature.h"

enum { SEED = 26 };

/* Sizes of the random images: rs x cs in 2D, rs x cs x ds in 3D. */
enum {
    ROW_SIZE_2D = 24,
    COLUMN_SIZE_2D = 20,
    ROW_SIZE_3D = 14,
    COLUMN_SIZE_3D = 12,
    DEPTH_3D = 10
};

/* Densities of the random images, in percent, and images per density. */
#define DENSITY_COUNT 2
static const uint32_t densities[DENSITY_COUNT] = {40, 60};
enum { IMAGES_PER_DENSITY = 3 };

/* Number of random images of symmetric_commutes_with_grid_symmetries. */
enum { SYMMETRY_IMAGES = 20 };

/* ------------------------------------------------------------------ */
/* The algorithms                                                      */
/* ------------------------------------------------------------------ */

typedef enum { FAMILY_CRITICAL_KERNEL, FAMILY_ZHANG_WANG, FAMILY_GUO_HALL } family;

typedef struct {
    const char *name; /* the Pink function */
    family family;
    int ndim;
    p26_parallel_shape shape; /* critical kernels only */
    int symmetric;            /* critical kernels only */
    int variant;              /* Guo-Hall only */
} algorithm;

/* Indices in algorithms[]; the critical kernels come first. */
enum {
    MK2,
    NK2B,
    CK2,
    MK3,
    AMK3,
    CK3A,
    ACK3A,
    SK3,
    ZHANG_WANG,
    GUO_HALL_1,
    GUO_HALL_2,
    GUO_HALL_3,
    ALGORITHM_COUNT,
    CRITICAL_KERNEL_COUNT = ZHANG_WANG
};

static const algorithm algorithms[ALGORITHM_COUNT] = {
    {"lskelMK2", FAMILY_CRITICAL_KERNEL, 2, P26_PARALLEL_ULTIMATE, 1, 0},
    {"lskelNK2b", FAMILY_CRITICAL_KERNEL, 2, P26_PARALLEL_ULTIMATE, 0, 0},
    {"lskelCK2", FAMILY_CRITICAL_KERNEL, 2, P26_PARALLEL_CURVILINEAR, 1, 0},
    {"lskelMK3", FAMILY_CRITICAL_KERNEL, 3, P26_PARALLEL_ULTIMATE, 1, 0},
    {"lskelAMK3", FAMILY_CRITICAL_KERNEL, 3, P26_PARALLEL_ULTIMATE, 0, 0},
    {"lskelCK3a", FAMILY_CRITICAL_KERNEL, 3, P26_PARALLEL_CURVILINEAR, 1, 0},
    {"lskelACK3a", FAMILY_CRITICAL_KERNEL, 3, P26_PARALLEL_CURVILINEAR, 0, 0},
    {"lskelSK3", FAMILY_CRITICAL_KERNEL, 3, P26_PARALLEL_SURFACE, 1, 0},
    {"lskelzhangwang", FAMILY_ZHANG_WANG, 2, P26_PARALLEL_ULTIMATE, 0, 0},
    {"lskelguohall 1", FAMILY_GUO_HALL, 2, P26_PARALLEL_ULTIMATE, 0, 1},
    {"lskelguohall 2", FAMILY_GUO_HALL, 2, P26_PARALLEL_ULTIMATE, 0, 2},
    {"lskelguohall 3", FAMILY_GUO_HALL, 2, P26_PARALLEL_ULTIMATE, 0, 3},
};

static int connectivity_of(int ndim)
{
    return ndim == 2 ? 8 : 26;
}

/* Runs algorithm a (inhibit: critical kernels only); *out is NULL on error. */
static p26_status run(int a, const p26_image *binary, int max_steps, const p26_image *inhibit,
                      p26_image **out)
{
    const algorithm *alg = &algorithms[a];
    switch (alg->family) {
    case FAMILY_ZHANG_WANG:
        return p26_zhang_wang_thinning(binary, max_steps, out);
    case FAMILY_GUO_HALL:
        return p26_guo_hall_thinning(binary, alg->variant, max_steps, out);
    default:
        return p26_parallel_skeleton(binary, connectivity_of(alg->ndim), alg->shape, alg->symmetric,
                                     max_steps, inhibit, out);
    }
}

/* Result of algorithm a until stability, without inhibit; NULL on error. */
static p26_image *thin(int a, const p26_image *binary)
{
    p26_image *out = NULL;
    (void)run(a, binary, -1, NULL, &out);
    return out;
}

/*
 * The isthmus-based algorithms remember, from step to step, the isthmuses
 * they found (Pink adds them to the inhibit image); a new call starts
 * without that memory.
 */
static int remembers_isthmuses(int a)
{
    return a == CK2 || a == CK3A || a == ACK3A || a == SK3;
}

/* ------------------------------------------------------------------ */
/* Helpers                                                             */
/* ------------------------------------------------------------------ */

/* A random image of the dimension (ROW_SIZE_* and COLUMN_SIZE_* above), or NULL. */
static p26_image *random_image(int ndim, uint32_t *state, uint32_t density_percent)
{
    p26_image *img = ndim == 2 ? p26_test_image_2d(ROW_SIZE_2D, COLUMN_SIZE_2D)
                               : p26_test_image_3d(ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D);
    if (img != NULL)
        p26_test_fill_random(img, state, density_percent);
    return img;
}

/* A zeroed U8 image of the shape of img, or NULL. */
static p26_image *same_shape(const p26_image *img)
{
    return img->ndim == 2 ? p26_test_image_2d(p26_rs(img), p26_cs(img))
                          : p26_test_image_3d(p26_rs(img), p26_cs(img), p26_ds(img));
}

/* 1 if both images have the same topology signature. */
static int same_topology(const p26_image *a, const p26_image *b, int connectivity)
{
    return p26_topology_signature_equal(p26_topology_signature_of(a, connectivity),
                                        p26_topology_signature_of(b, connectivity));
}

/* 1 if img has a full 2 x 2 block of object pixels (2D). */
static int has_full_block(const p26_image *img)
{
    const uint8_t *p = p26_test_pixels(img);
    for (p26_index y = 0; y + 1 < p26_cs(img); y++)
        for (p26_index x = 0; x + 1 < p26_rs(img); x++)
            if (p[p26_test_index(img, x, y, 0)] && p[p26_test_index(img, x + 1, y, 0)] &&
                p[p26_test_index(img, x, y + 1, 0)] && p[p26_test_index(img, x + 1, y + 1, 0)])
                return 1;
    return 0;
}

/* img placed at (margin, margin[, margin]) in a larger zeroed image, or NULL. */
static p26_image *pad(const p26_image *img, p26_index margin)
{
    const p26_index z_margin = img->ndim == 3 ? margin : 0;
    p26_image *padded = img->ndim == 2
                            ? p26_test_image_2d(p26_rs(img) + 2 * margin, p26_cs(img) + 2 * margin)
                            : p26_test_image_3d(p26_rs(img) + 2 * margin, p26_cs(img) + 2 * margin,
                                                p26_ds(img) + 2 * margin);
    if (padded == NULL)
        return NULL;
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++)
                p26_test_pixels(
                    padded)[p26_test_index(padded, x + margin, y + margin, z + z_margin)] =
                    p26_test_pixels(img)[p26_test_index(img, x, y, z)];
    return padded;
}

/* 1 if padded (from pad(img, margin)) holds img at the offset and nothing elsewhere. */
static int padded_equals(const p26_image *padded, const p26_image *img, p26_index margin)
{
    const p26_index z_margin = img->ndim == 3 ? margin : 0;
    p26_index inside = 0;
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++) {
                const uint8_t value = p26_test_pixels(
                    padded)[p26_test_index(padded, x + margin, y + margin, z + z_margin)];
                if (value != p26_test_pixels(img)[p26_test_index(img, x, y, z)])
                    return 0;
                inside += value != 0;
            }
    return inside == p26_count_object_points(padded);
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
    CHECK_NOT_STABLE,
    CHECK_SIMPLE_POINT_LEFT,
    CHECK_INHIBITED_POINT_REMOVED,
    CHECK_OUTSIDE_INHIBIT_USED,
    CHECK_NOT_COMMUTING
} check_result;

/* Result is 0/1, a subset of binary, and has its topology. */
static check_result check_basics(const p26_image *binary, int connectivity, const p26_image *result)
{
    if (!p26_test_is_zero_one(result))
        return CHECK_NOT_ZERO_ONE;
    if (!p26_is_subset(result, binary))
        return CHECK_NOT_SUBSET;
    if (!same_topology(result, binary, connectivity))
        return CHECK_TOPOLOGY_CHANGED;
    return CHECK_OK;
}

static check_result check_subset_topology(int a, const p26_image *binary, uint32_t *state)
{
    (void)state;
    p26_image *out = thin(a, binary);
    check_result result = CHECK_CALL_FAILED;
    if (out != NULL)
        result = check_basics(binary, connectivity_of(algorithms[a].ndim), out);
    p26_image_free(out);
    return result;
}

/*
 * A second thinning of the result changes nothing (ultimate thinnings).
 * The isthmus-based thinnings forget their isthmuses between calls: a
 * second call may remove more points (the isthmuses found in the first call
 * that have become simple), so for them only a smaller result with the same
 * topology is checked.
 */
static check_result check_stable(int a, const p26_image *binary, uint32_t *state)
{
    (void)state;
    p26_image *once = thin(a, binary);
    p26_image *twice = once != NULL ? thin(a, once) : NULL;
    check_result result = CHECK_CALL_FAILED;
    if (twice != NULL && remembers_isthmuses(a))
        result = check_basics(once, connectivity_of(algorithms[a].ndim), twice);
    else if (twice != NULL)
        result = p26_test_same_bytes(once, twice) ? CHECK_OK : CHECK_NOT_STABLE;
    p26_image_free(twice);
    p26_image_free(once);
    return result;
}

/* Asymmetric ultimate thinning: no simple point is left. */
static check_result check_no_simple_point(int a, const p26_image *binary, uint32_t *state)
{
    (void)state;
    p26_image *out = thin(a, binary);
    check_result result = CHECK_CALL_FAILED;
    if (out != NULL) {
        result = CHECK_OK;
        if (p26_test_simple_points_outside(out, connectivity_of(algorithms[a].ndim), NULL) != 0)
            result = CHECK_SIMPLE_POINT_LEFT;
    }
    p26_image_free(out);
    return result;
}

/* The object points of a random inhibit image (10 %) are all kept; topology kept. */
static check_result check_inhibited_kept(int a, const p26_image *binary, uint32_t *state)
{
    p26_image *inhibit = same_shape(binary);
    p26_image *out = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (inhibit != NULL) {
        p26_test_fill_random(inhibit, state, 10);
        if (run(a, binary, -1, inhibit, &out) == P26_OK)
            result = check_basics(binary, connectivity_of(algorithms[a].ndim), out);
    }
    for (p26_index i = 0; result == CHECK_OK && i < p26_test_pixel_count(binary); i++)
        if (p26_test_pixels(binary)[i] && p26_test_pixels(inhibit)[i] && !p26_test_pixels(out)[i])
            result = CHECK_INHIBITED_POINT_REMOVED;
    p26_image_free(out);
    p26_image_free(inhibit);
    return result;
}

/* A dense inhibit image (30 %, background included) acts as its object points only. */
static check_result check_outside_inhibit_ignored(int a, const p26_image *binary, uint32_t *state)
{
    p26_image *inhibit = same_shape(binary);
    p26_image *inside = same_shape(binary);
    p26_image *with_all = NULL, *with_inside = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (inhibit != NULL && inside != NULL) {
        p26_test_fill_random(inhibit, state, 30);
        for (p26_index i = 0; i < p26_test_pixel_count(binary); i++)
            p26_test_pixels(inside)[i] = p26_test_pixels(inhibit)[i] && p26_test_pixels(binary)[i];
        if (run(a, binary, -1, inhibit, &with_all) == P26_OK &&
            run(a, binary, -1, inside, &with_inside) == P26_OK)
            result =
                p26_test_same_bytes(with_all, with_inside) ? CHECK_OK : CHECK_OUTSIDE_INHIBIT_USED;
    }
    if (result == CHECK_OK)
        result = check_basics(binary, connectivity_of(algorithms[a].ndim), with_all);
    p26_image_free(with_inside);
    p26_image_free(with_all);
    p26_image_free(inside);
    p26_image_free(inhibit);
    return result;
}

/* thin(T(binary)) = T(thinned), where thinned = thin(binary) and T is the symmetry s. */
static check_result check_commutes_with(int a, const p26_image *binary, const p26_image *thinned,
                                        p26_test_symmetry s)
{
    p26_image *image_of_binary = p26_test_transform(binary, s);
    p26_image *thinned_image = image_of_binary != NULL ? thin(a, image_of_binary) : NULL;
    p26_image *image_of_thinned = p26_test_transform(thinned, s);
    check_result result = CHECK_CALL_FAILED;
    if (thinned_image != NULL && image_of_thinned != NULL)
        result =
            p26_test_same_bytes(thinned_image, image_of_thinned) ? CHECK_OK : CHECK_NOT_COMMUTING;
    p26_image_free(image_of_thinned);
    p26_image_free(thinned_image);
    p26_image_free(image_of_binary);
    return result;
}

/* Thinning commutes with the symmetry s. */
static check_result check_commutes(int a, const p26_image *binary, p26_test_symmetry s)
{
    p26_image *thinned = thin(a, binary);
    const check_result result =
        thinned != NULL ? check_commutes_with(a, binary, thinned, s) : CHECK_CALL_FAILED;
    p26_image_free(thinned);
    return result;
}

/* Runs check on the random images for each algorithm of [first, last]. */
static check_result check_random(check_result (*check)(int, const p26_image *, uint32_t *),
                                 int first, int last)
{
    uint32_t state = SEED;
    for (int a = first; a <= last; a++)
        for (int d = 0; d < DENSITY_COUNT; d++)
            for (int n = 0; n < IMAGES_PER_DENSITY; n++) {
                p26_image *binary = random_image(algorithms[a].ndim, &state, densities[d]);
                const check_result result =
                    binary != NULL ? check(a, binary, &state) : CHECK_CALL_FAILED;
                p26_image_free(binary);
                if (result != CHECK_OK) {
                    printf("(%s, density %u, image %d) ", algorithms[a].name,
                           (unsigned)densities[d], n);
                    return result;
                }
            }
    return CHECK_OK;
}

/* ------------------------------------------------------------------ */
/* Tests: topology on random images                                    */
/* ------------------------------------------------------------------ */

MU_TEST(result_is_subset_and_preserves_topology)
{
    mu_assert_i64_eq(CHECK_OK, check_random(check_subset_topology, 0, CRITICAL_KERNEL_COUNT - 1));
}

MU_TEST(is_stable)
{
    mu_assert_i64_eq(CHECK_OK, check_random(check_stable, 0, CRITICAL_KERNEL_COUNT - 1));
}

MU_TEST(asymmetric_ultimate_leaves_no_simple_point)
{
    mu_assert_i64_eq(CHECK_OK, check_random(check_no_simple_point, NK2B, NK2B));
    mu_assert_i64_eq(CHECK_OK, check_random(check_no_simple_point, AMK3, AMK3));
}

MU_TEST(inhibited_points_are_kept)
{
    mu_assert_i64_eq(CHECK_OK, check_random(check_inhibited_kept, 0, CRITICAL_KERNEL_COUNT - 1));
}

MU_TEST(inhibit_outside_the_object_is_ignored)
{
    mu_assert_i64_eq(CHECK_OK,
                     check_random(check_outside_inhibit_ignored, 0, CRITICAL_KERNEL_COUNT - 1));
}

/*
 * Vigilance point 1: a symmetric algorithm treats alike the configurations
 * that are images of each other by a grid symmetry, so thinning commutes
 * with the symmetry: thin(T(X)) = T(thin(X)). 2D here (MK2, CK2: Pink's
 * functions are exact); 3D in symmetric_3d_commutes_with_grid_symmetries.
 */
MU_TEST(symmetric_commutes_with_grid_symmetries)
{
    static const int symmetric_2d[2] = {MK2, CK2};
    static const p26_test_symmetry symmetries_2d[2] = {P26_TEST_ROTATE_90, P26_TEST_MIRROR_X};
    uint32_t state = SEED;
    for (int n = 0; n < SYMMETRY_IMAGES; n++) {
        p26_image *plane = random_image(2, &state, densities[n % DENSITY_COUNT]);
        mu_assert(plane != NULL, "allocation failed");
        for (int k = 0; k < 2; k++)
            for (int s = 0; s < 2; s++)
                mu_assert_i64_eq(CHECK_OK,
                                 check_commutes(symmetric_2d[k], plane, symmetries_2d[s]));
        p26_image_free(plane);
    }
}

/*
 * Side, density (percent) and number of the random images of the 3D symmetry
 * test. make test runs 10 images (a few seconds under ASan); make exhaustive
 * builds this file again with -DP26_SYMMETRY_IMAGES_3D=50, the count of the
 * plan.
 */
#ifndef P26_SYMMETRY_IMAGES_3D
#define P26_SYMMETRY_IMAGES_3D 10
#endif
enum {
    SYMMETRY_SIDE_3D = 10,
    SYMMETRY_DENSITY_3D = 50,
    SYMMETRY_IMAGES_3D = P26_SYMMETRY_IMAGES_3D
};

/*
 * MK3, CK3a and SK3 commute with the permutations x <-> y, y <-> z and the
 * three mirrors. Pink's functions did not (MK3 differed after x <-> y on 148
 * of 200 random images of 14 x 12 x 10, SK3 on 46): they marked the crucial points in place during
 * the scan, so the scan order chose between overlapping configurations.
 * pink26 makes the marks of a pass visible only to the next pass (see
 * src/legacy/lskelpar3d.c, "pink26: fix").
 */
MU_TEST(symmetric_3d_commutes_with_grid_symmetries)
{
    static const int symmetric_3d[3] = {MK3, CK3A, SK3};
    static const p26_test_symmetry symmetries_3d[5] = {P26_TEST_SWAP_XY, P26_TEST_SWAP_YZ,
                                                       P26_TEST_MIRROR_X, P26_TEST_MIRROR_Y,
                                                       P26_TEST_MIRROR_Z};
    uint32_t state = SEED;
    for (int n = 0; n < SYMMETRY_IMAGES_3D; n++) {
        p26_image *volume = p26_test_image_3d(SYMMETRY_SIDE_3D, SYMMETRY_SIDE_3D, SYMMETRY_SIDE_3D);
        mu_assert(volume != NULL, "allocation failed");
        p26_test_fill_random(volume, &state, SYMMETRY_DENSITY_3D);
        for (int k = 0; k < 3; k++) {
            p26_image *thinned = thin(symmetric_3d[k], volume);
            mu_assert(thinned != NULL, "thinning failed");
            for (int s = 0; s < 5; s++) {
                const check_result result =
                    check_commutes_with(symmetric_3d[k], volume, thinned, symmetries_3d[s]);
                if (result != CHECK_OK)
                    printf("(%s, symmetry %d, image %d) ", algorithms[symmetric_3d[k]].name,
                           (int)symmetries_3d[s], n);
                mu_assert_i64_eq(CHECK_OK, result);
            }
            p26_image_free(thinned);
        }
        p26_image_free(volume);
    }
}

/* A 3 x 3 x 3 image whose object is the count points of xyz (x, y, z triples); NULL on failure. */
static p26_image *voxels(const p26_index (*xyz)[3], int count)
{
    p26_image *img = p26_test_image_3d(3, 3, 3);
    for (int k = 0; img != NULL && k < count; k++)
        p26_test_pixels(img)[p26_test_index(img, xyz[k][0], xyz[k][1], xyz[k][2])] = 1;
    return img;
}

/* The 3D algorithms. */
static const int algorithms_3d[5] = {MK3, AMK3, CK3A, ACK3A, SK3};

/* Every 3D algorithm, until stability, keeps the topology of x; first failing algorithm or -1. */
static int first_3d_changing_topology(const p26_image *x, int max_steps)
{
    for (int k = 0; k < 5; k++) {
        p26_image *out = NULL;
        const p26_status status = run(algorithms_3d[k], x, max_steps, NULL, &out);
        const int kept = status == P26_OK && check_basics(x, 26, out) == CHECK_OK;
        p26_image_free(out);
        if (!kept)
            return algorithms_3d[k];
    }
    return -1;
}

/*
 * Three voxels pairwise adjacent by an edge, whose intersection is one
 * vertex: their vertex is an essential face of the object, so they form a
 * 0-clique, critical by [BC14] ("a 0-clique which is essential is
 * necessarily critical"), and one of them must stay. Pink's 0-clique mask
 * looked only for two antipodal voxels of the 2 x 2 x 2 block, and the five
 * Pink functions erased the triangle.
 */
MU_TEST(triangle_is_kept)
{
    static const p26_index triangle[3][3] = {{1, 1, 0}, {2, 2, 0}, {1, 2, 1}};
    p26_image *x = voxels(triangle, 3);
    mu_assert(x != NULL, "allocation failed");
    mu_assert_i64_eq(-1, first_3d_changing_topology(x, -1));
    mu_assert_i64_eq(-1, first_3d_changing_topology(x, 1));
    p26_image_free(x);
}

/*
 * Two voxels sharing only a vertex (a 0-clique, [BC14] mask K0): one must
 * stay, in the 8 orientations. Pink looked for the pair only in the block
 * whose largest corner is the scanned voxel, and MK3, CK3a and SK3 erased
 * the pair in 6 orientations.
 */
MU_TEST(vertex_pairs_are_kept_in_all_8_orientations)
{
    for (int dz = 0; dz < 2; dz++)
        for (int dy = 0; dy < 2; dy++)
            for (int dx = 0; dx < 2; dx++) {
                const p26_index pair[2][3] = {{dx, dy, dz}, {1 - dx, 1 - dy, 1 - dz}};
                p26_image *x = voxels(pair, 2);
                mu_assert(x != NULL, "allocation failed");
                if (first_3d_changing_topology(x, -1) != -1)
                    printf("(pair from (%d, %d, %d)) ", dx, dy, dz);
                mu_assert_i64_eq(-1, first_3d_changing_topology(x, -1));
                p26_image_free(x);
            }
}

/* The four diagonals of a 10^3 cube, 10 voxels each: every 3D algorithm keeps one component. */
MU_TEST(diagonal_lines_are_kept)
{
    enum { LENGTH = 10 };
    for (int diagonal = 0; diagonal < 4; diagonal++) {
        p26_image *line = p26_test_image_3d(LENGTH, LENGTH, LENGTH);
        mu_assert(line != NULL, "allocation failed");
        for (p26_index i = 0; i < LENGTH; i++) {
            const p26_index j = LENGTH - 1 - i;
            const p26_index x = diagonal == 1 ? j : i;
            const p26_index y = diagonal == 2 ? j : i;
            const p26_index z = diagonal == 3 ? j : i;
            p26_test_pixels(line)[p26_test_index(line, x, y, z)] = 1;
        }
        if (first_3d_changing_topology(line, -1) != -1)
            printf("(diagonal %d) ", diagonal);
        mu_assert_i64_eq(-1, first_3d_changing_topology(line, -1));
        p26_image_free(line);
    }
}

/*
 * Exhaustive on one 2 x 2 x 2 block (2^8 objects), every 3D algorithm: one
 * step and the result until stability have the topology of the object
 * (components of the object in 26-connectivity, of the background in 6,
 * Euler characteristic). Random 3 x 3 x 3 windows: tests/exhaustive
 * (make exhaustive).
 */
MU_TEST(one_step_preserves_topology_on_2x2x2_blocks)
{
    p26_image *block = p26_test_image_3d(2, 2, 2);
    mu_assert(block != NULL, "allocation failed");
    for (int configuration = 0; configuration < 256; configuration++) {
        for (int k = 0; k < 8; k++)
            p26_test_pixels(block)[k] = (uint8_t)((configuration >> k) & 1);
        const int one_step = first_3d_changing_topology(block, 1);
        const int until_stable = first_3d_changing_topology(block, -1);
        if (one_step != -1 || until_stable != -1)
            printf("(configuration %d: %d %d) ", configuration, one_step, until_stable);
        mu_assert_i64_eq(-1, one_step);
        mu_assert_i64_eq(-1, until_stable);
    }
    p26_image_free(block);
}

/* ------------------------------------------------------------------ */
/* Tests: shapes                                                       */
/* ------------------------------------------------------------------ */

MU_TEST(ultimate_asymmetric_of_disk_is_one_point)
{
    p26_image *disk = p26_test_image_2d(15, 15);
    mu_assert(disk != NULL, "allocation failed");
    p26_test_shape_shell(disk, 7, 7, 0, -1, 25); /* radius 5 */
    p26_image *out = thin(NK2B, disk);
    mu_assert(out != NULL, "lskelNK2b failed");
    mu_assert_i64_eq(1, p26_count_object_points(out));
    mu_assert(p26_is_subset(out, disk), "the result must lie in the disk");
    p26_image_free(out);
    p26_image_free(disk);
}

MU_TEST(ultimate_asymmetric_of_ball_is_one_voxel)
{
    p26_image *ball = p26_test_image_3d(13, 13, 13);
    mu_assert(ball != NULL, "allocation failed");
    p26_test_shape_shell(ball, 6, 6, 6, -1, 16); /* radius 4 */
    p26_image *out = thin(AMK3, ball);
    mu_assert(out != NULL, "lskelAMK3 failed");
    mu_assert_i64_eq(1, p26_count_object_points(out));
    mu_assert(p26_is_subset(out, ball), "the result must lie in the ball");
    p26_image_free(out);
    p26_image_free(ball);
}

/* 1 if img is its own image by the symmetry s. */
static int is_invariant(const p26_image *img, p26_test_symmetry s)
{
    p26_image *image = p26_test_transform(img, s);
    const int invariant = image != NULL && p26_test_same_bytes(image, img);
    p26_image_free(image);
    return invariant;
}

/*
 * Vigilance point 2: an object of even size has no middle pixel. The
 * symmetric MK2 keeps a small core with the symmetries of the object; the
 * asymmetric NK2b keeps one pixel.
 */
MU_TEST(ultimate_symmetric_keeps_symmetric_core)
{
    /* bar of 6 x 2 pixels centered in a 10 x 6 image (center (4.5, 2.5)) */
    p26_image *bar = p26_test_image_2d(10, 6);
    mu_assert(bar != NULL, "allocation failed");
    p26_test_shape_box(bar, 2, 7, 2, 3, 0, 0);
    p26_image *core = thin(MK2, bar);
    p26_image *point = thin(NK2B, bar);
    mu_assert(core != NULL && point != NULL, "thinning failed");
    const p26_index kept = p26_count_object_points(core);
    mu_assert(kept >= 2 && kept <= 4, "the bar keeps a core of 2 to 4 pixels");
    mu_assert(is_invariant(core, P26_TEST_MIRROR_X), "the core is symmetric like the bar");
    p26_image *flipped = p26_test_transform(core, P26_TEST_ROTATE_90);
    p26_image *flipped_twice =
        flipped != NULL ? p26_test_transform(flipped, P26_TEST_ROTATE_90) : NULL;
    mu_assert(flipped_twice != NULL && p26_test_same_bytes(flipped_twice, core),
              "the core is invariant by a half turn, like the bar");
    mu_assert_i64_eq(1, p26_count_object_points(point));
    p26_image_free(flipped_twice);
    p26_image_free(flipped);
    p26_image_free(point);
    p26_image_free(core);
    p26_image_free(bar);

    /* disk of diameter 10 (center between pixels) in a 14 x 14 image */
    p26_image *disk = p26_test_image_2d(14, 14);
    mu_assert(disk != NULL, "allocation failed");
    p26_test_shape_ball(disk, 6.5, 6.5, 0.0, 5.0);
    core = thin(MK2, disk);
    mu_assert(core != NULL, "lskelMK2 failed");
    mu_assert_i64_eq(1, p26_topology_signature_of(core, 8).object_components);
    mu_assert(p26_count_object_points(core) <= 4, "the disk keeps at most 4 pixels");
    mu_assert(is_invariant(core, P26_TEST_ROTATE_90) && is_invariant(core, P26_TEST_MIRROR_X),
              "the core has the symmetries of the disk");
    p26_image_free(core);
    p26_image_free(disk);
}

MU_TEST(annulus_keeps_its_hole)
{
    p26_image *annulus = p26_test_image_2d(17, 17);
    mu_assert(annulus != NULL, "allocation failed");
    p26_test_shape_shell(annulus, 8, 8, 0, 9, 49); /* radii 3 (excluded) to 7 */
    for (int a = MK2; a <= CK2; a++) {
        p26_image *out = thin(a, annulus);
        mu_assert(out != NULL, "thinning failed");
        const p26_topology_signature signature = p26_topology_signature_of(out, 8);
        mu_assert_i64_eq(1, signature.object_components);
        mu_assert_i64_eq(2, signature.background_components); /* the hole is kept */
        mu_assert(p26_is_subset(out, annulus), "the result must lie in the annulus");
        mu_assert(p26_count_object_points(out) < p26_count_object_points(annulus),
                  "the annulus must be thinned");
        p26_image_free(out);
    }
    p26_image_free(annulus);
}

MU_TEST(torus_keeps_its_tunnel)
{
    p26_image *torus = p26_test_image_3d(17, 17, 9);
    mu_assert(torus != NULL, "allocation failed");
    p26_test_shape_torus(torus, 8.0, 8.0, 4.0, 5.0, 2.5);
    for (int a = MK3; a <= SK3; a++) {
        p26_image *out = thin(a, torus);
        mu_assert(out != NULL, "thinning failed");
        const p26_topology_signature signature = p26_topology_signature_of(out, 26);
        mu_assert_i64_eq(1, signature.object_components);
        mu_assert_i64_eq(1, signature.background_components);
        mu_assert_i64_eq(0, signature.euler); /* 1 component - 1 tunnel + 0 cavity */
        mu_assert(p26_is_subset(out, torus), "the result must lie in the torus");
        mu_assert(p26_count_object_points(out) < p26_count_object_points(torus),
                  "the torus must be thinned");
        p26_image_free(out);
    }
    p26_image_free(torus);
}

/* Cross of arms LOW..HIGH and width BAR_LOW..BAR_HIGH in a SIDE^2 or SIDE^3 image. */
enum { SIDE = 21, LOW = 2, HIGH = 18, BAR_LOW = 9, BAR_HIGH = 11, REACH = 2 };

/*
 * The symmetric CK2 keeps the four arms of a thick 2D cross as thin curves;
 * CK3a and ACK3a keep the six arms of a 3D cross. Each arm keeps its end
 * within REACH pixels of its tip.
 */
MU_TEST(curvilinear_keeps_the_arms_of_a_cross)
{
    /* every voxel on the three center lines: an upper bound for a thin 3D result */
    enum { CENTER_LINES = 3 * (HIGH - LOW + 1) - 2 };
    p26_image *cross = p26_test_image_2d(SIDE, SIDE);
    mu_assert(cross != NULL, "allocation failed");
    p26_test_shape_cross(cross, LOW, HIGH, BAR_LOW, BAR_HIGH);
    p26_image *curve = thin(CK2, cross);
    mu_assert(curve != NULL, "lskelCK2 failed");
    mu_assert_i64_eq(CHECK_OK, check_basics(cross, 8, curve));
    mu_assert_i64_eq(4, p26_test_count_end_points(curve));
    mu_assert(p26_test_has_point_in(curve, LOW, LOW + REACH, BAR_LOW, BAR_HIGH, 0, 0),
              "left arm end kept");
    mu_assert(p26_test_has_point_in(curve, HIGH - REACH, HIGH, BAR_LOW, BAR_HIGH, 0, 0),
              "right arm end kept");
    mu_assert(p26_test_has_point_in(curve, BAR_LOW, BAR_HIGH, LOW, LOW + REACH, 0, 0),
              "top arm end kept");
    mu_assert(p26_test_has_point_in(curve, BAR_LOW, BAR_HIGH, HIGH - REACH, HIGH, 0, 0),
              "bottom arm end kept");
    mu_assert(!has_full_block(curve), "the curvilinear result must be thin");
    p26_image_free(curve);
    p26_image_free(cross);

    static const int curvilinear_3d[2] = {CK3A, ACK3A};
    cross = p26_test_image_3d(SIDE, SIDE, SIDE);
    mu_assert(cross != NULL, "allocation failed");
    p26_test_shape_cross(cross, LOW, HIGH, BAR_LOW, BAR_HIGH);
    for (int k = 0; k < 2; k++) {
        curve = thin(curvilinear_3d[k], cross);
        mu_assert(curve != NULL, "thinning failed");
        mu_assert_i64_eq(CHECK_OK, check_basics(cross, 26, curve));
        mu_assert_i64_eq(6, p26_test_count_end_points(curve));
        mu_assert(p26_count_object_points(curve) <= CENTER_LINES,
                  "the curvilinear result must be thin");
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
    }
    p26_image_free(cross);
}

/*
 * A plate 3 voxels thick (z = 2..4) and 17 x 17 wide: SK3 keeps a surface
 * at most 2 voxels thick along z that still covers the middle of the
 * plate, one component, no cavity.
 */
MU_TEST(surface_skeleton_of_a_plate_is_thin)
{
    enum { PLATE_LOW = 2, PLATE_HIGH = 18, MIDDLE_LOW = 6, MIDDLE_HIGH = 14 };
    p26_image *plate = p26_test_image_3d(21, 21, 7);
    mu_assert(plate != NULL, "allocation failed");
    p26_test_shape_box(plate, PLATE_LOW, PLATE_HIGH, PLATE_LOW, PLATE_HIGH, 2, 4);
    p26_image *surface = thin(SK3, plate);
    mu_assert(surface != NULL, "lskelSK3 failed");
    mu_assert_i64_eq(CHECK_OK, check_basics(plate, 26, surface));
    const p26_topology_signature signature = p26_topology_signature_of(surface, 26);
    mu_assert_i64_eq(1, signature.object_components);
    mu_assert_i64_eq(1, signature.background_components); /* no cavity */
    for (p26_index y = 0; y < 21; y++)
        for (p26_index x = 0; x < 21; x++) {
            int thickness = 0;
            for (p26_index z = 0; z < 7; z++)
                thickness += p26_test_pixels(surface)[p26_test_index(surface, x, y, z)];
            mu_assert(thickness <= 2, "the surface is at most 2 voxels thick");
            if (x >= MIDDLE_LOW && x <= MIDDLE_HIGH && y >= MIDDLE_LOW && y <= MIDDLE_HIGH)
                mu_assert(thickness >= 1, "the surface covers the middle of the plate");
        }
    p26_image_free(surface);
    p26_image_free(plate);
}

/* ------------------------------------------------------------------ */
/* Tests: steps, inhibit, border                                       */
/* ------------------------------------------------------------------ */

/* Largest number of steps checked one by one by max_steps_semantics. */
enum { STEPS_CHECKED = 6 };

/*
 * Vigilance point 3: max_steps < 0 runs until stability, 0 returns the
 * image unchanged (as 0/1), k > 0 runs k steps; the result after k + 1
 * steps lies in the result after k steps; k steps then until stability
 * gives the result of until stability.
 */
MU_TEST(max_steps_semantics)
{
    for (int a = 0; a < ALGORITHM_COUNT; a++) {
        uint32_t state = SEED;
        p26_image *binary = random_image(algorithms[a].ndim, &state, 60);
        mu_assert(binary != NULL, "allocation failed");
        for (p26_index i = 0; i < p26_test_pixel_count(binary); i++)
            p26_test_pixels(binary)[i] *= 255; /* nonzero values other than 1 */
        p26_image *unchanged = NULL, *limit = NULL, *other_negative = NULL, *lowest = NULL;
        mu_assert_status(P26_OK, run(a, binary, 0, NULL, &unchanged));
        for (p26_index i = 0; i < p26_test_pixel_count(binary); i++)
            mu_assert_i64_eq(p26_test_pixels(binary)[i] != 0, p26_test_pixels(unchanged)[i]);
        mu_assert_status(P26_OK, run(a, binary, -1, NULL, &limit));
        mu_assert_status(P26_OK, run(a, binary, -7, NULL, &other_negative));
        mu_assert_status(P26_OK, run(a, binary, INT_MIN, NULL, &lowest));
        mu_assert(p26_test_same_bytes(limit, other_negative) && p26_test_same_bytes(limit, lowest),
                  "every negative max_steps runs until stability");
        p26_image *previous = unchanged;
        for (int k = 1; k <= STEPS_CHECKED; k++) {
            p26_image *current = NULL, *continued = NULL;
            mu_assert_status(P26_OK, run(a, binary, k, NULL, &current));
            mu_assert(p26_is_subset(current, previous), "k + 1 steps lie in k steps");
            mu_assert(p26_is_subset(limit, current), "the limit lies in every step");
            mu_assert_status(P26_OK, run(a, current, -1, NULL, &continued));
            if (!remembers_isthmuses(a) && !p26_test_same_bytes(continued, limit))
                printf("(%s, k = %d) ", algorithms[a].name, k);
            if (!remembers_isthmuses(a))
                mu_assert(p26_test_same_bytes(continued, limit),
                          "k steps then until stability = until stability");
            p26_image_free(continued);
            if (previous != unchanged)
                p26_image_free(previous);
            previous = current;
        }
        if (previous != unchanged)
            p26_image_free(previous);
        p26_image_free(lowest);
        p26_image_free(other_negative);
        p26_image_free(limit);
        p26_image_free(unchanged);
        p26_image_free(binary);
    }
}

/*
 * Vigilance point 4: an object that touches the side of the image is thinned
 * as if the outside were background: the result is the same as for the
 * object placed inside a larger background. In particular Zhang-Wang and
 * Guo-Hall, which abort when an object pixel lies within 2 pixels of the
 * side of Pink's image, work.
 */
MU_TEST(object_touching_border)
{
    enum { MARGIN = 3 };
    p26_image *bar = p26_test_image_2d(15, 9);
    p26_image *rod = p26_test_image_3d(9, 5, 5);
    mu_assert(bar != NULL && rod != NULL, "allocation failed");
    p26_test_shape_box(bar, 0, 14, 3, 5, 0, 0); /* crosses the image from x = 0 to x = rs - 1 */
    p26_test_shape_box(bar, 6, 8, 0, 8, 0, 0);  /* and from y = 0 to y = cs - 1 */
    p26_test_shape_box(rod, 0, 8, 1, 3, 1, 3);
    p26_image *padded_bar = pad(bar, MARGIN);
    p26_image *padded_rod = pad(rod, MARGIN);
    mu_assert(padded_bar != NULL && padded_rod != NULL, "allocation failed");
    for (int a = 0; a < ALGORITHM_COUNT; a++) {
        const p26_image *object = algorithms[a].ndim == 2 ? bar : rod;
        const p26_image *padded_object = algorithms[a].ndim == 2 ? padded_bar : padded_rod;
        p26_image *out = NULL, *padded_out = NULL;
        mu_assert_status(P26_OK, run(a, object, -1, NULL, &out));
        mu_assert_status(P26_OK, run(a, padded_object, -1, NULL, &padded_out));
        mu_assert(p26_is_subset(out, object), "the result must lie in the object");
        if (!padded_equals(padded_out, out, MARGIN))
            printf("(%s) ", algorithms[a].name);
        mu_assert(padded_equals(padded_out, out, MARGIN),
                  "the side of the image must act as background");
        p26_image_free(padded_out);
        p26_image_free(out);
    }
    p26_image_free(padded_rod);
    p26_image_free(padded_bar);
    p26_image_free(rod);
    p26_image_free(bar);
}

/* ------------------------------------------------------------------ */
/* Tests: classic thinnings                                            */
/* ------------------------------------------------------------------ */

/*
 * On a thick bar and a thick cross, Zhang-Wang and the three Guo-Hall
 * variants give a thin result (no full 2 x 2 block) in one 8-connected
 * piece, inside the object.
 */
MU_TEST(zhang_wang_and_guo_hall_are_thin)
{
    p26_image *bar = p26_test_image_2d(19, 9);
    p26_image *cross = p26_test_image_2d(SIDE, SIDE);
    mu_assert(bar != NULL && cross != NULL, "allocation failed");
    p26_test_shape_box(bar, 2, 16, 2, 6, 0, 0); /* 15 x 5 */
    p26_test_shape_cross(cross, LOW, HIGH, BAR_LOW, BAR_HIGH);
    const p26_image *shapes[2] = {bar, cross};
    for (int a = ZHANG_WANG; a <= GUO_HALL_3; a++)
        for (int s = 0; s < 2; s++) {
            p26_image *out = thin(a, shapes[s]);
            mu_assert(out != NULL, "thinning failed");
            if (has_full_block(out) || p26_topology_signature_of(out, 8).object_components != 1)
                printf("(%s, shape %d) ", algorithms[a].name, s);
            mu_assert(p26_test_is_zero_one(out), "the result must be 0/1");
            mu_assert(p26_is_subset(out, shapes[s]), "the result must lie in the object");
            mu_assert(!has_full_block(out), "the result must be thin");
            mu_assert_i64_eq(1, p26_topology_signature_of(out, 8).object_components);
            mu_assert(p26_count_object_points(out) < p26_count_object_points(shapes[s]),
                      "the object must be thinned");
            p26_image_free(out);
        }
    p26_image_free(cross);
    p26_image_free(bar);
}

MU_TEST(guo_hall_rejects_bad_variant)
{
    static const int bad_variants[3] = {0, 4, -1};
    p26_image *bar = p26_test_image_2d(9, 7);
    mu_assert(bar != NULL, "allocation failed");
    p26_test_shape_box(bar, 1, 7, 2, 4, 0, 0);
    for (int v = 0; v < 3; v++) {
        p26_image *out = NULL;
        mu_assert_status(P26_E_INVALID_ARG, p26_guo_hall_thinning(bar, bad_variants[v], -1, &out));
        mu_assert(out == NULL, "*out must stay NULL on error");
        mu_assert(strstr(p26_last_error(), "variant") != NULL, "the message must name the variant");
    }
    p26_image_free(bar);
}

/* ------------------------------------------------------------------ */
/* Tests: arguments                                                    */
/* ------------------------------------------------------------------ */

/* p26_parallel_skeleton() with the given arguments must fail with expected, *out NULL. */
static int fails_with(p26_status expected, const p26_image *binary, int connectivity,
                      p26_parallel_shape shape, int symmetric, const p26_image *inhibit)
{
    p26_image *out = NULL;
    const p26_status status =
        p26_parallel_skeleton(binary, connectivity, shape, symmetric, -1, inhibit, &out);
    if (status != expected || out != NULL) {
        printf("(connectivity %d, shape %d, symmetric %d: got %s) ", connectivity, (int)shape,
               symmetric, p26_status_name(status));
        p26_image_free(out);
        return 0;
    }
    return 1;
}

MU_TEST(rejects_bad_arguments)
{
    p26_image *plane = p26_test_image_2d(6, 5);
    p26_image *volume = p26_test_image_3d(6, 5, 4);
    p26_image *floats = p26_test_image(2, 5, 6, 0, P26_F32);
    p26_image *inhibit_i32 = p26_test_image(2, 5, 6, 0, P26_I32);
    p26_image *inhibit_shape = p26_test_image_2d(5, 6);
    mu_assert(plane && volume && floats && inhibit_i32 && inhibit_shape, "allocation failed");
    const p26_parallel_shape ult = P26_PARALLEL_ULTIMATE, curv = P26_PARALLEL_CURVILINEAR,
                             surf = P26_PARALLEL_SURFACE;

    /* connectivity: 8 / 26 only; 4 / 6 unsupported, with the documented message */
    mu_assert(fails_with(P26_E_UNSUPPORTED, plane, 4, ult, 1, NULL), "4 is unsupported");
    mu_assert(strstr(p26_last_error(), "8-connected (2D) or 26-connected (3D)") != NULL,
              "the message must name the supported connectivities");
    mu_assert(fails_with(P26_E_UNSUPPORTED, volume, 6, ult, 1, NULL), "6 is unsupported");
    static const int invalid[5] = {5, 18, 0, -8, 26};
    for (int c = 0; c < 5; c++)
        mu_assert(fails_with(P26_E_INVALID_ARG, plane, invalid[c], ult, 1, NULL),
                  "invalid 2D connectivity");
    mu_assert(fails_with(P26_E_INVALID_ARG, volume, 18, ult, 1, NULL), "18 is invalid");
    mu_assert(fails_with(P26_E_INVALID_ARG, volume, 8, ult, 1, NULL), "8 is invalid in 3D");
    mu_assert(fails_with(P26_E_INVALID_ARG, plane, 6, ult, 1, NULL), "6 is invalid in 2D");

    /* shape and symmetric */
    mu_assert(fails_with(P26_E_INVALID_ARG, plane, 8, (p26_parallel_shape)3, 1, NULL),
              "unknown shape");
    mu_assert(fails_with(P26_E_INVALID_ARG, volume, 26, (p26_parallel_shape)-1, 0, NULL),
              "unknown shape");
    mu_assert(fails_with(P26_E_INVALID_ARG, plane, 8, surf, 1, NULL), "no surface in 2D");
    mu_assert(fails_with(P26_E_INVALID_ARG, plane, 8, surf, 0, NULL), "no surface in 2D");
    mu_assert(fails_with(P26_E_UNSUPPORTED, plane, 8, curv, 0, NULL), "no ACK2 in Pink");
    mu_assert(fails_with(P26_E_UNSUPPORTED, volume, 26, surf, 0, NULL), "no ASK3 in Pink");
    mu_assert(fails_with(P26_E_INVALID_ARG, plane, 8, ult, 2, NULL), "symmetric is 0 or 1");
    mu_assert(fails_with(P26_E_INVALID_ARG, volume, 26, ult, -1, NULL), "symmetric is 0 or 1");

    /* images */
    mu_assert(fails_with(P26_E_TYPE, floats, 8, ult, 1, NULL), "binary must be U8");
    mu_assert(fails_with(P26_E_TYPE, plane, 8, ult, 1, inhibit_i32), "inhibit must be U8");
    mu_assert(fails_with(P26_E_INVALID_ARG, plane, 8, ult, 1, inhibit_shape), "inhibit shape");
    mu_assert(fails_with(P26_E_INVALID_ARG, volume, 26, ult, 1, plane), "inhibit dimension");
    mu_assert(fails_with(P26_E_INVALID_ARG, NULL, 8, ult, 1, NULL), "binary must not be NULL");
    mu_assert_status(P26_E_INVALID_ARG, p26_parallel_skeleton(plane, 8, ult, 1, -1, NULL, NULL));

    /* the classic thinnings: 2D U8 only, out not NULL */
    for (int a = ZHANG_WANG; a <= GUO_HALL_3; a++) {
        p26_image *out = NULL;
        mu_assert_status(P26_E_INVALID_ARG, run(a, volume, -1, NULL, &out));
        mu_assert(out == NULL, "*out must stay NULL on error");
        mu_assert_status(P26_E_TYPE, run(a, floats, -1, NULL, &out));
        mu_assert_status(P26_E_INVALID_ARG, run(a, NULL, -1, NULL, &out));
        mu_assert(out == NULL, "*out must stay NULL on error");
    }
    mu_assert_status(P26_E_INVALID_ARG, p26_zhang_wang_thinning(plane, -1, NULL));
    mu_assert_status(P26_E_INVALID_ARG, p26_guo_hall_thinning(plane, 1, -1, NULL));

    p26_image_free(inhibit_shape);
    p26_image_free(inhibit_i32);
    p26_image_free(floats);
    p26_image_free(volume);
    p26_image_free(plane);
}

/*
 * Pink's 2D thinnings count the pixels in int32: a 2D image whose framed
 * copy has more than INT32_MAX pixels is refused before any pixel is read
 * (the descriptor below wraps one byte).
 */
MU_TEST(rejects_2d_images_too_large_for_pink)
{
    static uint8_t one_byte;
    const p26_index shape[2] = {2, (p26_index)1 << 30};
    p26_image *huge = NULL;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape, P26_U8, &one_byte, &huge));
    for (int a = 0; a < ALGORITHM_COUNT; a++) {
        if (algorithms[a].ndim != 2)
            continue;
        p26_image *out = NULL;
        mu_assert_status(P26_E_OVERFLOW, run(a, huge, -1, NULL, &out));
        mu_assert(out == NULL, "*out must stay NULL on error");
    }
    p26_image_free(huge);
}

/* Empty image: empty result. Full image: a nonempty result in one piece, with no hole. */
MU_TEST(empty_and_full_images)
{
    for (int a = 0; a < ALGORITHM_COUNT; a++) {
        const int ndim = algorithms[a].ndim;
        p26_image *img = ndim == 2 ? p26_test_image_2d(7, 6) : p26_test_image_3d(5, 4, 6);
        p26_image *out = NULL;
        mu_assert(img != NULL, "allocation failed");
        mu_assert_status(P26_OK, run(a, img, -1, NULL, &out));
        mu_assert_i64_eq(0, p26_count_object_points(out));
        p26_image_free(out);
        out = NULL;
        memset(img->data, 1, (size_t)p26_test_pixel_count(img));
        mu_assert_status(P26_OK, run(a, img, -1, NULL, &out));
        const p26_topology_signature signature =
            p26_topology_signature_of(out, connectivity_of(ndim));
        mu_assert(p26_count_object_points(out) > 0, "a full image keeps a point");
        mu_assert_i64_eq(1, signature.object_components);
        mu_assert_i64_eq(1, signature.background_components); /* no hole, no cavity */
        p26_image_free(out);
        p26_image_free(img);
    }
}

MU_TEST_SUITE(parallel_skeleton_suite)
{
    MU_RUN_TEST(result_is_subset_and_preserves_topology);
    MU_RUN_TEST(is_stable);
    MU_RUN_TEST(asymmetric_ultimate_leaves_no_simple_point);
    MU_RUN_TEST(inhibited_points_are_kept);
    MU_RUN_TEST(inhibit_outside_the_object_is_ignored);
    MU_RUN_TEST(symmetric_commutes_with_grid_symmetries);
    MU_RUN_TEST(symmetric_3d_commutes_with_grid_symmetries);
    MU_RUN_TEST(triangle_is_kept);
    MU_RUN_TEST(vertex_pairs_are_kept_in_all_8_orientations);
    MU_RUN_TEST(diagonal_lines_are_kept);
    MU_RUN_TEST(one_step_preserves_topology_on_2x2x2_blocks);
    MU_RUN_TEST(ultimate_asymmetric_of_disk_is_one_point);
    MU_RUN_TEST(ultimate_asymmetric_of_ball_is_one_voxel);
    MU_RUN_TEST(ultimate_symmetric_keeps_symmetric_core);
    MU_RUN_TEST(annulus_keeps_its_hole);
    MU_RUN_TEST(torus_keeps_its_tunnel);
    MU_RUN_TEST(curvilinear_keeps_the_arms_of_a_cross);
    MU_RUN_TEST(surface_skeleton_of_a_plate_is_thin);
    MU_RUN_TEST(max_steps_semantics);
    MU_RUN_TEST(object_touching_border);
    MU_RUN_TEST(zhang_wang_and_guo_hall_are_thin);
    MU_RUN_TEST(guo_hall_rejects_bad_variant);
    MU_RUN_TEST(rejects_bad_arguments);
    MU_RUN_TEST(rejects_2d_images_too_large_for_pink);
    MU_RUN_TEST(empty_and_full_images);
}

int main(void)
{
    MU_RUN_SUITE(parallel_skeleton_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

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
 * Differential tests of the skeletons: p26_ultimate_skeleton and
 * p26_curvilinear_skeleton against the original Pink (vendored, frozen copy
 * in tests/oracle/pink_ref), on pseudo-random binary images whose frame is
 * background, compared pixel for pixel.
 *
 * Priority (src/legacy/skeleton.c). pink26 gives Pink integer priorities
 * unchanged and replaces the others by the dense rank of their values. Three
 * sources:
 *   - default (pink26 gets NULL) and distance (pink26 gets the I32 map): the
 *     original gets the raw squared Euclidean distance of Pink's
 *     lsedt_meijster on the image as it is (NOT exchanged with its
 *     background, as Pink's skeleton command does before computing it). This
 *     is what a Pink user gets;
 *   - random (pink26 gets non-integer F64 values): the original gets their
 *     dense ranks, computed here independently.
 *
 * Framing. The original is called on copies with the same one-pixel frame of
 * background that pink26 adds (the frame of the random image is background
 * too, so the object is the same). The frame is needed for a pixel-exact
 * comparison: Pink's priority queue (mcrbt) starts with a capacity of
 * 2 rs + 2 cs and, when full, re-inserts its elements (RbtReAlloc), which
 * changes the order in which EQUAL priorities come out. The order of ties,
 * hence the skeleton when priorities are equal, depends on the image size;
 * on the same image it is fixed.
 *
 * The functions compared: lskelubp / lskelubp3d (no inhibit image; pink26
 * calls lskelubp2 / lskelubp3d2 with a NULL inhibit image, the same
 * algorithm), lskelubp2 / lskelubp3d2 (inhibit image), lskelcurv /
 * lskelcurv3d.
 *
 * Linking and naming: as in test_oracle_topology.c, the vendored Pink is
 * renamed pinkref_*; the prefix header comes after the pink26 headers.
 * Includes only the vendored Pink headers and the public pink26 headers.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <pink26/image.h>
#include <pink26/skeleton.h>
#include "p26_test_helpers.h"

/* From here on, Pink names mean the frozen original (pinkref_*). */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mcimage.h"
#include "ldist.h"
#include "lskeletons.h"

/* Fixed seed: the same sequence on every run. */
enum { RANDOM_SEED = 26 };

/* Image sizes: rs x cs in 2D, rs x cs x ds in 3D. */
enum {
    ROW_SIZE_2D = 33,
    COLUMN_SIZE_2D = 29,
    ROW_SIZE_3D = 15,
    COLUMN_SIZE_3D = 13,
    DEPTH_3D = 11
};

#define DENSITY_COUNT 4
static const double densities[DENSITY_COUNT] = {0.3, 0.5, 0.7, 0.85};

/* lskelubp's val_inhibit for "inhibit nothing" (every priority here is below it). */
static const int32_t NO_INHIBITION = INT32_MAX;

/* The cases compared. */
typedef enum { KIND_ULTIMATE, KIND_CURVILINEAR } kind_t;
typedef enum {
    PRIORITY_DEFAULT,  /* pink26 gets NULL */
    PRIORITY_DISTANCE, /* pink26 gets the I32 distance map */
    PRIORITY_RANDOM    /* pink26 gets a random F64 image */
} priority_source;

/* xorshift64 generator. */
static uint64_t rng_state = RANDOM_SEED;

static uint64_t rng_next(void)
{
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}

/* Uniform in [0, 1). */
static double rng_uniform(void)
{
    return (double)(rng_next() >> 11) / 9007199254740992.0; /* 2^53 */
}

/* Each interior pixel is 1 with probability `density`; the frame is 0. */
static void fill_random_with_background_frame(uint8_t *data, p26_index rs, p26_index cs,
                                              p26_index ds, double density)
{
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++) {
                const int on_frame = x == 0 || x == rs - 1 || y == 0 || y == cs - 1 ||
                                     (ds > 1 && (z == 0 || z == ds - 1));
                data[(z * cs + y) * rs + x] = !on_frame && rng_uniform() < density;
            }
}

/*
 * A box two pixels inside the image. Its distance map has gaps larger than 1
 * between consecutive values (1, 2, 4, 5, 8...): there, ranking the
 * distances would change lskelcurv3d's keys priority * 30 + d, so the box
 * checks that pink26 passes integer priorities unchanged.
 */
static void fill_box_inside_frame(uint8_t *data, p26_index rs, p26_index cs, p26_index ds)
{
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++) {
                const int inside_z = ds == 1 || (z >= 2 && z < ds - 2);
                data[(z * cs + y) * rs + x] =
                    inside_z && x >= 2 && x < rs - 2 && y >= 2 && y < cs - 2;
            }
}

static int compare_doubles(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/*
 * Dense ranks: ranks[i] = number of distinct values smaller than values[i].
 * Written for the test (sort, then a linear scan per pixel). 0 on failure.
 */
static int dense_ranks(const double *values, p26_index count, int32_t *ranks)
{
    double *sorted = malloc((size_t)count * sizeof *sorted);
    if (sorted == NULL)
        return 0;
    for (p26_index i = 0; i < count; i++)
        sorted[i] = values[i];
    qsort(sorted, (size_t)count, sizeof *sorted, compare_doubles);
    for (p26_index i = 0; i < count; i++) {
        int32_t smaller = 0;
        for (p26_index k = 0; k < count && sorted[k] < values[i]; k++)
            if (k == 0 || sorted[k] != sorted[k - 1])
                smaller++;
        ranks[i] = smaller;
    }
    free(sorted);
    return 1;
}

/* Runs the original on (object, priority, inhibit); returns Pink's result (0 = failure). */
static int32_t run_original(kind_t kind, int connectivity, struct xvimage *object,
                            struct xvimage *priority, struct xvimage *inhibit)
{
    const int is_3d = depth(object) > 1;
    if (kind == KIND_CURVILINEAR)
        return is_3d ? lskelcurv3d(object, priority, inhibit, connectivity)
                     : lskelcurv(object, priority, inhibit, connectivity);
    if (inhibit == NULL)
        return is_3d ? lskelubp3d(object, priority, connectivity, NO_INHIBITION)
                     : lskelubp(object, priority, connectivity, NO_INHIBITION);
    return is_3d ? lskelubp3d2(object, priority, connectivity, inhibit)
                 : lskelubp2(object, priority, connectivity, inhibit);
}

/*
 * Everything one comparison allocates: the pink26 images (interior size) and
 * the images of the original (framed: one more pixel on each side, along z
 * in 3D only).
 */
typedef struct {
    p26_index rs, cs, ds;                           /* interior sizes */
    p26_image *binary, *inhibit, *priority;         /* pink26 inputs: U8, U8, F64 */
    p26_image *distance;                            /* pink26 input: I32 */
    p26_image *skeleton;                            /* pink26 result */
    struct xvimage *object, *distance_framed;       /* original: binary, 4-byte */
    struct xvimage *pink_priority, *inhibit_framed; /* original: 4-byte, binary */
    double *values;                                 /* priority values, interior */
    int32_t *interior_ranks;                        /* their dense ranks (random source) */
} comparison;

static void free_comparison(comparison *c)
{
    p26_image_free(c->binary);
    p26_image_free(c->inhibit);
    p26_image_free(c->priority);
    p26_image_free(c->distance);
    p26_image_free(c->skeleton);
    struct xvimage *pink_images[4] = {c->object, c->distance_framed, c->pink_priority,
                                      c->inhibit_framed};
    for (int k = 0; k < 4; k++)
        if (pink_images[k] != NULL)
            freeimage(pink_images[k]);
    free(c->values);
    free(c->interior_ranks);
}

/* Index in the framed images of the interior point (x, y, z). */
static p26_index framed_index(const comparison *c, p26_index x, p26_index y, p26_index z)
{
    const p26_index z_border = c->ds > 1 ? 1 : 0;
    return ((z + z_border) * (c->cs + 2) + y + 1) * (c->rs + 2) + x + 1;
}

/* Allocates the images of one comparison; 0 on failure. */
static int allocate_comparison(comparison *c)
{
    const p26_index shape_2d[2] = {c->cs, c->rs};
    const p26_index shape_3d[3] = {c->ds, c->cs, c->rs};
    const int ndim = c->ds == 1 ? 2 : 3;
    const p26_index *shape = ndim == 2 ? shape_2d : shape_3d;
    const p26_index framed_ds = ndim == 2 ? 1 : c->ds + 2;
    const p26_index count = c->rs * c->cs * c->ds;
    c->object = allocimage(NULL, c->rs + 2, c->cs + 2, framed_ds, VFF_TYP_1_BYTE);
    c->distance_framed = allocimage(NULL, c->rs + 2, c->cs + 2, framed_ds, VFF_TYP_4_BYTE);
    c->pink_priority = allocimage(NULL, c->rs + 2, c->cs + 2, framed_ds, VFF_TYP_4_BYTE);
    c->inhibit_framed = allocimage(NULL, c->rs + 2, c->cs + 2, framed_ds, VFF_TYP_1_BYTE);
    c->values = malloc((size_t)count * sizeof *c->values);
    c->interior_ranks = malloc((size_t)count * sizeof *c->interior_ranks);
    return c->object != NULL && c->distance_framed != NULL && c->pink_priority != NULL &&
           c->inhibit_framed != NULL && c->values != NULL && c->interior_ranks != NULL &&
           p26_image_alloc(ndim, shape, P26_U8, &c->binary) == P26_OK &&
           p26_image_alloc(ndim, shape, P26_U8, &c->inhibit) == P26_OK &&
           p26_image_alloc(ndim, shape, P26_F64, &c->priority) == P26_OK &&
           p26_image_alloc(ndim, shape, P26_I32, &c->distance) == P26_OK;
}

/*
 * Fills the images: random object (frame background), random inhibit (about
 * 10 %), the squared Euclidean distance (Pink's lsedt_meijster on the framed
 * object), the priority values (distance or random), and the priority of
 * the original: the raw distances, or the ranks of the random values; 0 on
 * the frame of the original's images (allocimage zeroes them). 0 on failure.
 */
static int fill_comparison(comparison *c, double density, int box, priority_source source)
{
    uint8_t *binary = c->binary->data;
    uint8_t *inhibit = c->inhibit->data;
    if (box)
        fill_box_inside_frame(binary, c->rs, c->cs, c->ds);
    else
        fill_random_with_background_frame(binary, c->rs, c->cs, c->ds, density);
    p26_index i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++) {
                inhibit[i] = rng_uniform() < 0.1;
                UCHARDATA(c->object)[framed_index(c, x, y, z)] = binary[i] ? 255 : 0;
                UCHARDATA(c->inhibit_framed)[framed_index(c, x, y, z)] = inhibit[i] ? 255 : 0;
            }
    if (!lsedt_meijster(c->object, c->distance_framed)) /* distance to the nearest zero point */
        return 0;
    i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++) {
                const int32_t d = SLONGDATA(c->distance_framed)[framed_index(c, x, y, z)];
                ((int32_t *)c->distance->data)[i] = d;
                c->values[i] = source == PRIORITY_RANDOM ? rng_uniform() : d;
                ((double *)c->priority->data)[i] = c->values[i];
            }
    if (source == PRIORITY_RANDOM &&
        !dense_ranks(c->values, c->rs * c->cs * c->ds, c->interior_ranks))
        return 0;
    const int32_t *given = source == PRIORITY_RANDOM ? c->interior_ranks : c->distance->data;
    i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++)
                SLONGDATA(c->pink_priority)[framed_index(c, x, y, z)] = given[i];
    return 1;
}

/* Runs pink26 with the priority of the source. */
static p26_status run_pink26(comparison *c, kind_t kind, int connectivity, priority_source source,
                             int with_inhibit)
{
    const p26_image *priority = source == PRIORITY_DEFAULT    ? NULL
                                : source == PRIORITY_DISTANCE ? c->distance
                                                              : c->priority;
    const p26_image *inhibit = with_inhibit ? c->inhibit : NULL;
    if (kind == KIND_ULTIMATE)
        return p26_ultimate_skeleton(c->binary, connectivity, priority, inhibit, &c->skeleton);
    return p26_curvilinear_skeleton(c->binary, connectivity, priority, inhibit, &c->skeleton);
}

/* Number of interior pixels where the two results differ. */
static long count_mismatches(const comparison *c)
{
    const uint8_t *ours = c->skeleton->data;
    long mismatches = 0;
    p26_index i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++) {
                const int theirs = UCHARDATA(c->object)[framed_index(c, x, y, z)] != 0;
                if (ours[i] != theirs)
                    mismatches++;
            }
    return mismatches;
}

/*
 * Number of pixels where pink26 differs from the original on one random
 * image; -1 if a call fails.
 */
static long compare_once(kind_t kind, int connectivity, p26_index rs, p26_index cs, p26_index ds,
                         double density, int box, priority_source source, int with_inhibit)
{
    comparison c = {0};
    long mismatches = -1;
    c.rs = rs;
    c.cs = cs;
    c.ds = ds;
    if (allocate_comparison(&c) && fill_comparison(&c, density, box, source) &&
        run_pink26(&c, kind, connectivity, source, with_inhibit) == P26_OK &&
        run_original(kind, connectivity, c.object, c.pink_priority,
                     with_inhibit ? c.inhibit_framed : NULL))
        mismatches = count_mismatches(&c);
    free_comparison(&c);
    return mismatches;
}

/*
 * Every connectivity, density (and the box, after the last density),
 * priority source and inhibit choice; first nonzero count, else 0.
 */
static long compare_all(kind_t kind, int ndim)
{
    const p26_index rs = ndim == 2 ? ROW_SIZE_2D : ROW_SIZE_3D;
    const p26_index cs = ndim == 2 ? COLUMN_SIZE_2D : COLUMN_SIZE_3D;
    const p26_index ds = ndim == 2 ? 1 : DEPTH_3D;
    const int connectivities[2] = {ndim == 2 ? 4 : 6, ndim == 2 ? 8 : 26};
    for (int c = 0; c < 2; c++)
        for (int d = 0; d <= DENSITY_COUNT; d++)
            for (int source = PRIORITY_DEFAULT; source <= PRIORITY_RANDOM; source++)
                for (int with_inhibit = 0; with_inhibit <= 1; with_inhibit++) {
                    const int box = d == DENSITY_COUNT;
                    const double density = box ? 1.0 : densities[d];
                    const long mismatches =
                        compare_once(kind, connectivities[c], rs, cs, ds, density, box,
                                     (priority_source)source, with_inhibit);
                    if (mismatches != 0) {
                        printf("(connectivity %d, %s %.2f, priority %d, inhibit %d) ",
                               connectivities[c], box ? "box" : "density", density, source,
                               with_inhibit);
                        return mismatches;
                    }
                }
    return 0;
}

MU_TEST(ultimate_2d_matches_pink)
{
    mu_assert_i64_eq(0, compare_all(KIND_ULTIMATE, 2));
}

MU_TEST(ultimate_3d_matches_pink)
{
    mu_assert_i64_eq(0, compare_all(KIND_ULTIMATE, 3));
}

MU_TEST(curvilinear_2d_matches_pink)
{
    mu_assert_i64_eq(0, compare_all(KIND_CURVILINEAR, 2));
}

MU_TEST(curvilinear_3d_matches_pink)
{
    mu_assert_i64_eq(0, compare_all(KIND_CURVILINEAR, 3));
}

MU_TEST_SUITE(oracle_skeleton_suite)
{
    MU_RUN_TEST(ultimate_2d_matches_pink);
    MU_RUN_TEST(ultimate_3d_matches_pink);
    MU_RUN_TEST(curvilinear_2d_matches_pink);
    MU_RUN_TEST(curvilinear_3d_matches_pink);
}

int main(void)
{
    MU_RUN_SUITE(oracle_skeleton_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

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
 * Differential tests of the distance maps: p26_distance_map against the
 * original Pink (vendored, frozen copy in tests/oracle/pink_ref), on
 * pseudo-random binary images whose frame is background.
 *
 * The original is called as Pink's skeleton command calls it, except for
 * lsedt_meijster: ldist() computes the distance to the nearest nonzero
 * point, so it gets the image with object and background exchanged;
 * lsedt_meijster computes the distance to the nearest zero point, so it
 * gets the image as it is (see src/legacy/distance.c). Because the frame of
 * the image is background, Pink needs no added border and the results are
 * compared pixel for pixel: this checks the pink26 layer (border, copy,
 * exchange of object and background, conversion of the result).
 *
 * Linking and naming: as in test_oracle_topology.c, the vendored Pink is
 * renamed pinkref_*; the prefix header comes after the pink26 headers.
 * Includes only the vendored Pink headers and the public pink26 headers.
 */

#include <stdint.h>
#include <stdio.h>
#include <pink26/distance.h>
#include "p26_test_helpers.h"

/* From here on, Pink names mean the frozen original (pinkref_*). */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mcimage.h"
#include "ldist.h"

/* Fixed seed: the same sequence on every run. */
enum { RANDOM_SEED = 26 };

/* Image sizes: rs x cs in 2D, rs x cs x ds in 3D. */
enum { ROW_SIZE_2D = 17, COLUMN_SIZE_2D = 13, ROW_SIZE_3D = 9, COLUMN_SIZE_3D = 8, DEPTH_3D = 7 };

#define DENSITY_COUNT 3
static const double densities[DENSITY_COUNT] = {0.3, 0.5, 0.7};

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

/* Each interior pixel is 1 with probability `density`; the frame is 0. */
static void fill_random_with_background_frame(uint8_t *data, p26_index rs, p26_index cs,
                                              p26_index ds, double density)
{
    const double scale = 9007199254740992.0; /* 2^53 */
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++) {
                const int on_frame = x == 0 || x == rs - 1 || y == 0 || y == cs - 1 ||
                                     (ds > 1 && (z == 0 || z == ds - 1));
                const int object = (double)(rng_next() >> 11) / scale < density;
                data[(z * cs + y) * rs + x] = !on_frame && object;
            }
}

/*
 * Number of pixels where p26_distance_map(kind) differs from Pink's function
 * on one random image; -1 if a call fails.
 */
static long compare_kind(p26_distance_kind kind, p26_index rs, p26_index cs, p26_index ds,
                         double density)
{
    const p26_index count = rs * cs * ds;
    const p26_index shape_2d[2] = {cs, rs};
    const p26_index shape_3d[3] = {ds, cs, rs};
    p26_image *binary = NULL;
    p26_image *distance = NULL;
    long mismatches = -1;

    if (p26_image_alloc(ds == 1 ? 2 : 3, ds == 1 ? shape_2d : shape_3d, P26_U8, &binary) != P26_OK)
        return -1;
    fill_random_with_background_frame(binary->data, rs, cs, ds, density);

    struct xvimage *seeds = allocimage(NULL, rs, cs, ds, VFF_TYP_1_BYTE);
    struct xvimage *expected = allocimage(NULL, rs, cs, ds, VFF_TYP_4_BYTE);
    if (seeds != NULL && expected != NULL && p26_distance_map(binary, kind, &distance) == P26_OK) {
        const uint8_t *source = binary->data;
        uint8_t *seed_data = UCHARDATA(seeds);
        const int exchange = kind != P26_DISTANCE_SQUARED_EUCLIDEAN;
        for (p26_index i = 0; i < count; i++)
            seed_data[i] = (source[i] != 0) != exchange ? 255 : 0;

        int32_t done = 0;
        if (kind == P26_DISTANCE_SQUARED_EUCLIDEAN)
            done = lsedt_meijster(seeds, expected);
        else if (kind == P26_DISTANCE_CHAMFER)
            done = lchamfrein(seeds, expected);
        else
            done = ldist(seeds, (int32_t)kind, expected);
        if (done) {
            const int32_t *ours = distance->data;
            const uint32_t *theirs = ULONGDATA(expected);
            mismatches = 0;
            for (p26_index i = 0; i < count; i++)
                if (ours[i] < 0 || (uint32_t)ours[i] != theirs[i])
                    mismatches++;
        }
    }
    p26_image_free(distance);
    p26_image_free(binary);
    if (seeds != NULL)
        freeimage(seeds);
    if (expected != NULL)
        freeimage(expected);
    return mismatches;
}

/* Compares one kind on every density; returns the first nonzero count, else 0. */
static long compare_all_densities(p26_distance_kind kind, p26_index rs, p26_index cs, p26_index ds)
{
    for (int k = 0; k < DENSITY_COUNT; k++) {
        const long mismatches = compare_kind(kind, rs, cs, ds, densities[k]);
        if (mismatches != 0)
            return mismatches;
    }
    return 0;
}

MU_TEST(squared_euclidean_matches_pink)
{
    mu_assert_i64_eq(
        0, compare_all_densities(P26_DISTANCE_SQUARED_EUCLIDEAN, ROW_SIZE_2D, COLUMN_SIZE_2D, 1));
    mu_assert_i64_eq(0, compare_all_densities(P26_DISTANCE_SQUARED_EUCLIDEAN, ROW_SIZE_3D,
                                              COLUMN_SIZE_3D, DEPTH_3D));
}

MU_TEST(chamfer_matches_pink)
{
    mu_assert_i64_eq(0,
                     compare_all_densities(P26_DISTANCE_CHAMFER, ROW_SIZE_2D, COLUMN_SIZE_2D, 1));
}

MU_TEST(city_block_and_chessboard_match_pink)
{
    mu_assert_i64_eq(0, compare_all_densities(P26_DISTANCE_D4, ROW_SIZE_2D, COLUMN_SIZE_2D, 1));
    mu_assert_i64_eq(0, compare_all_densities(P26_DISTANCE_D8, ROW_SIZE_2D, COLUMN_SIZE_2D, 1));
    mu_assert_i64_eq(0,
                     compare_all_densities(P26_DISTANCE_D6, ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D));
    mu_assert_i64_eq(
        0, compare_all_densities(P26_DISTANCE_D18, ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D));
    mu_assert_i64_eq(
        0, compare_all_densities(P26_DISTANCE_D26, ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D));
}

MU_TEST_SUITE(oracle_distance_suite)
{
    MU_RUN_TEST(squared_euclidean_matches_pink);
    MU_RUN_TEST(chamfer_matches_pink);
    MU_RUN_TEST(city_block_and_chessboard_match_pink);
}

int main(void)
{
    MU_RUN_SUITE(oracle_distance_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

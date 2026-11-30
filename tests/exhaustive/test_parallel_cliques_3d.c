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
 * Topology of the 3D parallel thinnings on small windows (built and run by
 * `make exhaustive`, too long for `make test` under ASan).
 *
 * For each 3D critical-kernel algorithm of pink26/parallel_skeleton.h
 * (MK3, AMK3, CK3a, ACK3a, SK3) and each object:
 *   - every object of a 2 x 2 x 2 block (2^8; also in
 *     tests/c/test_parallel_skeleton.c), the block of a 0-clique;
 *   - every object of a 2 x 2 x 3 column, in its 3 orientations (3 x 2^12):
 *     a 1-clique with its whole K-neighbourhood ([BC14], Fig. 13);
 *   - WINDOW_COUNT pseudo-random objects of a 3 x 3 x 3 window (seed 26,
 *     densities 10 % to 90 %);
 * one step (max_steps = 1) and the result until stability (max_steps = -1)
 * must have the topological signature of the object: components of the
 * object (26-connectivity) and of the background (6), and the Euler
 * characteristic (tests/include/p26_topology_signature.h, written
 * independently of the library). A single step is the strongest check of a
 * parallel step: every critical clique of the window must keep a voxel.
 *
 * Pink's functions fail it (the triangle and the vertex pairs of
 * test_parallel_skeleton.c); pink26's corrected ones must pass it.
 */

#include <stdio.h>
#include <pink26/parallel_skeleton.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"
#include "p26_topology_signature.h"

enum { SEED = 26, WINDOW_COUNT = 20000, BLOCK_CONFIGURATIONS = 256, COLUMN_CONFIGURATIONS = 4096 };

typedef struct {
    const char *name;
    p26_parallel_shape shape;
    int symmetric;
} algorithm;

static const algorithm algorithms[5] = {
    {"lskelMK3", P26_PARALLEL_ULTIMATE, 1},     {"lskelAMK3", P26_PARALLEL_ULTIMATE, 0},
    {"lskelCK3a", P26_PARALLEL_CURVILINEAR, 1}, {"lskelACK3a", P26_PARALLEL_CURVILINEAR, 0},
    {"lskelSK3", P26_PARALLEL_SURFACE, 1},
};

/* 1 if algorithm a, with max_steps, keeps the topology of x (and stays inside it). */
static int keeps_topology(int a, const p26_image *x, int max_steps)
{
    p26_image *out = NULL;
    int kept = p26_parallel_skeleton(x, 26, algorithms[a].shape, algorithms[a].symmetric, max_steps,
                                     NULL, &out) == P26_OK;
    kept = kept && p26_is_subset(out, x) &&
           p26_topology_signature_equal(p26_topology_signature_of(x, 26),
                                        p26_topology_signature_of(out, 26));
    p26_image_free(out);
    return kept;
}

/* Prints the object points of x (x y z triples). */
static void print_object(const p26_image *x)
{
    for (p26_index z = 0; z < p26_ds(x); z++)
        for (p26_index y = 0; y < p26_cs(x); y++)
            for (p26_index w = 0; w < p26_rs(x); w++)
                if (p26_test_pixels(x)[p26_test_index(x, w, y, z)])
                    printf("(%lld,%lld,%lld) ", (long long)w, (long long)y, (long long)z);
}

/* Number of (algorithm, step count) pairs that change the topology of x; prints them. */
static int failures_on(const p26_image *x)
{
    static const int step_counts[2] = {1, -1};
    int failures = 0;
    for (int a = 0; a < 5; a++)
        for (int s = 0; s < 2; s++)
            if (!keeps_topology(a, x, step_counts[s])) {
                if (failures == 0) {
                    printf("\nobject ");
                    print_object(x);
                }
                printf("\n  %s, max_steps %d: topology changed", algorithms[a].name,
                       step_counts[s]);
                failures++;
            }
    return failures;
}

MU_TEST(every_2x2x2_block_keeps_its_topology)
{
    p26_image *block = p26_test_image_3d(2, 2, 2);
    mu_assert(block != NULL, "allocation failed");
    int failing = 0;
    for (int configuration = 0; configuration < BLOCK_CONFIGURATIONS; configuration++) {
        for (int k = 0; k < 8; k++)
            p26_test_pixels(block)[k] = (uint8_t)((configuration >> k) & 1);
        failing += failures_on(block) != 0;
    }
    mu_assert_i64_eq(0, failing);
    p26_image_free(block);
}

MU_TEST(every_2x2x3_column_keeps_its_topology)
{
    static const p26_index sizes[3][3] = {{2, 2, 3}, {2, 3, 2}, {3, 2, 2}};
    int failing = 0;
    for (int o = 0; o < 3; o++) {
        p26_image *column = p26_test_image_3d(sizes[o][0], sizes[o][1], sizes[o][2]);
        mu_assert(column != NULL, "allocation failed");
        for (int configuration = 0; configuration < COLUMN_CONFIGURATIONS; configuration++) {
            for (int k = 0; k < 12; k++)
                p26_test_pixels(column)[k] = (uint8_t)((configuration >> k) & 1);
            failing += failures_on(column) != 0;
        }
        p26_image_free(column);
    }
    mu_assert_i64_eq(0, failing);
}

MU_TEST(random_3x3x3_windows_keep_their_topology)
{
    p26_image *window = p26_test_image_3d(3, 3, 3);
    mu_assert(window != NULL, "allocation failed");
    uint32_t state = SEED;
    int failing = 0;
    for (int n = 0; n < WINDOW_COUNT && failing < 10; n++) {
        p26_test_fill_random(window, &state, 10 + (uint32_t)(n % 9) * 10);
        failing += failures_on(window) != 0;
    }
    mu_assert_i64_eq(0, failing);
    p26_image_free(window);
}

MU_TEST_SUITE(parallel_cliques_3d_suite)
{
    MU_RUN_TEST(every_2x2x2_block_keeps_its_topology);
    MU_RUN_TEST(every_2x2x3_column_keeps_its_topology);
    MU_RUN_TEST(random_3x3x3_windows_keep_their_topology);
}

int main(void)
{
    MU_RUN_SUITE(parallel_cliques_3d_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

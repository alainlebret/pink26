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
 * Differential tests of the parallel thinnings: p26_parallel_skeleton,
 * p26_zhang_wang_thinning and p26_guo_hall_thinning against the original
 * Pink (vendored, frozen copy in tests/oracle/pink_ref), on pseudo-random
 * binary images, compared pixel for pixel.
 *
 * Every function pink26 exposes is run: lskelMK2, lskelNK2b, lskelCK2,
 * lskelMK3, lskelAMK3, lskelCK3a, lskelACK3a (n_earlysteps = 0), lskelSK3,
 * lskelzhangwang and lskelguohall (variants 1, 2, 3), each with nsteps 1, 3
 * and -1 (until stability), on images of density 0.15 (sparse: the 3D
 * configurations where Pink does not keep the topology appear there), 0.4,
 * 0.6 and 0.8.
 *
 * Two modes:
 *   - 2D (critical kernels, Zhang-Wang, Guo-Hall): pink26 runs Pink's code
 *     unchanged, and the results must be equal pixel for pixel;
 *   - 3D: pink26 corrects three proved defects of Pink's lskelpar3d.c (see
 *     pink26/parallel_skeleton.h and the "pink26: fix" marks in
 *     src/legacy/lskelpar3d.c), so its results differ from Pink's on some
 *     images. The test asserts instead that pink26's result is a subset of
 *     the object with its topological signature (26 / 6, Euler), on every
 *     image and step count, and that the symmetric functions (MK3, CK3a,
 *     SK3) commute with x <-> y and the x and z mirrors. The number of images
 *     where pink26 still gives Pink's result is printed, for information
 *     only (no assertion).
 *
 * Framing: the original gets the pink26 image inside the same frame of
 * 2 pixels of background that pink26 adds (along z too in 3D).
 *
 * Inhibit (critical kernels only): without inhibit, pink26 gets NULL and the
 * original gets NULL too (pink26 gives Pink a zero image, which must give
 * the same result). With inhibit, pink26 gets a random image (about 20 %)
 * that also covers background points, and the original gets its object
 * points only: the documented meaning of the inhibit image.
 *
 * Output: the vendored lskelpar3d.c keeps Pink's #define VERBOSE and prints
 * "step n" for each step; stdout is sent to /dev/null during the calls of
 * the original (POSIX dup / dup2), so that the test output stays readable.
 *
 * Linking and naming: as in test_oracle_skeleton.c, the vendored Pink is
 * renamed pinkref_*; the prefix header comes after the pink26 headers.
 */

#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <pink26/image.h>
#include <pink26/parallel_skeleton.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"
#include "p26_topology_signature.h"

/* From here on, Pink names mean the frozen original (pinkref_*). */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mcimage.h"
#include "lskelpar.h"
#include "lskelpar3d.h"

/* Fixed seed: the same sequence on every run. */
enum { RANDOM_SEED = 26 };

/* Interior sizes: rs x cs in 2D, rs x cs x ds in 3D; frame of BORDER pixels. */
enum {
    ROW_SIZE_2D = 30,
    COLUMN_SIZE_2D = 26,
    ROW_SIZE_3D = 14,
    COLUMN_SIZE_3D = 12,
    DEPTH_3D = 10,
    BORDER = 2
};

#define DENSITY_COUNT 4
static const double densities[DENSITY_COUNT] = {0.15, 0.4, 0.6, 0.8};

#define STEP_COUNT 3
static const int step_counts[STEP_COUNT] = {1, 3, -1};

/* Images per (function, density, steps, inhibit) case. */
enum { IMAGES_PER_CASE = 2 };

/* The functions compared. */
typedef enum {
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
    FUNCTION_COUNT
} function_id;

static const char *const function_names[FUNCTION_COUNT] = {
    "lskelMK2",       "lskelNK2b",      "lskelCK2",       "lskelMK3",
    "lskelAMK3",      "lskelCK3a",      "lskelACK3a",     "lskelSK3",
    "lskelzhangwang", "lskelguohall 1", "lskelguohall 2", "lskelguohall 3"};

static int is_3d(function_id f)
{
    return f >= MK3 && f <= SK3;
}

static int takes_inhibit(function_id f)
{
    return f < ZHANG_WANG;
}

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

/* Runs pink26's function f. */
static p26_status run_pink26(function_id f, const p26_image *binary, int steps,
                             const p26_image *inhibit, p26_image **out)
{
    static const p26_parallel_shape shapes[ZHANG_WANG] = {
        P26_PARALLEL_ULTIMATE,    P26_PARALLEL_ULTIMATE, P26_PARALLEL_CURVILINEAR,
        P26_PARALLEL_ULTIMATE,    P26_PARALLEL_ULTIMATE, P26_PARALLEL_CURVILINEAR,
        P26_PARALLEL_CURVILINEAR, P26_PARALLEL_SURFACE};
    static const int symmetric[ZHANG_WANG] = {1, 0, 1, 1, 0, 1, 0, 1};
    if (f == ZHANG_WANG)
        return p26_zhang_wang_thinning(binary, steps, out);
    if (f >= GUO_HALL_1)
        return p26_guo_hall_thinning(binary, (int)(f - GUO_HALL_1) + 1, steps, out);
    return p26_parallel_skeleton(binary, is_3d(f) ? 26 : 8, shapes[f], symmetric[f], steps, inhibit,
                                 out);
}

/* Runs the original's function f on the framed images; Pink's return value. */
static int32_t run_original(function_id f, struct xvimage *object, int32_t steps,
                            struct xvimage *inhibit)
{
    switch (f) {
    case MK2:
        return lskelMK2(object, steps, inhibit);
    case NK2B:
        return lskelNK2b(object, steps, inhibit);
    case CK2:
        return lskelCK2(object, steps, inhibit);
    case MK3:
        return lskelMK3(object, steps, inhibit);
    case AMK3:
        return lskelAMK3(object, steps, inhibit);
    case CK3A:
        return lskelCK3a(object, steps, inhibit);
    case ACK3A:
        return lskelACK3a(object, steps, 0, inhibit);
    case SK3:
        return lskelSK3(object, steps, inhibit);
    case ZHANG_WANG:
        return lskelzhangwang(object, steps, NULL);
    default:
        return lskelguohall(object, steps, NULL, (int32_t)(f - GUO_HALL_1) + 1);
    }
}

/* Runs the original with stdout sent to /dev/null (VERBOSE output of lskelpar3d.c). */
static int32_t run_original_quietly(function_id f, struct xvimage *object, int32_t steps,
                                    struct xvimage *inhibit)
{
    fflush(stdout);
    const int saved = dup(STDOUT_FILENO);
    const int null_fd = open("/dev/null", O_WRONLY);
    if (saved >= 0 && null_fd >= 0)
        dup2(null_fd, STDOUT_FILENO);
    const int32_t result = run_original(f, object, steps, inhibit);
    fflush(stdout);
    if (saved >= 0) {
        dup2(saved, STDOUT_FILENO);
        close(saved);
    }
    if (null_fd >= 0)
        close(null_fd);
    return result;
}

/* Everything one comparison allocates. */
typedef struct {
    p26_index rs, cs, ds;                  /* interior sizes */
    p26_index z_border;                    /* BORDER in 3D, 0 in 2D */
    p26_image *binary, *inhibit;           /* pink26 inputs */
    p26_image *result;                     /* pink26 result */
    struct xvimage *object, *pink_inhibit; /* original: framed binary images */
} comparison;

static void free_comparison(comparison *c)
{
    p26_image_free(c->binary);
    p26_image_free(c->inhibit);
    p26_image_free(c->result);
    if (c->object != NULL)
        freeimage(c->object);
    if (c->pink_inhibit != NULL)
        freeimage(c->pink_inhibit);
}

/* Index in the framed images of the interior point (x, y, z). */
static p26_index framed_index(const comparison *c, p26_index x, p26_index y, p26_index z)
{
    return ((z + c->z_border) * (c->cs + 2 * BORDER) + y + BORDER) * (c->rs + 2 * BORDER) + x +
           BORDER;
}

/* Allocates and fills the images of one comparison; 0 on failure. */
static int prepare_comparison(comparison *c, function_id f, double density)
{
    const int ndim = is_3d(f) ? 3 : 2;
    c->rs = ndim == 2 ? ROW_SIZE_2D : ROW_SIZE_3D;
    c->cs = ndim == 2 ? COLUMN_SIZE_2D : COLUMN_SIZE_3D;
    c->ds = ndim == 2 ? 1 : DEPTH_3D;
    c->z_border = ndim == 2 ? 0 : BORDER;
    const p26_index shape_2d[2] = {c->cs, c->rs};
    const p26_index shape_3d[3] = {c->ds, c->cs, c->rs};
    const p26_index framed_ds = c->ds + 2 * c->z_border;
    c->object = allocimage(NULL, c->rs + 2 * BORDER, c->cs + 2 * BORDER, framed_ds, VFF_TYP_1_BYTE);
    c->pink_inhibit =
        allocimage(NULL, c->rs + 2 * BORDER, c->cs + 2 * BORDER, framed_ds, VFF_TYP_1_BYTE);
    if (c->object == NULL || c->pink_inhibit == NULL ||
        p26_image_alloc(ndim, ndim == 2 ? shape_2d : shape_3d, P26_U8, &c->binary) != P26_OK ||
        p26_image_alloc(ndim, ndim == 2 ? shape_2d : shape_3d, P26_U8, &c->inhibit) != P26_OK)
        return 0;
    uint8_t *binary = c->binary->data;
    uint8_t *inhibit = c->inhibit->data;
    p26_index i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++) {
                binary[i] = rng_uniform() < density;
                inhibit[i] = rng_uniform() < 0.2;
                UCHARDATA(c->object)[framed_index(c, x, y, z)] = binary[i] ? 255 : 0;
                UCHARDATA(c->pink_inhibit)
                [framed_index(c, x, y, z)] = binary[i] && inhibit[i] ? 255 : 0;
            }
    return 1;
}

/* Pixels where the results differ (the frame of the original must stay background). */
static long count_mismatches(const comparison *c)
{
    const uint8_t *ours = c->result->data;
    const p26_index framed_count =
        (c->rs + 2 * BORDER) * (c->cs + 2 * BORDER) * (c->ds + 2 * c->z_border);
    long theirs_total = 0, mismatches = 0;
    for (p26_index k = 0; k < framed_count; k++)
        theirs_total += UCHARDATA(c->object)[k] != 0;
    p26_index i = 0, theirs_inside = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++) {
                const int theirs = UCHARDATA(c->object)[framed_index(c, x, y, z)] != 0;
                mismatches += ours[i] != theirs;
                theirs_inside += theirs;
            }
    return mismatches + (theirs_total - (long)theirs_inside); /* + points left on the frame */
}

/* Mismatching pixels on one random image; -1 if a call fails. */
static long compare_once(function_id f, double density, int steps, int with_inhibit)
{
    comparison c = {0};
    long mismatches = -1;
    if (prepare_comparison(&c, f, density) &&
        run_pink26(f, c.binary, steps, with_inhibit ? c.inhibit : NULL, &c.result) == P26_OK &&
        run_original_quietly(f, c.object, (int32_t)steps, with_inhibit ? c.pink_inhibit : NULL))
        mismatches = count_mismatches(&c);
    free_comparison(&c);
    return mismatches;
}

/* Every density, step count and inhibit choice for f; first nonzero count, else 0. */
static long compare_function(function_id f)
{
    for (int d = 0; d < DENSITY_COUNT; d++)
        for (int s = 0; s < STEP_COUNT; s++)
            for (int with_inhibit = 0; with_inhibit <= takes_inhibit(f); with_inhibit++)
                for (int n = 0; n < IMAGES_PER_CASE; n++) {
                    const long mismatches =
                        compare_once(f, densities[d], step_counts[s], with_inhibit);
                    if (mismatches != 0) {
                        printf("(%s, density %.2f, nsteps %d, inhibit %d, image %d) ",
                               function_names[f], densities[d], step_counts[s], with_inhibit, n);
                        return mismatches;
                    }
                }
    return 0;
}

MU_TEST(critical_kernels_2d_match_pink)
{
    for (int f = MK2; f <= CK2; f++)
        mu_assert_i64_eq(0, compare_function((function_id)f));
}

/* Outcome of a 3D check on one image. */
typedef enum {
    CHECK_3D_OK = 0,
    CHECK_3D_CALL_FAILED,
    CHECK_3D_TOPOLOGY,
    CHECK_3D_SYMMETRY
} check_3d;

static int is_symmetric(function_id f)
{
    return f == MK3 || f == CK3A || f == SK3;
}

/* pink26's f, without inhibit, commutes with the symmetry s on binary (steps fixed). */
static int commutes(function_id f, const p26_image *binary, int steps, p26_test_symmetry s)
{
    p26_image *image_of_binary = p26_test_transform(binary, s);
    p26_image *thinned = NULL, *thinned_image = NULL, *image_of_thinned = NULL;
    int same = image_of_binary != NULL && run_pink26(f, binary, steps, NULL, &thinned) == P26_OK &&
               run_pink26(f, image_of_binary, steps, NULL, &thinned_image) == P26_OK &&
               (image_of_thinned = p26_test_transform(thinned, s)) != NULL &&
               p26_test_same_bytes(image_of_thinned, thinned_image);
    p26_image_free(image_of_thinned);
    p26_image_free(thinned_image);
    p26_image_free(thinned);
    p26_image_free(image_of_binary);
    return same;
}

/* The interior of the original's result (frame removed), as a pink26 image; NULL on failure. */
static p26_image *pink_interior(const comparison *c)
{
    const p26_index shape[3] = {c->ds, c->cs, c->rs};
    p26_image *interior = NULL;
    if (p26_image_alloc(3, shape, P26_U8, &interior) != P26_OK)
        return NULL;
    uint8_t *data = interior->data;
    p26_index i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++)
                data[i] = UCHARDATA(c->object)[framed_index(c, x, y, z)] != 0;
    return interior;
}

/*
 * One 3D image: pink26's result keeps the topology of the object (signature,
 * 26 / 6, Euler) and, for the symmetric functions without inhibit, commutes
 * with x <-> y and the x and z mirrors; *identical is 1 when it also equals
 * Pink's result pixel for pixel (information only); *differs_pink_right is 1
 * when it differs from Pink's result although Pink's result has the topology
 * of the object (information only).
 */
static check_3d check_3d_once(function_id f, double density, int steps, int with_inhibit,
                              int *identical, int *differs_pink_right)
{
    static const p26_test_symmetry symmetries[3] = {P26_TEST_SWAP_XY, P26_TEST_MIRROR_X,
                                                    P26_TEST_MIRROR_Z};
    comparison c = {0};
    check_3d result = CHECK_3D_CALL_FAILED;
    *identical = 0;
    *differs_pink_right = 0;
    if (prepare_comparison(&c, f, density) &&
        run_pink26(f, c.binary, steps, with_inhibit ? c.inhibit : NULL, &c.result) == P26_OK &&
        run_original_quietly(f, c.object, (int32_t)steps, with_inhibit ? c.pink_inhibit : NULL)) {
        *identical = count_mismatches(&c) == 0;
        p26_image *pink_result = pink_interior(&c);
        *differs_pink_right =
            !*identical && pink_result != NULL &&
            p26_topology_signature_equal(p26_topology_signature_of(c.binary, 26),
                                         p26_topology_signature_of(pink_result, 26));
        p26_image_free(pink_result);
        result = p26_is_subset(c.result, c.binary) &&
                         p26_topology_signature_equal(p26_topology_signature_of(c.binary, 26),
                                                      p26_topology_signature_of(c.result, 26))
                     ? CHECK_3D_OK
                     : CHECK_3D_TOPOLOGY;
        for (int s = 0; result == CHECK_3D_OK && is_symmetric(f) && !with_inhibit && s < 3; s++)
            if (!commutes(f, c.binary, steps, symmetries[s]))
                result = CHECK_3D_SYMMETRY;
    }
    free_comparison(&c);
    return result;
}

/* Every density, step count and inhibit choice for the 3D function f; first failure, else 0. */
static check_3d check_3d_function(function_id f)
{
    int images = 0, identical_images = 0, differing_pink_right = 0;
    for (int d = 0; d < DENSITY_COUNT; d++)
        for (int s = 0; s < STEP_COUNT; s++)
            for (int with_inhibit = 0; with_inhibit <= 1; with_inhibit++)
                for (int n = 0; n < IMAGES_PER_CASE; n++) {
                    int identical = 0, differs_pink_right = 0;
                    const check_3d result =
                        check_3d_once(f, densities[d], step_counts[s], with_inhibit, &identical,
                                      &differs_pink_right);
                    if (result != CHECK_3D_OK) {
                        printf("(%s, density %.2f, nsteps %d, inhibit %d, image %d) ",
                               function_names[f], densities[d], step_counts[s], with_inhibit, n);
                        return result;
                    }
                    images++;
                    identical_images += identical;
                    differing_pink_right += differs_pink_right;
                }
    printf("\n  %s: %d of %d images identical to Pink; differs from Pink although Pink's "
           "topology is right: %d / %d (information)",
           function_names[f], identical_images, images, differing_pink_right, images);
    return CHECK_3D_OK;
}

/*
 * 3D: pink26 corrects three defects of Pink's lskelpar3d.c (see
 * pink26/parallel_skeleton.h), so pixel equality with Pink no longer holds.
 * The oracle checks instead what the correction guarantees (topology on every
 * image, symmetry) and prints how often pink26 still gives Pink's result.
 */
MU_TEST(critical_kernels_3d_keep_topology_and_symmetry)
{
    for (int f = MK3; f <= SK3; f++)
        mu_assert_i64_eq(CHECK_3D_OK, check_3d_function((function_id)f));
    printf("\n");
}

MU_TEST(zhang_wang_and_guo_hall_match_pink)
{
    for (int f = ZHANG_WANG; f <= GUO_HALL_3; f++)
        mu_assert_i64_eq(0, compare_function((function_id)f));
}

MU_TEST_SUITE(oracle_parallel_skeleton_suite)
{
    MU_RUN_TEST(critical_kernels_2d_match_pink);
    MU_RUN_TEST(critical_kernels_3d_keep_topology_and_symmetry);
    MU_RUN_TEST(zhang_wang_and_guo_hall_match_pink);
}

int main(void)
{
    MU_RUN_SUITE(oracle_parallel_skeleton_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

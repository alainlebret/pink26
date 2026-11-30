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
 * Differential tests of the grayscale homotopic operators
 * (pink26/grayscale.h) against the original Pink (vendored, frozen copy in
 * tests/oracle/pink_ref), on pseudo-random images.
 *
 * The original gets a copy of the same image (no frame: pink26 adds none,
 * see pink26/grayscale.h) and a copy of the same condition image, or NULL
 * when pink26 gets NULL (pink26 then gives Pink a constant condition, which
 * must give the same result).
 *
 * Two modes:
 *   - thinning, thickening and homotopic kernel (2D and 3D, every accepted
 *     connectivity, nitermax 1, 3 and -1, with and without condition):
 *     pink26 runs Pink's code unchanged, and the results must be equal
 *     pixel for pixel;
 *   - lambda-kernel: pink26 corrects a proved defect of Pink's llambdakern
 *     (see pink26/grayscale.h and the "pink26: fix" mark in
 *     src/legacy/llambdakern.c), so its results differ from Pink's. The test
 *     asserts instead the properties the correction guarantees: the result
 *     is at most the input, the border and the points the condition freezes
 *     are unchanged, no destructible point above the condition is left off
 *     the border, and for
 *     lambda = 0 every section keeps its topology. The number of images
 *     where pink26 gives Pink's result, where Pink leaves destructible
 *     points, and where a point goes below its condition (allowed, see
 *     pink26/grayscale.h), is printed for information only.
 *
 * Images: two kinds, the five levels {0, 64, 128, 192, 255} (many plateaus)
 * and uniform values in [0, 255].
 *
 * Two tests keep the proofs of the defect on the frozen Pink, on the
 * smallest inputs found for its two cases (a minimum at the level of the
 * condition; points cut off the minima by frozen points), with their points
 * off the border; one pink26 fix covers both.
 *
 * Linking and naming: as in test_oracle_skeleton.c, the vendored Pink is
 * renamed pinkref_*; the prefix header comes after the pink26 headers.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pink26/grayscale.h>
#include <pink26/image.h>
#include "p26_gray_topology.h"
#include "p26_test_helpers.h"

/* From here on, Pink names mean the frozen original (pinkref_*). */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mcimage.h"
#include "lhtkern.h"
#include "lhtkern3d.h"
#include "llambdakern.h"

enum { RANDOM_SEED = 26 };

/* Sizes: rs x cs in 2D, rs x cs x ds in 3D. */
enum {
    ROW_SIZE_2D = 30,
    COLUMN_SIZE_2D = 26,
    ROW_SIZE_3D = 14,
    COLUMN_SIZE_3D = 12,
    DEPTH_3D = 10
};

#define STEP_COUNT 3
static const int step_counts[STEP_COUNT] = {1, 3, -1};

#define LAMBDA_COUNT 4
static const int lambdas[LAMBDA_COUNT] = {0, 10, 64, 255};

/* Images per case and image kind. */
enum { IMAGES_PER_CASE = 2, IMAGE_KINDS = 2 };

typedef enum { THINNING, THICKENING, KERNEL, LAMBDA_KERNEL } operator_id;

static const char *const operator_names[4] = {"thinning", "thickening", "kernel", "lambda-kernel"};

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

/* A pixel value of the given kind: 0 = five levels, 1 = uniform. */
static uint8_t random_value(int kind)
{
    static const uint8_t levels[5] = {0, 64, 128, 192, 255};
    return kind == 0 ? levels[rng_next() % 5] : (uint8_t)(rng_next() >> 56);
}

/* One operator call. */
typedef struct {
    operator_id op;
    int ndim;
    int connectivity;
    int steps;  /* thinning, thickening */
    int lambda; /* lambda-kernel */
} operation;

static p26_status run_pink26(const operation *o, const p26_image *image, const p26_image *condition,
                             p26_image **out)
{
    switch (o->op) {
    case THINNING:
        return p26_gray_homotopic_thinning(image, o->connectivity, condition, o->steps, out);
    case THICKENING:
        return p26_gray_homotopic_thickening(image, o->connectivity, condition, o->steps, out);
    case KERNEL:
        return p26_gray_homotopic_kernel(image, o->connectivity, condition, out);
    default:
        return p26_gray_lambda_kernel(image, o->connectivity, o->lambda, condition, out);
    }
}

/* Runs the original on its copies, in place; Pink's return value. */
static int32_t run_original(const operation *o, struct xvimage *image, struct xvimage *condition)
{
    const int is_3d = o->ndim == 3;
    switch (o->op) {
    case THINNING:
        return is_3d ? lhthindelta3d(image, condition, o->steps, o->connectivity)
                     : lhthindelta(image, condition, o->steps, o->connectivity);
    case THICKENING:
        return is_3d ? lhthickdelta3d(image, condition, o->steps, o->connectivity)
                     : lhthickdelta(image, condition, o->steps, o->connectivity);
    case KERNEL:
        return is_3d ? mctopo3d_lhtkern3d(image, condition, o->connectivity)
                     : lhtkern(image, condition, o->connectivity);
    default:
        /*
         * condition is NULL in the cases without condition: Pink then
         * allocates its own condition image and leaks it, which is harmless
         * here (the oracle is not built with LSan).
         */
        return llambdakern(image, condition, o->connectivity, o->lambda);
    }
}

/* Everything one comparison allocates. */
typedef struct {
    p26_index rs, cs, ds;                        /* sizes */
    p26_image *image;                            /* pink26 input */
    p26_image *condition;                        /* pink26 condition */
    p26_image *result;                           /* pink26 result */
    p26_image *pink_result;                      /* the original's result */
    struct xvimage *pink_image, *pink_condition; /* original: copies, modified in place */
} comparison;

static void free_comparison(comparison *c)
{
    p26_image_free(c->image);
    p26_image_free(c->condition);
    p26_image_free(c->result);
    p26_image_free(c->pink_result);
    if (c->pink_image != NULL)
        freeimage(c->pink_image);
    if (c->pink_condition != NULL)
        freeimage(c->pink_condition);
}

static p26_index point_count(const comparison *c)
{
    return c->rs * c->cs * c->ds;
}

/* Allocates and fills the images of one comparison; 0 on failure. */
static int prepare_comparison(comparison *c, int ndim, int kind)
{
    c->rs = ndim == 2 ? ROW_SIZE_2D : ROW_SIZE_3D;
    c->cs = ndim == 2 ? COLUMN_SIZE_2D : COLUMN_SIZE_3D;
    c->ds = ndim == 2 ? 1 : DEPTH_3D;
    const p26_index shape_2d[2] = {c->cs, c->rs};
    const p26_index shape_3d[3] = {c->ds, c->cs, c->rs};
    const p26_index *shape = ndim == 2 ? shape_2d : shape_3d;
    c->pink_image = allocimage(NULL, c->rs, c->cs, c->ds, VFF_TYP_1_BYTE);
    c->pink_condition = allocimage(NULL, c->rs, c->cs, c->ds, VFF_TYP_1_BYTE);
    if (c->pink_image == NULL || c->pink_condition == NULL ||
        p26_image_alloc(ndim, shape, P26_U8, &c->image) != P26_OK ||
        p26_image_alloc(ndim, shape, P26_U8, &c->condition) != P26_OK ||
        p26_image_alloc(ndim, shape, P26_U8, &c->pink_result) != P26_OK)
        return 0;
    uint8_t *image = c->image->data;
    uint8_t *condition = c->condition->data;
    for (p26_index i = 0; i < point_count(c); i++) {
        image[i] = random_value(kind);
        condition[i] = random_value(kind);
    }
    memcpy(UCHARDATA(c->pink_image), image, (size_t)point_count(c));
    memcpy(UCHARDATA(c->pink_condition), condition, (size_t)point_count(c));
    return 1;
}

/* Runs both on one random image; fills c->result and c->pink_result. 0 if a call fails. */
static int run_both(comparison *c, const operation *o, int kind, int with_condition)
{
    if (!prepare_comparison(c, o->ndim, kind) ||
        run_pink26(o, c->image, with_condition ? c->condition : NULL, &c->result) != P26_OK ||
        !run_original(o, c->pink_image, with_condition ? c->pink_condition : NULL))
        return 0;
    memcpy(c->pink_result->data, UCHARDATA(c->pink_image), (size_t)point_count(c));
    return 1;
}

/* Pixels where the two results differ. */
static long count_mismatches(const comparison *c)
{
    long mismatches = 0;
    const uint8_t *ours = c->result->data;
    const uint8_t *theirs = c->pink_result->data;
    for (p26_index i = 0; i < point_count(c); i++)
        mismatches += ours[i] != theirs[i];
    return mismatches;
}

/* Mismatching pixels on one image; -1 if a call fails. */
static long compare_once(const operation *o, int kind, int with_condition)
{
    comparison c = {0};
    const long mismatches = run_both(&c, o, kind, with_condition) ? count_mismatches(&c) : -1;
    free_comparison(&c);
    return mismatches;
}

/* Every image kind, condition choice and image for o; first nonzero count, else 0. */
static long compare_operation(const operation *o)
{
    for (int kind = 0; kind < IMAGE_KINDS; kind++)
        for (int with_condition = 0; with_condition <= 1; with_condition++)
            for (int n = 0; n < IMAGES_PER_CASE; n++) {
                const long mismatches = compare_once(o, kind, with_condition);
                if (mismatches != 0) {
                    printf("(%s, %dD, connectivity %d, nitermax %d, kind %d, condition %d, "
                           "image %d) ",
                           operator_names[o->op], o->ndim, o->connectivity, o->steps, kind,
                           with_condition, n);
                    return mismatches;
                }
            }
    return 0;
}

#define HOMOTOPIC_CASES 4
static const int case_ndim[HOMOTOPIC_CASES] = {2, 2, 3, 3};
static const int case_connectivity[HOMOTOPIC_CASES] = {4, 8, 6, 26};

MU_TEST(thinning_and_thickening_match_pink)
{
    for (int op = THINNING; op <= THICKENING; op++)
        for (int c = 0; c < HOMOTOPIC_CASES; c++)
            for (int s = 0; s < STEP_COUNT; s++) {
                const operation o = {(operator_id)op, case_ndim[c], case_connectivity[c],
                                     step_counts[s], 0};
                mu_assert_i64_eq(0, compare_operation(&o));
            }
}

MU_TEST(homotopic_kernel_matches_pink)
{
    for (int c = 0; c < HOMOTOPIC_CASES; c++) {
        const operation o = {KERNEL, case_ndim[c], case_connectivity[c], -1, 0};
        mu_assert_i64_eq(0, compare_operation(&o));
    }
}

/* Outcome of a lambda-kernel check on one image. */
typedef enum {
    LAMBDA_OK = 0,
    LAMBDA_CALL_FAILED,
    LAMBDA_BORDER_CHANGED,
    LAMBDA_RAISED,
    LAMBDA_FROZEN_POINT_MODIFIED,
    LAMBDA_DESTRUCTIBLE_LEFT,
    LAMBDA_TOPOLOGY_CHANGED
} lambda_check;

/* Information gathered over the images of the lambda-kernel. */
typedef struct {
    int images;
    int identical;            /* pink26 gives Pink's result */
    int pink_destructible;    /* Pink leaves a destructible point above the condition */
    int below_condition;      /* pink26 lowers a point below its condition */
    int pink_below_condition; /* Pink does */
} lambda_counts;

/* 1 if some point of result with image > condition ends below condition. */
static int goes_below_condition(const p26_image *image, const p26_image *condition,
                                const p26_image *result)
{
    const uint8_t *f = image->data, *g = condition->data, *r = result->data;
    for (p26_index i = 0; i < p26_rs(image) * p26_cs(image) * p26_ds(image); i++)
        if (f[i] > g[i] && r[i] < g[i])
            return 1;
    return 0;
}

/* 1 if the point of index i lies on the border of the images of c (2D). */
static int on_border(const comparison *c, p26_index i)
{
    const p26_index x = i % c->rs, y = i / c->rs;
    return x == 0 || x == c->rs - 1 || y == 0 || y == c->cs - 1;
}

/* The properties pink26's lambda-kernel guarantees, on c (computed by run_both). */
static lambda_check check_lambda_properties(const comparison *c, int lambda, int with_condition)
{
    const p26_image *condition = with_condition ? c->condition : NULL;
    const uint8_t *f = c->image->data, *r = c->result->data;
    const uint8_t *g = with_condition ? c->condition->data : NULL;
    for (p26_index i = 0; i < point_count(c); i++) {
        if (on_border(c, i) && r[i] != f[i])
            return LAMBDA_BORDER_CHANGED;
        if (r[i] > f[i])
            return LAMBDA_RAISED;
        if (g != NULL && g[i] >= f[i] && r[i] != f[i])
            return LAMBDA_FROZEN_POINT_MODIFIED;
    }
    if (p26_count_destructible(c->result, 4, condition) != 0)
        return LAMBDA_DESTRUCTIBLE_LEFT;
    if (lambda == 0 && !p26_sections_have_same_topology(c->image, c->result, 4))
        return LAMBDA_TOPOLOGY_CHANGED;
    return LAMBDA_OK;
}

static lambda_check check_lambda_once(int lambda, int kind, int with_condition,
                                      lambda_counts *counts)
{
    const operation o = {LAMBDA_KERNEL, 2, 4, -1, lambda};
    comparison c = {0};
    lambda_check result = run_both(&c, &o, kind, with_condition)
                              ? check_lambda_properties(&c, lambda, with_condition)
                              : LAMBDA_CALL_FAILED;
    if (result == LAMBDA_OK) {
        const p26_image *condition = with_condition ? c.condition : NULL;
        counts->images++;
        counts->identical += count_mismatches(&c) == 0;
        counts->pink_destructible += p26_count_destructible(c.pink_result, 4, condition) != 0;
        counts->below_condition +=
            with_condition && goes_below_condition(c.image, c.condition, c.result);
        counts->pink_below_condition +=
            with_condition && goes_below_condition(c.image, c.condition, c.pink_result);
    }
    free_comparison(&c);
    return result;
}

/*
 * pink26 corrects the seeding of Pink's llambdakern (see pink26/grayscale.h),
 * so pixel equality with Pink no longer holds: the oracle checks what the
 * correction guarantees and prints how often pink26 still gives Pink's
 * result.
 */
MU_TEST(lambda_kernel_keeps_its_properties)
{
    lambda_counts counts = {0};
    for (int l = 0; l < LAMBDA_COUNT; l++)
        for (int kind = 0; kind < IMAGE_KINDS; kind++)
            for (int with_condition = 0; with_condition <= 1; with_condition++)
                for (int n = 0; n < 2 * IMAGES_PER_CASE; n++) {
                    const lambda_check result =
                        check_lambda_once(lambdas[l], kind, with_condition, &counts);
                    if (result != LAMBDA_OK)
                        printf("(lambda %d, kind %d, condition %d, image %d) ", lambdas[l], kind,
                               with_condition, n);
                    mu_assert_i64_eq(LAMBDA_OK, result);
                }
    printf("\n  llambdakern: %d of %d images identical to Pink; Pink leaves destructible points "
           "on %d; below the condition: pink26 %d, Pink %d (information)\n",
           counts.identical, counts.images, counts.pink_destructible, counts.below_condition,
           counts.pink_below_condition);
}

/* A U8 2D image of rs x cs with the given values (row after row); NULL on failure. */
static p26_image *image_2d(p26_index rs, p26_index cs, const uint8_t *values)
{
    const p26_index shape[2] = {cs, rs};
    p26_image *img = NULL;
    if (p26_image_alloc(2, shape, P26_U8, &img) != P26_OK)
        return NULL;
    memcpy(img->data, values, (size_t)(rs * cs));
    return img;
}

/* A Pink copy of img (U8, 2D); NULL on failure. */
static struct xvimage *pink_copy(const p26_image *img)
{
    struct xvimage *copy = allocimage(NULL, p26_rs(img), p26_cs(img), 1, VFF_TYP_1_BYTE);
    if (copy != NULL)
        memcpy(UCHARDATA(copy), img->data, (size_t)(p26_rs(img) * p26_cs(img)));
    return copy;
}

/*
 * The defect of Pink's llambdakern, on the smallest input (3 x 3, a single
 * point off the border): the centre and its right neighbour, on the
 * border, at 40 on a background at 0; lambda = 0, no condition. The
 * background at 0 is the only minimum, at the level of the (null)
 * condition, so Pink's queue starts empty and the centre, destructible,
 * stays at 40. pink26 lowers it to 0 (the border point stays at 40).
 */
MU_TEST(pink_lambda_kernel_misses_minima_at_condition_level)
{
    static const uint8_t values[9] = {0, 0, 0, 0, 40, 40, 0, 0, 0};
    p26_image *image = image_2d(3, 3, values), *theirs = image_2d(3, 3, values), *ours = NULL;
    mu_assert(image != NULL && theirs != NULL, "allocation failed");
    struct xvimage *pink = pink_copy(image);
    mu_assert(pink != NULL, "allocation failed");
    /* NULL: Pink leaks the condition image it allocates (harmless, no LSan in the oracle) */
    mu_assert(llambdakern(pink, NULL, 4, 0) == 1, "Pink's llambdakern failed");
    memcpy(theirs->data, UCHARDATA(pink), 9);
    mu_assert_i64_eq(1, p26_count_destructible(theirs, 4, NULL));
    mu_assert(memcmp(theirs->data, values, 9) == 0, "Pink changes nothing");

    mu_assert_status(P26_OK, p26_gray_lambda_kernel(image, 4, 0, NULL, &ours));
    mu_assert_i64_eq(0, p26_count_destructible(ours, 4, NULL));
    const uint8_t *result = ours->data;
    mu_assert_i64_eq(0, result[4]);
    mu_assert_i64_eq(40, result[5]);
    freeimage(pink);
    p26_image_free(ours);
    p26_image_free(theirs);
    p26_image_free(image);
}

/*
 * The second defect of Pink's llambdakern: its queue grows only from the
 * minima, through the points it lowers. In this 4 x 3 image (lambda = 0),
 * the point (1, 1) at 200, off the border, is destructible and above its
 * condition, but the only minimum (the 0 at (3, 2)) has a single neighbour
 * off the border, (2, 1), which the condition freezes (G >= F): Pink never
 * reaches (1, 1), even when it starts from the minima at the level of the
 * condition (checked on a scratch variant of the admitted code). pink26
 * also seeds every lambda-destructible point above the condition ([CBB01]
 * appendix B) and lowers it to 100.
 */
MU_TEST(pink_lambda_kernel_misses_points_cut_off_by_the_condition)
{
    static const uint8_t f_values[12] = {200, 100, 100, 100, 200, 200, 100, 200, 200, 200, 100, 0};
    static const uint8_t g_values[12] = {100, 0, 100, 100, 0, 0, 100, 0, 200, 200, 200, 0};
    p26_image *f = image_2d(4, 3, f_values), *g = image_2d(4, 3, g_values);
    p26_image *theirs = image_2d(4, 3, f_values), *ours = NULL;
    mu_assert(f != NULL && g != NULL && theirs != NULL, "allocation failed");
    struct xvimage *pink = pink_copy(f), *pink_condition = pink_copy(g);
    mu_assert(pink != NULL && pink_condition != NULL, "allocation failed");
    mu_assert(llambdakern(pink, pink_condition, 4, 0) == 1, "Pink's llambdakern failed");
    memcpy(theirs->data, UCHARDATA(pink), 12);
    mu_assert(memcmp(theirs->data, f_values, 12) == 0, "Pink changes nothing");
    mu_assert_i64_eq(1, p26_count_destructible(theirs, 4, g));

    mu_assert_status(P26_OK, p26_gray_lambda_kernel(f, 4, 0, g, &ours));
    mu_assert_i64_eq(100, ((uint8_t *)ours->data)[4 * 1 + 1]);
    mu_assert_i64_eq(0, p26_count_destructible(ours, 4, g));
    freeimage(pink_condition);
    freeimage(pink);
    p26_image_free(ours);
    p26_image_free(theirs);
    p26_image_free(g);
    p26_image_free(f);
}

MU_TEST_SUITE(oracle_grayscale_suite)
{
    MU_RUN_TEST(thinning_and_thickening_match_pink);
    MU_RUN_TEST(homotopic_kernel_matches_pink);
    MU_RUN_TEST(lambda_kernel_keeps_its_properties);
    MU_RUN_TEST(pink_lambda_kernel_misses_minima_at_condition_level);
    MU_RUN_TEST(pink_lambda_kernel_misses_points_cut_off_by_the_condition);
}

int main(void)
{
    MU_RUN_SUITE(oracle_grayscale_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

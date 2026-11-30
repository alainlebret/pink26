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
 * Tests of the grayscale homotopic operators (include/pink26/grayscale.h):
 * thinning, thickening, homotopic kernel and lambda-kernel.
 *
 * The topology of the sections is checked by
 * p26_sections_have_same_topology() (tests/include/p26_gray_topology.h),
 * built on p26_topology_signature_of(), which is written independently of
 * the library. Pseudo-random images use the seed 26 and the five levels
 * {0, 64, 128, 192, 255}, which create many plateaus; sizes 24 x 20 in 2D
 * and 12 x 10 x 8 in 3D.
 */

#include <string.h>
#include <pink26/grayscale.h>
#include "p26_gray_topology.h"
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"
#include "p26_topology_signature.h"

enum { SEED = 26 };

enum { ROW_SIZE_2D = 24, COLUMN_SIZE_2D = 20, ROW_SIZE_3D = 12, COLUMN_SIZE_3D = 10, DEPTH_3D = 8 };

/* Random images per (operator, connectivity) case. */
enum { RANDOM_IMAGES = 4 };

#define LEVEL_COUNT 5
static const uint8_t levels[LEVEL_COUNT] = {0, 64, 128, 192, 255};

/* Pink's limit on the number of points of the image (pink26/grayscale.h). */
#define SIZE_LIMIT_MESSAGE "Pink's grayscale homotopic operators handle at most 16777216 points"

/* ------------------------------------------------------------------ */
/* The operators                                                       */
/* ------------------------------------------------------------------ */

typedef enum { THINNING, THICKENING, KERNEL, LAMBDA_KERNEL } operator_id;

static const char *const operator_names[4] = {"thinning", "thickening", "kernel", "lambda-kernel"};

/* One operator call: lambda for the lambda-kernel, steps for thinning and thickening. */
typedef struct {
    operator_id op;
    int ndim;
    int connectivity;
    int lambda;
    int steps;
} operation;

static p26_status apply(const operation *o, const p26_image *image, const p26_image *condition,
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

/* The result of o, NULL on error. */
static p26_image *result_of(const operation *o, const p26_image *image, const p26_image *condition)
{
    p26_image *out = NULL;
    (void)apply(o, image, condition, &out);
    return out;
}

/* Every accepted (dimension, connectivity) of the homotopic operators. */
#define HOMOTOPIC_CASES 4
static const int case_ndim[HOMOTOPIC_CASES] = {2, 2, 3, 3};
static const int case_connectivity[HOMOTOPIC_CASES] = {4, 8, 6, 26};

/* ------------------------------------------------------------------ */
/* Images                                                              */
/* ------------------------------------------------------------------ */

static p26_image *image_of_dimension(int ndim)
{
    return ndim == 2 ? p26_test_image_2d(ROW_SIZE_2D, COLUMN_SIZE_2D)
                     : p26_test_image_3d(ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D);
}

/* A random image on the five levels, or NULL. */
static p26_image *random_gray(int ndim, uint32_t *state)
{
    p26_image *img = image_of_dimension(ndim);
    for (p26_index i = 0; img != NULL && i < p26_test_pixel_count(img); i++)
        p26_test_pixels(img)[i] = levels[p26_test_random_next(state) % LEVEL_COUNT];
    return img;
}

/* A U8 image of the shape of img with every pixel at value, or NULL. */
static p26_image *constant_like(const p26_image *img, uint8_t value)
{
    p26_image *constant = img->ndim == 2 ? p26_test_image_2d(p26_rs(img), p26_cs(img))
                                         : p26_test_image_3d(p26_rs(img), p26_cs(img), p26_ds(img));
    if (constant != NULL)
        memset(constant->data, value, (size_t)p26_test_pixel_count(constant));
    return constant;
}

/* 1 if a <= b at every point. */
static int is_below(const p26_image *a, const p26_image *b)
{
    for (p26_index i = 0; i < p26_test_pixel_count(a); i++)
        if (p26_test_pixels(a)[i] > p26_test_pixels(b)[i])
            return 0;
    return 1;
}

/* Number of pixels of img at value. */
static p26_index count_value(const p26_image *img, uint8_t value)
{
    p26_index count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(img); i++)
        count += p26_test_pixels(img)[i] == value;
    return count;
}

/* 1 if the point of index i of img lies on the border of img (along z too in 3D). */
static int on_border(const p26_image *img, p26_index i)
{
    const p26_index rs = p26_rs(img), cs = p26_cs(img), ds = p26_ds(img);
    const p26_index x = i % rs, y = (i / rs) % cs, z = i / (rs * cs);
    const int z_border = img->ndim == 3 && (z == 0 || z == ds - 1);
    return x == 0 || x == rs - 1 || y == 0 || y == cs - 1 || z_border;
}

/* 1 if a and b have the same value at every point of the border. */
static int same_border(const p26_image *a, const p26_image *b)
{
    for (p26_index i = 0; i < p26_test_pixel_count(a); i++)
        if (on_border(a, i) && p26_test_pixels(a)[i] != p26_test_pixels(b)[i])
            return 0;
    return 1;
}

/* The connectivity of a binary object for the connectivity of the minima. */
static int object_connectivity(int connectivity)
{
    return connectivity == 4 ? 8 : connectivity == 8 ? 4 : connectivity == 6 ? 26 : 6;
}

/* ------------------------------------------------------------------ */
/* Checks on random images                                             */
/* ------------------------------------------------------------------ */

typedef enum {
    CHECK_OK = 0,
    CHECK_CALL_FAILED,
    CHECK_BORDER_MODIFIED,
    CHECK_NOT_BELOW_INPUT,
    CHECK_NOT_ABOVE_INPUT,
    CHECK_TOPOLOGY_CHANGED,
    CHECK_NOT_STABLE,
    CHECK_DESTRUCTIBLE_LEFT,
    CHECK_CONSTRUCTIBLE_LEFT,
    CHECK_CONDITION_POINT_MODIFIED,
    CHECK_BEYOND_CONDITION
} check_result;

/*
 * The border of the image is unchanged (Pink never modifies it), the result
 * is on the right side of the input (below it for the lowering operators,
 * above it for the thickening) and, unless o is a lambda-kernel with
 * lambda > 0, every section keeps its topology.
 */
static check_result check_side_and_topology(const operation *o, const p26_image *image,
                                            const p26_image *result)
{
    if (!same_border(image, result))
        return CHECK_BORDER_MODIFIED;
    if (o->op == THICKENING && !is_below(image, result))
        return CHECK_NOT_ABOVE_INPUT;
    if (o->op != THICKENING && !is_below(result, image))
        return CHECK_NOT_BELOW_INPUT;
    if ((o->op != LAMBDA_KERNEL || o->lambda == 0) &&
        !p26_sections_have_same_topology(image, result, o->connectivity))
        return CHECK_TOPOLOGY_CHANGED;
    return CHECK_OK;
}

/* Side and topology; until stability, a second call changes nothing. */
static check_result check_preserves_topology(const operation *o, const p26_image *image,
                                             uint32_t *state)
{
    (void)state;
    p26_image *once = result_of(o, image, NULL);
    check_result result =
        once != NULL ? check_side_and_topology(o, image, once) : CHECK_CALL_FAILED;
    if (result == CHECK_OK && o->steps < 0) {
        p26_image *again = result_of(o, once, NULL);
        result = again == NULL                      ? CHECK_CALL_FAILED
                 : p26_test_same_bytes(once, again) ? CHECK_OK
                                                    : CHECK_NOT_STABLE;
        p26_image_free(again);
    }
    p26_image_free(once);
    return result;
}

/* Side and topology, and no destructible (thickening: constructible) point is left. */
static check_result check_kernel(const operation *o, const p26_image *image, uint32_t *state)
{
    (void)state;
    p26_image *out = result_of(o, image, NULL);
    check_result result = out != NULL ? check_side_and_topology(o, image, out) : CHECK_CALL_FAILED;
    if (result == CHECK_OK && o->op == THICKENING &&
        p26_count_constructible(out, o->connectivity, NULL) != 0)
        result = CHECK_CONSTRUCTIBLE_LEFT;
    if (result == CHECK_OK && o->op != THICKENING &&
        p26_count_destructible(out, o->connectivity, NULL) != 0)
        result = CHECK_DESTRUCTIBLE_LEFT;
    p26_image_free(out);
    return result;
}

/*
 * With a random condition (which exceeds the image in places): the points
 * the condition freezes are unchanged and no other point passes the
 * condition (lower bound; upper bound for the thickening). The
 * lambda-kernel may lower a selected point below its condition (see
 * pink26/grayscale.h): for it, the frozen points are checked, and no
 * destructible point above the condition may be left.
 */
static check_result check_condition(const operation *o, const p26_image *image, uint32_t *state)
{
    p26_image *condition = random_gray(o->ndim, state);
    p26_image *out = condition != NULL ? result_of(o, image, condition) : NULL;
    check_result result = out != NULL ? check_side_and_topology(o, image, out) : CHECK_CALL_FAILED;
    const int raising = o->op == THICKENING;
    for (p26_index i = 0; result == CHECK_OK && i < p26_test_pixel_count(image); i++) {
        const int f = p26_test_pixels(image)[i];
        const int g = p26_test_pixels(condition)[i];
        const int r = p26_test_pixels(out)[i];
        const int frozen = raising ? g <= f : g >= f;
        if (frozen && r != f)
            result = CHECK_CONDITION_POINT_MODIFIED;
        else if (!frozen && o->op != LAMBDA_KERNEL && (raising ? r > g : r < g))
            result = CHECK_BEYOND_CONDITION;
    }
    if (result == CHECK_OK && o->op == LAMBDA_KERNEL &&
        p26_count_destructible(out, o->connectivity, condition) != 0)
        result = CHECK_DESTRUCTIBLE_LEFT;
    p26_image_free(out);
    p26_image_free(condition);
    return result;
}

typedef check_result (*image_check)(const operation *, const p26_image *, uint32_t *);

/* Runs check on RANDOM_IMAGES random images; the first failure, else CHECK_OK. */
static check_result check_random(image_check check, const operation *o)
{
    uint32_t state = SEED;
    for (int n = 0; n < RANDOM_IMAGES; n++) {
        p26_image *image = random_gray(o->ndim, &state);
        const check_result result = image != NULL ? check(o, image, &state) : CHECK_CALL_FAILED;
        p26_image_free(image);
        if (result != CHECK_OK) {
            printf("(%s, %dD, connectivity %d, lambda %d, steps %d, image %d) ",
                   operator_names[o->op], o->ndim, o->connectivity, o->lambda, o->steps, n);
            return result;
        }
    }
    return CHECK_OK;
}

/* check_random() for op with every accepted connectivity, 2D and 3D. */
static check_result check_every_case(image_check check, operator_id op, int steps)
{
    for (int c = 0; c < HOMOTOPIC_CASES; c++) {
        const operation o = {op, case_ndim[c], case_connectivity[c], 0, steps};
        const check_result result = check_random(check, &o);
        if (result != CHECK_OK)
            return result;
    }
    return CHECK_OK;
}

/* The 2D lambda-kernel (connectivity 4) with lambda. */
static operation lambda_kernel(int lambda)
{
    const operation o = {LAMBDA_KERNEL, 2, 4, lambda, 0};
    return o;
}

/* ------------------------------------------------------------------ */
/* Tests on random images                                              */
/* ------------------------------------------------------------------ */

MU_TEST(thinning_preserves_section_topology)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_preserves_topology, THINNING, 1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_preserves_topology, THINNING, 3));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_preserves_topology, THINNING, -1));
}

MU_TEST(thickening_preserves_section_topology)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_preserves_topology, THICKENING, 1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_preserves_topology, THICKENING, 3));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_preserves_topology, THICKENING, -1));
}

/*
 * The kernels and the thinning until stability leave no destructible point
 * (the definition of a lower homotopic kernel, [CBB01] section 4.1); the
 * thickening until stability leaves no constructible point. Only the points
 * off the border are counted: Pink never modifies the border. The
 * lambda-kernel with lambda = 0 is a homotopic kernel too: on Pink's
 * llambdakern, which never started from the minima at the level of the
 * condition, destructible points remained (see pink26/grayscale.h). The
 * lambda-kernel may go below its condition: no test asserts the contrary.
 */
MU_TEST(kernel_has_no_destructible_point)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_kernel, KERNEL, 0));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_kernel, THINNING, -1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_kernel, THICKENING, -1));
    const operation lambda_zero = lambda_kernel(0);
    mu_assert_i64_eq(CHECK_OK, check_random(check_kernel, &lambda_zero));
}

/* Vigilance point 3: the condition is a lower bound (upper bound for the thickening). */
MU_TEST(condition_is_respected)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_condition, THINNING, 1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_condition, THINNING, -1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_condition, THICKENING, 1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_condition, THICKENING, -1));
    mu_assert_i64_eq(CHECK_OK, check_every_case(check_condition, KERNEL, 0));
    const operation lambda_zero = lambda_kernel(0), lambda_64 = lambda_kernel(64);
    mu_assert_i64_eq(CHECK_OK, check_random(check_condition, &lambda_zero));
    mu_assert_i64_eq(CHECK_OK, check_random(check_condition, &lambda_64));
}

/* ------------------------------------------------------------------ */
/* Tests on chosen images                                              */
/* ------------------------------------------------------------------ */

/* img with the box [x0, x1] x [y0, y1] x [z0, z1] at value (the other pixels unchanged). */
static void set_box(p26_image *img, p26_index x0, p26_index x1, p26_index y0, p26_index y1,
                    p26_index z0, p26_index z1, uint8_t value)
{
    for (p26_index z = z0; z <= z1; z++)
        for (p26_index y = y0; y <= y1; y++)
            for (p26_index x = x0; x <= x1; x++)
                p26_test_pixels(img)[p26_test_index(img, x, y, z)] = value;
}

/*
 * A 3 x 3 bump of height 40 on a background at 0 is a peak region of
 * contrast 40: the lambda-kernel erases it for lambda >= 40 and keeps one
 * point at 40 otherwise. On Pink's llambdakern the bump did not change at
 * all (no minimum above the condition started the queue).
 */
MU_TEST(lambda_kernel_filters_low_contrast_peaks)
{
    static const int erasing[4] = {40, 41, 100, 255};
    static const int keeping[3] = {0, 1, 39};
    p26_image *bump = p26_test_image_2d(9, 9);
    p26_image *zero = p26_test_image_2d(9, 9);
    mu_assert(bump != NULL && zero != NULL, "allocation failed");
    set_box(bump, 3, 5, 3, 5, 0, 0, 40);
    for (int with_condition = 0; with_condition <= 1; with_condition++) {
        const p26_image *condition = with_condition ? zero : NULL;
        for (int k = 0; k < 7; k++) {
            const int lambda = k < 4 ? erasing[k] : keeping[k - 4];
            p26_image *out = NULL;
            mu_assert_status(P26_OK, p26_gray_lambda_kernel(bump, 4, lambda, condition, &out));
            mu_assert(is_below(out, bump), "the lambda-kernel never raises a point");
            mu_assert_i64_eq(k < 4 ? 0 : 1, count_value(out, 40));
            mu_assert_i64_eq(k < 4 ? 81 : 80, count_value(out, 0));
            p26_image_free(out);
        }
    }
    p26_image_free(zero);
    p26_image_free(bump);
}

/* A 4 x 3 U8 image with the given rows; NULL on failure. */
static p26_image *image_4x3(const uint8_t rows[3][4])
{
    p26_image *img = p26_test_image_2d(4, 3);
    for (p26_index y = 0; img != NULL && y < 3; y++)
        for (p26_index x = 0; x < 4; x++)
            p26_test_pixels(img)[p26_test_index(img, x, y, 0)] = rows[y][x];
    return img;
}

/*
 * The lambda-kernel lowers lambda-destructible points until stability
 * ([CBB01] appendix B), those above the condition (Pink's lambdaskel
 * documentation). Pink's llambdakern grew its queue only from the minima:
 * the point (1, 1) at 200, destructible, is cut off from the only minimum
 * (the 0 at (3, 2)) by the point (2, 1), frozen by the condition (G >= F),
 * and by the border, and stayed at 200 (on the frozen Pink and before the
 * pink26 fix). The homotopic kernel lowers it to 100 too.
 */
MU_TEST(lambda_kernel_reaches_points_cut_off_by_the_condition)
{
    static const uint8_t f_rows[3][4] = {
        {200, 100, 100, 100}, {200, 200, 100, 200}, {200, 200, 100, 0}};
    static const uint8_t g_rows[3][4] = {{100, 0, 100, 100}, {0, 0, 100, 0}, {200, 200, 200, 0}};
    p26_image *f = image_4x3(f_rows), *g = image_4x3(g_rows);
    mu_assert(f != NULL && g != NULL, "allocation failed");
    mu_assert_i64_eq(1, p26_count_destructible(f, 4, g));
    p26_image *out = NULL;
    mu_assert_status(P26_OK, p26_gray_lambda_kernel(f, 4, 0, g, &out));
    mu_assert_i64_eq(0, p26_count_destructible(out, 4, g));
    mu_assert_i64_eq(100, p26_test_pixels(out)[p26_test_index(out, 1, 1, 0)]);
    mu_assert(p26_sections_have_same_topology(f, out, 4), "lambda = 0 keeps the topology");
    p26_image *kernel = NULL;
    mu_assert_status(P26_OK, p26_gray_homotopic_kernel(f, 4, g, &kernel));
    mu_assert_i64_eq(100, p26_test_pixels(kernel)[p26_test_index(kernel, 1, 1, 0)]);
    p26_image_free(kernel);
    p26_image_free(out);
    p26_image_free(g);
    p26_image_free(f);
}

/* 1 if out is 0/1 and has the binary topology of image, for the object of connectivity. */
static int behaves_like_binary(const p26_image *image, const p26_image *out, int connectivity)
{
    const int object = object_connectivity(connectivity);
    return p26_test_is_zero_one(out) &&
           p26_topology_signature_equal(p26_topology_signature_of(image, object),
                                        p26_topology_signature_of(out, object));
}

/*
 * Vigilance point 1: the connectivity is that of the minima. On a 0/1
 * image, connectivity 4 thins like a binary 8-connected object on a
 * 4-connected background, connectivity 8 like a 4-connected object.
 */
MU_TEST(binary_input_behaves_like_binary_thinning)
{
    uint32_t state = SEED;
    static const operator_id ops[3] = {THINNING, THICKENING, KERNEL};
    for (int c = 0; c < HOMOTOPIC_CASES; c++)
        for (int n = 0; n < RANDOM_IMAGES; n++) {
            p26_image *image = image_of_dimension(case_ndim[c]);
            mu_assert(image != NULL, "allocation failed");
            p26_test_fill_random(image, &state, 50);
            for (int k = 0; k < 4; k++) {
                const int is_lambda = k == 3;
                if (is_lambda && case_connectivity[c] != 4)
                    continue;
                const operation o = {is_lambda ? LAMBDA_KERNEL : ops[k], case_ndim[c],
                                     case_connectivity[c], 0, -1};
                p26_image *out = result_of(&o, image, NULL);
                mu_assert(out != NULL, "the operator failed");
                if (!behaves_like_binary(image, out, case_connectivity[c]))
                    printf("(%s, connectivity %d, image %d) ", operator_names[o.op],
                           case_connectivity[c], n);
                mu_assert(behaves_like_binary(image, out, case_connectivity[c]),
                          "0/1 output with the binary topology");
                mu_assert(same_border(image, out), "the border is never modified");
                p26_image_free(out);
            }
            p26_image_free(image);
        }

    /* Two pixels touching by a corner: one 8-connected object, two 4-connected ones. */
    p26_image *diagonal = p26_test_image_2d(6, 6);
    mu_assert(diagonal != NULL, "allocation failed");
    p26_test_pixels(diagonal)[p26_test_index(diagonal, 2, 2, 0)] = 1;
    p26_test_pixels(diagonal)[p26_test_index(diagonal, 3, 3, 0)] = 1;
    for (int connectivity = 4; connectivity <= 8; connectivity += 4) {
        p26_image *out = NULL;
        mu_assert_status(P26_OK, p26_gray_homotopic_kernel(diagonal, connectivity, NULL, &out));
        mu_assert_i64_eq(connectivity == 4 ? 1 : 2, count_value(out, 1));
        p26_image_free(out);
    }
    p26_image_free(diagonal);
}

/* 1 if out is image on the border and value at every other point. */
static int border_kept_and_inside_at(const p26_image *image, const p26_image *out, uint8_t value)
{
    for (p26_index i = 0; i < p26_test_pixel_count(image); i++)
        if (p26_test_pixels(out)[i] != (on_border(image, i) ? p26_test_pixels(image)[i] : value))
            return 0;
    return 1;
}

/*
 * Border (pink26/grayscale.h): Pink never modifies a point on the border
 * of the image, and pink26 adds no frame. A box at 100 that fills the left
 * half of the image touches its side: its border points stay at 100, and
 * every other point of the box is lowered to 0 (the border part of the box
 * is connected and keeps the topology). The thickening raises every point
 * off the border to 100, and keeps the border points at 0 of the right
 * half. The lambda-kernel gives the kernel's result whatever lambda: the
 * points at 100 left are border points.
 */
MU_TEST(plateau_touching_border)
{
    for (int c = 0; c < HOMOTOPIC_CASES; c++) {
        const int ndim = case_ndim[c], connectivity = case_connectivity[c];
        p26_image *image = ndim == 2 ? p26_test_image_2d(12, 10) : p26_test_image_3d(8, 6, 5);
        mu_assert(image != NULL, "allocation failed");
        set_box(image, 0, p26_rs(image) / 2 - 1, 0, p26_cs(image) - 1, 0, p26_ds(image) - 1, 100);
        for (int k = 0; k < 3; k++) {
            const operation o = {k == 0   ? KERNEL
                                 : k == 1 ? THINNING
                                          : THICKENING,
                                 ndim, connectivity, 0, -1};
            p26_image *out = result_of(&o, image, NULL);
            mu_assert(out != NULL, "the operator failed");
            if (!border_kept_and_inside_at(image, out, o.op == THICKENING ? 100 : 0))
                printf("(%s, connectivity %d) ", operator_names[o.op], connectivity);
            mu_assert(border_kept_and_inside_at(image, out, o.op == THICKENING ? 100 : 0),
                      "border unchanged, every other point at 0 (100 for the thickening)");
            p26_image_free(out);
        }
        for (int lambda = 0; ndim == 2 && connectivity == 4 && lambda <= 100; lambda += 100) {
            p26_image *out = NULL;
            mu_assert_status(P26_OK, p26_gray_lambda_kernel(image, 4, lambda, NULL, &out));
            mu_assert(border_kept_and_inside_at(image, out, 0),
                      "the lambda-kernel keeps the border and lowers the rest of the box");
            p26_image_free(out);
        }
        p26_image_free(image);
    }
}

/*
 * The example of the final review of phase 1d: every row is
 * 10 50 100 200 100 50 10 (5 rows, connectivity 4). The column at 200 runs
 * from the top border to the bottom border and separates the two basins
 * at 10: the kernel, the thinning until stability and the lambda-kernel
 * with lambda = 0 keep it whole and lower the other points off the border
 * to 10. With a frame at level 0 around the image (pink26 before this
 * decision), the two basins met through the outside and the crest shrank
 * to one point.
 */
MU_TEST(crest_touching_border_is_kept)
{
    static const uint8_t row[7] = {10, 50, 100, 200, 100, 50, 10};
    p26_image *crest = p26_test_image_2d(7, 5);
    p26_image *expected = p26_test_image_2d(7, 5);
    mu_assert(crest != NULL && expected != NULL, "allocation failed");
    for (p26_index y = 0; y < 5; y++)
        for (p26_index x = 0; x < 7; x++) {
            const p26_index i = p26_test_index(crest, x, y, 0);
            p26_test_pixels(crest)[i] = row[x];
            p26_test_pixels(expected)[i] = on_border(crest, i) || x == 3 ? row[x] : 10;
        }
    const operation ops[3] = {{KERNEL, 2, 4, 0, -1}, {THINNING, 2, 4, 0, -1}, lambda_kernel(0)};
    for (int k = 0; k < 3; k++) {
        p26_image *out = result_of(&ops[k], crest, NULL);
        mu_assert(out != NULL, "the operator failed");
        if (!p26_test_same_bytes(out, expected))
            printf("(%s) ", operator_names[ops[k].op]);
        mu_assert(p26_test_same_bytes(out, expected), "the crest at 200 is kept whole");
        mu_assert_i64_eq(0, p26_count_destructible(out, 4, NULL));
        p26_image_free(out);
    }
    p26_image_free(expected);
    p26_image_free(crest);
}

/*
 * An image with no point off its border (at most 2 points along an axis)
 * is returned unchanged by every operator, and Pink reads nothing outside
 * it (make asan).
 */
MU_TEST(images_with_only_border_points_are_unchanged)
{
    static const p26_index sizes[6][3] = {{1, 1, 1}, {2, 1, 1}, {1, 2, 1},
                                          {2, 2, 1}, {5, 2, 1}, {2, 6, 1}};
    static const p26_index volumes[4][3] = {{1, 1, 1}, {2, 2, 2}, {4, 4, 2}, {3, 2, 5}};
    uint32_t state = SEED;
    for (int k = 0; k < 10; k++) {
        const int ndim = k < 6 ? 2 : 3;
        const p26_index *size = k < 6 ? sizes[k] : volumes[k - 6];
        p26_image *image = ndim == 2 ? p26_test_image_2d(size[0], size[1])
                                     : p26_test_image_3d(size[0], size[1], size[2]);
        mu_assert(image != NULL, "allocation failed");
        for (p26_index i = 0; i < p26_test_pixel_count(image); i++)
            p26_test_pixels(image)[i] = levels[p26_test_random_next(&state) % LEVEL_COUNT];
        for (int c = 0; c < HOMOTOPIC_CASES; c++) {
            if (case_ndim[c] != ndim)
                continue;
            for (int op = THINNING; op <= LAMBDA_KERNEL; op++) {
                if (op == LAMBDA_KERNEL && (ndim == 3 || case_connectivity[c] != 4))
                    continue;
                const operation o = {(operator_id)op, ndim, case_connectivity[c], 255, -1};
                p26_image *out = result_of(&o, image, NULL);
                mu_assert(out != NULL, "the operator failed");
                mu_assert(p26_test_same_bytes(out, image), "only border points: unchanged");
                p26_image_free(out);
            }
        }
        p26_image_free(image);
    }
}

/*
 * Vigilance point 4: a negative max_steps runs until stability, 0 returns
 * a copy, k > 0 runs k steps; the results are monotone in k.
 */
MU_TEST(max_steps_semantics)
{
    enum { MAX_CHECKED_STEPS = 8 };
    uint32_t state = SEED;
    for (int c = 0; c < HOMOTOPIC_CASES; c++)
        for (int k = 0; k < 2; k++) {
            const operator_id op = k == 0 ? THINNING : THICKENING;
            p26_image *image = random_gray(case_ndim[c], &state);
            mu_assert(image != NULL, "allocation failed");
            operation o = {op, case_ndim[c], case_connectivity[c], 0, 0};
            p26_image *copy = result_of(&o, image, NULL);
            mu_assert(copy != NULL && copy != image, "max_steps = 0 gives a new image");
            mu_assert(p26_test_same_bytes(copy, image), "max_steps = 0 gives a copy");
            p26_image *previous = copy;
            for (int steps = 1; steps <= MAX_CHECKED_STEPS; steps++) {
                o.steps = steps;
                p26_image *current = result_of(&o, image, NULL);
                mu_assert(current != NULL, "the operator failed");
                mu_assert(same_border(image, current), "the border is never modified");
                mu_assert(op == THINNING ? is_below(current, previous)
                                         : is_below(previous, current),
                          "the result after k + 1 steps is beyond the result after k steps");
                if (steps == 1)
                    mu_assert(!p26_test_same_bytes(current, image), "one step changes the image");
                p26_image_free(previous);
                previous = current;
            }
            p26_image_free(previous);
            o.steps = -1;
            p26_image *stable = result_of(&o, image, NULL);
            o.steps = -7;
            p26_image *negative = result_of(&o, image, NULL);
            o.steps = 1000;
            p26_image *many = result_of(&o, image, NULL);
            mu_assert(stable != NULL && negative != NULL && many != NULL, "the operator failed");
            mu_assert(p26_test_same_bytes(stable, negative), "every negative value is -1");
            mu_assert(p26_test_same_bytes(stable, many), "-1 runs until stability");
            p26_image_free(many);
            p26_image_free(negative);
            p26_image_free(stable);
            p26_image_free(image);
        }
}

/*
 * Vigilance point 5: Pink stores a point index on 24 bits. 4097 x 4096
 * (16781312 points) and 257 x 256 x 256 (16842752) are refused before Pink
 * (the descriptor wraps a single byte, so any read of the pixels would be
 * caught by ASan). 4096 x 4096 is exactly 2^24 points: accepted.
 */
MU_TEST(rejects_images_over_pink_size_limit)
{
    static uint8_t one_byte;
    const p26_index shape_2d[2] = {4096, 4097};
    const p26_index shape_3d[3] = {256, 256, 257};
    p26_image *huge_2d = NULL, *huge_3d = NULL;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape_2d, P26_U8, &one_byte, &huge_2d));
    mu_assert_status(P26_OK, p26_image_wrap(3, shape_3d, P26_U8, &one_byte, &huge_3d));
    for (int op = THINNING; op <= LAMBDA_KERNEL; op++)
        for (int steps = -1; steps <= 0; steps++) {
            const operation plane = {(operator_id)op, 2, 4, 10, steps};
            p26_image *out = NULL;
            mu_assert_status(P26_E_UNSUPPORTED, apply(&plane, huge_2d, NULL, &out));
            mu_assert_string_eq(SIZE_LIMIT_MESSAGE, p26_last_error());
            mu_assert(out == NULL, "*out must stay NULL on error");
            if (op == LAMBDA_KERNEL)
                continue;
            const operation volume = {(operator_id)op, 3, 26, 0, steps};
            mu_assert_status(P26_E_UNSUPPORTED, apply(&volume, huge_3d, NULL, &out));
            mu_assert_string_eq(SIZE_LIMIT_MESSAGE, p26_last_error());
            mu_assert(out == NULL, "*out must stay NULL on error");
        }
    p26_image_free(huge_3d);
    p26_image_free(huge_2d);

    p26_image *largest = p26_test_image_2d(4096, 4096);
    p26_image *out = NULL;
    mu_assert(largest != NULL, "allocation failed");
    mu_assert_status(P26_OK, p26_gray_homotopic_thinning(largest, 4, NULL, 0, &out));
    mu_assert(p26_test_same_bytes(largest, out), "zero steps give a copy");
    p26_image_free(out);
    p26_image_free(largest);
}

/* 1 if every pixel of img is 0 or 255. */
static int is_zero_255(const p26_image *img)
{
    return count_value(img, 0) + count_value(img, 255) == p26_test_pixel_count(img);
}

/*
 * Review focus 1: constant images (all 0, all 255) and 0/255 images give a
 * defined result; on all 0, every operator returns the image unchanged.
 */
MU_TEST(constant_images)
{
    uint32_t state = SEED;
    for (int ndim = 2; ndim <= 3; ndim++) {
        p26_image *shape = ndim == 2 ? p26_test_image_2d(7, 6) : p26_test_image_3d(5, 4, 6);
        mu_assert(shape != NULL, "allocation failed");
        p26_image *zeros = constant_like(shape, 0), *full = constant_like(shape, 255);
        p26_image *binary = constant_like(shape, 0);
        mu_assert(zeros != NULL && full != NULL && binary != NULL, "allocation failed");
        p26_test_fill_random(binary, &state, 50);
        for (p26_index i = 0; i < p26_test_pixel_count(binary); i++)
            p26_test_pixels(binary)[i] = p26_test_pixels(binary)[i] ? 255 : 0;
        const int connectivity = ndim == 2 ? 4 : 6;
        operation ops[5] = {{THINNING, ndim, connectivity, 0, -1},
                            {THICKENING, ndim, connectivity, 0, -1},
                            {KERNEL, ndim, connectivity, 0, 0},
                            {LAMBDA_KERNEL, ndim, connectivity, 0, 0},
                            {LAMBDA_KERNEL, ndim, connectivity, 255, 0}};
        const int op_count = ndim == 2 ? 5 : 3;
        for (int k = 0; k < op_count; k++) {
            p26_image *out = result_of(&ops[k], zeros, NULL);
            mu_assert(out != NULL && p26_test_same_bytes(out, zeros), "all 0 stays all 0");
            p26_image_free(out);

            out = result_of(&ops[k], full, NULL);
            mu_assert(out != NULL, "all 255 gives a result");
            mu_assert_i64_eq(CHECK_OK, check_side_and_topology(&ops[k], full, out));
            if (ops[k].op == THICKENING)
                mu_assert(p26_test_same_bytes(out, full), "nothing to raise on all 255");
            p26_image_free(out);

            out = result_of(&ops[k], binary, NULL);
            mu_assert(out != NULL, "a 0/255 image gives a result");
            mu_assert_i64_eq(CHECK_OK, check_side_and_topology(&ops[k], binary, out));
            mu_assert(is_zero_255(out), "a 0/255 image gives a 0/255 result");
            p26_image_free(out);
        }
        p26_image_free(binary);
        p26_image_free(full);
        p26_image_free(zeros);
        p26_image_free(shape);
    }
}

/* ------------------------------------------------------------------ */
/* Arguments                                                           */
/* ------------------------------------------------------------------ */

/* 1 if o fails with expected and leaves *out NULL. */
static int fails_with(p26_status expected, const operation *o, const p26_image *image,
                      const p26_image *condition)
{
    p26_image *out = NULL;
    const p26_status status = apply(o, image, condition, &out);
    if (out != NULL) {
        p26_image_free(out);
        return 0;
    }
    if (status != expected)
        printf("(%s, connectivity %d: %s, \"%s\") ", operator_names[o->op], o->connectivity,
               p26_status_name(status), p26_last_error());
    return status == expected;
}

MU_TEST(rejects_bad_arguments)
{
    p26_image *plane = p26_test_image_2d(6, 5);
    p26_image *volume = p26_test_image_3d(6, 5, 4);
    p26_image *floats = p26_test_image(2, 5, 6, 0, P26_F32);
    p26_image *condition_i32 = p26_test_image(2, 5, 6, 0, P26_I32);
    p26_image *condition_shape = p26_test_image_2d(5, 6);
    mu_assert(plane && volume && floats && condition_i32 && condition_shape, "allocation failed");

    /* connectivity of the homotopic operators: 4, 8 / 6, 26; 18 unsupported */
    static const int invalid_2d[5] = {0, 5, 6, 26, -4};
    static const int invalid_3d[5] = {0, 4, 8, 27, -6};
    for (int op = THINNING; op <= KERNEL; op++) {
        operation o = {(operator_id)op, 2, 4, 0, -1};
        for (int c = 0; c < 5; c++) {
            o.connectivity = invalid_2d[c];
            mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, NULL), "invalid 2D connectivity");
            o.connectivity = invalid_3d[c];
            mu_assert(fails_with(P26_E_INVALID_ARG, &o, volume, NULL), "invalid 3D connectivity");
        }
        o.connectivity = 18;
        mu_assert(fails_with(P26_E_UNSUPPORTED, &o, volume, NULL), "18 is unsupported");
        mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, NULL), "18 is invalid in 2D");

        /* images */
        o.connectivity = 4;
        mu_assert(fails_with(P26_E_TYPE, &o, floats, NULL), "image must be U8");
        mu_assert(fails_with(P26_E_TYPE, &o, plane, condition_i32), "condition must be U8");
        mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, condition_shape), "condition shape");
        mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, volume), "condition dimension");
        mu_assert(fails_with(P26_E_INVALID_ARG, &o, NULL, NULL), "image must not be NULL");
        mu_assert_status(P26_E_INVALID_ARG, apply(&o, plane, NULL, NULL));
    }

    /* the lambda-kernel: 2D, connectivity 4, lambda in [0, 255] */
    operation o = lambda_kernel(10);
    o.connectivity = 8;
    mu_assert(fails_with(P26_E_UNSUPPORTED, &o, plane, NULL), "8 is unsupported");
    mu_assert_string_eq("Pink's llambdakern implements 4-connected minima only", p26_last_error());
    for (int c = 0; c < 5; c++) {
        o.connectivity = invalid_2d[c];
        mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, NULL), "invalid 2D connectivity");
    }
    static const int any_3d[4] = {6, 26, 4, 0};
    for (int c = 0; c < 4; c++) {
        o.connectivity = any_3d[c];
        mu_assert(fails_with(P26_E_UNSUPPORTED, &o, volume, NULL), "no 3D lambda-kernel");
    }
    o.connectivity = 4;
    static const int bad_lambdas[4] = {-1, 256, -1000, 1000};
    for (int k = 0; k < 4; k++) {
        o.lambda = bad_lambdas[k];
        mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, NULL), "lambda outside [0, 255]");
    }
    o.lambda = 10;
    mu_assert(fails_with(P26_E_TYPE, &o, floats, NULL), "image must be U8");
    mu_assert(fails_with(P26_E_TYPE, &o, plane, condition_i32), "condition must be U8");
    mu_assert(fails_with(P26_E_INVALID_ARG, &o, plane, condition_shape), "condition shape");
    mu_assert(fails_with(P26_E_INVALID_ARG, &o, NULL, NULL), "image must not be NULL");
    mu_assert_status(P26_E_INVALID_ARG, apply(&o, plane, NULL, NULL));

    p26_image_free(condition_shape);
    p26_image_free(condition_i32);
    p26_image_free(floats);
    p26_image_free(volume);
    p26_image_free(plane);
}

/* ------------------------------------------------------------------ */
/* The test helpers themselves                                         */
/* ------------------------------------------------------------------ */

/* A U8 2D image of rs x cs, 0 except the point (x, y) at value; NULL on failure. */
static p26_image *single_point(p26_index rs, p26_index cs, p26_index x, p26_index y, uint8_t value)
{
    p26_image *img = p26_test_image_2d(rs, cs);
    if (img != NULL)
        p26_test_pixels(img)[p26_test_index(img, x, y, 0)] = value;
    return img;
}

/*
 * An isolated peak is not destructible (it would vanish from its section)
 * but the two points of a 2-point bump are; the centre of a ring is not
 * destructible when it is a pit, and not constructible (raising it would
 * fill the hole), whereas a point outside the ring is constructible. A
 * border point is never counted: of a 2-point bump that touches the side,
 * only the point off the border counts.
 */
MU_TEST(gray_topology_helpers_self_test)
{
    for (int connectivity = 4; connectivity <= 8; connectivity += 4) {
        p26_image *peak = single_point(5, 5, 2, 2, 40);
        p26_image *bump = single_point(6, 5, 2, 2, 40);
        mu_assert(peak != NULL && bump != NULL, "allocation failed");
        p26_test_pixels(bump)[p26_test_index(bump, 3, 2, 0)] = 40;
        mu_assert_i64_eq(0, p26_count_destructible(peak, connectivity, NULL));
        mu_assert_i64_eq(2, p26_count_destructible(bump, connectivity, NULL));
        mu_assert_i64_eq(0, p26_count_destructible(bump, connectivity, bump)); /* f > g nowhere */
        p26_image *side_bump = single_point(6, 5, 0, 2, 40);
        mu_assert(side_bump != NULL, "allocation failed");
        p26_test_pixels(side_bump)[p26_test_index(side_bump, 1, 2, 0)] = 40;
        mu_assert_i64_eq(1, p26_count_destructible(side_bump, connectivity, NULL));
        p26_image_free(side_bump);

        /* hole: a ring at 200 around a centre at 0; pit: the centre at 100; filled: at 200 */
        p26_image *hole = p26_test_image_2d(7, 7);
        p26_image *pit = p26_test_image_2d(7, 7);
        p26_image *filled = p26_test_image_2d(7, 7);
        p26_image *at_centre = single_point(7, 7, 3, 3, 255);
        p26_image *at_side = single_point(7, 7, 1, 3, 255);
        mu_assert(hole && pit && filled && at_centre && at_side, "allocation failed");
        set_box(hole, 2, 4, 2, 4, 0, 0, 200);
        set_box(pit, 2, 4, 2, 4, 0, 0, 200);
        set_box(filled, 2, 4, 2, 4, 0, 0, 200);
        p26_test_pixels(hole)[p26_test_index(hole, 3, 3, 0)] = 0;
        p26_test_pixels(pit)[p26_test_index(pit, 3, 3, 0)] = 100;
        /* the conditions at_centre, at_side and hole select one point each */
        mu_assert_i64_eq(0, p26_count_constructible(hole, connectivity, at_centre));
        mu_assert_i64_eq(1, p26_count_constructible(hole, connectivity, at_side));
        mu_assert_i64_eq(0, p26_count_destructible(pit, connectivity, hole));
        mu_assert_i64_eq(0, p26_count_constructible(pit, connectivity, at_centre));
        mu_assert(p26_sections_have_same_topology(pit, pit, connectivity), "same image");
        mu_assert(!p26_sections_have_same_topology(pit, filled, connectivity),
                  "filling the pit changes the sections at levels 101 to 200");
        p26_image_free(at_side);
        p26_image_free(at_centre);
        p26_image_free(filled);
        p26_image_free(pit);
        p26_image_free(hole);
        p26_image_free(bump);
        p26_image_free(peak);
    }
}

MU_TEST_SUITE(grayscale_suite)
{
    MU_RUN_TEST(gray_topology_helpers_self_test);
    MU_RUN_TEST(thinning_preserves_section_topology);
    MU_RUN_TEST(thickening_preserves_section_topology);
    MU_RUN_TEST(kernel_has_no_destructible_point);
    MU_RUN_TEST(condition_is_respected);
    MU_RUN_TEST(lambda_kernel_filters_low_contrast_peaks);
    MU_RUN_TEST(lambda_kernel_reaches_points_cut_off_by_the_condition);
    MU_RUN_TEST(binary_input_behaves_like_binary_thinning);
    MU_RUN_TEST(plateau_touching_border);
    MU_RUN_TEST(crest_touching_border_is_kept);
    MU_RUN_TEST(images_with_only_border_points_are_unchanged);
    MU_RUN_TEST(max_steps_semantics);
    MU_RUN_TEST(rejects_images_over_pink_size_limit);
    MU_RUN_TEST(constant_images);
    MU_RUN_TEST(rejects_bad_arguments);
}

int main(void)
{
    MU_RUN_SUITE(grayscale_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

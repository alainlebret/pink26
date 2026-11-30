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
 * Grayscale homotopic operators (pink26/grayscale.h).
 *
 * This file wraps Pink's lhtkern.c (lhthindelta, lhthickdelta, lhtkern),
 * lhtkern3d.c (lhthindelta3d, lhthickdelta3d, mctopo3d_lhtkern3d) and
 * llambdakern.c (llambdakern). Pink modifies its image in place, so pink26
 * gives it a copy of the image and returns that copy.
 *
 * Border: no frame (decided by the project owner, 2026-11-26). Pink's
 * destructibility and constructibility tests (pdestr4, pconstr4,
 * mctopo3d_pdestr6, ...) and llambdakern's nonbord() refuse the points on
 * the border of the image (along z too in 3D), so they are never modified,
 * as with Pink's commands htkern, hthin, hthick and lambdaskel. A point next
 * to the border is judged with its full neighbourhood, inside the image.
 *
 * Condition image. pink26 always gives Pink a condition image: a copy of the
 * caller's one, or a constant one (0 for the lowering operators, 255 for the
 * thickening). Two reasons:
 *   - llambdakern, given NULL, allocates a zero condition image itself and
 *     never frees it (a leak per call);
 *   - one code path. A constant condition gives the result of NULL: for the
 *     lowering operators a point at 0 is never destructible (no neighbour
 *     is lower) and max(F, 0) = F; for the thickening a point at 255 is
 *     never constructible and min(F, 255) = F.
 *
 * Steps. In lhthindelta, lhthickdelta and their 3D versions, nitermax = -1
 * runs until stability; any other negative value would run no step.
 * pink26 maps every negative max_steps to -1 and answers max_steps = 0
 * itself (a copy), without calling Pink.
 *
 * Sizes. lhthindelta and lhthickdelta (2D and 3D) store a point index in 24
 * bits (ENCODE: the value delta- or delta+ takes the 8 high bits of a
 * 32-bit word) and refuse more than 2^24 points; lhtkern,
 * mctopo3d_lhtkern3d and llambdakern have no such check but count the
 * points in int32. pink26 refuses any image of more than 2^24 points, for
 * the four operators, during the argument checks.
 *
 * Errors. Pink's functions return 0 after a message on stderr when their
 * arguments are wrong (a 3D image for a 2D function, sizes of the condition
 * image, too many points, llambdakern with connex 8). pink26 checks every
 * argument before the call, so these paths are unreachable.
 *
 * Lambda-kernel. src/legacy/llambdakern.c carries a marked fix: its queue
 * also starts from every lambda-destructible point above the condition
 * (Pink's started only from the minima above the condition, which a
 * minimum at 0 never is); see "What pink26 changes" in pink26/grayscale.h.
 *
 * 3D tables. The 3D functions call mctopo3d_init_topo3d() and
 * mctopo3d_termine_topo3d() themselves, outside the per-thread count of
 * topology.c (see topology_internal.h). No public function holds the
 * tables when it returns, so the count is 0 here; debug builds assert it.
 *
 * The Pink headers are included last: they define function-like macros named
 * voxel, pixel, depth, rowsize... that must not meet the pink26 headers.
 */

#include <assert.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <pink26/grayscale.h>
#include <pink26/image.h>
#include <pink26/status.h>
#include "legacy_guard.h"
#include "topology_internal.h"
#include "xv.h"

#include <lhtkern.h>
#include <lhtkern3d.h>
#include <llambdakern.h>

/* Condition values that constrain nothing: lower bound 0, upper bound 255. */
enum { NO_LOWER_BOUND = 0, NO_UPPER_BOUND = 255 };

/* Pink's nitermax for "until stability". */
enum { PINK_UNTIL_STABLE = -1 };

enum { LAMBDA_MIN = 0, LAMBDA_MAX = 255 };

/* Pink stores a point index in the 24 low bits of a 32-bit word (ENCODE). */
#define PINK_MAX_POINTS ((p26_index)1 << 24)

/* max_steps and lambda (int) are given to Pink as int32_t. */
_Static_assert(INT_MAX <= INT32_MAX, "int must fit in int32_t");

/* The four operators of this file. */
typedef enum { GRAY_THINNING, GRAY_THICKENING, GRAY_KERNEL, GRAY_LAMBDA_KERNEL } gray_operator;

/* The thickening raises points: its condition is an upper bound. */
static int raises(gray_operator op)
{
    return op == GRAY_THICKENING;
}

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

static p26_status check_image(const p26_image *image)
{
    const p26_status status = p26_image_validate(image);
    if (status != P26_OK)
        return status;
    if (image->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "grayscale image must be P26_U8, got dtype %d",
                        (int)image->dtype);
    return P26_OK;
}

/*
 * Connectivity of the minima: 4 or 8 in 2D, 6 or 26 in 3D. 18 is a 3D
 * connectivity that Pink's 3D functions would silently treat as 26.
 */
static p26_status check_homotopic_connectivity(int ndim, int connectivity)
{
    if (ndim == 2 && (connectivity == 4 || connectivity == 8))
        return P26_OK;
    if (ndim == 3 && (connectivity == 6 || connectivity == 26))
        return P26_OK;
    if (ndim == 3 && connectivity == 18)
        return p26_fail(P26_E_UNSUPPORTED,
                        "Pink's 3D grayscale homotopic operators handle connectivity 6 or 26 "
                        "(Pink would treat 18 as 26)");
    return p26_fail(P26_E_INVALID_ARG,
                    "connectivity of the minima of a %dD image must be %s, got %d", ndim,
                    ndim == 2 ? "4 or 8" : "6 or 26", connectivity);
}

/* The lambda-kernel: 2D only, 4-connected minima only, lambda in [0, 255]. */
static p26_status check_lambda_kernel(int ndim, int connectivity, int lambda)
{
    if (ndim != 2)
        return p26_fail(P26_E_UNSUPPORTED, "Pink provides no 3D lambda-kernel");
    if (connectivity == 8)
        return p26_fail(P26_E_UNSUPPORTED, "Pink's llambdakern implements 4-connected minima only");
    if (connectivity != 4)
        return p26_fail(P26_E_INVALID_ARG,
                        "connectivity of the minima of a 2D image must be 4 (or 8, not "
                        "supported), got %d",
                        connectivity);
    if (lambda < LAMBDA_MIN || lambda > LAMBDA_MAX)
        return p26_fail(P26_E_INVALID_ARG, "lambda must be in [0, 255], got %d", lambda);
    return P26_OK;
}

/* Checks the optional condition image against image (already validated). */
static p26_status check_condition(const p26_image *condition, const p26_image *image)
{
    if (condition == NULL)
        return P26_OK;
    const p26_status status = p26_image_validate(condition);
    if (status != P26_OK)
        return status;
    if (condition->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "condition image must be P26_U8, got dtype %d",
                        (int)condition->dtype);
    int same = condition->ndim == image->ndim;
    for (int axis = 0; same && axis < image->ndim; axis++)
        same = condition->shape[axis] == image->shape[axis];
    if (!same)
        return p26_fail(P26_E_INVALID_ARG,
                        "condition must have the shape of the image (%dD %lld x %lld x %lld), "
                        "got %dD %lld x %lld x %lld",
                        image->ndim, (long long)p26_ds(image), (long long)p26_cs(image),
                        (long long)p26_rs(image), condition->ndim, (long long)p26_ds(condition),
                        (long long)p26_cs(condition), (long long)p26_rs(condition));
    return P26_OK;
}

/* Number of points of img (validated: the product fits in p26_index). */
static p26_index point_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

/* Pink's limit of 2^24 points, on the image itself (no frame). */
static p26_status check_size(const p26_image *image)
{
    if (point_count(image) > PINK_MAX_POINTS)
        return p26_fail(P26_E_UNSUPPORTED,
                        "Pink's grayscale homotopic operators handle at most %lld points",
                        (long long)PINK_MAX_POINTS);
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Copies given to Pink                                                */
/* ------------------------------------------------------------------ */

/* The copies given to Pink. */
typedef struct {
    p26_image *image;     /* U8: a copy of the image, modified in place by Pink */
    p26_image *condition; /* U8: the condition, or the constant that constrains nothing */
} pink_inputs;

/*
 * Allocates and fills the copies. On error, what was allocated stays in
 * inputs (free it).
 */
static p26_status build_pink_inputs(gray_operator op, const p26_image *image,
                                    const p26_image *condition, pink_inputs *inputs)
{
    const size_t bytes = (size_t)point_count(image);
    p26_status status = p26_image_alloc(image->ndim, image->shape, P26_U8, &inputs->image);
    if (status == P26_OK)
        status = p26_image_alloc(image->ndim, image->shape, P26_U8, &inputs->condition);
    if (status != P26_OK)
        return status;
    memcpy(inputs->image->data, image->data, bytes);
    if (condition != NULL)
        memcpy(inputs->condition->data, condition->data, bytes);
    else
        memset(inputs->condition->data, raises(op) ? NO_UPPER_BOUND : NO_LOWER_BOUND, bytes);
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Pink call                                                           */
/* ------------------------------------------------------------------ */

/* Arguments of gray_body(), the legacy part of the operators. */
typedef struct {
    gray_operator op;
    int is_3d;
    struct xvimage *image;     /* Pink grayscale image, modified in place */
    struct xvimage *condition; /* Pink grayscale image of the same size */
    int32_t connectivity;      /* Pink's connex / connexmin */
    int32_t steps;             /* Pink's nitermax (thinning, thickening) */
    int32_t lambda;            /* lambda-kernel only */
    int32_t succeeded;         /* result: Pink's return value, 0 on failure */
} gray_context;

/* Body run by p26_legacy_call(): the Pink function of the operator and dimension. */
static void gray_body(void *context)
{
    gray_context *call = context;
    struct xvimage *image = call->image;
    struct xvimage *condition = call->condition;
    switch (call->op) {
    case GRAY_THINNING:
        call->succeeded = call->is_3d
                              ? lhthindelta3d(image, condition, call->steps, call->connectivity)
                              : lhthindelta(image, condition, call->steps, call->connectivity);
        break;
    case GRAY_THICKENING:
        call->succeeded = call->is_3d
                              ? lhthickdelta3d(image, condition, call->steps, call->connectivity)
                              : lhthickdelta(image, condition, call->steps, call->connectivity);
        break;
    case GRAY_KERNEL:
        call->succeeded = call->is_3d ? mctopo3d_lhtkern3d(image, condition, call->connectivity)
                                      : lhtkern(image, condition, call->connectivity);
        break;
    default: /* GRAY_LAMBDA_KERNEL, 2D only (checked) */
        call->succeeded = llambdakern(image, condition, call->connectivity, call->lambda);
        break;
    }
}

/* Pink's nitermax for max_steps (> 0 or negative; 0 never reaches Pink). */
static int32_t pink_steps(int max_steps)
{
    return max_steps < 0 ? PINK_UNTIL_STABLE : (int32_t)max_steps;
}

/* Runs the Pink function of op on the copies (inputs->image in place). */
static p26_status run_pink(gray_operator op, int connectivity, int max_steps, int lambda,
                           const pink_inputs *inputs)
{
    struct xvimage image, condition;
    p26_status status = p26_to_xv(inputs->image, &image);
    if (status == P26_OK)
        status = p26_to_xv(inputs->condition, &condition);
    if (status != P26_OK)
        return status;

    const int is_3d = inputs->image->ndim == 3;
    /* Pink's 3D functions free the 3D tables when they finish: nobody may hold them. */
    assert(!is_3d || topology3d_hold_count() == 0);
    gray_context call = {
        .op = op,
        .is_3d = is_3d,
        .image = &image,
        .condition = &condition,
        .connectivity = (int32_t)connectivity,
        .steps = pink_steps(max_steps),
        .lambda = (int32_t)lambda,
        .succeeded = 0,
    };
    status = p26_legacy_call(gray_body, &call);
    if (status == P26_OK && call.succeeded == 0)
        /* every argument Pink could refuse is checked before the call */
        status = p26_fail(P26_E_INTERNAL,
                          "Pink grayscale homotopic operator failed with checked arguments");
    return status;
}

/* ------------------------------------------------------------------ */
/* Public functions                                                    */
/* ------------------------------------------------------------------ */

/*
 * Common part of the public functions, after the argument checks (out not
 * NULL, image within Pink's limit). max_steps is ignored by the kernels
 * (pass any negative value) and lambda by all but the lambda-kernel.
 */
static p26_status apply(gray_operator op, const p26_image *image, int connectivity,
                        const p26_image *condition, int max_steps, int lambda, p26_image **out)
{
    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    pink_inputs inputs = {NULL, NULL};
    p26_status status = build_pink_inputs(op, image, condition, &inputs);
    /* zero steps: the copy, no call to Pink */
    if (status == P26_OK && max_steps != 0)
        status = run_pink(op, connectivity, max_steps, lambda, &inputs);

    p26_image_free(inputs.condition);
    if (status != P26_OK) {
        p26_image_free(inputs.image);
        return status;
    }
    *out = inputs.image; /* the copy that Pink modified */
    return P26_OK;
}

/* Argument checks and call of the thinning, the thickening or the homotopic kernel. */
static p26_status homotopic(gray_operator op, const p26_image *image, int connectivity,
                            const p26_image *condition, int max_steps, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = check_image(image);
    if (status == P26_OK)
        status = check_homotopic_connectivity(image->ndim, connectivity);
    if (status == P26_OK)
        status = check_condition(condition, image);
    if (status == P26_OK)
        status = check_size(image);
    if (status != P26_OK)
        return status;
    return apply(op, image, connectivity, condition, max_steps, 0, out);
}

p26_status p26_gray_homotopic_thinning(const p26_image *image, int connectivity,
                                       const p26_image *condition, int max_steps, p26_image **out)
{
    return homotopic(GRAY_THINNING, image, connectivity, condition, max_steps, out);
}

p26_status p26_gray_homotopic_thickening(const p26_image *image, int connectivity,
                                         const p26_image *condition, int max_steps, p26_image **out)
{
    return homotopic(GRAY_THICKENING, image, connectivity, condition, max_steps, out);
}

p26_status p26_gray_homotopic_kernel(const p26_image *image, int connectivity,
                                     const p26_image *condition, p26_image **out)
{
    /* the kernel has no steps: always until stability */
    return homotopic(GRAY_KERNEL, image, connectivity, condition, PINK_UNTIL_STABLE, out);
}

p26_status p26_gray_lambda_kernel(const p26_image *image, int connectivity, int lambda,
                                  const p26_image *condition, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = check_image(image);
    if (status == P26_OK)
        status = check_lambda_kernel(image->ndim, connectivity, lambda);
    if (status == P26_OK)
        status = check_condition(condition, image);
    if (status == P26_OK)
        status = check_size(image);
    if (status != P26_OK)
        return status;
    return apply(GRAY_LAMBDA_KERNEL, image, connectivity, condition, PINK_UNTIL_STABLE, lambda,
                 out);
}

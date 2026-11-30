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
 * Parallel thinning (pink26/parallel_skeleton.h).
 *
 * This file wraps Pink's lskelpar.c (lskelMK2, lskelNK2b, lskelCK2,
 * lskelzhangwang, lskelguohall) and lskelpar3d.c (lskelMK3, lskelAMK3,
 * lskelCK3a, lskelACK3a, lskelSK3). As in skeleton.c, Pink thins an image in
 * place and knows nothing about the outside of the image, so pink26 works on
 * framed copies and gives back the interior of the result.
 *
 * Frame: 2 pixels of background on each side (along z too in 3D).
 * lskelzhangwang and lskelguohall look at the pixel 2 rows or 2 columns
 * away and abort (P26_LEGACY_ABORT) when an object pixel lies in the outer
 * 2 pixels of Pink's image; the critical-kernel functions need the
 * 3 x 3 (x 3) neighbourhood of every object point. With the 2-pixel frame
 * no object pixel is ever there, so the aborts cannot be reached.
 *
 * Inhibit image. pink26 always gives the critical-kernel functions an
 * inhibit image: the caller's image restricted to the object (inhibit AND
 * binary), or a zero image. Three reasons:
 *   - lskelCK2, lskelCK3a, lskelACK3a and lskelSK3 write into it (they add
 *     the isthmuses they find), so it must be a copy;
 *   - when it is NULL, these four functions allocate a zero image themselves
 *     and never free it (a leak per call); a zero image gives the same
 *     result (every function reads only whether I[i] is nonzero);
 *   - lskelMK2 adds the inhibit points to its set T of kept points and
 *     protects only the simple points with no neighbour in T: an inhibit
 *     point on the background could let the two points of a 2-point
 *     component go together, and break the topology. Restricted to the
 *     object, the inhibit image only keeps points.
 * lskelzhangwang and lskelguohall have no inhibit image (Pink refuses one).
 *
 * Steps. Pink's nsteps = -1 runs until stability; any other negative value
 * would run no step. pink26 maps every negative max_steps to -1 and
 * answers max_steps = 0 itself (a 0/1 copy), without calling Pink.
 *
 * Sizes. lskelpar.c counts the pixels of a 2D image in int32 (rs * cs): the
 * framed 2D image must have at most INT32_MAX pixels. lskelpar3d.c uses
 * index_t (int64) sizes.
 *
 * Errors. Pink's functions return 0 after a message on stderr when their
 * arguments are wrong (sizes or type of the inhibit image, an inhibit image
 * for Zhang-Wang or Guo-Hall, an unknown Guo-Hall variant; lskelguohall then
 * also leaks its work image). pink26 checks every argument before the call,
 * so these paths are unreachable.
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
#include <pink26/image.h>
#include <pink26/parallel_skeleton.h>
#include <pink26/status.h>
#include "framing.h"
#include "legacy_guard.h"
#include "topology_internal.h"
#include "xv.h"

#include <lskelpar.h>
#include <lskelpar3d.h>

/* Width of the background frame added on each side of the image. */
enum { BORDER_WIDTH = 2 };

/* Value of the object points in the framed copy (Pink's binary images). */
enum { PINK_OBJECT = 255 };

/* Pink's nsteps for "until stability". */
enum { PINK_UNTIL_STABLE = -1 };

/*
 * lskelACK3a marks with the value 127 the curve points found during its
 * first n_earlysteps steps; pink26 asks for none (all object points 255).
 */
enum { ACK3A_EARLY_STEPS = 0 };

enum { GUO_HALL_FIRST_VARIANT = 1, GUO_HALL_LAST_VARIANT = 3 };

/* max_steps (int) is given to Pink as int32_t. */
_Static_assert(INT_MAX <= INT32_MAX, "int must fit in int32_t");

/* The Pink functions of this file. */
typedef enum {
    PINK_MK2,
    PINK_NK2B,
    PINK_CK2,
    PINK_MK3,
    PINK_AMK3,
    PINK_CK3A,
    PINK_ACK3A,
    PINK_SK3,
    PINK_ZHANG_WANG,
    PINK_GUO_HALL,
    PINK_NOT_PROVIDED /* a combination Pink has no function for */
} pink_thinning;

/*
 * Pink function used for each shape (row: ultimate, curvilinear, surface)
 * and symmetric (column: 0 asymmetric, 1 symmetric).
 * The 2D surface row is never read: it is P26_E_INVALID_ARG before.
 */
static const pink_thinning choice_2d[3][2] = {
    {PINK_NK2B, PINK_MK2},
    {PINK_NOT_PROVIDED, PINK_CK2},
    {PINK_NOT_PROVIDED, PINK_NOT_PROVIDED},
};
static const pink_thinning choice_3d[3][2] = {
    {PINK_AMK3, PINK_MK3},
    {PINK_ACK3A, PINK_CK3A},
    {PINK_NOT_PROVIDED, PINK_SK3},
};

/* The critical-kernel functions take an inhibit image; the classic thinnings do not. */
static int takes_inhibit(pink_thinning thinning)
{
    return thinning != PINK_ZHANG_WANG && thinning != PINK_GUO_HALL;
}

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

static p26_status check_binary(const p26_image *binary)
{
    const p26_status status = p26_image_validate(binary);
    if (status != P26_OK)
        return status;
    if (binary->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "binary image must be P26_U8, got dtype %d",
                        (int)binary->dtype);
    return P26_OK;
}

/*
 * 8 (2D) or 26 (3D). The other connectivity of the dimension is a valid
 * choice that Pink does not provide for these thinnings.
 */
static p26_status check_connectivity(int ndim, int connectivity)
{
    const int supported = ndim == 2 ? 8 : 26;
    const int unsupported = ndim == 2 ? 4 : 6;
    if (connectivity == supported)
        return P26_OK;
    if (connectivity == unsupported)
        return p26_fail(P26_E_UNSUPPORTED,
                        "critical-kernel thinning in Pink is defined for 8-connected (2D) or "
                        "26-connected (3D) objects, got connectivity %d",
                        connectivity);
    return p26_fail(P26_E_INVALID_ARG,
                    "connectivity of a %dD object must be %d (or %d, not supported), got %d", ndim,
                    supported, unsupported, connectivity);
}

/* Finds the Pink function for shape and symmetric, or says why there is none. */
static p26_status choose_thinning(int ndim, p26_parallel_shape shape, int symmetric,
                                  pink_thinning *thinning)
{
    const int shape_value = (int)shape;
    if (symmetric != 0 && symmetric != 1)
        return p26_fail(P26_E_INVALID_ARG, "symmetric must be 0 or 1, got %d", symmetric);
    if (shape_value < P26_PARALLEL_ULTIMATE || shape_value > P26_PARALLEL_SURFACE)
        return p26_fail(P26_E_INVALID_ARG,
                        "shape must be P26_PARALLEL_ULTIMATE, P26_PARALLEL_CURVILINEAR or "
                        "P26_PARALLEL_SURFACE, got %d",
                        shape_value);
    if (ndim == 2 && shape == P26_PARALLEL_SURFACE)
        return p26_fail(P26_E_INVALID_ARG,
                        "P26_PARALLEL_SURFACE needs a 3D image: a 2D object has no surface "
                        "to keep");
    *thinning = ndim == 2 ? choice_2d[shape_value][symmetric] : choice_3d[shape_value][symmetric];
    if (*thinning == PINK_NOT_PROVIDED)
        return p26_fail(P26_E_UNSUPPORTED, "Pink provides no asymmetric %s thinning in %dD",
                        shape == P26_PARALLEL_SURFACE ? "surface" : "curvilinear", ndim);
    return P26_OK;
}

/* Checks the optional inhibit image against binary (already validated). */
static p26_status check_inhibit(const p26_image *inhibit, const p26_image *binary)
{
    if (inhibit == NULL)
        return P26_OK;
    const p26_status status = p26_image_validate(inhibit);
    if (status != P26_OK)
        return status;
    if (inhibit->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "inhibit image must be P26_U8, got dtype %d",
                        (int)inhibit->dtype);
    int same = inhibit->ndim == binary->ndim;
    for (int axis = 0; same && axis < binary->ndim; axis++)
        same = inhibit->shape[axis] == binary->shape[axis];
    if (!same)
        return p26_fail(P26_E_INVALID_ARG,
                        "inhibit must have the shape of the binary image (%dD %lld x %lld x %lld), "
                        "got %dD %lld x %lld x %lld",
                        binary->ndim, (long long)p26_ds(binary), (long long)p26_cs(binary),
                        (long long)p26_rs(binary), inhibit->ndim, (long long)p26_ds(inhibit),
                        (long long)p26_cs(inhibit), (long long)p26_rs(inhibit));
    return P26_OK;
}

/* The classic thinnings: 2D only. */
static p26_status check_classic_binary(const p26_image *binary, const char *name)
{
    const p26_status status = check_binary(binary);
    if (status != P26_OK)
        return status;
    if (binary->ndim != 2)
        return p26_fail(P26_E_INVALID_ARG, "%s thinning is defined for 2D images only, got %dD",
                        name, binary->ndim);
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Framed copies                                                       */
/* ------------------------------------------------------------------ */

/*
 * Checks the size of the framed image: lskelpar.c counts the pixels of a 2D
 * image in int32. P26_E_OVERFLOW if a 2D framed image has more pixels than that.
 */
static p26_status check_framed_size(const p26_framing *frame)
{
    if (frame->ndim == 2 && p26_frame_pixel_count(frame) > INT32_MAX)
        return p26_fail(P26_E_OVERFLOW,
                        "2D image too large for Pink's thinning: %lld x %lld pixels with the "
                        "frame, at most %ld pixels",
                        (long long)frame->shape[1], (long long)frame->shape[0], (long)INT32_MAX);
    return P26_OK;
}

/* out (shape of binary) := binary as 0/1: the result of zero steps. */
static void copy_zero_one(const p26_image *binary, p26_image *out)
{
    const uint8_t *source = binary->data;
    uint8_t *target = out->data;
    const p26_index count = p26_rs(binary) * p26_cs(binary) * p26_ds(binary);
    for (p26_index i = 0; i < count; i++)
        target[i] = source[i] != 0;
}

/* The framed copies given to Pink. */
typedef struct {
    p26_image *object;  /* U8: PINK_OBJECT on the object, 0 elsewhere */
    p26_image *inhibit; /* U8: 1 on the inhibited object points; NULL for the classic thinnings */
} framed_inputs;

/*
 * Allocates and fills the framed copies. On error, what was allocated stays
 * in framed (free it).
 */
static p26_status build_framed_inputs(pink_thinning thinning, const p26_image *binary,
                                      const p26_image *inhibit, const p26_framing *frame,
                                      framed_inputs *framed)
{
    p26_status status = p26_frame_alloc(frame, 0, &framed->object);
    if (status == P26_OK && takes_inhibit(thinning))
        status = p26_frame_alloc(frame, 0, &framed->inhibit);
    if (status != P26_OK)
        return status;
    p26_frame_copy_mask_in(binary, NULL, frame, PINK_OBJECT, framed->object);
    if (inhibit != NULL && framed->inhibit != NULL)
        p26_frame_copy_mask_in(inhibit, binary, frame, 1, framed->inhibit);
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Pink call                                                           */
/* ------------------------------------------------------------------ */

/* Arguments of thinning_body(), the legacy part of the thinnings. */
typedef struct {
    pink_thinning thinning;
    struct xvimage *object;  /* Pink binary image, thinned in place */
    struct xvimage *inhibit; /* Pink binary image of the same size, or NULL */
    int32_t steps;           /* Pink's nsteps */
    int32_t variant;         /* Guo-Hall only */
    int32_t succeeded;       /* result: Pink's return value, 0 on failure */
} thinning_context;

/* Body run by p26_legacy_call(): the chosen Pink function. */
static void thinning_body(void *context)
{
    thinning_context *call = context;
    struct xvimage *object = call->object;
    struct xvimage *inhibit = call->inhibit;
    switch (call->thinning) {
    case PINK_MK2:
        call->succeeded = lskelMK2(object, call->steps, inhibit);
        break;
    case PINK_NK2B:
        call->succeeded = lskelNK2b(object, call->steps, inhibit);
        break;
    case PINK_CK2:
        call->succeeded = lskelCK2(object, call->steps, inhibit);
        break;
    case PINK_MK3:
        call->succeeded = lskelMK3(object, call->steps, inhibit);
        break;
    case PINK_AMK3:
        call->succeeded = lskelAMK3(object, call->steps, inhibit);
        break;
    case PINK_CK3A:
        call->succeeded = lskelCK3a(object, call->steps, inhibit);
        break;
    case PINK_ACK3A:
        call->succeeded = lskelACK3a(object, call->steps, ACK3A_EARLY_STEPS, inhibit);
        break;
    case PINK_SK3:
        call->succeeded = lskelSK3(object, call->steps, inhibit);
        break;
    case PINK_ZHANG_WANG:
        call->succeeded = lskelzhangwang(object, call->steps, NULL);
        break;
    case PINK_GUO_HALL:
        call->succeeded = lskelguohall(object, call->steps, NULL, call->variant);
        break;
    default: /* PINK_NOT_PROVIDED is refused by choose_thinning() */
        call->succeeded = 0;
        break;
    }
}

/* Pink's nsteps for max_steps (> 0 or negative; 0 never reaches Pink). */
static int32_t pink_steps(int max_steps)
{
    return max_steps < 0 ? PINK_UNTIL_STABLE : (int32_t)max_steps;
}

/* Thins framed->object in place with the Pink function. */
static p26_status run_pink(pink_thinning thinning, int max_steps, int variant,
                           const framed_inputs *framed)
{
    struct xvimage object, inhibit;
    p26_status status = p26_to_xv(framed->object, &object);
    if (status == P26_OK && framed->inhibit != NULL)
        status = p26_to_xv(framed->inhibit, &inhibit);
    if (status != P26_OK)
        return status;

    /* Pink's 3D thinnings free the 3D tables when they finish: nobody may hold them. */
    assert(framed->object->ndim == 2 || topology3d_hold_count() == 0);
    thinning_context call = {
        .thinning = thinning,
        .object = &object,
        .inhibit = framed->inhibit != NULL ? &inhibit : NULL,
        .steps = pink_steps(max_steps),
        .variant = (int32_t)variant,
        .succeeded = 0,
    };
    status = p26_legacy_call(thinning_body, &call);
    if (status == P26_OK && call.succeeded == 0)
        /* every argument Pink could refuse is checked before the call */
        status = p26_fail(P26_E_INTERNAL, "Pink parallel thinning failed with checked arguments");
    return status;
}

/* ------------------------------------------------------------------ */
/* Public functions                                                    */
/* ------------------------------------------------------------------ */

/* Common part of the public functions, after the argument checks (out not NULL). */
static p26_status thin(pink_thinning thinning, const p26_image *binary, int max_steps,
                       const p26_image *inhibit, int variant, p26_image **out)
{
    p26_framing frame;
    p26_status status = p26_frame_make(binary, BORDER_WIDTH, &frame);
    if (status == P26_OK)
        status = check_framed_size(&frame);
    if (status != P26_OK)
        return status;

    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    p26_image *result = NULL;
    framed_inputs framed = {NULL, NULL};
    status = p26_image_alloc(binary->ndim, binary->shape, P26_U8, &result);
    if (status == P26_OK && max_steps == 0)
        copy_zero_one(binary, result); /* zero steps: no call to Pink */
    else if (status == P26_OK) {
        status = build_framed_inputs(thinning, binary, inhibit, &frame, &framed);
        if (status == P26_OK)
            status = run_pink(thinning, max_steps, variant, &framed);
        if (status == P26_OK)
            p26_frame_copy_mask_out(framed.object, &frame, result);
    }

    p26_image_free(framed.object);
    p26_image_free(framed.inhibit);
    if (status != P26_OK) {
        p26_image_free(result);
        return status;
    }
    *out = result;
    return P26_OK;
}

p26_status p26_parallel_skeleton(const p26_image *binary, int connectivity,
                                 p26_parallel_shape shape, int symmetric, int max_steps,
                                 const p26_image *inhibit, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    pink_thinning thinning = PINK_NOT_PROVIDED;
    p26_status status = check_binary(binary);
    if (status == P26_OK)
        status = check_connectivity(binary->ndim, connectivity);
    if (status == P26_OK)
        status = choose_thinning(binary->ndim, shape, symmetric, &thinning);
    if (status == P26_OK)
        status = check_inhibit(inhibit, binary);
    if (status != P26_OK)
        return status;
    return thin(thinning, binary, max_steps, inhibit, 0, out);
}

p26_status p26_zhang_wang_thinning(const p26_image *binary, int max_steps, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    const p26_status status = check_classic_binary(binary, "Zhang-Wang");
    if (status != P26_OK)
        return status;
    return thin(PINK_ZHANG_WANG, binary, max_steps, NULL, 0, out);
}

p26_status p26_guo_hall_thinning(const p26_image *binary, int variant, int max_steps,
                                 p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = check_classic_binary(binary, "Guo-Hall");
    if (status == P26_OK && (variant < GUO_HALL_FIRST_VARIANT || variant > GUO_HALL_LAST_VARIANT))
        status = p26_fail(P26_E_INVALID_ARG, "Guo-Hall variant must be 1, 2 or 3, got %d", variant);
    if (status != P26_OK)
        return status;
    return thin(PINK_GUO_HALL, binary, max_steps, NULL, variant, out);
}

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
 * Homotopic skeletons (pink26/skeleton.h).
 *
 * This file wraps Pink's lskeletons.c: lskelubp2 (ultimate, 2D), lskelubp3d2
 * (ultimate, 3D), lskelcurv and lskelcurv3d (curvilinear). Pink thins an
 * image in place and knows nothing about the outside of the image; its
 * topological tests also need the whole neighborhood of a point. pink26
 * therefore works on copies surrounded by one layer of background (the
 * "framed" copies), as in distance.c and topology.c, and gives back the
 * interior of the thinned object.
 *
 * Priority. pink26 always gives Pink an int32 priority image, because
 * lskelcurv(3d) compute int32 keys from it: priority * 10 + d in 2D (d at
 * most 9), priority * 30 + d in 3D (d at most 44). The values are passed
 * UNCHANGED when they are all integers in [PASS_THROUGH_MIN,
 * PASS_THROUGH_MAX], the range where these keys cannot overflow: an I32
 * priority (the default squared Euclidean distance map included), a U8
 * priority (widened), or an F32/F64 priority whose values are integers. A
 * user who gives Pink's priority gets Pink's result. Any other priority
 * (non-integer floats, or integers out of that range) is replaced by the
 * dense rank of its values (0 for the smallest, equal values get equal
 * ranks): the order of the values is kept exactly, where a cast of floats
 * would merge distinct ones. For the ultimate skeleton and the 2D
 * curvilinear skeleton only the order matters, so both paths give the
 * result of the original values; for the 3D curvilinear skeleton the key
 * priority * 30 + d also depends on the differences between values.
 *
 * Inhibition. The ultimate skeleton always calls lskelubp2 / lskelubp3d2,
 * which take an inhibit image or NULL; lskelubp / lskelubp3d would need a
 * priority value as "no inhibition" sentinel, which a user value could
 * reach. lskelcurv(3d) take the inhibit image or NULL directly.
 *
 * Errors. Pink's functions return 0 after a message on stderr when their
 * arguments are wrong (connectivity, types, sizes); those paths leak and
 * skip IndicsTermine(). pink26 checks every argument before the call, so
 * that only an allocation failure inside Pink can return 0.
 *
 * 3D tables. lskelubp3d2 and lskelcurv3d call
 * mctopo3d_init_topo3d() and mctopo3d_termine_topo3d() themselves, outside
 * the per-thread count of topology.c (see topology_internal.h). No public
 * function holds the tables when it returns, so the count is 0 here; debug
 * builds assert it.
 *
 * The Pink headers are included last: they define function-like macros named
 * voxel, pixel, depth, rowsize... that must not meet the pink26 headers.
 */

#include <assert.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pink26/distance.h>
#include <pink26/image.h>
#include <pink26/skeleton.h>
#include <pink26/status.h>
#include "framing.h"
#include "legacy_guard.h"
#include "topology_internal.h"
#include "xv.h"

#include <lskeletons.h>

/* Width of the background layer added on each side of the image. */
enum { BORDER_WIDTH = 1 };

/* Pixel values of the Pink binary images. */
enum { PINK_BACKGROUND = 0, PINK_OBJECT = 255 };

/* The two skeletons of this file. */
typedef enum { SKELETON_ULTIMATE, SKELETON_CURVILINEAR } skeleton_kind;

/*
 * lskelcurv3d orders the points by the int32 key priority * 30 + d, where d
 * is a direction code of at most 44 (typedir3d with NBDIR44 in
 * lskeletons.c); lskelcurv uses priority * 10 + d with d at most 9. The 3D
 * bound covers both.
 */
enum { CURVILINEAR_PRIORITY_FACTOR = 30, CURVILINEAR_DIRECTION_MAX = 44 };

/*
 * Priorities passed to Pink unchanged lie in this range, where
 * priority * 30 + d fits in int32. C division truncates toward zero, so
 * INT32_MIN / 30 is the ceiling of the exact quotient.
 */
enum {
    PASS_THROUGH_MIN = INT32_MIN / CURVILINEAR_PRIORITY_FACTOR,
    PASS_THROUGH_MAX = (INT32_MAX - CURVILINEAR_DIRECTION_MAX) / CURVILINEAR_PRIORITY_FACTOR
};

/*
 * Largest rank that the Pink function of the kind can take: lskelubp2 and
 * lskelubp3d2 use the priority as a double key (any int32); lskelcurv(3d)
 * compute the key above.
 */
static p26_index largest_rank(skeleton_kind kind)
{
    if (kind == SKELETON_CURVILINEAR)
        return PASS_THROUGH_MAX;
    return INT32_MAX;
}

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

/* Checks that img (an optional argument, already validated) has the shape of binary. */
static p26_status check_same_shape(const p26_image *img, const p26_image *binary, const char *name)
{
    int same = img->ndim == binary->ndim;
    for (int axis = 0; same && axis < binary->ndim; axis++)
        same = img->shape[axis] == binary->shape[axis];
    if (!same)
        return p26_fail(P26_E_INVALID_ARG,
                        "%s must have the shape of the binary image (%dD %lld x %lld x %lld), "
                        "got %dD %lld x %lld x %lld",
                        name, binary->ndim, (long long)p26_ds(binary), (long long)p26_cs(binary),
                        (long long)p26_rs(binary), img->ndim, (long long)p26_ds(img),
                        (long long)p26_cs(img), (long long)p26_rs(img));
    return P26_OK;
}

/* Checks every argument, so that no error path of Pink can be reached. */
static p26_status check_inputs(const p26_image *binary, int connectivity, const p26_image *priority,
                               const p26_image *inhibit)
{
    p26_status status = p26_image_validate(binary);
    if (status != P26_OK)
        return status;
    if (binary->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "binary image must be P26_U8, got dtype %d",
                        (int)binary->dtype);
    status = topology_check_connectivity(binary->ndim, connectivity);
    if (status != P26_OK)
        return status;
    if (priority != NULL) {
        /* every valid dtype (U8, I32, F32, F64) is accepted: an unknown one is P26_E_TYPE */
        status = p26_image_validate(priority);
        if (status == P26_OK)
            status = check_same_shape(priority, binary, "priority");
        if (status != P26_OK)
            return status;
    }
    if (inhibit != NULL) {
        status = p26_image_validate(inhibit);
        if (status != P26_OK)
            return status;
        if (inhibit->dtype != P26_U8)
            return p26_fail(P26_E_TYPE, "inhibit image must be P26_U8, got dtype %d",
                            (int)inhibit->dtype);
        return check_same_shape(inhibit, binary, "inhibit");
    }
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Framed copies                                                       */
/* ------------------------------------------------------------------ */

/* The framed copies are built with the helper of framing.h: BORDER_WIDTH background pixels. */

/* ------------------------------------------------------------------ */
/* Priority conversion                                                 */
/* ------------------------------------------------------------------ */

/* Value of pixel i as a double (exact for every p26_dtype). */
static double value_at(const p26_image *img, p26_index i)
{
    switch (img->dtype) {
    case P26_U8:
        return ((const uint8_t *)img->data)[i];
    case P26_I32:
        return ((const int32_t *)img->data)[i];
    case P26_F32:
        return ((const float *)img->data)[i];
    default: /* P26_F64, the only one left after p26_image_validate() */
        return ((const double *)img->data)[i];
    }
}

static p26_index pixel_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

/*
 * Rejects a NaN, and tells whether Pink can take the values unchanged: all
 * integers (a U8 or I32 value always is) in [PASS_THROUGH_MIN,
 * PASS_THROUGH_MAX].
 */
static p26_status check_priority_values(const p26_image *priority, int *pass_through)
{
    *pass_through = 1;
    for (p26_index i = 0; i < pixel_count(priority); i++) {
        const double value = value_at(priority, i);
        if (isnan(value))
            return p26_fail(P26_E_INVALID_ARG, "priority value at pixel %lld is NaN", (long long)i);
        /* the infinities fail the range test */
        if (value != floor(value) || value < PASS_THROUGH_MIN || value > PASS_THROUGH_MAX)
            *pass_through = 0;
    }
    return P26_OK;
}

/* Writes the priority values (integers of the pass-through range) into framed_priority. */
static void copy_priority_in(const p26_image *priority, const p26_framing *frame,
                             p26_image *framed_priority)
{
    int32_t *target = framed_priority->data;
    p26_index i = 0; /* index in priority */
    for (p26_index z = 0; z < frame->ds; z++)
        for (p26_index y = 0; y < frame->cs; y++)
            for (p26_index x = 0; x < frame->rs; x++, i++)
                target[p26_frame_index(frame, x, y, z)] = (int32_t)value_at(priority, i);
}

/* qsort / bsearch order of doubles (no NaN: rejected before sorting). */
static int compare_doubles(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/*
 * Sorts the values of priority (no NaN) and removes the repetitions.
 * *values receives a new array (free() it) of *distinct_count increasing
 * values.
 */
static p26_status sorted_distinct_values(const p26_image *priority, double **values,
                                         p26_index *distinct_count)
{
    const p26_index count = pixel_count(priority);
    *values = NULL;
    if ((size_t)count > SIZE_MAX / sizeof(double))
        return p26_fail(P26_E_OVERFLOW, "priority too large to sort: %lld pixels",
                        (long long)count);
    double *sorted = malloc((size_t)count * sizeof(double));
    if (sorted == NULL)
        return p26_fail(P26_E_NOMEM, "cannot allocate %lld priority values", (long long)count);
    for (p26_index i = 0; i < count; i++)
        sorted[i] = value_at(priority, i);
    qsort(sorted, (size_t)count, sizeof(double), compare_doubles);
    p26_index distinct = 0;
    for (p26_index i = 0; i < count; i++)
        if (distinct == 0 || sorted[i] != sorted[distinct - 1])
            sorted[distinct++] = sorted[i];
    *values = sorted;
    *distinct_count = distinct;
    return P26_OK;
}

/*
 * Writes into the interior of framed_priority the dense rank of each
 * priority value: its position among the distinct values, in increasing
 * order.
 */
static p26_status rank_priority(const p26_image *priority, const p26_framing *frame,
                                p26_index max_rank, p26_image *framed_priority)
{
    double *values = NULL;
    p26_index distinct = 0;
    p26_status status = sorted_distinct_values(priority, &values, &distinct);
    if (status != P26_OK)
        return status;
    if (distinct - 1 > max_rank) {
        free(values);
        return p26_fail(P26_E_OVERFLOW,
                        "priority has %lld distinct values, at most %lld are supported",
                        (long long)distinct, (long long)(max_rank + 1));
    }
    int32_t *target = framed_priority->data;
    p26_index i = 0; /* index in priority */
    for (p26_index z = 0; z < frame->ds; z++)
        for (p26_index y = 0; y < frame->cs; y++)
            for (p26_index x = 0; x < frame->rs; x++, i++) {
                const double value = value_at(priority, i);
                const double *found =
                    bsearch(&value, values, (size_t)distinct, sizeof(double), compare_doubles);
                /* found is never NULL: every value of priority is in the array */
                target[p26_frame_index(frame, x, y, z)] = (int32_t)(found - values);
            }
    free(values);
    return P26_OK;
}

/*
 * Fills the interior of framed_priority (I32, zeroed) with the int32
 * priority given to Pink: the values themselves when possible, else their
 * ranks (see the top of the file). The frame keeps 0: it is background, and
 * Pink never reads the priority of a background point.
 */
static p26_status convert_priority(skeleton_kind kind, const p26_image *priority,
                                   const p26_framing *frame, p26_image *framed_priority)
{
    int pass_through = 0;
    const p26_status status = check_priority_values(priority, &pass_through);
    if (status != P26_OK)
        return status;
    if (!pass_through)
        return rank_priority(priority, frame, largest_rank(kind), framed_priority);
    copy_priority_in(priority, frame, framed_priority);
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Pink call                                                           */
/* ------------------------------------------------------------------ */

/* Arguments of skeleton_body(), the legacy part of the skeletons. */
typedef struct {
    skeleton_kind kind;
    int ndim;
    int32_t connectivity;
    struct xvimage *object;   /* Pink binary image, thinned in place */
    struct xvimage *priority; /* Pink 4-byte image of the same size */
    struct xvimage *inhibit;  /* Pink binary image of the same size, or NULL */
    int32_t succeeded;        /* result: Pink's return value, 0 on failure */
} skeleton_context;

/* Body run by p26_legacy_call(): the Pink function of the kind and dimension. */
static void skeleton_body(void *context)
{
    skeleton_context *call = context;
    if (call->kind == SKELETON_CURVILINEAR && call->ndim == 2)
        call->succeeded =
            lskelcurv(call->object, call->priority, call->inhibit, call->connectivity);
    else if (call->kind == SKELETON_CURVILINEAR)
        call->succeeded =
            lskelcurv3d(call->object, call->priority, call->inhibit, call->connectivity);
    else if (call->ndim == 2)
        call->succeeded =
            lskelubp2(call->object, call->priority, call->connectivity, call->inhibit);
    else
        call->succeeded =
            lskelubp3d2(call->object, call->priority, call->connectivity, call->inhibit);
}

/* The framed copies given to Pink. */
typedef struct {
    p26_image *object;   /* U8: PINK_OBJECT on the object, PINK_BACKGROUND elsewhere */
    p26_image *priority; /* I32: the priority given to Pink, 0 on the frame */
    p26_image *inhibit;  /* U8: 1 on the inhibited points; NULL without inhibit */
} framed_inputs;

static void free_framed_inputs(framed_inputs *framed)
{
    p26_image_free(framed->object);
    p26_image_free(framed->priority);
    p26_image_free(framed->inhibit);
}

/*
 * Allocates and fills the framed copies. priority is the caller's, or the
 * default distance map. On error, what was allocated stays in framed (free it).
 */
static p26_status build_framed_inputs(skeleton_kind kind, const p26_image *binary,
                                      const p26_image *priority, const p26_image *inhibit,
                                      const p26_framing *frame, framed_inputs *framed)
{
    p26_status status = p26_frame_alloc(frame, 0, &framed->object);
    if (status == P26_OK)
        status = p26_image_alloc(frame->ndim, frame->shape, P26_I32, &framed->priority);
    if (status == P26_OK && inhibit != NULL)
        status = p26_frame_alloc(frame, 0, &framed->inhibit);
    if (status == P26_OK)
        status = convert_priority(kind, priority, frame, framed->priority);
    if (status != P26_OK)
        return status;
    p26_frame_copy_mask_in(binary, NULL, frame, PINK_OBJECT, framed->object);
    if (inhibit != NULL)
        p26_frame_copy_mask_in(inhibit, NULL, frame, 1, framed->inhibit);
    return P26_OK;
}

/* Thins framed->object in place with the Pink function of the kind. */
static p26_status run_pink(skeleton_kind kind, int connectivity, const framed_inputs *framed)
{
    struct xvimage object, priority, inhibit;
    p26_status status = p26_to_xv(framed->object, &object);
    if (status == P26_OK)
        status = p26_to_xv(framed->priority, &priority);
    if (status == P26_OK && framed->inhibit != NULL)
        status = p26_to_xv(framed->inhibit, &inhibit);
    if (status != P26_OK)
        return status;

    const int ndim = framed->object->ndim;
    /* Pink's 3D skeletons free the 3D tables when they finish: nobody may hold them. */
    assert(ndim == 2 || topology3d_hold_count() == 0);
    skeleton_context call = {
        .kind = kind,
        .ndim = ndim,
        .connectivity = (int32_t)connectivity,
        .object = &object,
        .priority = &priority,
        .inhibit = framed->inhibit != NULL ? &inhibit : NULL,
        .succeeded = 0,
    };
    status = p26_legacy_call(skeleton_body, &call);
    if (status == P26_OK && call.succeeded == 0)
        /* with checked arguments, Pink returns 0 only when an allocation fails */
        status = p26_fail(P26_E_NOMEM, "Pink skeleton function: allocation failed");
    return status;
}

/* ------------------------------------------------------------------ */
/* Public functions                                                    */
/* ------------------------------------------------------------------ */

/* Common part of the two public functions. */
static p26_status skeleton(skeleton_kind kind, const p26_image *binary, int connectivity,
                           const p26_image *priority, const p26_image *inhibit, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = check_inputs(binary, connectivity, priority, inhibit);
    if (status != P26_OK)
        return status;
    p26_framing frame;
    status = p26_frame_make(binary, BORDER_WIDTH, &frame);
    if (status != P26_OK)
        return status;

    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    p26_image *distance = NULL;
    framed_inputs framed = {NULL, NULL, NULL};
    p26_image *result = NULL;
    if (priority == NULL) {
        status = p26_distance_map(binary, P26_DISTANCE_SQUARED_EUCLIDEAN, &distance);
        priority = distance;
    }
    if (status == P26_OK)
        status = build_framed_inputs(kind, binary, priority, inhibit, &frame, &framed);
    p26_image_free(distance); /* copied: no longer needed */
    if (status == P26_OK)
        status = p26_image_alloc(binary->ndim, binary->shape, P26_U8, &result);
    if (status == P26_OK)
        status = run_pink(kind, connectivity, &framed);
    if (status == P26_OK)
        p26_frame_copy_mask_out(framed.object, &frame, result);

    free_framed_inputs(&framed);
    if (status != P26_OK) {
        p26_image_free(result);
        return status;
    }
    *out = result;
    return P26_OK;
}

p26_status p26_ultimate_skeleton(const p26_image *binary, int connectivity,
                                 const p26_image *priority, const p26_image *inhibit,
                                 p26_image **out)
{
    return skeleton(SKELETON_ULTIMATE, binary, connectivity, priority, inhibit, out);
}

p26_status p26_curvilinear_skeleton(const p26_image *binary, int connectivity,
                                    const p26_image *priority, const p26_image *inhibit,
                                    p26_image **out)
{
    return skeleton(SKELETON_CURVILINEAR, binary, connectivity, priority, inhibit, out);
}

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
 * Distance maps of binary images (pink26/distance.h).
 *
 * This file wraps Pink's ldist.c: ldist (D4, D8, D6, D18, D26), lchamfrein
 * (5-7 chamfer, 2D) and lsedt_meijster (squared Euclidean, Meijster et al.
 * 2000). Pink's functions compute, for each point, the distance to the
 * nearest point of a set of "seed" points, and know nothing about the
 * outside of the image. pink26 works on a copy of the image surrounded by one
 * layer of background (the padded copy), so that the outside counts as
 * background, and gives back the interior of the result.
 *
 * Which Pink function reads which image:
 *  - ldist and lchamfrein compute the "external distance", the distance to
 *    the nearest NONZERO point. They get the image with object and
 *    background exchanged (as Pink's skeleton command does): the seeds are
 *    the background points.
 *  - lsedt_meijster computes the distance to the complement of the nonzero
 *    points, i.e. to the nearest ZERO point. It gets the image as it is.
 *    (Pink's skeleton command exchanges the image before calling it too,
 *    which gives the distance of the background to the object: not what a
 *    skeleton priority needs, and not what pink26 computes.)
 *
 * The Pink headers are included last: they define function-like macros named
 * voxel, pixel, depth, rowsize... that must not meet the pink26 headers.
 */

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <pink26/distance.h>
#include <pink26/image.h>
#include <pink26/status.h>
#include "legacy_guard.h"
#include "xv.h"

#include <ldist.h>

/* Width of the background layer added on each side of the image. */
enum { BORDER_WIDTH = 1 };

/* Pixel values of the Pink binary images. */
enum { PINK_BACKGROUND = 0, PINK_OBJECT = 255 };

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

/* Checks that kind is a distance of the dimension of the image. */
static p26_status check_kind(int ndim, p26_distance_kind kind)
{
    switch (kind) {
    case P26_DISTANCE_SQUARED_EUCLIDEAN:
        return P26_OK; /* 2D and 3D */
    case P26_DISTANCE_CHAMFER:
    case P26_DISTANCE_D4:
    case P26_DISTANCE_D8:
        if (ndim != 2)
            return p26_fail(P26_E_INVALID_ARG, "distance kind %d is for 2D images only", (int)kind);
        return P26_OK;
    case P26_DISTANCE_D6:
    case P26_DISTANCE_D18:
    case P26_DISTANCE_D26:
        if (ndim != 3)
            return p26_fail(P26_E_INVALID_ARG, "distance kind %d is for 3D images only", (int)kind);
        return P26_OK;
    default:
        return p26_fail(P26_E_INVALID_ARG, "unknown distance kind %d", (int)kind);
    }
}

/* ------------------------------------------------------------------ */
/* Padded copy                                                         */
/* ------------------------------------------------------------------ */

/* Shape of the padded copy: BORDER_WIDTH on each side of every axis (a 2D image has no z axis). */
static p26_status padded_shape(const p26_image *binary, p26_index shape[P26_MAX_NDIM])
{
    const p26_index max_side =
        PTRDIFF_MAX - 2 * BORDER_WIDTH; /* so that adding the border cannot wrap */
    for (int axis = 0; axis < binary->ndim; axis++) {
        if (binary->shape[axis] > max_side)
            return p26_fail(P26_E_OVERFLOW,
                            "image too large to add a border: %lld pixels along an axis",
                            (long long)binary->shape[axis]);
        shape[axis] = binary->shape[axis] + 2 * BORDER_WIDTH;
    }
    return P26_OK;
}

/*
 * Fills the padded copy (an allocated, zeroed U8 image). Pink's "seed"
 * pixels are PINK_OBJECT. With seeds_are_background, the seeds are the
 * background points of the image and the border (object and background
 * exchanged); otherwise the seeds are the object points (the border is
 * zero, as is the background).
 */
static void fill_padded(p26_image *padded, const p26_image *binary, int seeds_are_background)
{
    uint8_t *target = padded->data;
    const uint8_t *source = binary->data;
    const p26_index rs = p26_rs(binary), cs = p26_cs(binary), ds = p26_ds(binary);
    const p26_index z_border = binary->ndim == 3 ? BORDER_WIDTH : 0;
    const p26_index padded_rs = p26_rs(padded), padded_ps = padded_rs * p26_cs(padded);

    if (seeds_are_background)
        memset(target, PINK_OBJECT, (size_t)(padded_ps * p26_ds(padded)));
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++) {
            uint8_t *row =
                target + (z + z_border) * padded_ps + (y + BORDER_WIDTH) * padded_rs + BORDER_WIDTH;
            const uint8_t *source_row = source + (z * cs + y) * rs;
            for (p26_index x = 0; x < rs; x++) {
                const int is_object = source_row[x] != 0;
                if (seeds_are_background)
                    row[x] = is_object ? PINK_BACKGROUND : PINK_OBJECT;
                else
                    row[x] = is_object ? PINK_OBJECT : PINK_BACKGROUND;
            }
        }
}

/*
 * Copies the interior of the padded distances; the background of binary gets 0.
 * Returns P26_E_OVERFLOW if a distance is negative as int32 (it wrapped).
 */
static p26_status copy_interior(const p26_image *padded_dist, const p26_image *binary,
                                p26_image *out)
{
    const int32_t *source = padded_dist->data;
    int32_t *target = out->data;
    const uint8_t *object = binary->data;
    const p26_index rs = p26_rs(binary), cs = p26_cs(binary), ds = p26_ds(binary);
    const p26_index z_border = binary->ndim == 3 ? BORDER_WIDTH : 0;
    const p26_index padded_rs = p26_rs(padded_dist), padded_ps = padded_rs * p26_cs(padded_dist);

    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++) {
            const int32_t *row =
                source + (z + z_border) * padded_ps + (y + BORDER_WIDTH) * padded_rs + BORDER_WIDTH;
            for (p26_index x = 0; x < rs; x++) {
                const p26_index i = (z * cs + y) * rs + x;
                target[i] = object[i] != 0 ? row[x] : 0;
                if (target[i] < 0)
                    return p26_fail(P26_E_OVERFLOW, "a distance does not fit in int32");
            }
        }
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Pink call                                                           */
/* ------------------------------------------------------------------ */

/* Arguments of distance_body(), the legacy part of p26_distance_map(). */
typedef struct {
    struct xvimage *seeds;     /* Pink binary image */
    struct xvimage *distances; /* Pink 4-byte image of the same size */
    p26_distance_kind kind;
    int32_t succeeded; /* result: Pink's return value, 0 on failure */
} distance_context;

/* Body run by p26_legacy_call(): the Pink function of the kind. */
static void distance_body(void *context)
{
    distance_context *call = context;
    switch (call->kind) {
    case P26_DISTANCE_SQUARED_EUCLIDEAN:
        call->succeeded = lsedt_meijster(call->seeds, call->distances);
        break;
    case P26_DISTANCE_CHAMFER:
        call->succeeded = lchamfrein(call->seeds, call->distances);
        break;
    default: /* D4, D8, D6, D18, D26: the kind is Pink's connectivity argument */
        call->succeeded = ldist(call->seeds, (int32_t)call->kind, call->distances);
        break;
    }
}

/* ------------------------------------------------------------------ */
/* Public function                                                     */
/* ------------------------------------------------------------------ */

p26_status p26_distance_map(const p26_image *binary, p26_distance_kind kind, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = p26_image_validate(binary);
    if (status != P26_OK)
        return status;
    if (binary->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "binary image must be P26_U8, got dtype %d",
                        (int)binary->dtype);
    status = check_kind(binary->ndim, kind);
    if (status != P26_OK)
        return status;

    p26_index shape[P26_MAX_NDIM] = {1, 1, 1};
    status = padded_shape(binary, shape);
    if (status != P26_OK)
        return status;

    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    p26_image *padded = NULL;
    p26_image *padded_dist = NULL;
    p26_image *result = NULL;
    status = p26_image_alloc(binary->ndim, shape, P26_U8, &padded);
    if (status == P26_OK)
        status = p26_image_alloc(binary->ndim, shape, P26_I32, &padded_dist);
    if (status == P26_OK)
        status = p26_image_alloc(binary->ndim, binary->shape, P26_I32, &result);

    struct xvimage seeds, distances;
    if (status == P26_OK)
        status = p26_to_xv(padded, &seeds);
    if (status == P26_OK)
        status = p26_to_xv(padded_dist, &distances);
    if (status == P26_OK) {
        fill_padded(padded, binary, kind != P26_DISTANCE_SQUARED_EUCLIDEAN);
        distance_context call = {&seeds, &distances, kind, 0};
        status = p26_legacy_call(distance_body, &call);
        if (status == P26_OK && call.succeeded == 0)
            /* Pink returns 0 only when an allocation fails */
            status =
                p26_fail(P26_E_NOMEM, "Pink distance function %d: allocation failed", (int)kind);
    }
    if (status == P26_OK)
        status = copy_interior(padded_dist, binary, result);

    p26_image_free(padded);
    p26_image_free(padded_dist);
    if (status != P26_OK) {
        p26_image_free(result);
        return status;
    }
    *out = result;
    return P26_OK;
}

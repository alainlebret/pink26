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
 * End, curve and junction points (pink26/point_selection.h).
 *
 * This file wraps Pink's lptend, lptcurve and lptjunction (lseltopo.c).
 * Each of them works in place on a binary image: it computes the selected
 * points in a buffer of its own, then writes 255 on them and 0 everywhere
 * else in the image it was given.
 *
 * Frame: 1 pixel of background on each side, along z too in 3D. Pink never
 * selects a point of the border of its image (nonbord, nonbord3d, and the
 * tests of curve4 / curve8), and reads the 3 x 3 (x 3) neighborhood of
 * every other point. In the framed copy every pixel of the caller's image
 * is an inner point, whose neighbors outside the image are background: the
 * convention of pink26 (an infinite background around the image). A 3D
 * image of shape (1, H, W) becomes (3, H + 2, W + 2).
 *
 * Checks. Pink does not check the connectivity against the dimension (4 or
 * 8 on a 3D image reads the volume as one tall 2D image; 6 or 26 on a 2D
 * image selects nothing, every point being on a z-border) and accepts 18.
 * A wrong connectivity, a wrong data type or a failed allocation makes it
 * return 0 after a message on stderr. pink26 checks the image and the
 * connectivity first (topology_check_connectivity(), as the rest of
 * pink26/topology.h), so a return of 0 can only be the allocation failure
 * of Pink's buffer: P26_E_INTERNAL. In 3D, lptcurve's mctopo3d_init_topo3d()
 * aborts (P26_LEGACY_ABORT) when it cannot allocate the tables:
 * p26_legacy_call() turns that into P26_E_INTERNAL too.
 *
 * Sizes: lseltopo.c, nbvois4 / nbvois8 / curve4 / curve8 (mctopo.c) and the
 * 3D functions of mctopo3d.c index the pixels with index_t (int64); no
 * int32 count is involved. The only limits are those of p26_frame_make()
 * and p26_image_alloc().
 *
 * 3D tables. lptcurve with 6 or 26 calls mctopo3d_init_topo3d() and
 * mctopo3d_termine_topo3d() itself, outside the per-thread count of
 * topology.c (see topology_internal.h); lptend and lptjunction do not use
 * the tables. No public function holds the tables when it returns, so the
 * count is 0 here; debug builds assert it before every 3D call.
 *
 * The Pink headers are included last: they define function-like macros named
 * voxel, pixel, depth, rowsize... that must not meet the pink26 headers.
 */

#include <assert.h>
#include <stdint.h>
#include <pink26/image.h>
#include <pink26/point_selection.h>
#include <pink26/status.h>
#include "framing.h"
#include "legacy_guard.h"
#include "topology_internal.h"
#include "xv.h"

#include <lseltopo.h>

/* Width of the background frame added on each side of the image. */
enum { BORDER_WIDTH = 1 };

/* Value of the object points in the framed copy (Pink's binary images). */
enum { PINK_OBJECT = 255 };

/* The Pink functions of this file. */
typedef enum { PINK_END, PINK_CURVE, PINK_JUNCTION } pink_selector;

static const char *const selector_names[] = {"lptend", "lptcurve", "lptjunction"};

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

/* A valid P26_U8 image and a connectivity of its dimension (4 / 8 or 6 / 26). */
static p26_status check_inputs(const p26_image *binary, int connectivity)
{
    const p26_status status = p26_image_validate(binary);
    if (status != P26_OK)
        return status;
    if (binary->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "binary image must be P26_U8, got dtype %d",
                        (int)binary->dtype);
    return topology_check_connectivity(binary->ndim, connectivity);
}

/* ------------------------------------------------------------------ */
/* Pink call                                                           */
/* ------------------------------------------------------------------ */

/* Arguments of selection_body(), the legacy part of the selectors. */
typedef struct {
    pink_selector selector;
    struct xvimage *image; /* Pink binary image, replaced in place by the selection */
    int32_t connectivity;  /* Pink's connex */
    int32_t succeeded;     /* result: Pink's return value, 0 on failure */
} selection_context;

/* Body run by p26_legacy_call(): the chosen Pink function. */
static void selection_body(void *context)
{
    selection_context *call = context;
    switch (call->selector) {
    case PINK_END:
        call->succeeded = lptend(call->image, call->connectivity);
        break;
    case PINK_CURVE:
        call->succeeded = lptcurve(call->image, call->connectivity);
        break;
    case PINK_JUNCTION:
        call->succeeded = lptjunction(call->image, call->connectivity);
        break;
    default: /* the public functions pass one of the three values */
        call->succeeded = 0;
        break;
    }
}

/* Replaces the framed copy by Pink's selection (255 on the selected points, 0 elsewhere). */
static p26_status run_pink(pink_selector selector, int connectivity, p26_image *framed)
{
    struct xvimage image;
    p26_status status = p26_to_xv(framed, &image);
    if (status != P26_OK)
        return status;

    /* Pink's lptcurve frees the 3D tables when it finishes: nobody may hold them. */
    assert(framed->ndim == 2 || topology3d_hold_count() == 0);
    selection_context call = {
        .selector = selector,
        .image = &image,
        .connectivity = (int32_t)connectivity,
        .succeeded = 0,
    };
    status = p26_legacy_call(selection_body, &call);
    if (status == P26_OK && call.succeeded == 0)
        /* the arguments are checked before the call: only Pink's calloc can fail */
        status = p26_fail(P26_E_INTERNAL, "Pink's %s failed with checked arguments",
                          selector_names[selector]);
    return status;
}

/* ------------------------------------------------------------------ */
/* Public functions                                                    */
/* ------------------------------------------------------------------ */

/* Common part of the public functions. */
static p26_status select_points(pink_selector selector, const p26_image *binary, int connectivity,
                                p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = check_inputs(binary, connectivity);
    p26_framing frame;
    if (status == P26_OK)
        status = p26_frame_make(binary, BORDER_WIDTH, &frame);
    if (status != P26_OK)
        return status;

    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    p26_image *result = NULL;
    p26_image *framed = NULL;
    status = p26_image_alloc(binary->ndim, binary->shape, P26_U8, &result);
    if (status == P26_OK)
        status = p26_frame_alloc(&frame, 0, &framed);
    if (status == P26_OK) {
        p26_frame_copy_mask_in(binary, NULL, &frame, PINK_OBJECT, framed);
        status = run_pink(selector, connectivity, framed);
    }
    if (status == P26_OK)
        p26_frame_copy_mask_out(framed, &frame, result);

    p26_image_free(framed);
    if (status != P26_OK) {
        p26_image_free(result);
        return status;
    }
    *out = result;
    return P26_OK;
}

p26_status p26_end_points(const p26_image *binary, int connectivity, p26_image **out)
{
    return select_points(PINK_END, binary, connectivity, out);
}

p26_status p26_curve_points(const p26_image *binary, int connectivity, p26_image **out)
{
    return select_points(PINK_CURVE, binary, connectivity, out);
}

p26_status p26_junction_points(const p26_image *binary, int connectivity, p26_image **out)
{
    return select_points(PINK_JUNCTION, binary, connectivity, out);
}

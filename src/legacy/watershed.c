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
 * Topological watershed (pink26/watershed.h).
 *
 * This file wraps Pink's lwshedtopo.c: lwshedtopo_lwshedtopo (topological
 * watershed) and lwshedtopobin (binary watershed with markers). Both spread
 * the maxima of their image, in place. pink26 gives them a copy of the image
 * inverted (255 - v), with no frame, and inverts the result back, as Pink's
 * commands wshedtopo and watershed do without their option i.
 *
 * No frame. Pink's component tree handles the border of the image itself
 * (voisin() and its 3D versions return -1 outside the image), and an
 * outside at level 0 would merge the minima that touch the side.
 *
 * Checks before the call, all of them before any copy:
 *   - connectivity: Pink's lwshedtopobin_classic imposes the markers in the
 *     image BEFORE it tests the connexity, so a refused connexity would
 *     still modify the image (here: our copy);
 *   - size: Pink counts the points in int32_t (N = rs * cs * ds), and sizes
 *     its LCA tables in int32_t: at most 2^25 points (see
 *     WATERSHED_MAX_POINTS);
 *   - markers: an empty marker image makes Pink's reconsTree climb above the
 *     root of the tree and read CT->flags[-1]. The marker image is scanned
 *     only after the size check, so a huge descriptor is never read.
 *
 * Markers. lwshedtopobin tests marker points with G[i] != 0, and copies the
 * marker image itself (lwshedtopobin_classic writes 255 on it). pink26
 * gives it a 0/1 copy, which keeps the caller's image out of Pink's reach.
 *
 * Output of lwshedtopobin: NDG_MAX (255) on the spread maxima (the basins,
 * in Pink's inverted orientation), NDG_MIN (0) elsewhere (the lines).
 * pink26 returns 1 where Pink returns 0.
 *
 * Errors. Pink's functions return 0 after a message on stderr when an
 * allocation fails or an argument is wrong; pink26 checks every argument
 * before the call. Pink's Watershed() returns silently, leaving the
 * watershed unfinished, if its LCA tables cannot be allocated: that case
 * cannot be detected here.
 *
 * The Pink headers are included last: they define function-like macros named
 * voxel, pixel, depth, rowsize... that must not meet the pink26 headers.
 */

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include <pink26/image.h>
#include <pink26/status.h>
#include <pink26/watershed.h>
#include "legacy_guard.h"
#include "xv.h"

#include <lwshedtopo.h>

/* Pink's limit: N = rs * cs * ds is an int32_t. */
#define PINK_MAX_POINTS ((p26_index)INT32_MAX)

/*
 * pink26's limit, below Pink's: LCApreprocess (lwshedtopo.c) computes the
 * sizes logn * nbRepresent and j * nbRepresent, and Watershed() the size
 * 2 * nbnodes - 1, in int32_t. With N <= 2^25 points, nbnodes <= N, so
 * nbRepresent = 2 * nbnodes - 1 < 2^26, logn = ceil(log2(nbRepresent)) <= 26
 * and every product stays below 26 * 2^26 < 2^31. Above, an image with very
 * many minima would give wrong allocation sizes (about 8 x 10^7 points).
 */
#define WATERSHED_MAX_POINTS ((p26_index)1 << 25)

/* The highest gray level: the inversion maps v to GRAY_MAX - v. */
enum { GRAY_MAX = 255 };

/* Values of the binary output. */
enum { BASIN = 0, LINE = 1 };

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

static p26_index point_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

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

/* Connectivity of the minima and the basins: 4 or 8 in 2D, 6, 18 or 26 in 3D. */
static p26_status check_connectivity(int ndim, int connectivity)
{
    if (ndim == 2 && (connectivity == 4 || connectivity == 8))
        return P26_OK;
    if (ndim == 3 && (connectivity == 6 || connectivity == 18 || connectivity == 26))
        return P26_OK;
    return p26_fail(P26_E_INVALID_ARG, "connectivity of a %dD watershed must be %s, got %d", ndim,
                    ndim == 2 ? "4 or 8" : "6, 18 or 26", connectivity);
}

/*
 * The two size limits, the larger one first: more than INT32_MAX points do
 * not fit Pink's int32_t point count (P26_E_OVERFLOW); more than 2^25
 * points fit it, but not the int32_t sizes of Pink's LCA tables
 * (P26_E_UNSUPPORTED).
 */
static p26_status check_size(const p26_image *image)
{
    if (point_count(image) > PINK_MAX_POINTS)
        return p26_fail(P26_E_OVERFLOW, "Pink's watershed handles at most %lld points",
                        (long long)PINK_MAX_POINTS);
    if (point_count(image) > WATERSHED_MAX_POINTS)
        return p26_fail(P26_E_UNSUPPORTED,
                        "pink26's watershed handles at most %lld points (int32_t sizes of Pink's "
                        "lowest-common-ancestor tables)",
                        (long long)WATERSHED_MAX_POINTS);
    return P26_OK;
}

/* Checks the marker image against image (already validated, within Pink's size). */
static p26_status check_markers(const p26_image *markers, const p26_image *image)
{
    if (markers == NULL)
        return p26_fail(P26_E_INVALID_ARG, "markers is NULL");
    const p26_status status = p26_image_validate(markers);
    if (status != P26_OK)
        return status;
    if (markers->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "markers must be P26_U8, got dtype %d", (int)markers->dtype);
    int same = markers->ndim == image->ndim;
    for (int axis = 0; same && axis < image->ndim; axis++)
        same = markers->shape[axis] == image->shape[axis];
    if (!same)
        return p26_fail(P26_E_INVALID_ARG,
                        "markers must have the shape of the image (%dD %lld x %lld x %lld), "
                        "got %dD %lld x %lld x %lld",
                        image->ndim, (long long)p26_ds(image), (long long)p26_cs(image),
                        (long long)p26_rs(image), markers->ndim, (long long)p26_ds(markers),
                        (long long)p26_cs(markers), (long long)p26_rs(markers));
    const uint8_t *m = markers->data;
    const p26_index n = point_count(markers);
    for (p26_index i = 0; i < n; i++)
        if (m[i] != 0)
            return P26_OK;
    return p26_fail(P26_E_INVALID_ARG, "markers must contain at least one point");
}

/* The checks common to both functions; *out is set to NULL first. */
static p26_status check_common(const p26_image *image, int connectivity, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    p26_status status = check_image(image);
    if (status == P26_OK)
        status = check_connectivity(image->ndim, connectivity);
    if (status == P26_OK)
        status = check_size(image);
    return status;
}

/* ------------------------------------------------------------------ */
/* Pink call                                                           */
/* ------------------------------------------------------------------ */

/* Arguments of watershed_body(), the legacy part. */
typedef struct {
    struct xvimage *image;   /* Pink grayscale image, inverted, modified in place */
    struct xvimage *markers; /* 0/1 marker image, or NULL for lwshedtopo_lwshedtopo */
    int32_t connectivity;    /* Pink's connex */
    int32_t succeeded;       /* result: Pink's return value, 0 on failure */
} watershed_context;

/* Body run by p26_legacy_call(). */
static void watershed_body(void *context)
{
    watershed_context *call = context;
    call->succeeded = call->markers == NULL
                          ? lwshedtopo_lwshedtopo(call->image, call->connectivity)
                          : lwshedtopobin(call->image, call->markers, call->connectivity);
}

/* Runs Pink on work (in place), with markers (0/1) or NULL. */
static p26_status run_pink(p26_image *work, const p26_image *markers, int connectivity)
{
    struct xvimage xv_work, xv_markers;
    p26_status status = p26_to_xv(work, &xv_work);
    if (status == P26_OK && markers != NULL)
        status = p26_to_xv(markers, &xv_markers);
    if (status != P26_OK)
        return status;
    watershed_context call = {
        .image = &xv_work,
        .markers = markers != NULL ? &xv_markers : NULL,
        .connectivity = (int32_t)connectivity,
        .succeeded = 0,
    };
    status = p26_legacy_call(watershed_body, &call);
    if (status == P26_OK && call.succeeded == 0)
        /* every argument Pink could refuse is checked before the call */
        status = p26_fail(P26_E_INTERNAL, "Pink's watershed failed with checked arguments");
    return status;
}

/* ------------------------------------------------------------------ */
/* Public functions                                                    */
/* ------------------------------------------------------------------ */

/*
 * The common part, after the checks: work := 255 - image, Pink, then the
 * result back into work (watershed: 255 - v; lines: 1 where Pink gave 0).
 * markers: NULL for the topological watershed, else the caller's (checked).
 */
static p26_status apply(const p26_image *image, const p26_image *markers, int connectivity,
                        p26_image **out)
{
    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    p26_image *work = NULL, *binary_markers = NULL;
    const p26_index n = point_count(image);
    p26_status status = p26_image_alloc(image->ndim, image->shape, P26_U8, &work);
    if (status == P26_OK && markers != NULL)
        status = p26_image_alloc(image->ndim, image->shape, P26_U8, &binary_markers);
    if (status == P26_OK) {
        const uint8_t *in = image->data;
        uint8_t *w = work->data;
        for (p26_index i = 0; i < n; i++)
            w[i] = (uint8_t)(GRAY_MAX - in[i]);
        if (markers != NULL) {
            const uint8_t *m = markers->data;
            uint8_t *b = binary_markers->data;
            for (p26_index i = 0; i < n; i++)
                b[i] = m[i] != 0;
        }
        status = run_pink(work, binary_markers, connectivity);
    }
    if (status == P26_OK) {
        uint8_t *w = work->data;
        for (p26_index i = 0; i < n; i++)
            w[i] = markers == NULL ? (uint8_t)(GRAY_MAX - w[i]) : (w[i] == 0 ? LINE : BASIN);
    }

    p26_image_free(binary_markers);
    if (status != P26_OK) {
        p26_image_free(work);
        return status;
    }
    *out = work;
    return P26_OK;
}

p26_status p26_topological_watershed(const p26_image *image, int connectivity, p26_image **out)
{
    const p26_status status = check_common(image, connectivity, out);
    if (status != P26_OK)
        return status;
    return apply(image, NULL, connectivity, out);
}

p26_status p26_watershed_lines(const p26_image *image, const p26_image *markers, int connectivity,
                               p26_image **out)
{
    p26_status status = check_common(image, connectivity, out);
    if (status == P26_OK)
        status = check_markers(markers, image);
    if (status != P26_OK)
        return status;
    return apply(image, markers, connectivity, out);
}

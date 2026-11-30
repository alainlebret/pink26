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
 * Framed copies of an image (private to the library).
 *
 * Pink's operators know nothing about the outside of an image: they never
 * touch a point of its border, or abort when an object lies there. pink26
 * therefore works on a copy surrounded by a frame of constant pixels, and
 * gives back the interior of the result. This file holds the geometry of
 * such a copy and the functions that move pixels between the original and
 * the copy. Limits that belong to one Pink function (the number of pixels
 * it can index, for instance) stay with its caller, which reads
 * p26_frame_pixel_count().
 *
 * The frame is `width` pixels thick on each side along x and y, and along z
 * in 3D only: a 2D image has no z axis.
 */

#ifndef PINK26_INTERNAL_FRAMING_H
#define PINK26_INTERNAL_FRAMING_H

#include <stdint.h>
#include <pink26/image.h>
#include <pink26/status.h>

/** Geometry of the framed copy of an image. */
typedef struct {
    int ndim;
    p26_index shape[P26_MAX_NDIM]; /* framed shape, NumPy order */
    p26_index rs, cs, ds;          /* interior sizes along x, y, z (ds = 1 in 2D) */
    p26_index width;               /* frame width along x and y, and along z in 3D */
    p26_index framed_rs, framed_ps;
} p26_framing;

/**
 * Fills the geometry of the framed copy of image.
 *
 * @param image Validated image; only its shape is read.
 * @param width Thickness of the frame, at least 0.
 * @param frame Receives the geometry.
 * @return P26_OK; P26_E_OVERFLOW if a side cannot grow by the frame, or if
 *         the framed pixel count exceeds PTRDIFF_MAX.
 */
p26_status p26_frame_make(const p26_image *image, p26_index width, p26_framing *frame);

/** Number of pixels of the framed copy, frame included. */
p26_index p26_frame_pixel_count(const p26_framing *frame);

/** Index in the framed copy of the interior point (x, y, z). */
p26_index p26_frame_index(const p26_framing *frame, p26_index x, p26_index y, p26_index z);

/**
 * Allocates a framed U8 image whose pixels all equal fill.
 *
 * @return P26_OK; the errors of p26_image_alloc(). *framed is NULL on error.
 */
p26_status p26_frame_alloc(const p26_framing *frame, uint8_t fill, p26_image **framed);

/**
 * Writes on_value in the framed U8 image at the interior points where mask
 * is nonzero and, if within is not NULL, where within is nonzero too. The
 * other pixels keep their value. mask and within are U8 with the interior
 * shape.
 */
void p26_frame_copy_mask_in(const p26_image *mask, const p26_image *within,
                            const p26_framing *frame, uint8_t on_value, p26_image *framed);

/** Copies the U8 image source into the interior of the framed U8 image, verbatim. */
void p26_frame_copy_values_in(const p26_image *source, const p26_framing *frame, p26_image *framed);

/** Copies the interior of the framed U8 image into out (U8) as 0/1. */
void p26_frame_copy_mask_out(const p26_image *framed, const p26_framing *frame, p26_image *out);

/** Copies the interior of the framed U8 image into out (U8), verbatim. */
void p26_frame_copy_values_out(const p26_image *framed, const p26_framing *frame, p26_image *out);

#endif

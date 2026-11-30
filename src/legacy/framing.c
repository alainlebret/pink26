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
 * Framed copies of an image: see src/include/framing.h.
 */

#include <stdint.h>
#include <string.h>
#include "framing.h"

p26_status p26_frame_make(const p26_image *image, p26_index width, p26_framing *frame)
{
    const p26_index max_side = PTRDIFF_MAX - 2 * width; /* adding the frame cannot wrap */
    frame->ndim = image->ndim;
    frame->width = width;
    for (int axis = 0; axis < P26_MAX_NDIM; axis++)
        frame->shape[axis] = 1;
    for (int axis = 0; axis < image->ndim; axis++) {
        if (image->shape[axis] > max_side)
            return p26_fail(P26_E_OVERFLOW,
                            "image too large to add a frame: %lld pixels along an axis",
                            (long long)image->shape[axis]);
        frame->shape[axis] = image->shape[axis] + 2 * width;
    }
    frame->rs = p26_rs(image);
    frame->cs = p26_cs(image);
    frame->ds = p26_ds(image);

    /* the framed pixel count must fit in p26_index */
    p26_index count = 1;
    for (int axis = 0; axis < image->ndim; axis++) {
        if (count > PTRDIFF_MAX / frame->shape[axis])
            return p26_fail(P26_E_OVERFLOW, "image too large to add a frame: too many pixels");
        count *= frame->shape[axis];
    }
    frame->framed_rs = frame->shape[image->ndim - 1];
    frame->framed_ps = frame->framed_rs * frame->shape[image->ndim - 2];
    return P26_OK;
}

p26_index p26_frame_pixel_count(const p26_framing *frame)
{
    return frame->shape[0] * frame->shape[1] * frame->shape[2];
}

p26_index p26_frame_index(const p26_framing *frame, p26_index x, p26_index y, p26_index z)
{
    const p26_index z_width = frame->ndim == 3 ? frame->width : 0;
    return (z + z_width) * frame->framed_ps + (y + frame->width) * frame->framed_rs + x +
           frame->width;
}

p26_status p26_frame_alloc(const p26_framing *frame, uint8_t fill, p26_image **framed)
{
    p26_status status = p26_image_alloc(frame->ndim, frame->shape, P26_U8, framed);
    if (status == P26_OK)
        memset((*framed)->data, fill, (size_t)p26_frame_pixel_count(frame));
    return status;
}

void p26_frame_copy_mask_in(const p26_image *mask, const p26_image *within,
                            const p26_framing *frame, uint8_t on_value, p26_image *framed)
{
    const uint8_t *source = mask->data;
    const uint8_t *allowed = within != NULL ? within->data : NULL;
    uint8_t *target = framed->data;
    p26_index i = 0; /* index in mask */
    for (p26_index z = 0; z < frame->ds; z++)
        for (p26_index y = 0; y < frame->cs; y++)
            for (p26_index x = 0; x < frame->rs; x++, i++)
                if (source[i] != 0 && (allowed == NULL || allowed[i] != 0))
                    target[p26_frame_index(frame, x, y, z)] = on_value;
}

void p26_frame_copy_values_in(const p26_image *source, const p26_framing *frame, p26_image *framed)
{
    const uint8_t *values = source->data;
    uint8_t *target = framed->data;
    p26_index i = 0; /* index in source */
    for (p26_index z = 0; z < frame->ds; z++)
        for (p26_index y = 0; y < frame->cs; y++)
            for (p26_index x = 0; x < frame->rs; x++, i++)
                target[p26_frame_index(frame, x, y, z)] = values[i];
}

void p26_frame_copy_mask_out(const p26_image *framed, const p26_framing *frame, p26_image *out)
{
    const uint8_t *source = framed->data;
    uint8_t *target = out->data;
    p26_index i = 0; /* index in out */
    for (p26_index z = 0; z < frame->ds; z++)
        for (p26_index y = 0; y < frame->cs; y++)
            for (p26_index x = 0; x < frame->rs; x++, i++)
                target[i] = source[p26_frame_index(frame, x, y, z)] != 0;
}

void p26_frame_copy_values_out(const p26_image *framed, const p26_framing *frame, p26_image *out)
{
    const uint8_t *source = framed->data;
    uint8_t *target = out->data;
    p26_index i = 0; /* index in out */
    for (p26_index z = 0; z < frame->ds; z++)
        for (p26_index y = 0; y < frame->cs; y++)
            for (p26_index x = 0; x < frame->rs; x++, i++)
                target[i] = source[p26_frame_index(frame, x, y, z)];
}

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
 * Allocation, wrapping and geometry of p26_image (see pink26/image.h).
 */

#include <stdint.h>
#include <stdlib.h>
#include <pink26/image.h>

/*
 * Computes a * b into *product unless it would exceed limit.
 * Returns 1 if the product exceeds limit (and leaves *product untouched),
 * 0 otherwise. Testing a > limit / b first means a * b is only evaluated
 * when it fits, so it can never wrap around.
 */
static int product_exceeds(uint64_t a, uint64_t b, uint64_t limit, uint64_t *product)
{
    if (b != 0 && a > limit / b)
        return 1;
    *product = a * b;
    return 0;
}

size_t p26_dtype_size(p26_dtype dtype)
{
    /* The cast lets the switch handle values outside the enum. */
    switch ((int)dtype) {
    case P26_U8:
        return sizeof(uint8_t);
    case P26_I32:
        return sizeof(int32_t);
    case P26_F32:
        return sizeof(float);
    case P26_F64:
        return sizeof(double);
    default:
        return 0;
    }
}

p26_status p26_checked_count(int ndim, const p26_index *shape, p26_dtype dtype,
                             p26_index *pixel_count, size_t *byte_count)
{
    /* PTRDIFF_MAX, not SIZE_MAX: pointer differences inside the image must
       stay defined, and p26_index must hold every pixel index. */
    const uint64_t limit = (uint64_t)PTRDIFF_MAX;
    uint64_t pixels = 1;
    uint64_t bytes = 0;
    size_t element_size;

    if (ndim != 2 && ndim != 3)
        return p26_fail(P26_E_INVALID_ARG, "ndim must be 2 or 3, got %d", ndim);
    if (shape == NULL)
        return p26_fail(P26_E_INVALID_ARG, "shape is NULL");
    element_size = p26_dtype_size(dtype);
    if (element_size == 0)
        return p26_fail(P26_E_TYPE, "unknown dtype %d", (int)dtype);

    for (int i = 0; i < ndim; i++) {
        if (shape[i] <= 0)
            return p26_fail(P26_E_INVALID_ARG, "shape[%d] = %lld must be positive", i,
                            (long long)shape[i]);
        if (product_exceeds(pixels, (uint64_t)shape[i], limit, &pixels))
            return p26_fail(P26_E_OVERFLOW, "image has too many pixels (shape[%d] = %lld)", i,
                            (long long)shape[i]);
    }
    if (product_exceeds(pixels, (uint64_t)element_size, limit, &bytes))
        return p26_fail(P26_E_OVERFLOW, "image size in bytes exceeds the addressable limit");

    if (pixel_count != NULL)
        *pixel_count = (p26_index)pixels;
    if (byte_count != NULL)
        *byte_count = (size_t)bytes;
    return P26_OK;
}

/*
 * Common part of p26_image_alloc and p26_image_wrap. With allocate_data set,
 * data is ignored and zeroed pixels are allocated (and owned); otherwise the
 * descriptor points to data without owning it.
 */
static p26_status create_image(int ndim, const p26_index *shape, p26_dtype dtype, void *data,
                               int allocate_data, p26_image **out)
{
    /* Initialised: gcc -O3 cannot see that P26_OK implies both are set. */
    p26_index pixel_count = 0;
    size_t byte_count = 0;
    p26_image *image;
    p26_status status;

    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out is NULL");
    status = p26_checked_count(ndim, shape, dtype, &pixel_count, &byte_count);
    if (status != P26_OK)
        return status;

    image = (p26_image *)calloc(1, sizeof *image);
    if (image == NULL)
        return p26_fail(P26_E_NOMEM, "cannot allocate image descriptor");
    if (allocate_data) {
        data = calloc((size_t)pixel_count, p26_dtype_size(dtype));
        if (data == NULL) {
            free(image);
            return p26_fail(P26_E_NOMEM, "cannot allocate %zu bytes for image data", byte_count);
        }
    }

    image->ndim = ndim;
    image->shape[0] = shape[0];
    image->shape[1] = shape[1];
    image->shape[2] = (ndim == 3) ? shape[2] : 1;
    image->dtype = dtype;
    image->data = data;
    image->owns_data = allocate_data;
    for (int axis = 0; axis < P26_MAX_NDIM; axis++)
        image->voxel[axis] = 1.0;
    *out = image;
    return P26_OK;
}

p26_status p26_image_alloc(int ndim, const p26_index *shape, p26_dtype dtype, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    return create_image(ndim, shape, dtype, NULL, 1, out);
}

p26_status p26_image_wrap(int ndim, const p26_index *shape, p26_dtype dtype, void *data,
                          p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (data == NULL)
        return p26_fail(P26_E_INVALID_ARG, "data is NULL");
    return create_image(ndim, shape, dtype, data, 0, out);
}

void p26_image_free(p26_image *img)
{
    if (img == NULL)
        return;
    if (img->owns_data)
        free(img->data);
    free(img);
}

p26_status p26_image_validate(const p26_image *img)
{
    if (img == NULL)
        return p26_fail(P26_E_INVALID_ARG, "image is NULL");
    if (img->data == NULL)
        return p26_fail(P26_E_INVALID_ARG, "image data is NULL");
    /* The geometry rules are those of p26_image_alloc(): one place only. */
    return p26_checked_count(img->ndim, img->shape, img->dtype, NULL, NULL);
}

/* shape is in NumPy order, so x is always the last axis and y the one
   before it, whatever ndim is. */

p26_index p26_rs(const p26_image *img)
{
    return img->shape[img->ndim - 1];
}

p26_index p26_cs(const p26_image *img)
{
    return img->shape[img->ndim - 2];
}

p26_index p26_ds(const p26_image *img)
{
    return (img->ndim == 3) ? img->shape[0] : 1;
}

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

/**
 * @file
 * The image descriptor shared by every pink26 operator.
 *
 * A p26_image is a 2D or 3D array of pixels stored contiguously, x varying
 * fastest, with the shape given in NumPy order (slowest axis first) so that
 * the Python bindings can share the memory without copying.
 *
 * Names inherited from Pink: rs (row size, the width along x), cs (column
 * size, the height along y) and ds (depth size, along z) mirror Pink's
 * rowsize(), colsize() and depth(). Pixel (x, y, z) has index
 * i = z * rs * cs + y * rs + x, as in Pink.
 */

#ifndef PINK26_IMAGE_H
#define PINK26_IMAGE_H

#include <stddef.h>
#include <pink26/status.h>

/** Largest number of axes of an image. */
enum { P26_MAX_NDIM = 3 };

/** Pixel type. The values are Pink's VFF_TYP_* codes, so they convert as is. */
typedef enum {
    P26_U8 = 1,  /**< uint8_t (VFF_TYP_1_BYTE) */
    P26_I32 = 4, /**< int32_t (VFF_TYP_4_BYTE) */
    P26_F32 = 5, /**< float (VFF_TYP_FLOAT) */
    P26_F64 = 6  /**< double (VFF_TYP_DOUBLE) */
} p26_dtype;

/** A 2D or 3D image. */
typedef struct {
    int ndim;                      /**< 2 or 3. */
    p26_index shape[P26_MAX_NDIM]; /**< 2D: (cs, rs, 1); 3D: (ds, cs, rs). */
    p26_dtype dtype;               /**< Pixel type. */
    void *data;                    /**< Pixels, C-contiguous, x fastest. */
    int owns_data;                 /**< 1 if p26_image_free() releases data. */
    double voxel[P26_MAX_NDIM];    /**< Voxel size along x, y, z; 1.0 by default. */
} p26_image;

/**
 * Size in bytes of one pixel of the given type.
 *
 * @param dtype Pixel type (any value).
 * @return 1, 4, 4 or 8; 0 for a value that is not a p26_dtype.
 */
size_t p26_dtype_size(p26_dtype dtype);

/**
 * Validates an image geometry and computes its pixel and byte counts.
 *
 * The products are checked: no intermediate result may exceed PTRDIFF_MAX.
 *
 * @param ndim        2 or 3.
 * @param shape       ndim positive values, NumPy order (see p26_image).
 * @param dtype       Pixel type.
 * @param pixel_count Receives the number of pixels; may be NULL.
 * @param byte_count  Receives the size of the pixel data in bytes; may be NULL.
 * @return P26_OK;
 *         P26_E_INVALID_ARG if ndim is not 2 or 3, shape is NULL or a value
 *         of shape is not positive;
 *         P26_E_TYPE if dtype is unknown;
 *         P26_E_OVERFLOW if the pixel or byte count exceeds PTRDIFF_MAX.
 *         On error, *pixel_count and *byte_count are left untouched.
 */
p26_status p26_checked_count(int ndim, const p26_index *shape, p26_dtype dtype,
                             p26_index *pixel_count, size_t *byte_count);

/**
 * Allocates an image whose pixels are all zero.
 *
 * @param ndim  2 or 3.
 * @param shape ndim positive values, NumPy order. For ndim == 2,
 *              image->shape[2] is set to 1.
 * @param dtype Pixel type.
 * @param out   Set to NULL on entry; receives the new image (owns_data = 1,
 *              voxel sizes 1.0). The caller releases it with
 *              p26_image_free().
 * @return P26_OK;
 *         P26_E_INVALID_ARG if out is NULL or the geometry is invalid;
 *         P26_E_TYPE, P26_E_OVERFLOW as p26_checked_count();
 *         P26_E_NOMEM if an allocation fails.
 *         On error, *out stays NULL.
 */
p26_status p26_image_alloc(int ndim, const p26_index *shape, p26_dtype dtype, p26_image **out);

/**
 * Creates an image descriptor over pixels owned by the caller (no copy).
 *
 * @param ndim  2 or 3.
 * @param shape ndim positive values, NumPy order.
 * @param dtype Pixel type.
 * @param data  Pixels, C-contiguous; must hold the whole image and outlive
 *              the descriptor. p26_image_free() does not release it.
 * @param out   Set to NULL on entry; receives the new descriptor
 *              (owns_data = 0, voxel sizes 1.0).
 * @return P26_OK;
 *         P26_E_INVALID_ARG if data or out is NULL or the geometry is invalid;
 *         P26_E_TYPE, P26_E_OVERFLOW as p26_checked_count();
 *         P26_E_NOMEM if the descriptor cannot be allocated.
 *         On error, *out stays NULL.
 */
p26_status p26_image_wrap(int ndim, const p26_index *shape, p26_dtype dtype, void *data,
                          p26_image **out);

/**
 * Releases an image descriptor, and its pixels if it owns them.
 *
 * @param img Image to release; NULL is accepted and does nothing.
 */
void p26_image_free(p26_image *img);

/**
 * Checks that a caller-supplied image descriptor can be used safely.
 *
 * Images made by p26_image_alloc() or p26_image_wrap() are always valid. The
 * fields of a p26_image are public, though, so a function that receives one
 * from its caller calls this first, before it reads the shape (p26_rs() of
 * an image with ndim 0 would read outside img->shape) or the pixels.
 *
 * @param img Image to check.
 * @return P26_OK;
 *         P26_E_INVALID_ARG if img or img->data is NULL, img->ndim is not
 *         2 or 3, or a value of img->shape is not positive;
 *         P26_E_TYPE if img->dtype is unknown;
 *         P26_E_OVERFLOW if the pixel or byte count exceeds PTRDIFF_MAX.
 */
p26_status p26_image_validate(const p26_image *img);

/**
 * Row size: number of pixels along x (Pink's rowsize).
 * @param img A valid image (not NULL, ndim 2 or 3); not checked.
 * @return The number of pixels of a row, shape[ndim - 1].
 */
p26_index p26_rs(const p26_image *img);

/**
 * Column size: number of pixels along y (Pink's colsize).
 * @param img A valid image (not NULL, ndim 2 or 3); not checked.
 * @return The number of rows, shape[ndim - 2].
 */
p26_index p26_cs(const p26_image *img);

/**
 * Depth size: number of pixels along z (Pink's depth); 1 for a 2D image.
 * @param img A valid image (not NULL, ndim 2 or 3); not checked.
 * @return The number of planes, shape[0] for a 3D image; 1 for a 2D image.
 */
p26_index p26_ds(const p26_image *img);

#endif /* PINK26_IMAGE_H */

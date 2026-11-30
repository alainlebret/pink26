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
 * Adapter between p26_image and Pink's struct xvimage (see src/include/xv.h).
 *
 * Both descriptors use the same memory layout for the pixels (x fastest)
 * and the same type codes (p26_dtype values are Pink's VFF_TYP_* codes), so
 * converting one into the other only translates the header fields.
 */

#include <string.h>
#include "xv.h"

/*
 * Maps a p26_dtype to a Pink storage type; returns 0 if Pink has none.
 * The codes are equal (see p26_dtype), but spelling the mapping out keeps
 * the adapter correct even if one of the two enums changes.
 */
static int pink_type_from_dtype(p26_dtype dtype, int32_t *storage_type)
{
    switch (dtype) {
    case P26_U8:
        *storage_type = VFF_TYP_1_BYTE;
        return 1;
    case P26_I32:
        *storage_type = VFF_TYP_4_BYTE;
        return 1;
    case P26_F32:
        *storage_type = VFF_TYP_FLOAT;
        return 1;
    case P26_F64:
        *storage_type = VFF_TYP_DOUBLE;
        return 1;
    default:
        return 0;
    }
}

p26_status p26_to_xv(const p26_image *img, struct xvimage *xv)
{
    if (img == NULL || xv == NULL)
        return p26_fail(P26_E_INVALID_ARG, "p26_to_xv: NULL argument");
    /* img comes from the caller: check it before p26_rs() reads its shape. */
    p26_status status = p26_image_validate(img);
    if (status != P26_OK)
        return status;
    int32_t storage_type;
    if (!pink_type_from_dtype(img->dtype, &storage_type))
        return p26_fail(P26_E_TYPE, "p26_to_xv: no Pink storage type for dtype %d",
                        (int)img->dtype);
    p26_index rs = p26_rs(img);
    p26_index cs = p26_cs(img);
    p26_index ds = p26_ds(img);

    memset(xv, 0, sizeof *xv);
    xv->name = NULL;
    xv->row_size = rs;
    xv->col_size = cs;
    xv->depth_size = ds;
    xv->time_size = 1;
    xv->num_data_bands = 1;
    xv->data_storage_type = storage_type;
    xv->xdim = img->voxel[0];
    xv->ydim = img->voxel[1];
    xv->zdim = img->voxel[2];
    xv->xmin = 0;
    xv->xmax = rs - 1;
    xv->ymin = 0;
    xv->ymax = cs - 1;
    xv->zmin = 0;
    xv->zmax = ds - 1;
    xv->memoryOwned = 0;
    xv->image_data = img->data;
    return P26_OK;
}

/* Maps a Pink storage type to a p26_dtype; returns 0 if pink26 has none. */
static int dtype_from_pink_type(int32_t storage_type, p26_dtype *dtype)
{
    switch (storage_type) {
    case VFF_TYP_1_BYTE:
        *dtype = P26_U8;
        return 1;
    case VFF_TYP_4_BYTE:
        *dtype = P26_I32;
        return 1;
    case VFF_TYP_FLOAT:
        *dtype = P26_F32;
        return 1;
    case VFF_TYP_DOUBLE:
        *dtype = P26_F64;
        return 1;
    default:
        return 0;
    }
}

p26_status p26_from_xv(const struct xvimage *xv, p26_image **out)
{
    if (out != NULL)
        *out = NULL;
    if (xv == NULL || out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "p26_from_xv: NULL argument");
    if (xv->num_data_bands != 1)
        return p26_fail(P26_E_UNSUPPORTED,
                        "p26_from_xv: num_data_bands = %lld, only 1 is supported",
                        (long long)xv->num_data_bands);
    if (xv->time_size < 1)
        return p26_fail(P26_E_INVALID_ARG, "p26_from_xv: time_size = %lld must be positive",
                        (long long)xv->time_size);
    if (xv->time_size > 1)
        return p26_fail(P26_E_UNSUPPORTED, "p26_from_xv: time_size = %lld, only 1 is supported",
                        (long long)xv->time_size);
    p26_dtype dtype;
    if (!dtype_from_pink_type(xv->data_storage_type, &dtype))
        return p26_fail(P26_E_TYPE, "p26_from_xv: unsupported data_storage_type %d",
                        (int)xv->data_storage_type);

    /* Checked here because the depth decides ndim below; the row and column
       sizes are checked by p26_image_wrap(). */
    if (xv->depth_size < 1)
        return p26_fail(P26_E_INVALID_ARG, "p26_from_xv: depth_size = %lld must be positive",
                        (long long)xv->depth_size);

    /* Pink stores no ndim: a depth of 1 means a 2D image. */
    int ndim = (xv->depth_size > 1) ? 3 : 2;
    p26_index shape[P26_MAX_NDIM];
    if (ndim == 3) {
        shape[0] = xv->depth_size;
        shape[1] = xv->col_size;
        shape[2] = xv->row_size;
    } else {
        shape[0] = xv->col_size;
        shape[1] = xv->row_size;
        shape[2] = 1;
    }

    p26_image *img = NULL;
    p26_status status = p26_image_wrap(ndim, shape, dtype, xv->image_data, &img);
    if (status != P26_OK)
        return status;
    img->voxel[0] = xv->xdim;
    img->voxel[1] = xv->ydim;
    img->voxel[2] = xv->zdim;
    *out = img;
    return P26_OK;
}

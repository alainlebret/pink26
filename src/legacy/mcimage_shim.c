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
 * pink26 shim for the image memory functions of Pink's mcimage.c.
 *
 * Pink's mcimage.c mixes these functions with image I/O (readimage,
 * writeimage...) that pink26 does not admit. Modules admitted from Pink call
 * only the functions below; this file provides them, with Pink's semantics
 * (NULL or 0 on failure, name copied, memoryOwned = 1 on images allocated
 * here) and with checked size arithmetic: Pink multiplies dimensions in
 * index_t without checking.
 *
 * Differences from Pink: no message on stderr (the reason is recorded with
 * p26_fail(), readable through p26_last_error()); sizes that are not
 * positive are rejected; nothing is leaked on a failure path.
 *
 * Only the functions that admitted modules call are provided. Pink's
 * mcimage.c itself is never compiled into the library.
 */

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pink26/status.h>
#include "mccodimage.h"
#include "mcimage.h"

/*
 * Bytes per pixel of a Pink storage type; 0 if the type is unknown.
 * Same table as Pink's allocimage().
 */
static size_t pink_element_size(int32_t type)
{
    switch (type) {
    case VFF_TYP_BIT:
    case VFF_TYP_1_BYTE:
        return 1;
    case VFF_TYP_2_BYTE:
        return 2;
    case VFF_TYP_4_BYTE:
        return 4;
    case VFF_TYP_FLOAT:
        return sizeof(float);
    case VFF_TYP_DOUBLE:
        return sizeof(double);
    case VFF_TYP_COMPLEX:
        return 2 * sizeof(float);
    case VFF_TYP_DCOMPLEX:
        return 2 * sizeof(double);
    default:
        return 0;
    }
}

/*
 * Multiplies *total by factor. Returns 0 if the result would exceed
 * PTRDIFF_MAX (the same limit as p26_checked_count()), *total is then
 * unspecified. factor and *total must not be negative.
 */
static int multiply_within_limit(uint64_t *total, uint64_t factor)
{
    const uint64_t limit = (uint64_t)PTRDIFF_MAX;
    if (factor != 0 && *total > limit / factor)
        return 0;
    *total *= factor;
    return 1;
}

/*
 * Size in bytes of the pixel buffer of an image with these dimensions and
 * this storage type. Returns 0 (with a message recorded) if the type is
 * unknown, a dimension is not positive, or the size exceeds PTRDIFF_MAX.
 */
static int buffer_size(const char *who, index_t rs, index_t cs, index_t ds, index_t ts, index_t nb,
                       int32_t type, size_t *bytes)
{
    const size_t element = pink_element_size(type);
    if (element == 0) {
        (void)p26_fail(P26_E_TYPE, "%s: bad data type %d", who, (int)type);
        return 0;
    }
    const index_t sizes[] = {rs, cs, ds, ts, nb};
    uint64_t total = element;
    for (size_t i = 0; i < sizeof sizes / sizeof sizes[0]; i++) {
        if (sizes[i] <= 0) {
            (void)p26_fail(P26_E_INVALID_ARG, "%s: image size %lld must be positive", who,
                           (long long)sizes[i]);
            return 0;
        }
        if (!multiply_within_limit(&total, (uint64_t)sizes[i])) {
            (void)p26_fail(P26_E_OVERFLOW, "%s: image too large", who);
            return 0;
        }
    }
    *bytes = (size_t)total;
    return 1;
}

/* Copies a string into a new allocation; NULL if text is NULL or on failure. */
static char *duplicate_name(const char *text)
{
    if (text == NULL)
        return NULL;
    const size_t length = strlen(text) + 1;
    char *copy = malloc(length);
    if (copy != NULL)
        memcpy(copy, text, length);
    return copy;
}

/*
 * Allocates a zeroed image of any Pink time and band counts. Shared by
 * allocimage() and copyimage(); who names the caller in error messages.
 * Stores the size of the pixel buffer in *bytes. Returns NULL on failure.
 */
static struct xvimage *alloc_multi(const char *who, const char *name, index_t rs, index_t cs,
                                   index_t ds, index_t ts, index_t nb, int32_t type, size_t *bytes)
{
    if (!buffer_size(who, rs, cs, ds, ts, nb, type, bytes))
        return NULL;

    struct xvimage *image = calloc(1, sizeof *image);
    if (image == NULL) {
        (void)p26_fail(P26_E_NOMEM, "%s: out of memory", who);
        return NULL;
    }
    image->image_data = calloc(1, *bytes);
    image->name = duplicate_name(name);
    if (image->image_data == NULL || (name != NULL && image->name == NULL)) {
        free(image->image_data);
        free(image->name);
        free(image);
        (void)p26_fail(P26_E_NOMEM, "%s: out of memory", who);
        return NULL;
    }

    image->memoryOwned = 1;
    image->row_size = rs;
    image->col_size = cs;
    image->depth_size = ds;
    image->time_size = ts;
    image->num_data_bands = nb;
    image->data_storage_type = type;
    return image;
}

/**
 * \brief Allocates a zeroed image (Pink: mcimage.c, allocimage()).
 *
 * Time size and band count are 1, voxel sizes and region of interest are 0.
 * The name is copied. The image owns its pixels (memoryOwned = 1).
 *
 * \param name Name of the image, copied; may be NULL
 * \param rs Row size (x)
 * \param cs Column size (y)
 * \param ds Depth (z)
 * \param dt Pink storage type (VFF_TYP_*)
 * \return The image, or NULL if the type is unknown, a size is not positive,
 *         the size overflows or memory is short.
 */
struct xvimage *allocimage(char *name, index_t rs, index_t cs, index_t ds, int32_t dt)
{
    size_t bytes;
    return alloc_multi("allocimage", name, rs, cs, ds, 1, 1, dt, &bytes);
}

/**
 * \brief Sets every pixel to zero (Pink: mcimage.c, razimage()).
 *
 * An image of unknown storage type is left untouched.
 *
 * \param f The image
 */
void razimage(struct xvimage *f)
{
    size_t bytes;
    if (!buffer_size("razimage", f->row_size, f->col_size, f->depth_size, f->time_size,
                     f->num_data_bands, f->data_storage_type, &bytes))
        return;
    memset(f->image_data, 0, bytes);
}

/**
 * \brief Frees an image and, if it owns them, its pixels (Pink: mcimage.c,
 *        freeimage()).
 *
 * The name is freed too. Pink's version crashes on NULL; this one ignores it.
 *
 * \param image The image, or NULL
 */
void freeimage(struct xvimage *image)
{
    if (image == NULL)
        return;
    free(image->name);
    if (image->memoryOwned)
        free(image->image_data);
    free(image);
}

/**
 * \brief Deep copy of an image (Pink: mcimage.c, copyimage()).
 *
 * Copies size, type, time size, band count, name and pixels. The copy owns
 * its pixels. Voxel sizes and region of interest are not copied (Pink does
 * not copy them either).
 *
 * \param f The image
 * \return The copy, or NULL on failure.
 */
struct xvimage *copyimage(struct xvimage *f)
{
    size_t bytes;
    struct xvimage *copy =
        alloc_multi("copyimage", f->name, f->row_size, f->col_size, f->depth_size, f->time_size,
                    f->num_data_bands, f->data_storage_type, &bytes);
    if (copy == NULL)
        return NULL;
    memcpy(copy->image_data, f->image_data, bytes);
    return copy;
}

/**
 * \brief Copies the pixels of an image into another one (Pink: mcimage.c,
 *        copy2image()).
 *
 * The two images must have the same row, column and depth sizes and the same
 * storage type. Deviation from Pink: the time sizes and band counts must be
 * equal too (Pink compares only the three sizes, then copies source's whole
 * buffer, which can overrun dest).
 *
 * \param dest Destination image
 * \param source Source image
 * \return 1 on success, 0 if the sizes, time sizes, band counts or types differ.
 */
int32_t copy2image(struct xvimage *dest, struct xvimage *source)
{
    if (dest->row_size != source->row_size || dest->col_size != source->col_size ||
        dest->depth_size != source->depth_size || dest->time_size != source->time_size ||
        dest->num_data_bands != source->num_data_bands) {
        (void)p26_fail(P26_E_INVALID_ARG, "copy2image: incompatible image sizes");
        return 0;
    }
    if (dest->data_storage_type != source->data_storage_type) {
        (void)p26_fail(P26_E_TYPE, "copy2image: incompatible image types");
        return 0;
    }
    size_t bytes;
    if (!buffer_size("copy2image", source->row_size, source->col_size, source->depth_size,
                     source->time_size, source->num_data_bands, source->data_storage_type, &bytes))
        return 0;
    memmove(dest->image_data, source->image_data, bytes);
    return 1;
}

/**
 * \brief Converts an image to float, in place (Pink: mcimage.c,
 *        convertfloat()).
 *
 * Accepts VFF_TYP_1_BYTE, VFF_TYP_4_BYTE (converted) and VFF_TYP_FLOAT (left
 * as is). On success *f1 points to a new image (name not kept) and the old one
 * is freed. On failure *f1 is unchanged.
 *
 * \param f1 Address of the image pointer
 * \return 1 on success, 0 on failure (other type, or allocation failed).
 */
int32_t convertfloat(struct xvimage **f1)
{
    struct xvimage *source = *f1;
    const int32_t type = source->data_storage_type;
    if (type == VFF_TYP_FLOAT)
        return 1;
    if (type != VFF_TYP_1_BYTE && type != VFF_TYP_4_BYTE) {
        (void)p26_fail(P26_E_TYPE, "convertfloat: bad data type %d", (int)type);
        return 0;
    }

    struct xvimage *result =
        allocimage(NULL, source->row_size, source->col_size, source->depth_size, VFF_TYP_FLOAT);
    if (result == NULL)
        return 0;
    const index_t count = source->row_size * source->col_size * source->depth_size;
    float *out = FLOATDATA(result);
    if (type == VFF_TYP_1_BYTE) {
        const uint8_t *in = UCHARDATA(source);
        for (index_t i = 0; i < count; i++)
            out[i] = (float)in[i];
    } else {
        const int32_t *in = SLONGDATA(source);
        for (index_t i = 0; i < count; i++)
            out[i] = (float)in[i];
    }
    freeimage(source);
    *f1 = result;
    return 1;
}

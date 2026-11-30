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
 * Adapter between p26_image and Pink's struct xvimage (private).
 *
 * Legacy Pink operators work on struct xvimage. These two functions let
 * pink26 call them without copying pixels: both directions share the data.
 */

#ifndef PINK26_INTERNAL_XV_H
#define PINK26_INTERNAL_XV_H

#include <pink26/image.h>
#include <pink26/status.h>
#include "mccodimage.h"
#include "mcimage.h"
#include "mcutil.h"

/**
 * Fills xv so that it describes img, without copying the pixels.
 *
 * xv->image_data aliases img->data (memoryOwned = 0, name = NULL); img must
 * outlive every use of xv, and xv must not be passed to Pink's freeimage().
 *
 * @param img Image to describe; checked with p26_image_validate().
 * @param xv  Descriptor to fill (all fields are overwritten on success).
 * @return P26_OK;
 *         P26_E_INVALID_ARG if img or xv is NULL, or img is invalid;
 *         P26_E_TYPE, P26_E_OVERFLOW as p26_image_validate().
 */
p26_status p26_to_xv(const p26_image *img, struct xvimage *xv);

/**
 * Creates a non-owning p26_image over the pixels of xv (owns_data = 0).
 *
 * Pink stores no number of dimensions: an image of depth 1 becomes a 2D
 * p26_image, a deeper one a 3D p26_image.
 *
 * @param xv  Pink image; its data must outlive the result.
 * @param out Receives the new descriptor (released with p26_image_free(),
 *            which leaves the pixels alone).
 * @return P26_OK;
 *         P26_E_INVALID_ARG if xv, out or xv->image_data is NULL, or a size
 *         of xv (row_size, col_size, depth_size, time_size) is not positive;
 *         P26_E_UNSUPPORTED if num_data_bands != 1 or time_size > 1;
 *         P26_E_TYPE for a storage type other than VFF_TYP_1_BYTE,
 *         VFF_TYP_4_BYTE, VFF_TYP_FLOAT, VFF_TYP_DOUBLE;
 *         P26_E_OVERFLOW, P26_E_NOMEM as p26_image_wrap().
 *         *out is NULL on error.
 */
p26_status p26_from_xv(const struct xvimage *xv, p26_image **out);

#endif /* PINK26_INTERNAL_XV_H */

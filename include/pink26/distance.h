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
 * Distance maps of binary images.
 *
 * The distance of an object point to the background is the length of the
 * shortest path, or the straight-line distance, to the nearest background
 * point. Every image is surrounded by an infinite background, so the points
 * of the image frame are at distance 1 from the outside (as for
 * p26_simple_points()).
 *
 * The distances are those of Pink's ldist.c (Couprie, ESIEE): see
 * p26_distance_kind for the exact definition of each one.
 */

#ifndef PINK26_DISTANCE_H
#define PINK26_DISTANCE_H

#include <pink26/image.h>
#include <pink26/status.h>

/**
 * Kind of distance. The value of the D4 ... D26 constants is the number of
 * the neighbors used (Pink's connectivity argument); SQUARED_EUCLIDEAN
 * and CHAMFER are 0 and 1.
 */
typedef enum {
    /**
     * Squared Euclidean distance dx^2 + dy^2 (+ dz^2) to the nearest
     * background point, exact (Meijster, Roerdink and Hesselink 2000;
     * Pink's lsedt_meijster). 2D and 3D. Squared, so the values are integers.
     */
    P26_DISTANCE_SQUARED_EUCLIDEAN = 0,
    /**
     * 5-7 chamfer distance (Pink's lchamfrein): a step to a 4-neighbor costs
     * 5 and a step to a diagonal neighbor costs 7, so that the distance is
     * about 5 times the Euclidean distance. For a background point at offset
     * (dx, dy) it is 5 * max(|dx|, |dy|) + 2 * min(|dx|, |dy|). 2D only
     * (Pink's chamfer also exists in 3D, with weights 4, 5 and 6; pink26
     * does not offer it).
     */
    P26_DISTANCE_CHAMFER = 1,
    /** City-block distance |dx| + |dy|: steps between 4-neighbors. 2D. */
    P26_DISTANCE_D4 = 4,
    /** Chessboard distance max(|dx|, |dy|): steps between 8-neighbors. 2D. */
    P26_DISTANCE_D8 = 8,
    /** City-block distance |dx| + |dy| + |dz|: steps between 6-neighbors. 3D. */
    P26_DISTANCE_D6 = 6,
    /** Steps between 18-neighbors (distance between D6 and D26). 3D. */
    P26_DISTANCE_D18 = 18,
    /** Chessboard distance max(|dx|, |dy|, |dz|): 26-neighbors. 3D. */
    P26_DISTANCE_D26 = 26
} p26_distance_kind;

/**
 * Computes, for every object point, the distance to the nearest background
 * point; the outside of the image counts as background.
 *
 * Pink computes the D4 ... D26 and chamfer distances on an image whose object
 * and background are exchanged (its "external distance"); the squared
 * Euclidean distance is computed on the image as it is. In every case pink26
 * works on a copy of the image with a frame of background and gives back the
 * interior.
 *
 * Range: the squared Euclidean distance is computed in 32 bits; it is exact
 * when the largest possible value, (rs + 2)^2 + (cs + 2)^2 [+ (ds + 2)^2 in
 * 3D], is at most INT32_MAX: about 32000 pixels along each side in 2D, and
 * 26000 in a cubic volume. Beyond that the call may return
 * P26_E_OVERFLOW if a value is negative as int32, but a wrapped value that
 * stays positive is not detected: do not rely on larger images. The other
 * distances are at most 7 times the image diameter and never wrap.
 *
 * Complexity: O(N) time and memory for the squared Euclidean distance and
 * the D4 ... D26 distances (N is the number of pixels); the chamfer distance
 * repeats two passes over the image until nothing changes (a few passes,
 * at most about the image diameter).
 *
 * @param binary P26_U8 image; any nonzero value is an object point.
 * @param kind   Kind of distance, see p26_distance_kind.
 * @param out    Set to NULL on entry; receives a new P26_I32 image of the
 *               shape of binary (released with p26_image_free()): 0 on the
 *               background, the distance (at least 1) on the object.
 * @return P26_OK;
 *         P26_E_INVALID_ARG if out is NULL, binary is not a valid image,
 *         kind is unknown, or kind does not match the dimension (CHAMFER, D4
 *         and D8 are 2D only; D6, D18 and D26 are 3D only);
 *         P26_E_TYPE if binary is not P26_U8;
 *         P26_E_OVERFLOW if the image with its frame is too large, or a squared
 *         Euclidean distance does not fit in int32 (see Range);
 *         P26_E_NOMEM if an allocation fails (including inside Pink);
 *         P26_E_INTERNAL if the admitted Pink code aborted.
 *         On error, *out stays NULL.
 */
p26_status p26_distance_map(const p26_image *binary, p26_distance_kind kind, p26_image **out);

#endif /* PINK26_DISTANCE_H */

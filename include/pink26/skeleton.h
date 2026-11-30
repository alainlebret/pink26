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
 * Homotopic skeletons of binary images.
 *
 * A point of the object is simple when removing it does not change the
 * topology of the image (see pink26/topology.h: T(p) = T-bar(p) = 1,
 * Bertrand 1994). A homotopic thinning removes simple points one at a time.
 * Each removal keeps the topology, so the result has exactly the topology of
 * the input:
 *   - the same connected components of the object (none disappears, none
 *     splits);
 *   - the same holes in 2D (components of the background);
 *   - in 3D, the same cavities (enclosed components of the background) and
 *     the same tunnels (the handle of a cup, the hole of a torus).
 * The result is always a subset of the input.
 *
 * Which simple point goes first matters for the shape of the result, not for
 * its topology. A priority image decides: among the simple points, the one
 * with the LOWEST priority value is removed first. The default priority is the
 * squared Euclidean distance to the background, so the thinning peels the
 * object from its boundary inwards and the skeleton stays near the middle of
 * the object (Couprie, Coeurjolly and Zrour 2007, "Discrete bisector function
 * and Euclidean skeleton in 2D and 3D", Image and Vision Computing 25(10)).
 *
 * Pink takes integer priorities. pink26 passes an integer priority to Pink
 * unchanged (P26_I32, P26_U8, or P26_F32 / P26_F64 whose values are all
 * integers) when every value lies in [-71582788, 71582786], the range where
 * Pink's int32 key priority * 30 + d of the 3D curvilinear skeleton cannot
 * overflow; the default distance map is passed unchanged too. Any other
 * priority (non-integer floats, integers out of that range) is replaced by
 * the dense rank of its values (0 for the smallest, equal values get equal
 * ranks), which keeps their order exactly: float values that differ only
 * slightly are never merged.
 *
 * For the ultimate skeleton and the 2D curvilinear skeleton only the ORDER of
 * the priority values matters: two priority images that sort the points in
 * the same way give the same skeleton. For the 3D curvilinear skeleton the
 * differences between values matter too (see p26_curvilinear_skeleton()).
 *
 * Points of equal priority are processed in a fixed order: the result is
 * deterministic, and always a correct skeleton. That order depends on the size of the image, though
 * (Pink's priority queue reorganizes itself when it grows): the same object
 * inside a larger background may give another, equally valid, skeleton when
 * many priorities are equal.
 *
 * Border convention: as everywhere in pink26, the image is surrounded by an
 * infinite background. An object that touches the frame is thinned as if the
 * outside were background: a bar that crosses the whole image shrinks to a
 * point, its ends are not held by the frame.
 *
 * The algorithms are those of Pink's lskeletons.c (Couprie, ESIEE): lskelubp2
 * and lskelcurv, with their 3D versions. Reference: G. Bertrand and
 * M. Couprie, "Transformations topologiques discretes", in Geometrie discrete
 * et images numeriques (D. Coeurjolly, A. Montanvert, J.-M. Chassery, eds),
 * Hermes, 2007, pp. 187-209 (cited [BC07] by Pink).
 */

#ifndef PINK26_SKELETON_H
#define PINK26_SKELETON_H

#include <pink26/image.h>
#include <pink26/status.h>

/**
 * Ultimate homotopic skeleton (Pink's lskelubp2 and lskelubp3d2, with or
 * without inhibit image; [BC07]).
 *
 * Repeats until no point changes: choose the object point x, outside
 * inhibit, of lowest priority among the simple points, and remove it. The
 * result has no simple point left outside inhibit: it is the thinnest set
 * with the topology of the input. A component without holes (2D), or
 * without tunnels and cavities (3D), usually shrinks to a single point; an
 * annulus becomes a closed curve; a torus a closed curve around its hole.
 *
 * @param binary       P26_U8 image, 2D or 3D; any nonzero value is an object
 *                     point.
 * @param connectivity Connectivity of the object: 4 or 8 in 2D, 6 or 26 in
 *                     3D (the background has the complementary one).
 * @param priority     NULL for the default priority, the squared Euclidean
 *                     distance to the background (P26_DISTANCE_SQUARED_EUCLIDEAN
 *                     of pink26/distance.h); otherwise an image of the shape of
 *                     binary, of type P26_U8, P26_I32, P26_F32 or P26_F64
 *                     (no NaN). Lower values are removed first; only their
 *                     order matters (see above). Values on the background
 *                     are ignored, but they count for the range test and the
 *                     ranking above.
 * @param inhibit      NULL, or a P26_U8 image of the shape of binary: its
 *                     nonzero points are never removed (they stay in the
 *                     result if they are object points).
 * @param out          Set to NULL on entry; receives a new P26_U8 image of the
 *                     shape of binary, 1 on the skeleton and 0 elsewhere
 *                     (released with p26_image_free()).
 * @return P26_OK;
 *         P26_E_INVALID_ARG if out is NULL, binary, priority or inhibit is not
 *         a valid image, connectivity does not match the dimension,
 *         priority or inhibit has another shape than binary, or priority
 *         holds a NaN;
 *         P26_E_UNSUPPORTED if connectivity is 18;
 *         P26_E_TYPE if binary or inhibit is not P26_U8, or the type of
 *         priority is unknown;
 *         P26_E_OVERFLOW if the image with its one-pixel frame is too large,
 *         or a ranked priority has more than INT32_MAX distinct values;
 *         P26_E_NOMEM if an allocation fails (including inside Pink);
 *         P26_E_INTERNAL if the admitted Pink code aborted.
 *         On error, *out stays NULL.
 *
 * Complexity: O(N log N) time for N pixels (Pink's priority queue; each
 * point enters it a bounded number of times; sorting a ranked priority costs
 * as much), and a few bytes per pixel of memory: the framed copies of the
 * object (1 byte), the priority (4 bytes) and the inhibit image (1 byte),
 * the default distance map (4 bytes) or the sorted values of a ranked
 * priority (8 bytes), both freed before the thinning, and Pink's per-pixel
 * flags.
 */
p26_status p26_ultimate_skeleton(const p26_image *binary, int connectivity,
                                 const p26_image *priority, const p26_image *inhibit,
                                 p26_image **out);

/**
 * Curvilinear homotopic skeleton (Pink's lskelcurv, lskelcurv3d; [BC07]).
 *
 * The same thinning as p26_ultimate_skeleton(), except that the points that
 * become 1D isthmuses during the thinning (points where the object is locally
 * a curve: T > 1) are kept as well. The branches of the object are kept as
 * thin curves, their ends may move a little inward: a thick cross becomes a
 * thin cross with its four arms, where the ultimate skeleton would reduce it
 * to a point.
 *
 * Pink's rule (lskeletons.c): a point x is constrained, and never removed,
 * when T(x) > 1 at the start (2D and 3D) or after the removal of a
 * neighbor (3D); in 2D, after the removal of a neighbor, when T-bar(x) > 1.
 * The constrained points and the inhibit points are not removed; the other
 * simple points are removed in priority order. The result therefore
 * usually still has simple points (the ends of the curves).
 *
 * Two consequences of that rule. The end of a thick branch is kept a little
 * inside the branch (for a 3-pixel-wide arm, 2 pixels from its tip): its
 * last pixels are removed with the first layer. And the function is not
 * idempotent: on a curve that is already one pixel thick, the end points
 * have T = 1, are not constrained and are removed, so each new call
 * shortens every open curve by one pixel at each end.
 *
 * In 3D, Pink orders the points by the key priority * 30 + d, where d (0 to
 * 44) describes which 6-neighbors are background: the direction breaks the
 * ties between equal priorities, and can also reorder points whose
 * priorities differ by 1. So the differences between priority values matter,
 * not only their order: priorities p and 100 p can give different 3D
 * curvilinear skeletons (both homotopic).
 *
 * Batches. In 2D, and in 3D with connectivity 6, Pink removes the points in
 * batches and updates the constraints after each batch; a batch is the set
 * of keys with the same key / 10, truncated toward zero (in 2D the key is
 * priority * 10 + d with d at most 9, so a batch is one priority value).
 * The truncation toward zero shifts the batches around zero: for priority
 * -1 only the points with d = 0 (key -10) stay in batch -1, the others (keys
 * -9 to -1) merge into batch 0. In 3D the key is priority * 30 + d, so a
 * batch is a range of 10 consecutive keys, not one priority value. The
 * result is still homotopic.
 *
 * @param binary       As p26_ultimate_skeleton().
 * @param connectivity As p26_ultimate_skeleton().
 * @param priority     As p26_ultimate_skeleton().
 * @param inhibit      As p26_ultimate_skeleton().
 * @param out          As p26_ultimate_skeleton().
 * @return As p26_ultimate_skeleton(); P26_E_OVERFLOW when a ranked priority
 *         has more than 71582787 distinct values (Pink multiplies it by 30
 *         in int32).
 *
 * Complexity: as p26_ultimate_skeleton().
 */
p26_status p26_curvilinear_skeleton(const p26_image *binary, int connectivity,
                                    const p26_image *priority, const p26_image *inhibit,
                                    p26_image **out);

#endif /* PINK26_SKELETON_H */

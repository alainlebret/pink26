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
 * Cross-section topology of grayscale images, for the tests of the
 * grayscale operators (see tests/support/gray_topology.c).
 *
 * The section of level k of a P26_U8 image f is the binary image
 * {p : f(p) >= k}. connectivity is always the connectivity of the MINIMA
 * (4 or 8 in 2D, 6 or 26 in 3D), as in pink26/grayscale.h: the sections use
 * the complementary one (8, 4, 26, 6). For the topology of a section, the
 * outside of the image counts as background. The destructible and
 * constructible points are counted only off the border of the image, the
 * points that Pink may modify (pink26/grayscale.h).
 *
 * The topology of a section is p26_topology_signature_of(), written
 * independently of the library; the simple points come from the library's
 * p26_simple_points() (itself checked against an independent reference in
 * the topology tests).
 */

#ifndef PINK26_TEST_GRAY_TOPOLOGY_H
#define PINK26_TEST_GRAY_TOPOLOGY_H

#include <pink26/image.h>

/*
 * 1 if, for every level k in 1..255, the sections {a >= k} and {b >= k} have
 * the same p26_topology_signature (object in the complement of
 * connectivity, background in connectivity, the outside of the image
 * counting as background); 0 otherwise (also when the shapes differ or an
 * allocation fails).
 */
int p26_sections_have_same_topology(const p26_image *a, const p26_image *b, int connectivity);

/*
 * Number of points p off the border of f, with f(p) > g(p) (g = condition,
 * NULL = 0), that are destructible: p simple, for the object connectivity
 * complementary to connectivity, in the section {f >= f(p)}. The border
 * points are never counted: Pink never modifies them. -1 on error.
 */
p26_index p26_count_destructible(const p26_image *f, int connectivity, const p26_image *g);

/*
 * Same for the constructible points off the border, with f(p) < g(p)
 * (NULL = 255): p simple, for connectivity, in the complement {f <= f(p)}
 * of the section {f > f(p)}. -1 on error.
 */
p26_index p26_count_constructible(const p26_image *f, int connectivity, const p26_image *g);

/*
 * Topological watershed ([Ber05], [CNB05]; see pink26/watershed.h). These
 * two helpers have no frame and no outside: the image is the whole graph,
 * with the adjacency of connectivity (4 or 8 in 2D, 6, 18 or 26 in 3D) for
 * the adjacency of the points and for the components. The lower section of
 * f at level k is {p : f(p) < k}.
 */

/*
 * 1 if b is an extension of a ([Ber05] definitions 12 and 13), the
 * characterisation of "b is a W-thinning of a" ([Ber05] theorem 7, [CNB05]
 * theorem 8): for every level k in 1..256, {a < k} is a subset of {b < k}
 * and each connectivity-component of {b < k} contains exactly one
 * connectivity-component of {a < k}. Then {a < k} and {b < k} have the same
 * number of components, but the converse does not hold: equal counts are
 * not enough. 0 otherwise (also when the shapes differ, connectivity is not
 * accepted, or an allocation fails).
 */
int p26_lower_sections_match(const p26_image *a, const p26_image *b, int connectivity);

/*
 * Number of W-destructible points of f ([Ber05] definitions 7 and 9,
 * [CNB05] definition 4): points p adjacent (in connectivity) to exactly one
 * connectivity-component of {f < f(p)}, i.e. p has a lower neighbour and
 * all its lower neighbours lie in the same component of {f < f(p)}. -1 on
 * error (connectivity not accepted, allocation failure).
 */
p26_index p26_count_w_destructible(const p26_image *f, int connectivity);

/*
 * Geodesic reconstruction of seeds in mask (P26_U8 images of the same shape,
 * nonzero = in the set): a new P26_U8 image, 1 on the points of mask linked
 * in mask (for connectivity, accepted values as above) to a point of mask
 * that is also a seed, 0 elsewhere. NULL on error.
 */
p26_image *p26_geodesic_reconstruction(const p26_image *mask, const p26_image *seeds,
                                       int connectivity);

#endif /* PINK26_TEST_GRAY_TOPOLOGY_H */

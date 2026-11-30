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
 * Topological signature of a binary image, for the tests (see
 * tests/support/topology_signature.c). It is written independently of the
 * library: the number of components of the object and of the background
 * (breadth-first search, the outside of the image counting as background)
 * and, in 3D, the Euler characteristic of the object. In 2D the two
 * component counts determine the topology; in 3D the background count gives
 * the cavities, and the Euler characteristic (components - tunnels +
 * cavities) then gives the tunnels.
 */

#ifndef PINK26_TEST_TOPOLOGY_SIGNATURE_H
#define PINK26_TEST_TOPOLOGY_SIGNATURE_H

#include <pink26/image.h>

/* Components of object and background, and in 3D the Euler characteristic. */
typedef struct {
    p26_index object_components;     /* -1 if the computation ran out of memory */
    p26_index background_components; /* the outside included; -1 on failure */
    p26_index euler;                 /* 3D only; 0 in 2D */
} p26_topology_signature;

/**
 * Topological signature of a binary image (nonzero = object).
 *
 * @param binary       2D or 3D image of bytes.
 * @param connectivity Connectivity of the object: 4 or 8 in 2D, 6 or 26 in 3D;
 *                     the background uses the complementary one.
 * @return The signature; both component counts are -1 on allocation failure.
 */
p26_topology_signature p26_topology_signature_of(const p26_image *binary, int connectivity);

/** 1 if both signatures are valid and equal, 0 otherwise. */
int p26_topology_signature_equal(p26_topology_signature a, p26_topology_signature b);

/** Number of object (nonzero) points of a byte image. */
p26_index p26_count_object_points(const p26_image *binary);

/** 1 if every object point of a is an object point of b (same shape). */
int p26_is_subset(const p26_image *a, const p26_image *b);

#endif

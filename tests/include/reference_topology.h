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
 * Reference implementation of the topological numbers, written from the
 * definitions of Bertrand 1994 only (tests/support/reference_topology.c).
 * It shares no code with src/ and does not call Pink: it is the independent
 * side of the exhaustive comparisons.
 *
 * Neighborhood layout (the same as the private function
 * topology_numbers_3d_in_cube() of the library):
 *
 *   3D: index = (dz + 1) * 9 + (dy + 1) * 3 + (dx + 1), 27 cells, center 13;
 *   2D: index = (dy + 1) * 3 + (dx + 1), 9 cells, center 4;
 *
 * where (dx, dy, dz) is the offset of the cell from the central point p. A
 * cell is an object point (in X) if its byte is nonzero; the center cell is
 * ignored: the numbers only look at the neighbors of p.
 */

#ifndef PINK26_TEST_REFERENCE_TOPOLOGY_H
#define PINK26_TEST_REFERENCE_TOPOLOGY_H

#include <stdint.h>

/**
 * T and T-bar of the center of a 3x3 neighborhood.
 *
 * T = T_n(p, X) and T-bar = T_n-bar(p, X-bar), with N*8 as neighborhood:
 * T8 is the number of 8-components of X ∩ N*8(p), T4 the number of
 * 4-components of X ∩ N*8(p) that contain a 4-neighbor of p.
 *
 * @param neighborhood 9 cells, layout above.
 * @param connectivity 4 or 8 (connectivity of the object).
 * @param t            Receives T.
 * @param tbar         Receives T-bar.
 */
void reference_numbers_2d(const uint8_t neighborhood[9], int connectivity, int *t, int *tbar);

/**
 * T and T-bar of the center of a 3x3x3 neighborhood.
 *
 * T26 is the number of 26-components of X ∩ N*26(p); T6 the number of
 * 6-components of X ∩ N*18(p) that contain a 6-neighbor of p (N*18: the face
 * and edge neighbors, corners excluded). T-bar applies the same rules to
 * X-bar with the complementary connectivity.
 *
 * @param neighborhood 27 cells, layout above.
 * @param connectivity 6 or 26 (connectivity of the object).
 * @param t            Receives T.
 * @param tbar         Receives T-bar.
 */
void reference_numbers_3d(const uint8_t neighborhood[27], int connectivity, int *t, int *tbar);

#endif /* PINK26_TEST_REFERENCE_TOPOLOGY_H */

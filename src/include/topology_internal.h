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
 * Private interface of topology.c, shared inside the library: the check of
 * a connectivity argument (also used by skeleton.c), the number of holders
 * of Pink's 3D tables, and an entry point to the topological numbers of one
 * 3x3x3 neighborhood, for tests that visit all 2^26 configurations
 * (tests/exhaustive).
 *
 * Calling the public p26_topological_numbers_at() 2^27 times would rebuild
 * the lookup tables of Pink's mctopo3d module on every call. Here the tables
 * are built once by topology_cube_begin() and released by topology_cube_end().
 * Pink keeps these tables in thread-local storage, so each thread that uses
 * topology_numbers_3d_in_cube() calls begin and end itself.
 *
 * The tables are reference-counted per thread (topology3d_acquire and
 * topology3d_release in topology.c): begin/end regions nest, and the public
 * functions of pink26/topology.h may be called inside a region without
 * releasing the tables it holds. Only the last end of a thread frees them.
 * Calling Pink's mctopo3d_init_topo3d / mctopo3d_termine_topo3d directly
 * bypasses the count: pink26 code never does.
 *
 * Skeleton functions (lskeletons.c: lskelubp3d, lskelcurv3d, ...; lskelpar3d.c:
 * lskelMK3, lskelCK3a, ...), the grayscale functions of lhtkern3d.c
 * (mctopo3d_lhtkern3d, lhthindelta3d, lhthickdelta3d, ...) and the point
 * selectors of lseltopo.c in 3D (lptcurve, lptmultiple, lptsimple, ...) are the
 * exception: they call mctopo3d_init_topo3d and mctopo3d_termine_topo3d
 * themselves, outside the count. None of these functions may therefore be
 * called between topology_cube_begin() and topology_cube_end() in the same thread:
 * Pink's termine would free the tables the count says are still held, and
 * the next topology_numbers_3d_in_cube() would read freed memory.
 * skeleton.c, parallel_skeleton.c, grayscale.c and point_selection.c assert
 * (debug builds) that topology3d_hold_count() is 0 before each of these 3D
 * calls; only private test code can make it nonzero.
 *
 * Cube layout (the same as Pink's encode(x, y, z) = x + 3 y + 9 z):
 *
 *     index = (dz + 1) * 9 + (dy + 1) * 3 + (dx + 1)
 *
 * where (dx, dy, dz) is the offset of the cell from the central point p. The
 * center is index 13. A cell is an object point if its byte is nonzero.
 */

#ifndef PINK26_INTERNAL_TOPOLOGY_H
#define PINK26_INTERNAL_TOPOLOGY_H

#include <stdint.h>
#include <pink26/status.h>

/**
 * Checks that connectivity is a connectivity of the object for an image of
 * ndim axes: 4 or 8 in 2D, 6 or 26 in 3D.
 *
 * @return P26_OK; P26_E_UNSUPPORTED for 18 (message names it);
 *         P26_E_INVALID_ARG for any other value, or a value of the other
 *         dimension.
 */
p26_status topology_check_connectivity(int ndim, int connectivity);

/**
 * Number of holders of Pink's 3D tables in the calling thread (regions
 * between topology_cube_begin() and topology_cube_end() not yet ended; the
 * public functions release what they take before returning).
 */
int topology3d_hold_count(void);

/** Number of cells of a 3x3x3 neighborhood, the center included. */
enum { TOPOLOGY_CUBE_CELLS = 27 };

/** Index of the central point p in a cube (dx = dy = dz = 0). */
enum { TOPOLOGY_CUBE_CENTER = 13 };

/**
 * Holds the tables needed by topology_numbers_3d_in_cube() for the calling
 * thread, building them if no one in the thread holds them yet.
 *
 * @return P26_OK, or P26_E_INTERNAL if the admitted Pink code aborted (the
 *         thread then holds nothing: call neither topology_cube_end() nor
 *         topology_numbers_3d_in_cube()).
 */
p26_status topology_cube_begin(void);

/**
 * Ends one begin/end region; call it once per successful topology_cube_begin().
 * The last region of the thread frees the tables.
 */
void topology_cube_end(void);

/**
 * Computes T and T-bar at the center of a 3x3x3 neighborhood.
 *
 * Same numbers as p26_topological_numbers_at() on a 3D image (T6 over N*18
 * and T-bar26 over N*26 for connectivity 6, T26 and T-bar6 for 26). The value
 * of the center cell is ignored, as in the definitions of Bertrand 1994.
 *
 * Precondition: topology_cube_begin() succeeded in the calling thread.
 *
 * @param cube         27 cells in the layout above.
 * @param connectivity 6 or 26 (connectivity of the object).
 * @param t            Receives T.
 * @param tbar         Receives T-bar.
 * @return P26_OK; P26_E_INVALID_ARG if connectivity is not 6 or 26 (outputs
 *         untouched); P26_E_INTERNAL if the admitted Pink code aborted.
 *
 * Complexity: O(1), no allocation.
 */
p26_status topology_numbers_3d_in_cube(const uint8_t cube[TOPOLOGY_CUBE_CELLS], int connectivity,
                                       int *t, int *tbar);

#endif /* PINK26_INTERNAL_TOPOLOGY_H */

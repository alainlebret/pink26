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
 * Reference topological numbers (see tests/include/reference_topology.h).
 *
 * Written from the definitions of Bertrand 1994 ("Simple points, topological
 * numbers and geodesic neighborhoods in cubic grids"), with the simplest
 * possible algorithm: a breadth-first search on at most 26 cells. Nothing is
 * tabulated and nothing is shared with the library.
 *
 * Definitions, for the neighborhood set S (a subset of the cells around p):
 *   n        = connectivity (4, 8 in 2D; 6, 26 in 3D);
 *   N*(p,n)  = the neighborhood used with n: N*8 in 2D; N*26 for n = 26 and
 *              N*18 for n = 6 in 3D;
 *   T_n(p,S) = number of n-connected components of S ∩ N*(p,n) that contain
 *              a point n-adjacent to p.
 * For n = 8 and n = 26 every point of N*(p,n) is n-adjacent to p, so the
 * condition is empty and T_n counts all the components.
 * The object X has connectivity n and gives T(p) = T_n(p, X); the background
 * X-bar has the complementary connectivity n-bar (4 <-> 8, 6 <-> 26) and gives
 * T-bar(p) = T_n-bar(p, X-bar).
 */

#include <stdint.h>
#include "reference_topology.h"

enum { CELLS_2D = 9, CELLS_3D = 27, SIDE = 3 };

/* Offset of a cell from the center, each coordinate in {-1, 0, 1}. */
typedef struct {
    int dx, dy, dz;
} offset;

/* Offset of cell `index` (layout of reference_topology.h); dz = 0 in 2D. */
static offset offset_of(int ndim, int index)
{
    offset o;
    o.dx = index % SIDE - 1;
    o.dy = (index / SIDE) % SIDE - 1;
    o.dz = ndim == 3 ? index / (SIDE * SIDE) - 1 : 0;
    return o;
}

static int abs_int(int v)
{
    return v < 0 ? -v : v;
}

/* Sum of the absolute coordinates: 1 for a face (4- or 6-) neighbor. */
static int manhattan(offset o)
{
    return abs_int(o.dx) + abs_int(o.dy) + abs_int(o.dz);
}

/* Largest absolute coordinate: 1 for any of the 8 or 26 neighbors. */
static int chebyshev(offset o)
{
    int m = abs_int(o.dx);
    if (abs_int(o.dy) > m)
        m = abs_int(o.dy);
    if (abs_int(o.dz) > m)
        m = abs_int(o.dz);
    return m;
}

/* Complementary connectivity of the background. */
static int complementary(int connectivity)
{
    switch (connectivity) {
    case 4:
        return 8;
    case 8:
        return 4;
    case 6:
        return 26;
    default:
        return 6;
    }
}

/*
 * Two distinct points are n-adjacent if their offset d satisfies:
 *   n = 4 or 6:  |d|_1 = 1 (they share a face);
 *   n = 8 or 26: |d|_inf = 1 (they share at least a corner).
 */
static int adjacent(offset d, int connectivity)
{
    if (connectivity == 4 || connectivity == 6)
        return manhattan(d) == 1;
    return chebyshev(d) == 1;
}

/* Offset difference a - b. */
static offset difference(offset a, offset b)
{
    offset d = {a.dx - b.dx, a.dy - b.dy, a.dz - b.dz};
    return d;
}

/*
 * True if the cell belongs to N*(p, n): not the center, and in 3D with
 * n = 6 not a corner (|d|_1 = 3), which leaves the 18 face and edge neighbors.
 */
static int in_neighborhood(offset o, int ndim, int connectivity)
{
    if (manhattan(o) == 0)
        return 0;
    if (ndim == 3 && connectivity == 6)
        return manhattan(o) <= 2;
    return 1;
}

/*
 * T_n(p, S): `member[i]` tells whether cell i belongs to S. A breadth-first
 * search labels the n-components of S ∩ N*(p, n); a component is counted when
 * one of its points is n-adjacent to the center.
 */
static int topological_number(const uint8_t *member, int ndim, int connectivity)
{
    const int cells = ndim == 3 ? CELLS_3D : CELLS_2D;
    int in_set[CELLS_3D];
    int visited[CELLS_3D];
    int queue[CELLS_3D];
    const offset center = {0, 0, 0};
    for (int i = 0; i < cells; i++) {
        in_set[i] = member[i] && in_neighborhood(offset_of(ndim, i), ndim, connectivity);
        visited[i] = 0;
    }

    int number = 0;
    for (int seed = 0; seed < cells; seed++) {
        if (!in_set[seed] || visited[seed])
            continue;
        int touches_center = 0;
        int head = 0;
        int tail = 0;
        queue[tail++] = seed;
        visited[seed] = 1;
        while (head < tail) {
            const int current = queue[head++];
            const offset here = offset_of(ndim, current);
            if (adjacent(difference(here, center), connectivity))
                touches_center = 1;
            for (int next = 0; next < cells; next++) {
                if (in_set[next] && !visited[next] &&
                    adjacent(difference(offset_of(ndim, next), here), connectivity)) {
                    visited[next] = 1;
                    queue[tail++] = next;
                }
            }
        }
        number += touches_center;
    }
    return number;
}

/* T of X and T of X-bar (with the complementary connectivity). */
static void numbers(const uint8_t *neighborhood, int ndim, int connectivity, int *t, int *tbar)
{
    const int cells = ndim == 3 ? CELLS_3D : CELLS_2D;
    uint8_t object[CELLS_3D];
    uint8_t background[CELLS_3D];
    for (int i = 0; i < cells; i++) {
        object[i] = neighborhood[i] != 0;
        background[i] = neighborhood[i] == 0;
    }
    *t = topological_number(object, ndim, connectivity);
    *tbar = topological_number(background, ndim, complementary(connectivity));
}

void reference_numbers_2d(const uint8_t neighborhood[9], int connectivity, int *t, int *tbar)
{
    numbers(neighborhood, 2, connectivity, t, tbar);
}

void reference_numbers_3d(const uint8_t neighborhood[27], int connectivity, int *t, int *tbar)
{
    numbers(neighborhood, 3, connectivity, t, tbar);
}

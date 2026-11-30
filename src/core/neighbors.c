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
 * Neighborhoods of the square and cubic grids (see pink26/neighbors.h).
 */

#include <stdlib.h>
#include <pink26/neighbors.h>

/* The 8 neighbors of a 2D pixel in Pink's order, counterclockwise from
   East. The y axis points down (rows), so North is dy = -1. The 4-neighbors
   (shared edge) are the even ranks: E, N, W, S. */
static const int PINK_2D_DIRECTIONS[P26_NEIGHBORS_2D_MAX][2] = {
    {1, 0},   /* E  */
    {1, -1},  /* NE */
    {0, -1},  /* N  */
    {-1, -1}, /* NW */
    {-1, 0},  /* W  */
    {-1, 1},  /* SW */
    {0, 1},   /* S  */
    {1, 1},   /* SE */
};

static void fill_2d_displacements(int connectivity, p26_neighborhood *neighborhood)
{
    int n = 0;
    for (int k = 0; k < P26_NEIGHBORS_2D_MAX; k++) {
        int is_corner_neighbor = (k % 2 == 1);
        if (connectivity == 4 && is_corner_neighbor)
            continue;
        neighborhood->dx[n] = PINK_2D_DIRECTIONS[k][0];
        neighborhood->dy[n] = PINK_2D_DIRECTIONS[k][1];
        neighborhood->dz[n] = 0;
        n++;
    }
    neighborhood->n = n;
}

/*
 * A displacement (dx, dy, dz) in {-1, 0, 1}^3 reaches a voxel sharing a face
 * when one coordinate is non-zero, an edge when two are, a corner when three
 * are. Hence the 6-, 18- and 26-neighbors are the displacements with at most
 * 1, 2 and 3 non-zero coordinates. They are listed in lexicographic
 * (dz, dy, dx) order, not in the order of Pink's voisin6/voisin18/voisin26.
 */
static void fill_3d_displacements(int connectivity, p26_neighborhood *neighborhood)
{
    int max_nonzero = (connectivity == 6) ? 1 : (connectivity == 18) ? 2 : 3;
    int n = 0;
    for (int dz = -1; dz <= 1; dz++) {
        for (int dy = -1; dy <= 1; dy++) {
            for (int dx = -1; dx <= 1; dx++) {
                int nonzero = abs(dx) + abs(dy) + abs(dz);
                if (nonzero == 0 || nonzero > max_nonzero)
                    continue;
                neighborhood->dx[n] = dx;
                neighborhood->dy[n] = dy;
                neighborhood->dz[n] = dz;
                n++;
            }
        }
    }
    neighborhood->n = n;
}

p26_status p26_neighborhood_init(const p26_image *img, int connectivity,
                                 p26_neighborhood *neighborhood)
{
    if (neighborhood == NULL)
        return p26_fail(P26_E_INVALID_ARG, "neighborhood_init: neighborhood is NULL");
    /* A failed call must not leave a stale neighborhood usable. */
    neighborhood->n = 0;
    if (img == NULL)
        return p26_fail(P26_E_INVALID_ARG, "neighborhood_init: img is NULL");

    if (img->ndim == 2) {
        if (connectivity != 4 && connectivity != 8)
            return p26_fail(P26_E_INVALID_ARG,
                            "neighborhood_init: connectivity %d invalid for 2D (use 4 or 8)",
                            connectivity);
        fill_2d_displacements(connectivity, neighborhood);
    } else if (img->ndim == 3) {
        if (connectivity != 6 && connectivity != 18 && connectivity != 26)
            return p26_fail(P26_E_INVALID_ARG,
                            "neighborhood_init: connectivity %d invalid for 3D (use 6, 18 or 26)",
                            connectivity);
        fill_3d_displacements(connectivity, neighborhood);
    } else {
        return p26_fail(P26_E_INVALID_ARG, "neighborhood_init: ndim %d invalid", img->ndim);
    }

    /* Only now is img->ndim known to be valid, so rs and cs can be read. */
    p26_index rs = p26_rs(img);
    p26_index cs = p26_cs(img);
    for (int k = 0; k < neighborhood->n; k++)
        neighborhood->offset[k] = (p26_index)neighborhood->dz[k] * rs * cs +
                                  (p26_index)neighborhood->dy[k] * rs + neighborhood->dx[k];
    return P26_OK;
}

int p26_neighbor(const p26_neighborhood *neighborhood, const p26_image *img, p26_index i, int k,
                 p26_index *neighbor_index)
{
    if (neighborhood == NULL || img == NULL || neighbor_index == NULL)
        return 0;
    if (k < 0 || k >= neighborhood->n)
        return 0;
    /* This accessor runs once per neighbor, so it does not call the full
       p26_image_validate(): checking ndim is enough to keep p26_rs() and
       p26_cs() inside img->shape. */
    if (img->ndim != 2 && img->ndim != 3)
        return 0;
    p26_index rs = p26_rs(img);
    p26_index cs = p26_cs(img);
    p26_index ds = p26_ds(img);
    if (i < 0 || i >= rs * cs * ds)
        return 0;

    /* Check the neighbor's coordinates, not its index: an index offset
       alone would wrap from the end of one row to the start of the next. */
    p26_index x = i % rs;
    p26_index y = (i / rs) % cs;
    p26_index z = i / (rs * cs);
    p26_index neighbor_x = x + neighborhood->dx[k];
    p26_index neighbor_y = y + neighborhood->dy[k];
    p26_index neighbor_z = z + neighborhood->dz[k];
    if (neighbor_x < 0 || neighbor_x >= rs || neighbor_y < 0 || neighbor_y >= cs ||
        neighbor_z < 0 || neighbor_z >= ds)
        return 0;
    *neighbor_index = i + neighborhood->offset[k];
    return 1;
}

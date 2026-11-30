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
 * Neighborhoods of digital topology on the square and cubic grids.
 *
 * In 2D a pixel has 4 neighbors sharing an edge with it, or 8 neighbors
 * sharing an edge or a corner. In 3D a voxel has 6 neighbors sharing a face,
 * 18 sharing a face or an edge, or 26 sharing a face, an edge or a corner.
 * A p26_neighborhood lists the displacements (dx, dy, dz) of these
 * neighbors, together with the matching index offsets for one image
 * geometry. The order is Pink's in 2D; in 3D it is lexicographic (dz, dy,
 * dx), which differs from Pink's voisin6/voisin18/voisin26: compare
 * k-indexed tables with Pink only through (dx, dy, dz).
 */

#ifndef PINK26_NEIGHBORS_H
#define PINK26_NEIGHBORS_H

#include <pink26/image.h>

/** Largest neighborhoods: 8 neighbors of a pixel, 26 neighbors of a voxel. */
enum { P26_NEIGHBORS_2D_MAX = 8, P26_NEIGHBORS_3D_MAX = 26 };

/** The neighbors of a pixel for one connectivity and one image geometry. */
typedef struct {
    int n;                                  /**< Number of neighbors: 4, 8, 6, 18 or 26. */
    int dx[P26_NEIGHBORS_3D_MAX];           /**< Displacement along x of neighbor k. */
    int dy[P26_NEIGHBORS_3D_MAX];           /**< Displacement along y of neighbor k. */
    int dz[P26_NEIGHBORS_3D_MAX];           /**< Displacement along z of neighbor k. */
    p26_index offset[P26_NEIGHBORS_3D_MAX]; /**< Index offset: dz * rs * cs + dy * rs + dx. */
} p26_neighborhood;

/**
 * Builds the neighborhood of the given connectivity for img's geometry.
 *
 * Neighbor order (k = 0 .. n-1), y pointing down as in Pink:
 * - 2D, 8-connectivity: E, NE, N, NW, W, SW, S, SE (Pink's order);
 *   4-connectivity keeps E, N, W, S.
 * - 3D: lexicographic, dz, then dy, then dx, each from -1 to 1, skipping
 *   the center and the displacements not adjacent for the chosen
 *   connectivity. This is NOT Pink's 3D order (e.g. voisin6 uses E, N, W,
 *   S, front, back): the rank k of a 3D neighbor differs from Pink's.
 *
 * @param img          Image whose geometry (rs, cs) gives the offsets.
 * @param connectivity 4 or 8 for a 2D image; 6, 18 or 26 for a 3D image.
 * @param neighborhood Receives the neighborhood.
 * @return P26_OK;
 *         P26_E_INVALID_ARG if img or neighborhood is NULL, img->ndim is not
 *         2 or 3, or connectivity does not match img->ndim.
 *         On error, neighborhood->n is 0 (an empty neighborhood) when
 *         neighborhood is not NULL.
 */
p26_status p26_neighborhood_init(const p26_image *img, int connectivity,
                                 p26_neighborhood *neighborhood);

/**
 * Finds neighbor k of pixel i, if it lies inside the image.
 *
 * This is the safe, general accessor: it checks every bound. Inner loops of
 * operators use neighborhood->offset directly after handling the border.
 *
 * Only img->ndim is checked (this is called once per neighbor): img must be
 * the image the neighborhood was built for, or one of the same geometry,
 * otherwise the offsets do not match its rows and planes.
 *
 * @param neighborhood   Neighborhood built for img by p26_neighborhood_init().
 * @param img            The image the neighborhood was built for.
 * @param i              Index of the pixel.
 * @param k              Rank of the neighbor, 0 .. neighborhood->n - 1.
 * @param neighbor_index Receives the index of the neighbor when it exists.
 * @return 1 if the neighbor lies inside the image (and *neighbor_index is
 *         set); 0 otherwise, including when an argument is NULL, img->ndim
 *         is not 2 or 3, k is out of range or i is not an index of img.
 *         *neighbor_index is untouched when 0 is returned.
 */
int p26_neighbor(const p26_neighborhood *neighborhood, const p26_image *img, p26_index i, int k,
                 p26_index *neighbor_index);

#endif /* PINK26_NEIGHBORS_H */

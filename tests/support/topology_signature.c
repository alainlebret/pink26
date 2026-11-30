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
 * Topological signature for the tests (see
 * tests/include/p26_topology_signature.h). It shares no code with src/.
 */

#include <stdint.h>
#include <stdlib.h>
#include "p26_topology_signature.h"

static p26_index pixel_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

static const uint8_t *pixels(const p26_image *img)
{
    return (const uint8_t *)img->data;
}

static p26_index index_of(const p26_image *img, p26_index x, p26_index y, p26_index z)
{
    return (z * p26_cs(img) + y) * p26_rs(img) + x;
}

/* The image inside a frame of background, one pixel wide (none along z in 2D). */
typedef struct {
    p26_index rs, cs, ds; /* framed sizes */
    uint8_t *data;        /* 1 = object */
} framed_image;

static int frame_image(const p26_image *img, framed_image *framed)
{
    const int is_3d = img->ndim == 3;
    framed->rs = p26_rs(img) + 2;
    framed->cs = p26_cs(img) + 2;
    framed->ds = is_3d ? p26_ds(img) + 2 : 1;
    framed->data = calloc((size_t)(framed->rs * framed->cs * framed->ds), 1);
    if (framed->data == NULL)
        return 0;
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++) {
                const p26_index target = ((z + is_3d) * framed->cs + y + 1) * framed->rs + x + 1;
                framed->data[target] = pixels(img)[index_of(img, x, y, z)] != 0;
            }
    return 1;
}

/* 1 if the offset (dx, dy, dz) joins two n-adjacent points. */
static int is_adjacent(int connectivity, int dx, int dy, int dz)
{
    const int l1 = abs(dx) + abs(dy) + abs(dz);
    if (l1 == 0)
        return 0;
    if (connectivity == 4 || connectivity == 6)
        return l1 == 1;
    return 1; /* 8 or 26: every other point of the 3x3(x3) block */
}

/* Number of n-components of the points whose value is `value` (breadth-first search). */
static p26_index count_components(const framed_image *framed, uint8_t value, int connectivity)
{
    const p26_index count = framed->rs * framed->cs * framed->ds;
    const int dz_max = framed->ds > 1 ? 1 : 0;
    uint8_t *seen = calloc((size_t)count, 1);
    p26_index *queue = malloc((size_t)count * sizeof *queue);
    p26_index components = -1;
    if (seen != NULL && queue != NULL) {
        components = 0;
        for (p26_index start = 0; start < count; start++) {
            if (framed->data[start] != value || seen[start])
                continue;
            components++;
            p26_index head = 0, tail = 0;
            queue[tail++] = start;
            seen[start] = 1;
            while (head < tail) {
                const p26_index p = queue[head++];
                const p26_index x = p % framed->rs, y = (p / framed->rs) % framed->cs,
                                z = p / (framed->rs * framed->cs);
                for (int dz = -dz_max; dz <= dz_max; dz++)
                    for (int dy = -1; dy <= 1; dy++)
                        for (int dx = -1; dx <= 1; dx++) {
                            const p26_index qx = x + dx, qy = y + dy, qz = z + dz;
                            if (!is_adjacent(connectivity, dx, dy, dz) || qx < 0 ||
                                qx >= framed->rs || qy < 0 || qy >= framed->cs || qz < 0 ||
                                qz >= framed->ds)
                                continue;
                            const p26_index q = (qz * framed->cs + qy) * framed->rs + qx;
                            if (framed->data[q] == value && !seen[q]) {
                                seen[q] = 1;
                                queue[tail++] = q;
                            }
                        }
            }
        }
    }
    free(seen);
    free(queue);
    return components;
}

/*
 * Euler characteristic of a 3D object, from a cubical complex (Kong and
 * Rosenfeld 1989). Cells are addressed in doubled coordinates: voxel (x, y, z)
 * is (2x, 2y, 2z); an odd coordinate lies between two voxels.
 *  - Connectivity 26: union of the closed unit cubes centered on the voxels.
 *    A cell (odd coordinate = cube boundary) belongs to it if ANY voxel
 *    around it is object; its dimension is its number of even coordinates.
 *  - Connectivity 6: complex whose vertices are the voxels, edges the pairs
 *    of 6-adjacent voxels, squares and cubes the full 2x2 and 2x2x2 blocks.
 *    A cell (odd coordinate = between voxels) belongs to it if ALL voxels
 *    around it are object; its dimension is its number of odd coordinates.
 * chi = sum over the cells of (-1)^dimension. The frame of background keeps
 * every cell of the object inside the framed image.
 */
static p26_index euler_characteristic(const framed_image *framed, int connectivity)
{
    const int needs_all = connectivity == 6;
    p26_index chi = 0;
    for (p26_index w = 1; w <= 2 * framed->ds - 3; w++)
        for (p26_index v = 1; v <= 2 * framed->cs - 3; v++)
            for (p26_index u = 1; u <= 2 * framed->rs - 3; u++) {
                const p26_index cell[3] = {u, v, w};
                int odd = 0, any = 0, all = 1;
                for (int axis = 0; axis < 3; axis++)
                    odd += (int)(cell[axis] % 2);
                /* the voxels around the cell: (c - 1) / 2 and (c + 1) / 2 on odd axes */
                for (int corner = 0; corner < 8; corner++) {
                    p26_index voxel[3];
                    for (int axis = 0; axis < 3; axis++) {
                        const int upper = (corner >> axis) & 1;
                        voxel[axis] =
                            cell[axis] % 2 ? (cell[axis] - 1 + 2 * upper) / 2 : cell[axis] / 2;
                    }
                    const p26_index q = (voxel[2] * framed->cs + voxel[1]) * framed->rs + voxel[0];
                    any |= framed->data[q];
                    all &= framed->data[q];
                }
                const int present = needs_all ? all : any;
                const int dimension = needs_all ? odd : 3 - odd;
                if (present)
                    chi += dimension % 2 ? -1 : 1;
            }
    return chi;
}

/* Background connectivity: the complementary one. */
static int background_connectivity(int connectivity)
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

/* Topology signature of a binary image for an object connectivity. */
p26_topology_signature p26_topology_signature_of(const p26_image *binary, int connectivity)
{
    p26_topology_signature signature = {-1, -1, 0};
    framed_image framed;
    if (!frame_image(binary, &framed))
        return signature;
    signature.object_components = count_components(&framed, 1, connectivity);
    signature.background_components =
        count_components(&framed, 0, background_connectivity(connectivity));
    signature.euler = binary->ndim == 3 ? euler_characteristic(&framed, connectivity) : 0;
    free(framed.data);
    return signature;
}

int p26_topology_signature_equal(p26_topology_signature a, p26_topology_signature b)
{
    return a.object_components >= 0 && a.background_components >= 0 &&
           a.object_components == b.object_components &&
           a.background_components == b.background_components && a.euler == b.euler;
}

p26_index p26_count_object_points(const p26_image *binary)
{
    p26_index count = 0;
    for (p26_index i = 0; i < pixel_count(binary); i++)
        count += pixels(binary)[i] != 0;
    return count;
}

int p26_is_subset(const p26_image *a, const p26_image *b)
{
    for (p26_index i = 0; i < pixel_count(a); i++)
        if (pixels(a)[i] != 0 && pixels(b)[i] == 0)
            return 0;
    return 1;
}

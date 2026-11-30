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
 * Test images and shapes shared by the C tests (see
 * tests/include/p26_test_shapes.h).
 */

#include <math.h>
#include <string.h>
#include <pink26/topology.h>
#include "p26_test_shapes.h"

p26_image *p26_test_image(int ndim, p26_index d0, p26_index d1, p26_index d2, p26_dtype dtype)
{
    const p26_index shape[3] = {d0, d1, d2};
    p26_image *img = NULL;
    if (p26_image_alloc(ndim, shape, dtype, &img) != P26_OK)
        return NULL;
    return img;
}

p26_image *p26_test_image_2d(p26_index rs, p26_index cs)
{
    return p26_test_image(2, cs, rs, 0, P26_U8);
}

p26_image *p26_test_image_3d(p26_index rs, p26_index cs, p26_index ds)
{
    return p26_test_image(3, ds, cs, rs, P26_U8);
}

p26_index p26_test_pixel_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

uint8_t *p26_test_pixels(const p26_image *img)
{
    return (uint8_t *)img->data;
}

p26_index p26_test_index(const p26_image *img, p26_index x, p26_index y, p26_index z)
{
    return (z * p26_cs(img) + y) * p26_rs(img) + x;
}

int p26_test_same_bytes(const p26_image *a, const p26_image *b)
{
    return p26_test_pixel_count(a) == p26_test_pixel_count(b) &&
           memcmp(a->data, b->data, (size_t)p26_test_pixel_count(a)) == 0;
}

int p26_test_is_zero_one(const p26_image *img)
{
    for (p26_index i = 0; i < p26_test_pixel_count(img); i++)
        if (p26_test_pixels(img)[i] > 1)
            return 0;
    return 1;
}

uint32_t p26_test_random_next(uint32_t *state)
{
    uint32_t x = *state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

void p26_test_fill_random(p26_image *img, uint32_t *state, uint32_t density_percent)
{
    for (p26_index i = 0; i < p26_test_pixel_count(img); i++)
        p26_test_pixels(img)[i] = p26_test_random_next(state) % 100 < density_percent;
}

void p26_test_shape_box(p26_image *img, p26_index x0, p26_index x1, p26_index y0, p26_index y1,
                        p26_index z0, p26_index z1)
{
    for (p26_index z = z0; z <= z1; z++)
        for (p26_index y = y0; y <= y1; y++)
            for (p26_index x = x0; x <= x1; x++)
                p26_test_pixels(img)[p26_test_index(img, x, y, z)] = 1;
}

void p26_test_shape_shell(p26_image *img, p26_index cx, p26_index cy, p26_index cz,
                          p26_index inner2, p26_index outer2)
{
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++) {
                const p26_index d2 =
                    (x - cx) * (x - cx) + (y - cy) * (y - cy) + (z - cz) * (z - cz);
                if (d2 > inner2 && d2 <= outer2)
                    p26_test_pixels(img)[p26_test_index(img, x, y, z)] = 1;
            }
}

void p26_test_shape_ball(p26_image *img, double cx, double cy, double cz, double radius)
{
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++) {
                const double dx = (double)x - cx, dy = (double)y - cy, dz = (double)z - cz;
                if (dx * dx + dy * dy + dz * dz <= radius * radius)
                    p26_test_pixels(img)[p26_test_index(img, x, y, z)] = 1;
            }
}

void p26_test_shape_torus(p26_image *img, double cx, double cy, double cz, double major,
                          double minor)
{
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++) {
                const double from_axis = hypot((double)x - cx, (double)y - cy) - major;
                const double dz = (double)z - cz;
                if (from_axis * from_axis + dz * dz <= minor * minor)
                    p26_test_pixels(img)[p26_test_index(img, x, y, z)] = 1;
            }
}

void p26_test_shape_cross(p26_image *img, p26_index low, p26_index high, p26_index bar_low,
                          p26_index bar_high)
{
    if (img->ndim == 2) {
        p26_test_shape_box(img, low, high, bar_low, bar_high, 0, 0);
        p26_test_shape_box(img, bar_low, bar_high, low, high, 0, 0);
        return;
    }
    p26_test_shape_box(img, low, high, bar_low, bar_high, bar_low, bar_high);
    p26_test_shape_box(img, bar_low, bar_high, low, high, bar_low, bar_high);
    p26_test_shape_box(img, bar_low, bar_high, bar_low, bar_high, low, high);
}

/* Image of the point p = (x, y, z) of an image of sizes size = (rs, cs, ds) by s. */
static void transform_point(p26_test_symmetry s, const p26_index size[3], const p26_index p[3],
                            p26_index q[3])
{
    q[0] = p[0];
    q[1] = p[1];
    q[2] = p[2];
    switch (s) {
    case P26_TEST_ROTATE_90:
        q[0] = size[1] - 1 - p[1];
        q[1] = p[0];
        break;
    case P26_TEST_MIRROR_X:
        q[0] = size[0] - 1 - p[0];
        break;
    case P26_TEST_MIRROR_Y:
        q[1] = size[1] - 1 - p[1];
        break;
    case P26_TEST_MIRROR_Z:
        q[2] = size[2] - 1 - p[2];
        break;
    case P26_TEST_SWAP_XY:
        q[0] = p[1];
        q[1] = p[0];
        break;
    default: /* P26_TEST_SWAP_YZ */
        q[1] = p[2];
        q[2] = p[1];
        break;
    }
}

/* Image of img by the symmetry, or NULL. */
p26_image *p26_test_transform(const p26_image *img, p26_test_symmetry s)
{
    const p26_index size[3] = {p26_rs(img), p26_cs(img), p26_ds(img)};
    p26_index image_size[3] = {size[0], size[1], size[2]};
    if (s == P26_TEST_ROTATE_90 || s == P26_TEST_SWAP_XY) {
        image_size[0] = size[1];
        image_size[1] = size[0];
    } else if (s == P26_TEST_SWAP_YZ) {
        image_size[1] = size[2];
        image_size[2] = size[1];
    }
    p26_image *result = img->ndim == 2
                            ? p26_test_image_2d(image_size[0], image_size[1])
                            : p26_test_image_3d(image_size[0], image_size[1], image_size[2]);
    if (result == NULL)
        return NULL;
    for (p26_index z = 0; z < size[2]; z++)
        for (p26_index y = 0; y < size[1]; y++)
            for (p26_index x = 0; x < size[0]; x++) {
                const p26_index p[3] = {x, y, z};
                p26_index q[3];
                transform_point(s, size, p, q);
                p26_test_pixels(result)[p26_test_index(result, q[0], q[1], q[2])] =
                    p26_test_pixels(img)[p26_test_index(img, x, y, z)];
            }
    return result;
}

int p26_test_neighbor_count(const p26_image *img, p26_index x, p26_index y, p26_index z)
{
    const p26_index dz_max = img->ndim == 3 ? 1 : 0;
    int count = 0;
    for (p26_index dz = -dz_max; dz <= dz_max; dz++)
        for (p26_index dy = -1; dy <= 1; dy++)
            for (p26_index dx = -1; dx <= 1; dx++) {
                const p26_index qx = x + dx, qy = y + dy, qz = z + dz;
                const int inside = qx >= 0 && qx < p26_rs(img) && qy >= 0 && qy < p26_cs(img) &&
                                   qz >= 0 && qz < p26_ds(img);
                if ((dx != 0 || dy != 0 || dz != 0) && inside)
                    count += p26_test_pixels(img)[p26_test_index(img, qx, qy, qz)] != 0;
            }
    return count;
}

int p26_test_has_point_in(const p26_image *img, p26_index x0, p26_index x1, p26_index y0,
                          p26_index y1, p26_index z0, p26_index z1)
{
    for (p26_index z = z0; z <= z1; z++)
        for (p26_index y = y0; y <= y1; y++)
            for (p26_index x = x0; x <= x1; x++)
                if (p26_test_pixels(img)[p26_test_index(img, x, y, z)])
                    return 1;
    return 0;
}

int p26_test_count_end_points(const p26_image *img)
{
    int count = 0;
    for (p26_index z = 0; z < p26_ds(img); z++)
        for (p26_index y = 0; y < p26_cs(img); y++)
            for (p26_index x = 0; x < p26_rs(img); x++)
                if (p26_test_pixels(img)[p26_test_index(img, x, y, z)] &&
                    p26_test_neighbor_count(img, x, y, z) == 1)
                    count++;
    return count;
}

p26_index p26_test_simple_points_outside(const p26_image *img, int connectivity,
                                         const p26_image *inhibit)
{
    p26_image *simple = NULL;
    if (p26_simple_points(img, connectivity, &simple) != P26_OK)
        return -1;
    p26_index count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(img); i++)
        if (p26_test_pixels(simple)[i] && (inhibit == NULL || p26_test_pixels(inhibit)[i] == 0))
            count++;
    p26_image_free(simple);
    return count;
}

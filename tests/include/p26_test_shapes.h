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
 * Test images and shapes shared by the C tests (see tests/support/test_shapes.c).
 *
 * Images are allocated zeroed; the shape functions set object points to 1 and
 * leave the other pixels unchanged, so shapes can be combined. Coordinates
 * are (x, y, z) with x along the rows (rs), y along the columns (cs) and z
 * along the planes (ds); z is 0 in 2D. Boxes are inclusive.
 */

#ifndef PINK26_TEST_SHAPES_H
#define PINK26_TEST_SHAPES_H

#include <stdint.h>
#include <pink26/image.h>

/* ---- Images and pixels ---- */

/** A zeroed image of shape (d0, d1) in 2D or (d0, d1, d2) in 3D (NumPy order); NULL on failure. */
p26_image *p26_test_image(int ndim, p26_index d0, p26_index d1, p26_index d2, p26_dtype dtype);

/** A zeroed 2D P26_U8 image of rs x cs pixels; NULL on failure. */
p26_image *p26_test_image_2d(p26_index rs, p26_index cs);

/** A zeroed 3D P26_U8 image of rs x cs x ds pixels; NULL on failure. */
p26_image *p26_test_image_3d(p26_index rs, p26_index cs, p26_index ds);

/** Number of pixels of img. */
p26_index p26_test_pixel_count(const p26_image *img);

/** The bytes of a P26_U8 image. */
uint8_t *p26_test_pixels(const p26_image *img);

/** Index of the point (x, y, z) in img. */
p26_index p26_test_index(const p26_image *img, p26_index x, p26_index y, p26_index z);

/** 1 if both images hold the same bytes (same pixel count). */
int p26_test_same_bytes(const p26_image *a, const p26_image *b);

/** 1 if every pixel of the P26_U8 image is 0 or 1. */
int p26_test_is_zero_one(const p26_image *img);

/* ---- Pseudo-random images ---- */

/** Next value of the xorshift32 generator of state *state (nonzero). */
uint32_t p26_test_random_next(uint32_t *state);

/** Each pixel becomes 1 with probability about density_percent / 100, else 0. */
void p26_test_fill_random(p26_image *img, uint32_t *state, uint32_t density_percent);

/* ---- Shapes ---- */

/** Sets to 1 the box [x0, x1] x [y0, y1] x [z0, z1]. */
void p26_test_shape_box(p26_image *img, p26_index x0, p26_index x1, p26_index y0, p26_index y1,
                        p26_index z0, p26_index z1);

/**
 * Sets to 1 the points whose squared distance to (cx, cy, cz) is in
 * (inner2, outer2]: a disk or ball for inner2 = -1, an annulus or hollow
 * ball otherwise.
 */
void p26_test_shape_shell(p26_image *img, p26_index cx, p26_index cy, p26_index cz,
                          p26_index inner2, p26_index outer2);

/**
 * Sets to 1 the points at distance at most radius from (cx, cy, cz). The
 * center may lie between pixels (cx = 6.5): a disk of even diameter.
 */
void p26_test_shape_ball(p26_image *img, double cx, double cy, double cz, double radius);

/** Solid torus around the z axis through (cx, cy, cz): radii major (center line) and minor. */
void p26_test_shape_torus(p26_image *img, double cx, double cy, double cz, double major,
                          double minor);

/**
 * Thick cross: in 2D the bars [low, high] x [bar_low, bar_high] and
 * [bar_low, bar_high] x [low, high]; in 3D three bars of section
 * [bar_low, bar_high]^2, one along each axis, from low to high.
 */
void p26_test_shape_cross(p26_image *img, p26_index low, p26_index high, p26_index bar_low,
                          p26_index bar_high);

/* ---- Grid symmetries ---- */

/** Symmetries of the grid used by the symmetry tests. */
typedef enum {
    P26_TEST_ROTATE_90, /**< 2D: (x, y) -> (cs - 1 - y, x) */
    P26_TEST_MIRROR_X,  /**< x -> rs - 1 - x (2D and 3D) */
    P26_TEST_MIRROR_Y,  /**< y -> cs - 1 - y */
    P26_TEST_MIRROR_Z,  /**< 3D: z -> ds - 1 - z */
    P26_TEST_SWAP_XY,   /**< 3D: (x, y, z) -> (y, x, z) */
    P26_TEST_SWAP_YZ    /**< 3D: (x, y, z) -> (x, z, y) */
} p26_test_symmetry;

/** Image of the P26_U8 image img by the symmetry s (a new image), or NULL. */
p26_image *p26_test_transform(const p26_image *img, p26_test_symmetry s);

/* ---- Inspecting results ---- */

/** Number of 8-neighbors (2D) or 26-neighbors (3D), inside the image, of (x, y, z) that are 1. */
int p26_test_neighbor_count(const p26_image *img, p26_index x, p26_index y, p26_index z);

/** 1 if img has an object point in the box [x0, x1] x [y0, y1] x [z0, z1]. */
int p26_test_has_point_in(const p26_image *img, p26_index x0, p26_index x1, p26_index y0,
                          p26_index y1, p26_index z0, p26_index z1);

/** Number of end points: object points with exactly one 8- (2D) or 26-neighbor (3D). */
int p26_test_count_end_points(const p26_image *img);

/**
 * Number of simple points of img (p26_simple_points() of the library) outside
 * inhibit (NULL: none inhibited); -1 on error.
 */
p26_index p26_test_simple_points_outside(const p26_image *img, int connectivity,
                                         const p26_image *inhibit);

#endif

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
 * Topological numbers, simple points, point types and the 3D classes of
 * Malandain, Bertrand & Ayache 1993 (pink26/topology.h).
 *
 * This file wraps Pink's table-driven computation (top4/top8 in 2D,
 * mctopo3d_top6/top26 in 3D; Bertrand 1994, Couprie & Bertrand 2009).
 * Pink's functions read the whole neighborhood of a point and therefore
 * refuse the points of the image frame. pink26 removes that restriction once,
 * by working on a copy of the image surrounded by one layer of background
 * (the "padded grid"), instead of testing the borders for every point.
 *
 * The Pink headers are included last: they define function-like macros named
 * voxel, pixel, depth, rowsize... that must not meet the pink26 headers.
 */

#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <pink26/image.h>
#include <pink26/status.h>
#include <pink26/topology.h>
#include "legacy_guard.h"
#include "topology_internal.h"

#include <mctopo.h>
#include <mctopo3d.h>

/* Connectivities of the object (the background uses the complementary one). */
enum {
    CONNECTIVITY_4 = 4,   /* 2D; background 8 */
    CONNECTIVITY_8 = 8,   /* 2D; background 4 */
    CONNECTIVITY_6 = 6,   /* 3D; background 26 */
    CONNECTIVITY_18 = 18, /* 3D; rejected: not supported in phase 1a */
    CONNECTIVITY_26 = 26  /* 3D; background 6 */
};

/* Width of the background layer added on each side of the image. */
enum { BORDER_WIDTH = 1 };

/* A point and its neighbors span 3 pixels along each axis. */
enum {
    NEIGHBORHOOD_SIDE = 3,
    NEIGHBORHOOD_MAX = NEIGHBORHOOD_SIDE * NEIGHBORHOOD_SIDE * NEIGHBORHOOD_SIDE
};

/*
 * An image inside a frame of background. The "interior" is the original
 * image; the padded grid adds BORDER_WIDTH pixels on each side along x and y,
 * and along z in 3D only (a 2D image has no z axis to pad).
 */
typedef struct {
    int ndim;               /* 2 or 3 */
    p26_index rs, cs, ds;   /* interior sizes along x, y, z (ds = 1 in 2D) */
    int z_border;           /* BORDER_WIDTH in 3D, 0 in 2D */
    p26_index padded_rs;    /* padded row size */
    p26_index padded_ps;    /* padded plane size, i.e. padded rows * padded row size */
    p26_index padded_count; /* number of padded pixels */
    uint8_t *data;          /* padded pixels, 1 = object, 0 = background; not owned */
} padded_grid;

/* ------------------------------------------------------------------ */
/* Argument checking                                                   */
/* ------------------------------------------------------------------ */

/* Checks that connectivity is a connectivity of the object for ndim axes (topology_internal.h). */
p26_status topology_check_connectivity(int ndim, int connectivity)
{
    if (connectivity == CONNECTIVITY_18)
        return p26_fail(P26_E_UNSUPPORTED, "connectivity 18 is not supported (use 6 or 26)");
    const int valid_2d = connectivity == CONNECTIVITY_4 || connectivity == CONNECTIVITY_8;
    const int valid_3d = connectivity == CONNECTIVITY_6 || connectivity == CONNECTIVITY_26;
    if ((ndim == 2 && !valid_2d) || (ndim == 3 && !valid_3d))
        return p26_fail(P26_E_INVALID_ARG, "connectivity %d is invalid for a %dD image (use %s)",
                        connectivity, ndim, ndim == 2 ? "4 or 8" : "6 or 26");
    return P26_OK;
}

/* Checks that a caller's image is a valid P26_U8 image. */
static p26_status check_binary_image(const p26_image *binary)
{
    const p26_status status = p26_image_validate(binary);
    if (status != P26_OK)
        return status;
    if (binary->dtype != P26_U8)
        return p26_fail(P26_E_TYPE, "binary image must be P26_U8, got dtype %d",
                        (int)binary->dtype);
    return P26_OK;
}

/* Checks a caller's image (valid, P26_U8) and the connectivity, in this order. */
static p26_status check_inputs(const p26_image *binary, int connectivity)
{
    const p26_status status = check_binary_image(binary);
    if (status != P26_OK)
        return status;
    return topology_check_connectivity(binary->ndim, connectivity);
}

/* ------------------------------------------------------------------ */
/* Padded grid                                                         */
/* ------------------------------------------------------------------ */

/*
 * Computes the geometry of the padded grid of an interior of rs x cs x ds
 * pixels. The padded size must fit in PTRDIFF_MAX like any image: the
 * interior may fit while the grid does not.
 */
static p26_status grid_init(padded_grid *grid, int ndim, p26_index rs, p26_index cs, p26_index ds)
{
    /* Checked first so that adding the border to a size cannot wrap around. */
    const p26_index max_side = PTRDIFF_MAX - 2 * BORDER_WIDTH;
    if (rs > max_side || cs > max_side || ds > max_side)
        return p26_fail(P26_E_OVERFLOW, "image too large to add a border: %lld x %lld x %lld",
                        (long long)rs, (long long)cs, (long long)ds);

    grid->ndim = ndim;
    grid->rs = rs;
    grid->cs = cs;
    grid->ds = ds;
    grid->z_border = ndim == 3 ? BORDER_WIDTH : 0;
    grid->padded_rs = rs + 2 * BORDER_WIDTH;
    const p26_index padded_cs = cs + 2 * BORDER_WIDTH;
    const p26_index padded_ds = ndim == 3 ? ds + 2 * BORDER_WIDTH : 1;

    const p26_index padded_shape_3d[3] = {padded_ds, padded_cs, grid->padded_rs};
    const p26_index padded_shape_2d[2] = {padded_cs, grid->padded_rs};
    const p26_status status = p26_checked_count(ndim, ndim == 3 ? padded_shape_3d : padded_shape_2d,
                                                P26_U8, &grid->padded_count, NULL);
    if (status == P26_OK) /* the product fits: it is at most the padded pixel count */
        grid->padded_ps = grid->padded_rs * padded_cs;
    return status;
}

/* Index in the padded grid of the interior pixel (x, y, z). */
static p26_index grid_index(const padded_grid *grid, p26_index x, p26_index y, p26_index z)
{
    return (z + grid->z_border) * grid->padded_ps + (y + BORDER_WIDTH) * grid->padded_rs +
           (x + BORDER_WIDTH);
}

/*
 * Allocates the padded copy of an image: background (0) everywhere, object
 * pixels (any nonzero value) written as 1. Pink treats any nonzero byte as
 * object, so the normalization is for clarity, not necessity.
 */
static p26_status make_padded_binary(padded_grid *grid, const p26_image *binary)
{
    const p26_status status =
        grid_init(grid, binary->ndim, p26_rs(binary), p26_cs(binary), p26_ds(binary));
    if (status != P26_OK)
        return status;
    grid->data = calloc((size_t)grid->padded_count, sizeof(uint8_t));
    if (grid->data == NULL)
        return p26_fail(P26_E_NOMEM, "cannot allocate the padded copy (%lld bytes)",
                        (long long)grid->padded_count);

    const uint8_t *source = (const uint8_t *)binary->data;
    for (p26_index z = 0; z < grid->ds; z++)
        for (p26_index y = 0; y < grid->cs; y++)
            for (p26_index x = 0; x < grid->rs; x++)
                grid->data[grid_index(grid, x, y, z)] =
                    source[(z * grid->cs + y) * grid->rs + x] != 0;
    return P26_OK;
}

/* ------------------------------------------------------------------ */
/* Pink's 3D tables                                                    */
/* ------------------------------------------------------------------ */

/*
 * Number of users of Pink's 3D tables in the calling thread. Pink's
 * mctopo3d_init_topo3d() does nothing when the tables exist, but
 * mctopo3d_termine_topo3d() always frees them: without this count, a public
 * function called between topology_cube_begin() and topology_cube_end()
 * would free the tables under its caller. Thread-local, like the tables.
 */
static P26_THREAD_LOCAL int topology3d_users = 0;

/* Body run by p26_legacy_call(): builds the 3D tables of Pink. */
static void init_tables_body(void *context)
{
    (void)context; /* no arguments */
    mctopo3d_init_topo3d();
}

/*
 * Makes Pink's 3D tables available to the calling thread until the matching
 * topology3d_release(); the first user builds them. Returns P26_OK, or
 * P26_E_INTERNAL if Pink aborted (nothing is then held: do not release).
 */
static p26_status topology3d_acquire(void)
{
    if (topology3d_users == 0) {
        const p26_status status = p26_legacy_call(init_tables_body, NULL);
        if (status != P26_OK) {
            mctopo3d_termine_topo3d(); /* frees what the aborted init allocated */
            return status;
        }
    }
    topology3d_users++;
    return P26_OK;
}

int topology3d_hold_count(void)
{
    return topology3d_users;
}

/* Ends one use of the 3D tables; the last user of the thread frees them. */
static void topology3d_release(void)
{
    assert(topology3d_users > 0); /* internal invariant: one release per acquire */
    if (topology3d_users == 0)
        return; /* unbalanced release (NDEBUG build): keep the count valid */
    topology3d_users--;
    if (topology3d_users == 0)
        mctopo3d_termine_topo3d();
}

/* ------------------------------------------------------------------ */
/* Topological numbers                                                 */
/* ------------------------------------------------------------------ */

/*
 * T and T-bar of the padded pixel p, with the table of Pink for the given
 * connectivity of the object. top4 and mctopo3d_top6 compute (T4, T-bar8)
 * and (T6, T-bar26); top8 and mctopo3d_top26 compute (T8, T-bar4) and
 * (T26, T-bar6): the background always has the complementary connectivity.
 */
static void numbers_of_padded_point(const padded_grid *grid, int connectivity, p26_index p,
                                    int32_t *t, int32_t *tbar)
{
    switch (connectivity) {
    case CONNECTIVITY_4:
        top4(grid->data, p, grid->padded_rs, grid->padded_count, t, tbar);
        break;
    case CONNECTIVITY_8:
        top8(grid->data, p, grid->padded_rs, grid->padded_count, t, tbar);
        break;
    case CONNECTIVITY_6:
        mctopo3d_top6(grid->data, p, grid->padded_rs, grid->padded_ps, grid->padded_count, t, tbar);
        break;
    default: /* CONNECTIVITY_26, the only one left after topology_check_connectivity() */
        mctopo3d_top26(grid->data, p, grid->padded_rs, grid->padded_ps, grid->padded_count, t,
                       tbar);
        break;
    }
}

/* Writes T and T-bar of every interior point, in image order, to two byte arrays. */
static void numbers_of_interior(const padded_grid *grid, int connectivity, uint8_t *t_data,
                                uint8_t *tbar_data)
{
    p26_index out = 0;
    for (p26_index z = 0; z < grid->ds; z++)
        for (p26_index y = 0; y < grid->cs; y++)
            for (p26_index x = 0; x < grid->rs; x++) {
                int32_t t = 0;
                int32_t tbar = 0;
                numbers_of_padded_point(grid, connectivity, grid_index(grid, x, y, z), &t, &tbar);
                t_data[out] = (uint8_t)t;
                tbar_data[out] = (uint8_t)tbar;
                out++;
            }
}

/* Arguments of numbers_body(), the legacy part of compute_numbers(). */
typedef struct {
    const padded_grid *grid;
    int connectivity;
    uint8_t *t_data;
    uint8_t *tbar_data;
} numbers_context;

/* Body run by p26_legacy_call(): T and T-bar of every interior point. */
static void numbers_body(void *context)
{
    const numbers_context *numbers = context;
    numbers_of_interior(numbers->grid, numbers->connectivity, numbers->t_data, numbers->tbar_data);
}

/*
 * Runs numbers_of_interior() under the abort guard of legacy code. In 3D the
 * Pink module needs its tables, held from topology3d_acquire() to
 * topology3d_release() in the same thread.
 */
static p26_status compute_numbers(const padded_grid *grid, int connectivity, uint8_t *t_data,
                                  uint8_t *tbar_data)
{
    const int needs_tables = grid->ndim == 3;
    if (needs_tables) {
        const p26_status status = topology3d_acquire();
        if (status != P26_OK)
            return status;
    }
    numbers_context context = {grid, connectivity, t_data, tbar_data};
    const p26_status status = p26_legacy_call(numbers_body, &context);
    if (needs_tables)
        topology3d_release();
    return status;
}

/* ------------------------------------------------------------------ */
/* Point types                                                         */
/* ------------------------------------------------------------------ */

/* Rule of Pink's typetopobin(), applied in this order (see p26_point_type). */
static p26_point_type classify_point(int is_object, int t, int tbar)
{
    if (!is_object)
        return P26_POINT_BACKGROUND;
    if (t == 1 && tbar == 1) /* Bertrand 1994: simple iff T = T-bar = 1 */
        return P26_POINT_SIMPLE;
    if (t > 2)
        return P26_POINT_MULTIPLE;
    if (t == 2)
        return P26_POINT_SEPARATING;
    if (t == 0)
        return P26_POINT_ISOLATED;
    if (tbar == 0)
        return P26_POINT_INTERIOR;
    return P26_POINT_OTHER;
}

/*
 * Malandain, Bertrand & Ayache 1993, Table 1, with C* = T and C-bar = T-bar
 * of a 26-connected object, applied in the order of the table (see
 * p26_point_class_3d). Every pair (T, T-bar) gets a class: once A (T-bar = 0)
 * and B (T = 0) are set apart, T-bar is 1, 2 or more and T is 1 or more.
 */
static p26_point_class_3d classify_point_3d(int is_object, int t, int tbar)
{
    if (!is_object)
        return P26_CLASS_BACKGROUND;
    if (tbar == 0)
        return P26_CLASS_INTERIOR; /* A */
    if (t == 0)
        return P26_CLASS_ISOLATED; /* B */
    if (tbar == 1) {
        if (t == 1)
            return P26_CLASS_BORDER; /* C */
        if (t == 2)
            return P26_CLASS_CURVE;       /* D */
        return P26_CLASS_CURVES_JUNCTION; /* E: T > 2 */
    }
    if (tbar == 2) /* F if T = 1, else G (T >= 2) */
        return t == 1 ? P26_CLASS_SURFACE : P26_CLASS_SURFACE_CURVE_JUNCTION;
    /* T-bar > 2: H if T = 1, else I (T >= 2) */
    return t == 1 ? P26_CLASS_SURFACES_JUNCTION : P26_CLASS_SURFACES_CURVES_JUNCTION;
}

/* ------------------------------------------------------------------ */
/* Public functions                                                    */
/* ------------------------------------------------------------------ */

static p26_index pixel_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

p26_status p26_topological_numbers(const p26_image *binary, int connectivity, p26_image **t_out,
                                   p26_image **tbar_out)
{
    if (t_out != NULL)
        *t_out = NULL;
    if (tbar_out != NULL)
        *tbar_out = NULL;
    if (t_out == NULL || tbar_out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "t_out and tbar_out must not be NULL");
    p26_status status = check_inputs(binary, connectivity);
    if (status != P26_OK)
        return status;

    padded_grid grid = {0};
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    /* Everything is allocated before the guarded call (see legacy_guard.h). */
    status = make_padded_binary(&grid, binary);
    if (status == P26_OK)
        status = p26_image_alloc(binary->ndim, binary->shape, P26_U8, &t);
    if (status == P26_OK)
        status = p26_image_alloc(binary->ndim, binary->shape, P26_U8, &tbar);
    if (status == P26_OK)
        status = compute_numbers(&grid, connectivity, (uint8_t *)t->data, (uint8_t *)tbar->data);

    free(grid.data);
    if (status != P26_OK) {
        p26_image_free(t);
        p26_image_free(tbar);
        return status;
    }
    *t_out = t;
    *tbar_out = tbar;
    return P26_OK;
}

/* What derive_from_numbers() writes for each point. */
typedef enum { OUTPUT_SIMPLE_MASK, OUTPUT_POINT_TYPES, OUTPUT_CLASSES_3D } output_kind;

/* The byte derive_from_numbers() writes for a point of numbers (t, tbar). */
static uint8_t output_value(output_kind kind, int is_object, int t, int tbar)
{
    switch (kind) {
    case OUTPUT_SIMPLE_MASK:
        return (uint8_t)(classify_point(is_object, t, tbar) == P26_POINT_SIMPLE);
    case OUTPUT_POINT_TYPES:
        return (uint8_t)classify_point(is_object, t, tbar);
    default: /* OUTPUT_CLASSES_3D */
        return (uint8_t)classify_point_3d(is_object, t, tbar);
    }
}

/*
 * Shared body of p26_simple_points(), p26_point_types() and
 * p26_point_classes_3d(): computes T and T-bar, then classifies each point.
 */
static p26_status derive_from_numbers(const p26_image *binary, int connectivity, output_kind kind,
                                      p26_image **out)
{
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    *out = NULL;
    p26_image *t = NULL;
    p26_image *tbar = NULL;
    p26_status status = p26_topological_numbers(binary, connectivity, &t, &tbar);
    if (status == P26_OK)
        status = p26_image_alloc(binary->ndim, binary->shape, P26_U8, out);
    if (status == P26_OK) {
        const uint8_t *object = (const uint8_t *)binary->data;
        const uint8_t *t_data = (const uint8_t *)t->data;
        const uint8_t *tbar_data = (const uint8_t *)tbar->data;
        uint8_t *result = (uint8_t *)(*out)->data;
        for (p26_index i = 0; i < pixel_count(binary); i++)
            result[i] = output_value(kind, object[i] != 0, t_data[i], tbar_data[i]);
    }
    p26_image_free(t);
    p26_image_free(tbar);
    return status;
}

p26_status p26_simple_points(const p26_image *binary, int connectivity, p26_image **out)
{
    return derive_from_numbers(binary, connectivity, OUTPUT_SIMPLE_MASK, out);
}

p26_status p26_point_types(const p26_image *binary, int connectivity, p26_image **out)
{
    return derive_from_numbers(binary, connectivity, OUTPUT_POINT_TYPES, out);
}

/*
 * Checks the arguments of p26_point_classes_3d(). Table 1 of Malandain,
 * Bertrand & Ayache 1993 is written for a 3D image and a 26-connected object.
 * The dimension is checked before the connectivity, so that a 2D image is
 * always told it is 2D.
 */
static p26_status check_classes_3d_inputs(const p26_image *binary, int connectivity)
{
    const p26_status status = check_binary_image(binary);
    if (status != P26_OK)
        return status;
    if (binary->ndim != 3)
        return p26_fail(P26_E_INVALID_ARG,
                        "the Malandain-Bertrand-Ayache classification is defined for 3D images, "
                        "got a %dD image",
                        binary->ndim);
    if (connectivity == CONNECTIVITY_6)
        return p26_fail(P26_E_UNSUPPORTED, "the Malandain-Bertrand-Ayache classification is "
                                           "defined for 26-connected objects");
    if (connectivity == CONNECTIVITY_18)
        return p26_fail(P26_E_UNSUPPORTED,
                        "connectivity 18 is not supported: the Malandain-Bertrand-Ayache "
                        "classification is defined for 26-connected objects (use 26)");
    if (connectivity != CONNECTIVITY_26)
        return p26_fail(P26_E_INVALID_ARG,
                        "connectivity %d is invalid for the Malandain-Bertrand-Ayache "
                        "classification (use 26)",
                        connectivity);
    return P26_OK;
}

p26_status p26_point_classes_3d(const p26_image *binary, int connectivity, p26_image **out)
{
    if (out == NULL)
        return p26_fail(P26_E_INVALID_ARG, "out must not be NULL");
    *out = NULL;
    const p26_status status = check_classes_3d_inputs(binary, connectivity);
    if (status != P26_OK)
        return status;
    return derive_from_numbers(binary, connectivity, OUTPUT_CLASSES_3D, out);
}

/*
 * Fills the grid of a one-pixel interior (a 3x3 or 3x3x3 block, its center
 * being the interior) with the neighborhood of pixel (x, y, z) of binary.
 * Neighbors outside the image are background, as in make_padded_binary().
 */
static void copy_neighborhood(const p26_image *binary, p26_index x, p26_index y, p26_index z,
                              const padded_grid *grid)
{
    const uint8_t *source = (const uint8_t *)binary->data;
    const p26_index rs = p26_rs(binary);
    const p26_index cs = p26_cs(binary);
    const p26_index ds = p26_ds(binary);
    const int dz_max = binary->ndim == 3 ? BORDER_WIDTH : 0;
    for (int dz = -dz_max; dz <= dz_max; dz++)
        for (int dy = -BORDER_WIDTH; dy <= BORDER_WIDTH; dy++)
            for (int dx = -BORDER_WIDTH; dx <= BORDER_WIDTH; dx++) {
                const p26_index nx = x + dx;
                const p26_index ny = y + dy;
                const p26_index nz = z + dz;
                const int inside = nx >= 0 && nx < rs && ny >= 0 && ny < cs && nz >= 0 && nz < ds;
                /* Offset (0, 0, 0) from the center is the interior pixel (0, 0, 0). */
                grid->data[grid_index(grid, dx, dy, dz)] =
                    inside && source[(nz * cs + ny) * rs + nx] != 0;
            }
}

p26_status p26_topological_numbers_at(const p26_image *binary, p26_index point, int connectivity,
                                      int *t, int *tbar)
{
    if (t == NULL || tbar == NULL)
        return p26_fail(P26_E_INVALID_ARG, "t and tbar must not be NULL");
    p26_status status = check_inputs(binary, connectivity);
    if (status != P26_OK)
        return status;
    if (point < 0 || point >= pixel_count(binary))
        return p26_fail(P26_E_INVALID_ARG, "point %lld is outside the image (%lld pixels)",
                        (long long)point, (long long)pixel_count(binary));

    /* Index i = z * rs * cs + y * rs + x, inverted. */
    const p26_index rs = p26_rs(binary);
    const p26_index cs = p26_cs(binary);
    const p26_index x = point % rs;
    const p26_index y = (point / rs) % cs;
    const p26_index z = point / (rs * cs);

    uint8_t cells[NEIGHBORHOOD_MAX] = {0};
    padded_grid grid = {0};
    status = grid_init(&grid, binary->ndim, 1, 1, 1);
    if (status != P26_OK)
        return status;
    grid.data = cells;
    copy_neighborhood(binary, x, y, z, &grid);

    uint8_t t_value = 0;
    uint8_t tbar_value = 0;
    status = compute_numbers(&grid, connectivity, &t_value, &tbar_value);
    if (status == P26_OK) {
        *t = t_value;
        *tbar = tbar_value;
    }
    return status;
}

/* ------------------------------------------------------------------ */
/* Private entry point for exhaustive tests (topology_internal.h)      */
/* ------------------------------------------------------------------ */

p26_status topology_cube_begin(void)
{
    return topology3d_acquire();
}

void topology_cube_end(void)
{
    topology3d_release();
}

/* Arguments and results of cube_center_body(). */
typedef struct {
    const padded_grid *grid;
    int connectivity;
    int32_t t;
    int32_t tbar;
} cube_context;

/* Body run by p26_legacy_call(): T and T-bar of the center of the cube. */
static void cube_center_body(void *context)
{
    cube_context *cube = context;
    numbers_of_padded_point(cube->grid, cube->connectivity, TOPOLOGY_CUBE_CENTER, &cube->t,
                            &cube->tbar);
}

p26_status topology_numbers_3d_in_cube(const uint8_t cube[TOPOLOGY_CUBE_CELLS], int connectivity,
                                       int *t, int *tbar)
{
    if (connectivity != CONNECTIVITY_6 && connectivity != CONNECTIVITY_26)
        return p26_fail(P26_E_INVALID_ARG,
                        "connectivity %d is invalid for a 3x3x3 cube (use 6 or 26)", connectivity);

    /*
     * The cube is the padded grid of a one-voxel interior: same layout, the
     * center (index TOPOLOGY_CUBE_CENTER) being the interior voxel. Pink wants
     * a writable array of 0 and 1, hence the copy.
     */
    uint8_t cells[TOPOLOGY_CUBE_CELLS];
    for (int i = 0; i < TOPOLOGY_CUBE_CELLS; i++)
        cells[i] = cube[i] != 0;
    padded_grid grid = {0};
    const p26_status grid_status = grid_init(&grid, 3, 1, 1, 1);
    if (grid_status != P26_OK) /* cannot happen for a 1x1x1 interior */
        return grid_status;
    grid.data = cells;

    cube_context context = {&grid, connectivity, 0, 0};
    const p26_status status = p26_legacy_call(cube_center_body, &context);
    if (status == P26_OK) {
        *t = context.t;
        *tbar = context.tbar;
    }
    return status;
}

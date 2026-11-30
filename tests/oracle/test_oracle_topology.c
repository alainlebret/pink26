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
 * Differential tests of the topology layer: pink26's topological numbers and
 * point types against the original Pink (vendored, frozen copy in
 * tests/oracle/pink_ref), on pseudo-random binary images.
 *
 * Pink's functions refuse the points of the image frame, so the comparison
 * is made at every point that is NOT on the frame, calling top4/top8 and
 * mctopo3d_top6/mctopo3d_top26 on the original image. What this checks is
 * the pink26 layer: the border of background, the copy of the image and the
 * conversion of the results. The numbers themselves are checked against an
 * independent reference by tests/c/test_topology_exhaustive_2d.c and
 * tests/exhaustive/exhaustive_3d.c.
 *
 * Point types are compared with typetopobin() (4-connectivity) and
 * typetopobin8() (8-connectivity). Documented deviation: Pink returns 0 for
 * an object point of no listed type, the code of the background; pink26
 * returns P26_POINT_OTHER for it.
 *
 * Linking: the vendored Pink is compiled with every external symbol renamed
 * pinkref_<name> (tests/oracle/pinkref_prefix.h, generated), so this binary
 * links both libpink26.a (admitted Pink code, original names) and the frozen
 * copy without clash. Pink's own calls below keep their original spelling:
 * the prefix header, included before the vendored headers, renames them.
 * The admitted functions are reached through wrappers defined BEFORE the
 * prefix header is included, while their names are still intact.
 *
 * Includes only the vendored Pink headers and the public pink26 headers,
 * never src/include or src/legacy/include: both define struct xvimage.
 */

#include <stdint.h>
#include <stdio.h>
#include <pink26/topology.h>
#include "p26_test_helpers.h"

/*
 * Admitted Pink functions, declared by hand (the admitted headers cannot be
 * included here: they define struct xvimage, as the vendored ones do). The
 * wrappers below must come before pinkref_prefix.h, which renames these names.
 * Signatures as in src/legacy/include/mctopo.h and mctopo3d.h.
 */
extern void top8(uint8_t *img, int64_t p, int64_t rs, int64_t n, int32_t *t, int32_t *tb);
extern void mctopo3d_top26(uint8_t *img, int64_t p, int64_t rs, int64_t ps, int64_t n, int32_t *t,
                           int32_t *tb);
extern void mctopo3d_init_topo3d(void);
extern void mctopo3d_termine_topo3d(void);

static void admitted_top8(uint8_t *img, int64_t p, int64_t rs, int64_t n, int32_t *t, int32_t *tb)
{
    top8(img, p, rs, n, t, tb);
}

static void admitted_top26(uint8_t *img, int64_t p, int64_t rs, int64_t ps, int64_t n, int32_t *t,
                           int32_t *tb)
{
    mctopo3d_top26(img, p, rs, ps, n, t, tb);
}

static void admitted_init_topo3d(void)
{
    mctopo3d_init_topo3d();
}

static void admitted_termine_topo3d(void)
{
    mctopo3d_termine_topo3d();
}

/* From here on, Pink names mean the frozen original (pinkref_*). The header renames
   every identifier that matches a Pink global, so locals must avoid Pink names. */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mctopo.h"
#include "mctopo3d.h"

/* Fixed seed: the same sequence on every run. */
enum { RANDOM_SEED = 26 };

/* Image sizes: rs x cs in 2D, rs x cs x ds in 3D. */
enum { ROW_SIZE_2D = 17, COLUMN_SIZE_2D = 13, ROW_SIZE_3D = 9, COLUMN_SIZE_3D = 8, DEPTH_3D = 7 };

#define DENSITY_COUNT 3
static const double densities[DENSITY_COUNT] = {0.3, 0.5, 0.7};

/* xorshift64 generator. */
static uint64_t rng_state = RANDOM_SEED;

static uint64_t rng_next(void)
{
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}

/* Each pixel is 1 with probability `density`, else 0. */
static void fill_random_binary(uint8_t *data, p26_index count, double density)
{
    const double scale = 9007199254740992.0; /* 2^53 */
    for (p26_index i = 0; i < count; i++)
        data[i] = (double)(rng_next() >> 11) / scale < density;
}

/* An owned P26_U8 image with a copy of data; NULL on failure. */
static p26_image *make_image(int ndim, const p26_index *shape, const uint8_t *data, p26_index count)
{
    p26_image *img = NULL;
    if (p26_image_alloc(ndim, shape, P26_U8, &img) != P26_OK)
        return NULL;
    memcpy(img->data, data, (size_t)count);
    return img;
}

/* Counts of one comparison run. */
typedef struct {
    p26_index compared;   /* points compared (frame excluded) */
    p26_index mismatches; /* points where pink26 and Pink differ */
} comparison;

static void note_mismatch(comparison *result, const char *what, p26_index p, int connectivity,
                          int expected, int actual)
{
    if (result->mismatches == 0)
        printf("\nfirst %s mismatch at point %lld, connectivity %d: Pink %d, pink26 %d\n", what,
               (long long)p, connectivity, expected, actual);
    result->mismatches++;
}

/* True if the point (x, y, z) is on the frame of an image rs x cs x ds. */
static int on_frame(p26_index x, p26_index y, p26_index z, p26_index rs, p26_index cs, p26_index ds)
{
    return x == 0 || y == 0 || x == rs - 1 || y == cs - 1 || (ds > 1 && (z == 0 || z == ds - 1));
}

/* Pink's T and T-bar at point p of a 2D or 3D image. */
static void pink_numbers(uint8_t *data, p26_index p, int connectivity, p26_index rs, p26_index ps,
                         p26_index count, int32_t *t, int32_t *tbar)
{
    switch (connectivity) {
    case 4:
        top4(data, p, rs, count, t, tbar);
        break;
    case 8:
        top8(data, p, rs, count, t, tbar);
        break;
    case 6:
        mctopo3d_top6(data, p, rs, ps, count, t, tbar);
        break;
    default:
        mctopo3d_top26(data, p, rs, ps, count, t, tbar);
        break;
    }
}

/*
 * Compares T and T-bar of pink26 (whole image and single point) with Pink's,
 * on a random image of the given sizes (ds = 1 for a 2D image).
 */
static comparison compare_numbers(p26_index rs, p26_index cs, p26_index ds, int connectivity,
                                  double density)
{
    comparison result = {0, 0};
    const p26_index ps = rs * cs;
    const p26_index count = ps * ds;
    const int ndim = ds > 1 ? 3 : 2;
    const p26_index shape[3] = {ds > 1 ? ds : cs, ds > 1 ? cs : rs, rs};
    const p26_index shape_2d[3] = {cs, rs, 1};
    uint8_t *data = malloc((size_t)count);
    p26_image *binary = NULL;
    p26_image *t_image = NULL;
    p26_image *tbar_image = NULL;
    if (data == NULL)
        return (comparison){0, 1};
    fill_random_binary(data, count, density);
    binary = make_image(ndim, ndim == 3 ? shape : shape_2d, data, count);
    if (binary == NULL ||
        p26_topological_numbers(binary, connectivity, &t_image, &tbar_image) != P26_OK) {
        free(data);
        p26_image_free(binary);
        return (comparison){0, 1};
    }
    /* Whole-image and single-point versions of pink26 first: they initialize and
       release Pink's 3D tables themselves, so Pink's own calls come after. */
    const uint8_t *t_pink26 = (const uint8_t *)t_image->data;
    const uint8_t *tbar_pink26 = (const uint8_t *)tbar_image->data;
    uint8_t *at_t = malloc((size_t)count);
    uint8_t *at_tbar = malloc((size_t)count);
    for (p26_index p = 0; at_t != NULL && at_tbar != NULL && p < count; p++) {
        int t = -1;
        int tbar = -1;
        if (p26_topological_numbers_at(binary, p, connectivity, &t, &tbar) != P26_OK)
            t = tbar = -1;
        at_t[p] = (uint8_t)t;
        at_tbar[p] = (uint8_t)tbar;
    }
    if (ndim == 3)
        mctopo3d_init_topo3d();
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++) {
                if (on_frame(x, y, z, rs, cs, ds))
                    continue;
                const p26_index p = z * ps + y * rs + x;
                int32_t t = -1;
                int32_t tbar = -1;
                pink_numbers(data, p, connectivity, rs, ps, count, &t, &tbar);
                result.compared++;
                if (t != t_pink26[p] || tbar != tbar_pink26[p])
                    note_mismatch(&result, "numbers", p, connectivity, t * 10 + tbar,
                                  t_pink26[p] * 10 + tbar_pink26[p]);
                if (at_t == NULL || at_tbar == NULL || t != at_t[p] || tbar != at_tbar[p])
                    note_mismatch(&result, "numbers_at", p, connectivity, t * 10 + tbar,
                                  at_t == NULL ? -1 : at_t[p] * 10 + at_tbar[p]);
            }
    if (ndim == 3)
        mctopo3d_termine_topo3d();
    free(at_t);
    free(at_tbar);
    free(data);
    p26_image_free(binary);
    p26_image_free(t_image);
    p26_image_free(tbar_image);
    return result;
}

/* Compares p26_point_types with typetopobin / typetopobin8 on a random 2D image. */
static comparison compare_point_types(int connectivity, double density)
{
    comparison result = {0, 0};
    const p26_index rs = ROW_SIZE_2D;
    const p26_index cs = COLUMN_SIZE_2D;
    const p26_index count = rs * cs;
    const p26_index shape[2] = {cs, rs};
    uint8_t data[ROW_SIZE_2D * COLUMN_SIZE_2D];
    fill_random_binary(data, count, density);
    p26_image *binary = make_image(2, shape, data, count);
    p26_image *types = NULL;
    if (binary == NULL || p26_point_types(binary, connectivity, &types) != P26_OK) {
        p26_image_free(binary);
        return (comparison){0, 1};
    }
    const uint8_t *types_pink26 = (const uint8_t *)types->data;
    for (p26_index y = 1; y < cs - 1; y++)
        for (p26_index x = 1; x < rs - 1; x++) {
            const p26_index p = y * rs + x;
            int32_t expected = connectivity == 4 ? typetopobin(data, p, rs, count)
                                                 : typetopobin8(data, p, rs, count);
            /* Pink's 0 for an object point means "no listed type": OTHER in pink26. */
            if (data[p] != 0 && expected == 0)
                expected = P26_POINT_OTHER;
            result.compared++;
            if (types_pink26[p] != expected)
                note_mismatch(&result, "point type", p, connectivity, expected, types_pink26[p]);
        }
    p26_image_free(binary);
    p26_image_free(types);
    return result;
}

MU_TEST(numbers_2d_match_pink_off_the_frame)
{
    rng_state = RANDOM_SEED;
    const int connectivities[2] = {4, 8};
    for (int k = 0; k < 2; k++)
        for (int d = 0; d < DENSITY_COUNT; d++) {
            const comparison result =
                compare_numbers(ROW_SIZE_2D, COLUMN_SIZE_2D, 1, connectivities[k], densities[d]);
            mu_assert_i64_eq((ROW_SIZE_2D - 2) * (COLUMN_SIZE_2D - 2), result.compared);
            mu_assert_i64_eq(0, result.mismatches);
        }
}

MU_TEST(numbers_3d_match_pink_off_the_frame)
{
    rng_state = RANDOM_SEED;
    const int connectivities[2] = {6, 26};
    for (int k = 0; k < 2; k++)
        for (int d = 0; d < DENSITY_COUNT; d++) {
            const comparison result = compare_numbers(ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D,
                                                      connectivities[k], densities[d]);
            mu_assert_i64_eq((ROW_SIZE_3D - 2) * (COLUMN_SIZE_3D - 2) * (DEPTH_3D - 2),
                             result.compared);
            mu_assert_i64_eq(0, result.mismatches);
        }
}

MU_TEST(point_types_2d_match_pink_except_other)
{
    rng_state = RANDOM_SEED;
    const int connectivities[2] = {4, 8};
    for (int k = 0; k < 2; k++)
        for (int d = 0; d < DENSITY_COUNT; d++) {
            const comparison result = compare_point_types(connectivities[k], densities[d]);
            mu_assert_i64_eq((ROW_SIZE_2D - 2) * (COLUMN_SIZE_2D - 2), result.compared);
            mu_assert_i64_eq(0, result.mismatches);
        }
}

/*
 * Proves that both copies of Pink are linked at once: the admitted top8 and
 * mctopo3d_top26 (libpink26.a) against the original ones (pinkref_*).
 */
MU_TEST(admitted_and_original_both_linked)
{
    /* All 256 neighborhoods of a 3x3 image, centre at index 4. */
    for (int bits = 0; bits < 256; bits++) {
        uint8_t img[9];
        for (int i = 0; i < 9; i++)
            img[i] = i == 4 ? 1 : (uint8_t)((bits >> (i < 4 ? i : i - 1)) & 1);
        int32_t t_admitted = -1, tb_admitted = -1, t_original = -2, tb_original = -2;
        admitted_top8(img, 4, 3, 9, &t_admitted, &tb_admitted);
        top8(img, 4, 3, 9, &t_original, &tb_original); /* renamed pinkref_top8 */
        mu_assert_i64_eq(t_original, t_admitted);
        mu_assert_i64_eq(tb_original, tb_admitted);
    }

    /* 10 000 pseudo-random 3x3x3 neighborhoods, 26-connectivity. */
    rng_state = RANDOM_SEED;
    admitted_init_topo3d();
    mctopo3d_init_topo3d(); /* renamed pinkref_mctopo3d_init_topo3d */
    p26_index mismatches = 0;
    for (int n = 0; n < 10000; n++) {
        uint8_t cube[27];
        fill_random_binary(cube, 27, 0.5);
        cube[13] = 1;
        int32_t t_admitted = -1, tb_admitted = -1, t_original = -2, tb_original = -2;
        admitted_top26(cube, 13, 3, 9, 27, &t_admitted, &tb_admitted);
        mctopo3d_top26(cube, 13, 3, 9, 27, &t_original, &tb_original);
        if (t_admitted != t_original || tb_admitted != tb_original)
            mismatches++;
    }
    mctopo3d_termine_topo3d();
    admitted_termine_topo3d();
    mu_assert_i64_eq(0, mismatches);
}

MU_TEST_SUITE(oracle_topology_suite)
{
    MU_RUN_TEST(admitted_and_original_both_linked);
    MU_RUN_TEST(numbers_2d_match_pink_off_the_frame);
    MU_RUN_TEST(numbers_3d_match_pink_off_the_frame);
    MU_RUN_TEST(point_types_2d_match_pink_except_other);
}

int main(void)
{
    MU_RUN_SUITE(oracle_topology_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

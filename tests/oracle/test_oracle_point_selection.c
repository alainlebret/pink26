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
 * Differential tests of the point selectors: p26_end_points,
 * p26_curve_points and p26_junction_points against the original Pink
 * (vendored, frozen copy in tests/oracle/pink_ref: lptend, lptcurve,
 * lptjunction of lseltopo.c), on pseudo-random binary images, compared
 * pixel for pixel.
 *
 * Images: 2D 24 x 20 and 3D 12 x 10 x 8, densities 0.2 and 0.5, a fixed
 * seed. Each image is given to every selector in every connectivity pink26
 * accepts (4 and 8 in 2D, 6 and 26 in 3D). pink26 runs Pink's code
 * unchanged, so the results must be equal.
 *
 * Framing: the original gets the pink26 image inside the same frame of
 * 1 pixel of background that pink26 adds (along z too in 3D). Its result on
 * the frame must stay 0 (Pink never selects a border point).
 *
 * Linking and naming: as in test_oracle_skeleton.c, the vendored Pink is
 * renamed pinkref_*; the prefix header comes after the pink26 headers.
 * lseltopo.c's lsimplepair and lminimalsimplepair need mckhalimsky3d.c,
 * which is not vendored: their callees are stubs that abort
 * (tests/oracle/pinkref_stubs.c), never reached here.
 */

#include <stdint.h>
#include <stdio.h>
#include <pink26/image.h>
#include <pink26/point_selection.h>
#include "p26_test_helpers.h"

/* From here on, Pink names mean the frozen original (pinkref_*). */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mcimage.h"
#include "lseltopo.h"

/* Fixed seed: the same sequence on every run. */
enum { RANDOM_SEED = 26 };

/* Interior sizes: rs x cs in 2D, rs x cs x ds in 3D; frame of BORDER pixels. */
enum {
    ROW_SIZE_2D = 24,
    COLUMN_SIZE_2D = 20,
    ROW_SIZE_3D = 12,
    COLUMN_SIZE_3D = 10,
    DEPTH_3D = 8,
    BORDER = 1
};

#define DENSITY_COUNT 2
static const double densities[DENSITY_COUNT] = {0.2, 0.5};

/* Random images per (dimension, density). */
enum { IMAGES_PER_DENSITY = 4 };

/* The functions compared. */
typedef enum { END, CURVE, JUNCTION, SELECTOR_COUNT } selector_id;

static const char *const selector_names[SELECTOR_COUNT] = {"lptend", "lptcurve", "lptjunction"};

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

/* Uniform in [0, 1). */
static double rng_uniform(void)
{
    return (double)(rng_next() >> 11) / 9007199254740992.0; /* 2^53 */
}

/* Runs pink26's selector. */
static p26_status run_pink26(selector_id s, const p26_image *binary, int connectivity,
                             p26_image **out)
{
    switch (s) {
    case END:
        return p26_end_points(binary, connectivity, out);
    case CURVE:
        return p26_curve_points(binary, connectivity, out);
    default:
        return p26_junction_points(binary, connectivity, out);
    }
}

/* Runs the original's selector on the framed image, in place; Pink's return value. */
static int32_t run_original(selector_id s, struct xvimage *image, int32_t connectivity)
{
    switch (s) {
    case END:
        return lptend(image, connectivity);
    case CURVE:
        return lptcurve(image, connectivity);
    default:
        return lptjunction(image, connectivity);
    }
}

/* Sizes of one random image and the image itself. */
typedef struct {
    p26_index rs, cs, ds; /* interior sizes */
    p26_index z_border;   /* BORDER in 3D, 0 in 2D */
    p26_image *binary;    /* pink26 input */
} random_image;

/* Index in the framed image of the interior point (x, y, z). */
static p26_index framed_index(const random_image *r, p26_index x, p26_index y, p26_index z)
{
    return ((z + r->z_border) * (r->cs + 2 * BORDER) + y + BORDER) * (r->rs + 2 * BORDER) + x +
           BORDER;
}

/* A random image of the dimension; binary is NULL on failure. */
static random_image make_random_image(int ndim, double density)
{
    random_image r = {0};
    r.rs = ndim == 2 ? ROW_SIZE_2D : ROW_SIZE_3D;
    r.cs = ndim == 2 ? COLUMN_SIZE_2D : COLUMN_SIZE_3D;
    r.ds = ndim == 2 ? 1 : DEPTH_3D;
    r.z_border = ndim == 2 ? 0 : BORDER;
    const p26_index shape_2d[2] = {r.cs, r.rs};
    const p26_index shape_3d[3] = {r.ds, r.cs, r.rs};
    if (p26_image_alloc(ndim, ndim == 2 ? shape_2d : shape_3d, P26_U8, &r.binary) != P26_OK)
        return r;
    uint8_t *data = r.binary->data;
    const p26_index count = r.rs * r.cs * r.ds;
    for (p26_index i = 0; i < count; i++)
        data[i] = rng_uniform() < density;
    return r;
}

/*
 * Pixels where pink26's and the original's selections differ, plus the
 * points the original left on the frame; -1 if a call fails. Prints the
 * first differing point.
 */
static long compare_once(const random_image *r, selector_id s, int connectivity)
{
    const p26_index framed_ds = r->ds + 2 * r->z_border;
    struct xvimage *object =
        allocimage(NULL, r->rs + 2 * BORDER, r->cs + 2 * BORDER, framed_ds, VFF_TYP_1_BYTE);
    p26_image *result = NULL;
    long mismatches = -1;
    if (object == NULL || run_pink26(s, r->binary, connectivity, &result) != P26_OK) {
        if (object != NULL)
            freeimage(object);
        return -1;
    }
    const uint8_t *binary = r->binary->data;
    p26_index i = 0;
    for (p26_index z = 0; z < r->ds; z++)
        for (p26_index y = 0; y < r->cs; y++)
            for (p26_index x = 0; x < r->rs; x++, i++)
                UCHARDATA(object)[framed_index(r, x, y, z)] = binary[i] ? 255 : 0;
    if (run_original(s, object, (int32_t)connectivity)) {
        const uint8_t *ours = result->data;
        const p26_index framed_count = (r->rs + 2 * BORDER) * (r->cs + 2 * BORDER) * framed_ds;
        long theirs_total = 0;
        long theirs_inside = 0;
        mismatches = 0;
        for (p26_index k = 0; k < framed_count; k++)
            theirs_total += UCHARDATA(object)[k] != 0;
        i = 0;
        for (p26_index z = 0; z < r->ds; z++)
            for (p26_index y = 0; y < r->cs; y++)
                for (p26_index x = 0; x < r->rs; x++, i++) {
                    const int theirs = UCHARDATA(object)[framed_index(r, x, y, z)] != 0;
                    if (ours[i] != theirs && mismatches == 0)
                        printf("\nfirst mismatch: %s, connectivity %d, point (%lld, %lld, %lld): "
                               "Pink %d, pink26 %d\n",
                               selector_names[s], connectivity, (long long)x, (long long)y,
                               (long long)z, theirs, ours[i]);
                    mismatches += ours[i] != theirs;
                    theirs_inside += theirs;
                }
        mismatches += theirs_total - theirs_inside; /* points left on the frame */
    }
    p26_image_free(result);
    freeimage(object);
    return mismatches;
}

/*
 * Every selector and connectivity of the dimension on the random images;
 * first nonzero count, else 0. selected[s] receives the number of points
 * pink26's selector s selected in all (to check that the images mean
 * something).
 */
static long compare_dimension(int ndim, long selected[SELECTOR_COUNT])
{
    const int connectivities[2] = {ndim == 2 ? 4 : 6, ndim == 2 ? 8 : 26};
    for (int s = END; s < SELECTOR_COUNT; s++)
        selected[s] = 0;
    for (int d = 0; d < DENSITY_COUNT; d++)
        for (int n = 0; n < IMAGES_PER_DENSITY; n++) {
            random_image r = make_random_image(ndim, densities[d]);
            if (r.binary == NULL)
                return -1;
            for (int s = END; s < SELECTOR_COUNT; s++)
                for (int c = 0; c < 2; c++) {
                    const long mismatches = compare_once(&r, (selector_id)s, connectivities[c]);
                    if (mismatches != 0) {
                        printf("(%dD, density %.2f, image %d) ", ndim, densities[d], n);
                        p26_image_free(r.binary);
                        return mismatches;
                    }
                    p26_image *out = NULL;
                    if (run_pink26((selector_id)s, r.binary, connectivities[c], &out) == P26_OK) {
                        const uint8_t *data = out->data;
                        for (p26_index k = 0; k < r.rs * r.cs * r.ds; k++)
                            selected[s] += data[k];
                    }
                    p26_image_free(out);
                }
            p26_image_free(r.binary);
        }
    return 0;
}

MU_TEST(selectors_2d_match_pink)
{
    long selected[SELECTOR_COUNT];
    mu_assert_i64_eq(0, compare_dimension(2, selected));
    for (int s = END; s < SELECTOR_COUNT; s++)
        mu_check(selected[s] > 0);
}

MU_TEST(selectors_3d_match_pink)
{
    long selected[SELECTOR_COUNT];
    mu_assert_i64_eq(0, compare_dimension(3, selected));
    for (int s = END; s < SELECTOR_COUNT; s++)
        mu_check(selected[s] > 0);
}

MU_TEST_SUITE(oracle_point_selection_suite)
{
    MU_RUN_TEST(selectors_2d_match_pink);
    MU_RUN_TEST(selectors_3d_match_pink);
}

int main(void)
{
    MU_RUN_SUITE(oracle_point_selection_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

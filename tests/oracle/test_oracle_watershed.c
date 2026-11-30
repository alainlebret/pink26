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
 * Differential tests of the topological watershed (pink26/watershed.h)
 * against the original Pink (vendored, frozen copy in tests/oracle/pink_ref).
 *
 * The original gets the same image inverted (255 - v), with no frame, as
 * Pink's commands wshedtopo and watershed do without their option i, and
 * its result is inverted back; lwshedtopobin gets the same markers (any
 * nonzero value), and its lines are the points it leaves at 0.
 * In 2D and 3D, for every accepted connectivity (4, 8; 6, 18, 26).
 *
 * Property mode. pink26 corrects a proved defect of Pink's Watershed()
 * (see pink26/watershed.h and the "pink26: fix" mark of the two passes in
 * src/legacy/lwshedtopo.c), so its results may differ from Pink's: after
 * Pink's own pass, every point is tested once more. The test asserts:
 *   - topological watershed: pink26's result is at most the input, a
 *     W-thinning of it ([Ber05] theorem 7, checked by
 *     p26_lower_sections_match) and has no W-destructible point ([Ber05]
 *     definition 10);
 *   - lines (lwshedtopobin runs the same Watershed()): they are 0/1, miss
 *     no marker, and leave every marker region of pink26/watershed.h alone
 *     in its basin.
 * It also asserts the guarantee of pink26/watershed.h (pink26 gives Pink's
 * watershed whenever Pink's has no W-destructible point; the lines are
 * Pink's on every image here) and that Pink's raw lines are 0/255 only. The
 * number of images where pink26 gives Pink's result, and where Pink leaves
 * W-destructible points, is printed.
 *
 * Inputs never given to the frozen Pink (ruling R9 of phase 1d):
 *   - a constant image, or markers that cover the whole image: the
 *     component tree then has a single node, and Pink's LCApreprocess
 *     writes past an empty allocation (fixed in pink26; these cases are
 *     tested on pink26 only, in tests/c/test_watershed.c);
 *   - no marker at all: Pink's reconsTree reads outside its tree (pink26
 *     refuses it).
 * The frozen Pink also writes past its table Represent when the component
 * tree keeps few nodes (fixed in pink26, see lwshedtopo_lca_tables_fit_the_tree
 * in tests/c/test_legacy_admission.c): the images here are large enough for
 * the trees to lose many nodes in compressTree. The 3 x 3 image of
 * pink_watershed_leaves_a_w_destructible_point is small: these inputs were
 * checked with the frozen Pink built under ASan (task 6 report).
 *
 * Images: three kinds, uniform values smoothed over the 3 x 3 (x 3) window
 * and quantised to 16 levels, uniform values quantised to 4 levels (many
 * plateaus), and uniform values in [0, 255].
 *
 * Linking and naming: as in test_oracle_skeleton.c, the vendored Pink is
 * renamed pinkref_*; the prefix header comes after the pink26 headers.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pink26/image.h>
#include <pink26/watershed.h>
#include "p26_gray_topology.h"
#include "p26_test_helpers.h"

/* From here on, Pink names mean the frozen original (pinkref_*). */
#include "pinkref_prefix.h"
#include "mccodimage.h"
#include "mcimage.h"
#include "lwshedtopo.h"

enum { RANDOM_SEED = 26 };

/* Sizes: rs x cs in 2D, rs x cs x ds in 3D. */
enum {
    ROW_SIZE_2D = 30,
    COLUMN_SIZE_2D = 26,
    ROW_SIZE_3D = 14,
    COLUMN_SIZE_3D = 12,
    DEPTH_3D = 10
};

/* Images per case and image kind; image kinds; markers: about one point in MARKER_RARITY. */
enum { IMAGES_PER_CASE = 3, IMAGE_KINDS = 3, MARKER_RARITY = 40 };

#define WATERSHED_CASES 5
static const int case_ndim[WATERSHED_CASES] = {2, 2, 3, 3, 3};
static const int case_connectivity[WATERSHED_CASES] = {4, 8, 6, 18, 26};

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

/* Everything one comparison allocates. */
typedef struct {
    p26_index rs, cs, ds, n;
    p26_image *image;         /* pink26 input */
    p26_image *markers;       /* pink26 markers (lines only) */
    p26_image *result;        /* pink26 result */
    struct xvimage *original; /* the original's image, inverted, then its result */
    struct xvimage *original_markers;
} comparison;

static void free_comparison(comparison *c)
{
    p26_image_free(c->image);
    p26_image_free(c->markers);
    p26_image_free(c->result);
    if (c->original != NULL)
        freeimage(c->original);
    if (c->original_markers != NULL)
        freeimage(c->original_markers);
}

/* The mean of values over the 3 x 3 (x 3) window of (x, y, z), cut at the border. */
static int window_mean(const comparison *c, const uint8_t *values, p26_index x, p26_index y,
                       p26_index z)
{
    const p26_index z_reach = c->ds > 1 ? 1 : 0;
    int sum = 0, count = 0;
    for (p26_index dz = -z_reach; dz <= z_reach; dz++)
        for (p26_index dy = -1; dy <= 1; dy++)
            for (p26_index dx = -1; dx <= 1; dx++) {
                const p26_index nx = x + dx, ny = y + dy, nz = z + dz;
                if (nx < 0 || nx >= c->rs || ny < 0 || ny >= c->cs || nz < 0 || nz >= c->ds)
                    continue;
                sum += values[(nz * c->cs + ny) * c->rs + nx];
                count++;
            }
    return sum / count;
}

/* Fills c->image with a random image of the given kind (0: smoothed, 1: plateaus, 2: uniform). */
static void fill_image(comparison *c, int kind, uint8_t *noise)
{
    for (p26_index i = 0; i < c->n; i++)
        noise[i] = (uint8_t)(rng_next() >> 56);
    uint8_t *image = c->image->data;
    p26_index i = 0;
    for (p26_index z = 0; z < c->ds; z++)
        for (p26_index y = 0; y < c->cs; y++)
            for (p26_index x = 0; x < c->rs; x++, i++) {
                if (kind == 0)
                    image[i] = (uint8_t)(window_mean(c, noise, x, y, z) * 16 / 256 * 17);
                else if (kind == 1)
                    image[i] = (uint8_t)(noise[i] * 4 / 256 * 85);
                else
                    image[i] = noise[i];
            }
}

/* 1 if every pixel of img has the same value. */
static int is_constant(const p26_image *img, p26_index n)
{
    const uint8_t *d = img->data;
    for (p26_index i = 1; i < n; i++)
        if (d[i] != d[0])
            return 0;
    return 1;
}

/*
 * Allocates and fills the images of one comparison (markers if with_markers);
 * 0 on failure or if the input is one the frozen Pink must not get (R9).
 */
static int prepare_comparison(comparison *c, int ndim, int kind, int with_markers)
{
    c->rs = ndim == 2 ? ROW_SIZE_2D : ROW_SIZE_3D;
    c->cs = ndim == 2 ? COLUMN_SIZE_2D : COLUMN_SIZE_3D;
    c->ds = ndim == 2 ? 1 : DEPTH_3D;
    c->n = c->rs * c->cs * c->ds;
    const p26_index shape_2d[2] = {c->cs, c->rs};
    const p26_index shape_3d[3] = {c->ds, c->cs, c->rs};
    const p26_index *shape = ndim == 2 ? shape_2d : shape_3d;
    uint8_t *noise = malloc((size_t)c->n);
    c->original = allocimage(NULL, c->rs, c->cs, c->ds, VFF_TYP_1_BYTE);
    if (noise == NULL || c->original == NULL ||
        p26_image_alloc(ndim, shape, P26_U8, &c->image) != P26_OK) {
        free(noise);
        return 0;
    }
    fill_image(c, kind, noise);
    free(noise);
    if (with_markers) {
        c->original_markers = allocimage(NULL, c->rs, c->cs, c->ds, VFF_TYP_1_BYTE);
        if (c->original_markers == NULL ||
            p26_image_alloc(ndim, shape, P26_U8, &c->markers) != P26_OK)
            return 0;
        uint8_t *m = c->markers->data;
        for (p26_index i = 0; i < c->n; i++)
            m[i] = rng_next() % MARKER_RARITY == 0 ? (uint8_t)(1 + rng_next() % 255) : 0;
        m[0] = 1;
        m[c->n - 1] = 200;
        memcpy(UCHARDATA(c->original_markers), m, (size_t)c->n);
    }
    const uint8_t *image = c->image->data;
    for (p26_index i = 0; i < c->n; i++)
        UCHARDATA(c->original)[i] = (uint8_t)(255 - image[i]);
    /* R9: a single-node component tree overflows the frozen Pink's heap */
    return !is_constant(c->image, c->n);
}

/* Outcome of the check of one image. */
typedef enum {
    CHECK_OK = 0,
    CHECK_NOT_USABLE, /* allocation failed, or an input the frozen Pink must not get */
    CHECK_CALL_FAILED,
    CHECK_NOT_BELOW_INPUT,
    CHECK_NOT_A_W_THINNING,
    CHECK_W_DESTRUCTIBLE_LEFT,
    CHECK_NOT_ZERO_ONE,
    CHECK_LINE_ON_MARKER,
    CHECK_REGIONS_DO_NOT_MATCH,
    CHECK_PINK_LINES_NOT_ZERO_255,  /* the original's lines must be 0 or 255 only */
    CHECK_DIFFERS_FROM_CORRECT_PINK /* see check_agreement() */
} check_result;

/* Information gathered over the images. */
typedef struct {
    int images;
    int identical;         /* pink26 gives Pink's result */
    int pink_destructible; /* Pink leaves a W-destructible point (watershed only) */
} agreement;

/* A U8 image of the shape of c->image, or NULL. */
static p26_image *blank_like(const comparison *c)
{
    p26_image *img = NULL;
    return p26_image_alloc(c->image->ndim, c->image->shape, P26_U8, &img) == P26_OK ? img : NULL;
}

/*
 * The original's result, inverted back (lines: 1 where it gave 0); NULL on
 * failure. For the lines, call it only after check_pink_lines().
 */
static p26_image *original_result(const comparison *c, int with_markers)
{
    p26_image *theirs = blank_like(c);
    uint8_t *t = theirs != NULL ? theirs->data : NULL;
    for (p26_index i = 0; t != NULL && i < c->n; i++)
        t[i] = with_markers ? UCHARDATA(c->original)[i] == 0
                            : (uint8_t)(255 - UCHARDATA(c->original)[i]);
    return theirs;
}

/* The properties of pink26's topological watershed c->result. */
static check_result check_watershed(const comparison *c, int connectivity)
{
    const uint8_t *f = c->image->data, *r = c->result->data;
    for (p26_index i = 0; i < c->n; i++)
        if (r[i] > f[i])
            return CHECK_NOT_BELOW_INPUT;
    if (!p26_lower_sections_match(c->image, c->result, connectivity))
        return CHECK_NOT_A_W_THINNING;
    if (p26_count_w_destructible(c->result, connectivity) != 0)
        return CHECK_W_DESTRUCTIBLE_LEFT;
    return CHECK_OK;
}

/*
 * The properties of the lines c->result: 0/1, no line on a marker, and the
 * points off the lines are an extension of the marker regions (the
 * components of {image = 0} union markers that hold a marker, see
 * pink26/watershed.h).
 */
static check_result check_lines(const comparison *c, int connectivity)
{
    const uint8_t *f = c->image->data, *m = c->markers->data, *l = c->result->data;
    for (p26_index i = 0; i < c->n; i++) {
        if (l[i] > 1)
            return CHECK_NOT_ZERO_ONE;
        if (m[i] != 0 && l[i] != 0)
            return CHECK_LINE_ON_MARKER;
    }
    p26_image *zeros_or_markers = blank_like(c), *in_regions = blank_like(c);
    p26_image *off_lines = blank_like(c), *regions = NULL;
    check_result result = CHECK_CALL_FAILED;
    if (zeros_or_markers != NULL && in_regions != NULL && off_lines != NULL) {
        uint8_t *z = zeros_or_markers->data;
        for (p26_index i = 0; i < c->n; i++)
            z[i] = f[i] == 0 || m[i] != 0;
        regions = p26_geodesic_reconstruction(zeros_or_markers, c->markers, connectivity);
    }
    if (regions != NULL) {
        const uint8_t *g = regions->data;
        uint8_t *a = in_regions->data, *b = off_lines->data;
        for (p26_index i = 0; i < c->n; i++) {
            a[i] = g[i] ? 0 : 255;
            b[i] = l[i] ? 255 : 0;
        }
        result = p26_lower_sections_match(in_regions, off_lines, connectivity)
                     ? CHECK_OK
                     : CHECK_REGIONS_DO_NOT_MATCH;
    }
    p26_image_free(regions);
    p26_image_free(off_lines);
    p26_image_free(in_regions);
    p26_image_free(zeros_or_markers);
    return result;
}

/* The original's raw lines are 0 (line) or 255 (basin) only. */
static check_result check_pink_lines(const comparison *c)
{
    for (p26_index i = 0; i < c->n; i++)
        if (UCHARDATA(c->original)[i] != 0 && UCHARDATA(c->original)[i] != 255)
            return CHECK_PINK_LINES_NOT_ZERO_255;
    return CHECK_OK;
}

/*
 * The guarantee of pink26/watershed.h: pink26 differs from Pink only where
 * Pink's result kept a W-destructible point (its second pass then lowers
 * nothing). For the watershed, pink26's result must be Pink's whenever
 * Pink's has no W-destructible point. For the lines, the grayscale result
 * of Pink's Watershed() is not visible: the lines must be Pink's on every
 * image here (no image was found where Pink's internal watershed kept a
 * W-destructible point that changes the lines; see the task 6 report).
 * Counts the agreement.
 */
static check_result check_agreement(const comparison *c, const p26_image *theirs, int with_markers,
                                    int connectivity, agreement *counts)
{
    const int identical = memcmp(theirs->data, c->result->data, (size_t)c->n) == 0;
    const int pink_destructible =
        !with_markers && p26_count_w_destructible(theirs, connectivity) != 0;
    counts->images++;
    counts->identical += identical;
    counts->pink_destructible += pink_destructible;
    return identical || pink_destructible ? CHECK_OK : CHECK_DIFFERS_FROM_CORRECT_PINK;
}

/* Runs both on one random image (markers: lines), checks pink26's result, counts agreement. */
static check_result check_once(int ndim, int connectivity, int kind, int with_markers,
                               agreement *counts)
{
    comparison c = {0};
    check_result result = CHECK_NOT_USABLE;
    if (prepare_comparison(&c, ndim, kind, with_markers)) {
        const p26_status status =
            with_markers ? p26_watershed_lines(c.image, c.markers, connectivity, &c.result)
                         : p26_topological_watershed(c.image, connectivity, &c.result);
        const int32_t ok = with_markers
                               ? lwshedtopobin(c.original, c.original_markers, connectivity)
                               : lwshedtopo_lwshedtopo(c.original, connectivity);
        result = status != P26_OK || ok != 1 ? CHECK_CALL_FAILED
                 : with_markers              ? check_lines(&c, connectivity)
                                             : check_watershed(&c, connectivity);
        if (result == CHECK_OK && with_markers)
            result = check_pink_lines(&c);
        p26_image *theirs = result == CHECK_OK ? original_result(&c, with_markers) : NULL;
        if (result == CHECK_OK)
            result = theirs != NULL
                         ? check_agreement(&c, theirs, with_markers, connectivity, counts)
                         : CHECK_CALL_FAILED;
        p26_image_free(theirs);
    }
    free_comparison(&c);
    return result;
}

/* Every case, image kind and image; the first failure, else CHECK_OK. */
static check_result check_all(int with_markers, agreement *counts)
{
    for (int c = 0; c < WATERSHED_CASES; c++)
        for (int kind = 0; kind < IMAGE_KINDS; kind++)
            for (int n = 0; n < IMAGES_PER_CASE; n++) {
                const check_result result =
                    check_once(case_ndim[c], case_connectivity[c], kind, with_markers, counts);
                if (result != CHECK_OK) {
                    printf("(%s, %dD, connectivity %d, kind %d, image %d) ",
                           with_markers ? "lines" : "watershed", case_ndim[c], case_connectivity[c],
                           kind, n);
                    return result;
                }
            }
    return CHECK_OK;
}

MU_TEST(topological_watershed_keeps_its_properties)
{
    agreement counts = {0};
    mu_assert_i64_eq(CHECK_OK, check_all(0, &counts));
    printf("\n  lwshedtopo: %d of %d images identical to Pink; Pink leaves W-destructible points "
           "on %d (information)\n",
           counts.identical, counts.images, counts.pink_destructible);
}

MU_TEST(watershed_lines_keep_their_properties)
{
    agreement counts = {0};
    mu_assert_i64_eq(CHECK_OK, check_all(1, &counts));
    printf("\n  lwshedtopobin: %d of %d images identical to Pink (information)\n", counts.identical,
           counts.images);
}

/*
 * The defect of Pink's Watershed(), on the frozen Pink: its result on the
 * 3 x 3 image below (connectivity 4) is the image itself, which keeps one
 * W-destructible point, the 255 at the top left (its only lower neighbour
 * is the 170 below it, a pass). pink26, which tests every point again after
 * Pink's pass, lowers it to 170 and leaves no W-destructible point.
 */
MU_TEST(pink_watershed_leaves_a_w_destructible_point)
{
    static const uint8_t square[9] = {255, 255, 170, 170, 0, 255, 0, 170, 0};
    static const uint8_t lowered[9] = {170, 255, 170, 170, 0, 255, 0, 170, 0};
    const p26_index shape[2] = {3, 3};
    p26_image *image = NULL, *theirs = NULL, *ours = NULL;
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &image));
    mu_assert_status(P26_OK, p26_image_alloc(2, shape, P26_U8, &theirs));
    memcpy(image->data, square, 9);
    struct xvimage *original = allocimage(NULL, 3, 3, 1, VFF_TYP_1_BYTE);
    mu_assert(original != NULL, "allocation failed");
    for (int i = 0; i < 9; i++)
        UCHARDATA(original)[i] = (uint8_t)(255 - square[i]);
    mu_assert(lwshedtopo_lwshedtopo(original, 4) == 1, "Pink's lwshedtopo failed");
    for (int i = 0; i < 9; i++)
        ((uint8_t *)theirs->data)[i] = (uint8_t)(255 - UCHARDATA(original)[i]);
    mu_assert(memcmp(theirs->data, square, 9) == 0, "Pink changes nothing");
    mu_assert_i64_eq(1, p26_count_w_destructible(theirs, 4));
    mu_assert_status(P26_OK, p26_topological_watershed(image, 4, &ours));
    mu_assert(memcmp(ours->data, lowered, 9) == 0, "pink26 lowers the 255 at the top left");
    mu_assert_i64_eq(0, p26_count_w_destructible(ours, 4));
    freeimage(original);
    p26_image_free(ours);
    p26_image_free(theirs);
    p26_image_free(image);
}

MU_TEST_SUITE(oracle_watershed_suite)
{
    MU_RUN_TEST(topological_watershed_keeps_its_properties);
    MU_RUN_TEST(watershed_lines_keep_their_properties);
    MU_RUN_TEST(pink_watershed_leaves_a_w_destructible_point);
}

int main(void)
{
    MU_RUN_SUITE(oracle_watershed_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

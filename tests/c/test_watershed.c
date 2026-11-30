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
 * Tests of the topological watershed (include/pink26/watershed.h).
 *
 * The definitions come from [Ber05] (see tests/include/p26_gray_topology.h):
 *   - a W-thinning G of F is an extension of F: G <= F and, at every level
 *     k, each component of {G < k} contains exactly one component of
 *     {F < k} ([Ber05] theorem 7), checked by p26_lower_sections_match();
 *   - a topological watershed is a W-thinning with no W-destructible point,
 *     counted by p26_count_w_destructible().
 * Both helpers are written from the definitions, independently of Pink.
 *
 * Pseudo-random images use the seed 26: uniform values smoothed by the mean
 * over the 3 x 3 (x 3) window, then quantised (16 levels, or 4 levels for
 * the plateaus of Review Focus 4); sizes 24 x 20 in 2D and 12 x 10 x 8 in 3D;
 * every accepted connectivity (4, 8; 6, 18, 26).
 */

#include <string.h>
#include <pink26/watershed.h>
#include "p26_gray_topology.h"
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"

enum { SEED = 26 };

enum { ROW_SIZE_2D = 24, COLUMN_SIZE_2D = 20, ROW_SIZE_3D = 12, COLUMN_SIZE_3D = 10, DEPTH_3D = 8 };

/* Random images per (dimension, connectivity) case. */
enum { RANDOM_IMAGES = 4 };

/* Quantisation of the random images: the main tests, and the plateaus (Review Focus 4). */
enum { RELIEF_LEVELS = 16, PLATEAU_LEVELS = 4 };

/* Random markers: about one point in MARKER_RARITY. */
enum { MARKER_RARITY = 40 };

#define NO_MARKER_MESSAGE "markers must contain at least one point"

/* Every accepted (dimension, connectivity) of the watershed. */
#define WATERSHED_CASES 5
static const int case_ndim[WATERSHED_CASES] = {2, 2, 3, 3, 3};
static const int case_connectivity[WATERSHED_CASES] = {4, 8, 6, 18, 26};

/* ------------------------------------------------------------------ */
/* Images                                                              */
/* ------------------------------------------------------------------ */

/* A zeroed U8 image of the test size of ndim, or NULL. */
static p26_image *image_of_dimension(int ndim)
{
    return ndim == 2 ? p26_test_image_2d(ROW_SIZE_2D, COLUMN_SIZE_2D)
                     : p26_test_image_3d(ROW_SIZE_3D, COLUMN_SIZE_3D, DEPTH_3D);
}

/* A zeroed U8 image of the shape of img, or NULL. */
static p26_image *blank_like(const p26_image *img)
{
    return img->ndim == 2 ? p26_test_image_2d(p26_rs(img), p26_cs(img))
                          : p26_test_image_3d(p26_rs(img), p26_cs(img), p26_ds(img));
}

/* A U8 image of the shape of img with every pixel at value, or NULL. */
static p26_image *constant_like(const p26_image *img, uint8_t value)
{
    p26_image *constant = blank_like(img);
    if (constant != NULL)
        memset(constant->data, value, (size_t)p26_test_pixel_count(constant));
    return constant;
}

/* A copy of img, or NULL. */
static p26_image *copy_of(const p26_image *img)
{
    p26_image *copy = blank_like(img);
    if (copy != NULL)
        memcpy(copy->data, img->data, (size_t)p26_test_pixel_count(img));
    return copy;
}

/* The mean of img over the 3 x 3 (x 3) window of the point (x, y, z), cut at the border. */
static uint8_t window_mean(const p26_image *img, p26_index x, p26_index y, p26_index z)
{
    const p26_index z_reach = img->ndim == 3 ? 1 : 0;
    int sum = 0, count = 0;
    for (p26_index dz = -z_reach; dz <= z_reach; dz++)
        for (p26_index dy = -1; dy <= 1; dy++)
            for (p26_index dx = -1; dx <= 1; dx++) {
                const p26_index nx = x + dx, ny = y + dy, nz = z + dz;
                if (nx < 0 || nx >= p26_rs(img) || ny < 0 || ny >= p26_cs(img) || nz < 0 ||
                    nz >= p26_ds(img))
                    continue;
                sum += p26_test_pixels(img)[p26_test_index(img, nx, ny, nz)];
                count++;
            }
    return (uint8_t)(sum / count);
}

/*
 * A random relief: uniform values, smoothed once (if smooth) by the window
 * mean, then quantised to levels values spread over [0, 255] (0 included);
 * NULL on failure.
 */
static p26_image *random_relief(int ndim, int levels, int smooth, uint32_t *state)
{
    p26_image *noise = image_of_dimension(ndim);
    p26_image *relief = image_of_dimension(ndim);
    if (noise == NULL || relief == NULL) {
        p26_image_free(noise);
        p26_image_free(relief);
        return NULL;
    }
    for (p26_index i = 0; i < p26_test_pixel_count(noise); i++)
        p26_test_pixels(noise)[i] = (uint8_t)(p26_test_random_next(state) >> 24);
    for (p26_index z = 0; z < p26_ds(noise); z++)
        for (p26_index y = 0; y < p26_cs(noise); y++)
            for (p26_index x = 0; x < p26_rs(noise); x++) {
                const p26_index i = p26_test_index(noise, x, y, z);
                const int value = smooth ? window_mean(noise, x, y, z) : p26_test_pixels(noise)[i];
                const int step = value * levels / 256;
                p26_test_pixels(relief)[i] = (uint8_t)(step * 255 / (levels - 1));
            }
    p26_image_free(noise);
    return relief;
}

/*
 * Random markers for img: about one point in MARKER_RARITY, at a random
 * nonzero value (any nonzero value is a marker), and at least the first and
 * the last point; NULL on failure.
 */
static p26_image *random_markers(const p26_image *img, uint32_t *state)
{
    p26_image *markers = blank_like(img);
    const p26_index n = markers != NULL ? p26_test_pixel_count(markers) : 0;
    for (p26_index i = 0; i < n; i++)
        if (p26_test_random_next(state) % MARKER_RARITY == 0)
            p26_test_pixels(markers)[i] = (uint8_t)(1 + p26_test_random_next(state) % 255);
    if (markers != NULL) {
        p26_test_pixels(markers)[0] = 1;
        p26_test_pixels(markers)[n - 1] = 200;
    }
    return markers;
}

/* 1 if a <= b at every point. */
static int is_below(const p26_image *a, const p26_image *b)
{
    for (p26_index i = 0; i < p26_test_pixel_count(a); i++)
        if (p26_test_pixels(a)[i] > p26_test_pixels(b)[i])
            return 0;
    return 1;
}

/* Number of pixels of img at value. */
static p26_index count_value(const p26_image *img, uint8_t value)
{
    p26_index count = 0;
    for (p26_index i = 0; i < p26_test_pixel_count(img); i++)
        count += p26_test_pixels(img)[i] == value;
    return count;
}

/* 1 if every pixel of img is 0 or 255. */
static int is_zero_255(const p26_image *img)
{
    return count_value(img, 0) + count_value(img, 255) == p26_test_pixel_count(img);
}

/* ------------------------------------------------------------------ */
/* The operators                                                       */
/* ------------------------------------------------------------------ */

/* The topological watershed of image, NULL on error. */
static p26_image *watershed_of(const p26_image *image, int connectivity)
{
    p26_image *out = NULL;
    (void)p26_topological_watershed(image, connectivity, &out);
    return out;
}

/* The watershed lines of image for markers, NULL on error. */
static p26_image *lines_of(const p26_image *image, const p26_image *markers, int connectivity)
{
    p26_image *out = NULL;
    (void)p26_watershed_lines(image, markers, connectivity, &out);
    return out;
}

/* ------------------------------------------------------------------ */
/* Checks                                                              */
/* ------------------------------------------------------------------ */

typedef enum {
    CHECK_OK = 0,
    CHECK_CALL_FAILED,
    CHECK_INPUT_MODIFIED,
    CHECK_NOT_BELOW_INPUT,
    CHECK_NOT_A_W_THINNING,
    CHECK_W_DESTRUCTIBLE_LEFT,
    CHECK_NOT_IDEMPOTENT,
    CHECK_NOT_ZERO_ONE,
    CHECK_LINE_ON_MARKER,
    CHECK_REGIONS_DO_NOT_MATCH
} check_result;

/* The result is at most the input and a W-thinning of it ([Ber05] theorem 7). */
static check_result check_w_thinning(const p26_image *image, int connectivity)
{
    p26_image *before = copy_of(image);
    p26_image *out = watershed_of(image, connectivity);
    check_result result = out == NULL || before == NULL         ? CHECK_CALL_FAILED
                          : !p26_test_same_bytes(image, before) ? CHECK_INPUT_MODIFIED
                          : !is_below(out, image)               ? CHECK_NOT_BELOW_INPUT
                          : !p26_lower_sections_match(image, out, connectivity)
                              ? CHECK_NOT_A_W_THINNING
                              : CHECK_OK;
    p26_image_free(out);
    p26_image_free(before);
    return result;
}

/* The result has no W-destructible point. */
static check_result check_no_w_destructible(const p26_image *image, int connectivity)
{
    p26_image *out = watershed_of(image, connectivity);
    check_result result = out == NULL ? CHECK_CALL_FAILED
                          : p26_count_w_destructible(out, connectivity) != 0
                              ? CHECK_W_DESTRUCTIBLE_LEFT
                              : CHECK_OK;
    p26_image_free(out);
    return result;
}

/* The watershed of the watershed is the watershed. */
static check_result check_idempotent(const p26_image *image, int connectivity)
{
    p26_image *once = watershed_of(image, connectivity);
    p26_image *twice = once != NULL ? watershed_of(once, connectivity) : NULL;
    check_result result = twice == NULL                       ? CHECK_CALL_FAILED
                          : !p26_test_same_bytes(once, twice) ? CHECK_NOT_IDEMPOTENT
                                                              : CHECK_OK;
    p26_image_free(twice);
    p26_image_free(once);
    return result;
}

/*
 * The marker regions of image (see pink26/watershed.h): Pink imposes each
 * marker point at level 0, so a marker region is a component (in
 * connectivity) of {image = 0} union markers that contains a marker point.
 * NULL on failure.
 */
static p26_image *marker_regions(const p26_image *image, const p26_image *markers, int connectivity)
{
    p26_image *zeros_or_markers = blank_like(image);
    if (zeros_or_markers == NULL)
        return NULL;
    for (p26_index i = 0; i < p26_test_pixel_count(image); i++)
        p26_test_pixels(zeros_or_markers)[i] =
            p26_test_pixels(image)[i] == 0 || p26_test_pixels(markers)[i] != 0;
    p26_image *regions = p26_geodesic_reconstruction(zeros_or_markers, markers, connectivity);
    p26_image_free(zeros_or_markers);
    return regions;
}

/*
 * The lines are 0/1, no line point lies on a marker, and the complement of
 * the lines is an extension of the marker regions: each of its components
 * (in connectivity) contains exactly one marker region, and each marker
 * region lies in one of them. Checked with p26_lower_sections_match() on
 * two images at 0 on the sets and 255 elsewhere.
 */
static check_result check_lines_properties(const p26_image *image, const p26_image *markers,
                                           int connectivity, const p26_image *lines)
{
    if (!p26_test_is_zero_one(lines))
        return CHECK_NOT_ZERO_ONE;
    for (p26_index i = 0; i < p26_test_pixel_count(lines); i++)
        if (p26_test_pixels(markers)[i] != 0 && p26_test_pixels(lines)[i] != 0)
            return CHECK_LINE_ON_MARKER;
    p26_image *regions = marker_regions(image, markers, connectivity);
    p26_image *in_regions = regions != NULL ? blank_like(lines) : NULL;
    p26_image *off_lines = in_regions != NULL ? blank_like(lines) : NULL;
    check_result result = off_lines != NULL ? CHECK_OK : CHECK_CALL_FAILED;
    for (p26_index i = 0; result == CHECK_OK && i < p26_test_pixel_count(lines); i++) {
        p26_test_pixels(in_regions)[i] = p26_test_pixels(regions)[i] ? 0 : 255;
        p26_test_pixels(off_lines)[i] = p26_test_pixels(lines)[i] ? 255 : 0;
    }
    if (result == CHECK_OK && !p26_lower_sections_match(in_regions, off_lines, connectivity))
        result = CHECK_REGIONS_DO_NOT_MATCH;
    p26_image_free(off_lines);
    p26_image_free(in_regions);
    p26_image_free(regions);
    return result;
}

/* The lines of image for random markers keep their properties. */
static check_result check_lines(const p26_image *image, int connectivity, uint32_t *state)
{
    p26_image *markers = random_markers(image, state);
    p26_image *before = markers != NULL ? copy_of(markers) : NULL;
    p26_image *lines = before != NULL ? lines_of(image, markers, connectivity) : NULL;
    check_result result = lines == NULL ? CHECK_CALL_FAILED
                          : !p26_test_same_bytes(markers, before)
                              ? CHECK_INPUT_MODIFIED
                              : check_lines_properties(image, markers, connectivity, lines);
    p26_image_free(lines);
    p26_image_free(before);
    p26_image_free(markers);
    return result;
}

/* A check on one image; state feeds the random markers. */
typedef enum { W_THINNING, NO_W_DESTRUCTIBLE, IDEMPOTENT, LINES } check_kind;

static const char *const check_names[4] = {"W-thinning", "no W-destructible point", "idempotence",
                                           "lines"};

static check_result run_check(check_kind kind, const p26_image *image, int connectivity,
                              uint32_t *state)
{
    switch (kind) {
    case W_THINNING:
        return check_w_thinning(image, connectivity);
    case NO_W_DESTRUCTIBLE:
        return check_no_w_destructible(image, connectivity);
    case IDEMPOTENT:
        return check_idempotent(image, connectivity);
    default:
        return check_lines(image, connectivity, state);
    }
}

/*
 * Runs the check on RANDOM_IMAGES random reliefs of levels levels (smoothed
 * or not), for every case; the first failure, else CHECK_OK.
 */
static check_result check_every_case(check_kind kind, int levels, int smooth)
{
    uint32_t state = SEED;
    for (int c = 0; c < WATERSHED_CASES; c++)
        for (int n = 0; n < RANDOM_IMAGES; n++) {
            p26_image *image = random_relief(case_ndim[c], levels, smooth, &state);
            const check_result result = image != NULL
                                            ? run_check(kind, image, case_connectivity[c], &state)
                                            : CHECK_CALL_FAILED;
            p26_image_free(image);
            if (result != CHECK_OK) {
                printf("(%s, %dD, connectivity %d, %d levels, smooth %d, image %d) ",
                       check_names[kind], case_ndim[c], case_connectivity[c], levels, smooth, n);
                return result;
            }
        }
    return CHECK_OK;
}

/* ------------------------------------------------------------------ */
/* The test helpers themselves                                         */
/* ------------------------------------------------------------------ */

/* A 2D U8 image of one row with the given values, or NULL. */
static p26_image *row_image(const uint8_t *values, p26_index count)
{
    p26_image *img = p26_test_image_2d(count, 1);
    if (img != NULL)
        memcpy(img->data, values, (size_t)count);
    return img;
}

/*
 * W-destructible points ([Ber05] definition 9): in [0 50 0] the 50 is
 * separating; in [0 50 80] both 50 and 80 are W-destructible. In
 * [[0 50] [50 0]] the two zeros are one 8-component but two 4-components.
 * In a 2 x 2 x 2 cube at 50 with zeros at two opposite corners, each other
 * point is next to one zero for 6 (face neighbour), next to two zeros in two
 * 18-components for 18 (separating), and next to one 26-component for 26.
 *
 * Extensions ([Ber05] definition 12): lowering 50 to 0 in [0 50 80], or 80
 * to 50, is a W-thinning; filling [0 50 0] with 0 merges two components. In
 * a = [0 90 0 90 50], b = [0 0 0 90 0], {a < 1} and {b < 1} have two
 * components each, but one component of {b < 1} holds both of {a < 1} and
 * the other none: b is not an extension of a (equal counts are not enough).
 */
MU_TEST(watershed_helpers_self_test)
{
    static const uint8_t pass[3] = {0, 50, 0}, slope[3] = {0, 50, 80};
    static const uint8_t flat[3] = {0, 0, 0}, low_slope[3] = {0, 0, 80}, cut_slope[3] = {0, 50, 50};
    static const uint8_t a_values[5] = {0, 90, 0, 90, 50}, b_values[5] = {0, 0, 0, 90, 0};
    p26_image *pass_img = row_image(pass, 3), *slope_img = row_image(slope, 3);
    p26_image *flat_img = row_image(flat, 3), *low_img = row_image(low_slope, 3);
    p26_image *cut_img = row_image(cut_slope, 3);
    p26_image *a = row_image(a_values, 5), *b = row_image(b_values, 5);
    p26_image *diagonal = p26_test_image_2d(2, 2), *cube = p26_test_image_3d(2, 2, 2);
    mu_assert(pass_img && slope_img && flat_img && low_img && cut_img && a && b && diagonal && cube,
              "allocation failed");
    for (int connectivity = 4; connectivity <= 8; connectivity += 4) {
        mu_assert_i64_eq(0, p26_count_w_destructible(pass_img, connectivity));
        mu_assert_i64_eq(2, p26_count_w_destructible(slope_img, connectivity));
        mu_assert(p26_lower_sections_match(slope_img, low_img, connectivity), "50 lowered to 0");
        mu_assert(p26_lower_sections_match(slope_img, cut_img, connectivity), "80 lowered to 50");
        mu_assert(p26_lower_sections_match(slope_img, slope_img, connectivity), "same image");
        mu_assert(!p26_lower_sections_match(pass_img, flat_img, connectivity), "merges minima");
        mu_assert(!p26_lower_sections_match(low_img, slope_img, connectivity), "raises a point");
        mu_assert(!p26_lower_sections_match(a, b, connectivity), "equal counts, no extension");
    }
    memset(diagonal->data, 50, 4);
    p26_test_pixels(diagonal)[0] = p26_test_pixels(diagonal)[3] = 0;
    mu_assert_i64_eq(0, p26_count_w_destructible(diagonal, 4));
    mu_assert_i64_eq(2, p26_count_w_destructible(diagonal, 8));
    memset(cube->data, 50, 8);
    p26_test_pixels(cube)[p26_test_index(cube, 0, 0, 0)] = 0;
    p26_test_pixels(cube)[p26_test_index(cube, 1, 1, 1)] = 0;
    mu_assert_i64_eq(6, p26_count_w_destructible(cube, 6));
    mu_assert_i64_eq(0, p26_count_w_destructible(cube, 18));
    mu_assert_i64_eq(6, p26_count_w_destructible(cube, 26));
    mu_assert_i64_eq(-1, p26_count_w_destructible(cube, 4));
    mu_assert(!p26_lower_sections_match(cube, cube, 8), "8 is not a 3D connectivity");
    p26_image_free(cube);
    p26_image_free(diagonal);
    p26_image_free(b);
    p26_image_free(a);
    p26_image_free(cut_img);
    p26_image_free(low_img);
    p26_image_free(flat_img);
    p26_image_free(slope_img);
    p26_image_free(pass_img);
}

/* ------------------------------------------------------------------ */
/* Tests on random images                                              */
/* ------------------------------------------------------------------ */

MU_TEST(topological_watershed_is_a_w_thinning)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(W_THINNING, RELIEF_LEVELS, 1));
}

/*
 * A topological watershed has no W-destructible point ([Ber05] definition
 * 10: a W-thinning G of F is a watershed of F if no W-thinning of G other
 * than G exists, that is, if G has no W-destructible point; [CNB05]
 * definition 5 says it in these words).
 */
MU_TEST(topological_watershed_has_no_w_destructible_point)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(NO_W_DESTRUCTIBLE, RELIEF_LEVELS, 1));
}

/*
 * The smallest inputs on which Pink's Watershed() left a W-destructible
 * point (found among random images up to 6 x 6 on 4 levels). Pink queued at
 * first only the points next to a minimum, then the neighbours of the points
 * it lowered; after Pink's pass, pink26 tests every point once more, as
 * [CNB05] (procedure TopologicalWatershed, line 02) tests every point (see
 * pink26/watershed.h):
 *   - connectivity 4: in
 *         255 255 170
 *         170   0 255
 *           0 170   0
 *     the 255 at the top left has a single lower neighbour, the 170 below
 *     it (a pass): it is lowered to 170. Pink returned the image unchanged;
 *   - connectivity 8: in
 *           0   0  85   0   0
 *         255 255  85 170 255
 *          85 255 170 170  85
 *     Pink left the 170 of the third row and third column W-destructible.
 */
MU_TEST(topological_watershed_lowers_points_far_from_minima)
{
    static const uint8_t square[9] = {255, 255, 170, 170, 0, 255, 0, 170, 0};
    static const uint8_t lowered[9] = {170, 255, 170, 170, 0, 255, 0, 170, 0};
    static const uint8_t strip[15] = {0,   0,   85, 0,   0,   255, 255, 85,
                                      170, 255, 85, 255, 170, 170, 85};
    p26_image *f4 = p26_test_image_2d(3, 3), *f8 = p26_test_image_2d(5, 3);
    mu_assert(f4 != NULL && f8 != NULL, "allocation failed");
    memcpy(f4->data, square, 9);
    memcpy(f8->data, strip, 15);
    p26_image *w4 = watershed_of(f4, 4), *w8 = watershed_of(f8, 8);
    mu_assert(w4 != NULL && w8 != NULL, "the watershed failed");
    mu_assert_i64_eq(0, p26_count_w_destructible(w4, 4));
    mu_assert(memcmp(w4->data, lowered, 9) == 0, "only the 255 at the top left is lowered");
    mu_assert(p26_lower_sections_match(f4, w4, 4), "a W-thinning");
    mu_assert_i64_eq(0, p26_count_w_destructible(w8, 8));
    mu_assert(p26_lower_sections_match(f8, w8, 8), "a W-thinning");
    p26_image_free(w8);
    p26_image_free(w4);
    p26_image_free(f8);
    p26_image_free(f4);
}

MU_TEST(topological_watershed_is_idempotent)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(IDEMPOTENT, RELIEF_LEVELS, 1));
}

MU_TEST(watershed_lines_separate_the_markers)
{
    mu_assert_i64_eq(CHECK_OK, check_every_case(LINES, RELIEF_LEVELS, 1));
}

/* Review Focus 4: 4 levels, smoothed (large plateaus) or not (many small ones). */
MU_TEST(watershed_properties_on_plateaus)
{
    for (int smooth = 0; smooth <= 1; smooth++)
        for (int kind = W_THINNING; kind <= LINES; kind++)
            mu_assert_i64_eq(CHECK_OK, check_every_case((check_kind)kind, PLATEAU_LEVELS, smooth));
}

/* ------------------------------------------------------------------ */
/* Tests on chosen images                                              */
/* ------------------------------------------------------------------ */

/* img with the box [x0, x1] x [y0, y1] x [z0, z1] at value (the other pixels unchanged). */
static void set_box(p26_image *img, p26_index x0, p26_index x1, p26_index y0, p26_index y1,
                    p26_index z0, p26_index z1, uint8_t value)
{
    for (p26_index z = z0; z <= z1; z++)
        for (p26_index y = y0; y <= y1; y++)
            for (p26_index x = x0; x <= x1; x++)
                p26_test_pixels(img)[p26_test_index(img, x, y, z)] = value;
}

/* 1 if p and q are linked in {img <= level} (for connectivity); -1 on error. */
static int linked_at_most(const p26_image *img, p26_index p, p26_index q, int level,
                          int connectivity)
{
    p26_image *mask = blank_like(img), *seed = blank_like(img);
    p26_image *reached = NULL;
    if (mask != NULL && seed != NULL) {
        for (p26_index i = 0; i < p26_test_pixel_count(img); i++)
            p26_test_pixels(mask)[i] = p26_test_pixels(img)[i] <= level;
        p26_test_pixels(seed)[p] = 1;
        reached = p26_geodesic_reconstruction(mask, seed, connectivity);
    }
    const int linked = reached != NULL ? p26_test_pixels(reached)[q] : -1;
    p26_image_free(reached);
    p26_image_free(seed);
    p26_image_free(mask);
    return linked;
}

/*
 * Two basins at 10 (x in [1, 3] and [7, 9]) in a relief at 200, joined by a
 * pass at 100 (x in [4, 6], on the middle row, and the middle plane in 3D),
 * in an 11 x 7 (x 5) image. The watershed keeps both minima at 10 and the
 * level of the pass between them: their centres are linked at level 100,
 * not below ([Ber05] theorem 18: a W-thinning keeps the connection values
 * between minima).
 */
MU_TEST(two_basins_keep_their_pass_value)
{
    for (int c = 0; c < WATERSHED_CASES; c++) {
        const int ndim = case_ndim[c], connectivity = case_connectivity[c];
        p26_image *image = ndim == 2 ? p26_test_image_2d(11, 7) : p26_test_image_3d(11, 7, 5);
        mu_assert(image != NULL, "allocation failed");
        const p26_index z_low = ndim == 3 ? 1 : 0, z_high = ndim == 3 ? 3 : 0;
        const p26_index z_mid = ndim == 3 ? 2 : 0;
        memset(image->data, 200, (size_t)p26_test_pixel_count(image));
        set_box(image, 1, 3, 1, 5, z_low, z_high, 10);
        set_box(image, 7, 9, 1, 5, z_low, z_high, 10);
        set_box(image, 4, 6, 3, 3, z_mid, z_mid, 100);
        p26_image *out = watershed_of(image, connectivity);
        mu_assert(out != NULL, "the watershed failed");
        const p26_index left = p26_test_index(out, 2, 3, z_mid);
        const p26_index right = p26_test_index(out, 8, 3, z_mid);
        mu_assert(is_below(out, image), "the watershed only lowers points");
        mu_assert_i64_eq(10, p26_test_pixels(out)[left]);
        mu_assert_i64_eq(10, p26_test_pixels(out)[right]);
        mu_assert_i64_eq(1, linked_at_most(out, left, right, 100, connectivity));
        mu_assert_i64_eq(0, linked_at_most(out, left, right, 99, connectivity));
        mu_assert(p26_lower_sections_match(image, out, connectivity), "a W-thinning");
        mu_assert_i64_eq(0, p26_count_w_destructible(out, connectivity));
        p26_image_free(out);
        p26_image_free(image);
    }
}

/*
 * Vigilance point 2: no frame. Two minima at 5 on the left and right sides
 * of the image (x = 0 and x = rs - 1) in a plateau at 100 stay two minima:
 * an outside at level 0 would have merged them. With a marker in each, the
 * lines separate them.
 */
MU_TEST(watershed_minimum_touching_border)
{
    for (int c = 0; c < WATERSHED_CASES; c++) {
        const int ndim = case_ndim[c], connectivity = case_connectivity[c];
        p26_image *image = ndim == 2 ? p26_test_image_2d(12, 8) : p26_test_image_3d(9, 6, 5);
        mu_assert(image != NULL, "allocation failed");
        const p26_index rs = p26_rs(image), cs = p26_cs(image), ds = p26_ds(image);
        memset(image->data, 100, (size_t)p26_test_pixel_count(image));
        set_box(image, 0, 0, 0, cs - 1, 0, ds - 1, 5);
        set_box(image, rs - 1, rs - 1, 0, cs - 1, 0, ds - 1, 5);
        const p26_index left = p26_test_index(image, 0, cs / 2, ds / 2);
        const p26_index right = p26_test_index(image, rs - 1, cs / 2, ds / 2);
        p26_image *out = watershed_of(image, connectivity);
        mu_assert(out != NULL, "the watershed failed");
        mu_assert_i64_eq(5, p26_test_pixels(out)[left]);
        mu_assert_i64_eq(5, p26_test_pixels(out)[right]);
        mu_assert_i64_eq(0, linked_at_most(out, left, right, 99, connectivity));
        mu_assert_i64_eq(1, linked_at_most(out, left, right, 100, connectivity));
        mu_assert_i64_eq(0, p26_count_w_destructible(out, connectivity));

        p26_image *markers = blank_like(image);
        mu_assert(markers != NULL, "allocation failed");
        p26_test_pixels(markers)[left] = p26_test_pixels(markers)[right] = 1;
        p26_image *lines = lines_of(image, markers, connectivity);
        mu_assert(lines != NULL, "the lines failed");
        mu_assert_i64_eq(CHECK_OK, check_lines_properties(image, markers, connectivity, lines));
        mu_assert(count_value(lines, 1) > 0, "a line separates the two minima");
        p26_image_free(lines);
        p26_image_free(markers);
        p26_image_free(out);
        p26_image_free(image);
    }
}

/*
 * Review Focus 1: constant images (all 0, all 255) and 0/255 images give a
 * defined result; a constant image has no W-destructible point, so its
 * watershed is the image itself. A constant image makes a component tree
 * of a single node, on which Pink overflowed its heap (fixed by pink26, see
 * pink26/watershed.h). Lines: on all 0, the markers, imposed at 0, join the
 * plateau into one region, hence no line; on all 255, two markers give two
 * regions and a line.
 */
MU_TEST(constant_images)
{
    uint32_t state = SEED;
    for (int c = 0; c < WATERSHED_CASES; c++) {
        const int ndim = case_ndim[c], connectivity = case_connectivity[c];
        p26_image *shape = ndim == 2 ? p26_test_image_2d(7, 6) : p26_test_image_3d(5, 4, 6);
        mu_assert(shape != NULL, "allocation failed");
        p26_image *zeros = constant_like(shape, 0), *full = constant_like(shape, 255);
        p26_image *binary = constant_like(shape, 0), *markers = constant_like(shape, 0);
        mu_assert(zeros && full && binary && markers, "allocation failed");
        p26_test_fill_random(binary, &state, 50);
        for (p26_index i = 0; i < p26_test_pixel_count(binary); i++)
            p26_test_pixels(binary)[i] = p26_test_pixels(binary)[i] ? 255 : 0;
        p26_test_pixels(markers)[0] = 1;
        p26_test_pixels(markers)[p26_test_pixel_count(markers) - 1] = 1;

        p26_image *out = watershed_of(zeros, connectivity);
        mu_assert(out != NULL && p26_test_same_bytes(out, zeros), "all 0 stays all 0");
        p26_image_free(out);
        out = watershed_of(full, connectivity);
        mu_assert(out != NULL && p26_test_same_bytes(out, full), "all 255 stays all 255");
        p26_image_free(out);
        mu_assert_i64_eq(CHECK_OK, check_w_thinning(binary, connectivity));
        mu_assert_i64_eq(CHECK_OK, check_no_w_destructible(binary, connectivity));
        out = watershed_of(binary, connectivity);
        mu_assert(out != NULL && is_zero_255(out), "a 0/255 image gives a 0/255 result");
        p26_image_free(out);

        const p26_image *inputs[3] = {zeros, full, binary};
        for (int k = 0; k < 3; k++) {
            p26_image *lines = lines_of(inputs[k], markers, connectivity);
            mu_assert(lines != NULL, "the lines failed");
            mu_assert_i64_eq(CHECK_OK,
                             check_lines_properties(inputs[k], markers, connectivity, lines));
            if (k == 0)
                mu_assert_i64_eq(0, count_value(lines, 1));
            if (k == 1)
                mu_assert(count_value(lines, 1) > 0, "two markers on all 255: a line");
            p26_image_free(lines);
        }
        p26_image_free(markers);
        p26_image_free(binary);
        p26_image_free(full);
        p26_image_free(zeros);
        p26_image_free(shape);
    }
}

/* 1 if p26_watershed_lines fails with expected (and the message, if not NULL), *out NULL. */
static int lines_fail_with(p26_status expected, const char *message, const p26_image *image,
                           const p26_image *markers, int connectivity)
{
    p26_image *out = NULL;
    const p26_status status = p26_watershed_lines(image, markers, connectivity, &out);
    if (out != NULL) {
        p26_image_free(out);
        return 0;
    }
    if (status != expected || (message != NULL && strcmp(message, p26_last_error()) != 0))
        printf("(connectivity %d: %s, \"%s\") ", connectivity, p26_status_name(status),
               p26_last_error());
    return status == expected && (message == NULL || strcmp(message, p26_last_error()) == 0);
}

/*
 * Review Focus 3: no marker is refused (Pink would read out of its tree);
 * a single marker region, or markers that cover the image (a tree of a
 * single node, on which Pink overflowed its heap), give no line; any
 * nonzero value is a marker; markers of another shape or type are refused.
 * Markers are imposed at level 0, so markers linked through points at 0
 * form one region: two markers on all 0 give no line, on all 1 a line.
 */
MU_TEST(watershed_lines_marker_cases)
{
    uint32_t state = SEED;
    for (int c = 0; c < WATERSHED_CASES; c++) {
        const int ndim = case_ndim[c], connectivity = case_connectivity[c];
        p26_image *image = random_relief(ndim, RELIEF_LEVELS, 1, &state);
        mu_assert(image != NULL, "allocation failed");
        p26_image *markers = blank_like(image);
        mu_assert(markers != NULL, "allocation failed");
        const p26_index n = p26_test_pixel_count(image);

        mu_assert(
            lines_fail_with(P26_E_INVALID_ARG, NO_MARKER_MESSAGE, image, markers, connectivity),
            "no marker");

        p26_test_pixels(markers)[n / 2] = 1; /* one point */
        p26_image *lines = lines_of(image, markers, connectivity);
        mu_assert(lines != NULL && count_value(lines, 0) == n, "a single marker: no line");
        p26_image_free(lines);

        set_box(markers, 0, 2, 0, 2, 0, ndim == 3 ? 2 : 0, 1); /* one region of several points */
        p26_test_pixels(markers)[n / 2] = 0;
        lines = lines_of(image, markers, connectivity);
        mu_assert(lines != NULL && count_value(lines, 0) == n, "a single marker region: no line");
        p26_image_free(lines);

        memset(markers->data, 3, (size_t)n); /* everywhere */
        lines = lines_of(image, markers, connectivity);
        mu_assert(lines != NULL && count_value(lines, 0) == n, "markers everywhere: no line");
        p26_image_free(lines);

        /* any nonzero value is a marker */
        p26_image *ones = random_markers(image, &state);
        p26_image *values = copy_of(ones);
        mu_assert(ones != NULL && values != NULL, "allocation failed");
        for (p26_index i = 0; i < n; i++)
            p26_test_pixels(ones)[i] = p26_test_pixels(ones)[i] != 0;
        p26_image *from_ones = lines_of(image, ones, connectivity);
        p26_image *from_values = lines_of(image, values, connectivity);
        mu_assert(from_ones != NULL && from_values != NULL, "the lines failed");
        mu_assert(p26_test_same_bytes(from_ones, from_values), "the marker value does not matter");
        p26_image_free(from_values);
        p26_image_free(from_ones);
        p26_image_free(values);
        p26_image_free(ones);

        /* imposed at 0: two markers on all 0 give one region, on all 1 two */
        memset(markers->data, 0, (size_t)n);
        p26_test_pixels(markers)[0] = p26_test_pixels(markers)[n - 1] = 1;
        for (int level = 0; level <= 1; level++) {
            memset(image->data, level, (size_t)n);
            lines = lines_of(image, markers, connectivity);
            mu_assert(lines != NULL, "the lines failed");
            mu_assert_i64_eq(level == 0 ? 0 : 1, count_value(lines, 1) > 0);
            mu_assert_i64_eq(CHECK_OK, check_lines_properties(image, markers, connectivity, lines));
            p26_image_free(lines);
        }

        /* shape and type */
        p26_image *other_shape =
            ndim == 2 ? p26_test_image_2d(p26_rs(image) + 1, p26_cs(image))
                      : p26_test_image_3d(p26_rs(image), p26_cs(image), p26_ds(image) + 1);
        p26_image *other_dimension = ndim == 2 ? p26_test_image_3d(p26_rs(image), p26_cs(image), 2)
                                               : p26_test_image_2d(p26_rs(image), p26_cs(image));
        p26_image *other_type =
            p26_test_image(ndim, ndim == 2 ? p26_cs(image) : p26_ds(image),
                           ndim == 2 ? p26_rs(image) : p26_cs(image), p26_rs(image), P26_I32);
        mu_assert(other_shape && other_dimension && other_type, "allocation failed");
        memset(other_shape->data, 1, (size_t)p26_test_pixel_count(other_shape));
        memset(other_dimension->data, 1, (size_t)p26_test_pixel_count(other_dimension));
        memset(other_type->data, 1, (size_t)p26_test_pixel_count(other_type) * 4);
        mu_assert(lines_fail_with(P26_E_INVALID_ARG, NULL, image, other_shape, connectivity),
                  "markers of another shape");
        mu_assert(lines_fail_with(P26_E_INVALID_ARG, NULL, image, other_dimension, connectivity),
                  "markers of another dimension");
        mu_assert(lines_fail_with(P26_E_TYPE, NULL, image, other_type, connectivity),
                  "markers of another type");
        mu_assert(lines_fail_with(P26_E_INVALID_ARG, "markers is NULL", image, NULL, connectivity),
                  "markers must not be NULL");
        p26_image_free(other_type);
        p26_image_free(other_dimension);
        p26_image_free(other_shape);
        p26_image_free(markers);
        p26_image_free(image);
    }
}

/* ------------------------------------------------------------------ */
/* Arguments                                                           */
/* ------------------------------------------------------------------ */

/* 1 if p26_topological_watershed fails with expected and leaves *out NULL. */
static int watershed_fails_with(p26_status expected, const p26_image *image, int connectivity)
{
    p26_image *out = NULL;
    const p26_status status = p26_topological_watershed(image, connectivity, &out);
    if (out != NULL) {
        p26_image_free(out);
        return 0;
    }
    if (status != expected)
        printf("(connectivity %d: %s, \"%s\") ", connectivity, p26_status_name(status),
               p26_last_error());
    return status == expected;
}

/*
 * Pink counts the points in int32_t: an image of more than INT32_MAX points
 * is refused before Pink (Review Focus 5). The descriptors wrap a single
 * byte, so any read of the pixels would be caught by ASan.
 */
#define OVERFLOW_MESSAGE "Pink's watershed handles at most 2147483647 points"

/*
 * Ruling R12: more than 2^25 points (but at most INT32_MAX) are refused
 * before Pink with P26_E_UNSUPPORTED: Pink sizes its LCA tables in int32_t.
 */
#define CAP_MESSAGE                                                                                \
    "pink26's watershed handles at most 33554432 points (int32_t sizes of Pink's "                 \
    "lowest-common-ancestor tables)"

MU_TEST(rejects_bad_arguments)
{
    p26_image *plane = p26_test_image_2d(6, 5), *volume = p26_test_image_3d(6, 5, 4);
    p26_image *floats = p26_test_image(2, 5, 6, 0, P26_F32);
    p26_image *plane_markers = constant_like(plane, 1), *volume_markers = constant_like(volume, 1);
    mu_assert(plane && volume && floats && plane_markers && volume_markers, "allocation failed");

    static const int invalid_2d[6] = {0, 5, 6, 18, 26, -4};
    static const int invalid_3d[6] = {0, 4, 8, 27, 10, -6};
    for (int k = 0; k < 6; k++) {
        mu_assert(watershed_fails_with(P26_E_INVALID_ARG, plane, invalid_2d[k]), "2D connectivity");
        mu_assert(watershed_fails_with(P26_E_INVALID_ARG, volume, invalid_3d[k]),
                  "3D connectivity");
        mu_assert(lines_fail_with(P26_E_INVALID_ARG, NULL, plane, plane_markers, invalid_2d[k]),
                  "2D connectivity");
        mu_assert(lines_fail_with(P26_E_INVALID_ARG, NULL, volume, volume_markers, invalid_3d[k]),
                  "3D connectivity");
    }
    mu_assert(watershed_fails_with(P26_E_TYPE, floats, 4), "image must be U8");
    mu_assert(lines_fail_with(P26_E_TYPE, NULL, floats, plane_markers, 4), "image must be U8");
    mu_assert(watershed_fails_with(P26_E_INVALID_ARG, NULL, 4), "image must not be NULL");
    mu_assert(lines_fail_with(P26_E_INVALID_ARG, NULL, NULL, plane_markers, 4), "image NULL");
    mu_assert_status(P26_E_INVALID_ARG, p26_topological_watershed(plane, 4, NULL));
    mu_assert_status(P26_E_INVALID_ARG, p26_watershed_lines(plane, plane_markers, 4, NULL));

    static uint8_t one_byte;
    const p26_index shape_2d[2] = {65536, 65536}, shape_3d[3] = {1, 65536, 65536};
    const p26_index just_over_2d[2] = {32768, 65536}; /* 2^31 = INT32_MAX + 1 points */
    p26_image *huge_2d = NULL, *huge_3d = NULL, *over_2d = NULL;
    mu_assert_status(P26_OK, p26_image_wrap(2, shape_2d, P26_U8, &one_byte, &huge_2d));
    mu_assert_status(P26_OK, p26_image_wrap(3, shape_3d, P26_U8, &one_byte, &huge_3d));
    mu_assert_status(P26_OK, p26_image_wrap(2, just_over_2d, P26_U8, &one_byte, &over_2d));
    const p26_image *huge[3] = {huge_2d, huge_3d, over_2d};
    for (int k = 0; k < 3; k++) {
        const int connectivity = huge[k]->ndim == 2 ? 8 : 26;
        mu_assert(watershed_fails_with(P26_E_OVERFLOW, huge[k], connectivity), "too many points");
        mu_assert_string_eq(OVERFLOW_MESSAGE, p26_last_error());
        mu_assert(lines_fail_with(P26_E_OVERFLOW, OVERFLOW_MESSAGE, huge[k], huge[k], connectivity),
                  "too many points");
    }
    p26_image_free(over_2d);
    p26_image_free(huge_3d);
    p26_image_free(huge_2d);

    /* 2^25 + 1 points (2D and 3D), and the largest image below INT32_MAX + 1 */
    const p26_index above_cap_2d[2] = {1, ((p26_index)1 << 25) + 1};
    const p26_index above_cap_3d[3] = {2, 4096, 4097};
    const p26_index below_int32[2] = {32767, 65536};
    p26_image *capped[3] = {NULL, NULL, NULL};
    mu_assert_status(P26_OK, p26_image_wrap(2, above_cap_2d, P26_U8, &one_byte, &capped[0]));
    mu_assert_status(P26_OK, p26_image_wrap(3, above_cap_3d, P26_U8, &one_byte, &capped[1]));
    mu_assert_status(P26_OK, p26_image_wrap(2, below_int32, P26_U8, &one_byte, &capped[2]));
    for (int k = 0; k < 3; k++) {
        const int connectivity = capped[k]->ndim == 2 ? 4 : 6;
        mu_assert(watershed_fails_with(P26_E_UNSUPPORTED, capped[k], connectivity), "over 2^25");
        mu_assert_string_eq(CAP_MESSAGE, p26_last_error());
        mu_assert(
            lines_fail_with(P26_E_UNSUPPORTED, CAP_MESSAGE, capped[k], capped[k], connectivity),
            "over 2^25");
        p26_image_free(capped[k]);
    }
    p26_image_free(volume_markers);
    p26_image_free(plane_markers);
    p26_image_free(floats);
    p26_image_free(volume);
    p26_image_free(plane);
}

MU_TEST_SUITE(watershed_suite)
{
    MU_RUN_TEST(watershed_helpers_self_test);
    MU_RUN_TEST(topological_watershed_is_a_w_thinning);
    MU_RUN_TEST(topological_watershed_has_no_w_destructible_point);
    MU_RUN_TEST(topological_watershed_lowers_points_far_from_minima);
    MU_RUN_TEST(topological_watershed_is_idempotent);
    MU_RUN_TEST(two_basins_keep_their_pass_value);
    MU_RUN_TEST(watershed_lines_separate_the_markers);
    MU_RUN_TEST(watershed_minimum_touching_border);
    MU_RUN_TEST(constant_images);
    MU_RUN_TEST(watershed_lines_marker_cases);
    MU_RUN_TEST(watershed_properties_on_plateaus);
    MU_RUN_TEST(rejects_bad_arguments);
}

int main(void)
{
    MU_RUN_SUITE(watershed_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

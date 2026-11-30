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
 * Cross-section topology for the tests (see
 * tests/include/p26_gray_topology.h).
 *
 * Each section is an explicit binary image. The destructible and
 * constructible points are counted only off the border of the image: Pink
 * never modifies a border point (pdestr4, mctopo3d_pdestr6, nonbord() refuse
 * them), and pink26 calls Pink on the image itself. A point off the border
 * has its whole 3 x 3 (x 3) neighbourhood inside the image, and simplicity
 * is local, so p26_simple_points() on the section (or on its complement)
 * gives the right answer for it, whatever it assumes outside the image.
 */

#include <stdint.h>
#include <stdlib.h>
#include <pink26/topology.h>
#include "p26_gray_topology.h"
#include "p26_topology_signature.h"

enum { LEVEL_COUNT = 256 };

static p26_index pixel_count(const p26_image *img)
{
    return p26_rs(img) * p26_cs(img) * p26_ds(img);
}

static const uint8_t *pixels(const p26_image *img)
{
    return (const uint8_t *)img->data;
}

static int same_shape(const p26_image *a, const p26_image *b)
{
    if (a->ndim != b->ndim)
        return 0;
    for (int axis = 0; axis < a->ndim; axis++)
        if (a->shape[axis] != b->shape[axis])
            return 0;
    return 1;
}

/* The connectivity of the sections for the connectivity of the minima. */
static int section_connectivity(int connectivity)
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

/* present[k] = 1 if some pixel of img has the value k. */
static void mark_levels(const p26_image *img, uint8_t present[LEVEL_COUNT])
{
    for (p26_index i = 0; i < pixel_count(img); i++)
        present[pixels(img)[i]] = 1;
}

/* A zeroed U8 image of the shape of img, or NULL. */
static p26_image *blank_like(const p26_image *img)
{
    p26_image *blank = NULL;
    return p26_image_alloc(img->ndim, img->shape, P26_U8, &blank) == P26_OK ? blank : NULL;
}

/* section := {img >= level}, as 0/1 (same shape). */
static void fill_section(const p26_image *img, int level, p26_image *section)
{
    uint8_t *target = section->data;
    for (p26_index i = 0; i < pixel_count(img); i++)
        target[i] = pixels(img)[i] >= level;
}

int p26_sections_have_same_topology(const p26_image *a, const p26_image *b, int connectivity)
{
    if (!same_shape(a, b))
        return 0;
    /* The sections change only at the levels of a or b (see the header). */
    uint8_t present[LEVEL_COUNT] = {0};
    mark_levels(a, present);
    mark_levels(b, present);
    p26_image *section_a = blank_like(a);
    p26_image *section_b = blank_like(b);
    const int object = section_connectivity(connectivity);
    int same = section_a != NULL && section_b != NULL;
    for (int level = 1; same && level < LEVEL_COUNT; level++) {
        if (!present[level])
            continue;
        fill_section(a, level, section_a);
        fill_section(b, level, section_b);
        same = p26_topology_signature_equal(p26_topology_signature_of(section_a, object),
                                            p26_topology_signature_of(section_b, object));
    }
    p26_image_free(section_a);
    p26_image_free(section_b);
    return same;
}

/* 1 if the point of index i of img lies on the border of img (along z too in 3D). */
static int on_border(const p26_image *img, p26_index i)
{
    const p26_index rs = p26_rs(img), cs = p26_cs(img), ds = p26_ds(img);
    const p26_index x = i % rs, y = (i / rs) % cs, z = i / (rs * cs);
    const int z_border = img->ndim == 3 && (z == 0 || z == ds - 1);
    return x == 0 || x == rs - 1 || y == 0 || y == cs - 1 || z_border;
}

/* band := the binary image of f where low <= value <= high (same shape). */
static void fill_band(const p26_image *f, int low, int high, p26_image *band)
{
    uint8_t *target = band->data;
    for (p26_index i = 0; i < pixel_count(f); i++) {
        const int value = pixels(f)[i];
        target[i] = low <= value && value <= high;
    }
}

/*
 * Counts the points p of f with value level, where counted(p), that are
 * simple (for object_connectivity) in the band [low, high]; -1 on error.
 */
static p26_index count_simple_at_level(const p26_image *f, const uint8_t *counted, int level,
                                       int low, int high, int object_connectivity, p26_image *band)
{
    fill_band(f, low, high, band);
    p26_image *simple = NULL;
    if (p26_simple_points(band, object_connectivity, &simple) != P26_OK)
        return -1;
    p26_index count = 0;
    for (p26_index i = 0; i < pixel_count(f); i++)
        if (counted[i] && pixels(f)[i] == level && pixels(simple)[i])
            count++;
    p26_image_free(simple);
    return count;
}

/* destructive: 1 for the destructible points, 0 for the constructible points. */
static p26_index count_changeable(const p26_image *f, int connectivity, const p26_image *g,
                                  int destructive)
{
    if (g != NULL && !same_shape(f, g))
        return -1;
    uint8_t *counted = malloc((size_t)pixel_count(f));
    p26_image *band = blank_like(f);
    p26_index total = counted != NULL && band != NULL ? 0 : -1;
    uint8_t present[LEVEL_COUNT] = {0};
    for (p26_index i = 0; total == 0 && i < pixel_count(f); i++) {
        const int value = pixels(f)[i];
        const int bound = g != NULL ? pixels(g)[i] : (destructive ? 0 : 255);
        /* Pink never modifies a border point: it is not counted */
        counted[i] = !on_border(f, i) && (destructive ? value > bound : value < bound);
        if (counted[i])
            present[value] = 1;
    }
    for (int level = 0; total >= 0 && level < LEVEL_COUNT; level++) {
        if (!present[level])
            continue;
        /*
         * Destructible: simple in the section {f >= level}, which has the
         * complementary connectivity. Constructible: simple in the
         * complement {f <= level} of the section {f > level}, which has the
         * connectivity of the minima.
         */
        const p26_index count =
            destructive ? count_simple_at_level(f, counted, level, level, 255,
                                                section_connectivity(connectivity), band)
                        : count_simple_at_level(f, counted, level, 0, level, connectivity, band);
        total = count < 0 ? -1 : total + count;
    }
    p26_image_free(band);
    free(counted);
    return total;
}

p26_index p26_count_destructible(const p26_image *f, int connectivity, const p26_image *g)
{
    return count_changeable(f, connectivity, g, 1);
}

p26_index p26_count_constructible(const p26_image *f, int connectivity, const p26_image *g)
{
    return count_changeable(f, connectivity, g, 0);
}

/* ------------------------------------------------------------------ */
/* Topological watershed: lower sections, no frame                     */
/* ------------------------------------------------------------------ */

/* 1 if connectivity is accepted for an image of ndim dimensions. */
static int watershed_connectivity_ok(int ndim, int connectivity)
{
    if (ndim == 2)
        return connectivity == 4 || connectivity == 8;
    return connectivity == 6 || connectivity == 18 || connectivity == 26;
}

/*
 * 1 if the offset (dx, dy, dz) in {-1, 0, 1}^3, not null, joins two
 * adjacent points: 4 and 6 take the offsets with one nonzero coordinate,
 * 8 and 18 those with at most two, 26 all of them.
 */
static int is_adjacent_offset(int dx, int dy, int dz, int connectivity)
{
    const int nonzero = (dx != 0) + (dy != 0) + (dz != 0);
    if (nonzero == 0)
        return 0;
    if (connectivity == 4 || connectivity == 6)
        return nonzero == 1;
    if (connectivity == 8 || connectivity == 18)
        return nonzero <= 2;
    return 1;
}

/* The neighbours of point i of img (in connectivity): their count, indices in neighbours[26]. */
static int neighbours_of(const p26_image *img, p26_index i, int connectivity,
                         p26_index neighbours[26])
{
    const p26_index rs = p26_rs(img), cs = p26_cs(img), ds = p26_ds(img);
    const p26_index x = i % rs, y = (i / rs) % cs, z = i / (rs * cs);
    const int z_reach = img->ndim == 3 ? 1 : 0;
    int count = 0;
    for (int dz = -z_reach; dz <= z_reach; dz++)
        for (int dy = -1; dy <= 1; dy++)
            for (int dx = -1; dx <= 1; dx++) {
                const p26_index nx = x + dx, ny = y + dy, nz = z + dz;
                if (!is_adjacent_offset(dx, dy, dz, connectivity) || nx < 0 || nx >= rs || ny < 0 ||
                    ny >= cs || nz < 0 || nz >= ds)
                    continue;
                neighbours[count++] = (nz * cs + ny) * rs + nx;
            }
    return count;
}

/*
 * Labels the connectivity-components of {img < level}: label[i] in
 * 0..count-1 for the points of the set, -1 elsewhere. queue has room for
 * every point. Returns the number of components.
 */
static p26_index label_lower_section(const p26_image *img, int level, int connectivity,
                                     p26_index *label, p26_index *queue)
{
    const p26_index n = pixel_count(img);
    for (p26_index i = 0; i < n; i++)
        label[i] = -1;
    p26_index count = 0;
    for (p26_index seed = 0; seed < n; seed++) {
        if (pixels(img)[seed] >= level || label[seed] != -1)
            continue;
        /* breadth-first flood fill of the component of seed */
        p26_index head = 0, tail = 0;
        label[seed] = count;
        queue[tail++] = seed;
        while (head < tail) {
            p26_index neighbours[26];
            const int k = neighbours_of(img, queue[head++], connectivity, neighbours);
            for (int j = 0; j < k; j++) {
                const p26_index q = neighbours[j];
                if (pixels(img)[q] < level && label[q] == -1) {
                    label[q] = count;
                    queue[tail++] = q;
                }
            }
        }
        count++;
    }
    return count;
}

/* The working arrays of the two helpers below (3 x N indices). */
typedef struct {
    p26_index *label_a, *label_b, *scratch;
} lower_labels;

static int lower_labels_alloc(p26_index n, lower_labels *w)
{
    w->label_a = malloc((size_t)n * sizeof(p26_index));
    w->label_b = malloc((size_t)n * sizeof(p26_index));
    w->scratch = malloc((size_t)n * sizeof(p26_index));
    return w->label_a != NULL && w->label_b != NULL && w->scratch != NULL;
}

static void lower_labels_free(lower_labels *w)
{
    free(w->label_a);
    free(w->label_b);
    free(w->scratch);
}

/*
 * 1 if {b < level} is an extension of {a < level} (w holds their labels,
 * with count_a and count_b components); uses w->scratch.
 */
static int is_extension_at(const p26_image *a, const lower_labels *w, p26_index count_a,
                           p26_index count_b)
{
    const p26_index n = pixel_count(a);
    p26_index *components_inside = w->scratch; /* per component of b, the components of a */
    for (p26_index c = 0; c < count_b; c++)
        components_inside[c] = 0;
    /* a component of a, connected, lies in a single component of b: count it once */
    uint8_t *seen = calloc((size_t)(count_a > 0 ? count_a : 1), 1);
    if (seen == NULL)
        return 0;
    int extension = 1;
    for (p26_index i = 0; extension && i < n; i++) {
        if (w->label_a[i] == -1)
            continue;
        if (w->label_b[i] == -1) /* {a < k} is not inside {b < k} */
            extension = 0;
        else if (!seen[w->label_a[i]]) {
            seen[w->label_a[i]] = 1;
            components_inside[w->label_b[i]]++;
        }
    }
    for (p26_index c = 0; extension && c < count_b; c++)
        extension = components_inside[c] == 1;
    free(seen);
    return extension;
}

int p26_lower_sections_match(const p26_image *a, const p26_image *b, int connectivity)
{
    if (!same_shape(a, b) || !watershed_connectivity_ok(a->ndim, connectivity))
        return 0;
    /* The pair of sections changes only after the levels of a or b. */
    uint8_t present[LEVEL_COUNT] = {0};
    mark_levels(a, present);
    mark_levels(b, present);
    lower_labels w;
    int match = lower_labels_alloc(pixel_count(a), &w);
    for (int value = 0; match && value < LEVEL_COUNT; value++) {
        if (!present[value])
            continue;
        const int level = value + 1; /* {f < value + 1} = {f <= value} */
        const p26_index count_a = label_lower_section(a, level, connectivity, w.label_a, w.scratch);
        const p26_index count_b = label_lower_section(b, level, connectivity, w.label_b, w.scratch);
        match = is_extension_at(a, &w, count_a, count_b);
    }
    lower_labels_free(&w);
    return match;
}

p26_index p26_count_w_destructible(const p26_image *f, int connectivity)
{
    if (!watershed_connectivity_ok(f->ndim, connectivity))
        return -1;
    uint8_t present[LEVEL_COUNT] = {0};
    mark_levels(f, present);
    lower_labels w;
    p26_index total = lower_labels_alloc(pixel_count(f), &w) ? 0 : -1;
    for (int level = 1; total >= 0 && level < LEVEL_COUNT; level++) {
        if (!present[level])
            continue;
        (void)label_lower_section(f, level, connectivity, w.label_a, w.scratch);
        for (p26_index i = 0; i < pixel_count(f); i++) {
            if (pixels(f)[i] != level)
                continue;
            /* the components of {f < level} adjacent to i: W-destructible if exactly one */
            p26_index neighbours[26], first = -1;
            int separating = 0;
            const int k = neighbours_of(f, i, connectivity, neighbours);
            for (int j = 0; j < k; j++) {
                const p26_index c = w.label_a[neighbours[j]];
                if (c == -1) /* not a lower neighbour */
                    continue;
                if (first == -1)
                    first = c;
                else if (c != first)
                    separating = 1;
            }
            total += first != -1 && !separating;
        }
    }
    lower_labels_free(&w);
    return total;
}

p26_image *p26_geodesic_reconstruction(const p26_image *mask, const p26_image *seeds,
                                       int connectivity)
{
    if (!same_shape(mask, seeds) || !watershed_connectivity_ok(mask->ndim, connectivity))
        return NULL;
    const p26_index n = pixel_count(mask);
    p26_image *result = blank_like(mask);
    p26_index *queue = malloc((size_t)n * sizeof(p26_index));
    if (result == NULL || queue == NULL) {
        p26_image_free(result);
        free(queue);
        return NULL;
    }
    uint8_t *inside = result->data;
    p26_index head = 0, tail = 0;
    for (p26_index i = 0; i < n; i++)
        if (pixels(mask)[i] && pixels(seeds)[i]) {
            inside[i] = 1;
            queue[tail++] = i;
        }
    while (head < tail) { /* breadth-first flood fill in mask */
        p26_index neighbours[26];
        const int k = neighbours_of(mask, queue[head++], connectivity, neighbours);
        for (int j = 0; j < k; j++) {
            const p26_index q = neighbours[j];
            if (pixels(mask)[q] && !inside[q]) {
                inside[q] = 1;
                queue[tail++] = q;
            }
        }
    }
    free(queue);
    return result;
}

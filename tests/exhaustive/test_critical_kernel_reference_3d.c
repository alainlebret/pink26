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
 * Mask-free reference for one step of the 3D critical-kernel thinning
 * (built and run by `make exhaustive`).
 *
 * Independent reference written during review (phase 1c, task 3b), adapted
 * to the project style. It uses only the generic definitions of [BC14]
 * (G. Bertrand, M. Couprie, "Powerful parallel and symmetric 3D thinning
 * schemes based on critical kernels", JMIV 48(1), 2014), never the masks of
 * Pink or of the paper:
 *   - a d-clique is the set of the object voxels that contain a d-face f,
 *     when f is exactly their intersection (f essential, Def. 2);
 *   - it is regular when K*(C) AND X is reducible (Def. 9, Th. 16; the
 *     greedy test of Th. 17), critical otherwise;
 *   - the D-crucial kernel (Def. 20, Alg. 2, no constraint): the non-simple
 *     voxels, then, for d = 2, 1, 0, every critical d-clique that contains
 *     no voxel kept for a higher dimension.
 * Checks, with one step (max_steps = 1) of pink26's functions:
 *   - lskelMK3 equals the D-crucial kernel voxel for voxel;
 *   - the five 3D functions (MK3, AMK3, CK3a, ACK3a, SK3) keep at least one
 *     voxel of every critical clique and every non-simple voxel ([BC14],
 *     Th. 5 / Cor. 6: the result is then a thinning of the object).
 * Objects: every object of a 2 x 2 x 2 block, of a 2 x 2 x 3 and a
 * 3 x 2 x 2 column, of a 3 x 3 x 2 slab (2^18), and pseudo-random objects
 * of 3 x 3 x 3 and 4 x 4 x 4 windows (seed 26).
 *
 * Simplicity is computed here too (26 / 6 topological numbers by local
 * search, Bertrand 1994), independently of the library.
 *
 * The enumerations are split between threads (one per online CPU, at most
 * THREAD_MAX); pink26's thinnings are thread-safe. About 14 s with 11
 * threads (64 s on one).
 */

#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <pink26/parallel_skeleton.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"

/* Framed grid side at most 6 (window side 4 + 2); cliques of a 6^3 grid. */
enum { GRID_MAX = 6, CLIQUE_MAX = 7 * (GRID_MAX + 1) * (GRID_MAX + 1) * (GRID_MAX + 1) };

/* Pseudo-random windows: count and side. */
enum { SEED = 26, WINDOWS_3 = 10000, WINDOWS_4 = 1000, THREAD_MAX = 64 };

typedef struct {
    int x, y, z;
} voxel;

typedef uint8_t grid[GRID_MAX][GRID_MAX][GRID_MAX];

/*
 * Passing a grid to a "const grid" parameter needs an explicit conversion
 * before C23: ISO C forbids the implicit one for pointers to arrays with
 * different qualifiers (gcc -Wpedantic rejects it, clang accepts it).
 */
#define AS_CONST_GRID(g) ((const uint8_t (*)[GRID_MAX][GRID_MAX])(g))

typedef struct {
    int dimension;
    int count;
    voxel voxels[8];
} clique;

/* State of the reference for one object (allocated once). */
typedef struct {
    int side;         /* framed side: window side + 2 */
    grid object;      /* the object, with one layer of background around */
    grid scratch;     /* work grid of is_reducible() */
    int clique_count; /* critical cliques of dimension 0, 1, 2 */
    clique cliques[CLIQUE_MAX];
} reference;

static int in_set(const grid set, int x, int y, int z)
{
    if (x < 0 || y < 0 || z < 0 || x >= GRID_MAX || y >= GRID_MAX || z >= GRID_MAX)
        return 0;
    return set[x][y][z];
}

/* Number of components of the neighbours of v in set (26-adjacency when strict6 is 0) or of
 * its background (6-adjacency in N18, 6-adjacent to v, when strict6 is 1). */
static int count_components(const grid set, voxel v, int background)
{
    int label[3][3][3];
    memset(label, 0, sizeof label);
    int components = 0;
    for (int start = 0; start < 27; start++) {
        const int dx = start % 3 - 1, dy = start / 3 % 3 - 1, dz = start / 9 - 1;
        const int faces = abs(dx) + abs(dy) + abs(dz);
        if (faces == 0 || (background && faces != 1))
            continue; /* background components must be 6-adjacent to v */
        if (in_set(set, v.x + dx, v.y + dy, v.z + dz) != !background ||
            label[dx + 1][dy + 1][dz + 1])
            continue;
        int stack[27][3], top = 0;
        components++;
        label[dx + 1][dy + 1][dz + 1] = components;
        stack[top][0] = dx, stack[top][1] = dy, stack[top][2] = dz, top++;
        while (top > 0) {
            top--;
            const int px = stack[top][0], py = stack[top][1], pz = stack[top][2];
            for (int step = 0; step < 27; step++) {
                const int sx = step % 3 - 1, sy = step / 3 % 3 - 1, sz = step / 9 - 1;
                if (background && abs(sx) + abs(sy) + abs(sz) != 1)
                    continue; /* 6-adjacency */
                const int qx = px + sx, qy = py + sy, qz = pz + sz;
                if (qx < -1 || qx > 1 || qy < -1 || qy > 1 || qz < -1 || qz > 1)
                    continue;
                if ((qx == 0 && qy == 0 && qz == 0) || label[qx + 1][qy + 1][qz + 1])
                    continue;
                if (background && abs(qx) + abs(qy) + abs(qz) == 3)
                    continue; /* N18 only */
                if (in_set(set, v.x + qx, v.y + qy, v.z + qz) != !background)
                    continue;
                label[qx + 1][qy + 1][qz + 1] = components;
                stack[top][0] = qx, stack[top][1] = qy, stack[top][2] = qz, top++;
            }
        }
    }
    return components;
}

/* Bertrand 1994: v is simple for set (26 / 6) iff T26 = 1 and T-bar6 = 1. */
static int is_simple(const grid set, voxel v)
{
    return count_components(set, v, 0) == 1 && count_components(set, v, 1) == 1;
}

/* [BC14] Def. 14 with the greedy algorithm of Th. 17 (valid inside K*(C)). */
static int is_reducible(reference *ref, const voxel *set, int count)
{
    memset(ref->scratch, 0, sizeof ref->scratch);
    for (int i = 0; i < count; i++)
        ref->scratch[set[i].x][set[i].y][set[i].z] = 1;
    int left = count, changed = 1;
    while (changed && left > 1) {
        changed = 0;
        for (int i = 0; i < count; i++)
            if (ref->scratch[set[i].x][set[i].y][set[i].z] &&
                is_simple(AS_CONST_GRID(ref->scratch), set[i])) {
                ref->scratch[set[i].x][set[i].y][set[i].z] = 0;
                left--;
                changed = 1;
            }
    }
    return left == 1;
}

/* Voxels of the object that contain the face of corner (a) and open axes t; 0 if none. */
static int voxels_of_face(const reference *ref, const int t[3], const int a[3], clique *c)
{
    c->count = 0;
    for (int k = 0; k < 8; k++) {
        int p[3], inside = 1;
        for (int d = 0; d < 3; d++) {
            if (t[d]) { /* the face spans [a, a + 1] along d: one voxel layer */
                if ((k >> d) & 1)
                    inside = 0;
                p[d] = a[d];
            } else { /* the face is at coordinate a along d: voxels on both sides */
                p[d] = a[d] - 1 + ((k >> d) & 1);
            }
            if (p[d] < 0 || p[d] >= ref->side)
                inside = 0;
        }
        if (inside && ref->object[p[0]][p[1]][p[2]])
            c->voxels[c->count++] = (voxel){p[0], p[1], p[2]};
    }
    return c->count;
}

/* [BC14] Def. 2: the face (t, a) is exactly the intersection of the voxels of c. */
static int is_essential(const clique *c, const int t[3], const int a[3])
{
    for (int d = 0; d < 3; d++) {
        int low = -1000, high = 1000;
        for (int i = 0; i < c->count; i++) {
            const int x = d == 0 ? c->voxels[i].x : d == 1 ? c->voxels[i].y : c->voxels[i].z;
            low = x > low ? x : low;
            high = x + 1 < high ? x + 1 : high;
        }
        if (low != a[d] || high != a[d] + t[d])
            return 0;
    }
    return 1;
}

/* K*(C) AND X: object voxels 0-adjacent to every voxel of c and not in c. */
static int k_star(const reference *ref, const clique *c, voxel out[27])
{
    int count = 0;
    const voxel first = c->voxels[0];
    for (int x = first.x - 1; x <= first.x + 1; x++)
        for (int y = first.y - 1; y <= first.y + 1; y++)
            for (int z = first.z - 1; z <= first.z + 1; z++) {
                if (!in_set(ref->object, x, y, z))
                    continue;
                int adjacent = 1, member = 0;
                for (int i = 0; i < c->count; i++) {
                    const voxel v = c->voxels[i];
                    if (abs(x - v.x) > 1 || abs(y - v.y) > 1 || abs(z - v.z) > 1)
                        adjacent = 0;
                    if (x == v.x && y == v.y && z == v.z)
                        member = 1;
                }
                if (adjacent && !member)
                    out[count++] = (voxel){x, y, z};
            }
    return count;
}

/* Lists the critical 0-, 1- and 2-cliques of the object ([BC14] Def. 3, Th. 16). */
static void find_critical_cliques(reference *ref)
{
    ref->clique_count = 0;
    for (int open = 0; open < 7; open++) { /* open = 7 (a voxel) is the 3-clique */
        const int t[3] = {open & 1, (open >> 1) & 1, (open >> 2) & 1};
        for (int ax = 0; ax <= ref->side; ax++)
            for (int ay = 0; ay <= ref->side; ay++)
                for (int az = 0; az <= ref->side; az++) {
                    const int a[3] = {ax, ay, az};
                    clique *c = &ref->cliques[ref->clique_count];
                    if (voxels_of_face(ref, t, a, c) == 0 || !is_essential(c, t, a))
                        continue;
                    voxel kernel[27];
                    const int k = k_star(ref, c, kernel);
                    if (k > 0 && is_reducible(ref, kernel, k))
                        continue; /* regular */
                    c->dimension = t[0] + t[1] + t[2];
                    ref->clique_count++;
                }
    }
}

/* [BC14] Alg. 2 without constraint: the D-crucial kernel of the object. */
static void d_crucial_kernel(reference *ref, grid kernel)
{
    memset(kernel, 0, sizeof(grid));
    for (int x = 0; x < ref->side; x++)
        for (int y = 0; y < ref->side; y++)
            for (int z = 0; z < ref->side; z++)
                if (ref->object[x][y][z] &&
                    !is_simple(AS_CONST_GRID(ref->object), (voxel){x, y, z}))
                    kernel[x][y][z] = 1;
    for (int d = 2; d >= 0; d--) {
        grid added;
        memset(added, 0, sizeof added);
        for (int i = 0; i < ref->clique_count; i++) {
            const clique *c = &ref->cliques[i];
            int free_of_kernel = c->dimension == d;
            for (int j = 0; free_of_kernel && j < c->count; j++)
                free_of_kernel = !kernel[c->voxels[j].x][c->voxels[j].y][c->voxels[j].z];
            for (int j = 0; free_of_kernel && j < c->count; j++)
                added[c->voxels[j].x][c->voxels[j].y][c->voxels[j].z] = 1;
        }
        for (int x = 0; x < ref->side; x++)
            for (int y = 0; y < ref->side; y++)
                for (int z = 0; z < ref->side; z++)
                    kernel[x][y][z] |= added[x][y][z];
    }
}

/* [BC14] Th. 5 / Cor. 6: result keeps the non-simple voxels and a voxel of each critical
 * clique. */
static int keeps_every_critical_clique(const reference *ref, const grid result)
{
    for (int x = 0; x < ref->side; x++)
        for (int y = 0; y < ref->side; y++)
            for (int z = 0; z < ref->side; z++)
                if (ref->object[x][y][z] && !result[x][y][z] &&
                    !is_simple(AS_CONST_GRID(ref->object), (voxel){x, y, z}))
                    return 0;
    for (int i = 0; i < ref->clique_count; i++) {
        const clique *c = &ref->cliques[i];
        int kept = 0;
        for (int j = 0; j < c->count; j++)
            kept |= result[c->voxels[j].x][c->voxels[j].y][c->voxels[j].z];
        if (!kept)
            return 0;
    }
    return 1;
}

typedef struct {
    const char *name;
    p26_parallel_shape shape;
    int symmetric;
} algorithm;

static const algorithm algorithms[5] = {
    {"lskelMK3", P26_PARALLEL_ULTIMATE, 1},     {"lskelAMK3", P26_PARALLEL_ULTIMATE, 0},
    {"lskelCK3a", P26_PARALLEL_CURVILINEAR, 1}, {"lskelACK3a", P26_PARALLEL_CURVILINEAR, 0},
    {"lskelSK3", P26_PARALLEL_SURFACE, 1},
};

/* Counts of failed checks. */
typedef struct {
    long objects;
    long mk3_differs;       /* MK3 is not the D-crucial kernel */
    long clique_removed[5]; /* a critical clique lost all its voxels */
    long call_failed;
} tally;

/* Copies the image into ref (framed by one voxel). */
static void load(reference *ref, const p26_image *img)
{
    const p26_index rs = p26_rs(img), cs = p26_cs(img), ds = p26_ds(img);
    p26_index longest = rs > cs ? rs : cs;
    longest = longest > ds ? longest : ds;
    ref->side = (int)longest + 2;
    memset(ref->object, 0, sizeof ref->object);
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++)
                ref->object[x + 1][y + 1][z + 1] =
                    p26_test_pixels(img)[p26_test_index(img, x, y, z)] != 0;
}

/* Runs the checks on one object. */
static void check_object(reference *ref, const p26_image *img, tally *t)
{
    grid kernel, result;
    load(ref, img);
    find_critical_cliques(ref);
    d_crucial_kernel(ref, kernel);
    t->objects++;
    for (int a = 0; a < 5; a++) {
        p26_image *out = NULL;
        if (p26_parallel_skeleton(img, 26, algorithms[a].shape, algorithms[a].symmetric, 1, NULL,
                                  &out) != P26_OK) {
            t->call_failed++;
            continue;
        }
        memset(result, 0, sizeof result);
        for (p26_index z = 0; z < p26_ds(img); z++)
            for (p26_index y = 0; y < p26_cs(img); y++)
                for (p26_index x = 0; x < p26_rs(img); x++)
                    result[x + 1][y + 1][z + 1] =
                        p26_test_pixels(out)[p26_test_index(out, x, y, z)] != 0;
        p26_image_free(out);
        if (!keeps_every_critical_clique(ref, AS_CONST_GRID(result)))
            t->clique_removed[a]++;
        if (a == 0 && memcmp(kernel, result, sizeof result) != 0)
            t->mk3_differs++;
    }
}

/* Total of the failures of t (0 when everything holds); prints the counts. */
static long failures(const tally *t, const char *what)
{
    long total = t->mk3_differs + t->call_failed;
    printf("\n  %s: %ld objects, MK3 != D-crucial kernel on %ld", what, t->objects, t->mk3_differs);
    for (int a = 0; a < 5; a++) {
        total += t->clique_removed[a];
        if (t->clique_removed[a] != 0)
            printf(", %s loses a critical clique on %ld", algorithms[a].name, t->clique_removed[a]);
    }
    return total;
}

/* One thread's share of an enumeration: the configurations first, first + step, ... */
typedef struct {
    int rs, cs, ds;
    long first, step;
    tally t;
    int failed; /* allocation failure */
} share;

static void *check_share(void *context)
{
    share *part = context;
    reference *own = malloc(sizeof *own);
    p26_image *img = p26_test_image_3d(part->rs, part->cs, part->ds);
    part->failed = own == NULL || img == NULL;
    const int cells = part->rs * part->cs * part->ds;
    for (long configuration = part->first; !part->failed && configuration < (1L << cells);
         configuration += part->step) {
        for (int k = 0; k < cells; k++)
            p26_test_pixels(img)[k] = (uint8_t)((configuration >> k) & 1);
        check_object(own, img, &part->t);
    }
    p26_image_free(img);
    free(own);
    return NULL;
}

static int thread_count(void)
{
    const long online = sysconf(_SC_NPROCESSORS_ONLN);
    if (online < 1)
        return 1;
    return online > THREAD_MAX ? THREAD_MAX : (int)online;
}

/* Every object of an rs x cs x ds window, split between threads. */
static long check_all_objects(int rs, int cs, int ds)
{
    share parts[THREAD_MAX];
    pthread_t threads[THREAD_MAX];
    const int count = thread_count();
    int started = 0;
    for (int k = 0; k < count; k++) {
        parts[k] = (share){rs, cs, ds, k, count, {0}, 0};
        if (pthread_create(&threads[k], NULL, check_share, &parts[k]) != 0)
            break;
        started++;
    }
    tally total = {0};
    int failed = started < count;
    for (int k = 0; k < started; k++) {
        pthread_join(threads[k], NULL);
        failed |= parts[k].failed;
        total.objects += parts[k].t.objects;
        total.mk3_differs += parts[k].t.mk3_differs;
        total.call_failed += parts[k].t.call_failed;
        for (int a = 0; a < 5; a++)
            total.clique_removed[a] += parts[k].t.clique_removed[a];
    }
    if (failed)
        return -1;
    char what[64];
    snprintf(what, sizeof what, "every object of %d x %d x %d", rs, cs, ds);
    return failures(&total, what);
}

/* count pseudo-random objects of a side^3 window, densities 10 % to 90 %. */
static long check_random_objects(reference *ref, int side, long count, uint32_t *state)
{
    tally t = {0};
    p26_image *img = p26_test_image_3d(side, side, side);
    if (img == NULL)
        return -1;
    for (long n = 0; n < count; n++) {
        p26_test_fill_random(img, state, 10 + (uint32_t)(n % 9) * 10);
        check_object(ref, img, &t);
    }
    p26_image_free(img);
    char what[64];
    snprintf(what, sizeof what, "%ld random objects of %d^3", count, side);
    return failures(&t, what);
}

/* Reference of the single-thread random checks. */
static reference *ref;

MU_TEST(blocks_and_columns_match_the_reference)
{
    mu_assert_i64_eq(0, check_all_objects(2, 2, 2));
    mu_assert_i64_eq(0, check_all_objects(2, 2, 3));
    mu_assert_i64_eq(0, check_all_objects(3, 2, 2));
}

MU_TEST(every_3x3x2_slab_matches_the_reference)
{
    mu_assert_i64_eq(0, check_all_objects(3, 3, 2));
}

MU_TEST(random_windows_match_the_reference)
{
    uint32_t state = SEED;
    mu_assert_i64_eq(0, check_random_objects(ref, 3, WINDOWS_3, &state));
    mu_assert_i64_eq(0, check_random_objects(ref, 4, WINDOWS_4, &state));
    printf("\n");
}

MU_TEST_SUITE(critical_kernel_reference_suite)
{
    MU_RUN_TEST(blocks_and_columns_match_the_reference);
    MU_RUN_TEST(every_3x3x2_slab_matches_the_reference);
    MU_RUN_TEST(random_windows_match_the_reference);
}

int main(void)
{
    ref = malloc(sizeof *ref);
    if (ref == NULL)
        return 2;
    MU_RUN_SUITE(critical_kernel_reference_suite);
    MU_REPORT();
    free(ref);
    return P26_TEST_EXIT_CODE;
}

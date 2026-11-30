/*
 * Tests of the admitted Pink modules mclifo, mcfifo, mcliste, mcrlifo, mcrbt,
 * mcindic, mcgeo, mccodimage, mctopo, mctopo3d, lskeletons, lsquelbin, lskelpar,
 * lskelpar3d, lhtkern, lhtkern3d, llambdakern and lwshedtopo (with mccomptree,
 * mcunionfind and mcfahsalembier): the queues, stacks, lists
 * and red-black tree work, their former exit() now returns control to the
 * abort guard, and the 2D and 3D topological numbers match Bertrand's
 * definitions (1994). The 3D state and the Indics array are thread-local:
 * threads compute independently.
 *
 * mcindic and mcgeo have no abort test: they abort only when malloc fails
 * (mcgeo only in its file loaders and copies, which pink26 never calls).
 */

#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "p26_test_helpers.h"
#include "p26_topology_signature.h"
#include <pink26/distance.h>
#include <pink26/image.h>
#include "legacy_guard.h"
#include "xv.h"
#include <mcfifo.h>
#include <mcgeo.h>
#include <mcindic.h>
#include <mclifo.h>
#include <mcliste.h>
#include <mcrbt.h>
#include <mcrlifo.h>
#include <mctopo.h>
#include <mctopo3d.h>
#include <lskeletons.h>
#include <lskelpar.h>
#include <lskelpar3d.h>
#include <lhtkern.h>
#include <lhtkern3d.h>
#include <llambdakern.h>
#include <lwshedtopo.h>
#include <mccomptree.h>
#include <lseltopo.h>
#include <pink26/status.h>

#define LIFO_CAPACITY 4

MU_TEST(lifo_push_pop_order)
{
    Lifo *lifo = CreeLifoVide(LIFO_CAPACITY);
    mu_assert(lifo != NULL, "CreeLifoVide failed");
    mu_assert_i64_eq(1, LifoVide(lifo));
    LifoPush(lifo, 10);
    LifoPush(lifo, 20);
    LifoPush(lifo, 30);
    mu_assert_i64_eq(30, LifoHead(lifo));
    mu_assert_i64_eq(30, LifoPop(lifo));
    mu_assert_i64_eq(20, LifoPop(lifo));
    mu_assert_i64_eq(10, LifoPop(lifo));
    mu_assert_i64_eq(1, LifoVide(lifo));
    LifoTermine(lifo);
}

/* Body run by p26_legacy_call(): pops from the Lifo given as context. */
static void pop_body(void *context)
{
    (void)LifoPop((Lifo *)context);
}

MU_TEST(lifo_pop_on_empty_returns_internal_error)
{
    Lifo *lifo = CreeLifoVide(LIFO_CAPACITY);
    mu_assert(lifo != NULL, "CreeLifoVide failed");
    const p26_status status = p26_legacy_call(pop_body, lifo);
    LifoTermine(lifo);

    mu_assert_status(P26_E_INTERNAL, status);
    mu_assert(strstr(p26_last_error(), "Lifo") != NULL, "message should mention Lifo");
}

/* ---- Fifo, Liste, Rlifo ---- */

#define QUEUE_CAPACITY 4

MU_TEST(fifo_push_pop_order)
{
    Fifo *fifo = CreeFifoVide(QUEUE_CAPACITY);
    mu_assert(fifo != NULL, "CreeFifoVide failed");
    mu_assert_i64_eq(1, FifoVide(fifo));
    FifoPush(fifo, 10);
    FifoPush(fifo, 20);
    FifoPush(fifo, 30);
    mu_assert_i64_eq(3, FifoTaille(fifo));
    mu_assert_i64_eq(10, FifoPop(fifo));
    FifoPush(fifo, 40); /* wraps around the circular buffer */
    mu_assert_i64_eq(20, FifoPop(fifo));
    FifoPushFirst(fifo, 5); /* goes back to the front */
    mu_assert_i64_eq(5, FifoPop(fifo));
    mu_assert_i64_eq(30, FifoPop(fifo));
    mu_assert_i64_eq(40, FifoPop(fifo));
    mu_assert_i64_eq(1, FifoVide(fifo));
    FifoTermine(fifo);
}

static void fifo_pop_body(void *context)
{
    (void)FifoPop((Fifo *)context);
}

static void fifo_overfill_body(void *context)
{
    Fifo *fifo = context;
    for (index_t i = 0; i <= QUEUE_CAPACITY; i++) {
        FifoPush(fifo, i); /* the (capacity + 1)th push finds the Fifo full */
    }
}

MU_TEST(fifo_pop_on_empty_returns_internal_error)
{
    Fifo *fifo = CreeFifoVide(QUEUE_CAPACITY);
    mu_assert(fifo != NULL, "CreeFifoVide failed");
    const p26_status status = p26_legacy_call(fifo_pop_body, fifo);
    FifoTermine(fifo);

    mu_assert_status(P26_E_INTERNAL, status);
    mu_assert(strstr(p26_last_error(), "Fifo") != NULL, "message should mention Fifo");
}

MU_TEST(fifo_push_on_full_returns_internal_error)
{
    Fifo *fifo = CreeFifoVide(QUEUE_CAPACITY);
    mu_assert(fifo != NULL, "CreeFifoVide failed");
    const p26_status status = p26_legacy_call(fifo_overfill_body, fifo);
    FifoTermine(fifo);

    mu_assert_status(P26_E_INTERNAL, status);
    mu_assert(strstr(p26_last_error(), "full") != NULL, "message should say full");
}

MU_TEST(liste_push_pop_order)
{
    Liste *liste = CreeListeVide(QUEUE_CAPACITY);
    mu_assert(liste != NULL, "CreeListeVide failed");
    mu_assert_i64_eq(1, ListeVide(liste));
    mu_assert_i64_eq(0, ListePush(liste, 7));
    mu_assert_i64_eq(1, ListePush(liste, 8));
    mu_assert_i64_eq(2, ListePush(liste, 9));
    mu_assert_i64_eq(3, ListeTaille(liste));
    mu_assert_i64_eq(8, ListeElt(liste, 1));
    mu_assert(ListeIn(liste, 9), "9 should be in the list");
    mu_assert(!ListeIn(liste, 10), "10 should not be in the list");
    mu_assert_i64_eq(9, ListePop(liste));
    mu_assert_i64_eq(8, ListePop(liste));
    mu_assert_i64_eq(7, ListePop(liste));
    mu_assert_i64_eq(1, ListeVide(liste));
    ListeTermine(liste);
}

static void liste_pop_body(void *context)
{
    (void)ListePop((Liste *)context);
}

static void liste_overfill_body(void *context)
{
    Liste *liste = context;
    for (int32_t i = 0; i <= QUEUE_CAPACITY; i++) {
        (void)ListePush(liste, i);
    }
}

static void liste_elt_body(void *context)
{
    (void)ListeElt((Liste *)context, 0);
}

MU_TEST(liste_misuse_returns_internal_error)
{
    Liste *liste = CreeListeVide(QUEUE_CAPACITY);
    mu_assert(liste != NULL, "CreeListeVide failed");
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(liste_pop_body, liste));
    mu_assert(strstr(p26_last_error(), "Liste") != NULL, "message should mention Liste");
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(liste_elt_body, liste));
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(liste_overfill_body, liste));
    mu_assert(strstr(p26_last_error(), "full") != NULL, "message should say full");
    ListeTermine(liste);
}

MU_TEST(rlifo_push_pop_order_and_growth)
{
    Rlifo *rlifo = CreeRlifoVide(2);
    mu_assert(rlifo != NULL, "CreeRlifoVide failed");
    mu_assert_i64_eq(1, RlifoVide(rlifo));
    for (index_t i = 0; i < 100; i++) {
        RlifoPush(&rlifo, i); /* the stack grows by itself past its capacity */
    }
    mu_assert_i64_eq(99, RlifoHead(rlifo));
    for (index_t i = 99; i >= 0; i--) {
        mu_assert_i64_eq(i, RlifoPop(rlifo));
    }
    mu_assert_i64_eq(1, RlifoVide(rlifo));
    RlifoTermine(rlifo);
}

static void rlifo_pop_body(void *context)
{
    (void)RlifoPop((Rlifo *)context);
}

static void rlifo_head_body(void *context)
{
    (void)RlifoHead((Rlifo *)context);
}

MU_TEST(rlifo_pop_on_empty_returns_internal_error)
{
    Rlifo *rlifo = CreeRlifoVide(QUEUE_CAPACITY);
    mu_assert(rlifo != NULL, "CreeRlifoVide failed");
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(rlifo_pop_body, rlifo));
    mu_assert(strstr(p26_last_error(), "empty") != NULL, "message should say empty");
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(rlifo_head_body, rlifo));
    RlifoTermine(rlifo);
}

/* ---- Red-black tree ---- */

#define RBT_KEYS 1000

static int compare_doubles(const void *a, const void *b)
{
    const double x = *(const double *)a;
    const double y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Pseudo-random numbers: small LCG, seed 26. */
static uint32_t lcg_next(uint32_t *state)
{
    *state = *state * 1664525u + 1013904223u;
    return *state >> 8;
}

MU_TEST(rbt_pop_min_matches_sorted_order)
{
    double keys[RBT_KEYS];
    double sorted[RBT_KEYS];
    uint32_t state = 26;
    Rbt *tree = mcrbt_CreeRbtVide(RBT_KEYS);
    mu_assert(tree != NULL, "mcrbt_CreeRbtVide failed");
    mu_assert_i64_eq(1, mcrbt_RbtVide(tree));

    for (int i = 0; i < RBT_KEYS; i++) {
        keys[i] = (double)(lcg_next(&state) % 5000); /* duplicates happen */
        sorted[i] = keys[i];
        mu_assert(mcrbt_RbtInsert(&tree, keys[i], i) != NULL, "insert failed");
    }
    qsort(sorted, RBT_KEYS, sizeof(double), compare_doubles);
    mu_assert_double_eq(sorted[0], mcrbt_RbtMinLevel(tree));

    for (int i = 0; i < RBT_KEYS; i++) {
        mu_assert(!mcrbt_RbtVide(tree), "tree should not be empty yet");
        const TypRbtAuxData origin = mcrbt_RbtPopMin(tree);
        mu_assert(origin >= 0 && origin < RBT_KEYS, "auxdata out of range");
        mu_assert_double_eq(sorted[i], keys[origin]);
    }
    mu_assert_i64_eq(1, mcrbt_RbtVide(tree));
    mcrbt_RbtTermine(tree);
}

MU_TEST(rbt_search_finds_inserted_key)
{
    Rbt *tree = mcrbt_CreeRbtVide(2);
    mu_assert(tree != NULL, "mcrbt_CreeRbtVide failed");
    (void)mcrbt_RbtInsert(&tree, 3.5, 35);
    (void)mcrbt_RbtInsert(&tree, 1.5, 15);
    (void)mcrbt_RbtInsert(&tree, 2.5, 25);
    RbtElt *found = mcrbt_RbtSearch(tree, 2.5);
    mu_assert(found != tree->nil, "2.5 should be found");
    mu_assert_i64_eq(25, found->auxdata);
    mu_assert(mcrbt_RbtSearch(tree, 9.0) == tree->nil, "9.0 should not be found");
    mcrbt_RbtTermine(tree);
}

/* ---- Indics ---- */

MU_TEST(indics_set_and_unset)
{
    IndicsInit(10);
    Set(3, 0);
    Set(3, 5);
    Set(4, 1);
    mu_assert(IsSet(3, 0) && IsSet(3, 5), "bits 0 and 5 of 3 should be set");
    mu_assert(!IsSet(3, 1), "bit 1 of 3 should be clear");
    UnSet(3, 0);
    mu_assert(!IsSet(3, 0) && IsSet(3, 5), "only bit 0 of 3 should be cleared");
    UnSetAll(3);
    mu_assert(!IsSetAny(3), "3 should be fully cleared");
    mu_assert(IsSetAny(4), "4 should be untouched");
    IndicsTermine();
}

#define INDICS_THREADS 2

typedef struct {
    index_t size;
    int ok;
} indics_job;

/* Each thread allocates its own array, marks every entry with its own value,
 * lets the other thread run, then checks nothing was overwritten. */
static void *indics_thread_main(void *arg)
{
    indics_job *job = arg;
    const uint8_t mark = (uint8_t)(job->size & 0x7f);
    job->ok = 0;
    if (Indics != NULL) {
        return NULL; /* the other thread's array must not be visible here */
    }
    IndicsInit(job->size);
    for (index_t i = 0; i < job->size; i++) {
        Indics[i] = mark;
    }
    for (int round = 0; round < 100; round++) {
        sched_yield();
    }
    job->ok = 1;
    for (index_t i = 0; i < job->size; i++) {
        if (Indics[i] != mark) {
            job->ok = 0;
        }
    }
    IndicsTermine();
    return NULL;
}

MU_TEST(indics_are_thread_local)
{
    indics_job jobs[INDICS_THREADS] = {{16, 0}, {5000, 0}};
    pthread_t threads[INDICS_THREADS];

    IndicsInit(4); /* the main thread has its own array too */
    Set(2, 3);
    for (int k = 0; k < INDICS_THREADS; k++) {
        mu_assert(pthread_create(&threads[k], NULL, indics_thread_main, &jobs[k]) == 0,
                  "pthread_create failed");
    }
    for (int k = 0; k < INDICS_THREADS; k++) {
        mu_assert(pthread_join(threads[k], NULL) == 0, "pthread_join failed");
        mu_assert(jobs[k].ok, "a thread saw an Indics array that is not its own");
    }
    mu_assert(IsSet(2, 3), "the main thread's mark should be intact");
    IndicsTermine();
}

/* ---- Geometry ---- */

MU_TEST(geo_distances_and_determinants)
{
    mat22 m = {{1.0, 2.0}, {3.0, 4.0}};
    mat33 id = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    mu_assert_double_eq(5.0, dist2(0.0, 0.0, 3.0, 4.0));
    mu_assert_double_eq(3.0, dist3(0.0, 0.0, 0.0, 1.0, 2.0, 2.0));
    mu_assert_double_eq(-2.0, det2(m));
    mu_assert_double_eq(1.0, det3(id));
}

/* 5x5 image, point p at its centre so that p is not on the frame. */
#define TOPO_RS 5
#define TOPO_N  25
#define TOPO_P  12
/* Offsets of the 8 neighbours of p (row size TOPO_RS). */
#define TOPO_E  (TOPO_P + 1)
#define TOPO_NE (TOPO_P + 1 - TOPO_RS)
#define TOPO_S  (TOPO_P + TOPO_RS)
#define TOPO_SE (TOPO_P + TOPO_RS + 1)

/*
 * Bertrand 1994: T8 = number of 8-components of X in N*8(p); T4 = number of
 * 4-components of X in N*8(p) that are 4-adjacent to p; Tbar is the same
 * number computed on the background with the complementary connectivity.
 * Pink's top8 gives (T8, T4bar), top4 gives (T4, T8bar).
 */

MU_TEST(top8_isolated_point)
{
    uint8_t img[TOPO_N] = {0};
    int32_t t = -1, tb = -1;

    img[TOPO_P] = 1;
    top8(img, TOPO_P, TOPO_RS, TOPO_N, &t, &tb);
    /* No object neighbour: T8 = 0 components. */
    mu_assert_i64_eq(0, t);
    /* Background ring is one 4-component touching p: T4bar = 1. */
    mu_assert_i64_eq(1, tb);
    mu_assert_i64_eq(0, simple8(img, TOPO_P, TOPO_RS, TOPO_N));
}

MU_TEST(top8_simple_corner)
{
    uint8_t img[TOPO_N] = {0};
    int32_t t = -1, tb = -1;

    /* p is the top-left corner of a 2x2 block: E, S, SE are object. */
    img[TOPO_P] = img[TOPO_E] = img[TOPO_S] = img[TOPO_SE] = 1;
    top8(img, TOPO_P, TOPO_RS, TOPO_N, &t, &tb);
    /* E, SE, S form one 8-component: T8 = 1. */
    mu_assert_i64_eq(1, t);
    /* Background N, NW, W (4-adjacent to p) plus NE, SW is one 4-component
     * through N-NW-W: T4bar = 1. */
    mu_assert_i64_eq(1, tb);
    mu_assert_i64_eq(1, simple8(img, TOPO_P, TOPO_RS, TOPO_N));
}

MU_TEST(top4_vs_top8_on_diagonal_pair)
{
    uint8_t img[TOPO_N] = {0};
    int32_t t8 = -1, tb4 = -1, t4 = -1, tb8 = -1;

    /* Only p and its NE neighbour are object. */
    img[TOPO_P] = img[TOPO_NE] = 1;
    top8(img, TOPO_P, TOPO_RS, TOPO_N, &t8, &tb4);
    /* 8-connectivity: NE is one 8-component of X in N*8(p): T8 = 1. */
    mu_assert_i64_eq(1, t8);
    /* Background ring minus NE stays one 4-component touching p: T4bar = 1. */
    mu_assert_i64_eq(1, tb4);
    mu_assert_i64_eq(1, simple8(img, TOPO_P, TOPO_RS, TOPO_N));

    top4(img, TOPO_P, TOPO_RS, TOPO_N, &t4, &tb8);
    /* 4-connectivity: NE is not 4-adjacent to p, so no counted component:
     * T4 = 0. */
    mu_assert_i64_eq(0, t4);
    /* Background is one 8-component (the 7 other neighbours): T8bar = 1. */
    mu_assert_i64_eq(1, tb8);
    /* T4 = 0: p is isolated for 4-connectivity, hence not 4-simple. */
    mu_assert_i64_eq(0, simple4(img, TOPO_P, TOPO_RS, TOPO_N));
}

MU_TEST(simple8_equals_t_tb_one)
{
    uint8_t img[TOPO_N];
    int32_t t, tb, i, expected;
    index_t configs[][2] = {{0, 0}, {TOPO_E, 0}, {TOPO_E, TOPO_P - 1}, {TOPO_E, TOPO_S}};
    /* Expected (T8, T4bar) of p plus the listed neighbours: none -> (0,1)
     * isolated; E -> (1,1) end point; E and W -> (2,2) two components and the
     * background split in a north and a south 4-component; E and S -> (1,1)
     * one 8-component (E, S are diagonal) and a connected background. */
    int32_t want_t[] = {0, 1, 2, 1};
    int32_t want_tb[] = {1, 1, 2, 1};
    int32_t want_simple[] = {0, 1, 0, 1};
    size_t c;

    for (c = 0; c < sizeof(configs) / sizeof(configs[0]); c++) {
        for (i = 0; i < TOPO_N; i++) {
            img[i] = 0;
        }
        img[TOPO_P] = 1;
        if (configs[c][0] != 0) {
            img[configs[c][0]] = 1;
        }
        if (configs[c][1] != 0) {
            img[configs[c][1]] = 1;
        }
        top8(img, TOPO_P, TOPO_RS, TOPO_N, &t, &tb);
        mu_assert_i64_eq(want_t[c], t);
        mu_assert_i64_eq(want_tb[c], tb);
        expected = (t == 1 && tb == 1) ? 1 : 0;
        mu_assert_i64_eq(want_simple[c], expected);
        mu_assert_i64_eq(expected, simple8(img, TOPO_P, TOPO_RS, TOPO_N));
    }
}

/*
 * 3D: 5x5x5 image, the 3x3x3 configuration sits at its centre so that p is
 * off the frame. Row size 5, plane size 25, p = (2,2,2).
 *
 * Bertrand 1994, 3D: T26 = number of 26-components of X in N*26(p); T6 = number
 * of 6-components of X in N*18(p) that are 6-adjacent to p. Tbar is the same
 * number computed on the background with the complementary connectivity:
 * T6bar uses 6-components of Xbar in N*18(p) 6-adjacent to p, T26bar uses
 * 26-components of Xbar in N*26(p). Pink's top26 gives (T26, T6bar), top6
 * gives (T6, T26bar). p is 26-simple when T26 = 1 and T6bar = 1.
 */
#define TOPO3_RS 5
#define TOPO3_PS 25
#define TOPO3_N  125
#define TOPO3_P  62
/* Face neighbours of p. */
#define TOPO3_XP (TOPO3_P + 1)
#define TOPO3_XM (TOPO3_P - 1)

MU_TEST(top26_isolated_voxel)
{
    uint8_t img[TOPO3_N] = {0};
    int32_t t = -1, tb = -1;

    img[TOPO3_P] = 1;
    mctopo3d_init_topo3d();
    mctopo3d_top26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
    /* No object neighbour: T26 = 0. */
    mu_assert_i64_eq(0, t);
    /* The 26 background neighbours form one 6-component touching p: T6bar = 1. */
    mu_assert_i64_eq(1, tb);
    /* T26 = 0: an isolated voxel is not simple. */
    mu_assert_i64_eq(0, mctopo3d_simple26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N));
    mctopo3d_termine_topo3d();
}

MU_TEST(top6_and_top26_full_cube_interior)
{
    uint8_t img[TOPO3_N] = {0};
    int32_t t = -1, tb = -1, z, y, x;

    for (z = 1; z <= 3; z++) {
        for (y = 1; y <= 3; y++) {
            for (x = 1; x <= 3; x++) {
                img[x + y * TOPO3_RS + z * TOPO3_PS] = 1;
            }
        }
    }
    mctopo3d_init_topo3d();
    mctopo3d_top26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
    /* All 26 neighbours are object and connected: T26 = 1. */
    mu_assert_i64_eq(1, t);
    /* No background in the neighbourhood: T6bar = 0 (p is interior). */
    mu_assert_i64_eq(0, tb);
    mctopo3d_top6(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
    /* N*18(p) is all object and 6-connected through p's faces: T6 = 1. */
    mu_assert_i64_eq(1, t);
    /* No background: T26bar = 0. */
    mu_assert_i64_eq(0, tb);
    /* Tbar = 0: an interior voxel is neither 6- nor 26-simple. */
    mu_assert_i64_eq(0, mctopo3d_simple26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N));
    mu_assert_i64_eq(0, mctopo3d_simple6(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N));
    mctopo3d_termine_topo3d();
}

MU_TEST(simple26_face_voxel)
{
    uint8_t img[TOPO3_N] = {0};
    int32_t t = -1, tb = -1;

    /* p and one face neighbour (an end point of a curve). */
    img[TOPO3_P] = img[TOPO3_XP] = 1;
    mctopo3d_init_topo3d();
    mctopo3d_top26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
    /* One object neighbour: T26 = 1. */
    mu_assert_i64_eq(1, t);
    /* The 25 other neighbours are background; the 5 other faces are joined by
     * edge voxels (each edge voxel is 6-adjacent to two faces): T6bar = 1. */
    mu_assert_i64_eq(1, tb);
    mu_assert_i64_eq(1, mctopo3d_simple26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N));

    /* Add the opposite face neighbour: two 26-components, T26 = 2. */
    img[TOPO3_XM] = 1;
    mctopo3d_top26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
    mu_assert_i64_eq(2, t);
    /* The background ring around the x axis stays one 6-component: T6bar = 1. */
    mu_assert_i64_eq(1, tb);
    mu_assert_i64_eq(0, mctopo3d_simple26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N));
    mctopo3d_termine_topo3d();
}

/* Arguments and results of top26_body(). */
typedef struct {
    uint8_t *img;
    int32_t t;
    int32_t tb;
} top26_context;

/* Body run by p26_legacy_call(): mctopo3d_top26 at TOPO3_P. */
static void top26_body(void *context)
{
    top26_context *c = context;
    mctopo3d_top26(c->img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &c->t, &c->tb);
}

MU_TEST(top_without_init_returns_internal_error)
{
    uint8_t img[TOPO3_N] = {0};
    img[TOPO3_P] = img[TOPO3_XP] = 1;
    top26_context context = {img, -1, -1};

    mctopo3d_termine_topo3d(); /* no init: the Lifos are not allocated */
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(top26_body, &context));
    mu_assert(strstr(p26_last_error(), "LIFO_topo3d1") != NULL, "message should mention the Lifos");
}

MU_TEST(termine_twice_is_harmless)
{
    mctopo3d_init_topo3d();
    mctopo3d_termine_topo3d();
    mctopo3d_termine_topo3d();
    mu_assert(1, "unreachable");
}

/* One thread's workload: init, many top26/top6 calls on configurations drawn
 * from its own seed (xorshift32), termine. The result is a checksum. */
#define THREAD_CALLS 10000
#define THREAD_COUNT 2

typedef struct {
    uint32_t seed;
    uint64_t checksum;
} thread_job;

static uint32_t next_random(uint32_t *state)
{
    *state ^= *state << 13;
    *state ^= *state >> 17;
    *state ^= *state << 5;
    return *state;
}

static void run_job(thread_job *job)
{
    uint8_t img[TOPO3_N];
    uint32_t state = job->seed;
    int32_t t, tb, i;
    int call;

    job->checksum = 0;
    mctopo3d_init_topo3d();
    for (call = 0; call < THREAD_CALLS; call++) {
        uint32_t bits = next_random(&state);
        memset(img, 0, sizeof(img));
        /* The 26 neighbours of p take the 26 low bits; p is object. */
        img[TOPO3_P] = 1;
        for (i = 0; i < 27; i++) {
            int dx = i % 3 - 1, dy = (i / 3) % 3 - 1, dz = i / 9 - 1;
            if (i != 13 && ((bits >> (i < 13 ? i : i - 1)) & 1u)) {
                img[TOPO3_P + dx + dy * TOPO3_RS + dz * TOPO3_PS] = 1;
            }
        }
        mctopo3d_top26(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
        job->checksum = job->checksum * 31u + (uint64_t)(t * 8 + tb);
        mctopo3d_top6(img, TOPO3_P, TOPO3_RS, TOPO3_PS, TOPO3_N, &t, &tb);
        job->checksum = job->checksum * 31u + (uint64_t)(t * 8 + tb);
    }
    mctopo3d_termine_topo3d();
}

static void *thread_main(void *arg)
{
    run_job((thread_job *)arg);
    return NULL;
}

MU_TEST(two_threads_compute_independently)
{
    thread_job parallel[THREAD_COUNT] = {{0x1234567u, 0}, {0x9abcdefu, 0}};
    thread_job sequential[THREAD_COUNT] = {{0x1234567u, 0}, {0x9abcdefu, 0}};
    pthread_t threads[THREAD_COUNT];
    int k;

    for (k = 0; k < THREAD_COUNT; k++) {
        mu_assert(pthread_create(&threads[k], NULL, thread_main, &parallel[k]) == 0,
                  "pthread_create failed");
    }
    for (k = 0; k < THREAD_COUNT; k++) {
        mu_assert(pthread_join(threads[k], NULL) == 0, "pthread_join failed");
        run_job(&sequential[k]);
    }
    mu_assert(parallel[0].checksum != parallel[1].checksum,
              "seeds should give different workloads");
    for (k = 0; k < THREAD_COUNT; k++) {
        mu_assert_i64_eq((int64_t)sequential[k].checksum, (int64_t)parallel[k].checksum);
    }
}

/* ---- lskeletons: sequential homotopic skeletons ---- */

/*
 * Smoke tests of lskelubp, lskelubp3d and lskelcurv, run through the abort
 * guard. The priority image is the squared Euclidean distance map of the
 * object (p26_distance_map): the lowest values, next to the border, are
 * removed first. lskelubp and lskelubp3d accept an int32 priority only;
 * lskelcurv also accepts float and double. A uint8 priority passes the type
 * test of lskelcurv, but Pink is compiled with PRIODIR, whose code path ends
 * in assert(0) for uint8: the pink26 layer must refuse it.
 *
 * "No inhibition" for lskelubp / lskelubp3d: a point is a candidate when
 * P[x] < val_inhibit, so INT32_MAX (larger than every distance) inhibits
 * nothing. lskelcurv takes an inhibit image instead; NULL means none.
 */

typedef struct {
    int which; /* 0: lskelubp, 1: lskelubp3d, 2: lskelcurv */
    struct xvimage *image;
    struct xvimage *prio;
    int connex;
    int32_t ret;
} skeleton_call;

static void skeleton_body(void *context)
{
    skeleton_call *c = context;
    switch (c->which) {
    case 0:
        c->ret = lskelubp(c->image, c->prio, c->connex, INT32_MAX);
        break;
    case 1:
        c->ret = lskelubp3d(c->image, c->prio, c->connex, INT32_MAX);
        break;
    default:
        c->ret = lskelcurv(c->image, c->prio, NULL, c->connex);
        break;
    }
}

/* Counts the connected components of the pixels equal to value. */
static int count_components(const uint8_t *data, int rs, int cs, int ds, int value, int conn)
{
    size_t n = (size_t)rs * cs * ds;
    uint8_t *seen = calloc(n, 1);
    int *stack = malloc(n * sizeof(int));
    int count = 0;
    if (seen == NULL || stack == NULL)
        abort();
    for (size_t start = 0; start < n; start++) {
        if (data[start] != value || seen[start])
            continue;
        count++;
        int top = 0;
        stack[top++] = (int)start;
        seen[start] = 1;
        while (top > 0) {
            int p = stack[--top];
            int px = p % rs, py = (p / rs) % cs, pz = p / (rs * cs);
            for (int dz = -1; dz <= 1; dz++)
                for (int dy = -1; dy <= 1; dy++)
                    for (int dx = -1; dx <= 1; dx++) {
                        int manhattan = abs(dx) + abs(dy) + abs(dz);
                        if (manhattan == 0)
                            continue;
                        if (conn == 4 && (dz != 0 || manhattan != 1))
                            continue;
                        if (conn == 8 && dz != 0)
                            continue;
                        if (conn == 6 && manhattan != 1)
                            continue;
                        int x = px + dx, y = py + dy, z = pz + dz;
                        if (x < 0 || x >= rs || y < 0 || y >= cs || z < 0 || z >= ds)
                            continue;
                        int q = x + rs * (y + cs * z);
                        if (data[q] == value && !seen[q]) {
                            seen[q] = 1;
                            stack[top++] = q;
                        }
                    }
        }
    }
    free(seen);
    free(stack);
    return count;
}

static int count_value(const uint8_t *data, size_t n, int value)
{
    int count = 0;
    for (size_t i = 0; i < n; i++)
        count += (data[i] == value);
    return count;
}

/* Allocates a P26_U8 image of the given shape holding a 255 box [lo, hi) per axis. */
static p26_image *make_box_image(int ndim, const p26_index *shape, const int lo[3], const int hi[3])
{
    p26_image *img = NULL;
    if (p26_image_alloc(ndim, shape, P26_U8, &img) != P26_OK)
        abort();
    uint8_t *d = img->data;
    p26_index rs = (ndim == 2) ? shape[1] : shape[2];
    p26_index cs = (ndim == 2) ? shape[0] : shape[1];
    p26_index ds = (ndim == 2) ? 1 : shape[0];
    for (p26_index z = 0; z < ds; z++)
        for (p26_index y = 0; y < cs; y++)
            for (p26_index x = 0; x < rs; x++)
                if (x >= lo[0] && x < hi[0] && y >= lo[1] && y < hi[1] && z >= lo[2] && z < hi[2])
                    d[x + rs * (y + cs * z)] = 255;
    return img;
}

/* Skeletonizes the box image in place with the squared distance map as priority. */
static void skeletonize(p26_image *img, int which, int connex)
{
    p26_image *dist = NULL;
    mu_assert(p26_distance_map(img, P26_DISTANCE_SQUARED_EUCLIDEAN, &dist) == P26_OK,
              "p26_distance_map failed");
    struct xvimage xv_img, xv_prio;
    mu_assert(p26_to_xv(img, &xv_img) == P26_OK, "p26_to_xv failed");
    mu_assert(p26_to_xv(dist, &xv_prio) == P26_OK, "p26_to_xv failed");
    skeleton_call call = {which, &xv_img, &xv_prio, connex, 0};
    mu_assert(p26_legacy_call(skeleton_body, &call) == P26_OK, "skeleton call aborted");
    mu_assert_i64_eq(1, call.ret);
    p26_image_free(dist);
}

MU_TEST(lskelubp_on_square_gives_one_point)
{
    const p26_index shape[3] = {9, 9, 1};
    const int lo[3] = {2, 2, 0}, hi[3] = {7, 7, 1}; /* 5x5 square, 2-pixel margin */
    p26_image *img = make_box_image(2, shape, lo, hi);
    const uint8_t *d = img->data;
    mu_assert_i64_eq(25, count_value(d, 81, 255));
    mu_assert_i64_eq(1, count_components(d, 9, 9, 1, 0, 4));
    skeletonize(img, 0, 8);
    mu_assert_i64_eq(1, count_value(d, 81, 255));
    /* The homotopy is kept: one object component (8-connected), one background
     * component (4-connected). */
    mu_assert_i64_eq(1, count_components(d, 9, 9, 1, 255, 8));
    mu_assert_i64_eq(1, count_components(d, 9, 9, 1, 0, 4));
    p26_image_free(img);
}

MU_TEST(lskelubp3d_on_cube_gives_one_voxel)
{
    const p26_index shape[3] = {9, 9, 9};
    const int lo[3] = {2, 2, 2}, hi[3] = {7, 7, 7}; /* 5x5x5 cube */
    p26_image *img = make_box_image(3, shape, lo, hi);
    const uint8_t *d = img->data;
    mu_assert_i64_eq(125, count_value(d, 729, 255));
    skeletonize(img, 1, 26);
    mu_assert_i64_eq(1, count_value(d, 729, 255));
    mu_assert_i64_eq(1, count_components(d, 9, 9, 9, 255, 26));
    mu_assert_i64_eq(1, count_components(d, 9, 9, 9, 0, 6));
    p26_image_free(img);
}

MU_TEST(lskelcurv_keeps_segment_ends)
{
    /* 3 rows x 9 columns rectangle in a 7 x 15 image. */
    const p26_index shape[3] = {7, 15, 1};
    const int lo[3] = {3, 2, 0}, hi[3] = {12, 5, 1};
    p26_image *img = make_box_image(2, shape, lo, hi);
    const uint8_t *d = img->data;
    mu_assert_i64_eq(27, count_value(d, 105, 255));
    skeletonize(img, 2, 8);
    mu_assert(count_value(d, 105, 255) >= 2, "a curve has at least two points");
    mu_assert_i64_eq(1, count_components(d, 15, 7, 1, 255, 8));
    mu_assert_i64_eq(1, count_components(d, 15, 7, 1, 0, 4));
    /* End points: object points with exactly one 8-neighbor in the object. */
    int ends = 0;
    for (int y = 0; y < 7; y++)
        for (int x = 0; x < 15; x++) {
            if (!d[x + 15 * y])
                continue;
            int neighbors = 0;
            for (int dy = -1; dy <= 1; dy++)
                for (int dx = -1; dx <= 1; dx++)
                    if ((dx || dy) && x + dx >= 0 && x + dx < 15 && y + dy >= 0 && y + dy < 7)
                        neighbors += (d[(x + dx) + 15 * (y + dy)] != 0);
            ends += (neighbors == 1);
        }
    mu_assert_i64_eq(2, ends);
    p26_image_free(img);
}

MU_TEST(lskelcurv_with_uint8_priority_aborts)
{
    /* Pink's PRIODIR path ends in assert(0) for a uint8 priority; pink26
     * turns it into an abort that does not depend on NDEBUG. */
    const p26_index shape[3] = {7, 15, 1};
    const int lo[3] = {3, 2, 0}, hi[3] = {12, 5, 1};
    p26_image *img = make_box_image(2, shape, lo, hi);
    p26_image *prio = make_box_image(2, shape, lo, hi); /* uint8 priority */
    struct xvimage xv_img, xv_prio;
    mu_assert(p26_to_xv(img, &xv_img) == P26_OK, "p26_to_xv failed");
    mu_assert(p26_to_xv(prio, &xv_prio) == P26_OK, "p26_to_xv failed");
    skeleton_call call = {2, &xv_img, &xv_prio, 8, 0};
    mu_assert_i64_eq(P26_E_INTERNAL, p26_legacy_call(skeleton_body, &call));
    mu_assert(strstr(p26_last_error(), "uint8 priority") != NULL, "message should name uint8");
    p26_image_free(img);
    p26_image_free(prio);
}

/*
 * Smoke tests of the parallel thinning of lskelpar.c (2D) and lskelpar3d.c
 * (3D), run through the abort guard. Both are written for 8-connected (2D) or
 * 26-connected (3D) objects; the object must stay two pixels away from the
 * image border. Pink writes 255 for object points, and a negative nsteps
 * (-1) means "until stability". No inhibition image: NULL.
 */

typedef enum { PAR_MK2, PAR_NK2B, PAR_MK3, PAR_ZHANGWANG } par_function;

typedef struct {
    par_function which;
    struct xvimage *image;
    int32_t ret;
} par_call;

static void par_body(void *context)
{
    par_call *c = context;
    switch (c->which) {
    case PAR_MK2:
        c->ret = lskelMK2(c->image, -1, NULL);
        break;
    case PAR_NK2B:
        c->ret = lskelNK2b(c->image, -1, NULL);
        break;
    case PAR_MK3:
        c->ret = lskelMK3(c->image, -1, NULL);
        break;
    case PAR_ZHANGWANG:
        c->ret = lskelzhangwang(c->image, -1, NULL);
        break;
    }
}

/* Thins img in place with the given function; asserts that Pink reports success. */
static void thin(p26_image *img, par_function which)
{
    struct xvimage xv_img;
    mu_assert(p26_to_xv(img, &xv_img) == P26_OK, "p26_to_xv failed");
    par_call call = {which, &xv_img, 0};
    mu_assert(p26_legacy_call(par_body, &call) == P26_OK, "thinning call aborted");
    mu_assert_i64_eq(1, call.ret);
}

/* Number of 2x2 blocks entirely made of object pixels. */
static int count_full_blocks(const uint8_t *d, int rs, int cs)
{
    int blocks = 0;
    for (int y = 0; y + 1 < cs; y++)
        for (int x = 0; x + 1 < rs; x++)
            blocks += (d[x + rs * y] && d[x + 1 + rs * y] && d[x + rs * (y + 1)] &&
                       d[x + 1 + rs * (y + 1)]);
    return blocks;
}

MU_TEST(lskelMK2_square_keeps_symmetric_core)
{
    const p26_index shape[3] = {10, 10, 1};
    const int lo[3] = {2, 2, 0}, hi[3] = {8, 8, 1}; /* 6x6 square */
    p26_image *img = make_box_image(2, shape, lo, hi);
    const uint8_t *d = img->data;
    mu_assert_i64_eq(36, count_value(d, 100, 255));
    thin(img, PAR_MK2);
    int points = count_value(d, 100, 255);
    mu_assert(points >= 1, "the core must not be empty");
    mu_assert(points <= 4, "the core of a square is at most a 2x2 block");
    mu_assert_i64_eq(1, count_components(d, 10, 10, 1, 255, 8));
    mu_assert_i64_eq(1, count_components(d, 10, 10, 1, 0, 4));
    p26_image_free(img);
}

MU_TEST(lskelNK2b_square_gives_one_point)
{
    const p26_index shape[3] = {10, 10, 1};
    const int lo[3] = {2, 2, 0}, hi[3] = {8, 8, 1};
    p26_image *img = make_box_image(2, shape, lo, hi);
    const uint8_t *d = img->data;
    thin(img, PAR_NK2B);
    mu_assert_i64_eq(1, count_value(d, 100, 255));
    mu_assert_i64_eq(1, count_components(d, 10, 10, 1, 0, 4));
    p26_image_free(img);
}

MU_TEST(lskelMK3_cube_is_small_and_connected)
{
    const p26_index shape[3] = {9, 9, 9};
    const int lo[3] = {2, 2, 2}, hi[3] = {7, 7, 7}; /* 5x5x5 cube */
    p26_image *img = make_box_image(3, shape, lo, hi);
    const uint8_t *d = img->data;
    mu_assert_i64_eq(125, count_value(d, 729, 255));
    thin(img, PAR_MK3);
    int voxels = count_value(d, 729, 255);
    mu_assert(voxels >= 1, "the core must not be empty");
    mu_assert(voxels <= 8, "the core of a cube is at most a 2x2x2 block");
    mu_assert_i64_eq(1, count_components(d, 9, 9, 9, 255, 26));
    mu_assert_i64_eq(1, count_components(d, 9, 9, 9, 0, 6));
    p26_image_free(img);
}

MU_TEST(lskelzhangwang_on_bar_is_thin)
{
    const p26_index shape[3] = {9, 19, 1};           /* 9 rows x 19 columns */
    const int lo[3] = {2, 2, 0}, hi[3] = {17, 7, 1}; /* bar of 15 columns x 5 rows */
    p26_image *img = make_box_image(2, shape, lo, hi);
    p26_image *before = NULL;
    mu_assert(p26_image_alloc(2, shape, P26_U8, &before) == P26_OK, "p26_image_alloc failed");
    memcpy(before->data, img->data, 171);
    const uint8_t *d = img->data;
    thin(img, PAR_ZHANGWANG);
    mu_assert(count_value(d, 171, 255) >= 1, "the result must not be empty");
    mu_assert(p26_is_subset(img, before), "thinning only removes points");
    mu_assert_i64_eq(0, count_full_blocks(d, 19, 9));
    p26_image_free(before);
    p26_image_free(img);
}

/*
 * Smoke tests of the grayscale homotopic operators of lhtkern.c, lhtkern3d.c
 * and llambdakern.c, run through the abort guard. In grayscale, connex is the
 * connectivity of the minima (4 or 8 in 2D, 6 or 26 in 3D). Pink never
 * modifies a border point, so every image has a 1-pixel frame at 0. The
 * condition image is NULL, except for llambdakern: with NULL, Pink allocates
 * a condition image that it never frees, so the test passes its own (all 0,
 * the same values). A nitermax of -1 means "until stability".
 */

typedef enum { GRAY_HTKERN, GRAY_HTHIN, GRAY_HTHICK, GRAY_LAMBDAKERN, GRAY_HTKERN3D } gray_function;

typedef struct {
    gray_function which;
    struct xvimage *image;
    struct xvimage *cond; /* condition image, or NULL */
    int connex;
    int lambda;
    int32_t ret;
} gray_call;

static void gray_body(void *context)
{
    gray_call *c = context;
    switch (c->which) {
    case GRAY_HTKERN:
        c->ret = lhtkern(c->image, c->cond, c->connex);
        break;
    case GRAY_HTHIN:
        c->ret = lhthindelta(c->image, c->cond, -1, c->connex);
        break;
    case GRAY_HTHICK:
        c->ret = lhthickdelta(c->image, c->cond, -1, c->connex);
        break;
    case GRAY_LAMBDAKERN:
        c->ret = llambdakern(c->image, c->cond, c->connex, c->lambda);
        break;
    case GRAY_HTKERN3D:
        c->ret = mctopo3d_lhtkern3d(c->image, c->cond, c->connex);
        break;
    }
}

/*
 * Runs the grayscale operator on img in place, with the condition image cond
 * (NULL: none); asserts that Pink reports success.
 */
static void gray_apply_cond(p26_image *img, p26_image *cond, gray_function which, int connex,
                            int lambda)
{
    struct xvimage xv_img, xv_cond;
    mu_assert(p26_to_xv(img, &xv_img) == P26_OK, "p26_to_xv failed");
    if (cond != NULL)
        mu_assert(p26_to_xv(cond, &xv_cond) == P26_OK, "p26_to_xv failed");
    gray_call call = {which, &xv_img, cond != NULL ? &xv_cond : NULL, connex, lambda, 0};
    mu_assert(p26_legacy_call(gray_body, &call) == P26_OK, "grayscale call aborted");
    mu_assert_i64_eq(1, call.ret);
}

/* Runs the grayscale operator on img in place, without condition image. */
static void gray_apply(p26_image *img, gray_function which, int connex, int lambda)
{
    gray_apply_cond(img, NULL, which, connex, lambda);
}

/* Allocates a P26_U8 2D image (rows x cols) whose interior (frame excluded) is at level. */
static p26_image *make_framed_plateau(p26_index rows, p26_index cols, uint8_t level)
{
    const p26_index shape[2] = {rows, cols};
    p26_image *img = NULL;
    if (p26_image_alloc(2, shape, P26_U8, &img) != P26_OK)
        abort();
    uint8_t *d = img->data;
    for (p26_index y = 1; y + 1 < rows; y++)
        for (p26_index x = 1; x + 1 < cols; x++)
            d[x + cols * y] = level;
    return img;
}

/* Sets the square [lo, hi) x [lo, hi) of a cols-wide 2D image to level. */
static void fill_square(p26_image *img, p26_index cols, int lo, int hi, uint8_t level)
{
    uint8_t *d = img->data;
    for (int y = lo; y < hi; y++)
        for (int x = lo; x < hi; x++)
            d[x + cols * y] = level;
}

static int count_above(const uint8_t *data, size_t n, int level)
{
    int count = 0;
    for (size_t i = 0; i < n; i++)
        count += (data[i] > level);
    return count;
}

static int max_value(const uint8_t *data, size_t n)
{
    int m = 0;
    for (size_t i = 0; i < n; i++)
        if (data[i] > m)
            m = data[i];
    return m;
}

/* 1 if a <= b at every point (n bytes), 0 otherwise. */
static int is_pointwise_le(const uint8_t *a, const uint8_t *b, size_t n)
{
    for (size_t i = 0; i < n; i++)
        if (a[i] > b[i])
            return 0;
    return 1;
}

/* An 11x11 image: frame at 0, a ring at 200 (square [2, 9) minus the hole [4, 7)). */
static p26_image *make_ring(void)
{
    p26_image *img = make_framed_plateau(11, 11, 0);
    fill_square(img, 11, 2, 9, 200);
    fill_square(img, 11, 4, 7, 0);
    return img;
}

MU_TEST(lhtkern_flattens_a_bump)
{
    p26_image *img = make_framed_plateau(9, 9, 50);
    fill_square(img, 9, 3, 6, 200); /* 3x3 bump */
    const uint8_t *d = img->data;
    mu_assert_i64_eq(9, count_above(d, 81, 50));
    gray_apply(img, GRAY_HTKERN, 4, 0);
    mu_assert_i64_eq(1, count_above(d, 81, 50));
    mu_assert_i64_eq(200, max_value(d, 81)); /* the maximum is kept, with its height */
    p26_image_free(img);
}

MU_TEST(lhthindelta_lowers_but_keeps_hole)
{
    p26_image *img = make_ring();
    p26_image *before = make_ring();
    const uint8_t *d = img->data;
    mu_assert_i64_eq(2, count_components(d, 11, 11, 1, 0, 4));
    gray_apply(img, GRAY_HTHIN, 4, 0);
    mu_assert(is_pointwise_le(d, before->data, 121), "thinning only lowers points");
    mu_assert(memcmp(d, before->data, 121) != 0, "the ring is thinned");
    mu_assert_i64_eq(0, d[5 + 11 * 5]);                        /* the hole stays at 0 */
    mu_assert_i64_eq(2, count_components(d, 11, 11, 1, 0, 4)); /* and separated from the outside */
    p26_image_free(before);
    p26_image_free(img);
}

MU_TEST(lhthickdelta_raises)
{
    p26_image *img = make_ring();
    p26_image *before = make_ring();
    const uint8_t *d = img->data;
    gray_apply(img, GRAY_HTHICK, 4, 0);
    mu_assert(is_pointwise_le(before->data, d, 121), "thickening only raises points");
    mu_assert(memcmp(d, before->data, 121) != 0, "the ring is thickened");
    p26_image_free(before);
    p26_image_free(img);
}

/*
 * llambdakern lowers points starting from the neighbors of the minima that
 * lie strictly above the condition: a minimum at the condition level (the
 * frame at 0) starts nothing. The plateau at 50 is therefore made a minimum,
 * enclosed by a wall at 100 inside the frame.
 */
MU_TEST(llambdakern_removes_low_peak)
{
    p26_image *img = make_framed_plateau(9, 9, 100);
    p26_image *cond = make_framed_plateau(9, 9, 0); /* all 0, as NULL would be */
    fill_square(img, 9, 2, 7, 50);                  /* minimum at 50, wall at 100 */
    uint8_t *d = img->data;
    d[4 + 9 * 4] = 60; /* isolated peak of height 10 */
    gray_apply_cond(img, cond, GRAY_LAMBDAKERN, 4, 20);
    mu_assert_i64_eq(50, d[4 + 9 * 4]); /* the peak is gone */
    mu_assert_i64_eq(0, count_value(d, 81, 60));
    mu_assert_i64_eq(100, max_value(d, 81)); /* the wall, higher than lambda, stays */
    p26_image_free(cond);
    p26_image_free(img);
}

MU_TEST(lhtkern3d_cube_to_point)
{
    const p26_index shape[3] = {7, 7, 7};
    const int lo[3] = {2, 2, 2}, hi[3] = {5, 5, 5}; /* 3x3x3 cube */
    p26_image *img = make_box_image(3, shape, lo, hi);
    uint8_t *d = img->data;
    for (size_t i = 0; i < 343; i++)
        if (d[i])
            d[i] = 200;
    mu_assert_i64_eq(27, count_value(d, 343, 200));
    gray_apply(img, GRAY_HTKERN3D, 6, 0);
    mu_assert_i64_eq(1, count_value(d, 343, 200));
    mu_assert_i64_eq(342, count_value(d, 343, 0));
    p26_image_free(img);
}

/*
 * Smoke tests of the topological watersheds of lwshedtopo.c, run through the
 * abort guard. Pink's watershed works on the maxima: like the Pink commands
 * wshedtopo and watershed without their option i, the tests invert the image
 * (255 - v) before the call and after it, so that the minima are preserved.
 * No frame is added: the component tree handles the image border itself.
 */

typedef enum { WSHED_TOPO, WSHED_BIN } wshed_function;

typedef struct {
    wshed_function which;
    struct xvimage *image;
    struct xvimage *markers; /* lwshedtopobin only */
    int connex;
    int32_t ret;
} wshed_call;

static void wshed_body(void *context)
{
    wshed_call *c = context;
    switch (c->which) {
    case WSHED_TOPO:
        c->ret = lwshedtopo_lwshedtopo(c->image, c->connex);
        break;
    case WSHED_BIN:
        c->ret = lwshedtopobin(c->image, c->markers, c->connex);
        break;
    }
}

static void invert(uint8_t *data, size_t n)
{
    for (size_t i = 0; i < n; i++)
        data[i] = (uint8_t)(255 - data[i]);
}

/*
 * Runs the watershed on img in place, between two inversions (markers: NULL
 * for lwshedtopo_lwshedtopo); asserts that Pink reports success.
 */
static void wshed_apply(p26_image *img, p26_image *markers, wshed_function which, int connex)
{
    struct xvimage xv_img, xv_markers;
    const size_t n = (size_t)(p26_rs(img) * p26_cs(img) * p26_ds(img));
    mu_assert(p26_to_xv(img, &xv_img) == P26_OK, "p26_to_xv failed");
    if (markers != NULL)
        mu_assert(p26_to_xv(markers, &xv_markers) == P26_OK, "p26_to_xv failed");
    wshed_call call = {which, &xv_img, markers != NULL ? &xv_markers : NULL, connex, 0};
    invert(img->data, n);
    mu_assert(p26_legacy_call(wshed_body, &call) == P26_OK, "watershed call aborted");
    mu_assert_i64_eq(1, call.ret);
    invert(img->data, n);
}

#define BASIN_ROWS 7
#define BASIN_COLS 11
#define BASIN_N    (BASIN_ROWS * BASIN_COLS)

/*
 * A 7x11 image at 200 with two basins at 10 (columns 1-3 and 7-9, rows 1-5)
 * joined by a pass at 100 (row 3, columns 4-6).
 */
static p26_image *make_two_basins(void)
{
    const p26_index shape[2] = {BASIN_ROWS, BASIN_COLS};
    p26_image *img = NULL;
    if (p26_image_alloc(2, shape, P26_U8, &img) != P26_OK)
        abort();
    uint8_t *d = img->data;
    memset(d, 200, BASIN_N);
    for (int y = 1; y <= 5; y++)
        for (int x = 1; x <= 3; x++) {
            d[x + BASIN_COLS * y] = 10;
            d[(x + 6) + BASIN_COLS * y] = 10;
        }
    for (int x = 4; x <= 6; x++)
        d[x + BASIN_COLS * 3] = 100;
    return img;
}

/* 1 if every row of the 7x11 image has a pixel equal to value in columns 4-6. */
static int separates_every_row(const uint8_t *d, int value)
{
    for (int y = 0; y < BASIN_ROWS; y++) {
        int found = 0;
        for (int x = 4; x <= 6; x++)
            found |= (d[x + BASIN_COLS * y] == value);
        if (!found)
            return 0;
    }
    return 1;
}

MU_TEST(lwshedtopo_separates_two_basins)
{
    p26_image *img = make_two_basins();
    p26_image *before = make_two_basins();
    const uint8_t *d = img->data;
    wshed_apply(img, NULL, WSHED_TOPO, 4);
    mu_assert(is_pointwise_le(d, before->data, BASIN_N), "the watershed only lowers points");
    /* Two minima at 10, separated by a line at the level of the pass. */
    mu_assert_i64_eq(2, count_components(d, BASIN_COLS, BASIN_ROWS, 1, 10, 4));
    mu_assert_i64_eq(BASIN_N, count_value(d, BASIN_N, 10) + count_value(d, BASIN_N, 100));
    mu_assert(separates_every_row(d, 100), "a line at 100 crosses every row");
    for (int y = 0; y < BASIN_ROWS; y++) /* outside columns 4-6, everything is in a basin */
        for (int x = 0; x < BASIN_COLS; x++)
            if (x < 4 || x > 6)
                mu_assert_i64_eq(10, d[x + BASIN_COLS * y]);
    p26_image_free(before);
    p26_image_free(img);
}

MU_TEST(lwshedtopobin_two_markers)
{
    p26_image *img = make_two_basins();
    const p26_index shape[2] = {BASIN_ROWS, BASIN_COLS};
    p26_image *markers = NULL;
    mu_assert(p26_image_alloc(2, shape, P26_U8, &markers) == P26_OK, "p26_image_alloc failed");
    uint8_t *m = markers->data;
    m[2 + BASIN_COLS * 3] = 255; /* one point in each basin */
    m[8 + BASIN_COLS * 3] = 255;
    const uint8_t *d = img->data;
    wshed_apply(img, markers, WSHED_BIN, 4);
    /* After the inversion: 255 on the divide, 0 in the basins. */
    mu_assert_i64_eq(BASIN_N, count_value(d, BASIN_N, 0) + count_value(d, BASIN_N, 255));
    mu_assert_i64_eq(2, count_components(d, BASIN_COLS, BASIN_ROWS, 1, 0, 4));
    mu_assert(separates_every_row(d, 255), "the divide crosses every row");
    mu_assert_i64_eq(0, d[2 + BASIN_COLS * 3]); /* each marker is in a basin */
    mu_assert_i64_eq(0, d[8 + BASIN_COLS * 3]);
    mu_assert_i64_eq(2, count_value(m, BASIN_N, 255)); /* the markers are not modified */
    p26_image_free(markers);
    p26_image_free(img);
}

/*
 * A component tree with a single node: Pink's LCApreprocess allocated its
 * tables with logn = ceil(log2(1)) = 0 rows and wrote them (heap overflow,
 * seen by make asan). A constant image gives such a tree; so do markers that
 * cover the whole image. This test discriminates only under make asan:
 * without ASan, calloc(0) returns a small block and the overflow goes
 * unnoticed.
 */
MU_TEST(lwshedtopo_single_node_tree)
{
    const p26_index shape[2] = {BASIN_ROWS, BASIN_COLS};
    p26_image *img = NULL, *markers = NULL;
    mu_assert(p26_image_alloc(2, shape, P26_U8, &img) == P26_OK, "p26_image_alloc failed");
    mu_assert(p26_image_alloc(2, shape, P26_U8, &markers) == P26_OK, "p26_image_alloc failed");
    uint8_t *d = img->data;
    memset(d, 77, BASIN_N);
    wshed_apply(img, NULL, WSHED_TOPO, 8);
    mu_assert_i64_eq(BASIN_N, count_value(d, BASIN_N, 77)); /* unchanged */
    memset(markers->data, 1, BASIN_N);
    wshed_apply(img, markers, WSHED_BIN, 4);
    mu_assert_i64_eq(BASIN_N, count_value(d, BASIN_N, 0)); /* one basin, no divide */
    p26_image_free(markers);
    p26_image_free(img);
}

/*
 * Watershed() sized its table Represent (lwshedtopo.c) with the number of
 * nodes of the component tree, but LCApreprocessDepthFirst indexes it by
 * the position of the first visit of a node in the Euler tour, which goes
 * up to 2 k - 2 for k nodes left after compressTree. When few nodes were
 * removed, it wrote past the table (heap overflow). The smallest case: the
 * 1 x 3 image [0 255 85] with connectivity 4 (after the inversion, a root at
 * 0 with two leaves: Euler tour root, leaf, root, leaf, root; the second
 * leaf is first visited at position 3, in a table of 3). Its two minima are
 * kept and the 255 between them is a pass: the image does not change. This
 * test discriminates only under make asan.
 */
MU_TEST(lwshedtopo_lca_tables_fit_the_tree)
{
    const p26_index shape[2] = {1, 3};
    p26_image *img = NULL;
    mu_assert(p26_image_alloc(2, shape, P26_U8, &img) == P26_OK, "p26_image_alloc failed");
    uint8_t *d = img->data;
    d[0] = 0;
    d[1] = 255;
    d[2] = 85;
    wshed_apply(img, NULL, WSHED_TOPO, 4);
    mu_assert_i64_eq(0, d[0]);
    mu_assert_i64_eq(255, d[1]);
    mu_assert_i64_eq(85, d[2]);
    p26_image_free(img);
}

/*
 * ComputeVol (mccomptree.c, computed with every component tree) adds up,
 * over the subtree of each node, area x (level - level of the father), plus
 * the area of the root: about 256 N at most for N points, more than
 * INT32_MAX from N = 2^23 + 1 points on. Pink summed in int32_t (signed
 * overflow, undefined behaviour: make asan stops on it). The tree is built
 * by hand: the one of an image of 2^23 + 1 points, 2^23 of them at 255 and
 * one at 0 (Pink's orientation), too large to build under ASan in a test.
 * pink26 stores a volume above INT32_MAX as INT32_MAX (the watershed never
 * reads the volumes).
 */
int32_t ComputeVol(ctree *CT, int32_t node, int32_t *na1); /* not declared in mccomptree.h */

MU_TEST(compute_vol_saturates_instead_of_overflowing)
{
    const int32_t high_points = INT32_C(1) << 23;
    soncell son_cell = {1, NULL};
    ctreenode nodes[2] = {{0}, {0}};
    nodes[0].data = 0; /* the root: every point */
    nodes[0].father = -1;
    nodes[0].nbsons = 1;
    nodes[0].area = high_points + 1;
    nodes[0].sonlist = nodes[0].lastson = &son_cell;
    nodes[1].data = 255; /* its son: the points at 255 */
    nodes[1].father = 0;
    nodes[1].nbsons = 0;
    nodes[1].area = high_points;
    ctree tree = {0};
    tree.nbnodes = 2;
    tree.root = 0;
    tree.tabnodes = nodes;
    int32_t volumes[2] = {0, 0};
    mu_assert_i64_eq(INT32_MAX, ComputeVol(&tree, 0, volumes));
    mu_assert_i64_eq((int64_t)high_points * 255, volumes[1]);
    mu_assert_i64_eq(INT32_MAX, volumes[0]); /* exact value: 2^31 + 1 */
}

/*
 * Smoke tests of the point selectors of lseltopo.c (lptend, lptcurve,
 * lptjunction), run through the abort guard. They work in place: a selected
 * point becomes 255, every other point 0. Pink never selects a border point,
 * so every object stays inside a 1-pixel frame of background.
 */

typedef enum { SELECT_END, SELECT_CURVE, SELECT_JUNCTION } select_function;

typedef struct {
    select_function which;
    struct xvimage *image;
    int connex;
    int32_t ret;
} select_call;

static void select_body(void *context)
{
    select_call *c = context;
    switch (c->which) {
    case SELECT_END:
        c->ret = lptend(c->image, c->connex);
        break;
    case SELECT_CURVE:
        c->ret = lptcurve(c->image, c->connex);
        break;
    case SELECT_JUNCTION:
        c->ret = lptjunction(c->image, c->connex);
        break;
    }
}

/* Runs the selector on img in place; asserts that Pink reports success. */
static void select_points(p26_image *img, select_function which, int connex)
{
    struct xvimage xv_img;
    mu_assert(p26_to_xv(img, &xv_img) == P26_OK, "p26_to_xv failed");
    select_call call = {which, &xv_img, connex, 0};
    mu_assert(p26_legacy_call(select_body, &call) == P26_OK, "selector call aborted");
    mu_assert_i64_eq(1, call.ret);
}

/* A 3x9 image: the horizontal segment of 7 pixels of row 1, columns 1 to 7. */
static p26_image *make_segment(void)
{
    const p26_index shape[2] = {3, 9};
    const int lo[3] = {1, 1, 0}, hi[3] = {8, 2, 1};
    return make_box_image(2, shape, lo, hi);
}

MU_TEST(lptend_marks_the_two_ends_of_a_segment)
{
    p26_image *img = make_segment();
    const uint8_t *d = img->data;
    select_points(img, SELECT_END, 8);
    mu_assert_i64_eq(2, count_value(d, 27, 255));
    mu_assert_i64_eq(25, count_value(d, 27, 0));
    mu_assert_i64_eq(255, d[1 + 9 * 1]);
    mu_assert_i64_eq(255, d[7 + 9 * 1]);
    p26_image_free(img);
}

MU_TEST(lptcurve_marks_the_inside_of_a_segment)
{
    p26_image *img = make_segment();
    const uint8_t *d = img->data;
    select_points(img, SELECT_CURVE, 8);
    mu_assert_i64_eq(5, count_value(d, 27, 255));
    mu_assert_i64_eq(22, count_value(d, 27, 0));
    for (int x = 2; x <= 6; x++)
        mu_assert_i64_eq(255, d[x + 9 * 1]);
    p26_image_free(img);
}

MU_TEST(lptjunction_marks_the_centre_of_a_cross)
{
    /* 7x7 image: row 3 and column 3, from 1 to 5, cross at (3, 3). */
    const p26_index shape[2] = {7, 7};
    const int lo[3] = {1, 3, 0}, hi[3] = {6, 4, 1};
    p26_image *img = make_box_image(2, shape, lo, hi);
    uint8_t *d = img->data;
    for (int y = 1; y <= 5; y++)
        d[3 + 7 * y] = 255;
    mu_assert_i64_eq(9, count_value(d, 49, 255));
    select_points(img, SELECT_JUNCTION, 4);
    mu_assert_i64_eq(1, count_value(d, 49, 255));
    mu_assert_i64_eq(48, count_value(d, 49, 0));
    mu_assert_i64_eq(255, d[3 + 7 * 3]);
    p26_image_free(img);
}

MU_TEST(lptend_3d_segment)
{
    /* 3x3x7 volume (depth, rows, columns): the segment x = 1 to 5 at y = z = 1. */
    const p26_index shape[3] = {3, 3, 7};
    const int lo[3] = {1, 1, 1}, hi[3] = {6, 2, 2};
    p26_image *img = make_box_image(3, shape, lo, hi);
    const uint8_t *d = img->data;
    select_points(img, SELECT_END, 26);
    mu_assert_i64_eq(2, count_value(d, 63, 255));
    mu_assert_i64_eq(61, count_value(d, 63, 0));
    mu_assert_i64_eq(255, d[1 + 7 * (1 + 3 * 1)]);
    mu_assert_i64_eq(255, d[5 + 7 * (1 + 3 * 1)]);
    p26_image_free(img);
}

MU_TEST_SUITE(suite)
{
    MU_RUN_TEST(lifo_push_pop_order);
    MU_RUN_TEST(lifo_pop_on_empty_returns_internal_error);
    MU_RUN_TEST(fifo_push_pop_order);
    MU_RUN_TEST(fifo_pop_on_empty_returns_internal_error);
    MU_RUN_TEST(fifo_push_on_full_returns_internal_error);
    MU_RUN_TEST(liste_push_pop_order);
    MU_RUN_TEST(liste_misuse_returns_internal_error);
    MU_RUN_TEST(rlifo_push_pop_order_and_growth);
    MU_RUN_TEST(rlifo_pop_on_empty_returns_internal_error);
    MU_RUN_TEST(rbt_pop_min_matches_sorted_order);
    MU_RUN_TEST(rbt_search_finds_inserted_key);
    MU_RUN_TEST(indics_set_and_unset);
    MU_RUN_TEST(indics_are_thread_local);
    MU_RUN_TEST(geo_distances_and_determinants);
    MU_RUN_TEST(top8_isolated_point);
    MU_RUN_TEST(top8_simple_corner);
    MU_RUN_TEST(top4_vs_top8_on_diagonal_pair);
    MU_RUN_TEST(simple8_equals_t_tb_one);
    MU_RUN_TEST(top26_isolated_voxel);
    MU_RUN_TEST(top6_and_top26_full_cube_interior);
    MU_RUN_TEST(simple26_face_voxel);
    MU_RUN_TEST(top_without_init_returns_internal_error);
    MU_RUN_TEST(termine_twice_is_harmless);
    MU_RUN_TEST(two_threads_compute_independently);
    MU_RUN_TEST(lskelubp_on_square_gives_one_point);
    MU_RUN_TEST(lskelubp3d_on_cube_gives_one_voxel);
    MU_RUN_TEST(lskelcurv_keeps_segment_ends);
    MU_RUN_TEST(lskelcurv_with_uint8_priority_aborts);
    MU_RUN_TEST(lskelMK2_square_keeps_symmetric_core);
    MU_RUN_TEST(lskelNK2b_square_gives_one_point);
    MU_RUN_TEST(lskelMK3_cube_is_small_and_connected);
    MU_RUN_TEST(lskelzhangwang_on_bar_is_thin);
    MU_RUN_TEST(lhtkern_flattens_a_bump);
    MU_RUN_TEST(lhthindelta_lowers_but_keeps_hole);
    MU_RUN_TEST(lhthickdelta_raises);
    MU_RUN_TEST(llambdakern_removes_low_peak);
    MU_RUN_TEST(lhtkern3d_cube_to_point);
    MU_RUN_TEST(lwshedtopo_separates_two_basins);
    MU_RUN_TEST(lwshedtopobin_two_markers);
    MU_RUN_TEST(lwshedtopo_single_node_tree);
    MU_RUN_TEST(lwshedtopo_lca_tables_fit_the_tree);
    MU_RUN_TEST(compute_vol_saturates_instead_of_overflowing);
    MU_RUN_TEST(lptend_marks_the_two_ends_of_a_segment);
    MU_RUN_TEST(lptcurve_marks_the_inside_of_a_segment);
    MU_RUN_TEST(lptjunction_marks_the_centre_of_a_cross);
    MU_RUN_TEST(lptend_3d_segment);
}

int main(void)
{
    MU_RUN_SUITE(suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

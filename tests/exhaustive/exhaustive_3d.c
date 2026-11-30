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
 * Exhaustive 3D check: for each of the 2^26 neighborhoods of a voxel (the
 * 26 neighbors being each in X or in X-bar) and each object connectivity (6
 * and 26), the library's T and T-bar must equal those of the independent
 * reference (tests/support/reference_topology.c, written from Bertrand's
 * definitions, sharing no code with Pink). Built by `make exhaustive`.
 *
 * The library side is the private entry point topology_numbers_3d_in_cube(),
 * which reuses Pink's tables across calls. Pink's tables are thread-local, so
 * the range of masks is split between threads that each build their own.
 *
 * Usage: exhaustive_3d [threads]   (default: one thread per online CPU)
 *
 * Mask encoding: bit b of the mask is cell b of the cube if b < 13 and cell
 * b + 1 otherwise (the center, cell 13, is not part of the mask and is left
 * background). Cell layout: index = (dz + 1) * 9 + (dy + 1) * 3 + (dx + 1).
 *
 * Exit status: 0 if every configuration agrees, 1 at the first disagreement
 * (the 26-bit mask is printed), 2 on a usage or internal error.
 */

#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>
#include <pink26/status.h>
#include "reference_topology.h"
#include "topology_internal.h"

enum {
    NEIGHBOR_BITS = 26,
    CONNECTIVITY_COUNT = 2,
    MAX_THREADS = 256,
    /* A worker looks at the shared stop flag once per this many masks. */
    STOP_CHECK_INTERVAL = 4096
};

static const int connectivities[CONNECTIVITY_COUNT] = {6, 26};

/* Mask range [first, last) of one worker, and what it found. */
typedef struct {
    uint32_t first;
    uint32_t last;
    uint64_t simple_count[CONNECTIVITY_COUNT]; /* points with T = T-bar = 1 */
    int failed;                                /* 1 if a disagreement was found */
    uint32_t bad_mask;
    int bad_connectivity;
    int library_t, library_tbar, reference_t, reference_tbar;
    int internal_error; /* 1 if the library reported an error */
} worker_result;

/* Set by the first worker that finds a disagreement; the others stop early. */
static atomic_int stop_requested;

/* Fills the 27 cells of the cube from a 26-bit mask (center = background). */
static void cube_from_mask(uint32_t mask, uint8_t cube[TOPOLOGY_CUBE_CELLS])
{
    for (int bit = 0; bit < NEIGHBOR_BITS; bit++)
        cube[bit < TOPOLOGY_CUBE_CENTER ? bit : bit + 1] = (mask >> bit) & 1u;
    cube[TOPOLOGY_CUBE_CENTER] = 0;
}

/* Compares library and reference on one cube; records a disagreement in result. */
static void check_cube(const uint8_t cube[TOPOLOGY_CUBE_CELLS], uint32_t mask, int k,
                       worker_result *result)
{
    int t = -1;
    int tbar = -1;
    int t_ref = -2;
    int tbar_ref = -2;
    if (topology_numbers_3d_in_cube(cube, connectivities[k], &t, &tbar) != P26_OK) {
        result->internal_error = 1;
        result->failed = 1;
        result->bad_mask = mask;
        result->bad_connectivity = connectivities[k];
        return;
    }
    reference_numbers_3d(cube, connectivities[k], &t_ref, &tbar_ref);
    result->simple_count[k] += t == 1 && tbar == 1;
    if (t != t_ref || tbar != tbar_ref) {
        result->failed = 1;
        result->bad_mask = mask;
        result->bad_connectivity = connectivities[k];
        result->library_t = t;
        result->library_tbar = tbar;
        result->reference_t = t_ref;
        result->reference_tbar = tbar_ref;
    }
}

static void *run_worker(void *argument)
{
    worker_result *result = (worker_result *)argument;
    if (topology_cube_begin() != P26_OK) {
        result->failed = 1;
        result->internal_error = 1;
        return NULL;
    }
    uint8_t cube[TOPOLOGY_CUBE_CELLS];
    for (uint32_t mask = result->first; mask < result->last && !result->failed; mask++) {
        if (mask % STOP_CHECK_INTERVAL == 0 && atomic_load(&stop_requested))
            break;
        cube_from_mask(mask, cube);
        for (int k = 0; k < CONNECTIVITY_COUNT && !result->failed; k++)
            check_cube(cube, mask, k, result);
    }
    if (result->failed)
        atomic_store(&stop_requested, 1);
    topology_cube_end();
    return NULL;
}

static double seconds_now(void)
{
    struct timespec now;
    clock_gettime(CLOCK_MONOTONIC, &now);
    return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
}

/* Number of workers: the command-line value, else one per online CPU. */
static int thread_count(int argc, char **argv)
{
    long requested = 1;
    if (argc > 1)
        requested = strtol(argv[1], NULL, 10);
#ifdef _SC_NPROCESSORS_ONLN
    else
        requested = sysconf(_SC_NPROCESSORS_ONLN);
#endif
    if (requested < 1)
        requested = 1;
    if (requested > MAX_THREADS)
        requested = MAX_THREADS;
    return (int)requested;
}

/* Prints the first disagreement (smallest mask) and returns 1, or 0 if none. */
static int report_failure(const worker_result *results, int threads)
{
    const worker_result *worst = NULL;
    for (int i = 0; i < threads; i++)
        if (results[i].failed && (worst == NULL || results[i].bad_mask < worst->bad_mask))
            worst = &results[i];
    if (worst == NULL)
        return 0;
    if (worst->internal_error) {
        fprintf(stderr, "library error at mask 0x%07" PRIx32 " (connectivity %d)\n",
                worst->bad_mask, worst->bad_connectivity);
        return 2;
    }
    printf("MISMATCH at mask 0x%07" PRIx32 " (26-bit), object connectivity %d:\n", worst->bad_mask,
           worst->bad_connectivity);
    printf("  library:   T = %d, T-bar = %d\n", worst->library_t, worst->library_tbar);
    printf("  reference: T = %d, T-bar = %d\n", worst->reference_t, worst->reference_tbar);
    return 1;
}

int main(int argc, char **argv)
{
    const int threads = thread_count(argc, argv);
    const uint64_t total = (uint64_t)1 << NEIGHBOR_BITS;
    worker_result results[MAX_THREADS] = {{0}};
    pthread_t handles[MAX_THREADS];
    int started[MAX_THREADS] = {0};

    printf("exhaustive 3D: %" PRIu64 " configurations x 2 connectivities, %d thread(s)\n", total,
           threads);
    const double start = seconds_now();
    for (int i = 0; i < threads; i++) {
        results[i].first = (uint32_t)(total * (uint64_t)i / (uint64_t)threads);
        results[i].last = (uint32_t)(total * (uint64_t)(i + 1) / (uint64_t)threads);
        started[i] = pthread_create(&handles[i], NULL, run_worker, &results[i]) == 0;
        if (!started[i]) {
            fprintf(stderr, "cannot start thread %d\n", i);
            atomic_store(&stop_requested, 1);
            return 2;
        }
    }
    for (int i = 0; i < threads; i++)
        pthread_join(handles[i], NULL);
    const double elapsed = seconds_now() - start;

    const int failure = report_failure(results, threads);
    if (failure != 0)
        return failure;

    for (int k = 0; k < CONNECTIVITY_COUNT; k++) {
        uint64_t simple = 0;
        for (int i = 0; i < threads; i++)
            simple += results[i].simple_count[k];
        printf("connectivity %2d: %" PRIu64 " simple configurations of %" PRIu64 " (center in X)\n",
               connectivities[k], simple, total);
    }
    printf("all configurations agree with the reference; %.1f s\n", elapsed);
    return 0;
}

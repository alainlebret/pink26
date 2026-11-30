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
 * Unit tests of the abort hook for admitted Pink code (legacy_guard.h).
 *
 * p26_legacy_call() is tested first: it is the only way pink26 code enters
 * legacy code. The low-level p26_legacy_enter / P26_LEGACY_TRY /
 * p26_legacy_leave it is built on are tested after it; only these tests and
 * p26_legacy_call() itself use them.
 */

#include <string.h>
#include "p26_test_helpers.h"
#include "legacy_guard.h"
#include <pink26/status.h>

/* Stands for a legacy Pink function that used to call exit(). */
static void legacy_function_that_aborts(void)
{
    P26_LEGACY_ABORT("boom");
}

/* Context of the bodies below: what the body did before returning or aborting. */
typedef struct {
    int started;
    int finished;
} call_record;

/* Body that returns normally. */
static void body_that_finishes(void *context)
{
    call_record *record = context;
    record->started = 1;
    record->finished = 1;
}

/* Body that aborts half-way, as legacy code calling P26_LEGACY_ABORT does. */
static void body_that_aborts(void *context)
{
    call_record *record = context;
    record->started = 1;
    legacy_function_that_aborts();
    record->finished = 1;
}

/* Body that runs a nested p26_legacy_call() whose body aborts, then finishes. */
static void body_with_nested_abort(void *context)
{
    call_record *record = context;
    call_record inner = {0, 0};
    record->started = 1;
    if (p26_legacy_call(body_that_aborts, &inner) == P26_E_INTERNAL && inner.started)
        record->finished = 1;
}

MU_TEST(call_returns_ok_when_the_body_finishes)
{
    call_record record = {0, 0};
    mu_assert_status(P26_OK, p26_legacy_call(body_that_finishes, &record));
    mu_assert_i64_eq(1, record.started);
    mu_assert_i64_eq(1, record.finished);
}

MU_TEST(call_returns_internal_error_when_the_body_aborts)
{
    call_record record = {0, 0};
    p26_clear_error();
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(body_that_aborts, &record));
    mu_assert_i64_eq(1, record.started);
    mu_assert_i64_eq(0, record.finished);
    mu_assert(strstr(p26_last_error(), "boom") != NULL, "message must contain boom");
}

MU_TEST(nested_call_catches_its_own_abort)
{
    call_record record = {0, 0};
    mu_assert_status(P26_OK, p26_legacy_call(body_with_nested_abort, &record));
    mu_assert_i64_eq(1, record.finished);
    /* Both guards are gone: a new call still catches an abort. */
    call_record after = {0, 0};
    mu_assert_status(P26_E_INTERNAL, p26_legacy_call(body_that_aborts, &after));
}

MU_TEST(abort_returns_to_guard_with_internal_status)
{
    p26_legacy_guard guard;
    volatile int reached_after_abort = 0;
    p26_status status = P26_OK;

    p26_clear_error();
    p26_legacy_enter(&guard);
    if (P26_LEGACY_TRY(&guard) == 0) {
        legacy_function_that_aborts();
        reached_after_abort = 1;
    } else {
        status = P26_E_INTERNAL;
    }
    p26_legacy_leave(&guard);

    mu_assert_status(P26_E_INTERNAL, status);
    mu_assert_i64_eq(0, reached_after_abort);
    mu_assert(strstr(p26_last_error(), "boom") != NULL, "message must contain boom");
    mu_assert(strstr(p26_last_error(), "test_legacy_guard.c") != NULL,
              "message must contain the file name");
}

MU_TEST(normal_path_does_not_jump)
{
    p26_legacy_guard guard;
    int jumped = 0;
    int finished = 0;

    p26_legacy_enter(&guard);
    if (P26_LEGACY_TRY(&guard) == 0) {
        finished = 1;
    } else {
        jumped = 1;
    }
    p26_legacy_leave(&guard);

    mu_assert_i64_eq(0, jumped);
    mu_assert_i64_eq(1, finished);
}

MU_TEST(nested_guards_restore_outer_target)
{
    p26_legacy_guard outer;
    p26_legacy_guard inner;
    volatile int inner_caught = 0;
    volatile int outer_caught = 0;

    p26_legacy_enter(&outer);
    if (P26_LEGACY_TRY(&outer) == 0) {
        p26_legacy_enter(&inner);
        if (P26_LEGACY_TRY(&inner) == 0) {
            legacy_function_that_aborts();
        } else {
            inner_caught = 1;
        }
        p26_legacy_leave(&inner);
        /* The inner guard is gone: a new abort must reach the outer one. */
        legacy_function_that_aborts();
    } else {
        outer_caught = 1;
    }
    p26_legacy_leave(&outer);

    mu_assert_i64_eq(1, inner_caught);
    mu_assert_i64_eq(1, outer_caught);
}

MU_TEST(leaving_all_guards_empties_the_stack)
{
    p26_legacy_guard outer;
    p26_legacy_guard inner;
    p26_legacy_guard fresh;
    volatile int caught_by_fresh = 0;

    p26_legacy_enter(&outer);
    p26_legacy_enter(&inner);
    p26_legacy_leave(&inner);
    p26_legacy_leave(&outer);

    /* Nothing stale is left: a new guard receives the abort. */
    p26_legacy_enter(&fresh);
    if (P26_LEGACY_TRY(&fresh) == 0) {
        legacy_function_that_aborts();
    } else {
        caught_by_fresh = 1;
    }
    p26_legacy_leave(&fresh);

    mu_assert_i64_eq(1, caught_by_fresh);
    mu_assert(fresh.previous == NULL, "stack must be empty before the fresh guard");
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(call_returns_ok_when_the_body_finishes);
    MU_RUN_TEST(call_returns_internal_error_when_the_body_aborts);
    MU_RUN_TEST(nested_call_catches_its_own_abort);
    MU_RUN_TEST(abort_returns_to_guard_with_internal_status);
    MU_RUN_TEST(normal_path_does_not_jump);
    MU_RUN_TEST(nested_guards_restore_outer_target);
    MU_RUN_TEST(leaving_all_guards_empties_the_stack);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

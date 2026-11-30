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
 * Abort hook for admitted Pink code (see legacy_guard.h).
 */

#include <assert.h>
#include <stdlib.h>
#include <pink26/status.h>
#include "legacy_guard.h"

/* Innermost registered guard of this thread, NULL outside any guard. Like
   the error buffer, it is thread-local: a per-thread control channel, not
   shared state. */
static P26_THREAD_LOCAL p26_legacy_guard *current_guard = NULL;

void p26_legacy_enter(p26_legacy_guard *guard)
{
    guard->previous = current_guard;
    current_guard = guard;
}

void p26_legacy_leave(p26_legacy_guard *guard)
{
    /* Internal invariant: guards are left innermost first, exactly once. */
    assert(current_guard == guard);
    current_guard = guard->previous;
}

p26_status p26_legacy_call(void (*body)(void *context), void *context)
{
    assert(body != NULL); /* internal invariant: callers pass a static function */
    p26_legacy_guard guard;
    p26_legacy_enter(&guard);
    if (P26_LEGACY_TRY(&guard) != 0) {
        /* Back from an abort: the message is already recorded. */
        p26_legacy_leave(&guard);
        return P26_E_INTERNAL;
    }
    body(context);
    p26_legacy_leave(&guard);
    return P26_OK;
}

void p26_legacy_abort(const char *file, int line, const char *message)
{
    p26_fail(P26_E_INTERNAL, "legacy Pink code aborted at %s:%d: %s", file, line, message);
    if (current_guard == NULL) {
        /* Programming error of the pink26 layer: legacy code ran unguarded.
           The message above says why; nothing can recover. */
        abort();
    }
    longjmp(current_guard->env, 1);
}

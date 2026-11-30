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
 * Abort hook for admitted Pink code (private to the library).
 *
 * Pink's C code calls exit() when it meets an impossible situation. A library
 * must not kill its host process (a Python interpreter, for instance), so the
 * admitted modules call P26_LEGACY_ABORT instead. It returns control to the
 * pink26 wrapper that called the legacy code, which then reports
 * P26_E_INTERNAL to its own caller.
 *
 * Usage: p26_legacy_call() is THE way pink26 code enters legacy code. Put
 * the legacy work in a small static "body" function that receives its
 * arguments and results through a context struct:
 *
 *     typedef struct {
 *         const uint8_t *image; // argument
 *         int32_t count;        // result
 *     } count_context;
 *
 *     static void count_body(void *context)
 *     {
 *         count_context *c = context;
 *         c->count = legacy_pink_count(c->image); // may call P26_LEGACY_ABORT
 *     }
 *
 *     // In the pink26 function:
 *     uint8_t *image = allocate(...);           // 1. allocate before the call
 *     count_context context = {image, 0};
 *     p26_status status = p26_legacy_call(count_body, &context);
 *     free(image);                              // 2. release on both paths
 *     if (status != P26_OK)                     // 3. P26_E_INTERNAL, message
 *         return status;                        //    already recorded
 *     use(context.count);                       // 4. results only on P26_OK
 *
 * Why a body function: an abort is a longjmp() back to the setjmp() inside
 * p26_legacy_call(). By C11 7.13.2.1, a local variable of the function that
 * called setjmp() is indeterminate after the jump if it was modified in
 * between and is not volatile (gcc reports it with -Wclobbered).
 * p26_legacy_call() modifies no local variable after its setjmp(), and the
 * jump never lands in the caller's frame: the caller cannot break that rule,
 * nor forget to unregister the guard.
 *
 * Resources that legacy code allocates itself and abandons when it aborts are
 * leaked; that is why admitted modules must not allocate memory that outlives
 * an abort. On an abort, the context holds whatever the body wrote before
 * aborting: do not read its results.
 *
 * Low level (p26_legacy_enter, P26_LEGACY_TRY, p26_legacy_leave): used only by
 * p26_legacy_call() and by the tests of this hook (tests/c/test_legacy_guard.c).
 * Their contract, for that code only:
 *   - no return, goto or break may leave the region between p26_legacy_enter
 *     and p26_legacy_leave: that would leave a dangling guard that a later
 *     abort jumps into (undefined behavior);
 *   - call p26_legacy_leave exactly once per p26_legacy_enter, on both paths,
 *     innermost guard first (p26_legacy_leave asserts this order);
 *   - P26_LEGACY_TRY is setjmp, so only the forms of C11 7.13.1.1 are valid:
 *       if (P26_LEGACY_TRY(&g) == 0)    if (P26_LEGACY_TRY(&g))
 *       switch (P26_LEGACY_TRY(&g))
 *     Forbidden: `int r = P26_LEGACY_TRY(&g);` and comma expressions;
 *   - locals modified after P26_LEGACY_TRY and read after an abort must be
 *     volatile (C11 7.13.2.1, above).
 *
 * The stack of jump targets is thread-local: threads never see each other's
 * guards, and guards nest (leaving an inner guard restores the outer one).
 */

#ifndef PINK26_INTERNAL_LEGACY_GUARD_H
#define PINK26_INTERNAL_LEGACY_GUARD_H

#include <setjmp.h>
#include <pink26/status.h>

/* Portability switch: the function never returns to its caller. */
#if defined(_MSC_VER)
#define P26_NORETURN __declspec(noreturn)
#else
#define P26_NORETURN _Noreturn
#endif

/**
 * Runs body(context) so that an abort of the legacy code it calls returns
 * here instead of ending the process.
 *
 * Guards nest: a body may itself call p26_legacy_call(); an abort returns to
 * the innermost call.
 *
 * @param body    Function that calls the legacy code; not NULL.
 * @param context Passed to body unchanged; holds its arguments and results.
 * @return P26_OK if body returned normally; P26_E_INTERNAL if the legacy code
 *         aborted (P26_LEGACY_ABORT), with its message in p26_last_error().
 */
p26_status p26_legacy_call(void (*body)(void *context), void *context);

/** One registered jump target; lives on the stack of p26_legacy_call(). */
typedef struct p26_legacy_guard {
    jmp_buf env;                       /**< Jump target. */
    struct p26_legacy_guard *previous; /**< Outer guard, restored by p26_legacy_leave. */
} p26_legacy_guard;

/**
 * Marks the point to which an abort of legacy code returns.
 *
 * Evaluates to 0 on the first pass and to non-zero after an abort. It must be
 * used directly as an `if` or `switch` condition (C11 7.13.1.1), and only
 * after p26_legacy_enter() on the same guard.
 */
#define P26_LEGACY_TRY(guard) setjmp((guard)->env)

/**
 * Registers @p guard as the jump target of the calling thread. The previous
 * target is kept in the guard and restored by p26_legacy_leave().
 */
void p26_legacy_enter(p26_legacy_guard *guard);

/**
 * Unregisters @p guard and makes its outer guard the current target again.
 * Call it on both paths (normal and after an abort); it is harmless to call
 * it after an abort.
 */
void p26_legacy_leave(p26_legacy_guard *guard);

/**
 * Aborts legacy code: records P26_E_INTERNAL with the message, then jumps to
 * the current guard of the calling thread.
 *
 * With no guard registered, the pink26 layer has a programming bug. The
 * message is recorded and abort() is called: this is the only abort() of the
 * library, a safeguard against that bug, never reachable from user input.
 *
 * @param file Source file of the call (use P26_LEGACY_ABORT).
 * @param line Source line of the call.
 * @param message What went wrong, in the words of the original Pink code.
 */
P26_NORETURN void p26_legacy_abort(const char *file, int line, const char *message);

/** Aborts legacy code, recording the call site; see p26_legacy_abort(). */
#define P26_LEGACY_ABORT(message) p26_legacy_abort(__FILE__, __LINE__, (message))

#endif /* PINK26_INTERNAL_LEGACY_GUARD_H */

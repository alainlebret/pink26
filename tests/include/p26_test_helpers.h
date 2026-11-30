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
 * Helpers on top of minunit (tests/include/minunit.h, vendored unmodified):
 * only what minunit lacks.
 *
 * Vendored minunit: siu/minunit commit 33e588452f52a2c79cf2fea363af676e1383c2b6
 * (master of 2026-11-14), fetched 2026-11-24.
 *
 * Usage in a test file:
 *
 *     MU_TEST(read_rejects_truncated_data) { mu_assert_status(P26_E_FORMAT, ...); }
 *     MU_TEST_SUITE(suite) { MU_RUN_TEST(read_rejects_truncated_data); }
 *     int main(void) { MU_RUN_SUITE(suite); MU_REPORT(); return P26_TEST_EXIT_CODE; }
 *
 * Every mu_assert_* macro stops the current test at its first failure (it
 * returns from the test function), so use them in the MU_TEST function
 * itself, not in a helper function. A MU_TEST that is not listed in a
 * MU_RUN_TEST is a static function nobody calls: -Wunused-function with
 * -Werror then breaks the build, so a forgotten test cannot go unnoticed.
 *
 * Strict -std=c11 hides clock_gettime(), which minunit uses for its timers:
 * the Makefile compiles tests with -D_POSIX_C_SOURCE=200809L.
 */

#ifndef P26_TEST_HELPERS_H
#define P26_TEST_HELPERS_H

#include <inttypes.h>
#include <locale.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "minunit.h"
#include <pink26/status.h>

/*
 * Exit code of a test program: 1 if any test failed, else 0. minunit's own
 * MU_EXIT_CODE is the failure count, which wraps to 0 (success) when the
 * count is a multiple of 256: mains must return this macro instead.
 */
#define P26_TEST_EXIT_CODE (MU_EXIT_CODE != 0)

/*
 * Counts one assertion and checks that a status equals the expected one.
 * Returns 1 when they differ, after recording in the message minunit prints
 * both status names and the last error message of the library.
 *
 * The comparison lives in this function so that mu_assert_status declares no
 * local variable: a test that calls setjmp (tests/c/test_legacy_guard.c) can
 * use it without a variable that longjmp might clobber (C11 7.13.2.1, gcc
 * -Wclobbered).
 */
static inline int p26_test_status_differs(const char *test, const char *file, int line,
                                          p26_status expected, p26_status actual)
{
    minunit_assert++;
    if (expected == actual) {
        printf(".");
        return 0;
    }
    (void)snprintf(minunit_last_message, MINUNIT_MESSAGE_LEN,
                   "%s failed:\n\t%s:%d: %s expected but was %s (last error: \"%s\")", test, file,
                   line, p26_status_name(expected), p26_status_name(actual), p26_last_error());
    return 1;
}

/* Asserts that a p26_status equals the expected one (names printed on failure). */
#define mu_assert_status(expected, actual)                                                         \
    do {                                                                                           \
        if (p26_test_status_differs(__func__, __FILE__, __LINE__, (expected), (actual))) {         \
            minunit_status = 1;                                                                    \
            return;                                                                                \
        }                                                                                          \
    } while (0)

/* Asserts that two integers are equal as 64-bit values (mu_assert_int_eq truncates to int). */
#define mu_assert_i64_eq(expected, actual)                                                         \
    do {                                                                                           \
        const int64_t p26_tmp_expected = (int64_t)(expected);                                      \
        const int64_t p26_tmp_actual = (int64_t)(actual);                                          \
        minunit_assert++;                                                                          \
        if (p26_tmp_expected != p26_tmp_actual) {                                                  \
            (void)snprintf(minunit_last_message, MINUNIT_MESSAGE_LEN,                              \
                           "%s failed:\n\t%s:%d: %" PRId64 " expected but was %" PRId64, __func__, \
                           __FILE__, __LINE__, p26_tmp_expected, p26_tmp_actual);                  \
            minunit_status = 1;                                                                    \
            return;                                                                                \
        }                                                                                          \
        printf(".");                                                                               \
    } while (0)

/*
 * Switches LC_NUMERIC to a locale whose decimal point is a comma (French or
 * German), to check that number conversions ignore the process locale.
 * saved receives the previous locale name, to restore with
 * setlocale(LC_NUMERIC, saved). Returns 1 on success; 0 when the system has
 * no such locale (the locale is then unchanged and the caller skips).
 */
static inline int p26_test_use_comma_locale(char *saved, size_t saved_size)
{
    static const char *const names[] = {"fr_FR.UTF-8", "fr_FR.utf8", "de_DE.UTF-8"};
    const char *current = setlocale(LC_NUMERIC, NULL);
    snprintf(saved, saved_size, "%s", current ? current : "C");
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++) {
        if (setlocale(LC_NUMERIC, names[i])) {
            char text[32];
            snprintf(text, sizeof text, "%.1f", 0.5);
            if (text[1] == ',')
                return 1;
        }
    }
    setlocale(LC_NUMERIC, saved);
    printf("(skip: no comma locale available) ");
    return 0;
}

#endif /* P26_TEST_HELPERS_H */

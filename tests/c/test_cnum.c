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
 * Unit tests of locale-independent number conversion (src/include/cnum.h).
 */

#include <locale.h>
#include "cnum.h"
#include "p26_test_helpers.h"

MU_TEST(converts_in_c_locale_and_end_is_idempotent)
{
    p26_cnum numeric_ctx;
    mu_assert_status(P26_OK, p26_cnum_begin(&numeric_ctx));
    char *end;
    double value = p26_cnum_strtod(&numeric_ctx, "0.5x", &end);
    mu_check(value == 0.5);
    mu_assert_i64_eq('x', *end);
    char text[P26_G17_BUFFER_SIZE];
    mu_assert(p26_cnum_format_g17(&numeric_ctx, text, sizeof text, 0.5) > 0,
              "formatting 0.5 should write at least one character");
    mu_assert_string_eq("0.5", text);
    p26_cnum_end(&numeric_ctx);
    p26_cnum_end(&numeric_ctx);
}

MU_TEST(ignores_comma_process_locale)
{
    char saved[128];
    int have_comma_locale = p26_test_use_comma_locale(saved, sizeof saved);
    p26_cnum numeric_ctx;
    mu_assert_status(P26_OK, p26_cnum_begin(&numeric_ctx));
    char *end;
    mu_check(p26_cnum_strtod(&numeric_ctx, "0.5", &end) == 0.5);
    mu_assert_i64_eq('\0', *end);
    /* A comma must not be taken for a decimal point. */
    mu_check(p26_cnum_strtod(&numeric_ctx, "0,5", &end) == 0.0);
    mu_assert_i64_eq(',', *end);
    char text[P26_G17_BUFFER_SIZE];
    mu_assert(p26_cnum_format_g17(&numeric_ctx, text, sizeof text, 0.5) > 0,
              "formatting 0.5 should write at least one character");
    mu_assert_string_eq("0.5", text);
    mu_assert(p26_cnum_format_g17(&numeric_ctx, text, sizeof text, -2.25) > 0,
              "formatting -2.25 should write at least one character");
    mu_assert_string_eq("-2.25", text);
    /* %.17g round-trips exactly, even for 0.1, which has no exact binary form. */
    double x = 0.1;
    mu_assert(p26_cnum_format_g17(&numeric_ctx, text, sizeof text, x) > 0,
              "formatting 0.1 should write at least one character");
    mu_check(p26_cnum_strtod(&numeric_ctx, text, &end) == x);
    p26_cnum_end(&numeric_ctx);
    /* The conversions must not have changed the process locale. */
    if (have_comma_locale)
        mu_assert(strcmp(setlocale(LC_NUMERIC, NULL), saved) != 0,
                  "the comma locale should still be the active LC_NUMERIC locale");
    setlocale(LC_NUMERIC, saved);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(converts_in_c_locale_and_end_is_idempotent);
    MU_RUN_TEST(ignores_comma_process_locale);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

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
 * Unit tests of status codes and error messages (pink26/status.h).
 */

#include <string.h>
#include "p26_test_helpers.h"
#include <pink26/status.h>

/* p26_fail keeps at most 511 characters (512-byte buffer with its NUL). */
enum { MAX_MESSAGE_LENGTH = 511 };

MU_TEST(fail_returns_status_and_records_message)
{
    mu_assert_status(P26_E_FORMAT, p26_fail(P26_E_FORMAT, "bad header: %d", 42));
    mu_assert_string_eq("bad header: 42", p26_last_error());
}

MU_TEST(clear_error_empties_message)
{
    p26_fail(P26_E_IO, "x");
    p26_clear_error();
    mu_assert_string_eq("", p26_last_error());
}

MU_TEST(status_name_spells_each_code_and_unknown)
{
    mu_assert_string_eq("P26_OK", p26_status_name(P26_OK));
    mu_assert_string_eq("P26_E_OVERFLOW", p26_status_name(P26_E_OVERFLOW));
    mu_assert_string_eq("P26_UNKNOWN", p26_status_name((p26_status)999));
}

MU_TEST(status_name_internal)
{
    mu_assert_string_eq("P26_E_INTERNAL", p26_status_name(P26_E_INTERNAL));
}

MU_TEST(long_message_is_truncated_without_overflow)
{
    char long_text[2000];
    memset(long_text, 'a', sizeof long_text - 1);
    long_text[sizeof long_text - 1] = '\0';
    p26_fail(P26_E_IO, "%s", long_text);
    mu_assert_i64_eq(MAX_MESSAGE_LENGTH, strlen(p26_last_error()));
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(fail_returns_status_and_records_message);
    MU_RUN_TEST(clear_error_empties_message);
    MU_RUN_TEST(status_name_spells_each_code_and_unknown);
    MU_RUN_TEST(status_name_internal);
    MU_RUN_TEST(long_message_is_truncated_without_overflow);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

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
 * Status codes and the thread-local error message (see pink26/status.h).
 */

#include <stdarg.h>
#include <stdio.h>
#include <pink26/status.h>

/* Capacity of the message buffer, terminating NUL included. */
enum { P26_ERROR_MESSAGE_CAPACITY = 512 };

/* One of the thread-local states of the library, with the legacy guard
   stack (legacy_guard.c), Pink's 3D state (mctopo3d.c) and its reference
   count (topology.c). Being thread-local, it behaves like a per-thread
   return channel rather than shared mutable state. */
static P26_THREAD_LOCAL char last_error_message[P26_ERROR_MESSAGE_CAPACITY];

p26_status p26_fail(p26_status status, const char *format, ...)
{
    va_list arguments;
    va_start(arguments, format);
    vsnprintf(last_error_message, sizeof last_error_message, format, arguments);
    va_end(arguments);
    return status;
}

const char *p26_last_error(void)
{
    return last_error_message;
}

void p26_clear_error(void)
{
    last_error_message[0] = '\0';
}

const char *p26_status_name(p26_status status)
{
    switch (status) {
    case P26_OK:
        return "P26_OK";
    case P26_E_INVALID_ARG:
        return "P26_E_INVALID_ARG";
    case P26_E_TYPE:
        return "P26_E_TYPE";
    case P26_E_NOMEM:
        return "P26_E_NOMEM";
    case P26_E_FORMAT:
        return "P26_E_FORMAT";
    case P26_E_UNSUPPORTED:
        return "P26_E_UNSUPPORTED";
    case P26_E_IO:
        return "P26_E_IO";
    case P26_E_OVERFLOW:
        return "P26_E_OVERFLOW";
    case P26_E_INTERNAL:
        return "P26_E_INTERNAL";
    }
    return "P26_UNKNOWN";
}

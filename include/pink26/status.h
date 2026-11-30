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

/**
 * @file
 * Status codes and error messages.
 *
 * Every pink26 function that can fail returns a p26_status. On failure it
 * also records a human-readable message (what was wrong, with which value)
 * that p26_last_error() returns. The message buffer is thread-local, so
 * concurrent calls from several threads do not mix their messages.
 */

#ifndef PINK26_STATUS_H
#define PINK26_STATUS_H

#include <stdint.h>

/** Portability switch: storage class of the thread-local error buffer. */
#if defined(_MSC_VER)
#define P26_THREAD_LOCAL __declspec(thread)
#else
#define P26_THREAD_LOCAL _Thread_local
#endif

/**
 * Portability switch: marks a printf-like function so that GCC and Clang
 * check its format string against its arguments (-Wformat). fmt_index is
 * the position of the format parameter, args_index that of the "...",
 * both counted from 1. Other compilers ignore it.
 */
#if defined(__GNUC__) || defined(__clang__)
#define P26_PRINTF_LIKE(fmt_index, args_index)                                                     \
    __attribute__((format(printf, fmt_index, args_index)))
#else
#define P26_PRINTF_LIKE(fmt_index, args_index)
#endif

/** Pixel index or size in pixels (64-bit, so large 3D images fit). */
typedef int64_t p26_index;

/** Result of a pink26 function. P26_OK is 0; every error is non-zero. */
typedef enum {
    P26_OK = 0,        /**< Success. */
    P26_E_INVALID_ARG, /**< NULL pointer, bad dimension, bad connectivity... */
    P26_E_TYPE,        /**< Unknown or unsupported pixel type. */
    P26_E_NOMEM,       /**< Memory allocation failed. */
    P26_E_FORMAT,      /**< Malformed or truncated file content. */
    P26_E_UNSUPPORTED, /**< Valid input that pink26 does not handle (e.g. 16-bit data). */
    P26_E_IO,          /**< A file could not be opened, read, written or closed. */
    P26_E_OVERFLOW,    /**< A size does not fit in memory or in the integer types. */
    P26_E_INTERNAL     /**< Admitted legacy Pink code aborted (a former exit() call). */
} p26_status;

/**
 * Records an error message for the calling thread and returns @p status.
 *
 * Library code reports every failure with `return p26_fail(...)`, so the
 * status and its explanation always travel together.
 *
 * @param status Status to return (normally an error code).
 * @param format printf-style format of the message; then its arguments.
 * @return @p status, unchanged.
 *
 * Messages longer than 511 characters are truncated.
 */
p26_status p26_fail(p26_status status, const char *format, ...) P26_PRINTF_LIKE(2, 3);

/**
 * Returns the last message recorded by p26_fail() in the calling thread.
 *
 * @return A NUL-terminated string owned by the library, valid until the next
 *         pink26 call in this thread; "" if no message was recorded or after
 *         p26_clear_error(). Never NULL.
 */
const char *p26_last_error(void);

/** Empties the error message of the calling thread. */
void p26_clear_error(void);

/**
 * Returns the name of a status code, e.g. "P26_E_FORMAT".
 *
 * @param status Any value, valid or not.
 * @return A static string; "P26_UNKNOWN" for a value outside the enum.
 */
const char *p26_status_name(p26_status status);

#endif /* PINK26_STATUS_H */

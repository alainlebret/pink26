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
 * Locale-independent number conversion (private to the library).
 *
 * strtod() and printf("%g") follow the process LC_NUMERIC setting: under a
 * French locale they expect and write "0,5". Pink files always use '.', so
 * pink26 converts real numbers through a context holding its own "C" locale
 * object. The context lives on the caller's stack (no global state), is
 * created once per operation by p26_cnum_begin() and released by
 * p26_cnum_end(). The process locale never influences these conversions.
 */

#ifndef PINK26_INTERNAL_CNUM_H
#define PINK26_INTERNAL_CNUM_H

#include <stddef.h>
#include <pink26/status.h>

/* Enough for any "%.17g" double: "-1.2345678901234567e-308" is 24
   characters, plus the terminating NUL. */
enum { P26_G17_BUFFER_SIZE = 32 };

/** Conversion context. */
typedef struct {
    void *locale; /**< locale_t (POSIX) or _locale_t (MSVC), kept opaque. */
} p26_cnum;

/**
 * Creates the "C" numeric locale of a context.
 * @param ctx Context to initialize.
 * @return P26_OK; P26_E_NOMEM if the locale object cannot be created
 *         (ctx->locale is then NULL).
 */
p26_status p26_cnum_begin(p26_cnum *ctx);

/**
 * Releases the locale of a context. Safe on a context whose begin failed or
 * that was already ended.
 * @param ctx Context to release (ctx->locale is set to NULL).
 */
void p26_cnum_end(p26_cnum *ctx);

/**
 * strtod() in the C locale: '.' is the only decimal point.
 * @param ctx  A context started by p26_cnum_begin().
 * @param text Text to convert.
 * @param end  Receives a pointer past the last character used, as strtod().
 * @return The converted value, as strtod().
 */
double p26_cnum_strtod(const p26_cnum *ctx, const char *text, char **end);

/**
 * snprintf(buffer, buffer_size, "%.17g", value) in the C locale.
 * 17 significant digits are the fewest that round-trip every double.
 * @param ctx         A context started by p26_cnum_begin().
 * @param buffer      Receives the text, NUL-terminated.
 * @param buffer_size Size of buffer in bytes; P26_G17_BUFFER_SIZE is enough
 *                    for every double.
 * @param value       Number to format.
 * @return The snprintf() result.
 */
int p26_cnum_format_g17(const p26_cnum *ctx, char *buffer, size_t buffer_size, double value);

#endif /* PINK26_INTERNAL_CNUM_H */

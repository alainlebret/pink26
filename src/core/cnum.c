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
 * Locale-independent number conversion (see src/include/cnum.h).
 *
 * MSVC offers explicit-locale variants (_strtod_l, _snprintf_l). POSIX
 * offers newlocale() and uselocale(), which switches the locale of the
 * calling thread only; we switch it around each conversion and restore it.
 */

/* Portability switches: newlocale/uselocale are POSIX 2008, and glibc and
   macOS hide them under strict -std=c11 unless asked. */
#if !defined(_MSC_VER)
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef _DARWIN_C_SOURCE
#define _DARWIN_C_SOURCE
#endif
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#endif

#include <locale.h>
#include <stdio.h>
#include <stdlib.h>
#include "cnum.h"

#if defined(_MSC_VER)

p26_status p26_cnum_begin(p26_cnum *ctx)
{
    ctx->locale = _create_locale(LC_NUMERIC, "C");
    if (ctx->locale == NULL)
        return p26_fail(P26_E_NOMEM, "cannot create the C numeric locale");
    return P26_OK;
}

void p26_cnum_end(p26_cnum *ctx)
{
    if (ctx->locale != NULL)
        _free_locale((_locale_t)ctx->locale);
    ctx->locale = NULL;
}

double p26_cnum_strtod(const p26_cnum *ctx, const char *text, char **end)
{
    return _strtod_l(text, end, (_locale_t)ctx->locale);
}

int p26_cnum_format_g17(const p26_cnum *ctx, char *buffer, size_t buffer_size, double value)
{
    return _snprintf_l(buffer, buffer_size, "%.17g", (_locale_t)ctx->locale, value);
}

#else

#if defined(__APPLE__)
#include <xlocale.h>
#endif

p26_status p26_cnum_begin(p26_cnum *ctx)
{
    ctx->locale = (void *)newlocale(LC_NUMERIC_MASK, "C", (locale_t)0);
    if (ctx->locale == NULL)
        return p26_fail(P26_E_NOMEM, "cannot create the C numeric locale");
    return P26_OK;
}

void p26_cnum_end(p26_cnum *ctx)
{
    if (ctx->locale != NULL)
        freelocale((locale_t)ctx->locale);
    ctx->locale = NULL;
}

double p26_cnum_strtod(const p26_cnum *ctx, const char *text, char **end)
{
    locale_t previous = uselocale((locale_t)ctx->locale);
    double value = strtod(text, end);
    uselocale(previous);
    return value;
}

int p26_cnum_format_g17(const p26_cnum *ctx, char *buffer, size_t buffer_size, double value)
{
    locale_t previous = uselocale((locale_t)ctx->locale);
    int written = snprintf(buffer, buffer_size, "%.17g", value);
    uselocale(previous);
    return written;
}

#endif

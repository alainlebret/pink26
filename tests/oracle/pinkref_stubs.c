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
 * Stand-ins for the functions of Pink's mckhalimsky3d.c that the frozen copy
 * (tests/oracle/pink_ref) calls but does not vendor. mckhalimsky3d.c needs
 * Pink's BDD tables (Bdd/), so it is not vendored.
 *
 * Only lsimplepair() and lminimalsimplepair() of the frozen lseltopo.c call
 * pairesimple_26_x/y/z. pink26 compiles neither (#if 0 in
 * src/legacy/lseltopo.c) and the oracle tests never call them; without these
 * definitions, a test that links lseltopo.o of libpinkref.a (for lptend,
 * lptcurve, ...) would not link. Each stand-in aborts if it is ever called.
 *
 * This file is compiled with the frozen copy and scanned by
 * make_prefix_header.sh, so its symbols are renamed pinkref_* like the
 * frozen copy's: they cannot clash with a pink26 definition.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <mccodimage.h>
#include <mckhalimsky3d.h>

static int32_t unavailable(const char *name)
{
    fprintf(stderr, "%s: mckhalimsky3d.c is not vendored in the oracle\n", name);
    abort();
}

int32_t pairesimple_26_x(uint8_t *img, index_t p, index_t rs, index_t ps, index_t N)
{
    (void)img, (void)p, (void)rs, (void)ps, (void)N;
    return unavailable("pairesimple_26_x");
}

int32_t pairesimple_26_y(uint8_t *img, index_t p, index_t rs, index_t ps, index_t N)
{
    (void)img, (void)p, (void)rs, (void)ps, (void)N;
    return unavailable("pairesimple_26_y");
}

int32_t pairesimple_26_z(uint8_t *img, index_t p, index_t rs, index_t ps, index_t N)
{
    (void)img, (void)p, (void)rs, (void)ps, (void)N;
    return unavailable("pairesimple_26_z");
}

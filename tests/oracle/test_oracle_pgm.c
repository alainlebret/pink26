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
 * Differential I/O tests: pink26's reader and writer against the original
 * Pink (vendored, frozen copy in tests/oracle/pink_ref). Files written by
 * one side must be read identically by the other, for every pixel type, in
 * 2D and 3D.
 *
 * Includes only the vendored Pink headers and pink26/pgm.h, never
 * src/legacy/include: both define struct xvimage.
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
/* Renames Pink to pinkref_*: the admitted code lives in libpink26.a under the original names. */
#include "pinkref_prefix.h"
#include "mcimage.h"
#include "mccodimage.h"
#include <pink26/pgm.h>
#include "p26_test_helpers.h"

/* A macro, not a constant, so that it concatenates with string literals.
   make oracle creates the directory. */
#define TMP_DIR "build/oracle/tmp/"

/* xorshift64 generator with a fixed seed: the test data is pseudo-random
   but identical on every run. */
static uint64_t rng_state = 26;

static uint64_t rng_next(void)
{
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}

static void fill_random(void *data, size_t nbytes)
{
    uint8_t *p = (uint8_t *)data;
    for (size_t i = 0; i < nbytes; i++)
        p[i] = (uint8_t)(rng_next() >> 24);
}

/* Random finite floats / doubles (random bytes could give NaN, whose
   payload is not guaranteed to survive a round trip). */
static void fill_data(int pink_type, void *data, size_t n)
{
    if (pink_type == VFF_TYP_FLOAT) {
        float *f = (float *)data;
        for (size_t i = 0; i < n; i++)
            f[i] = (float)((double)(int64_t)(rng_next() >> 40) / 1024.0 - 8000.0);
    } else if (pink_type == VFF_TYP_DOUBLE) {
        double *d = (double *)data;
        for (size_t i = 0; i < n; i++)
            d[i] = (double)(int64_t)(rng_next() >> 20) / 4096.0 - 1e6;
    } else {
        fill_random(data, n * (pink_type == VFF_TYP_4_BYTE ? 4u : 1u));
    }
}

static size_t type_size(int pink_type)
{
    switch (pink_type) {
    case VFF_TYP_1_BYTE:
        return 1;
    case VFF_TYP_4_BYTE:
        return 4;
    case VFF_TYP_FLOAT:
        return 4;
    default:
        return 8;
    }
}

static const int types[4] = {VFF_TYP_1_BYTE, VFF_TYP_4_BYTE, VFF_TYP_FLOAT, VFF_TYP_DOUBLE};
static const char *const type_names[4] = {"u8", "i32", "f32", "f64"};

/* Geometries as Pink gives them: rs, cs, ds (ds == 0 marks a 2D image). */
static const int geometries[2][3] = {{7, 5, 0}, {4, 3, 2}};

/* Converts a Pink geometry to pink26 ndim and NumPy-order shape. */
static void numpy_shape_of(const int *d, int *ndim, p26_index *shape)
{
    if (d[2] == 0) {
        *ndim = 2;
        shape[0] = d[1];
        shape[1] = d[0];
        shape[2] = 1;
    } else {
        *ndim = 3;
        shape[0] = d[2];
        shape[1] = d[1];
        shape[2] = d[0];
    }
}

/* Same geometry, type and pixel bytes. */
static int pink_and_pink26_images_match(const struct xvimage *x, const p26_image *p, size_t nbytes)
{
    return rowsize(x) == p26_rs(p) && colsize(x) == p26_cs(p) && depth(x) == p26_ds(p) &&
           datatype(x) == (int)p->dtype && memcmp(x->image_data, p->data, nbytes) == 0;
}

MU_TEST(pink26_written_read_by_pink)
{
    for (int t = 0; t < 4; t++) {
        for (int g = 0; g < 2; g++) {
            int ndim;
            p26_index shape[3];
            numpy_shape_of(geometries[g], &ndim, shape);
            p26_image *img = NULL;
            mu_assert_status(P26_OK, p26_image_alloc(ndim, shape, (p26_dtype)types[t], &img));
            size_t n = (size_t)(shape[0] * shape[1] * shape[2]);
            fill_data(types[t], img->data, n);
            char path[128];
            snprintf(path, sizeof path, TMP_DIR "p26_%s_%d.pgm", type_names[t], g);
            mu_assert_status(P26_OK, p26_write_pink_file(path, img));
            struct xvimage *x = readimage(path);
            mu_assert(x != NULL, "x should not be NULL");
            mu_assert(pink_and_pink26_images_match(x, img, n * type_size(types[t])),
                      "Pink and pink26 should read the same image");
            freeimage(x);
            p26_image_free(img);
        }
    }
}

MU_TEST(pink_written_read_by_pink26)
{
    for (int t = 0; t < 4; t++) {
        for (int g = 0; g < 2; g++) {
            int rs = geometries[g][0], cs = geometries[g][1],
                ds = geometries[g][2] ? geometries[g][2] : 1;
            struct xvimage *x = allocimage(NULL, rs, cs, ds, types[t]);
            mu_assert(x != NULL, "x should not be NULL");
            size_t n = (size_t)rs * cs * ds;
            fill_data(types[t], x->image_data, n);
            char path[128];
            snprintf(path, sizeof path, TMP_DIR "pink_%s_%d.pgm", type_names[t], g);
            /* writeimage() switches to the lossy ASCII writer when all
               dimensions are <= 25 (floats via %g); the binary formats
               are Pink's writerawimage(). */
            mu_assert_i64_eq(1, writerawimage(x, path));
            p26_image *img = NULL;
            mu_assert_status(P26_OK, p26_read_pink_file(path, &img));
            mu_assert_i64_eq(geometries[g][2] ? 3 : 2, img->ndim);
            mu_assert(pink_and_pink26_images_match(x, img, n * type_size(types[t])),
                      "Pink and pink26 should read the same image");
            p26_image_free(img);
            freeimage(x);
        }
    }
}

MU_TEST(ascii_small_u8_from_pink)
{
    struct xvimage *x = allocimage(NULL, 5, 5, 1, VFF_TYP_1_BYTE);
    mu_assert(x != NULL, "x should not be NULL");
    fill_random(x->image_data, 25);
    const char *path = TMP_DIR "ascii_5x5.pgm";
    mu_assert_i64_eq(1, writeimage(x, path));
    FILE *f = fopen(path, "rb");
    mu_assert(f != NULL, "f should not be NULL");
    char magic[3] = {0, 0, 0};
    mu_assert_i64_eq(2, fread(magic, 1, 2, f));
    mu_assert_string_eq("P2", magic);
    fclose(f);
    p26_image *img = NULL;
    mu_assert_status(P26_OK, p26_read_pink_file(path, &img));
    mu_assert_i64_eq(2, img->ndim);
    mu_assert(pink_and_pink26_images_match(x, img, 25),
              "Pink and pink26 should read the same image");
    p26_image_free(img);
    freeimage(x);
}

MU_TEST_SUITE(all_tests)
{
    MU_RUN_TEST(pink26_written_read_by_pink);
    MU_RUN_TEST(pink_written_read_by_pink26);
    MU_RUN_TEST(ascii_small_u8_from_pink);
}

int main(void)
{
    MU_RUN_SUITE(all_tests);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

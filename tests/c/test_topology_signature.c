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
 * Self-tests of the topological signature helper
 * (tests/include/p26_topology_signature.h) on shapes whose topology is
 * known: a 2D annulus, a 3D torus and a hollow cube.
 */

#include <pink26/image.h>
#include "p26_test_helpers.h"
#include "p26_test_shapes.h"
#include "p26_topology_signature.h"

MU_TEST(annulus_has_one_component_and_one_hole)
{
    p26_image *annulus = p26_test_image_2d(9, 9);
    mu_assert(annulus != NULL, "allocation failed");
    p26_test_shape_shell(annulus, 4, 4, 0, 2, 16);
    const p26_topology_signature signature = p26_topology_signature_of(annulus, 8);
    mu_assert_i64_eq(1, signature.object_components);
    mu_assert_i64_eq(2, signature.background_components);
    mu_assert_i64_eq(0, signature.euler); /* not computed in 2D */
    p26_image_free(annulus);
}

MU_TEST(torus_has_euler_characteristic_zero)
{
    p26_image *torus = p26_test_image_3d(17, 17, 9);
    mu_assert(torus != NULL, "allocation failed");
    p26_test_shape_torus(torus, 8.0, 8.0, 4.0, 5.0, 2.5);
    for (int connectivity = 6; connectivity <= 26; connectivity += 20) {
        const p26_topology_signature signature = p26_topology_signature_of(torus, connectivity);
        mu_assert_i64_eq(1, signature.object_components);
        mu_assert_i64_eq(1, signature.background_components);
        mu_assert_i64_eq(0, signature.euler); /* 1 component - 1 tunnel + 0 cavity */
    }
    p26_image_free(torus);
}

MU_TEST(hollow_cube_has_one_cavity)
{
    p26_image *cube = p26_test_image_3d(5, 5, 5);
    mu_assert(cube != NULL, "allocation failed");
    p26_test_shape_box(cube, 0, 4, 0, 4, 0, 4);
    p26_test_pixels(cube)[p26_test_index(cube, 2, 2, 2)] = 0;
    for (int connectivity = 6; connectivity <= 26; connectivity += 20) {
        const p26_topology_signature signature = p26_topology_signature_of(cube, connectivity);
        mu_assert_i64_eq(1, signature.object_components);
        mu_assert_i64_eq(2, signature.background_components);
        mu_assert_i64_eq(2, signature.euler);
    }
    p26_image_free(cube);
}

MU_TEST(equality_compares_all_fields)
{
    const p26_topology_signature a = {1, 2, 0};
    const p26_topology_signature b = {1, 2, 0};
    const p26_topology_signature c = {1, 2, 1};
    const p26_topology_signature failed = {-1, -1, 0};
    mu_assert(p26_topology_signature_equal(a, b), "equal signatures");
    mu_assert(!p26_topology_signature_equal(a, c), "different Euler characteristic");
    mu_assert(!p26_topology_signature_equal(failed, failed), "a failed signature is never equal");
}

MU_TEST(counts_and_subset)
{
    p26_image *small = p26_test_image_2d(4, 4);
    p26_image *large = p26_test_image_2d(4, 4);
    mu_assert(small != NULL && large != NULL, "allocation failed");
    for (p26_index i = 0; i < 4; i++)
        p26_test_shape_box(large, i, i, i, i, 0, 0);
    p26_test_shape_box(small, 1, 1, 1, 1, 0, 0);
    p26_test_shape_box(small, 2, 2, 2, 2, 0, 0);
    mu_assert_i64_eq(2, p26_count_object_points(small));
    mu_assert_i64_eq(4, p26_count_object_points(large));
    mu_assert(p26_is_subset(small, large), "small lies in large");
    mu_assert(!p26_is_subset(large, small), "large does not lie in small");
    p26_image_free(large);
    p26_image_free(small);
}

MU_TEST_SUITE(topology_signature_suite)
{
    MU_RUN_TEST(annulus_has_one_component_and_one_hole);
    MU_RUN_TEST(torus_has_euler_characteristic_zero);
    MU_RUN_TEST(hollow_cube_has_one_cavity);
    MU_RUN_TEST(equality_compares_all_fields);
    MU_RUN_TEST(counts_and_subset);
}

int main(void)
{
    MU_RUN_SUITE(topology_signature_suite);
    MU_REPORT();
    return P26_TEST_EXIT_CODE;
}

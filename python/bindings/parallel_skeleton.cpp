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

/*
 * Python binding of the parallel thinning API (include/pink26/parallel_skeleton.h).
 *
 * The arguments arrive already checked by python/pink26/skeleton.py: a
 * C-contiguous uint8 array with values 0 and 1 for the image and the inhibit
 * image, a plain int for each parameter. The C functions check them again.
 * The C calls run with the GIL released.
 */

#include <optional>

#include <nanobind/stl/optional.h>

#include "binding_common.h"

extern "C" {
#include <pink26/parallel_skeleton.h>
}

namespace
{

using pink26_binding::ImageGuard;
using pink26_binding::make_array;
using pink26_binding::raise_status;
using pink26_binding::wrap_array;

using BinaryArray = nb::ndarray<nb::numpy, nb::ro, nb::c_contig, uint8_t>;

nb::object result_array(p26_status status, const ImageGuard &out)
{
    if (status != P26_OK) {
        raise_status(status);
    }
    return make_array<uint8_t>(out.get()->data, out.get()->ndim, out.get()->shape);
}

nb::object parallel_skeleton(BinaryArray array, int connectivity, int shape, int symmetric,
                             int max_steps, const std::optional<BinaryArray> &inhibit)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard inhibit_image;
    if (inhibit) {
        inhibit_image = wrap_array(*inhibit, P26_U8);
    }
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_parallel_skeleton(input.get(), connectivity, (p26_parallel_shape)shape,
                                       symmetric, max_steps, inhibit_image.get(), out.address());
    }
    return result_array(status, out);
}

nb::object zhang_wang_thinning(BinaryArray array, int max_steps)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_zhang_wang_thinning(input.get(), max_steps, out.address());
    }
    return result_array(status, out);
}

nb::object guo_hall_thinning(BinaryArray array, int variant, int max_steps)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_guo_hall_thinning(input.get(), variant, max_steps, out.address());
    }
    return result_array(status, out);
}

} // namespace

void register_parallel_skeleton(nb::module_ &m)
{
    m.def("_parallel_skeleton", &parallel_skeleton, nb::arg("array"), nb::arg("connectivity"),
          nb::arg("shape"), nb::arg("symmetric"), nb::arg("max_steps"), nb::arg("inhibit").none(),
          "Critical-kernel thinning of a 0/1 uint8 array; shape is a p26_parallel_shape code.");
    m.def("_zhang_wang_thinning", &zhang_wang_thinning, nb::arg("array"), nb::arg("max_steps"),
          "Zhang-Wang thinning of a 0/1 uint8 2D array.");
    m.def("_guo_hall_thinning", &guo_hall_thinning, nb::arg("array"), nb::arg("variant"),
          nb::arg("max_steps"), "Guo-Hall thinning (variant 1, 2 or 3) of a 0/1 uint8 2D array.");
}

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
 * Python binding of the distance and skeleton APIs (include/pink26/distance.h,
 * include/pink26/skeleton.h).
 *
 * The binary image and the inhibit image arrive as C-contiguous uint8 arrays
 * with values 0 and 1; the priority arrives as a C-contiguous array of one of
 * the four dtypes of the C library (uint8, int32, float32, float64). The
 * conversion and validation of user input is done in python/pink26/distance.py
 * and python/pink26/skeleton.py; the shapes are checked again by the C
 * functions. The C calls run with the GIL released.
 */

#include <optional>

#include <nanobind/stl/optional.h>

#include "binding_common.h"

extern "C" {
#include <pink26/distance.h>
#include <pink26/skeleton.h>
}

namespace
{

using pink26_binding::ImageGuard;
using pink26_binding::make_array;
using pink26_binding::raise_status;
using pink26_binding::wrap_array;

// Read-only accepted (the inputs are never modified), C-contiguous.
using BinaryArray = nb::ndarray<nb::numpy, nb::ro, nb::c_contig, uint8_t>;
using AnyArray = nb::ndarray<nb::numpy, nb::ro, nb::c_contig>;

// Maps the dtype of a priority array to a p26_dtype.
p26_dtype priority_dtype(const nb::dlpack::dtype &dt)
{
    if (dt.lanes == 1) {
        if (dt.code == (uint8_t)nb::dlpack::dtype_code::UInt && dt.bits == 8) {
            return P26_U8;
        }
        if (dt.code == (uint8_t)nb::dlpack::dtype_code::Int && dt.bits == 32) {
            return P26_I32;
        }
        if (dt.code == (uint8_t)nb::dlpack::dtype_code::Float && dt.bits == 32) {
            return P26_F32;
        }
        if (dt.code == (uint8_t)nb::dlpack::dtype_code::Float && dt.bits == 64) {
            return P26_F64;
        }
    }
    throw nb::type_error("unsupported priority dtype: expected uint8, int32, float32 or float64");
}

nb::object distance_map(BinaryArray array, int kind)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release; // pure C work: let other threads run
        status = p26_distance_map(input.get(), (p26_distance_kind)kind, out.address());
    }
    if (status != P26_OK) {
        raise_status(status);
    }
    return make_array<int32_t>(out.get()->data, out.get()->ndim, out.get()->shape);
}

using SkeletonFunction = p26_status (*)(const p26_image *, int, const p26_image *,
                                        const p26_image *, p26_image **);

nb::object skeleton(SkeletonFunction function, BinaryArray array, int connectivity,
                    const std::optional<AnyArray> &priority,
                    const std::optional<BinaryArray> &inhibit)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard priority_image;
    if (priority) {
        priority_image = wrap_array(*priority, priority_dtype(priority->dtype()));
    }
    ImageGuard inhibit_image;
    if (inhibit) {
        inhibit_image = wrap_array(*inhibit, P26_U8);
    }
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = function(input.get(), connectivity, priority_image.get(), inhibit_image.get(),
                          out.address());
    }
    if (status != P26_OK) {
        raise_status(status);
    }
    return make_array<uint8_t>(out.get()->data, out.get()->ndim, out.get()->shape);
}

nb::object ultimate_skeleton(BinaryArray array, int connectivity,
                             const std::optional<AnyArray> &priority,
                             const std::optional<BinaryArray> &inhibit)
{
    return skeleton(p26_ultimate_skeleton, array, connectivity, priority, inhibit);
}

nb::object curvilinear_skeleton(BinaryArray array, int connectivity,
                                const std::optional<AnyArray> &priority,
                                const std::optional<BinaryArray> &inhibit)
{
    return skeleton(p26_curvilinear_skeleton, array, connectivity, priority, inhibit);
}

} // namespace

void register_skeleton(nb::module_ &m)
{
    m.def("_distance_map", &distance_map, nb::arg("array"), nb::arg("kind"),
          "Distance map of a 0/1 uint8 array; kind is a p26_distance_kind code. int32 result.");
    m.def("_ultimate_skeleton", &ultimate_skeleton, nb::arg("array"), nb::arg("connectivity"),
          nb::arg("priority").none(), nb::arg("inhibit").none(),
          "Ultimate skeleton of a 0/1 uint8 array, as a uint8 array of 0 and 1.");
    m.def("_curvilinear_skeleton", &curvilinear_skeleton, nb::arg("array"), nb::arg("connectivity"),
          nb::arg("priority").none(), nb::arg("inhibit").none(),
          "Curvilinear skeleton of a 0/1 uint8 array, as a uint8 array of 0 and 1.");
}

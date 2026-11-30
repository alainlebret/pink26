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
 * Python binding of the grayscale homotopic operators (include/pink26/grayscale.h).
 *
 * The arguments arrive already checked by python/pink26/grayscale.py: a
 * C-contiguous uint8 array for the image and the condition, a plain int for
 * each parameter. The C functions check them again. The C calls run with the
 * GIL released.
 */

#include <optional>

#include <nanobind/stl/optional.h>

#include "binding_common.h"

extern "C" {
#include <pink26/grayscale.h>
}

namespace
{

using pink26_binding::ImageGuard;
using pink26_binding::make_array;
using pink26_binding::raise_status;
using pink26_binding::wrap_array;

using GrayArray = nb::ndarray<nb::numpy, nb::ro, nb::c_contig, uint8_t>;

nb::object result_array(p26_status status, const ImageGuard &out)
{
    if (status != P26_OK) {
        raise_status(status);
    }
    return make_array<uint8_t>(out.get()->data, out.get()->ndim, out.get()->shape);
}

ImageGuard wrap_condition(const std::optional<GrayArray> &condition)
{
    ImageGuard guard;
    if (condition) {
        guard = wrap_array(*condition, P26_U8);
    }
    return guard;
}

nb::object homotopic_thinning(GrayArray array, int connectivity,
                              const std::optional<GrayArray> &condition, int max_steps)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard cond = wrap_condition(condition);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_gray_homotopic_thinning(input.get(), connectivity, cond.get(), max_steps,
                                             out.address());
    }
    return result_array(status, out);
}

nb::object homotopic_thickening(GrayArray array, int connectivity,
                                const std::optional<GrayArray> &condition, int max_steps)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard cond = wrap_condition(condition);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_gray_homotopic_thickening(input.get(), connectivity, cond.get(), max_steps,
                                               out.address());
    }
    return result_array(status, out);
}

nb::object homotopic_kernel(GrayArray array, int connectivity,
                            const std::optional<GrayArray> &condition)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard cond = wrap_condition(condition);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_gray_homotopic_kernel(input.get(), connectivity, cond.get(), out.address());
    }
    return result_array(status, out);
}

nb::object lambda_kernel(GrayArray array, int connectivity, int lambda,
                         const std::optional<GrayArray> &condition)
{
    ImageGuard input = wrap_array(array, P26_U8);
    ImageGuard cond = wrap_condition(condition);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status =
            p26_gray_lambda_kernel(input.get(), connectivity, lambda, cond.get(), out.address());
    }
    return result_array(status, out);
}

} // namespace

void register_grayscale(nb::module_ &m)
{
    m.def("_gray_homotopic_thinning", &homotopic_thinning, nb::arg("array"),
          nb::arg("connectivity"), nb::arg("condition").none(), nb::arg("max_steps"),
          "Grayscale homotopic thinning of a uint8 array.");
    m.def("_gray_homotopic_thickening", &homotopic_thickening, nb::arg("array"),
          nb::arg("connectivity"), nb::arg("condition").none(), nb::arg("max_steps"),
          "Grayscale homotopic thickening of a uint8 array.");
    m.def("_gray_homotopic_kernel", &homotopic_kernel, nb::arg("array"), nb::arg("connectivity"),
          nb::arg("condition").none(), "Grayscale homotopic kernel of a uint8 array.");
    m.def("_gray_lambda_kernel", &lambda_kernel, nb::arg("array"), nb::arg("connectivity"),
          nb::arg("lambda_"), nb::arg("condition").none(), "Lambda-kernel of a uint8 2D array.");
}

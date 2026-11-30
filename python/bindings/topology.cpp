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
 * Python binding of the topology API (include/pink26/topology.h): topological
 * numbers, simple points and point types of binary images.
 *
 * The binding receives a C-contiguous uint8 array with values 0 and 1 (the
 * conversion from bool, integers and "any nonzero" is done in
 * python/pink26/topology.py), calls the C function with the GIL released and
 * copies the results into new NumPy arrays.
 */

#include "binding_common.h"

extern "C" {
#include <pink26/point_selection.h>
#include <pink26/topology.h>
}

namespace
{

using pink26_binding::ImageGuard;
using pink26_binding::make_array;
using pink26_binding::raise_status;

// Read-only accepted (the input is never modified), C-contiguous, uint8.
using BinaryArray = nb::ndarray<nb::numpy, nb::ro, nb::c_contig, uint8_t>;

// Copies the pixels of a C image (P26_U8) into a new NumPy array.
nb::object to_numpy(const p26_image *image)
{
    return make_array<uint8_t>(image->data, image->ndim, image->shape);
}

// Wraps the NumPy buffer as a p26_image without copying it.
// The wrapper does not own the pixels: p26_image_free() leaves them alone.
ImageGuard wrap_binary(const BinaryArray &array)
{
    if (array.ndim() != 2 && array.ndim() != 3) {
        throw nb::value_error("expected a 2D or 3D array");
    }
    p26_index shape[P26_MAX_NDIM] = {1, 1, 1};
    for (size_t i = 0; i < array.ndim(); i++) {
        shape[i] = (p26_index)array.shape(i);
    }
    ImageGuard guard;
    // const_cast is safe: the topology functions only read the input.
    p26_status status = p26_image_wrap((int)array.ndim(), shape, P26_U8,
                                       const_cast<uint8_t *>(array.data()), guard.address());
    if (status != P26_OK) {
        raise_status(status);
    }
    return guard;
}

nb::tuple topological_numbers(BinaryArray array, int connectivity)
{
    ImageGuard input = wrap_binary(array);
    ImageGuard t;
    ImageGuard tbar;
    p26_status status;
    {
        nb::gil_scoped_release release; // pure C work: let other threads run
        status = p26_topological_numbers(input.get(), connectivity, t.address(), tbar.address());
    }
    if (status != P26_OK) {
        raise_status(status);
    }
    return nb::make_tuple(to_numpy(t.get()), to_numpy(tbar.get()));
}

nb::object simple_points(BinaryArray array, int connectivity)
{
    ImageGuard input = wrap_binary(array);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_simple_points(input.get(), connectivity, out.address());
    }
    if (status != P26_OK) {
        raise_status(status);
    }
    return to_numpy(out.get());
}

nb::object point_types(BinaryArray array, int connectivity)
{
    ImageGuard input = wrap_binary(array);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = p26_point_types(input.get(), connectivity, out.address());
    }
    if (status != P26_OK) {
        raise_status(status);
    }
    return to_numpy(out.get());
}

// Same shape for the 3D classification and the three selectors:
// image and connectivity in, one new image out.
using ImageFunction = p26_status (*)(const p26_image *, int, p26_image **);

template <ImageFunction F> nb::object image_function(BinaryArray array, int connectivity)
{
    ImageGuard input = wrap_binary(array);
    ImageGuard out;
    p26_status status;
    {
        nb::gil_scoped_release release;
        status = F(input.get(), connectivity, out.address());
    }
    if (status != P26_OK) {
        raise_status(status);
    }
    return to_numpy(out.get());
}

} // namespace

void register_topology(nb::module_ &m)
{
    m.def("_topological_numbers", &topological_numbers, nb::arg("array"), nb::arg("connectivity"),
          "Topological numbers (T, T-bar) of a 0/1 uint8 array, as two uint8 arrays.");
    m.def("_simple_points", &simple_points, nb::arg("array"), nb::arg("connectivity"),
          "Simple points of a 0/1 uint8 array, as a uint8 array of 0 and 1.");
    m.def("_point_types", &point_types, nb::arg("array"), nb::arg("connectivity"),
          "Point types of a 0/1 uint8 array, as a uint8 array of PointType codes.");
    m.def("_point_classes_3d", &image_function<p26_point_classes_3d>, nb::arg("array"),
          nb::arg("connectivity"),
          "Classes of [MBA93] of a 3D 0/1 uint8 array, as a uint8 array of PointClass3D codes.");
    m.def("_end_points", &image_function<p26_end_points>, nb::arg("array"), nb::arg("connectivity"),
          "End points of a 0/1 uint8 array, as a uint8 array of 0 and 1.");
    m.def("_curve_points", &image_function<p26_curve_points>, nb::arg("array"),
          nb::arg("connectivity"),
          "Curve points of a 0/1 uint8 array, as a uint8 array of 0 and 1.");
    m.def("_junction_points", &image_function<p26_junction_points>, nb::arg("array"),
          nb::arg("connectivity"),
          "Junction points of a 0/1 uint8 array, as a uint8 array of 0 and 1.");
}

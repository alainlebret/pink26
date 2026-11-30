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
 * Python extension pink26._core: thin nanobind layer over the C library.
 *
 * The binding does two things only:
 *   1. copy pixels between NumPy arrays and p26_image (always a copy, so
 *      Python and C never share ownership of a buffer);
 *   2. turn a failing p26_status into the matching Python exception, with
 *      the message of p26_last_error().
 * File access stays in Python (see python/pink26/io.py): the C functions
 * used here work on memory buffers.
 */

#include <cstdint>
#include <cstring>
#include <string>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include "binding_common.h"

extern "C" {
#include <pink26/image.h>
#include <pink26/pgm.h>
#include <pink26/status.h>
}

namespace nb = nanobind;

using pink26_binding::make_array;
using pink26_binding::pink26_error_class;
using pink26_binding::raise_status;

namespace
{

// Maps a NumPy dtype to a p26_dtype. Returns false for unsupported dtypes.
bool dtype_to_p26(const nb::dlpack::dtype &dt, p26_dtype *out)
{
    if (dt.lanes != 1) {
        return false;
    }
    if (dt.code == (uint8_t)nb::dlpack::dtype_code::UInt && dt.bits == 8) {
        *out = P26_U8;
    } else if (dt.code == (uint8_t)nb::dlpack::dtype_code::Int && dt.bits == 32) {
        *out = P26_I32;
    } else if (dt.code == (uint8_t)nb::dlpack::dtype_code::Float && dt.bits == 32) {
        *out = P26_F32;
    } else if (dt.code == (uint8_t)nb::dlpack::dtype_code::Float && dt.bits == 64) {
        *out = P26_F64;
    } else {
        return false;
    }
    return true;
}

// bytes -> NumPy array. Parses a Pink PGM buffer held in memory.
nb::object read_pink_bytes(nb::bytes data)
{
    const uint8_t *buf = (const uint8_t *)data.c_str();
    size_t len = data.size();

    p26_image *img = nullptr;
    p26_status status;
    {
        nb::gil_scoped_release release; // pure C work: let other threads run
        status = p26_read_pink_mem(buf, len, &img);
    }
    if (status != P26_OK) {
        raise_status(status);
    }

    nb::object result;
    try {
        switch (img->dtype) {
        case P26_U8:
            result = make_array<uint8_t>(img->data, img->ndim, img->shape);
            break;
        case P26_I32:
            result = make_array<int32_t>(img->data, img->ndim, img->shape);
            break;
        case P26_F32:
            result = make_array<float>(img->data, img->ndim, img->shape);
            break;
        case P26_F64:
            result = make_array<double>(img->data, img->ndim, img->shape);
            break;
        }
    } catch (...) {
        p26_image_free(img);
        throw;
    }
    p26_image_free(img);
    return result;
}

// Any array type accepted by write: read-only allowed (writing never modifies
// the input), C-contiguous, 2D or 3D, any dtype
// (the dtype is checked below so the error is a clear TypeError).
using AnyArray = nb::ndarray<nb::numpy, nb::ro, nb::c_contig>;

// NumPy array -> bytes. Serializes the array as a Pink PGM buffer.
nb::bytes write_pink_bytes(AnyArray array)
{
    p26_dtype dtype;
    if (!dtype_to_p26(array.dtype(), &dtype)) {
        throw nb::type_error("unsupported dtype: expected uint8, int32, float32 or float64");
    }
    if (array.ndim() != 2 && array.ndim() != 3) {
        throw nb::value_error("expected a 2D or 3D array");
    }

    p26_index shape[P26_MAX_NDIM] = {1, 1, 1};
    for (size_t i = 0; i < array.ndim(); i++) {
        shape[i] = (p26_index)array.shape(i);
    }

    // The wrapped image does not own the NumPy buffer: nothing is copied.
    // const_cast is safe: the writer only reads through a const p26_image *.
    p26_image *img = nullptr;
    p26_status status =
        p26_image_wrap((int)array.ndim(), shape, dtype, const_cast<void *>(array.data()), &img);
    if (status != P26_OK) {
        raise_status(status);
    }

    uint8_t *buf = nullptr;
    size_t len = 0;
    {
        nb::gil_scoped_release release;
        status = p26_write_pink_mem(img, &buf, &len);
    }
    p26_image_free(img);
    if (status != P26_OK) {
        raise_status(status);
    }

    nb::bytes result((const char *)buf, len);
    p26_buffer_free(buf);
    return result;
}

} // namespace

NB_MODULE(_core, m)
{
    m.doc() = "Low-level C binding of pink26 (use pink26.io instead).";

    nb::object errors = nb::module_::import_("pink26._errors");
    nb::object error_class = errors.attr("Pink26Error");
    pink26_error_class = error_class.release().ptr();

    m.def("_read_pink_bytes", &read_pink_bytes, nb::arg("data"),
          "Parse the bytes of a Pink PGM file into a new NumPy array.");
    m.def("_write_pink_bytes", &write_pink_bytes, nb::arg("array"),
          "Serialize a C-contiguous 2D or 3D array as the bytes of a Pink PGM file.");

    register_topology(m);
    register_skeleton(m);
    register_parallel_skeleton(m);
    register_grayscale(m);
    register_watershed(m);
}

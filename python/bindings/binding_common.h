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
 * Helpers shared by the nanobind translation units of pink26._core:
 * status -> Python exception mapping and p26 buffer -> NumPy array copy.
 */

#ifndef PINK26_BINDING_COMMON_H
#define PINK26_BINDING_COMMON_H

#include <cstdint>
#include <cstring>
#include <new>
#include <string>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

extern "C" {
#include <pink26/image.h>
#include <pink26/status.h>
}

namespace nb = nanobind;

namespace pink26_binding
{

// The Python class pink26.Pink26Error, registered when the module loads.
// (Leaked on purpose: it must outlive the interpreter's module teardown.)
inline PyObject *pink26_error_class = nullptr;

// Raises the Python exception that corresponds to a failed status.
// Never returns normally: nb::python_error / nb::builtin_exception unwind.
[[noreturn]] inline void raise_status(p26_status status)
{
    std::string message = p26_last_error();
    switch (status) {
    case P26_E_INVALID_ARG:
        throw nb::value_error(message.c_str());
    case P26_E_TYPE:
        throw nb::type_error(message.c_str());
    case P26_E_NOMEM:
        throw std::bad_alloc();
    case P26_E_IO:
        // OSError with only a message: errno is unknown at this level.
        PyErr_SetString(PyExc_OSError, message.c_str());
        throw nb::python_error();
    case P26_E_INTERNAL:
        // Legacy Pink code aborted: an internal failure, not a user error.
        PyErr_SetString(PyExc_RuntimeError, message.c_str());
        throw nb::python_error();
    default:
        // FORMAT, UNSUPPORTED, OVERFLOW (and any future code).
        PyErr_SetString(pink26_error_class, message.c_str());
        throw nb::python_error();
    }
}

// Builds an owning NumPy array of element type T from a buffer of pixels.
// The pixels are copied; the array owns its copy and frees it with delete[].
template <typename T>
inline nb::object make_array(const void *pixels, int ndim, const p26_index *shape)
{
    size_t dims[P26_MAX_NDIM];
    size_t count = 1;
    for (int i = 0; i < ndim; i++) {
        dims[i] = (size_t)shape[i];
        count *= dims[i];
    }
    T *copy = new T[count];
    std::memcpy(copy, pixels, count * sizeof(T));
    nb::capsule owner(copy, [](void *p) noexcept { delete[] (T *)p; });
    return nb::cast(nb::ndarray<nb::numpy, T>(copy, (size_t)ndim, dims, owner));
}

// Owns a p26_image and frees it on every path, including exceptions.
class ImageGuard
{
  public:
    ImageGuard() = default;
    ImageGuard(const ImageGuard &) = delete;
    ImageGuard &operator=(const ImageGuard &) = delete;
    ImageGuard(ImageGuard &&other) noexcept : image_(other.image_)
    {
        other.image_ = nullptr;
    }
    ImageGuard &operator=(ImageGuard &&other) noexcept
    {
        if (this != &other) {
            p26_image_free(image_);
            image_ = other.image_;
            other.image_ = nullptr;
        }
        return *this;
    }
    ~ImageGuard()
    {
        p26_image_free(image_);
    }

    p26_image **address()
    {
        return &image_;
    }
    p26_image *get() const
    {
        return image_;
    }

  private:
    p26_image *image_ = nullptr;
};

// Wraps a NumPy buffer as a p26_image without copying it. The wrapper does not
// own the pixels: p26_image_free() leaves them alone.
template <typename Array> inline ImageGuard wrap_array(const Array &array, p26_dtype dtype)
{
    size_t ndim = array.ndim();
    if (ndim != 2 && ndim != 3) {
        throw nb::value_error("expected a 2D or 3D array");
    }
    p26_index shape[P26_MAX_NDIM] = {1, 1, 1};
    for (size_t i = 0; i < ndim; i++) {
        shape[i] = (p26_index)array.shape(i);
    }
    ImageGuard guard;
    // const_cast is safe: the C functions only read their inputs.
    p26_status status = p26_image_wrap(
        (int)ndim, shape, dtype, const_cast<void *>((const void *)array.data()), guard.address());
    if (status != P26_OK) {
        raise_status(status);
    }
    return guard;
}

} // namespace pink26_binding

// Registration of each translation unit, called by NB_MODULE(_core).
void register_topology(nb::module_ &m);
void register_skeleton(nb::module_ &m);
void register_parallel_skeleton(nb::module_ &m);
void register_grayscale(nb::module_ &m);
void register_watershed(nb::module_ &m);

#endif // PINK26_BINDING_COMMON_H

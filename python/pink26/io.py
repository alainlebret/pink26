# Copyright pink26 contributors (2026)
#
# This software is an image processing library whose purpose is to be
# used primarily for research and teaching.
#
# This software is governed by the CeCILL  license under French law and
# abiding by the rules of distribution of free software. You can  use,
# modify and/ or redistribute the software under the terms of the CeCILL
# license as circulated by CEA, CNRS and INRIA at the following URL
# "http://www.cecill.info".
#
# As a counterpart to the access to the source code and  rights to copy,
# modify and redistribute granted by the license, users are provided only
# with a limited warranty  and the software's author,  the holder of the
# economic rights,  and the successive licensors  have only  limited
# liability.
#
# In this respect, the user's attention is drawn to the risks associated
# with loading,  using,  modifying and/or developing or reproducing the
# software by the user in light of its specific status of free software,
# that may mean  that it is complicated to manipulate,  and  that  also
# therefore means  that it is reserved for developers  and  experienced
# professionals having in-depth computer knowledge. Users are therefore
# encouraged to load and test the software's suitability as regards their
# requirements in conditions enabling the security of their systems and/or
# data to be ensured and,  more generally, to use and operate it in the
# same conditions as regards security.
#
# The fact that you are presently reading this means that you have had
# knowledge of the CeCILL license. You don't have to accept the License,
# but note that nothing other than this License grants you permission
# to use, propagate or modify any covered work.

"""Read and write Pink PGM images as NumPy arrays.

The Pink PGM format stores 2D and 3D images of ``uint8``, ``int32``,
``float32`` or ``float64`` pixels. Arrays use the NumPy axis order:
a 2D image is ``(rows, columns)``, a 3D image is ``(depth, rows, columns)``.
"""

from __future__ import annotations

import os

import numpy as np

from pink26 import _core

__all__ = ["read", "write"]


def read(path: str | os.PathLike) -> np.ndarray:
    """Read a Pink PGM file into a NumPy array.

    Parameters
    ----------
    path : str or os.PathLike
        Path of the file to read.

    Returns
    -------
    numpy.ndarray
        A new array owned by the caller, with dtype ``uint8``, ``int32``,
        ``float32`` or ``float64``. Shape is ``(rows, columns)`` for a 2D image
        and ``(depth, rows, columns)`` for a 3D image.

    Raises
    ------
    OSError
        If the file cannot be opened or read (``FileNotFoundError`` if it
        does not exist).
    pink26.Pink26Error
        If the content is malformed, truncated or unsupported (for example
        16-bit pixels).

    Examples
    --------
    Write a small image in the current directory, then read it back:

    >>> import numpy as np, pink26
    >>> pink26.io.write("example.pgm", np.zeros((5, 7), dtype=np.uint8))
    >>> image = pink26.io.read("example.pgm")
    >>> image.shape, image.dtype
    ((5, 7), dtype('uint8'))
    """
    with open(os.fspath(path), "rb") as f:
        data = f.read()
    return _core._read_pink_bytes(data)


def write(path: str | os.PathLike, image: np.ndarray) -> None:
    """Write a NumPy array as a Pink PGM file.

    Parameters
    ----------
    path : str or os.PathLike
        Path of the file to create (an existing file is overwritten).
    image : numpy.ndarray
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of dtype ``uint8``, ``int32``, ``float32``, ``float64`` or ``bool``.
        A ``bool`` array is saved as ``uint8`` with ``False`` -> 0 and
        ``True`` -> 255. Non-contiguous arrays are accepted (they are copied).

    Raises
    ------
    ValueError
        If ``image`` is not 2D or 3D, or has an axis of length zero.
    TypeError
        If the dtype is not one of the supported ones.
    pink26.Pink26Error
        If the image cannot be encoded.
    OSError
        If the file cannot be written.

    Examples
    --------
    Write an image in the current directory, then read it back:

    >>> import numpy as np, pink26
    >>> image = np.zeros((5, 7), dtype=np.uint8)
    >>> pink26.io.write("zeros.pgm", image)
    >>> pink26.io.read("zeros.pgm").shape
    (5, 7)
    """
    image = np.asarray(image)
    if image.ndim not in (2, 3):
        raise ValueError(f"expected a 2D or 3D array, got {image.ndim}D")
    if image.dtype == np.bool_:
        image = image.astype(np.uint8) * np.uint8(255)
    elif image.dtype not in (np.uint8, np.int32, np.float32, np.float64):
        raise TypeError(
            f"unsupported dtype {image.dtype}: "
            "expected uint8, int32, float32, float64 or bool"
        )
    data = _core._write_pink_bytes(np.ascontiguousarray(image))
    with open(os.fspath(path), "wb") as f:
        f.write(data)

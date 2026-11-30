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

"""Distance maps of binary images.

Vocabulary
----------
Think of a binary image as a set of pixels, the *object*; everything else is
the *background*. The *distance map* gives each object pixel its distance to
the nearest background pixel, and 0 on the background. The image is
surrounded by an infinite background, so the pixels on the border of the
array are at distance 1 from the outside, like any other pixel next to the
background.

Several distances are available, which differ in how a step is counted:

* ``"squared_euclidean"``: the straight-line distance, squared so that the
  values stay integers (``dx**2 + dy**2``, plus ``dz**2`` in 3D). 2D or 3D.
* ``"chamfer"``: an integer approximation of the straight-line distance: a
  step to a side neighbor costs 5 and a step to a diagonal neighbor costs 7,
  so the values are about 5 times the Euclidean distance. 2D only.
* ``"d4"``: the number of steps between side neighbors (``|dx| + |dy|``). 2D.
* ``"d8"``: the number of steps when diagonal steps are allowed
  (``max(|dx|, |dy|)``). 2D.
* ``"d6"``: the number of steps between neighbors that share a face
  (``|dx| + |dy| + |dz|``). 3D.
* ``"d18"``: the number of steps when moving along a face or an edge. 3D.
* ``"d26"``: the number of steps when moving along a face, an edge or a
  corner (``max(|dx|, |dy|, |dz|)``). 3D.

References
----------
A. Meijster, J. B. T. M. Roerdink, W. H. Hesselink, "A general algorithm for
computing distance transforms in linear time", in Mathematical Morphology and
its Applications to Image and Signal Processing, Springer, 2000, pp. 331-340.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from pink26 import _core

__all__ = ["distance_map"]

# Codes of p26_distance_kind (include/pink26/distance.h).
_KINDS = {
    "squared_euclidean": 0,
    "chamfer": 1,
    "d4": 4,
    "d8": 8,
    "d6": 6,
    "d18": 18,
    "d26": 26,
}


def distance_map(image: ArrayLike, kind: str = "squared_euclidean") -> np.ndarray:
    """Compute the distance of every object pixel to the background.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    kind : str, default "squared_euclidean"
        The distance: ``"squared_euclidean"`` (2D or 3D), ``"chamfer"``,
        ``"d4"`` or ``"d8"`` (2D only), ``"d6"``, ``"d18"`` or ``"d26"`` (3D
        only). See the module documentation.

    Returns
    -------
    numpy.ndarray
        New ``int32`` array with the shape of ``image``: 0 on the background,
        the distance (at least 1) on the object. The outside of the image
        counts as background.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point (or other non-integer) dtype.
    ValueError
        If ``image`` is not 2D or 3D, ``kind`` is not one of the names above,
        or ``kind`` does not match the dimension of ``image`` (for example
        ``"d6"`` for a 2D image).
    pink26.Pink26Error
        If the image is too large, or a squared Euclidean distance does not
        fit in 32 bits (images of about 32000 pixels per side in 2D, 26000 in
        a cube, or more).

    See Also
    --------
    pink26.skeleton.ultimate_skeleton

    References
    ----------
    A. Meijster, J. B. T. M. Roerdink, W. H. Hesselink, "A general algorithm
    for computing distance transforms in linear time", 2000.

    Examples
    --------
    A 3x3 square of object pixels inside a 5x5 image. The pixels of the
    square touch the background, so their squared distance is 1, except the
    centre: the nearest background pixel is 2 pixels away, so 2 squared is 4.

    >>> import numpy as np, pink26
    >>> image = np.zeros((5, 5), dtype=np.uint8)
    >>> image[1:4, 1:4] = 1
    >>> pink26.distance.distance_map(image)
    array([[0, 0, 0, 0, 0],
           [0, 1, 1, 1, 0],
           [0, 1, 4, 1, 0],
           [0, 1, 1, 1, 0],
           [0, 0, 0, 0, 0]], dtype=int32)
    >>> pink26.distance.distance_map(image, "d4")[2, 2]
    np.int32(2)
    >>> pink26.distance.distance_map(image, "chamfer")[2, 2]
    np.int32(10)
    """
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError(f"unknown distance kind {kind!r}: expected one of {sorted(_KINDS)}")
    array = np.asarray(image)
    if array.dtype.kind not in "biu":
        raise TypeError(
            f"unsupported dtype {array.dtype}: expected bool or integer "
            "(any nonzero value is an object point)"
        )
    if array.ndim not in (2, 3):
        raise ValueError(f"expected a 2D or 3D array, got {array.ndim}D")
    binary = np.ascontiguousarray(array != 0, dtype=np.uint8)
    return _core._distance_map(binary, _KINDS[kind])

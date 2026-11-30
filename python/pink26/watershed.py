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

"""Topological watershed of grayscale images.

Think of a grayscale image as a relief: dark points are low, bright points
are high. The *lower section* at level ``k`` is the set of the points whose
value is below ``k``. As ``k`` grows, it is the water of a flood that rises
from the minima; its connected components are the *lakes* at level ``k``.

The topological watershed lowers the image as much as possible without ever
merging two lakes, creating one or making one disappear, at any level. The
minima then fill their basins, and what is left between the basins are thin
crest lines, at the level of the passes between the minima.

Words used by the docstrings
----------------------------
W-destructible point
    A point ``p`` that has at least one lower neighbour, all of whose lower
    neighbours lie in the same component of the lower section below ``F(p)``:
    ``p`` touches exactly one lake below it. Lowering ``p`` by one only
    enlarges that lake. A point that touches two lakes below it separates
    them: lowering it would merge them.
W-thinning
    An image obtained from the input by lowering W-destructible points, again
    and again. It is at most the input at every point, and at every level
    each lake of the input is in a different lake of the result: the lakes
    grow but keep their number. The minima keep their number and their
    levels (they grow), and the level of the passes between them does not
    change.
topological watershed
    A W-thinning without any W-destructible point left: every minimum has
    spread as far as it can. An image can have several; pink26 returns
    Pink's one (see :func:`topological_watershed`).

Connectivity
------------
``connectivity`` is the adjacency of the graph of the image: the
connectivity of the lakes, the basins and the minima. The crest lines that
separate them are thin for the other connectivity (with ``4`` a line may go
diagonally, with ``8`` it is 4-connected). Accepted values: 4 or 8 in 2D,
6, 18 or 26 in 3D.

Border
------
The image is the whole relief: there is no frame and no outside. A minimum
that touches the side of the image is a minimum like any other, and two
minima on opposite sides stay apart. (The functions of
:mod:`pink26.grayscale` add no frame either: they never modify the border.)

References
----------
[CB97] M. Couprie, G. Bertrand, "Topological gray-scale watershed
transformation", Proc. SPIE Vision Geometry VI, vol. 3168, 1997,
pp. 136-146.

[Ber05] G. Bertrand, "On topological watersheds", Journal of Mathematical
Imaging and Vision 22(2-3), 2005, pp. 217-230.

[CNB05] M. Couprie, L. Najman, G. Bertrand, "Quasi-linear algorithms for the
topological watershed", Journal of Mathematical Imaging and Vision 22(2-3),
2005, pp. 231-249.
"""

from __future__ import annotations

import operator

import numpy as np
from numpy.typing import ArrayLike

from pink26 import _core

__all__ = ["topological_watershed", "watershed_lines"]


def _prepare_image(image: ArrayLike, connectivity: int) -> tuple[np.ndarray, int]:
    """Check the image and the connectivity; return the uint8 array and the int."""
    array = np.asarray(image)
    if array.dtype != np.uint8:
        raise TypeError(f"unsupported image dtype {array.dtype}: expected uint8")
    if array.ndim not in (2, 3):
        raise ValueError(f"expected a 2D or 3D array, got {array.ndim}D")
    try:
        connectivity = operator.index(connectivity)
    except TypeError:
        raise TypeError(
            f"connectivity must be an integer, got {type(connectivity).__name__}"
        ) from None
    return np.ascontiguousarray(array), connectivity


def topological_watershed(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Lower a grayscale image to its topological watershed.

    Lowers W-destructible points until none is left. The minima of the image
    spread over their basins; the points between the basins, the crest
    lines, stay at the level of the passes.

    Parameters
    ----------
    image : array_like
        2D or 3D ``uint8`` array. Any other dtype, ``bool`` included, raises
        ``TypeError``.
    connectivity : int
        Connectivity of the minima and the basins: 4 or 8 in 2D, 6, 18 or 26
        in 3D (see the module documentation).

    Returns
    -------
    numpy.ndarray
        New ``uint8`` array with the shape of ``image``. It is at most
        ``image`` at every point, is a W-thinning of it (same number of
        lakes at every level, same number of minima, at the same levels, same
        level of the passes), has no W-destructible point, and is not changed
        by a second call.

    Raises
    ------
    TypeError
        If ``image`` is not ``uint8`` or ``connectivity`` is not an integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` is not accepted.
    pink26.Pink26Error
        If ``image`` has more than 33554432 points (a pink26 limit below
        Pink's int32 sizes).

    See Also
    --------
    watershed_lines

    Notes
    -----
    An image may have several topological watersheds. On a plateau, the
    place of a crest line depends on the order in which Pink visits the
    points: the line is not always in the middle of the plateau, and the
    result is not symmetric.

    pink26 differs from Pink's ``wshedtopo`` on one point. Pink's result was
    a W-thinning on every test image but, in rare cases, a few W-destructible
    points were left; pink26 lowers them too. It gives Pink's result
    whenever Pink's result had none. pink26 also fixes two heap overflows of
    Pink (a component tree with a single node in ``LCApreprocess``, and a
    ``Represent`` table too small for the Euler tour of the tree) and an
    integer overflow.

    Complexity: quasi-linear time in the number of points [CNB05]; memory
    about 100 bytes per point.

    References
    ----------
    [Ber05], [CNB05], [CB97] (see the module documentation). Pink function:
    ``lwshedtopo_lwshedtopo`` (on the inverted image), command ``wshedtopo``.

    Examples
    --------
    Two basins at 0, separated by a crest at 200. The slopes are lowered to
    the level of the minima, the crest stays:

    >>> import numpy as np, pink26
    >>> image = np.array([[0, 50, 100, 200, 100, 50, 0],
    ...                   [0, 50, 100, 200, 100, 50, 0]], dtype=np.uint8)
    >>> pink26.watershed.topological_watershed(image, 4)
    array([[  0,   0,   0, 200,   0,   0,   0],
           [  0,   0,   0, 200,   0,   0,   0]], dtype=uint8)
    """
    array, connectivity = _prepare_image(image, connectivity)
    return _core._topological_watershed(array, connectivity)


def watershed_lines(image: ArrayLike, markers: ArrayLike, connectivity: int) -> np.ndarray:
    """Watershed lines of a grayscale image, from markers.

    The markers choose the basins: each marker region becomes the only
    minimum of its basin, the other minima are ignored, and the result is
    the topological watershed of that image, as a binary image of the points
    outside the basins.

    Parameters
    ----------
    image : array_like
        2D or 3D ``uint8`` array. Any other dtype raises ``TypeError``.
    markers : array_like
        ``bool`` or ``uint8`` array of the shape of ``image``: every nonzero
        point is a marker. At least one marker is required.
    connectivity : int
        As for :func:`topological_watershed`.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``: ``True`` on the
        lines, ``False`` in the basins. Each component (in ``connectivity``)
        of the ``False`` points contains exactly one marker region, and no
        marker point is on a line. One marker region, or markers that cover
        the whole image, give no line at all.

    Raises
    ------
    TypeError
        If ``image`` is not ``uint8``, ``markers`` is neither ``bool`` nor
        ``uint8``, or ``connectivity`` is not an integer.
    ValueError
        If ``image`` is not 2D or 3D, ``markers`` has another shape than
        ``image``, ``markers`` has no nonzero point, or ``connectivity`` is
        not accepted.
    pink26.Pink26Error
        As for :func:`topological_watershed`.

    See Also
    --------
    topological_watershed

    Notes
    -----
    Pink imposes the markers at level 0, the lowest level. A marker region is
    therefore a component of the marker points *together with* the points of
    the image at 0: two markers joined through points at 0 form a single
    region, and get no line between them. On an image at 0 everywhere there
    is never a line.

    Complexity: as :func:`topological_watershed`, plus two 0/1 copies of
    ``markers``.

    References
    ----------
    [Ber05], [CNB05], [CB97] (see the module documentation). Pink function:
    ``lwshedtopobin`` (on the inverted image), command ``watershed``.

    Examples
    --------
    The same two basins, with a marker in each. The line is the crest:

    >>> import numpy as np, pink26
    >>> image = np.array([[0, 50, 100, 200, 100, 50, 0],
    ...                   [0, 50, 100, 200, 100, 50, 0]], dtype=np.uint8)
    >>> markers = np.zeros(image.shape, dtype=bool)
    >>> markers[0, 0] = markers[0, 6] = True
    >>> pink26.watershed.watershed_lines(image, markers, 4).astype(int)
    array([[0, 0, 0, 1, 0, 0, 0],
           [0, 0, 0, 1, 0, 0, 0]])
    """
    array, connectivity = _prepare_image(image, connectivity)
    marker_array = np.asarray(markers)
    if marker_array.dtype not in (np.bool_, np.uint8):
        raise TypeError(f"unsupported markers dtype {marker_array.dtype}: expected bool or uint8")
    if marker_array.shape != array.shape:
        raise ValueError(
            f"markers has shape {marker_array.shape}, expected the shape of the image "
            f"{array.shape}"
        )
    if not marker_array.any():
        raise ValueError("markers must contain at least one point")
    # Every nonzero marker value is a marker: reduce to 0/1.
    marker_array = np.ascontiguousarray(marker_array != 0, dtype=np.uint8)
    lines = _core._watershed_lines(array, marker_array, connectivity)
    return lines.view(np.bool_)

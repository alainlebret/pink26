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

"""Digital topology of binary images: topological numbers, simple points, point classes.

Vocabulary
----------
Think of a 2D binary image as a set of pixels, the *object* X; everything else
is the *background*. Two pixels are neighbors when they touch: with
*4-connectivity* only by an edge, with *8-connectivity* also by a corner. In
3D, *6-connectivity* means sharing a face and *26-connectivity* sharing a
face, an edge or a corner. You choose the connectivity of the object; the
background automatically uses the complementary one (4 with 8, 6 with 26), so
that a closed curve separates the plane into an inside and an outside.

For a point p, look only at the points around it. Which ones depends on the
connectivity of the object:

* in 2D (4 or 8), the 8 pixels around p;
* in 3D with 26-connectivity, the 26 voxels around p;
* in 3D with 6-connectivity, only the 18 voxels that share a face or an edge
  with p (the 8 corner voxels are ignored: Bertrand's geodesic neighborhood).

Then:

* ``T(p)`` counts the pieces of the object, among those points, that are
  connected (with the connectivity of the object) and touch p;
* ``T̄(p)`` ("T bar") counts the same for the background, with the
  complementary connectivity and that connectivity's own rule for the points
  around p. For an object with 6-connectivity the background is 26-connected
  and uses all 26 voxels; for 26-connectivity the background is 6-connected
  and uses only the 18 face/edge voxels; in 2D both use the 8 pixels.

An object point is **simple** when ``T = 1`` and ``T̄ = 1``: removing it from
the object changes nothing about its topology (no component appears or
disappears, no hole is created or filled). Thinning algorithms remove simple
points. Likewise, a background point with ``T = 1`` and ``T̄ = 1`` can be added
to the object without changing its topology.

Every image is surrounded by an infinite background, so points on the border
of the array are treated like any other point.

References
----------
G. Bertrand, "Simple points, topological numbers and geodesic neighborhoods
in cubic grids", Pattern Recognition Letters 15(10), 1994, pp. 1003-1011.

M. Couprie, G. Bertrand, "New characterizations of simple points in 2D, 3D,
and 4D discrete spaces", IEEE Transactions on Pattern Analysis and Machine
Intelligence 31(4), 2009, pp. 637-648.

G. Malandain, G. Bertrand, N. Ayache, "Topological segmentation of discrete
surfaces", International Journal of Computer Vision 10(2), 1993, pp. 183-197
([MBA93] in the docstrings).
"""

from __future__ import annotations

import enum
import operator

import numpy as np
from numpy.typing import ArrayLike

from pink26 import _core

__all__ = [
    "PointType",
    "PointClass3D",
    "topological_numbers",
    "simple_points",
    "point_types",
    "point_classes_3d",
    "end_points",
    "curve_points",
    "junction_points",
]


class PointType(enum.IntEnum):
    """Type of a point of a binary image, as returned by :func:`point_types`.

    The values are the codes stored in the output array. ``T`` and ``T̄`` are
    the topological numbers of the point (see the module documentation). The
    rules are applied in the order below.

    Attributes
    ----------
    BACKGROUND
        0: the point is not in the object.
    SIMPLE
        1: ``T = 1`` and ``T̄ = 1``; the point can be removed.
    MULTIPLE
        2: ``T > 2``; the point touches three or more object pieces.
    SEPARATING
        3: ``T = 2``; removing the point would split the object locally,
        in the neighborhood of the point (for example the inside of a line).
    ISOLATED
        4: ``T = 0``; the point has no object neighbor.
    INTERIOR
        5: ``T̄ = 0``; the point has no background neighbor.
    OTHER
        6: any other object point, for example a voxel of a one-voxel-thick
        surface (``T = 1``, ``T̄ = 2``): removing it would pierce a hole
        through the surface (Bertrand & Malandain 1994, Pattern Recognition
        Letters 15(2)). Pink gives such a point the code 0, the same as the
        background; pink26 tells them apart.
    """

    BACKGROUND = 0
    SIMPLE = 1
    MULTIPLE = 2
    SEPARATING = 3
    ISOLATED = 4
    INTERIOR = 5
    OTHER = 6


class PointClass3D(enum.IntEnum):
    """Class of a 3D point, as returned by :func:`point_classes_3d`.

    This is the classification of Malandain, Bertrand and Ayache ([MBA93],
    Table 1): what the object looks like around the point (a volume, a
    surface, a curve, or a junction of several of them). It uses the two
    topological numbers ``T`` and ``T̄`` of a 26-connected object (see the
    module documentation). Code 0 is the background; codes 1 to 9 are the
    types A to I of the table. The rules are applied in the order below, so
    every object point gets exactly one class.

    Attributes
    ----------
    BACKGROUND
        0: the point is not in the object.
    INTERIOR
        1 (type A): ``T̄ = 0``; no background around the point (inside a
        volume).
    ISOLATED
        2 (type B): ``T = 0``; the point has no object neighbor.
    BORDER
        3 (type C): ``T̄ = 1`` and ``T = 1``; a simple point: on the border
        of a volume, the edge of a surface or the end of a curve.
    CURVE
        4 (type D): ``T̄ = 1`` and ``T = 2``; inside a curve (removing the
        point cuts the curve in two).
    CURVES_JUNCTION
        5 (type E): ``T̄ = 1`` and ``T > 2``; three or more curve branches
        meet here.
    SURFACE
        6 (type F): ``T̄ = 2`` and ``T = 1``; inside a surface one voxel
        thick (background on its two sides).
    SURFACE_CURVE_JUNCTION
        7 (type G): ``T̄ = 2`` and ``T ≥ 2``; a surface and one or more
        curves meet here.
    SURFACES_JUNCTION
        8 (type H): ``T̄ > 2`` and ``T = 1``; three or more surface parts
        meet here (the background is cut in three or more parts).
    SURFACES_CURVES_JUNCTION
        9 (type I): ``T̄ > 2`` and ``T ≥ 2``; surfaces and curves meet here.

    Notes
    -----
    Link with :class:`PointType` (same ``T`` and ``T̄``): ``BORDER`` is
    ``PointType.SIMPLE``; ``INTERIOR`` and ``ISOLATED`` have the same name in
    both; ``SURFACE`` *and* ``SURFACES_JUNCTION`` (``T = 1``, ``T̄ ≥ 2``) are
    both ``PointType.OTHER``.

    "Junction" has two meanings in pink26. Here it is read on ``T`` and ``T̄``:
    a topological notion, valid for thick objects as well as for surfaces and
    curves one voxel thick. :func:`junction_points` only counts object
    neighbors (at least 3), which makes sense on a thin skeleton only.
    """

    BACKGROUND = 0
    INTERIOR = 1
    ISOLATED = 2
    BORDER = 3
    CURVE = 4
    CURVES_JUNCTION = 5
    SURFACE = 6
    SURFACE_CURVE_JUNCTION = 7
    SURFACES_JUNCTION = 8
    SURFACES_CURVES_JUNCTION = 9


def _prepare(image: ArrayLike, connectivity: int) -> tuple[np.ndarray, int]:
    """Check the arguments; return a C-contiguous 0/1 uint8 array and an int."""
    array = np.asarray(image)
    if array.dtype.kind not in "biu":
        raise TypeError(
            f"unsupported dtype {array.dtype}: expected bool or integer "
            "(any nonzero value is an object point)"
        )
    if array.ndim not in (2, 3):
        raise ValueError(f"expected a 2D or 3D array, got {array.ndim}D")
    try:
        connectivity = operator.index(connectivity)
    except TypeError:
        raise TypeError(
            f"connectivity must be an integer, got {type(connectivity).__name__}"
        ) from None
    binary = np.ascontiguousarray(array != 0, dtype=np.uint8)
    return binary, connectivity


def topological_numbers(
    image: ArrayLike, connectivity: int
) -> tuple[np.ndarray, np.ndarray]:
    """Compute the topological numbers T and T̄ of every point.

    ``T(p)`` is the number of connected pieces of the object, among the
    points around ``p``, that touch ``p``. Those points are the 8 pixels
    around ``p`` in 2D, the 26 voxels around ``p`` for 26-connectivity, and
    only the 18 voxels sharing a face or an edge with ``p`` for
    6-connectivity. ``T̄(p)`` counts the pieces of the background with the
    complementary connectivity and that connectivity's own rule: for an
    object with 6-connectivity the background is 26-connected and uses all 26
    voxels; for 26-connectivity it is 6-connected and uses only the 18
    face/edge voxels; in 2D both use the 8 pixels. Both are computed for
    every point, object or background. An object point is simple when both
    equal 1.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. The background uses the complementary one. There is no default:
        the choice changes the result, so make it on purpose. 18 is not
        supported.

    Returns
    -------
    t, tbar : tuple of numpy.ndarray
        Two new ``uint8`` arrays with the shape of ``image``.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point (or other non-integer) dtype, or
        ``connectivity`` is not an integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` does not match its
        dimension (for example 6 for a 2D image).
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    simple_points, point_types

    References
    ----------
    G. Bertrand, "Simple points, topological numbers and geodesic
    neighborhoods in cubic grids", Pattern Recognition Letters 15(10), 1994.
    M. Couprie, G. Bertrand, "New characterizations of simple points in 2D,
    3D, and 4D discrete spaces", IEEE TPAMI 31(4), 2009.

    Examples
    --------
    An isolated pixel has no object neighbor (``T = 0``) and one background
    piece around it (``T̄ = 1``), so it is not simple:

    >>> import numpy as np, pink26
    >>> image = np.zeros((5, 5), dtype=np.uint8)
    >>> image[2, 2] = 1
    >>> t, tbar = pink26.topology.topological_numbers(image, 8)
    >>> int(t[2, 2]), int(tbar[2, 2])
    (0, 1)

    With 6-connectivity the 8 corner voxels around the point are ignored.
    Take a 3x3x3 array indexed ``[z, y, x]`` with the point at the centre
    ``[1, 1, 1]``. The object has two pairs of voxels, at offsets
    ``(dx, dy, dz)`` = (0, 0, 1), (0, 1, 1) and (1, 0, 0), (1, 1, 0) from the
    centre, plus the corner voxel at offset (1, 1, 1). With 6-connectivity
    the pairs are two pieces (``T = 2``) with or without the corner: the
    corner is outside the 18 voxels used, whereas counting over all 26
    voxels (wrongly) would give 1, because the corner joins the pairs. With
    26-connectivity the pairs are already one piece, since (0, 0, 1) and
    (1, 0, 0) share an edge (``T = 1``):

    >>> cube = np.zeros((3, 3, 3), dtype=np.uint8)
    >>> for dx, dy, dz in [(0, 0, 1), (0, 1, 1), (1, 0, 0), (1, 1, 0), (1, 1, 1)]:
    ...     cube[1 + dz, 1 + dy, 1 + dx] = 1
    >>> int(pink26.topology.topological_numbers(cube, 6)[0][1, 1, 1])
    2
    >>> int(pink26.topology.topological_numbers(cube, 26)[0][1, 1, 1])
    1
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._topological_numbers(binary, connectivity)


def simple_points(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Find the simple points of a binary image.

    A point of the object is simple when removing it does not change the
    topology of the image: ``T = 1`` and ``T̄ = 1`` (Bertrand 1994). Background
    points are never simple.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. No default. 18 is not supported.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on simple
        points.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` does not match its
        dimension.
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    topological_numbers, point_types

    References
    ----------
    G. Bertrand, "Simple points, topological numbers and geodesic
    neighborhoods in cubic grids", Pattern Recognition Letters 15(10), 1994.
    M. Couprie, G. Bertrand, "New characterizations of simple points in 2D,
    3D, and 4D discrete spaces", IEEE TPAMI 31(4), 2009.

    Examples
    --------
    An isolated pixel is not simple (removing it deletes a component), while
    a pixel at the end of a line is:

    >>> import numpy as np, pink26
    >>> image = np.zeros((3, 5), dtype=np.uint8)
    >>> image[1, 1:4] = 1
    >>> pink26.topology.simple_points(image, 8)[1].tolist()
    [False, True, False, True, False]
    >>> dot = np.zeros((3, 3), dtype=np.uint8)
    >>> dot[1, 1] = 1
    >>> bool(pink26.topology.simple_points(dot, 8)[1, 1])
    False
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._simple_points(binary, connectivity).view(np.bool_)


def point_types(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Classify every point of a binary image.

    Each point gets one of the codes of :class:`PointType` (background,
    simple, multiple, separating, isolated, interior, other), computed from
    ``T`` and ``T̄``.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. No default. 18 is not supported.

    Returns
    -------
    numpy.ndarray
        New ``uint8`` array with the shape of ``image``; compare it with
        ``PointType`` members (an ``IntEnum``).

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` does not match its
        dimension.
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    PointType, topological_numbers, simple_points

    References
    ----------
    G. Bertrand, "Simple points, topological numbers and geodesic
    neighborhoods in cubic grids", Pattern Recognition Letters 15(10), 1994.
    M. Couprie, G. Bertrand, "New characterizations of simple points in 2D,
    3D, and 4D discrete spaces", IEEE TPAMI 31(4), 2009.

    Examples
    --------
    The pixel of an isolated-pixel image is of type ``ISOLATED``:

    >>> import numpy as np, pink26
    >>> from pink26.topology import PointType
    >>> image = np.zeros((5, 5), dtype=np.uint8)
    >>> image[2, 2] = 1
    >>> types = pink26.topology.point_types(image, 8)
    >>> bool(types[2, 2] == PointType.ISOLATED)
    True
    >>> PointType(int(types[0, 0])).name
    'BACKGROUND'
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._point_types(binary, connectivity)


def point_classes_3d(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Classify every point of a 3D image: volume, surface, curve or junction.

    Each point gets one of the codes of :class:`PointClass3D`, following the
    classification of Malandain, Bertrand and Ayache ([MBA93], Table 1). It
    is computed from ``T`` and ``T̄`` for a 26-connected object, whose
    background is 6-connected. The classes are given in
    :class:`PointClass3D`.

    "Junction" here is a topological notion, read on ``T`` and ``T̄``: it
    holds on thick objects as well as on surfaces and curves one voxel thick.
    It is not the notion of :func:`junction_points`, which only counts object
    neighbors and suits a thin skeleton; see there.

    The digital grid hides some junctions ([MBA93], section 5). For example,
    the foot of a line standing on a flat plate one voxel thick is a ``BORDER``
    point. ``T = 1``, because the first voxel of the line touches the plate
    voxels around the foot. ``T̄ = 1``, because the line voxel fills the only
    face neighbor above the foot, so no background voxel above the foot is
    6-adjacent to it. With ``T = 1`` and ``T̄ = 2`` the point would be
    ``SURFACE``.

    Parameters
    ----------
    image : array_like
        3D array ``(depth, rows, columns)`` of ``bool`` or integers. Any
        nonzero value is an object point. An image of shape ``(1, H, W)`` is
        a 3D image of a plate one voxel thick.
    connectivity : int
        Connectivity of the object: only 26 is defined. No default.

    Returns
    -------
    numpy.ndarray
        New ``uint8`` array with the shape of ``image``; compare it with
        ``PointClass3D`` members (an ``IntEnum``).

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 3D (a 2D image is refused), or ``connectivity``
        is not a 3D connectivity.
    pink26.Pink26Error
        If ``connectivity`` is 6 or 18, or the image is too large.

    See Also
    --------
    PointClass3D, point_types, simple_points, junction_points

    References
    ----------
    [MBA93] G. Malandain, G. Bertrand, N. Ayache, "Topological segmentation
    of discrete surfaces", International Journal of Computer Vision 10(2),
    1993, pp. 183-197.

    Examples
    --------
    A plate one voxel thick: its inside is ``SURFACE``, its edge is
    ``BORDER`` (a simple point). Where a line crosses the plate, every face
    neighbor of the crossing voxel is object, so it is ``INTERIOR``:

    >>> import numpy as np, pink26
    >>> from pink26.topology import PointClass3D
    >>> plate = np.zeros((5, 5, 5), dtype=np.uint8)
    >>> plate[2] = 1
    >>> classes = pink26.topology.point_classes_3d(plate, 26)
    >>> PointClass3D(int(classes[2, 2, 2])).name
    'SURFACE'
    >>> PointClass3D(int(classes[2, 0, 2])).name
    'BORDER'
    >>> plate[:, 2, 2] = 1
    >>> classes = pink26.topology.point_classes_3d(plate, 26)
    >>> PointClass3D(int(classes[2, 2, 2])).name
    'INTERIOR'
    >>> PointClass3D(int(classes[1, 2, 2])).name
    'CURVE'
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._point_classes_3d(binary, connectivity)


def end_points(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Find the end points: object points with exactly 1 object neighbor.

    Use it on a thin object such as a skeleton, to find where its branches
    end. The neighbors counted are the ones of ``connectivity``: 4 or 8 in 2D,
    6 or 26 in 3D. The image is surrounded by an infinite background, so a
    line that crosses the image has its two extreme points as end points.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. No default. 18 is not supported.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on the end
        points.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` does not match its
        dimension.
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    curve_points, junction_points

    References
    ----------
    Pink's ``lptend``. See also [MBA93]: G. Malandain, G. Bertrand,
    N. Ayache, "Topological segmentation of discrete surfaces",
    International Journal of Computer Vision 10(2), 1993, pp. 183-197.

    Examples
    --------
    A "Y" made of three branches of 3 pixels around a center pixel (8-connected):

    >>> import numpy as np, pink26
    >>> y = np.zeros((11, 11), dtype=np.uint8)
    >>> y[5, 5] = 1
    >>> for k in (1, 2, 3):
    ...     y[5 + k, 5] = y[5 - k, 5 - k] = y[5 - k, 5 + k] = 1
    >>> ends = pink26.topology.end_points(y, 8)
    >>> [tuple(int(v) for v in p) for p in np.argwhere(ends)]
    [(2, 2), (2, 8), (8, 5)]
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._end_points(binary, connectivity).view(np.bool_)


def curve_points(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Find the curve points: ``T = 2`` and exactly 2 object neighbors.

    An object point is a curve point when ``T = 2`` (the object around it has
    two pieces, see the module documentation) and it has exactly 2 object
    neighbors in the chosen connectivity (Pink's definition). With
    connectivity 8 or 26 all the points around the point are neighbors, so
    each of the two pieces is a single point: the point sits between exactly
    two points of a thin curve. With connectivity 4 or 6 only the 4 (or 6)
    closest points are counted as neighbors, while ``T`` also looks at the
    diagonal points: a piece may hold a diagonal point as well.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. No default. 18 is not supported.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on the curve
        points.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` does not match its
        dimension.
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    end_points, junction_points, point_classes_3d

    References
    ----------
    Pink's ``lptcurve``. See also [MBA93]: G. Malandain, G. Bertrand,
    N. Ayache, "Topological segmentation of discrete surfaces",
    International Journal of Computer Vision 10(2), 1993, pp. 183-197.

    Examples
    --------
    On the "Y" of :func:`end_points`, the 3 tips are end points, the center
    is a junction, and the 6 other points are curve points:

    >>> import numpy as np, pink26
    >>> y = np.zeros((11, 11), dtype=np.uint8)
    >>> y[5, 5] = 1
    >>> for k in (1, 2, 3):
    ...     y[5 + k, 5] = y[5 - k, 5 - k] = y[5 - k, 5 + k] = 1
    >>> int(pink26.topology.curve_points(y, 8).sum())
    6
    >>> bool(pink26.topology.curve_points(y, 8)[5, 5])
    False
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._curve_points(binary, connectivity).view(np.bool_)


def junction_points(image: ArrayLike, connectivity: int) -> np.ndarray:
    """Find the junction points: object points with at least 3 object neighbors.

    This only counts neighbors (Pink's definition). It describes a thin
    skeleton, where branches meet. On a thick object nearly every point is a
    junction in this sense: in a full 3 x 3 square, with connectivity 8, all 9
    pixels are (a corner has 3 object neighbors, a side pixel 5, the center
    8). Even on a thin skeleton, a meeting point may give several junction
    points: with connectivity 8, when two branches leave it through two sides
    of the pixel that share a corner, their first points touch each other by
    a corner and have 3 object neighbors too.

    The junctions of :func:`point_classes_3d` are a different notion. They
    are read on ``T`` and ``T̄`` (a topological property, valid for thick
    objects too) and not on a neighbor count. Use that function to find
    where surfaces and curves of an object meet.

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. No default. 18 is not supported.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on the
        junction points.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 2D or 3D, or ``connectivity`` does not match its
        dimension.
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    end_points, curve_points, point_classes_3d

    References
    ----------
    Pink's ``lptjunction``. See also [MBA93]: G. Malandain, G. Bertrand,
    N. Ayache, "Topological segmentation of discrete surfaces",
    International Journal of Computer Vision 10(2), 1993, pp. 183-197.

    Examples
    --------
    On the "Y" of :func:`end_points`, only the center has 3 object neighbors:

    >>> import numpy as np, pink26
    >>> y = np.zeros((11, 11), dtype=np.uint8)
    >>> y[5, 5] = 1
    >>> for k in (1, 2, 3):
    ...     y[5 + k, 5] = y[5 - k, 5 - k] = y[5 - k, 5 + k] = 1
    >>> junctions = pink26.topology.junction_points(y, 8)
    >>> [tuple(int(v) for v in p) for p in np.argwhere(junctions)]
    [(5, 5)]

    On a thick object, almost every point counts:

    >>> square = np.zeros((5, 5), dtype=np.uint8)
    >>> square[1:4, 1:4] = 1
    >>> int(pink26.topology.junction_points(square, 8).sum())
    9
    """
    binary, connectivity = _prepare(image, connectivity)
    return _core._junction_points(binary, connectivity).view(np.bool_)

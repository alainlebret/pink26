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

"""Homotopic skeletons of binary images.

Vocabulary
----------
Think of a 2D binary image as a set of pixels, the *object*; everything else
is the *background*. A pixel of the object is *simple* when removing it does
not change the topology (see :mod:`pink26.topology`): no component of the
object appears or disappears, no hole is created or filled. A *homotopic
thinning* removes simple points one at a time. Each removal keeps the
topology, so the result has exactly the topology of the input: the same
connected components of the object, the same holes in 2D, and in 3D the same
cavities and tunnels. The result is always a subset of the input.

Which simple point goes first changes the shape of the result, not its
topology. The *priority* image decides: among the simple points, the one with
the lowest priority is removed first. By default the priority is the squared
Euclidean distance to the background (:func:`pink26.distance.distance_map`),
so the object is peeled from its boundary inwards and the skeleton stays near
the middle of the object. Points of the *inhibit* image are never removed.

The image is surrounded by an infinite background, so an object that touches
the border of the array is thinned as if the outside were background: a bar
that crosses the whole image shrinks to a point.

* :func:`ultimate_skeleton` removes simple points until none is left outside
  the inhibit image: the thinnest set with the topology of the input.
* :func:`curvilinear_skeleton` also keeps the points where the object is
  locally a curve, so the branches of the object stay as thin curves.
* :func:`parallel_skeleton` thins the object by removing many points at once
  (critical kernels), with the same families of results (ultimate,
  curvilinear, and in 3D surface) and a symmetric or asymmetric variant.
* :func:`zhang_wang_thinning` and :func:`guo_hall_thinning` are two classic 2D
  parallel thinnings, given for comparison: they have no topology proof.

References
----------
G. Bertrand, M. Couprie, "Transformations topologiques discretes", in
Geometrie discrete et images numeriques (D. Coeurjolly, A. Montanvert,
J.-M. Chassery, eds), Hermes, 2007, pp. 187-209.

G. Bertrand, M. Couprie, "Two-dimensional parallel thinning algorithms based
on critical kernels", J. Math. Imaging Vis. 31(1), 2008, pp. 35-56.

G. Bertrand, M. Couprie, "Powerful parallel and symmetric 3D thinning schemes
based on critical kernels", J. Math. Imaging Vis. 48(1), 2014, pp. 134-148.

M. Couprie, G. Bertrand, "Asymmetric parallel 3D thinning scheme and
algorithms based on isthmuses", Pattern Recognit. Lett. 76, 2016, pp. 22-31.

Y. Y. Zhang, P. S. P. Wang, "A modified parallel thinning algorithm", Proc.
9th ICPR, 1988, pp. 1023-1025.

Z. Guo, R. W. Hall, "Fast fully parallel thinning algorithms", CVGIP: Image
Understanding 55(3), 1992, pp. 317-328.
"""

from __future__ import annotations

import operator

import numpy as np
from numpy.typing import ArrayLike

from pink26 import _core

_SHAPES = {"ultimate": 0, "curvilinear": 1, "surface": 2}

__all__ = [
    "ultimate_skeleton",
    "curvilinear_skeleton",
    "parallel_skeleton",
    "zhang_wang_thinning",
    "guo_hall_thinning",
]

_INT32_MIN = np.iinfo(np.int32).min
_INT32_MAX = np.iinfo(np.int32).max


def _prepare_image(image: ArrayLike, connectivity: int) -> tuple[np.ndarray, int]:
    """Check the image and the connectivity; return a C-contiguous 0/1 uint8 array."""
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


def _prepare_priority(priority: ArrayLike | None, shape: tuple[int, ...]) -> np.ndarray | None:
    """Check the priority; return None or a C-contiguous array the C code accepts."""
    if priority is None:
        return None
    array = np.asarray(priority)
    kind = array.dtype.kind
    if kind == "b":
        raise TypeError("priority must not be a bool array: use uint8 or int32 values")
    if kind not in "iuf":
        raise TypeError(
            f"unsupported priority dtype {array.dtype}: expected uint8, int32, "
            "float32 or float64 (other integer types are converted if their "
            "values fit in int32)"
        )
    if array.shape != shape:
        raise ValueError(
            f"priority has shape {array.shape}, expected the shape of the image {shape}"
        )
    if kind == "f":
        if array.dtype.itemsize not in (4, 8):
            raise TypeError(
                f"unsupported priority dtype {array.dtype}: expected float32 or float64"
            )
        if not array.dtype.isnative:
            array = array.astype(array.dtype.newbyteorder("="))
    elif array.dtype not in (np.uint8, np.int32):
        if array.size and (int(array.min()) < _INT32_MIN or int(array.max()) > _INT32_MAX):
            raise ValueError(
                f"priority values do not fit in int32 (dtype {array.dtype}): "
                "rescale them, for example with numpy.unique(..., return_inverse=True)"
            )
        array = array.astype(np.int32)
    return np.ascontiguousarray(array)


def _prepare_inhibit(inhibit: ArrayLike | None, shape: tuple[int, ...]) -> np.ndarray | None:
    """Check the inhibit image; return None or a C-contiguous 0/1 uint8 array."""
    if inhibit is None:
        return None
    array = np.asarray(inhibit)
    if array.dtype.kind not in "biu":
        raise TypeError(
            f"unsupported inhibit dtype {array.dtype}: expected bool or integer "
            "(any nonzero value is an inhibited point)"
        )
    if array.shape != shape:
        raise ValueError(
            f"inhibit has shape {array.shape}, expected the shape of the image {shape}"
        )
    return np.ascontiguousarray(array != 0, dtype=np.uint8)


def _run(function, image, connectivity, priority, inhibit) -> np.ndarray:
    binary, connectivity = _prepare_image(image, connectivity)
    priority = _prepare_priority(priority, binary.shape)
    inhibit = _prepare_inhibit(inhibit, binary.shape)
    return function(binary, connectivity, priority, inhibit).view(np.bool_)


def ultimate_skeleton(
    image: ArrayLike,
    connectivity: int,
    priority: ArrayLike | None = None,
    inhibit: ArrayLike | None = None,
) -> np.ndarray:
    """Compute the ultimate homotopic skeleton of a binary image.

    Repeats until no point changes: take, among the simple points of the
    object that are not in ``inhibit``, the one with the lowest priority, and
    remove it. The result has the topology of the input and no simple point
    left outside ``inhibit``: it is the thinnest set with that topology. A
    component without holes (2D), or without tunnels and cavities (3D),
    usually shrinks to a single point; an annulus becomes a closed curve; a
    torus a closed curve around its hole.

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
    priority : array_like, optional
        Same shape as ``image``; the lowest values are removed first. By
        default, the squared Euclidean distance to the background. Accepted
        dtypes: ``uint8``, ``int32``, ``float32``, ``float64``; other integer
        types are converted to ``int32`` when all their values fit. A ``bool``
        array is refused. Only the order of the values matters for this
        function: two priorities that sort the points in the same way give
        the same skeleton. Non-integer or very large values are replaced by
        their rank. NaN is refused. Values on the background are ignored.
    inhibit : array_like, optional
        Same shape as ``image``, ``bool`` or integers: the nonzero points are
        never removed (they stay in the result if they are object points).

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on the
        skeleton.

    Raises
    ------
    TypeError
        If ``image`` or ``inhibit`` has a floating-point dtype, ``priority``
        has a ``bool`` or unsupported dtype, or ``connectivity`` is not an
        integer.
    ValueError
        If ``image`` is not 2D or 3D, ``connectivity`` does not match its
        dimension, ``priority`` or ``inhibit`` has another shape than
        ``image``, ``priority`` holds NaN, or an integer ``priority`` does not
        fit in ``int32``.
    pink26.Pink26Error
        If ``connectivity`` is 18, or the image is too large.

    See Also
    --------
    curvilinear_skeleton, pink26.topology.simple_points,
    pink26.distance.distance_map

    References
    ----------
    G. Bertrand, M. Couprie, "Transformations topologiques discretes", in
    Geometrie discrete et images numeriques, Hermes, 2007, pp. 187-209.

    Examples
    --------
    A disk has no hole: its ultimate skeleton is one point.

    >>> import numpy as np, pink26
    >>> y, x = np.ogrid[-6:7, -6:7]
    >>> disk = x**2 + y**2 <= 25
    >>> skeleton = pink26.skeleton.ultimate_skeleton(disk, 8)
    >>> int(skeleton.sum())
    1

    A ring keeps its hole: it becomes a closed curve, much thinner than the
    ring, whose pixels are all on the ring.

    >>> ring = (x**2 + y**2 <= 25) & (x**2 + y**2 >= 9)
    >>> curve = pink26.skeleton.ultimate_skeleton(ring, 8)
    >>> bool(curve.sum() < ring.sum()) and bool((curve <= ring).all())
    True

    Points of ``inhibit`` are never removed:

    >>> inhibit = np.zeros_like(disk)
    >>> inhibit[6, 1] = True
    >>> skeleton = pink26.skeleton.ultimate_skeleton(disk, 8, inhibit=inhibit)
    >>> bool(skeleton[6, 1])
    True
    """
    return _run(_core._ultimate_skeleton, image, connectivity, priority, inhibit)


def curvilinear_skeleton(
    image: ArrayLike,
    connectivity: int,
    priority: ArrayLike | None = None,
    inhibit: ArrayLike | None = None,
) -> np.ndarray:
    """Compute the curvilinear homotopic skeleton of a binary image.

    The same thinning as :func:`ultimate_skeleton`, except that the points
    where the object is locally a curve (an *isthmus*, a point with
    ``T > 1`` in the sense of :mod:`pink26.topology`) are kept as well. The
    branches of the object stay as thin curves: a thick cross becomes a thin
    cross with its four arms, where the ultimate skeleton reduces it to a
    point. The result has the topology of the input.

    Two things to know about this transformation (they come from Pink's
    implementation of [BC07] (Bertrand and Couprie 2007, listed in the
    README), not from the method as published):

    * The ends of the curves may move inward: the end of a thick branch is
      kept a little inside the branch, not at its tip.
    * It is not idempotent. On a curve that is already one pixel thick, the
      end points are simple and not protected, so they are removed: each new
      call shortens every open curve by one pixel at each end. The result
      usually still has simple points (the ends of the curves).

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 4 or 8 for a 2D image, 6 or 26 for a 3D
        image. No default. 18 is not supported.
    priority : array_like, optional
        As for :func:`ultimate_skeleton`. In 2D only the order of the values
        matters; in 3D the differences between the values matter too (Pink
        orders the points by ``30 * priority + d``, where ``d`` breaks ties
        by direction), so priorities ``p`` and ``100 * p`` can give different,
        equally valid, 3D skeletons.
    inhibit : array_like, optional
        As for :func:`ultimate_skeleton`.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on the
        skeleton.

    Raises
    ------
    TypeError, ValueError, pink26.Pink26Error
        As for :func:`ultimate_skeleton`.

    See Also
    --------
    ultimate_skeleton, pink26.topology.point_types

    References
    ----------
    G. Bertrand, M. Couprie, "Transformations topologiques discretes", in
    Geometrie discrete et images numeriques, Hermes, 2007, pp. 187-209.

    Examples
    --------
    A thick bar becomes a thin curve, not a point. A bar one pixel thick
    loses its two end pixels:

    >>> import numpy as np, pink26
    >>> bar = np.zeros((5, 12), dtype=bool)
    >>> bar[1:4, 1:11] = True
    >>> curve = pink26.skeleton.curvilinear_skeleton(bar, 8)
    >>> int(curve.sum()) > 1
    True
    >>> thin = np.zeros((3, 9), dtype=bool)
    >>> thin[1, 1:8] = True
    >>> pink26.skeleton.curvilinear_skeleton(thin, 8)[1].tolist()
    [False, False, True, True, True, True, True, False, False]
    """
    return _run(_core._curvilinear_skeleton, image, connectivity, priority, inhibit)


def _prepare_max_steps(max_steps: int | None) -> int:
    """Return the C value of max_steps: -1 (until stability) for None."""
    if max_steps is None:
        return -1
    try:
        value = operator.index(max_steps)
    except TypeError:
        raise TypeError(
            f"max_steps must be an integer or None, got {type(max_steps).__name__}"
        ) from None
    if not _INT32_MIN <= value <= _INT32_MAX:
        raise ValueError(f"max_steps {value} does not fit in int32")
    return value


def parallel_skeleton(
    image: ArrayLike,
    connectivity: int,
    shape: str = "ultimate",
    symmetric: bool = True,
    max_steps: int | None = None,
    inhibit: ArrayLike | None = None,
) -> np.ndarray:
    """Thin a binary image in parallel with critical kernels.

    A sequential thinning (:func:`ultimate_skeleton`) removes one simple point
    at a time. A *parallel* thinning removes many points in each step, so it
    needs far fewer steps, but it must be careful: two simple points can be
    removed together only if the topology survives. The two pixels of a
    two-pixel segment are both simple, yet removing both erases the segment.
    The *critical kernel* method of Bertrand decides which points may go
    together: the simple points are all removed at once, except that each
    small configuration of simple points that would change the topology if it
    disappeared completely (two neighbouring pixels, two diagonal pixels, a
    2 x 2 square; in 3D a few more around an edge or a vertex) keeps at
    least one point. Whatever the choice, the result has the topology of the
    input: the same components and holes in 2D, the same components, tunnels
    and cavities in 3D. It is a subset of the input.

    Each step removes the points that may go; the steps repeat until nothing
    changes, or for ``max_steps`` steps.

    **Symmetric or asymmetric.** The *symmetric* version keeps *all* the
    points of every such configuration. It treats the same way two
    configurations that are images of each other by a rotation or a mirror
    of the grid, so a rotated object gives the rotated result, but it keeps a
    small core where one point would do. The *asymmetric* version keeps *one*
    point per configuration, chosen by a fixed rule, and thins further: it
    reaches one point for a disk or a ball, but a rotated object may give a
    slightly different result.

    **Shape of the result** (``shape``):

    * ``"ultimate"``: thin as far as possible. A component without hole (2D),
      or without tunnel and cavity (3D), becomes a point (asymmetric) or a
      small core, for example a 2 x 2 block for a square of even side
      (symmetric); an annulus becomes a closed curve.
    * ``"curvilinear"``: also keep the points where the object is locally a
      curve (1D isthmuses), so the branches stay as thin curves.
    * ``"surface"`` (3D only): keep the points where the object is locally
      a surface (2D isthmuses): a plate stays a surface at most two voxels
      thick.

    Combinations provided, with the function of Pink used (``connectivity``
    8 in 2D, 26 in 3D):

    ============  ==========  ===================  ===========================
    ``shape``     symmetric   2D                   3D
    ============  ==========  ===================  ===========================
    ultimate      True        ``lskelMK2``         ``lskelMK3``
    ultimate      False       ``lskelNK2b``        ``lskelAMK3``
    curvilinear   True        ``lskelCK2``         ``lskelCK3a``
    curvilinear   False       not provided         ``lskelACK3a``
    surface       True        no meaning in 2D     ``lskelSK3``
    surface       False       no meaning in 2D     not provided
    ============  ==========  ===================  ===========================

    Parameters
    ----------
    image : array_like
        2D array ``(rows, columns)`` or 3D array ``(depth, rows, columns)``
        of ``bool`` or integers. Any nonzero value is an object point.
    connectivity : int
        Connectivity of the object: 8 for a 2D image, 26 for a 3D image (the
        background uses 4 or 6). There is no default. Pink defines these
        thinnings only for 8- and 26-connected objects: 4 and 6 are
        refused.
    shape : {"ultimate", "curvilinear", "surface"}, default "ultimate"
        What the result keeps, see above.
    symmetric : bool, default True
        Symmetric or asymmetric algorithm, see above. It must be a ``bool``
        (``1`` is refused).
    max_steps : int or None, default None
        Maximal number of parallel steps. ``None`` (or any negative value):
        until no point changes. ``0``: return a copy of the image. With
        ``k > 0``: at most ``k`` steps. The result after ``k + 1`` steps is a
        subset of the result after ``k`` steps.
    inhibit : array_like, optional
        Same shape as ``image``, ``bool`` or integers: the nonzero points
        that belong to the object are never removed. Inhibited points
        outside the object are ignored.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``, ``True`` on the
        result.

    Raises
    ------
    TypeError
        If ``image`` or ``inhibit`` has a floating-point dtype,
        ``connectivity`` or ``max_steps`` is not an integer, or ``symmetric`` is
        not a ``bool``.
    ValueError
        If ``image`` is not 2D or 3D, ``shape`` is not one of the three
        names (any other value, even a non-string), ``shape`` is ``"surface"``
        for a 2D image, ``connectivity`` does not match the dimension, or
        ``inhibit`` has another shape than ``image``.
    pink26.Pink26Error
        If ``connectivity`` is 4 or 6, for the combinations not provided
        (see the table), or if the image is too large.

    Notes
    -----
    The following points are properties of the algorithms, not errors.

    * *The 3D results differ from Pink's commands* (``skel_MK3``,
      ``skel_AMK``, ``skel_CK3a``, ``skel_ACK3a``, ``skel_SK3``). pink26
      corrected three defects that were proved on Pink: the voxels of the
      object that meet at a vertex of the grid (for example three voxels
      pairwise adjacent by an edge) could be removed altogether by Pink; two voxels
      sharing only a vertex, or a digital line along (1, -1, 1), could
      vanish depending on the orientation; and the raster scan order decided
      between overlapping configurations, so the symmetric results depended
      on the orientation. The first defect comes from the papers: [BC14]
      Prop. 13 is false for d = 0 (counterexample: the triangle of voxels
      (0, 0, 0), (1, 1, 0), (0, 1, 1) of a 2 x 2 x 2 block). The corrected
      symmetric 3D results keep a little more voxels than Pink's (about 5 %
      more for ``lskelMK3``, 1 % for ``lskelSK3``, on random images) and
      commute with the permutations of the axes and the mirrors. The 2D
      functions are Pink's code unchanged.
    * ``"curvilinear"`` and ``"surface"`` are *not idempotent*: an isthmus is protected only
      during one call, so thinning a result again may remove more (the ends of the
      curves, for example), and ``k`` steps followed by a call until
      stability need not give the result of a single call. The ``"ultimate"``
      versions are idempotent.
    * The ultimate symmetric result may keep a small core (a 2 x 2 block for
      a square of even side), the asymmetric one a single point.

    See Also
    --------
    ultimate_skeleton, curvilinear_skeleton, zhang_wang_thinning,
    guo_hall_thinning

    References
    ----------
    [BC08] G. Bertrand, M. Couprie, "Two-dimensional parallel thinning
    algorithms based on critical kernels", J. Math. Imaging Vis. 31(1), 2008,
    pp. 35-56 (2D).

    [BC14] G. Bertrand, M. Couprie, "Powerful parallel and symmetric 3D
    thinning schemes based on critical kernels", J. Math. Imaging Vis. 48(1),
    2014, pp. 134-148 (symmetric 3D).

    [CB16] M. Couprie, G. Bertrand, "Asymmetric parallel 3D thinning scheme
    and algorithms based on isthmuses", Pattern Recognit. Lett. 76, 2016,
    pp. 22-31 (asymmetric 3D).

    G. Bertrand, "On critical kernels", C. R. Math. 345(7), 2007,
    pp. 363-367.

    Examples
    --------
    A bar 2 pixels thick and 6 long. The asymmetric thinning reaches one
    point. The symmetric one cannot choose one pixel of the middle rather
    than another, so it keeps the 2 x 2 block at the center:

    >>> import numpy as np, pink26
    >>> bar = np.zeros((6, 10), dtype=bool)
    >>> bar[2:4, 2:8] = True
    >>> symmetric = pink26.skeleton.parallel_skeleton(bar, 8)
    >>> asymmetric = pink26.skeleton.parallel_skeleton(bar, 8, symmetric=False)
    >>> int(symmetric.sum()), int(asymmetric.sum())
    (4, 1)

    One step removes the border of the object, and the result never grows:

    >>> one_step = pink26.skeleton.parallel_skeleton(bar, 8, max_steps=1)
    >>> int(one_step.sum()) < int(bar.sum())
    True
    """
    binary, connectivity = _prepare_image(image, connectivity)
    if not isinstance(shape, str) or shape not in _SHAPES:
        raise ValueError(
            f"unknown shape {shape!r}: expected 'ultimate', 'curvilinear' or 'surface'"
        )
    if not isinstance(symmetric, (bool, np.bool_)):
        raise TypeError(f"symmetric must be a bool, got {type(symmetric).__name__}")
    steps = _prepare_max_steps(max_steps)
    inhibit = _prepare_inhibit(inhibit, binary.shape)
    result = _core._parallel_skeleton(
        binary, connectivity, _SHAPES[shape], int(symmetric), steps, inhibit
    )
    return result.view(np.bool_)


def zhang_wang_thinning(image: ArrayLike, max_steps: int | None = None) -> np.ndarray:
    """Thin a 2D binary image with the Zhang-Wang parallel algorithm.

    In each step, every object pixel that has 2 to 6 object neighbours (among
    its 8 neighbours) and whose neighbours, taken around it, form exactly one
    group of object pixels is removed, all at once, except where the object is
    two pixels thick (according to Pink's source comment, this is Zhang and
    Wang's correction of the older Zhang-Suen algorithm). The steps
    repeat until nothing changes. The object is 8-connected.

    .. warning::
       This algorithm has no topology proof and Pink states that it may not
       preserve the topology: it can disconnect an object or erase a small
       part of it. It is given to compare with the critical-kernel
       thinnings (:func:`parallel_skeleton`), which are proved.

    Parameters
    ----------
    image : array_like
        2D array of ``bool`` or integers. Any nonzero value is an object
        point.
    max_steps : int or None, default None
        Maximal number of parallel steps; ``None`` (or any negative value)
        runs until no point changes, ``0`` returns a copy of the image.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype or ``max_steps`` is not an
        integer.
    ValueError
        If ``image`` is not a 2D array.
    pink26.Pink26Error
        If the image is too large.

    See Also
    --------
    guo_hall_thinning, parallel_skeleton

    References
    ----------
    Y. Y. Zhang, P. S. P. Wang, "A modified parallel thinning algorithm",
    Proc. 9th International Conference on Pattern Recognition, 1988,
    pp. 1023-1025. Pink function: ``lskelzhangwang``.

    Examples
    --------
    A bar 3 pixels thick becomes a thin line inside it:

    >>> import numpy as np, pink26
    >>> bar = np.zeros((7, 14), dtype=bool)
    >>> bar[2:5, 2:12] = True
    >>> thin = pink26.skeleton.zhang_wang_thinning(bar)
    >>> bool((thin <= bar).all()) and 0 < int(thin.sum()) < int(bar.sum())
    True
    """
    binary, _ = _prepare_image(image, 8)
    if binary.ndim != 2:
        raise ValueError(f"expected a 2D array, got {binary.ndim}D")
    steps = _prepare_max_steps(max_steps)
    return _core._zhang_wang_thinning(binary, steps).view(np.bool_)


def guo_hall_thinning(
    image: ArrayLike, variant: int = 1, max_steps: int | None = None
) -> np.ndarray:
    """Thin a 2D binary image with the Guo-Hall parallel algorithm.

    In each step, every object pixel on the border of the object (it has a
    background 4-neighbour) with more than 2 object neighbours, whose
    neighbours, taken around it, form exactly one group of object pixels, is
    removed, all at once, except some configurations that depend on the
    variant. The steps repeat until nothing changes. The object is
    8-connected.

    .. warning::
       Like :func:`zhang_wang_thinning`, these algorithms are not proved to
       preserve the topology: they may disconnect an object or remove a
       component. They are given to compare with the critical-kernel
       thinnings (:func:`parallel_skeleton`), which are proved.

    Parameters
    ----------
    image : array_like
        2D array of ``bool`` or integers. Any nonzero value is an object
        point.
    variant : {1, 2, 3}, default 1
        1: the first algorithm of Guo and Hall (a test on an L-shaped
        configuration two pixels away). 2: three tests on diagonal
        configurations instead. 3: variant 2, and two kinds of end pixels
        are removed too.
    max_steps : int or None, default None
        Maximal number of parallel steps; ``None`` (or any negative value)
        runs until no point changes, ``0`` returns a copy of the image.

    Returns
    -------
    numpy.ndarray
        New ``bool`` array with the shape of ``image``.

    Raises
    ------
    TypeError
        If ``image`` has a floating-point dtype, or ``variant`` or
        ``max_steps`` is not an integer.
    ValueError
        If ``image`` is not a 2D array or ``variant`` is not 1, 2 or 3.
    pink26.Pink26Error
        If the image is too large.

    See Also
    --------
    zhang_wang_thinning, parallel_skeleton

    References
    ----------
    Z. Guo, R. W. Hall, "Fast fully parallel thinning algorithms", CVGIP:
    Image Understanding 55(3), 1992, pp. 317-328. Pink function:
    ``lskelguohall`` (variants 1, 2, 3 are the commands 8, 9, 10 of
    ``skelpar``).

    Examples
    --------
    A bar 3 pixels thick becomes a thin line inside it:

    >>> import numpy as np, pink26
    >>> bar = np.zeros((7, 14), dtype=bool)
    >>> bar[2:5, 2:12] = True
    >>> thin = pink26.skeleton.guo_hall_thinning(bar)
    >>> bool((thin <= bar).all()) and 0 < int(thin.sum()) < int(bar.sum())
    True
    """
    binary, _ = _prepare_image(image, 8)
    if binary.ndim != 2:
        raise ValueError(f"expected a 2D array, got {binary.ndim}D")
    try:
        variant = operator.index(variant)
    except TypeError:
        raise TypeError(f"variant must be an integer, got {type(variant).__name__}") from None
    steps = _prepare_max_steps(max_steps)
    return _core._guo_hall_thinning(binary, variant, steps).view(np.bool_)

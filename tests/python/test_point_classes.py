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

"""Tests of the 3D point classes and of the end, curve and junction selectors."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from pink26 import Pink26Error
from pink26 import topology as topo
from pink26.topology import PointClass3D, PointType

C = PointClass3D


def volume(shape, *points):
    image = np.zeros(shape, dtype=np.uint8)
    for z, y, x in points:
        image[z, y, x] = 1
    return image


def class_at(image, point):
    return topo.point_classes_3d(image, 26)[point]


def pyramid(image, cz, cy, cx, depth, sign):
    """Hollow pyramid: layer k (k = |dx| + |dy|) at height cz + sign * k."""
    for dy in range(-depth, depth + 1):
        for dx in range(-depth, depth + 1):
            level = abs(dx) + abs(dy)
            if level <= depth:
                image[cz + sign * level, cy + dy, cx + dx] = 1


def test_enum_values():
    assert [int(c) for c in PointClass3D] == list(range(10))
    assert PointClass3D.BACKGROUND == 0
    assert PointClass3D.SURFACES_CURVES_JUNCTION == 9
    assert PointClass3D(5).name == "CURVES_JUNCTION"


def test_reference_shapes():
    zyx = np.indices((7, 7, 7)) - 3
    ball = (zyx**2).sum(axis=0) <= 4
    assert class_at(ball, (3, 3, 3)) == C.INTERIOR

    assert class_at(volume((3, 3, 3), (1, 1, 1)), (1, 1, 1)) == C.ISOLATED

    cube = np.zeros((5, 5, 5), dtype=np.uint8)
    cube[1:4, 1:4, 1:4] = 1
    assert class_at(cube, (1, 1, 1)) == C.BORDER

    line = np.zeros((3, 3, 7), dtype=np.uint8)
    line[1, 1, 1:6] = 1
    assert class_at(line, (1, 1, 3)) == C.CURVE

    # Three lines along cube diagonals (axis lines would cover the 6 face neighbors).
    star = np.zeros((5, 5, 5), dtype=np.uint8)
    for k in range(-2, 3):
        star[2 + k, 2 + k, 2 + k] = 1
        star[2 - k, 2 + k, 2 + k] = 1
        star[2 + k, 2 - k, 2 + k] = 1
    assert class_at(star, (2, 2, 2)) == C.CURVES_JUNCTION

    plate = np.zeros((3, 5, 5), dtype=np.uint8)
    plate[1] = 1
    assert class_at(plate, (1, 2, 2)) == C.SURFACE

    # Tip of a hollow pyramid with a line standing on it.
    funnel = np.zeros((7, 9, 9), dtype=np.uint8)
    pyramid(funnel, 3, 4, 4, 3, -1)
    funnel[4:7, 4, 4] = 1
    assert class_at(funnel, (3, 4, 4)) == C.SURFACE_CURVE_JUNCTION

    # Common line of three half-planes.
    planes = np.zeros((5, 5, 5), dtype=np.uint8)  # [z, y, x]
    for y in range(5):
        for k in range(3):
            planes[2, y, 2 - k] = 1
            planes[2 + k, y, 2 + k] = 1
            planes[2 - k, y, 2 + k] = 1
    assert class_at(planes, (2, 2, 2)) == C.SURFACES_JUNCTION

    # Two hollow pyramids meeting at their tips.
    hourglass = np.zeros((9, 9, 9), dtype=np.uint8)
    pyramid(hourglass, 4, 4, 4, 3, -1)
    pyramid(hourglass, 4, 4, 4, 3, 1)
    assert class_at(hourglass, (4, 4, 4)) == C.SURFACES_CURVES_JUNCTION
    assert class_at(hourglass, (0, 0, 0)) == C.BACKGROUND


def test_foot_of_line_on_flat_plate_is_border():
    flat = np.zeros((5, 7, 7), dtype=np.uint8)
    flat[1] = 1
    flat[2:5, 3, 3] = 1
    assert class_at(flat, (1, 3, 3)) == C.BORDER


@pytest.mark.parametrize("density", [0.3, 0.6])
def test_consistent_with_point_types(density):
    rng = np.random.default_rng(26)
    image = rng.random((8, 10, 12)) < density
    classes = topo.point_classes_3d(image, 26)
    types = topo.point_types(image, 26)
    simple = topo.simple_points(image, 26)
    assert ((classes == C.BORDER) == simple).all()
    assert ((classes == C.INTERIOR) == (types == PointType.INTERIOR)).all()
    assert ((classes == C.ISOLATED) == (types == PointType.ISOLATED)).all()
    assert ((classes == C.BACKGROUND) == ~image).all()
    surface_like = (classes == C.SURFACE) | (classes == C.SURFACES_JUNCTION)
    assert (surface_like == (types == PointType.OTHER)).all()
    assert len(np.unique(classes)) >= 6


def grid_variants(image):
    """Yield the image rotated and flipped in several ways (single arrays)."""
    yield np.rot90(image, 1, axes=(1, 2))
    yield np.rot90(image, 2, axes=(1, 2))
    yield np.flip(image, axis=0)
    yield np.flip(image, axis=2)
    yield np.transpose(image, (0, 2, 1))


def test_rotation_invariance():
    rng = np.random.default_rng(7)
    image = rng.random((7, 8, 9)) < 0.45
    for function in (topo.point_classes_3d, topo.end_points, topo.curve_points,
                     topo.junction_points):
        base = function(image, 26)
        for k, variant in enumerate(grid_variants(image)):
            expected = list(grid_variants(base))[k]
            assert (function(np.ascontiguousarray(variant), 26) == expected).all()
    image2d = rng.random((9, 11)) < 0.5
    for connectivity in (4, 8):
        for function in (topo.end_points, topo.curve_points, topo.junction_points):
            base = function(image2d, connectivity)
            assert (function(np.rot90(image2d), connectivity) == np.rot90(base)).all()
            assert (function(np.flip(image2d, 1), connectivity) == np.flip(base, 1)).all()


def y_shape_2d():
    image = np.zeros((11, 11), dtype=np.uint8)
    image[5, 5] = 1
    for k in range(1, 4):
        image[5 + k, 5] = 1
        image[5 - k, 5 - k] = 1
        image[5 - k, 5 + k] = 1
    return image


def test_y_skeleton():
    y = y_shape_2d()
    ends = topo.end_points(y, 8)
    junctions = topo.junction_points(y, 8)
    curves = topo.curve_points(y, 8)
    assert ends.dtype == np.bool_ and ends.shape == y.shape
    assert ends.sum() == 3 and junctions.sum() == 1 and curves.sum() == 6
    assert junctions[5, 5]
    assert {tuple(p) for p in np.argwhere(ends)} == {(8, 5), (2, 2), (2, 8)}
    assert not (ends & junctions).any() and not (ends & curves).any()


def test_thick_object_junctions_count_neighbors():
    square = np.zeros((5, 5), dtype=np.uint8)
    square[1:4, 1:4] = 1
    assert topo.junction_points(square, 8).sum() == 9


def test_objects_touching_the_border():
    line = np.ones((1, 6), dtype=np.uint8)
    ends = topo.end_points(line, 8)
    assert ends.tolist() == [[True, False, False, False, False, True]]


def test_one_plane_3d_image():
    plate = np.ones((1, 5, 5), dtype=np.uint8)
    classes = topo.point_classes_3d(plate, 26)
    assert classes[0, 2, 2] == C.SURFACE


def test_empty_and_full_images():
    empty = np.zeros((4, 5, 6), dtype=np.uint8)
    assert (topo.point_classes_3d(empty, 26) == C.BACKGROUND).all()
    for function in (topo.end_points, topo.curve_points, topo.junction_points):
        assert not function(empty, 26).any()
    full = np.ones((4, 5, 6), dtype=np.uint8)
    # The 2 x 3 x 4 inner points see no background (INTERIOR); each of the
    # other 120 - 24 = 96 points is simple (BORDER), the outside being background.
    classes = topo.point_classes_3d(full, 26)
    assert (classes == C.INTERIOR).sum() == 24
    assert (classes == C.BORDER).sum() == 96
    full4 = np.ones((4, 4, 4), dtype=np.uint8)
    classes4 = topo.point_classes_3d(full4, 26)
    assert (classes4 == C.INTERIOR).sum() == 8
    assert (classes4 == C.BORDER).sum() == 56


@pytest.mark.parametrize("dtype", [bool, np.uint8, np.int64])
def test_input_dtypes(dtype):
    rng = np.random.default_rng(3)
    base = rng.random((6, 7, 8)) < 0.4
    image = base.astype(dtype) * (5 if dtype is np.int64 else 1)
    assert (topo.point_classes_3d(image, 26) == topo.point_classes_3d(base, 26)).all()
    for function in (topo.end_points, topo.curve_points, topo.junction_points):
        assert (function(image, 26) == function(base, 26)).all()


@pytest.mark.parametrize(
    "function", [topo.point_classes_3d, topo.end_points, topo.curve_points, topo.junction_points]
)
def test_errors(function):
    cube = np.zeros((4, 4, 4), dtype=np.uint8)
    with pytest.raises(TypeError):
        function(cube.astype(np.float32), 26)
    with pytest.raises(TypeError):
        function(cube, 26.0)
    with pytest.raises(Pink26Error):
        function(cube, 18)
    with pytest.raises(ValueError):
        function(np.zeros(5, dtype=np.uint8), 26)


def test_classification_specific_errors():
    plane = np.zeros((4, 4), dtype=np.uint8)
    with pytest.raises(ValueError):
        topo.point_classes_3d(plane, 8)
    with pytest.raises(Pink26Error, match="Malandain-Bertrand-Ayache"):
        topo.point_classes_3d(np.zeros((4, 4, 4), dtype=np.uint8), 6)


@pytest.mark.parametrize("function", [topo.end_points, topo.curve_points, topo.junction_points])
def test_selector_connectivity_mismatch(function):
    with pytest.raises(ValueError):
        function(np.zeros((4, 4), dtype=np.uint8), 26)
    with pytest.raises(ValueError):
        function(np.zeros((4, 4, 4), dtype=np.uint8), 8)


def test_concurrent_calls():
    volumes = [np.random.default_rng(s).random((20, 20, 20)) < 0.5 for s in range(8)]
    functions = [
        lambda v: topo.point_classes_3d(v, 26),
        lambda v: topo.curve_points(v, 26),
        lambda v: topo.end_points(v, 6),
        lambda v: topo.junction_points(v, 26),
    ]
    for function in functions:
        sequential = [function(v) for v in volumes]
        with ThreadPoolExecutor(max_workers=8) as pool:
            parallel = list(pool.map(function, volumes * 4))
        for k, result in enumerate(parallel):
            assert (result == sequential[k % 8]).all()


def neighbor_counts(image, connectivity):
    """Number of object neighbors of every pixel; the outside counts as background."""
    padded = np.pad(image.astype(int), 1)
    rows, cols = image.shape
    if connectivity == 4:
        offsets = [(-1, 0), (1, 0), (0, -1), (0, 1)]
    else:
        offsets = [(dy, dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1) if (dy, dx) != (0, 0)]
    total = np.zeros(image.shape, dtype=int)
    for dy, dx in offsets:
        total += padded[1 + dy : 1 + dy + rows, 1 + dx : 1 + dx + cols]
    return total


@settings(derandomize=True, max_examples=60, deadline=None)
@given(
    image=arrays(np.bool_, st.tuples(st.integers(1, 10), st.integers(1, 10))),
    connectivity=st.sampled_from([4, 8]),
)
def test_hypothesis_selectors(image, connectivity):
    counts = neighbor_counts(image, connectivity)
    assert (topo.end_points(image, connectivity) == (image & (counts == 1))).all()
    assert (topo.junction_points(image, connectivity) == (image & (counts >= 3))).all()
    curves = topo.curve_points(image, connectivity)
    assert not (curves & ~image).any()
    if connectivity == 8:
        numbers, _ = topo.topological_numbers(image, connectivity)
        assert (curves == (image & (counts == 2) & (numbers == 2))).all()
    else:
        assert (curves <= (counts == 2)).all()

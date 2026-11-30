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

from collections import deque
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from pink26 import Pink26Error
from pink26 import topology as topo
from pink26.topology import PointType


def isolated_pixel():
    image = np.zeros((5, 5), dtype=np.uint8)
    image[2, 2] = 1
    return image


@pytest.mark.parametrize("connectivity", [4, 8])
def test_isolated_pixel(connectivity):
    image = isolated_pixel()
    t, tbar = topo.topological_numbers(image, connectivity)
    assert (t[2, 2], tbar[2, 2]) == (0, 1)
    assert not topo.simple_points(image, connectivity).any()
    types = topo.point_types(image, connectivity)
    assert types[2, 2] == PointType.ISOLATED
    assert types[0, 0] == PointType.BACKGROUND


@pytest.mark.parametrize("connectivity", [4, 8])
def test_square_interior(connectivity):
    image = np.zeros((7, 7), dtype=np.uint8)
    image[1:6, 1:6] = 1
    types = topo.point_types(image, connectivity)
    assert (types[2:5, 2:5] == PointType.INTERIOR).all()
    simple = topo.simple_points(image, connectivity)
    assert not simple[2:5, 2:5].any()
    # Corners and side points of the square can be removed.
    assert simple[1, 1] and simple[1, 3]


@pytest.mark.parametrize("connectivity", [4, 8])
def test_line_endpoints_simple(connectivity):
    image = np.zeros((3, 7), dtype=np.uint8)
    image[1, 1:6] = 1
    simple = topo.simple_points(image, connectivity)
    assert simple[1, 1] and simple[1, 5]
    assert not simple[1, 2:5].any()
    types = topo.point_types(image, connectivity)
    assert (types[1, 2:5] == PointType.SEPARATING).all()


@pytest.mark.parametrize("connectivity", [4, 8])
def test_object_touching_border(connectivity):
    # The image is surrounded by background: border points have a full
    # neighborhood.
    image = np.ones((3, 3), dtype=np.uint8)
    types = topo.point_types(image, connectivity)
    assert types[1, 1] == PointType.INTERIOR
    simple = topo.simple_points(image, connectivity)
    assert simple[0, 0] and simple[0, 1] and simple[2, 2]
    assert not simple[1, 1]


@pytest.mark.parametrize("connectivity", [6, 26])
def test_3d_isolated_voxel_and_border(connectivity):
    image = np.zeros((3, 3, 3), dtype=np.uint8)
    image[1, 1, 1] = 1
    assert topo.point_types(image, connectivity)[1, 1, 1] == PointType.ISOLATED
    full = np.ones((3, 3, 3), dtype=np.uint8)
    assert topo.simple_points(full, connectivity)[0, 0, 0]


@pytest.mark.parametrize("connectivity", [6, 26])
def test_plane_voxel_is_other(connectivity):
    # Centre voxel of a one-voxel-thick plane: one object piece around it
    # (T = 1), background above and below (T-bar = 2). Removing it would
    # pierce a hole through the surface.
    image = np.zeros((5, 5, 5), dtype=np.uint8)
    image[2, :, :] = 1
    t, tbar = topo.topological_numbers(image, connectivity)
    assert (t[2, 2, 2], tbar[2, 2, 2]) == (1, 2)
    assert topo.point_types(image, connectivity)[2, 2, 2] == PointType.OTHER


@pytest.mark.parametrize("values", [(False, True), (0, 1), (0, 255), (0, 7)])
def test_any_nonzero_is_object(values):
    rng = np.random.default_rng(0)
    mask = rng.random((9, 9)) < 0.5
    reference = topo.point_types(mask.astype(np.uint8), 8)
    image = np.where(mask, values[1], values[0]).astype(np.asarray(values[1]).dtype)
    assert (topo.point_types(image, 8) == reference).all()
    assert (topo.simple_points(image, 8) == topo.simple_points(mask, 8)).all()


def test_nonzero_integer_dtypes():
    mask = np.zeros((5, 5), dtype=bool)
    mask[1:4, 1:4] = True
    for dtype in (np.int8, np.int32, np.int64, np.uint16):
        image = mask.astype(dtype) * dtype(3)
        assert (topo.simple_points(image, 4) == topo.simple_points(mask, 4)).all()


def test_accepts_lists_and_noncontiguous_and_readonly():
    image = isolated_pixel()
    expected = topo.point_types(image, 8)
    assert (topo.point_types(image.tolist(), 8) == expected).all()
    big = np.zeros((5, 10), dtype=np.uint8)
    big[:, ::2] = image
    assert (topo.point_types(big[:, ::2], 8) == expected).all()
    image.setflags(write=False)
    assert (topo.point_types(image, 8) == expected).all()


def test_input_is_not_modified():
    image = isolated_pixel() * 9
    copy = image.copy()
    topo.simple_points(image, 8)
    assert (image == copy).all()


def test_simple_points_dtype_bool():
    simple = topo.simple_points(isolated_pixel(), 8)
    assert simple.dtype == np.bool_
    assert simple.shape == (5, 5)


def test_numbers_dtype_and_shape():
    t, tbar = topo.topological_numbers(np.ones((2, 3, 4), dtype=bool), 26)
    assert t.dtype == tbar.dtype == np.uint8
    assert t.shape == tbar.shape == (2, 3, 4)


def test_point_types_values_are_pointtype():
    rng = np.random.default_rng(1)
    image = rng.random((12, 12)) < 0.5
    types = topo.point_types(image, 8)
    assert types.dtype == np.uint8
    allowed = {int(p) for p in PointType}
    assert set(np.unique(types).tolist()) <= allowed
    assert [int(p) for p in PointType] == [0, 1, 2, 3, 4, 5, 6]
    assert PointType.OTHER == 6 and PointType.SIMPLE == 1


def test_errors():
    image = isolated_pixel()
    with pytest.raises(Pink26Error):
        topo.simple_points(image, 18)
    with pytest.raises(ValueError):
        topo.simple_points(image, 6)  # 6 needs a 3D image
    with pytest.raises(ValueError):
        topo.simple_points(np.zeros((3, 3, 3), dtype=np.uint8), 4)
    with pytest.raises(TypeError):
        topo.simple_points(image.astype(np.float32), 8)
    with pytest.raises(TypeError):
        topo.simple_points(image, 8.0)
    with pytest.raises(ValueError):
        topo.simple_points(np.zeros(5, dtype=np.uint8), 8)
    with pytest.raises(ValueError):
        topo.simple_points(np.zeros((2, 2, 2, 2), dtype=np.uint8), 8)
    with pytest.raises(TypeError):
        topo.simple_points(image)  # connectivity is required


def test_concurrent_3d_calls():
    volumes = [np.random.default_rng(seed).random((20, 20, 20)) < 0.5 for seed in range(8)]
    sequential = [topo.point_types(v, 26) for v in volumes]
    with ThreadPoolExecutor(max_workers=8) as pool:
        parallel = list(pool.map(lambda v: topo.point_types(v, 26), volumes * 4))
    for k, result in enumerate(parallel):
        assert (result == sequential[k % 8]).all()


def count_components(mask, connectivity):
    """Count connected components of a boolean 2D array by BFS (4 or 8)."""
    if connectivity == 4:
        steps = [(-1, 0), (1, 0), (0, -1), (0, 1)]
    else:
        steps = [(dy, dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1) if (dy, dx) != (0, 0)]
    seen = np.zeros_like(mask)
    rows, cols = mask.shape
    count = 0
    for y0 in range(rows):
        for x0 in range(cols):
            if not mask[y0, x0] or seen[y0, x0]:
                continue
            count += 1
            seen[y0, x0] = True
            queue = deque([(y0, x0)])
            while queue:
                y, x = queue.popleft()
                for dy, dx in steps:
                    ny, nx = y + dy, x + dx
                    if 0 <= ny < rows and 0 <= nx < cols and mask[ny, nx] and not seen[ny, nx]:
                        seen[ny, nx] = True
                        queue.append((ny, nx))
    return count


def topology_signature(image):
    """(8-components of the object, 4-components of the background)."""
    padded = np.pad(image, 1)  # the image lies in an infinite background
    return count_components(padded, 8), count_components(~padded, 4)


@settings(max_examples=200, deadline=None)
@given(
    arrays(np.bool_, st.tuples(st.integers(1, 8), st.integers(1, 8))),
    st.data(),
)
def test_hypothesis_simple_point_invariant(image, data):
    simple = topo.simple_points(image, 8)
    points = np.argwhere(simple)
    if len(points) == 0:
        return
    index = data.draw(st.integers(0, len(points) - 1))
    y, x = points[index]
    removed = image.copy()
    removed[y, x] = False
    assert topology_signature(removed) == topology_signature(image)


def test_t6_ignores_corner_voxels():
    # Two pairs of voxels linked only by a corner voxel of the 26-neighborhood.
    # Offsets (dx, dy, dz) from the centre; NumPy index is [z, y, x].
    cube = np.zeros((3, 3, 3), dtype=np.uint8)
    for dx, dy, dz in [(0, 0, 1), (0, 1, 1), (1, 0, 0), (1, 1, 0), (1, 1, 1)]:
        cube[1 + dz, 1 + dy, 1 + dx] = 1
    assert topo.topological_numbers(cube, 6)[0][1, 1, 1] == 2
    assert topo.topological_numbers(cube, 26)[0][1, 1, 1] == 1

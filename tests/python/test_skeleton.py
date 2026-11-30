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
from pink26 import distance as dist
from pink26 import skeleton as skel
from pink26 import topology as topo


def disk(radius, size=None):
    size = size or 2 * radius + 3
    c = size // 2
    y, x = np.ogrid[:size, :size]
    return (x - c) ** 2 + (y - c) ** 2 <= radius**2


def ball(radius):
    size = 2 * radius + 3
    c = size // 2
    z, y, x = np.ogrid[:size, :size, :size]
    return (x - c) ** 2 + (y - c) ** 2 + (z - c) ** 2 <= radius**2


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


def topology_signature(image, connectivity):
    """(components of the object, components of the background), the image in an infinite background."""
    padded = np.pad(image, 1)
    background = 4 if connectivity == 8 else 8
    return count_components(padded, connectivity), count_components(~padded, background)


ALL = [skel.ultimate_skeleton, skel.curvilinear_skeleton]


@pytest.mark.parametrize("connectivity", [4, 8])
def test_disk_to_point(connectivity):
    result = skel.ultimate_skeleton(disk(6), connectivity)
    assert result.sum() == 1


def test_annulus_keeps_hole():
    ring = disk(8) & ~disk(3, 19)
    for function in ALL:
        result = function(ring, 8)
        assert (result <= ring).all()
        assert topology_signature(result, 8) == topology_signature(ring, 8) == (1, 2)
    curve = skel.ultimate_skeleton(ring, 8)
    assert not topo.simple_points(curve, 8).any()
    assert curve.sum() < ring.sum() / 2


@pytest.mark.parametrize("connectivity", [6, 26])
def test_ball_to_voxel(connectivity):
    assert skel.ultimate_skeleton(ball(4), connectivity).sum() == 1


def test_3d_curvilinear_runs_and_is_subset():
    volume = ball(5)
    result = skel.curvilinear_skeleton(volume, 26)
    assert result.dtype == np.bool_
    assert 0 < result.sum() < volume.sum()
    assert (result <= volume).all()


@pytest.mark.parametrize("function", ALL)
def test_empty_image(function):
    assert not function(np.zeros((5, 6), dtype=np.uint8), 8).any()


def test_full_image_is_one_point():
    # The outside is background: a full image is a topological ball.
    assert skel.ultimate_skeleton(np.ones((6, 7), dtype=bool), 8).sum() == 1


def test_object_touching_border():
    bar = np.zeros((5, 12), dtype=bool)
    bar[2, :] = True  # crosses the whole image
    assert skel.ultimate_skeleton(bar, 8).sum() == 1
    block = np.ones((7, 7), dtype=bool)
    assert skel.ultimate_skeleton(block, 4).sum() == 1


def test_bool_output():
    image = disk(4).astype(np.uint8) * 255
    for function in ALL:
        result = function(image, 8)
        assert result.dtype == np.bool_
        assert result.shape == image.shape
    assert skel.ultimate_skeleton(disk(4), 8).flags.c_contiguous


def test_input_not_modified_and_non_contiguous_ok():
    base = np.random.default_rng(1).random((14, 20)) < 0.8
    view = base[::-1, ::2]
    before = view.copy()
    result = skel.ultimate_skeleton(view, 8)
    assert (view == before).all()
    assert (result == skel.ultimate_skeleton(np.ascontiguousarray(view), 8)).all()


def test_connectivity_is_required_and_checked():
    image = disk(4)
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image)  # type: ignore[call-arg]
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image, 8.0)
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 6)
    with pytest.raises(Pink26Error):
        skel.ultimate_skeleton(ball(2), 18)
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image.astype(float), 8)
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(np.ones(5, dtype=bool), 8)


def test_priority_validation():
    image = disk(5)
    shape = image.shape
    ok = np.arange(image.size).reshape(shape)
    # accepted as is
    for dtype in (np.uint8, np.int32, np.float32, np.float64):
        skel.ultimate_skeleton(image, 8, priority=ok.astype(dtype) % 200)
    # other integer types are converted when they fit
    for dtype in (np.int8, np.int16, np.uint16, np.uint32, np.int64, np.uint64):
        converted = skel.ultimate_skeleton(image, 8, priority=(ok % 100).astype(dtype))
        reference = skel.ultimate_skeleton(image, 8, priority=(ok % 100).astype(np.int32))
        assert (converted == reference).all()
    # ... otherwise ValueError
    too_big = ok.astype(np.int64)
    too_big[0, 0] = 2**40
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 8, priority=too_big)
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 8, priority=ok.astype(np.uint64) + 2**63)
    # non-native byte order is converted, not rejected
    for dtype in (">f8", ">f4", ">i4", ">i8", ">u2"):
        swapped = skel.ultimate_skeleton(image, 8, priority=(ok % 100).astype(dtype))
        native_dtype = np.dtype(dtype).newbyteorder("=")
        native = skel.ultimate_skeleton(image, 8, priority=(ok % 100).astype(native_dtype))
        assert (swapped == native).all()
    # a read-only priority is accepted
    frozen = (ok % 100).astype(np.float64)
    frozen.flags.writeable = False
    assert (
        skel.ultimate_skeleton(image, 8, priority=frozen)
        == skel.ultimate_skeleton(image, 8, priority=(ok % 100).astype(np.float64))
    ).all()
    # bool and other dtypes
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image, 8, priority=image)
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image, 8, priority=ok.astype(np.float16))
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image, 8, priority=ok.astype(complex))
    # shape
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 8, priority=ok[:-1])
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 8, priority=ok.ravel())
    with pytest.raises(ValueError):
        skel.curvilinear_skeleton(image, 8, priority=np.zeros((*shape, 1), dtype=np.int32))
    # NaN
    nan = ok.astype(np.float64)
    nan[3, 3] = np.nan
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 8, priority=nan)


def test_priority_default_is_squared_distance():
    image = disk(6)
    explicit = dist.distance_map(image)
    for function in ALL:
        assert (function(image, 8) == function(image, 8, priority=explicit)).all()


def test_priority_order_is_what_matters_for_ultimate():
    image = disk(7) & ~disk(2, 17)
    distance = dist.distance_map(image)
    base = skel.ultimate_skeleton(image, 8, priority=distance)
    assert (skel.ultimate_skeleton(image, 8, priority=distance * 100 + 5) == base).all()
    assert (skel.ultimate_skeleton(image, 8, priority=distance.astype(np.float64) / 3) == base).all()


def test_priority_changes_the_result():
    image = np.ones((7, 7), dtype=bool)
    rows, cols = np.indices(image.shape)
    # Removing the points far from the top-left corner first leaves a point near that corner.
    result = skel.ultimate_skeleton(image, 8, priority=-(rows + cols))
    assert result.sum() == 1
    assert result[:3, :3].any()


def test_inhibit():
    image = disk(6)
    inhibit = np.zeros_like(image)
    inhibit[4, 7] = True
    inhibit[7, 4] = True
    for function in ALL:
        result = function(image, 8, inhibit=inhibit)
        assert result[4, 7] and result[7, 4]
        assert (result <= image).all()
    # integer inhibit images and 0/1 equivalence
    as_int = inhibit.astype(np.int16) * 9
    assert (
        skel.ultimate_skeleton(image, 8, inhibit=as_int)
        == skel.ultimate_skeleton(image, 8, inhibit=inhibit)
    ).all()
    # an inhibit point outside the object does not appear
    outside = np.zeros_like(image)
    outside[0, 0] = True
    assert not skel.ultimate_skeleton(image, 8, inhibit=outside)[0, 0]
    assert (skel.ultimate_skeleton(image, 8, inhibit=outside) == skel.ultimate_skeleton(image, 8)).all()
    # inhibiting everything keeps everything
    assert (skel.ultimate_skeleton(image, 8, inhibit=image) == image).all()
    with pytest.raises(ValueError):
        skel.ultimate_skeleton(image, 8, inhibit=inhibit[1:])
    with pytest.raises(TypeError):
        skel.ultimate_skeleton(image, 8, inhibit=inhibit.astype(float))


def test_curvilinear_keeps_arms_and_is_not_idempotent():
    cross = np.zeros((15, 15), dtype=bool)
    cross[5:10, 1:14] = True
    cross[1:14, 5:10] = True
    ultimate = skel.ultimate_skeleton(cross, 8)
    curve = skel.curvilinear_skeleton(cross, 8)
    assert ultimate.sum() == 1
    assert curve.sum() > 8
    assert topology_signature(curve, 8) == topology_signature(cross, 8)
    # Thin open curve: each call removes the end points.
    thin = np.zeros((3, 11), dtype=bool)
    thin[1, 1:10] = True
    once = skel.curvilinear_skeleton(thin, 8)
    twice = skel.curvilinear_skeleton(once, 8)
    assert once.sum() == thin.sum() - 2
    assert twice.sum() == once.sum() - 2


def test_concurrent_calls():
    volumes = [np.random.default_rng(seed).random((18, 18, 18)) < 0.6 for seed in range(8)]
    cases = [(skel.ultimate_skeleton, 26), (skel.curvilinear_skeleton, 26), (skel.curvilinear_skeleton, 6)]
    for function, connectivity in cases:
        sequential = [function(v, connectivity) for v in volumes]
        with ThreadPoolExecutor(max_workers=8) as pool:
            parallel = list(pool.map(lambda v: function(v, connectivity), volumes * 3))
        for k, result in enumerate(parallel):
            assert (result == sequential[k % 8]).all()


@settings(max_examples=150, deadline=None, derandomize=True)
@given(
    arrays(np.bool_, st.tuples(st.integers(1, 10), st.integers(1, 10))),
    st.sampled_from([4, 8]),
)
def test_hypothesis_topology_preserved(image, connectivity):
    expected = topology_signature(image, connectivity)
    for function in ALL:
        result = function(image, connectivity)
        assert (result <= image).all()
        assert topology_signature(result, connectivity) == expected
    ultimate = skel.ultimate_skeleton(image, connectivity)
    assert not topo.simple_points(ultimate, connectivity).any()

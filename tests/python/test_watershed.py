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

"""Tests of the topological watershed of pink26.watershed."""

from collections import deque
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from pink26 import watershed as ws


def neighbours(shape, connectivity):
    """Offsets of the neighbours for the connectivity (2D: 4, 8; 3D: 6, 18, 26)."""
    limit = {4: 1, 8: 2, 6: 1, 18: 2, 26: 3}[connectivity]
    offsets = []
    for offset in np.ndindex(*(3,) * len(shape)):
        step = tuple(o - 1 for o in offset)
        if any(step) and sum(abs(s) for s in step) <= limit:
            offsets.append(step)
    return offsets


def components(mask, connectivity):
    """Label the connected components of a boolean mask by BFS: (labels, count)."""
    steps = neighbours(mask.shape, connectivity)
    labels = np.zeros(mask.shape, dtype=int)
    count = 0
    for start in zip(*np.nonzero(mask)):
        if labels[start]:
            continue
        count += 1
        labels[start] = count
        queue = deque([start])
        while queue:
            point = queue.popleft()
            for step in steps:
                other = tuple(p + s for p, s in zip(point, step))
                if all(0 <= o < n for o, n in zip(other, mask.shape)):
                    if mask[other] and not labels[other]:
                        labels[other] = count
                        queue.append(other)
    return labels, count


def lower_section_counts(image, connectivity):
    """Number of components of {image < k}, for k = 1 .. 256."""
    return [components(image < k, connectivity)[1] for k in range(1, 257)]


def w_destructible_points(image, connectivity):
    """Points with lower neighbours, all in one component of {image < image(p)}."""
    steps = neighbours(image.shape, connectivity)
    found = []
    for point in np.ndindex(*image.shape):
        level = image[point]
        labels, _ = components(image < level, connectivity)
        around = set()
        for step in steps:
            other = tuple(p + s for p, s in zip(point, step))
            if all(0 <= o < n for o, n in zip(other, image.shape)) and image[other] < level:
                around.add(labels[other])
        if len(around) == 1:
            found.append(point)
    return found


def random_image(shape, seed, levels=4):
    rng = np.random.default_rng(seed)
    return (rng.integers(0, levels, size=shape) * (255 // (levels - 1))).astype(np.uint8)


def two_basins():
    """Two basins (at 0 on each side) separated by a crest at 200."""
    return np.tile(np.array([0, 50, 100, 200, 100, 50, 0], dtype=np.uint8), (3, 1))


def assert_w_thinning_without_w_destructible(image, result, connectivity):
    assert result.dtype == np.uint8
    assert result.shape == image.shape
    assert (result <= image).all()
    assert lower_section_counts(result, connectivity) == lower_section_counts(
        image, connectivity
    )
    assert w_destructible_points(result, connectivity) == []


def test_two_basins():
    result = ws.topological_watershed(two_basins(), 4)
    expected = np.tile(np.array([0, 0, 0, 200, 0, 0, 0], dtype=np.uint8), (3, 1))
    assert result.dtype == np.uint8
    assert (result == expected).all()


@pytest.mark.parametrize("connectivity", [4, 8])
def test_w_thinning_properties(connectivity):
    for seed in range(6):
        image = random_image((8, 8), seed)
        result = ws.topological_watershed(image, connectivity)
        assert_w_thinning_without_w_destructible(image, result, connectivity)


@pytest.mark.parametrize("connectivity", [6, 18, 26])
def test_w_thinning_properties_3d(connectivity):
    for seed in range(2):
        image = random_image((4, 4, 4), seed)
        result = ws.topological_watershed(image, connectivity)
        assert_w_thinning_without_w_destructible(image, result, connectivity)


def test_idempotent():
    for connectivity in (4, 8):
        for seed in range(5):
            result = ws.topological_watershed(random_image((9, 9), seed), connectivity)
            assert (ws.topological_watershed(result, connectivity) == result).all()


def test_input_is_not_modified():
    image = random_image((8, 8), 3)
    copy = image.copy()
    ws.topological_watershed(image, 4)
    assert (image == copy).all()


def test_lines_separate_markers():
    image = two_basins()
    markers = np.zeros(image.shape, dtype=bool)
    markers[1, 0] = markers[1, 6] = True
    lines = ws.watershed_lines(image, markers, 4)
    expected = np.zeros(image.shape, dtype=bool)
    expected[:, 3] = True
    assert (lines == expected).all()
    # The result has one component per marker, and no line point is a marker.
    for connectivity in (4, 8):
        lines = ws.watershed_lines(random_image((9, 9), 1), markers_of(9, 9), connectivity)
        labels, count = components(~lines, connectivity)
        assert count == 2
        assert not (lines & markers_of(9, 9).astype(bool)).any()
        for region in (labels[1, 1], labels[7, 7]):
            assert region != 0
        assert labels[1, 1] != labels[7, 7]


def markers_of(rows, cols):
    markers = np.zeros((rows, cols), dtype=np.uint8)
    markers[1, 1] = 7  # any nonzero value is a marker
    markers[rows - 2, cols - 2] = 255
    return markers


def test_bool_output():
    image = two_basins()
    markers = np.zeros(image.shape, dtype=np.uint8)
    markers[0, 0] = markers[0, 6] = 1
    lines = ws.watershed_lines(image, markers, 8)
    assert lines.dtype == np.bool_
    assert lines.shape == image.shape
    # uint8 and bool markers give the same lines.
    assert (ws.watershed_lines(image, markers.astype(bool), 8) == lines).all()


def test_errors():
    image = two_basins()
    markers = np.ones(image.shape, dtype=bool)
    for bad in (image.astype(np.int32), image.astype(bool), image.astype(np.float32)):
        with pytest.raises(TypeError):
            ws.topological_watershed(bad, 4)
        with pytest.raises(TypeError):
            ws.watershed_lines(bad, markers, 4)
    for bad in (markers.astype(np.int32), markers.astype(np.float64)):
        with pytest.raises(TypeError):
            ws.watershed_lines(image, bad, 4)
    with pytest.raises(ValueError):
        ws.watershed_lines(image, markers[:2], 4)
    with pytest.raises(ValueError, match="at least one point"):
        ws.watershed_lines(image, np.zeros(image.shape, dtype=bool), 4)
    for connectivity in (5, 6, 0):
        with pytest.raises(ValueError):
            ws.topological_watershed(image, connectivity)
        with pytest.raises(ValueError):
            ws.watershed_lines(image, markers, connectivity)
    with pytest.raises(ValueError):
        ws.topological_watershed(np.zeros((3, 3, 3), dtype=np.uint8), 4)
    with pytest.raises(TypeError):
        ws.topological_watershed(image, 4.0)
    with pytest.raises(ValueError):
        ws.topological_watershed(np.zeros(5, dtype=np.uint8), 4)


def test_concurrent_calls():
    volumes = [random_image((10, 10, 10), seed) for seed in range(8)]
    marker_volume = np.zeros((10, 10, 10), dtype=bool)
    marker_volume[1, 1, 1] = marker_volume[8, 8, 8] = True
    cases = [
        lambda v: ws.topological_watershed(v, 6),
        lambda v: ws.topological_watershed(v, 26),
        lambda v: ws.watershed_lines(v, marker_volume, 18),
    ]
    for function in cases:
        sequential = [function(v) for v in volumes]
        with ThreadPoolExecutor(max_workers=8) as pool:
            parallel = list(pool.map(function, volumes * 2))
        for k, result in enumerate(parallel):
            assert (result == sequential[k % 8]).all()


@settings(max_examples=100, deadline=None, derandomize=True)
@given(
    arrays(
        np.uint8,
        st.tuples(st.integers(1, 10), st.integers(1, 10)),
        elements=st.sampled_from([0, 85, 170, 255]),
    ),
    st.sampled_from([4, 8]),
)
def test_hypothesis_w_thinning(image, connectivity):
    result = ws.topological_watershed(image, connectivity)
    assert_w_thinning_without_w_destructible(image, result, connectivity)

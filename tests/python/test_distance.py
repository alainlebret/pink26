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

import numpy as np
import pytest

from pink26 import Pink26Error
from pink26 import distance as dist


def brute_force(image, kind):
    """Distance to the nearest background point (outside included), by brute force."""
    padded = np.pad(np.asarray(image) != 0, 1)
    background = np.argwhere(~padded)
    result = np.zeros(padded.shape, dtype=np.int64)
    for point in np.argwhere(padded):
        offsets = np.abs(background - point)
        if kind == "squared_euclidean":
            values = (offsets**2).sum(axis=1)
        elif kind in ("d4", "d6"):
            values = offsets.sum(axis=1)
        elif kind in ("d8", "d26"):
            values = offsets.max(axis=1)
        elif kind == "chamfer":
            values = 5 * offsets.max(axis=1) + 2 * offsets.min(axis=1)
        elif kind == "d18":
            values = np.maximum(offsets.max(axis=1), (offsets.sum(axis=1) + 1) // 2)
        result[tuple(point)] = values.min()
    inner = tuple(slice(1, -1) for _ in range(padded.ndim))
    return result[inner]


def test_square_by_hand():
    image = np.zeros((5, 5), dtype=np.uint8)
    image[1:4, 1:4] = 1
    squared = dist.distance_map(image)
    assert squared.dtype == np.int32
    assert squared.tolist() == [
        [0, 0, 0, 0, 0],
        [0, 1, 1, 1, 0],
        [0, 1, 4, 1, 0],
        [0, 1, 1, 1, 0],
        [0, 0, 0, 0, 0],
    ]
    assert dist.distance_map(image, "d4")[2, 2] == 2
    assert dist.distance_map(image, "d8")[2, 2] == 2
    assert dist.distance_map(image, "chamfer")[2, 2] == 10


def test_full_image_border_is_at_distance_one():
    image = np.ones((3, 3), dtype=bool)
    assert dist.distance_map(image, "d4").tolist() == [[1, 1, 1], [1, 2, 1], [1, 1, 1]]


def test_empty_image():
    assert not dist.distance_map(np.zeros((4, 3), dtype=np.uint8)).any()


@pytest.mark.parametrize("kind", ["squared_euclidean", "chamfer", "d4", "d8"])
@pytest.mark.parametrize("seed", range(5))
def test_2d_matches_brute_force(kind, seed):
    image = np.random.default_rng(seed).random((9, 11)) < 0.8
    assert (dist.distance_map(image, kind) == brute_force(image, kind)).all()


@pytest.mark.parametrize("kind", ["squared_euclidean", "d6", "d18", "d26"])
@pytest.mark.parametrize("seed", range(3))
def test_3d_matches_brute_force(kind, seed):
    image = np.random.default_rng(seed).random((6, 7, 5)) < 0.85
    assert (dist.distance_map(image, kind) == brute_force(image, kind)).all()


def test_input_accepts_bool_and_any_nonzero_integer():
    image = np.zeros((5, 5), dtype=np.int16)
    image[1:4, 1:4] = 7
    assert (dist.distance_map(image) == dist.distance_map(image != 0)).all()


def test_input_not_modified_and_non_contiguous_ok():
    base = np.random.default_rng(0).random((9, 10)) < 0.7
    view = base[::-1, ::2]
    before = view.copy()
    result = dist.distance_map(view, "d8")
    assert (view == before).all()
    assert (result == dist.distance_map(np.ascontiguousarray(view), "d8")).all()


def test_errors():
    image = np.ones((4, 4), dtype=np.uint8)
    with pytest.raises(ValueError, match="kind"):
        dist.distance_map(image, "manhattan")
    with pytest.raises(ValueError):
        dist.distance_map(image, None)  # type: ignore[arg-type]
    for kind in ("d6", "d18", "d26"):  # 3D only
        with pytest.raises(ValueError):
            dist.distance_map(image, kind)
    volume = np.ones((3, 3, 3), dtype=np.uint8)
    for kind in ("chamfer", "d4", "d8"):  # 2D only
        with pytest.raises(ValueError):
            dist.distance_map(volume, kind)
    with pytest.raises(TypeError):
        dist.distance_map(image.astype(np.float32))
    with pytest.raises(ValueError):
        dist.distance_map(np.ones(5, dtype=np.uint8))
    assert issubclass(Pink26Error, ValueError)

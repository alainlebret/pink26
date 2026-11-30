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


"""Tests of the parallel thinnings of pink26.skeleton."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from pink26 import Pink26Error
from pink26 import skeleton as skel
from test_skeleton import ball, disk, topology_signature


def bar(rows=2, columns=6):
    image = np.zeros((rows + 4, columns + 4), dtype=bool)
    image[2 : 2 + rows, 2 : 2 + columns] = True
    return image


def test_bar_symmetric_vs_asymmetric():
    image = bar()
    symmetric = skel.parallel_skeleton(image, 8, "ultimate", symmetric=True)
    asymmetric = skel.parallel_skeleton(image, 8, "ultimate", symmetric=False)
    # The asymmetric algorithm reaches one point, the symmetric one keeps a core.
    assert asymmetric.sum() == 1
    assert 2 <= symmetric.sum() <= 4
    assert (symmetric <= image).all() and (asymmetric <= image).all()
    # The symmetric core is symmetric: mirror images of the bar give mirror results.
    assert (np.fliplr(symmetric) == skel.parallel_skeleton(np.fliplr(image), 8)).all()


def test_defaults_are_ultimate_symmetric():
    image = bar()
    default = skel.parallel_skeleton(image, 8)
    explicit = skel.parallel_skeleton(image, 8, "ultimate", True)
    assert (default == explicit).all()


@pytest.mark.parametrize("connectivity,image", [(8, disk(6)), (26, ball(4))])
def test_ball_asymmetric_to_voxel(connectivity, image):
    result = skel.parallel_skeleton(image, connectivity, "ultimate", symmetric=False)
    assert result.sum() == 1


def test_curvilinear_and_surface_shapes():
    plate = np.zeros((7, 12, 12), dtype=bool)
    plate[2:5, 1:11, 1:11] = True
    for shape, symmetric in [("curvilinear", True), ("curvilinear", False), ("surface", True)]:
        result = skel.parallel_skeleton(plate, 26, shape, symmetric)
        assert 0 < result.sum() <= plate.sum()
        assert (result <= plate).all()
    ultimate = skel.parallel_skeleton(plate, 26, "ultimate", True)
    surface = skel.parallel_skeleton(plate, 26, "surface", True)
    assert surface.sum() > ultimate.sum()


def random_image(shape, seed, density=0.6):
    return np.random.default_rng(seed).random(shape) < density


@pytest.mark.parametrize("shape", ["ultimate", "curvilinear"])
def test_symmetric_commutes_with_rotation_2d(shape):
    for seed in range(6):
        image = random_image((13, 11), seed)
        expected = skel.parallel_skeleton(image, 8, shape, True)
        for k in (1, 2, 3):
            rotated = skel.parallel_skeleton(np.rot90(image, k), 8, shape, True)
            assert (rotated == np.rot90(expected, k)).all()
        for axis in (0, 1):
            flipped = skel.parallel_skeleton(np.flip(image, axis), 8, shape, True)
            assert (flipped == np.flip(expected, axis)).all()
        transposed = skel.parallel_skeleton(image.T, 8, shape, True)
        assert (transposed == expected.T).all()


@pytest.mark.parametrize("shape", ["ultimate", "curvilinear", "surface"])
def test_symmetric_commutes_with_symmetries_3d(shape):
    for seed in range(3):
        image = random_image((8, 7, 9), seed)
        expected = skel.parallel_skeleton(image, 26, shape, True)
        for axes in [(1, 0, 2), (0, 2, 1), (2, 1, 0), (1, 2, 0), (2, 0, 1)]:
            permuted = skel.parallel_skeleton(image.transpose(axes), 26, shape, True)
            assert (permuted == expected.transpose(axes)).all()
        for axis in (0, 1, 2):
            flipped = skel.parallel_skeleton(np.flip(image, axis), 26, shape, True)
            assert (flipped == np.flip(expected, axis)).all()


@pytest.mark.parametrize("symmetric", [True, False])
def test_max_steps(symmetric):
    image = disk(9)
    full = skel.parallel_skeleton(image, 8, "ultimate", symmetric)
    assert (skel.parallel_skeleton(image, 8, "ultimate", symmetric, max_steps=0) == image).all()
    previous = image
    for steps in range(1, 12):
        current = skel.parallel_skeleton(image, 8, "ultimate", symmetric, max_steps=steps)
        assert (current <= previous).all()
        assert (full <= current).all()
        previous = current
    assert (previous == full).all()
    assert (skel.parallel_skeleton(image, 8, "ultimate", symmetric, max_steps=-1) == full).all()
    # The ultimate algorithms have no memory: k steps then stability = stability.
    two = skel.parallel_skeleton(image, 8, "ultimate", symmetric, max_steps=2)
    assert (skel.parallel_skeleton(two, 8, "ultimate", symmetric) == full).all()


def test_inhibit():
    image = disk(6)
    inhibit = np.zeros_like(image)
    inhibit[7, 1] = True
    inhibit[1, 7] = True
    for symmetric in (True, False):
        result = skel.parallel_skeleton(image, 8, "ultimate", symmetric, inhibit=inhibit)
        assert result[7, 1] and result[1, 7]
    # Inhibited points outside the object are ignored.
    everywhere = np.ones_like(image)
    outside = skel.parallel_skeleton(image, 8, inhibit=everywhere & ~image)
    assert (outside == skel.parallel_skeleton(image, 8)).all()
    # Same validation as ultimate_skeleton.
    with pytest.raises(ValueError):
        skel.parallel_skeleton(image, 8, inhibit=np.zeros((3, 3), dtype=bool))
    with pytest.raises(TypeError):
        skel.parallel_skeleton(image, 8, inhibit=np.zeros(image.shape, dtype=float))


def test_bool_output():
    image = disk(5).astype(np.uint8) * 7
    for result in (
        skel.parallel_skeleton(image, 8),
        skel.zhang_wang_thinning(image),
        skel.guo_hall_thinning(image),
    ):
        assert result.dtype == np.bool_
        assert result.shape == image.shape
    assert image.dtype == np.uint8 and image.max() == 7


def test_classic_thinnings_run():
    image = bar(3, 12)
    for result in [skel.zhang_wang_thinning(image)] + [
        skel.guo_hall_thinning(image, variant) for variant in (1, 2, 3)
    ]:
        assert 0 < result.sum() < image.sum()
        assert (result <= image).all()
    assert (skel.zhang_wang_thinning(image, max_steps=0) == image).all()
    assert skel.guo_hall_thinning(image, 1, max_steps=1).sum() < image.sum()


def test_errors():
    image = disk(5)
    volume = ball(3)
    with pytest.raises(Pink26Error, match="8-connected"):
        skel.parallel_skeleton(image, 4)
    with pytest.raises(Pink26Error, match="26-connected"):
        skel.parallel_skeleton(volume, 6)
    with pytest.raises(ValueError):
        skel.parallel_skeleton(image, 26)
    with pytest.raises(ValueError):
        skel.parallel_skeleton(image, 8, "surface")
    with pytest.raises(Pink26Error):
        skel.parallel_skeleton(image, 8, "curvilinear", symmetric=False)
    with pytest.raises(Pink26Error):
        skel.parallel_skeleton(volume, 26, "surface", symmetric=False)
    with pytest.raises(ValueError, match="shape"):
        skel.parallel_skeleton(image, 8, "thick")
    with pytest.raises(ValueError, match="shape"):
        skel.parallel_skeleton(image, 8, 0)
    for bad in (1, 0, None, np.int64(1)):
        with pytest.raises(TypeError, match="symmetric"):
            skel.parallel_skeleton(image, 8, symmetric=bad)
    assert skel.parallel_skeleton(image, 8, symmetric=np.True_).any()
    with pytest.raises(TypeError):
        skel.parallel_skeleton(image, 8.0)
    with pytest.raises(TypeError):
        skel.parallel_skeleton(image.astype(float), 8)
    with pytest.raises(TypeError, match="max_steps"):
        skel.parallel_skeleton(image, 8, max_steps=1.5)
    with pytest.raises(ValueError):
        skel.parallel_skeleton(np.zeros(5, dtype=bool), 8)
    with pytest.raises(ValueError):
        skel.zhang_wang_thinning(volume)
    with pytest.raises(ValueError):
        skel.guo_hall_thinning(volume)
    for variant in (0, 4):
        with pytest.raises(ValueError):
            skel.guo_hall_thinning(image, variant)
    with pytest.raises(TypeError):
        skel.guo_hall_thinning(image, 1.0)


def test_concurrent_calls():
    volumes = [random_image((20, 20, 20), seed) for seed in range(8)]
    cases = [
        lambda v: skel.parallel_skeleton(v, 26, "ultimate", True),
        lambda v: skel.parallel_skeleton(v, 26, "curvilinear", False),
        lambda v: skel.parallel_skeleton(v, 26, "surface", True),
    ]
    for function in cases:
        sequential = [function(v) for v in volumes]
        with ThreadPoolExecutor(max_workers=8) as pool:
            parallel = list(pool.map(function, volumes * 2))
        for k, result in enumerate(parallel):
            assert (result == sequential[k % 8]).all()


@settings(max_examples=150, deadline=None, derandomize=True)
@given(
    arrays(np.bool_, st.tuples(st.integers(1, 12), st.integers(1, 12))),
    st.sampled_from(["ultimate", "curvilinear"]),
    st.booleans(),
)
def test_hypothesis_topology_preserved(image, shape, symmetric):
    if shape == "curvilinear" and not symmetric:
        return  # not provided in 2D
    result = skel.parallel_skeleton(image, 8, shape, symmetric)
    assert (result <= image).all()
    assert topology_signature(result, 8) == topology_signature(image, 8)

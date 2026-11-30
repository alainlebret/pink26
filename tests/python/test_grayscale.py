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

"""Tests of the grayscale homotopic operators of pink26.grayscale."""

from collections import deque
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from pink26 import Pink26Error
from pink26 import grayscale as gray


def count_components(mask, connectivity):
    """Number of connected components of a boolean 2D mask (4 or 8), by BFS."""
    if connectivity == 4:
        steps = [(-1, 0), (1, 0), (0, -1), (0, 1)]
    else:
        steps = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1) if (i, j) != (0, 0)]
    seen = np.zeros(mask.shape, dtype=bool)
    count = 0
    for start in zip(*np.nonzero(mask)):
        if seen[start]:
            continue
        count += 1
        seen[start] = True
        queue = deque([start])
        while queue:
            i, j = queue.popleft()
            for di, dj in steps:
                a, b = i + di, j + dj
                if 0 <= a < mask.shape[0] and 0 <= b < mask.shape[1]:
                    if mask[a, b] and not seen[a, b]:
                        seen[a, b] = True
                        queue.append((a, b))
    return count


def section_signature(image, level, connectivity):
    """Components of the section (>= level) and of its complement.

    The outside of the image counts as background: pad with a ring of
    zeros, which stays in the complement. (The operators never modify the
    border, so this convention only fixes how the sections are counted.)
    """
    padded = np.pad(image, 1)
    section = padded >= level
    other = 8 if connectivity == 4 else 4
    # connectivity is the one of the minima: the sections use the other one.
    return (count_components(section, other), count_components(~section, connectivity))


def assert_sections_preserved(before, after, connectivity):
    for level in range(1, 256):
        if not (before >= level).any() and not (after >= level).any():
            break
        assert section_signature(before, level, connectivity) == section_signature(
            after, level, connectivity
        ), f"section {level} changed"


def border(image):
    """The values on the border of a 2D or 3D image, as one flat array."""
    inside = np.zeros(image.shape, dtype=bool)
    inside[tuple(slice(1, -1) for _ in image.shape)] = True
    return image[~inside]


def bump_with_peak():
    """A bump of height 40 with a peak of 90, on a background at 0."""
    image = np.zeros((11, 11), dtype=np.uint8)
    image[2:9, 2:9] = 40
    image[5, 5] = 90
    return image


def random_image(shape, seed, levels=4):
    rng = np.random.default_rng(seed)
    return (rng.integers(0, levels, size=shape) * (255 // (levels - 1))).astype(np.uint8)


@pytest.mark.parametrize("connectivity", [4, 8])
def test_thinning_lowers_and_keeps_sections(connectivity):
    for seed in range(5):
        image = random_image((9, 9), seed)
        result = gray.homotopic_thinning(image, connectivity)
        assert (result <= image).all()
        assert_sections_preserved(image, result, connectivity)


@pytest.mark.parametrize("connectivity", [4, 8])
def test_thickening_raises(connectivity):
    for seed in range(5):
        image = random_image((9, 9), seed)
        result = gray.homotopic_thickening(image, connectivity)
        assert (result >= image).all()
        assert_sections_preserved(image, result, connectivity)


def test_border_is_never_modified():
    """The border points keep their values, as with Pink's commands."""
    image = random_image((9, 11), 4)
    volume = random_image((6, 7, 5), 5)
    for result in (
        gray.homotopic_thinning(image, 4),
        gray.homotopic_thickening(image, 8),
        gray.homotopic_kernel(image, 8),
        gray.lambda_kernel(image, 4, 255),
    ):
        assert (border(result) == border(image)).all()
    for connectivity in (6, 26):
        for result in (
            gray.homotopic_thinning(volume, connectivity),
            gray.homotopic_thickening(volume, connectivity),
            gray.homotopic_kernel(volume, connectivity),
        ):
            assert (border(result) == border(volume)).all()


def test_crest_touching_border_is_kept():
    """A crest from the top border to the bottom one separates two basins."""
    image = np.tile(np.array([10, 50, 100, 200, 100, 50, 10], dtype=np.uint8), (5, 1))
    expected = image.copy()
    expected[1:-1, 1:-1] = 10
    expected[:, 3] = 200
    for result in (
        gray.homotopic_kernel(image, 4),
        gray.homotopic_thinning(image, 4),
        gray.lambda_kernel(image, 4, 0),
    ):
        assert (result == expected).all()
    # Pad to have the border processed: the outside at 0 then joins the
    # basins, and the crest is no longer kept whole.
    padded = gray.homotopic_kernel(np.pad(image, 1), 4)[1:-1, 1:-1]
    assert (padded[:, 3] < 200).any()


def test_plateau_touching_border():
    """A box at 100 on the left half: only its border points stay at 100."""
    image = np.zeros((10, 12), dtype=np.uint8)
    image[:, :6] = 100
    lowered = image.copy()
    lowered[1:-1, 1:-1] = 0
    raised = image.copy()
    raised[1:-1, 1:-1] = 100
    for connectivity in (4, 8):
        assert (gray.homotopic_kernel(image, connectivity) == lowered).all()
        assert (gray.homotopic_thinning(image, connectivity) == lowered).all()
        assert (gray.homotopic_thickening(image, connectivity) == raised).all()
    assert (gray.lambda_kernel(image, 4, 100) == lowered).all()


def test_kernel_of_bump():
    image = bump_with_peak()
    kernel = gray.homotopic_kernel(image, 4)
    assert (kernel <= image).all()
    assert_sections_preserved(image, kernel, 4)
    # A bump has the topology of a point: one point is left, at the level of
    # the peak (a last point cannot be lowered without deleting the bump).
    assert np.count_nonzero(kernel) == 1
    assert kernel.max() == 90
    # The kernel is stable.
    assert (gray.homotopic_kernel(kernel, 4) == kernel).all()


def two_bumps():
    image = np.zeros((5, 11), dtype=np.uint8)
    image[1:4, 1:4] = 90
    image[1:4, 7:10] = 30
    return image


def test_lambda_kernel_filters():
    image = two_bumps()
    # lambda = 0 is homotopic: one point per bump.
    keep = gray.lambda_kernel(image, 4, 0)
    assert sorted(keep[keep > 0]) == [30, 90]
    assert_sections_preserved(image, keep, 4)
    # A bump of contrast 30 is erased for lambda = 30, not for lambda = 29.
    assert sorted(gray.lambda_kernel(image, 4, 29)[keep > 0]) == [30, 90]
    erased = gray.lambda_kernel(image, 4, 30)
    assert sorted(erased[erased > 0]) == [90]
    assert (erased <= image).all()
    # The highest bump goes with lambda = 90 (and 100).
    assert not gray.lambda_kernel(image, 4, 100).any()
    # A plateau with a pit: the pit is a minimum of contrast 40, removed
    # (with the plateau) by lambda = 50 but kept by lambda = 0.
    plateau = np.zeros((11, 11), dtype=np.uint8)
    plateau[2:9, 2:9] = 100
    plateau[5, 5] = 60
    assert 60 in gray.lambda_kernel(plateau, 4, 0)
    assert 60 not in gray.lambda_kernel(plateau, 4, 50)


def test_max_steps():
    image = random_image((10, 10), 3)
    assert (gray.homotopic_thinning(image, 4, max_steps=0) == image).all()
    assert (gray.homotopic_thickening(image, 4, max_steps=0) == image).all()
    previous = image
    for k in range(1, 6):
        current = gray.homotopic_thinning(image, 4, max_steps=k)
        assert (current <= previous).all()
        previous = current
    full = gray.homotopic_thinning(image, 4)
    assert (gray.homotopic_thinning(image, 4, max_steps=None) == full).all()
    assert (gray.homotopic_thinning(image, 4, max_steps=-5) == full).all()
    assert (gray.homotopic_thinning(image, 4, max_steps=10_000) == full).all()
    previous = image
    for k in range(1, 6):
        current = gray.homotopic_thickening(image, 4, max_steps=k)
        assert (current >= previous).all()
        previous = current


def test_condition():
    image = random_image((10, 10), 7)
    condition = random_image((10, 10), 8)
    thin = gray.homotopic_thinning(image, 8, condition)
    kernel = gray.homotopic_kernel(image, 8, condition)
    frozen = condition >= image
    for result in (thin, kernel):
        assert (result[frozen] == image[frozen]).all()
        assert (result >= np.minimum(image, condition)).all()
        assert (result <= image).all()
    thick = gray.homotopic_thickening(image, 8, condition)
    frozen = condition <= image
    assert (thick[frozen] == image[frozen]).all()
    assert (thick >= image).all()
    assert (thick <= np.maximum(image, condition)).all()
    # The lambda-kernel only changes points above their condition.
    lam = gray.lambda_kernel(image, 4, 30, condition)
    assert (lam[condition >= image] == image[condition >= image]).all()
    assert (lam <= image).all()


def test_uint8_output():
    image = bump_with_peak()
    outputs = [
        gray.homotopic_thinning(image, 4),
        gray.homotopic_thickening(image, 4),
        gray.homotopic_kernel(image, 4),
        gray.lambda_kernel(image, 4, 10),
    ]
    for out in outputs:
        assert out.dtype == np.uint8
        assert out.shape == image.shape
        assert out is not image
    # The input is not modified; a read-only or non-contiguous input works.
    before = image.copy()
    image.setflags(write=False)
    gray.homotopic_kernel(image, 4)
    assert (image == before).all()
    strided = np.asfortranarray(before)
    assert (gray.homotopic_kernel(strided, 4) == gray.homotopic_kernel(before, 4)).all()


def test_3d():
    image = random_image((6, 6, 6), 1)
    for connectivity in (6, 26):
        assert (gray.homotopic_thinning(image, connectivity) <= image).all()
        assert (gray.homotopic_thickening(image, connectivity) >= image).all()
        assert (gray.homotopic_kernel(image, connectivity) <= image).all()


def test_errors():
    image = bump_with_peak()
    for function in (gray.homotopic_thinning, gray.homotopic_thickening):
        for bad in (image.astype(np.int32), image.astype(bool), image.astype(np.float32)):
            with pytest.raises(TypeError):
                function(bad, 4)
        with pytest.raises(TypeError):
            function(image, 4, image.astype(bool))
        with pytest.raises(ValueError):
            function(image, 4, image[:5])
        with pytest.raises(ValueError):
            function(image, 5)
        with pytest.raises(TypeError):
            function(image, 4.0)
        with pytest.raises(TypeError):
            function(image, 4, max_steps=1.5)
        with pytest.raises(ValueError):
            function(np.zeros(5, dtype=np.uint8), 4)
    with pytest.raises(TypeError):
        gray.homotopic_kernel(image.astype(bool), 4)
    with pytest.raises(ValueError):
        gray.homotopic_kernel(image, 6)
    # 18 in 3D: Pink would silently treat it as 26.
    with pytest.raises(Pink26Error):
        gray.homotopic_thinning(np.zeros((4, 4, 4), dtype=np.uint8), 18)
    # lambda
    for bad in (-1, 256):
        with pytest.raises(ValueError):
            gray.lambda_kernel(image, 4, bad)
    for bad in (True, 1.5, "3", None):
        with pytest.raises(TypeError):
            gray.lambda_kernel(image, 4, bad)
    assert gray.lambda_kernel(image, 4, np.int64(3)).dtype == np.uint8
    with pytest.raises(TypeError):
        gray.lambda_kernel(image.astype(bool), 4, 3)
    with pytest.raises(ValueError):
        gray.lambda_kernel(image, 4, 3, image[:5])
    # connectivity 8 and 3D are unsupported by the lambda-kernel.
    with pytest.raises(Pink26Error):
        gray.lambda_kernel(image, 8, 3)
    with pytest.raises(Pink26Error):
        gray.lambda_kernel(np.zeros((4, 4, 4), dtype=np.uint8), 6, 3)


def test_concurrent_calls():
    volumes = [random_image((12, 12, 12), seed) for seed in range(8)]
    cases = [
        lambda v: gray.homotopic_thinning(v, 26),
        lambda v: gray.homotopic_thickening(v, 6),
        lambda v: gray.homotopic_kernel(v, 26),
        lambda v: gray.homotopic_kernel(v, 6),
    ]
    for function in cases:
        sequential = [function(v) for v in volumes]
        with ThreadPoolExecutor(max_workers=8) as pool:
            parallel = list(pool.map(function, volumes * 2))
        for k, result in enumerate(parallel):
            assert (result == sequential[k % 8]).all()
    planes = [random_image((40, 40), seed) for seed in range(8)]
    sequential = [gray.lambda_kernel(p, 4, 40) for p in planes]
    with ThreadPoolExecutor(max_workers=8) as pool:
        parallel = list(pool.map(lambda p: gray.lambda_kernel(p, 4, 40), planes * 2))
    for k, result in enumerate(parallel):
        assert (result == sequential[k % 8]).all()


@settings(max_examples=100, deadline=None, derandomize=True)
@given(
    arrays(
        np.uint8,
        st.tuples(st.integers(1, 10), st.integers(1, 10)),
        elements=st.sampled_from([0, 100, 200]),
    ),
    st.sampled_from([4, 8]),
)
def test_hypothesis_sections_preserved(image, connectivity):
    thin = gray.homotopic_thinning(image, connectivity)
    assert (thin <= image).all()
    assert_sections_preserved(image, thin, connectivity)
    kernel = gray.homotopic_kernel(image, connectivity)
    assert (kernel <= image).all()
    assert_sections_preserved(image, kernel, connectivity)
    thick = gray.homotopic_thickening(image, connectivity)
    assert (thick >= image).all()
    assert_sections_preserved(image, thick, connectivity)
    for result in (thin, kernel, thick):
        assert (border(result) == border(image)).all()

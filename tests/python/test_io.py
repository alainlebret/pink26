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

"""Tests of pink26.io: round trips, C interoperability and error handling."""

from pathlib import Path

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

import pink26
from pink26 import Pink26Error
from pink26 import io as pio

DTYPES = [np.uint8, np.int32, np.float32, np.float64]
SHAPES = [(5, 7), (2, 5, 7), (1, 5, 7)]
CORPUS = Path(__file__).resolve().parents[1] / "fuzz" / "corpus"


def sample(shape, dtype):
    """Return a deterministic array of the given shape and dtype."""
    return (np.arange(np.prod(shape)).reshape(shape) % 251).astype(dtype)


@pytest.mark.parametrize("dtype", DTYPES)
@pytest.mark.parametrize("shape", SHAPES)
def test_roundtrip(tmp_path, dtype, shape):
    a = sample(shape, dtype)
    pio.write(tmp_path / "a.pgm", a)
    b = pio.read(tmp_path / "a.pgm")
    assert b.dtype == a.dtype and b.shape == a.shape
    assert np.array_equal(a, b)


def test_read_file_written_by_c():
    a = pio.read(CORPUS / "p5_2d.pgm")
    assert a.dtype == np.uint8
    assert a.shape == (5, 7)


def test_write_noncontiguous_and_bool(tmp_path):
    a = sample((5, 8), np.uint8)
    for name, img in [("slice", a[:, ::2]), ("fortran", np.asfortranarray(a))]:
        pio.write(tmp_path / name, img)
        assert np.array_equal(pio.read(tmp_path / name), img)
    mask = a > 100
    pio.write(tmp_path / "bool", mask)
    back = pio.read(tmp_path / "bool")
    assert back.dtype == np.uint8
    assert np.array_equal(back, mask.astype(np.uint8) * 255)


def test_unicode_path(tmp_path):
    a = sample((5, 7), np.uint8)
    pio.write(tmp_path / "été.pgm", a)
    assert np.array_equal(pio.read(tmp_path / "été.pgm"), a)


def test_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        pio.read(tmp_path / "absent.pgm")
    bad = tmp_path / "bad.pgm"
    bad.write_bytes(b"P5\n3 2\n255\n\x00")
    with pytest.raises(Pink26Error, match="truncated"):
        pio.read(bad)
    with pytest.raises(TypeError):
        pio.write(tmp_path / "x.pgm", np.zeros((2, 2), dtype=np.int64))
    with pytest.raises(ValueError):
        pio.write(tmp_path / "x.pgm", np.zeros(4, dtype=np.uint8))
    with pytest.raises(ValueError, match="must be positive"):
        pio.write(tmp_path / "x.pgm", np.zeros((0, 5), dtype=np.uint8))


def test_package_metadata():
    assert pink26.__version__ == "0.1.0"
    assert issubclass(Pink26Error, ValueError)


@settings(deadline=None, max_examples=50)
@given(
    data=st.data(),
    dtype=st.sampled_from(DTYPES),
    shape=st.one_of(
        st.tuples(*[st.integers(1, 8)] * 2), st.tuples(*[st.integers(1, 8)] * 3)
    ),
)
def test_hypothesis_roundtrip(tmp_path_factory, data, dtype, shape):
    a = data.draw(arrays(dtype, shape))
    path = tmp_path_factory.mktemp("h") / "h.pgm"
    pio.write(path, a)
    b = pio.read(path)
    assert b.dtype == a.dtype and b.shape == a.shape
    assert np.array_equal(a, b, equal_nan=a.dtype.kind == "f")


def test_write_readonly_arrays(tmp_path):
    a = sample((5, 7), np.uint8)
    a.flags.writeable = False
    pio.write(tmp_path / "ro.pgm", a)
    assert np.array_equal(pio.read(tmp_path / "ro.pgm"), a)
    # Typical source of read-only arrays: a view on immutable bytes.
    b = np.frombuffer(bytes(range(12)), np.uint8).reshape(3, 4)
    pio.write(tmp_path / "fb.pgm", b)
    assert np.array_equal(pio.read(tmp_path / "fb.pgm"), b)

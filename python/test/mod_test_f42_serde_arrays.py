"""Binding tests for the serde arrays: each serializer, deserializer and get_array_metadata can be
called, returns the documented type and shape, and raises the documented errors.

The values and the byte layout are tested in Fortran (test/mod_test_f42_serde_arrays/); here a
round trip proves the binding passes an array through, and the words of one written file prove
the binding's order: a C-ordered numpy array is written in Fortran's column-major order. Every
case works in a temporary directory of its own.
"""
import sys
import os
import struct
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from tensor_omics import (serialize_int_helper, serialize_real_helper, serialize_complex_helper,
                          serialize_logical_helper, serialize_char_helper,
                          deserialize_int_helper, deserialize_real_helper, deserialize_complex_helper,
                          deserialize_logical_helper, deserialize_char_helper, get_array_metadata)
from tensor_omics.error_handling import (ERR_FILE_OPEN, ERR_TYPE_MISMATCH, ERR_INVALID_FORMAT, ERR_DIM_MISMATCH,
                                         ERR_INVALID_INPUT)
from test_helpers import run_all_tests, assert_error

#: The magic number every file starts with, and the type codes; a string's type code is its length
MAGIC = 1178677808
INTEGER_CODE, REAL_CODE, LOGICAL_CODE, COMPLEX_CODE = -1, -2, -3, -4


def header(type_code, extents):
    """The header of a file, in the machine's byte order."""
    return struct.pack(f"={3 + len(extents)}i", MAGIC, type_code, len(extents), *extents)


def write_bytes(path, content):
    with open(path, "wb") as stream:
        stream.write(content)


def read_bytes(path):
    with open(path, "rb") as stream:
        return stream.read()


def assert_round_trip(serialize, deserialize, array, dtype, msg):
    """Write `array`, read it back, and check dtype, shape and values."""
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "array.bin")
        assert serialize(array, path) is None, f"{msg}: serialize returns nothing"
        back = deserialize(path)
    assert isinstance(back, np.ndarray), f"{msg}: expected an ndarray, got {type(back).__name__}"
    assert back.dtype == dtype, f"{msg}: expected dtype {dtype}, got {back.dtype}"
    assert back.shape == np.shape(array), f"{msg}: expected shape {np.shape(array)}, got {back.shape}"
    assert np.array_equal(back, array), f"{msg}: values differ: {back!r}"


def test_int_round_trip():
    for array in (np.array([1, -2, 3], dtype=np.int32), np.arange(6, dtype=np.int32).reshape(2, 3),
                  np.arange(12, dtype=np.int32).reshape(2, 3, 2), np.zeros((0, 3), dtype=np.int32),
                  np.array(5, dtype=np.int32)):
        assert_round_trip(serialize_int_helper, deserialize_int_helper, array, np.int32, f"int {array.shape}")


def test_real_round_trip():
    for array in (np.array([1.5, -2.5, 3.5]), np.arange(6.0).reshape(2, 3) + 0.5,
                  np.arange(12.0).reshape(2, 3, 2), np.zeros((0, 3)), np.array(0.25)):
        assert_round_trip(serialize_real_helper, deserialize_real_helper, array, np.float64, f"real {array.shape}")


def test_complex_round_trip():
    for array in (np.array([1.5 - 1j, -2.5 + 2j]), (np.arange(6.0) - 1j * np.arange(6.0)).reshape(2, 3),
                  np.zeros((2, 0, 2), dtype=np.complex128), np.array(0.25 - 0.5j)):
        assert_round_trip(serialize_complex_helper, deserialize_complex_helper, array, np.complex128,
                          f"complex {array.shape}")


def test_logical_round_trip():
    for array in (np.array([True, False, True]), np.array([[True, False, False], [False, True, True]]),
                  np.zeros((0, 3), dtype=bool), np.array(True)):
        assert_round_trip(serialize_logical_helper, deserialize_logical_helper, array, np.bool_,
                          f"logical {array.shape}")


def test_char_round_trip():
    # the strings come back as str, their length the longest's; trailing blanks are not kept
    for array in (np.array(["a", "bb", "ccc"]), np.array([["r1c1", "r1c2", "r1c3"], ["r2c1", "r2c2", "r2c3x"]]),
                  np.array("ab")):
        assert_round_trip(serialize_char_helper, deserialize_char_helper, array, array.dtype, f"char {array.shape}")


def test_every_rank_the_format_holds():
    """Ranks 6 and 15 come back in every type; 16, one more than Fortran's maximum, is refused."""
    shape_6 = (2, 1, 1, 1, 1, 3)
    shape_15 = (1,) * 14 + (2,)
    for serialize, deserialize, make in ((serialize_int_helper, deserialize_int_helper,
                                          lambda shape: np.arange(np.prod(shape), dtype=np.int32).reshape(shape)),
                                         (serialize_real_helper, deserialize_real_helper,
                                          lambda shape: np.arange(np.prod(shape), dtype=np.float64).reshape(shape)),
                                         (serialize_complex_helper, deserialize_complex_helper,
                                          lambda shape: (1j * np.arange(np.prod(shape))).reshape(shape)),
                                         (serialize_logical_helper, deserialize_logical_helper,
                                          lambda shape: (np.arange(np.prod(shape)) % 2 == 0).reshape(shape)),
                                         (serialize_char_helper, deserialize_char_helper,
                                          lambda shape: np.array([f"s{i}" for i in range(np.prod(shape))]).reshape(shape))):
        for shape in (shape_6, shape_15):
            array = make(shape)
            assert_round_trip(serialize, deserialize, array, array.dtype, f"{serialize.__name__}, rank {len(shape)}")
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "rank_16.bin")
            assert_error(lambda: serialize(make((1,) * 16), path), f"{serialize.__name__}, rank 16",
                         ERR_INVALID_INPUT, argument="arr")
            assert not os.path.exists(path), f"{serialize.__name__}, rank 16: a file was written"


def test_file_is_column_major():
    """A C-ordered 2x3 array is written in Fortran's order: down the first dimension first."""
    array = np.arange(6, dtype=np.int32).reshape(2, 3)   # [[0, 1, 2], [3, 4, 5]]
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "order.bin")
        serialize_int_helper(array, path)
        content = read_bytes(path)
    assert content == header(INTEGER_CODE, [2, 3]) + struct.pack("=6i", 0, 3, 1, 4, 2, 5), \
        f"unexpected file: {content.hex(' ')}"


def test_logical_written_as_01():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "flags.bin")
        serialize_logical_helper(np.array([True, False]), path)
        content = read_bytes(path)
    assert content == header(LOGICAL_CODE, [2]) + bytes([1, 0]), f"unexpected file: {content.hex(' ')}"


def test_logical_any_nonzero_byte_is_true():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "flags.bin")
        write_bytes(path, header(LOGICAL_CODE, [4]) + bytes([0, 1, 2, 255]))
        back = deserialize_logical_helper(path)
    assert back.dtype == np.bool_ and back.tolist() == [False, True, True, True], f"unexpected flags: {back!r}"


def test_get_array_metadata():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "metadata.bin")
        for serialize, array, type_code in ((serialize_int_helper, np.zeros((2, 3), dtype=np.int32), INTEGER_CODE),
                                            (serialize_real_helper, np.zeros((2, 3)), REAL_CODE),
                                            (serialize_logical_helper, np.zeros((2, 3), dtype=bool), LOGICAL_CODE),
                                            (serialize_complex_helper, np.zeros((2, 3), dtype=np.complex128),
                                             COMPLEX_CODE),
                                            (serialize_char_helper, np.full((2, 3), "seven77"), 7)):
            serialize(array, path)
            metadata = get_array_metadata(path, 5)
            assert isinstance(metadata, dict) and set(metadata) == {"dims_out", "type_code"}, \
                f"type code {type_code}: unexpected result {metadata!r}"
            dims = metadata["dims_out"]
            assert dims.dtype == np.int32 and list(dims) == [2, 3], f"type code {type_code}: dims_out {dims!r}"
            assert metadata["type_code"] == type_code, f"expected type code {type_code}, got {metadata['type_code']}"


def test_get_array_metadata_refuses_a_negative_capacity():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "metadata.bin")
        serialize_int_helper(np.zeros(2, dtype=np.int32), path)
        assert_error(lambda: get_array_metadata(path, -1), "a capacity of -1", argument="dims_out_capacity")


def test_get_array_metadata_refuses_a_capacity_below_ndims():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "metadata.bin")
        serialize_int_helper(np.zeros((2, 3), dtype=np.int32), path)
        assert_error(lambda: get_array_metadata(path, 1), "a capacity of 1 for 2 dimensions", ERR_DIM_MISMATCH,
                     argument="dims_out_capacity")


def test_missing_file():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "missing.bin")
        assert_error(lambda: get_array_metadata(path, 5), "get_array_metadata of a missing file", ERR_FILE_OPEN)
        assert_error(lambda: deserialize_int_helper(path), "deserialize of a missing file", ERR_FILE_OPEN)


def test_type_mismatch():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "ints.bin")
        serialize_int_helper(np.array([1, 2], dtype=np.int32), path)
        assert_error(lambda: deserialize_real_helper(path), "an int file read as real", ERR_TYPE_MISMATCH)


def test_bad_magic():
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "bad.bin")
        write_bytes(path, struct.pack("=5i", MAGIC + 1, INTEGER_CODE, 1, 1, 7))
        assert_error(lambda: deserialize_int_helper(path), "a wrong magic number", ERR_INVALID_FORMAT)


def test_corrupt_headers_raise_a_tox_error():
    """A header that cannot describe its file is refused by the library before the binding sizes
    an array by it: not a numpy ValueError, and not an array fabricated from a 20-byte file."""
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "corrupt.bin")
        for content, read, msg in (
                (header(INTEGER_CODE, [-1, -2]), deserialize_int_helper, "extents -1 x -2"),
                (header(INTEGER_CODE, [-1]), deserialize_int_helper, "extent -1"),
                (header(LOGICAL_CODE, [65536, 65536]), deserialize_logical_helper, "65536 x 65536 logicals in 20 bytes"),
                (header(INTEGER_CODE, [2]) + struct.pack("=2i", 5, 6) + b"\0", deserialize_int_helper,
                 "a trailing byte")):
            write_bytes(path, content)
            assert_error(lambda: read(path), msg, ERR_INVALID_FORMAT)
            assert_error(lambda: get_array_metadata(path, 15), f"get_array_metadata, {msg}", ERR_INVALID_FORMAT)


if __name__ == "__main__":
    run_all_tests(globals().values())

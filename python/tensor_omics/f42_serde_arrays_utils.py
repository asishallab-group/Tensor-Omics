r"""f42_serde_arrays_utils

The file format every typed serde array procedure writes and reads, and what they share:
the header's writer and readers, and `get_array_metadata`.

A file is an unformatted stream, with no record markers: a header of int32 words, then the
elements. The header holds, in this order, the magic number
``ARRAY_FILE_MAGIC`` (1178677808, hex 46413230); the
type code (-1 integer, -2 real, -3 logical, -4 complex, and for strings of length L the length
L, 0 or more); the number of dimensions, 0 to
``MAX_ARRAY_RANK`` (15, Fortran's maximum rank; 0 is
a scalar, one element); and one extent per dimension, none negative. The elements follow in
column-major order (the first index varies fastest), with nothing between them and nothing
after the last. An integer is an int32 (4 bytes), a real a real64 (8), a logical one byte (01
for true, 00 for false), a complex two real64 (16: the real part, then the imaginary part),
and a string its L bytes.

The header records no element width: the type code implies it. Words and elements are in the
byte order of the machine that wrote them, so a file moves only between machines of the same
byte order; on another, its magic number reads differently and the file is refused.

Values are stored bit for bit, NaN with its payload, the infinities and -0.0 included: a file
stores data, and the analyses that take the data refuse NaN and Inf themselves.

A writer refuses extents that do not describe exactly its elements, and more than 15
dimensions, before it creates the file; a write that fails leaves no partial file (where the
compiler reports the failure: gfortran does not for a file small enough to stay in its buffer).

A reader refuses a file its header cannot describe, before anything is sized by the header:
a wrong magic number, an unknown type code, more than 15 dimensions, a negative extent, more
elements than an int32 counts, and bytes after the last element are ERR_INVALID_FORMAT; a file
that ends early is ERR_READ_MAGIC, ERR_READ_TYPE, ERR_READ_NDIMS, ERR_READ_DIMS or
ERR_READ_DATA, by the part it lacks. A deserializer also refuses a file of another type
(ERR_TYPE_MISMATCH; strings of another length are another type) or of other extents
(ERR_DIM_MISMATCH). Any nonzero byte reads as a true logical, whoever wrote it. Logical files
of builds before the one-byte `logical(c_bool)` held four bytes per flag; their size does not
match their header, so they are refused rather than decoded to garbage.

A reader needs a regular file: it compares the file's size with its header, and a pipe (FIFO)
reports no usable size (0 under gfortran and ifx, 72 under nvfortran), so it is refused.

Python binding, generated from f42_serde_arrays_utils. Do not edit.
"""

import ctypes as _ctypes
import os as _os

import numpy as _np

from . import _contract as _contract
from .error_handling import ToxArgumentError as _ToxArgumentError, check_err_code as _check_err_code
from .library import load_library as _load_library, nullable as _nullable

_lib = _load_library()

_lib.get_array_metadata_c.restype = None
_lib.get_array_metadata_c.argtypes = (
    _np.ctypeslib.ndpointer(ndim=1),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_GET_ARRAY_METADATA_ARGUMENTS = ("filename", "dims_out", "dims_out_capacity", "ndims", "type_code", "ierr",)

def get_array_metadata(
        filename,
        dims_out_capacity,
):
    r"""Get the metadata of an array file

    Parameters
    ----------
    filename : str
        Name of the file
        Trailing blanks are not part of the value, as in Fortran: they are dropped.
    dims_out_capacity : int
        Capacity of `dims_out`: at least the file's number of dimensions (15 holds any file)

    Returns
    -------
    dict
        with keys:

        dims_out : np.ndarray[np.int32] of shape (dims_out_capacity,), read-only
            Array to store output dimensions
            The first `ndims` elements will hold the results.
            A result is a value; call `.copy()` to obtain a modifiable array.
        type_code : int
            Type code of the serialized array

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_serde_arrays_utils::get_array_metadata`, whose argument names are
    the ones an error message reports.
    """
    # check every input by the input contract, converting only when C needs it
    filename = _np.array([_contract.string(filename, "filename").ljust(1)], dtype="S")
    dims_out_capacity = _contract.integer(dims_out_capacity, "dims_out_capacity")

    # the outputs are allocated by a size the caller passes, which must not be negative
    _contract.extent(dims_out_capacity, "dims_out_capacity")

    # what the inputs already say, rather than asking for it again
    filename_strlen = filename.itemsize

    # outputs and work arrays, which the caller never sees
    dims_out = _np.empty((dims_out_capacity,), dtype=_np.int32, order='C')
    ndims = _ctypes.c_int(0)
    type_code = _ctypes.c_int(0)
    ierr = _ctypes.c_int(0)

    _lib.get_array_metadata_c(
        filename,
        _ctypes.byref(_ctypes.c_int(filename_strlen)),
        dims_out,
        _ctypes.byref(_ctypes.c_int(dims_out_capacity)),
        _ctypes.byref(ndims),
        _ctypes.byref(type_code),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _GET_ARRAY_METADATA_ARGUMENTS)

    # a result is a value: modify a copy, not this
    dims_out.flags.writeable = False

    return {
        "dims_out": dims_out[..., :ndims.value],
        "type_code": type_code.value,
    }

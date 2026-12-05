r"""f42_sorted_index

A sorted index of a real array, and lookups through it.

The sorted index of `values` is an argsort: the 1-based positions of the values, ordered so
that the values they point to ascend. Equal values (and -0.0 beside 0.0, which compare equal)
come in an unspecified order. :func:`tensor_omics.build_sorted_index` returns it;
:func:`tensor_omics.sorted_index_range_query` finds the values in a range, and
:func:`tensor_omics.sorted_index_value_at` the value at a rank. Each lookup builds the
index for itself; its expert tier takes one you already hold, so a single index can serve many
lookups.

Python binding, generated from f42_sorted_index. Do not edit.
"""

import ctypes as _ctypes
import os as _os

import numpy as _np

from . import _contract as _contract
from .error_handling import ToxArgumentError as _ToxArgumentError, check_err_code as _check_err_code
from .library import load_library as _load_library, nullable as _nullable

_lib = _load_library()

_lib.sorted_index_value_at_c.restype = None
_lib.sorted_index_value_at_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_SORTED_INDEX_VALUE_AT_ARGUMENTS = ("values", "n_values", "position", "sorted_value", "ierr",)
#: For a derived argument, the one the caller passed it in
_SORTED_INDEX_VALUE_AT_ARGUMENT_SOURCES = (None, "values", None, None, None,)

_lib.sorted_index_value_at_expert_c.restype = None
_lib.sorted_index_value_at_expert_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_SORTED_INDEX_VALUE_AT_EXPERT_ARGUMENTS = ("values", "values_perm", "n_values", "position", "sorted_value", "ierr",)
#: For a derived argument, the one the caller passed it in
_SORTED_INDEX_VALUE_AT_EXPERT_ARGUMENT_SOURCES = (None, None, "values", None, None, None,)

_lib.build_sorted_index_c.restype = None
_lib.build_sorted_index_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_BUILD_SORTED_INDEX_ARGUMENTS = ("values", "n_values", "sorted_indices", "ierr",)
#: For a derived argument, the one the caller passed it in
_BUILD_SORTED_INDEX_ARGUMENT_SOURCES = (None, "values", None, None,)

_lib.sorted_index_range_query_c.restype = None
_lib.sorted_index_range_query_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_double),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_SORTED_INDEX_RANGE_QUERY_ARGUMENTS = ("values", "n_values", "lower_bound", "upper_bound", "output_indices", "n_matches", "ierr",)
#: For a derived argument, the one the caller passed it in
_SORTED_INDEX_RANGE_QUERY_ARGUMENT_SOURCES = (None, "values", None, None, None, None, None,)

_lib.sorted_index_range_query_expert_c.restype = None
_lib.sorted_index_range_query_expert_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_double),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_SORTED_INDEX_RANGE_QUERY_EXPERT_ARGUMENTS = ("values", "values_perm", "n_values", "lower_bound", "upper_bound", "output_indices", "n_matches", "ierr",)
#: For a derived argument, the one the caller passed it in
_SORTED_INDEX_RANGE_QUERY_EXPERT_ARGUMENT_SOURCES = (None, None, "values", None, None, None, None, None,)

def sorted_index_value_at(
        values,
        position,
):
    r"""The value at a rank of the sorted index: the position-th smallest of `values`

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        The values to look up
    position : int
        The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
        The minimum valid value is `1`.
        The maximum valid value is `n_values`.

    Returns
    -------
    sorted_value : float
        The value at that rank: the position-th smallest of `values`

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_sorted_index::sorted_index_value_at`, whose argument names are
    the ones an error message reports.

    This entry point seeds `values_perm` and sorts it by `values`.
    Call `sorted_index_value_at_expert` to do that yourself.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)
    position = _contract.integer(position, "position")

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # outputs and work arrays, which the caller never sees
    sorted_value = _ctypes.c_double(0)
    ierr = _ctypes.c_int(0)

    _lib.sorted_index_value_at_c(
        values,
        _ctypes.byref(_ctypes.c_int(n_values)),
        _ctypes.byref(_ctypes.c_int(position)),
        _ctypes.byref(sorted_value),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _SORTED_INDEX_VALUE_AT_ARGUMENTS, _SORTED_INDEX_VALUE_AT_ARGUMENT_SOURCES)

    return sorted_value.value

def sorted_index_value_at_expert(
        values,
        values_perm,
        position,
):
    r"""The value at a rank of the sorted index: the position-th smallest of `values`

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        The values to look up
    values_perm : np.ndarray[np.int32] of shape (n_values,)
        The sorted index of `values`, as
        :func:`tensor_omics.build_sorted_index` returns it. The allocating entry point
        builds it for you; the expert one takes the index you supply as it is, so a caller
        that already holds one can reuse it: the result is the value its `position`-th entry
        points to.
        The minimum valid value is `1`.
        The maximum valid value is `n_values`.
    position : int
        The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
        The minimum valid value is `1`.
        The maximum valid value is `n_values`.

    Returns
    -------
    sorted_value : float
        The value at that rank: the position-th smallest of `values`

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_sorted_index::sorted_index_value_at_expert`, whose argument names are
    the ones an error message reports.

    The expert entry point: you supply `values_perm` yourself.
    `sorted_index_value_at` seeds `values_perm` and sorts it by `values`.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)
    values_perm = _contract.integers(values_perm, "values_perm", ndim=1)
    position = _contract.integer(position, "position")

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if values_perm.shape[0] != n_values:
        raise _ToxArgumentError(f"'values_perm' has {values_perm.shape[0]} along axis 0, but 'values' implies n_values == {n_values}; 'values_perm' is declared with shape (n_values)", argument="values_perm")

    # outputs and work arrays, which the caller never sees
    sorted_value = _ctypes.c_double(0)
    ierr = _ctypes.c_int(0)

    _lib.sorted_index_value_at_expert_c(
        values,
        values_perm,
        _ctypes.byref(_ctypes.c_int(n_values)),
        _ctypes.byref(_ctypes.c_int(position)),
        _ctypes.byref(sorted_value),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _SORTED_INDEX_VALUE_AT_EXPERT_ARGUMENTS, _SORTED_INDEX_VALUE_AT_EXPERT_ARGUMENT_SOURCES)

    return sorted_value.value

def build_sorted_index(
        values,
):
    r"""The sorted index of `values`: the positions that put it in ascending order

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        The values to index

    Returns
    -------
    sorted_indices : np.ndarray[np.int32] of shape (n_values,), read-only
        The 1-based positions of the values in ascending order of value: the first points
        to the smallest value, the last to the largest. Equal values come in an unspecified
        order.
        A result is a value; call `.copy()` to obtain a modifiable array.

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_sorted_index::build_sorted_index`, whose argument names are
    the ones an error message reports.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # outputs and work arrays, which the caller never sees
    sorted_indices = _np.empty((n_values,), dtype=_np.int32, order='C')
    ierr = _ctypes.c_int(0)

    _lib.build_sorted_index_c(
        values,
        _ctypes.byref(_ctypes.c_int(n_values)),
        sorted_indices,
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _BUILD_SORTED_INDEX_ARGUMENTS, _BUILD_SORTED_INDEX_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    sorted_indices.flags.writeable = False

    return sorted_indices

def sorted_index_range_query(
        values,
        lower_bound,
        upper_bound,
):
    r"""The positions of the values in [lower_bound, upper_bound], in ascending order of value

    Finds the values between two inclusive bounds through the sorted index of `values`.
    With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    index, O(log n_values + n_matches). Each entry point first validates every value (and the
    expert one every index entry), O(n_values); the allocating one also builds the index, an
    O(n_values log n_values) sort.

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        The values to search
    lower_bound : float
        The smallest value to match, inclusive
        The maximum valid value is `upper_bound`.
    upper_bound : float
        The largest value to match, inclusive

    Returns
    -------
    output_indices : np.ndarray[np.int32] of shape (n_values,), read-only
        The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
        ascending order of value; equal values come in an unspecified order.
        The first `n_matches` elements will hold the results.
        A result is a value; call `.copy()` to obtain a modifiable array.

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_sorted_index::sorted_index_range_query`, whose argument names are
    the ones an error message reports.

    This entry point seeds `values_perm` and sorts it by `values`.
    Call `sorted_index_range_query_expert` to do that yourself.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)
    lower_bound = _contract.real(lower_bound, "lower_bound")
    upper_bound = _contract.real(upper_bound, "upper_bound")

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # outputs and work arrays, which the caller never sees
    output_indices = _np.empty((n_values,), dtype=_np.int32, order='C')
    n_matches = _ctypes.c_int(0)
    ierr = _ctypes.c_int(0)

    _lib.sorted_index_range_query_c(
        values,
        _ctypes.byref(_ctypes.c_int(n_values)),
        _ctypes.byref(_ctypes.c_double(lower_bound)),
        _ctypes.byref(_ctypes.c_double(upper_bound)),
        output_indices,
        _ctypes.byref(n_matches),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _SORTED_INDEX_RANGE_QUERY_ARGUMENTS, _SORTED_INDEX_RANGE_QUERY_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    output_indices.flags.writeable = False

    return output_indices[..., :n_matches.value]

def sorted_index_range_query_expert(
        values,
        values_perm,
        lower_bound,
        upper_bound,
):
    r"""The positions of the values in [lower_bound, upper_bound], in ascending order of value

    Finds the values between two inclusive bounds through the sorted index of `values`.
    With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    index, O(log n_values + n_matches). Each entry point first validates every value (and the
    expert one every index entry), O(n_values); the allocating one also builds the index, an
    O(n_values log n_values) sort.

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        The values to search
    values_perm : np.ndarray[np.int32] of shape (n_values,)
        The sorted index of `values`, as :func:`tensor_omics.build_sorted_index`
        returns it. The allocating entry point builds it for you; the expert one takes the
        index you supply, so a caller that already holds one can reuse it across queries.
        Its entries are only checked to lie within `values`: an index that does not sort
        `values` gives unspecified positions, possibly repeated, each within `values`.
        The minimum valid value is `1`.
        The maximum valid value is `n_values`.
    lower_bound : float
        The smallest value to match, inclusive
        The maximum valid value is `upper_bound`.
    upper_bound : float
        The largest value to match, inclusive

    Returns
    -------
    output_indices : np.ndarray[np.int32] of shape (n_values,), read-only
        The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
        ascending order of value; equal values come in an unspecified order.
        The first `n_matches` elements will hold the results.
        A result is a value; call `.copy()` to obtain a modifiable array.

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_sorted_index::sorted_index_range_query_expert`, whose argument names are
    the ones an error message reports.

    The expert entry point: you supply `values_perm` yourself.
    `sorted_index_range_query` seeds `values_perm` and sorts it by `values`.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)
    values_perm = _contract.integers(values_perm, "values_perm", ndim=1)
    lower_bound = _contract.real(lower_bound, "lower_bound")
    upper_bound = _contract.real(upper_bound, "upper_bound")

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if values_perm.shape[0] != n_values:
        raise _ToxArgumentError(f"'values_perm' has {values_perm.shape[0]} along axis 0, but 'values' implies n_values == {n_values}; 'values_perm' is declared with shape (n_values)", argument="values_perm")

    # outputs and work arrays, which the caller never sees
    output_indices = _np.empty((n_values,), dtype=_np.int32, order='C')
    n_matches = _ctypes.c_int(0)
    ierr = _ctypes.c_int(0)

    _lib.sorted_index_range_query_expert_c(
        values,
        values_perm,
        _ctypes.byref(_ctypes.c_int(n_values)),
        _ctypes.byref(_ctypes.c_double(lower_bound)),
        _ctypes.byref(_ctypes.c_double(upper_bound)),
        output_indices,
        _ctypes.byref(n_matches),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _SORTED_INDEX_RANGE_QUERY_EXPERT_ARGUMENTS, _SORTED_INDEX_RANGE_QUERY_EXPERT_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    output_indices.flags.writeable = False

    return output_indices[..., :n_matches.value]

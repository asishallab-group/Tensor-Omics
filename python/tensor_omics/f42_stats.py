r"""f42_stats

Descriptive statistics: quantiles, empirical distribution functions, and 2-D LOESS smoothing.

One of the modules the `f42_utils` family gathers.

Python binding, generated from f42_stats. Do not edit.
"""

import ctypes as _ctypes
import os as _os

import numpy as _np

from . import _contract as _contract
from .error_handling import ToxArgumentError as _ToxArgumentError, check_err_code as _check_err_code
from .library import load_library as _load_library, nullable as _nullable

_lib = _load_library()

_lib.loess_smooth_2d_c.restype = None
_lib.loess_smooth_2d_c.argtypes = (
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_double),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_LOESS_SMOOTH_2D_ARGUMENTS = ("n_total", "n_target", "x_ref", "y_ref", "indices_used", "n_used", "x_query", "kernel_sigma", "kernel_cutoff", "y_out", "ierr",)
#: For a derived argument, the one the caller passed it in
_LOESS_SMOOTH_2D_ARGUMENT_SOURCES = ("x_ref", "x_query", None, None, None, "indices_used", None, None, None, None, None,)

_lib.compute_edf_c.restype = None
_lib.compute_edf_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_COMPUTE_EDF_ARGUMENTS = ("values", "n_values", "unique_values", "cdf_values", "n_unique", "ierr",)
#: For a derived argument, the one the caller passed it in
_COMPUTE_EDF_ARGUMENT_SOURCES = (None, "values", None, None, None, None,)

_lib.compute_edf_expert_c.restype = None
_lib.compute_edf_expert_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_COMPUTE_EDF_EXPERT_ARGUMENTS = ("values", "n_values", "values_perm", "unique_values", "cdf_values", "n_unique", "ierr",)
#: For a derived argument, the one the caller passed it in
_COMPUTE_EDF_EXPERT_ARGUMENT_SOURCES = (None, "values", None, None, None, None, None,)

_lib.calc_quantile_c.restype = None
_lib.calc_quantile_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_CALC_QUANTILE_ARGUMENTS = ("array", "n_array", "level", "value", "n_considered", "ierr",)
#: For a derived argument, the one the caller passed it in
_CALC_QUANTILE_ARGUMENT_SOURCES = (None, "array", None, None, None, None,)

_lib.calc_quantile_expert_c.restype = None
_lib.calc_quantile_expert_c.argtypes = (
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_int),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_CALC_QUANTILE_EXPERT_ARGUMENTS = ("array", "n_array", "array_perm", "level", "value", "n_considered", "ierr",)
#: For a derived argument, the one the caller passed it in
_CALC_QUANTILE_EXPERT_ARGUMENT_SOURCES = (None, "array", None, None, None, None, None,)

_lib.compute_scaled_distance_tail_probability_c.restype = None
_lib.compute_scaled_distance_tail_probability_c.argtypes = (
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_ARGUMENTS = ("n_genes", "rdi", "sorted_rdi", "tail_probability", "c_const", "ierr",)
#: For a derived argument, the one the caller passed it in
_COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_ARGUMENT_SOURCES = ("rdi", None, None, None, None, None,)

_lib.compute_scaled_distance_tail_probability_expert_c.restype = None
_lib.compute_scaled_distance_tail_probability_expert_c.argtypes = (
    _ctypes.POINTER(_ctypes.c_int),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.int32, ndim=1, flags='C_CONTIGUOUS'),
    _np.ctypeslib.ndpointer(dtype=_np.float64, ndim=1, flags='C_CONTIGUOUS'),
    _ctypes.POINTER(_ctypes.c_double),
    _ctypes.POINTER(_ctypes.c_int),
)

#: The wrapped procedure's arguments, so an error can name one
_COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_EXPERT_ARGUMENTS = ("n_genes", "rdi", "sorted_rdi", "sorted_rdi_perm", "tail_probability", "c_const", "ierr",)
#: For a derived argument, the one the caller passed it in
_COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_EXPERT_ARGUMENT_SOURCES = ("rdi", None, None, None, None, None, None,)

def loess_smooth_2d(
        x_ref,
        y_ref,
        indices_used,
        x_query,
        kernel_sigma,
        kernel_cutoff,
):
    r"""Performs LOESS smoothing on a set of data points

    Smooths `y_ref` at `x_query` using reference points `x_ref`, `y_ref`, and kernel parameters.
    The user must pre-filter data and provide only valid indices in indices_used.

    A query equal to a used `x_ref` gets that point's `y_ref`. Any other query gets the mean of
    the used points within the cutoff, each weighted by exp(-(distance/kernel_sigma)**2); where
    no point has a weight (none within the cutoff, `kernel_sigma` zero, or every weight too small
    to represent) it gets the `y_ref` of its nearest used point, the first in `indices_used` order
    among equally near ones.

    Parameters
    ----------
    x_ref : np.ndarray[np.float64] of shape (n_total,)
        Reference x-coordinates.
    y_ref : np.ndarray[np.float64] of shape (n_total,)
        Reference y-coordinates (length n_total).
    indices_used : np.ndarray[np.int32] of shape (n_used,)
        Indices of reference points used for smoothing (only valid indices).
        The minimum valid value is `1`.
        The maximum valid value is `n_total`.
    x_query : np.ndarray[np.float64] of shape (n_target,)
        Target x-coordinates to smooth.
    kernel_sigma : float
        Bandwidth parameter for the kernel. Zero switches the kernel off: every query gets
        its nearest neighbour.
        The minimum valid value is `0.0`.
    kernel_cutoff : float
        Cutoff for the kernel, in units of `kernel_sigma`: a point is weighted only when its
        distance to the query is at most `kernel_cutoff*kernel_sigma`. Zero weights no
        point, so every query gets its nearest neighbour.
        The minimum valid value is `0.0`.

    Returns
    -------
    y_out : np.ndarray[np.float64] of shape (n_target,), read-only
        Output smoothed values (length n_target).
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
    Generated from the Fortran procedure `f42_stats::loess_smooth_2d`, whose argument names are
    the ones an error message reports.
    """
    # check every input by the input contract, converting only when C needs it
    x_ref = _contract.reals(x_ref, "x_ref", ndim=1)
    y_ref = _contract.reals(y_ref, "y_ref", ndim=1)
    indices_used = _contract.integers(indices_used, "indices_used", ndim=1)
    x_query = _contract.reals(x_query, "x_query", ndim=1)
    kernel_sigma = _contract.real(kernel_sigma, "kernel_sigma")
    kernel_cutoff = _contract.real(kernel_cutoff, "kernel_cutoff")

    # what the inputs already say, rather than asking for it again
    n_total = x_ref.shape[0]
    n_target = x_query.shape[0]
    n_used = indices_used.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if y_ref.shape[0] != n_total:
        raise _ToxArgumentError(f"'y_ref' has {y_ref.shape[0]} along axis 0, but 'x_ref' implies n_total == {n_total}; 'y_ref' is declared with shape (n_total)", argument="y_ref")

    # outputs and work arrays, which the caller never sees
    y_out = _np.empty((n_target,), dtype=_np.float64, order='C')
    ierr = _ctypes.c_int(0)

    _lib.loess_smooth_2d_c(
        _ctypes.byref(_ctypes.c_int(n_total)),
        _ctypes.byref(_ctypes.c_int(n_target)),
        x_ref,
        y_ref,
        indices_used,
        _ctypes.byref(_ctypes.c_int(n_used)),
        x_query,
        _ctypes.byref(_ctypes.c_double(kernel_sigma)),
        _ctypes.byref(_ctypes.c_double(kernel_cutoff)),
        y_out,
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _LOESS_SMOOTH_2D_ARGUMENTS, _LOESS_SMOOTH_2D_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    y_out.flags.writeable = False

    return y_out

def compute_edf(
        values,
):
    r"""Compute the Empirical Distribution Function (EDF) from a sorted permutation

    Returns the sorted unique values and the fraction of `values` at or below each.
    The fractions lie in (0, 1]. Values are compared exactly, so -0.0 and 0.0 are one value.

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        Array of observed data values (e.g., contributions or spikes).

    Returns
    -------
    dict
        with keys:

        unique_values : np.ndarray[np.float64] of shape (n_values,), read-only
            Sorted unique data values.
            The first `n_unique` elements will hold the results.
            A result is a value; call `.copy()` to obtain a modifiable array.
        cdf_values : np.ndarray[np.float64] of shape (n_values,), read-only
            Corresponding cumulative frequencies between 0 and 1.
            The first `n_unique` elements will hold the results.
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
    Generated from the Fortran procedure `f42_stats::compute_edf`, whose argument names are
    the ones an error message reports.

    This entry point seeds `values_perm` and sorts it by `values`.
    Call `compute_edf_expert` to do that yourself.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # outputs and work arrays, which the caller never sees
    unique_values = _np.empty((n_values,), dtype=_np.float64, order='C')
    cdf_values = _np.empty((n_values,), dtype=_np.float64, order='C')
    n_unique = _ctypes.c_int(0)
    ierr = _ctypes.c_int(0)

    _lib.compute_edf_c(
        values,
        _ctypes.byref(_ctypes.c_int(n_values)),
        unique_values,
        cdf_values,
        _ctypes.byref(n_unique),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _COMPUTE_EDF_ARGUMENTS, _COMPUTE_EDF_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    unique_values.flags.writeable = False
    cdf_values.flags.writeable = False

    return {
        "unique_values": unique_values[..., :n_unique.value],
        "cdf_values": cdf_values[..., :n_unique.value],
    }

def compute_edf_expert(
        values,
        values_perm,
):
    r"""Compute the Empirical Distribution Function (EDF) from a sorted permutation

    Returns the sorted unique values and the fraction of `values` at or below each.
    The fractions lie in (0, 1]. Values are compared exactly, so -0.0 and 0.0 are one value.

    Parameters
    ----------
    values : np.ndarray[np.float64] of shape (n_values,)
        Array of observed data values (e.g., contributions or spikes).
    values_perm : np.ndarray[np.int32] of shape (n_values,)
        Permutation of `values` in ascending order. The allocating entry point builds
        and heapsorts it for you; the expert one takes whatever order you supply.
        The minimum valid value is `1`.
        The maximum valid value is `n_values`.

    Returns
    -------
    dict
        with keys:

        unique_values : np.ndarray[np.float64] of shape (n_values,), read-only
            Sorted unique data values.
            The first `n_unique` elements will hold the results.
            A result is a value; call `.copy()` to obtain a modifiable array.
        cdf_values : np.ndarray[np.float64] of shape (n_values,), read-only
            Corresponding cumulative frequencies between 0 and 1.
            The first `n_unique` elements will hold the results.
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
    Generated from the Fortran procedure `f42_stats::compute_edf_expert`, whose argument names are
    the ones an error message reports.

    The expert entry point: you supply `values_perm` yourself.
    `compute_edf` seeds `values_perm` and sorts it by `values`.
    """
    # check every input by the input contract, converting only when C needs it
    values = _contract.reals(values, "values", ndim=1)
    values_perm = _contract.integers(values_perm, "values_perm", ndim=1)

    # what the inputs already say, rather than asking for it again
    n_values = values.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if values_perm.shape[0] != n_values:
        raise _ToxArgumentError(f"'values_perm' has {values_perm.shape[0]} along axis 0, but 'values' implies n_values == {n_values}; 'values_perm' is declared with shape (n_values)", argument="values_perm")

    # outputs and work arrays, which the caller never sees
    unique_values = _np.empty((n_values,), dtype=_np.float64, order='C')
    cdf_values = _np.empty((n_values,), dtype=_np.float64, order='C')
    n_unique = _ctypes.c_int(0)
    ierr = _ctypes.c_int(0)

    _lib.compute_edf_expert_c(
        values,
        _ctypes.byref(_ctypes.c_int(n_values)),
        values_perm,
        unique_values,
        cdf_values,
        _ctypes.byref(n_unique),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _COMPUTE_EDF_EXPERT_ARGUMENTS, _COMPUTE_EDF_EXPERT_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    unique_values.flags.writeable = False
    cdf_values.flags.writeable = False

    return {
        "unique_values": unique_values[..., :n_unique.value],
        "cdf_values": cdf_values[..., :n_unique.value],
    }

def calc_quantile(
        array,
        level,
        n_considered=0,
):
    r"""Calculate the quantile of an array at a given level, given a sorted permutation

    Uses linear interpolation between adjacent values.

    Parameters
    ----------
    array : np.ndarray[np.float64] of shape (n_array,)
        input array
    level : float
        quantile level as a fraction in [0,1] (e.g. 0.95 for the 95th percentile)
        The minimum valid value is `0.0`.
        The maximum valid value is `1.0`.
    n_considered : int, optional, default 0
        How many leading entries of `array_perm` the quantile is taken over, for a
        quantile of a subset -- the trailing entries are ignored rather than sliced
        off, so the permutation stays the shape the sort produced. Zero, the default,
        considers all `n_array` of them.
        The default value is `0`.
        The minimum valid value is `0`.
        The maximum valid value is `n_array`.

    Returns
    -------
    value : float
        the quantile: the value a fraction `level` of the considered entries lies at or below

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_stats::calc_quantile`, whose argument names are
    the ones an error message reports.

    This entry point seeds `array_perm` and sorts it by `array`.
    Call `calc_quantile_expert` to do that yourself.
    """
    # check every input by the input contract, converting only when C needs it
    array = _contract.reals(array, "array", ndim=1)
    level = _contract.real(level, "level")
    n_considered = _contract.integer(n_considered, "n_considered")

    # what the inputs already say, rather than asking for it again
    n_array = array.shape[0]

    # outputs and work arrays, which the caller never sees
    value = _ctypes.c_double(0)
    ierr = _ctypes.c_int(0)

    _lib.calc_quantile_c(
        array,
        _ctypes.byref(_ctypes.c_int(n_array)),
        _ctypes.byref(_ctypes.c_double(level)),
        _ctypes.byref(value),
        _ctypes.byref(_ctypes.c_int(n_considered)),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _CALC_QUANTILE_ARGUMENTS, _CALC_QUANTILE_ARGUMENT_SOURCES)

    return value.value

def calc_quantile_expert(
        array,
        array_perm,
        level,
        n_considered=0,
):
    r"""Calculate the quantile of an array at a given level, given a sorted permutation

    Uses linear interpolation between adjacent values.

    Parameters
    ----------
    array : np.ndarray[np.float64] of shape (n_array,)
        input array
    array_perm : np.ndarray[np.int32] of shape (n_array,)
        Permutation of `array` in ascending order. The allocating entry point builds and
        heapsorts it for you; the expert one takes whatever order you supply.
        The minimum valid value is `1`.
        The maximum valid value is `n_array`.
    level : float
        quantile level as a fraction in [0,1] (e.g. 0.95 for the 95th percentile)
        The minimum valid value is `0.0`.
        The maximum valid value is `1.0`.
    n_considered : int, optional, default 0
        How many leading entries of `array_perm` the quantile is taken over, for a
        quantile of a subset -- the trailing entries are ignored rather than sliced
        off, so the permutation stays the shape the sort produced. Zero, the default,
        considers all `n_array` of them.
        The default value is `0`.
        The minimum valid value is `0`.
        The maximum valid value is `n_array`.

    Returns
    -------
    value : float
        the quantile: the value a fraction `level` of the considered entries lies at or below

    Raises
    ------
    ToxArgumentError
        If an argument is refused before the library is called: its shape, type
        or value. A ToxInputError without a code, and a TypeError and a ValueError.
    ToxError
        If the underlying Fortran reports an error.

    Notes
    -----
    Generated from the Fortran procedure `f42_stats::calc_quantile_expert`, whose argument names are
    the ones an error message reports.

    The expert entry point: you supply `array_perm` yourself.
    `calc_quantile` seeds `array_perm` and sorts it by `array`.
    """
    # check every input by the input contract, converting only when C needs it
    array = _contract.reals(array, "array", ndim=1)
    array_perm = _contract.integers(array_perm, "array_perm", ndim=1)
    level = _contract.real(level, "level")
    n_considered = _contract.integer(n_considered, "n_considered")

    # what the inputs already say, rather than asking for it again
    n_array = array.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if array_perm.shape[0] != n_array:
        raise _ToxArgumentError(f"'array_perm' has {array_perm.shape[0]} along axis 0, but 'array' implies n_array == {n_array}; 'array_perm' is declared with shape (n_array)", argument="array_perm")

    # outputs and work arrays, which the caller never sees
    value = _ctypes.c_double(0)
    ierr = _ctypes.c_int(0)

    _lib.calc_quantile_expert_c(
        array,
        _ctypes.byref(_ctypes.c_int(n_array)),
        array_perm,
        _ctypes.byref(_ctypes.c_double(level)),
        _ctypes.byref(value),
        _ctypes.byref(_ctypes.c_int(n_considered)),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _CALC_QUANTILE_EXPERT_ARGUMENTS, _CALC_QUANTILE_EXPERT_ARGUMENT_SOURCES)

    return value.value

def compute_scaled_distance_tail_probability(
        rdi,
        sorted_rdi,
        c_const,
):
    r"""Calculate the empirical upper-tail probability (effect-size measure) of scaled expression distances (RDI)

    This is NOT a null-hypothesis-testing p-value: each distance is compared against the
    observed distribution it was drawn from, not an independently generated null distribution.
    It instead measures how extreme an observed distance is relative to all observed distances.

    Implements:
    T(d) = ( #{di in D | di >= d} + c ) / ( |D| + c )

    Because distances are non-negative, a one-sided upper-tail probability is used.

    Assumptions / preconditions:
    - sorted_rdi(1:n_genes) contains the empirical distribution D, in any order.
    - If invalid RDIs exist (negative), they should already be mapped to 0 in the distribution

    Parameters
    ----------
    rdi : np.ndarray[np.float64] of shape (n_genes,)
        The distances d to score, one per gene. A negative one is taken as invalid and gets 1.
    sorted_rdi : np.ndarray[np.float64] of shape (n_genes,)
        The empirical distribution D, with non-negative values, in any order: the plain entry
        point sorts a permutation of it, the expert one takes `sorted_rdi_perm`.
    c_const : float
        The pseudo-count c, added to the count and to |D|; typically 1. Zero gives the plain
        fraction of D at or above d.
        The minimum valid value is `0.0`.

    Returns
    -------
    tail_probability : np.ndarray[np.float64] of shape (n_genes,), read-only
        Output array to store the computed upper-tail probability for each gene.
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
    Generated from the Fortran procedure `f42_stats::compute_scaled_distance_tail_probability`, whose argument names are
    the ones an error message reports.

    This entry point seeds `sorted_rdi_perm` and sorts it by `sorted_rdi`.
    Call `compute_scaled_distance_tail_probability_expert` to do that yourself.
    """
    # check every input by the input contract, converting only when C needs it
    rdi = _contract.reals(rdi, "rdi", ndim=1)
    sorted_rdi = _contract.reals(sorted_rdi, "sorted_rdi", ndim=1)
    c_const = _contract.real(c_const, "c_const")

    # what the inputs already say, rather than asking for it again
    n_genes = rdi.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if sorted_rdi.shape[0] != n_genes:
        raise _ToxArgumentError(f"'sorted_rdi' has {sorted_rdi.shape[0]} along axis 0, but 'rdi' implies n_genes == {n_genes}; 'sorted_rdi' is declared with shape (n_genes)", argument="sorted_rdi")

    # outputs and work arrays, which the caller never sees
    tail_probability = _np.empty((n_genes,), dtype=_np.float64, order='C')
    ierr = _ctypes.c_int(0)

    _lib.compute_scaled_distance_tail_probability_c(
        _ctypes.byref(_ctypes.c_int(n_genes)),
        rdi,
        sorted_rdi,
        tail_probability,
        _ctypes.byref(_ctypes.c_double(c_const)),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_ARGUMENTS, _COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    tail_probability.flags.writeable = False

    return tail_probability

def compute_scaled_distance_tail_probability_expert(
        rdi,
        sorted_rdi,
        sorted_rdi_perm,
        c_const,
):
    r"""Calculate the empirical upper-tail probability (effect-size measure) of scaled expression distances (RDI)

    This is NOT a null-hypothesis-testing p-value: each distance is compared against the
    observed distribution it was drawn from, not an independently generated null distribution.
    It instead measures how extreme an observed distance is relative to all observed distances.

    Implements:
    T(d) = ( #{di in D | di >= d} + c ) / ( |D| + c )

    Because distances are non-negative, a one-sided upper-tail probability is used.

    Assumptions / preconditions:
    - sorted_rdi(1:n_genes) contains the empirical distribution D, in any order.
    - If invalid RDIs exist (negative), they should already be mapped to 0 in the distribution

    Parameters
    ----------
    rdi : np.ndarray[np.float64] of shape (n_genes,)
        The distances d to score, one per gene. A negative one is taken as invalid and gets 1.
    sorted_rdi : np.ndarray[np.float64] of shape (n_genes,)
        The empirical distribution D, with non-negative values, in any order: the plain entry
        point sorts a permutation of it, the expert one takes `sorted_rdi_perm`.
    sorted_rdi_perm : np.ndarray[np.int32] of shape (n_genes,)
        Permutation of `sorted_rdi` in ascending order. The allocating entry point builds
        and heapsorts it for you; the expert one takes whatever order you supply.
        The minimum valid value is `1`.
        The maximum valid value is `n_genes`.
    c_const : float
        The pseudo-count c, added to the count and to |D|; typically 1. Zero gives the plain
        fraction of D at or above d.
        The minimum valid value is `0.0`.

    Returns
    -------
    tail_probability : np.ndarray[np.float64] of shape (n_genes,), read-only
        Output array to store the computed upper-tail probability for each gene.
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
    Generated from the Fortran procedure `f42_stats::compute_scaled_distance_tail_probability_expert`, whose argument names are
    the ones an error message reports.

    The expert entry point: you supply `sorted_rdi_perm` yourself.
    `compute_scaled_distance_tail_probability` seeds `sorted_rdi_perm` and sorts it by `sorted_rdi`.
    """
    # check every input by the input contract, converting only when C needs it
    rdi = _contract.reals(rdi, "rdi", ndim=1)
    sorted_rdi = _contract.reals(sorted_rdi, "sorted_rdi", ndim=1)
    sorted_rdi_perm = _contract.integers(sorted_rdi_perm, "sorted_rdi_perm", ndim=1)
    c_const = _contract.real(c_const, "c_const")

    # what the inputs already say, rather than asking for it again
    n_genes = rdi.shape[0]

    # Fortran cannot check that an array has the shape it is declared with; this can
    if sorted_rdi.shape[0] != n_genes:
        raise _ToxArgumentError(f"'sorted_rdi' has {sorted_rdi.shape[0]} along axis 0, but 'rdi' implies n_genes == {n_genes}; 'sorted_rdi' is declared with shape (n_genes)", argument="sorted_rdi")
    if sorted_rdi_perm.shape[0] != n_genes:
        raise _ToxArgumentError(f"'sorted_rdi_perm' has {sorted_rdi_perm.shape[0]} along axis 0, but 'rdi' implies n_genes == {n_genes}; 'sorted_rdi_perm' is declared with shape (n_genes)", argument="sorted_rdi_perm")

    # outputs and work arrays, which the caller never sees
    tail_probability = _np.empty((n_genes,), dtype=_np.float64, order='C')
    ierr = _ctypes.c_int(0)

    _lib.compute_scaled_distance_tail_probability_expert_c(
        _ctypes.byref(_ctypes.c_int(n_genes)),
        rdi,
        sorted_rdi,
        sorted_rdi_perm,
        tail_probability,
        _ctypes.byref(_ctypes.c_double(c_const)),
        _ctypes.byref(ierr),
    )

    _check_err_code(ierr.value, _COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_EXPERT_ARGUMENTS, _COMPUTE_SCALED_DISTANCE_TAIL_PROBABILITY_EXPERT_ARGUMENT_SOURCES)

    # a result is a value: modify a copy, not this
    tail_probability.flags.writeable = False

    return tail_probability

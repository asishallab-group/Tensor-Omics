"""
The `f42_stats` suite: `loess_smooth_2d`, `compute_edf`, `calc_quantile` and
`compute_scaled_distance_tail_probability`, each with its expert tier where it has one, can be
called from Python, return the documented types and shapes, and raise the documented errors,
naming the argument. Whether the numbers are right is the Fortran suite's job
(test/mod_test_f42_stats/), as the coding guide's "Where to Test What" asks; the one value each
entry point is checked for here, all exact, is there to show that the binding hands the arrays
over in order, that indices and permutations are 1-based, and that the scalars arrive.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from tensor_omics import (calc_quantile, calc_quantile_expert, compute_edf, compute_edf_expert,
                          compute_scaled_distance_tail_probability,
                          compute_scaled_distance_tail_probability_expert, loess_smooth_2d)
from test_helpers import run_all_tests, assert_error
from tensor_omics.error_handling import ERR_EMPTY_INPUT, ERR_INVALID_INPUT, ERR_NAN_INF


def _assert_read_only_reals(array, name, shape):
    assert isinstance(array, np.ndarray), f"{name}: expected a numpy array, got {type(array).__name__}"
    assert array.dtype == np.float64, f"{name}: expected float64, got {array.dtype}"
    assert array.shape == shape, f"{name}: expected shape {shape}, got {array.shape}"
    assert not array.flags.writeable, f"{name}: a result is a value, it should be read-only"


def _with(array, index, value):
    """A copy of `array` with element `index` set to `value`."""
    changed = np.array(array, dtype=np.float64)
    changed[index] = value
    return changed


# =====================
# loess_smooth_2d
# =====================

X_REF = np.array([0.0, 1.0, 2.0])
Y_REF = np.array([5.0, 6.0, 7.0])


def test_loess_smooth_2d():
    # indices_used is 1-based: [3, 1] are the points at x = 2 and x = 0, which the two queries
    # match in that order
    y_out = loess_smooth_2d(X_REF, Y_REF, np.array([3, 1], dtype=np.int32), np.array([2.0, 0.0]), 1.0, 3.0)
    _assert_read_only_reals(y_out, "y_out", (2,))
    assert np.array_equal(y_out, [7.0, 5.0]), f"got {y_out}"


def test_loess_smooth_2d_rejects_an_index_past_the_points():
    for index in (0, 4):
        assert_error(lambda: loess_smooth_2d(X_REF, Y_REF, np.array([1, index], dtype=np.int32),
                                             np.array([0.5]), 1.0, 3.0),
                     f"indices_used {index} for 3 points", ERR_INVALID_INPUT, argument="indices_used")


def test_loess_smooth_2d_rejects_a_negative_sigma_or_cutoff():
    indices_used = np.array([1, 2, 3], dtype=np.int32)
    assert_error(lambda: loess_smooth_2d(X_REF, Y_REF, indices_used, np.array([0.5]), -1.0, 3.0),
                 "sigma -1", ERR_INVALID_INPUT, argument="kernel_sigma")
    assert_error(lambda: loess_smooth_2d(X_REF, Y_REF, indices_used, np.array([0.5]), 1.0, -1.0),
                 "cutoff -1", ERR_INVALID_INPUT, argument="kernel_cutoff")


def test_loess_smooth_2d_rejects_nan_and_inf():
    indices_used = np.array([1, 2, 3], dtype=np.int32)
    query = np.array([0.5, 1.5])
    assert_error(lambda: loess_smooth_2d(_with(X_REF, 1, np.nan), Y_REF, indices_used, query, 1.0, 3.0),
                 "a NaN x_ref", ERR_NAN_INF, argument="x_ref")
    assert_error(lambda: loess_smooth_2d(X_REF, _with(Y_REF, 2, np.inf), indices_used, query, 1.0, 3.0),
                 "an infinite y_ref", ERR_NAN_INF, argument="y_ref")
    assert_error(lambda: loess_smooth_2d(X_REF, Y_REF, indices_used, _with(query, 0, -np.inf), 1.0, 3.0),
                 "an infinite x_query", ERR_NAN_INF, argument="x_query")


def test_loess_smooth_2d_rejects_empty_input():
    # n_total, n_target and n_used are read off x_ref, x_query and indices_used
    indices_used = np.array([1], dtype=np.int32)
    query = np.array([0.5])
    assert_error(lambda: loess_smooth_2d(np.empty(0), np.empty(0), indices_used, query, 1.0, 3.0),
                 "no reference points", ERR_EMPTY_INPUT, argument="x_ref")
    assert_error(lambda: loess_smooth_2d(X_REF, Y_REF, indices_used, np.empty(0), 1.0, 3.0),
                 "no queries", ERR_EMPTY_INPUT, argument="x_query")
    assert_error(lambda: loess_smooth_2d(X_REF, Y_REF, np.empty(0, dtype=np.int32), query, 1.0, 3.0),
                 "no used points", ERR_EMPTY_INPUT, argument="indices_used")


# =====================
# compute_edf, compute_edf_expert
# =====================

VALUES = np.array([3.0, 1.0, 2.0, 1.0])
#: the 1-based permutation that sorts VALUES
VALUES_PERM = np.array([2, 4, 3, 1], dtype=np.int32)


def _assert_edf(result, name):
    assert set(result) == {"unique_values", "cdf_values"}, f"{name}: got keys {sorted(result)}"
    # n_unique is 3, and both arrays come back cut to it
    _assert_read_only_reals(result["unique_values"], f"{name}: unique_values", (3,))
    _assert_read_only_reals(result["cdf_values"], f"{name}: cdf_values", (3,))
    assert np.array_equal(result["unique_values"], [1.0, 2.0, 3.0]), f"{name}: got {result['unique_values']}"
    assert np.array_equal(result["cdf_values"], [0.5, 0.75, 1.0]), f"{name}: got {result['cdf_values']}"


def test_compute_edf():
    _assert_edf(compute_edf(VALUES), "compute_edf")


def test_compute_edf_expert():
    _assert_edf(compute_edf_expert(VALUES, VALUES_PERM), "compute_edf_expert")


def test_compute_edf_rejects_nan_and_inf():
    assert_error(lambda: compute_edf(_with(VALUES, 0, np.nan)), "a NaN value", ERR_NAN_INF, argument="values")
    assert_error(lambda: compute_edf_expert(_with(VALUES, 3, np.inf), VALUES_PERM),
                 "an infinite value (expert)", ERR_NAN_INF, argument="values")


def test_compute_edf_rejects_empty_values():
    # n_values is read off values
    assert_error(lambda: compute_edf(np.empty(0)), "no values", ERR_EMPTY_INPUT, argument="values")
    assert_error(lambda: compute_edf_expert(np.empty(0), np.empty(0, dtype=np.int32)),
                 "no values (expert)", ERR_EMPTY_INPUT, argument="values")


def test_compute_edf_expert_rejects_a_permutation_entry_out_of_range():
    for entry in (0, 5):
        assert_error(lambda: compute_edf_expert(VALUES, _with(VALUES_PERM, 0, entry).astype(np.int32)),
                     f"values_perm entry {entry} for 4 values", ERR_INVALID_INPUT, argument="values_perm")


# =====================
# calc_quantile, calc_quantile_expert
# =====================

ARRAY = np.array([40.0, 10.0, 30.0, 20.0])
#: the 1-based permutation that sorts ARRAY
ARRAY_PERM = np.array([2, 4, 3, 1], dtype=np.int32)


def test_calc_quantile():
    # rank 2.5 of 10, 20, 30, 40; with n_considered 2 the quantile is over 10 and 20 only
    value = calc_quantile(ARRAY, 0.5)
    assert type(value) is float, f"expected a float, got {type(value).__name__}"
    assert value == 25.0, f"got {value}"
    assert calc_quantile(ARRAY, 0.5, n_considered=2) == 15.0, "n_considered 2"


def test_calc_quantile_expert():
    value = calc_quantile_expert(ARRAY, ARRAY_PERM, 0.5)
    assert type(value) is float, f"expected a float, got {type(value).__name__}"
    assert value == 25.0, f"got {value}"
    assert calc_quantile_expert(ARRAY, ARRAY_PERM, 0.5, n_considered=2) == 15.0, "n_considered 2"


def test_calc_quantile_rejects_a_level_outside_zero_to_one():
    for level in (-0.5, 1.5):
        assert_error(lambda: calc_quantile(ARRAY, level), f"level {level}", ERR_INVALID_INPUT, argument="level")
        assert_error(lambda: calc_quantile_expert(ARRAY, ARRAY_PERM, level), f"level {level} (expert)",
                     ERR_INVALID_INPUT, argument="level")


def test_calc_quantile_rejects_n_considered_outside_zero_to_n():
    for n_considered in (-1, 5):
        assert_error(lambda: calc_quantile(ARRAY, 0.5, n_considered=n_considered),
                     f"n_considered {n_considered} of 4", ERR_INVALID_INPUT, argument="n_considered")
        assert_error(lambda: calc_quantile_expert(ARRAY, ARRAY_PERM, 0.5, n_considered=n_considered),
                     f"n_considered {n_considered} of 4 (expert)", ERR_INVALID_INPUT, argument="n_considered")


def test_calc_quantile_rejects_nan_and_inf():
    assert_error(lambda: calc_quantile(_with(ARRAY, 2, np.nan), 0.5), "a NaN entry", ERR_NAN_INF, argument="array")
    assert_error(lambda: calc_quantile_expert(_with(ARRAY, 0, -np.inf), ARRAY_PERM, 0.5),
                 "an infinite entry (expert)", ERR_NAN_INF, argument="array")


def test_calc_quantile_rejects_an_empty_array():
    # n_array is read off array
    assert_error(lambda: calc_quantile(np.empty(0), 0.5), "no entries", ERR_EMPTY_INPUT, argument="array")
    assert_error(lambda: calc_quantile_expert(np.empty(0), np.empty(0, dtype=np.int32), 0.5),
                 "no entries (expert)", ERR_EMPTY_INPUT, argument="array")


def test_calc_quantile_expert_rejects_a_permutation_entry_out_of_range():
    for entry in (0, 5):
        assert_error(lambda: calc_quantile_expert(ARRAY, _with(ARRAY_PERM, 3, entry).astype(np.int32), 0.5),
                     f"array_perm entry {entry} for 4 entries", ERR_INVALID_INPUT, argument="array_perm")


# =====================
# compute_scaled_distance_tail_probability and its expert tier
# =====================

DISTRIBUTION = np.array([4.0, 1.0, 3.0, 2.0])
#: the 1-based permutation that sorts DISTRIBUTION
DISTRIBUTION_PERM = np.array([2, 4, 3, 1], dtype=np.int32)
#: DISTRIBUTION scored against itself with c = 1: (#{D >= d} + 1)/5
TAIL_PROBABILITIES = np.array([2.0 / 5.0, 1.0, 3.0 / 5.0, 4.0 / 5.0])


def test_compute_scaled_distance_tail_probability():
    tail_probability = compute_scaled_distance_tail_probability(DISTRIBUTION, DISTRIBUTION, 1.0)
    _assert_read_only_reals(tail_probability, "tail_probability", (4,))
    assert np.array_equal(tail_probability, TAIL_PROBABILITIES), f"got {tail_probability}"


def test_compute_scaled_distance_tail_probability_expert():
    tail_probability = compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION,
                                                                       DISTRIBUTION_PERM, 1.0)
    _assert_read_only_reals(tail_probability, "tail_probability", (4,))
    assert np.array_equal(tail_probability, TAIL_PROBABILITIES), f"got {tail_probability}"


def test_compute_scaled_distance_tail_probability_rejects_nan_and_inf():
    plain = compute_scaled_distance_tail_probability
    expert = compute_scaled_distance_tail_probability_expert
    assert_error(lambda: plain(_with(DISTRIBUTION, 1, np.nan), DISTRIBUTION, 1.0),
                 "a NaN rdi", ERR_NAN_INF, argument="rdi")
    assert_error(lambda: plain(DISTRIBUTION, _with(DISTRIBUTION, 3, np.inf), 1.0),
                 "an infinite sorted_rdi", ERR_NAN_INF, argument="sorted_rdi")
    assert_error(lambda: plain(DISTRIBUTION, DISTRIBUTION, np.nan), "a NaN c_const", ERR_NAN_INF,
                 argument="c_const")
    assert_error(lambda: expert(DISTRIBUTION, DISTRIBUTION, DISTRIBUTION_PERM, np.inf),
                 "an infinite c_const (expert)", ERR_NAN_INF, argument="c_const")


def test_compute_scaled_distance_tail_probability_rejects_a_negative_c_const():
    assert_error(lambda: compute_scaled_distance_tail_probability(DISTRIBUTION, DISTRIBUTION, -1.0),
                 "c_const -1", ERR_INVALID_INPUT, argument="c_const")
    assert_error(lambda: compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION,
                                                                         DISTRIBUTION_PERM, -1.0),
                 "c_const -1 (expert)", ERR_INVALID_INPUT, argument="c_const")


def test_compute_scaled_distance_tail_probability_rejects_empty_input():
    # n_genes is read off rdi
    assert_error(lambda: compute_scaled_distance_tail_probability(np.empty(0), np.empty(0), 1.0),
                 "no distances", ERR_EMPTY_INPUT, argument="rdi")
    assert_error(lambda: compute_scaled_distance_tail_probability_expert(np.empty(0), np.empty(0),
                                                                         np.empty(0, dtype=np.int32), 1.0),
                 "no distances (expert)", ERR_EMPTY_INPUT, argument="rdi")


def test_compute_scaled_distance_tail_probability_expert_rejects_a_permutation_entry_out_of_range():
    for entry in (0, 5):
        perm = _with(DISTRIBUTION_PERM, 2, entry).astype(np.int32)
        assert_error(lambda: compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION, perm, 1.0),
                     f"sorted_rdi_perm entry {entry} for 4 values", ERR_INVALID_INPUT, argument="sorted_rdi_perm")


if __name__ == '__main__':
    run_all_tests(globals().values())

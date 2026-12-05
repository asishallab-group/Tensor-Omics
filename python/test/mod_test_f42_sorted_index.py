"""
The `f42_sorted_index` suite: `build_sorted_index` and `sorted_index_range_query`, with its expert
tier, can be called from Python, return the documented types and shapes, and raise the documented
errors, naming the argument. Whether the indices are right is the Fortran suite's job
(test/mod_test_f42_sorted_index/), as the coding guide's "Where to Test What" asks; the one result
each entry point is checked for here, all of distinct values, is there to show that the binding
hands the arrays over in order, that indices are 1-based, that the bounds arrive, and that a query
result is cut to its matches.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from tensor_omics import build_sorted_index, sorted_index_range_query, sorted_index_range_query_expert
from test_helpers import run_all_tests, assert_error
from tensor_omics.error_handling import ERR_EMPTY_INPUT, ERR_INVALID_INPUT, ERR_NAN_INF

VALUES = np.array([3.0, 1.0, 4.0, 2.0])
#: the 1-based index that sorts VALUES: 1 is at position 2, 2 at 4, 3 at 1 and 4 at 3
VALUES_PERM = np.array([2, 4, 1, 3], dtype=np.int32)


def _assert_read_only_indices(array, name, shape):
    assert isinstance(array, np.ndarray), f"{name}: expected a numpy array, got {type(array).__name__}"
    assert array.dtype == np.int32, f"{name}: expected int32, got {array.dtype}"
    assert array.shape == shape, f"{name}: expected shape {shape}, got {array.shape}"
    assert not array.flags.writeable, f"{name}: a result is a value, it should be read-only"


def _with(array, index, value):
    """A copy of `array` with element `index` set to `value`."""
    changed = np.array(array)
    changed[index] = value
    return changed


def test_build_sorted_index():
    sorted_indices = build_sorted_index(VALUES)
    _assert_read_only_indices(sorted_indices, "sorted_indices", (4,))
    assert np.array_equal(sorted_indices, VALUES_PERM), f"got {sorted_indices}"


def test_sorted_index_range_query():
    # [1.5, 3.5] holds 2 (position 4) and 3 (position 1), in that order, and only those two
    output_indices = sorted_index_range_query(VALUES, 1.5, 3.5)
    _assert_read_only_indices(output_indices, "output_indices", (2,))
    assert np.array_equal(output_indices, [4, 1]), f"got {output_indices}"


def test_sorted_index_range_query_expert():
    output_indices = sorted_index_range_query_expert(VALUES, VALUES_PERM, 1.5, 3.5)
    _assert_read_only_indices(output_indices, "output_indices (expert)", (2,))
    assert np.array_equal(output_indices, [4, 1]), f"got {output_indices}"


def test_sorted_index_range_query_no_match():
    # nothing lies in [5, 6]: the result is cut to no element at all
    _assert_read_only_indices(sorted_index_range_query(VALUES, 5.0, 6.0), "output_indices", (0,))
    _assert_read_only_indices(sorted_index_range_query_expert(VALUES, VALUES_PERM, 5.0, 6.0),
                              "output_indices (expert)", (0,))


def test_sorted_index_rejects_empty_values():
    # n_values is read off values
    empty = np.empty(0)
    assert_error(lambda: build_sorted_index(empty), "no values (build)", ERR_EMPTY_INPUT, argument="values")
    assert_error(lambda: sorted_index_range_query(empty, 1.0, 2.0), "no values (query)", ERR_EMPTY_INPUT,
                 argument="values")
    assert_error(lambda: sorted_index_range_query_expert(empty, np.empty(0, dtype=np.int32), 1.0, 2.0),
                 "no values (query, expert)", ERR_EMPTY_INPUT, argument="values")


def test_sorted_index_rejects_nan_and_inf():
    with_nan = _with(VALUES, 3, np.nan)
    assert_error(lambda: build_sorted_index(with_nan), "a NaN value (build)", ERR_NAN_INF, argument="values")
    assert_error(lambda: sorted_index_range_query(with_nan, 1.0, 2.0), "a NaN value (query)", ERR_NAN_INF,
                 argument="values")
    assert_error(lambda: sorted_index_range_query_expert(with_nan, VALUES_PERM, 1.0, 2.0),
                 "a NaN value (query, expert)", ERR_NAN_INF, argument="values")
    assert_error(lambda: sorted_index_range_query(VALUES, -np.inf, 2.0), "an infinite lower_bound", ERR_NAN_INF,
                 argument="lower_bound")
    assert_error(lambda: sorted_index_range_query_expert(VALUES, VALUES_PERM, 1.0, np.nan),
                 "a NaN upper_bound (expert)", ERR_NAN_INF, argument="upper_bound")


def test_sorted_index_range_query_rejects_lower_above_upper():
    assert_error(lambda: sorted_index_range_query(VALUES, 3.0, 2.0), "[3, 2]", ERR_INVALID_INPUT,
                 argument="lower_bound")
    assert_error(lambda: sorted_index_range_query_expert(VALUES, VALUES_PERM, 3.0, 2.0), "[3, 2] (expert)",
                 ERR_INVALID_INPUT, argument="lower_bound")


def test_sorted_index_range_query_expert_rejects_a_permutation_entry_out_of_range():
    for entry in (0, 5):
        assert_error(lambda: sorted_index_range_query_expert(VALUES, _with(VALUES_PERM, 0, entry), 1.0, 2.0),
                     f"values_perm entry {entry} for 4 values", ERR_INVALID_INPUT, argument="values_perm")


def test_sorted_index_range_query_expert_rejects_a_permutation_of_another_length():
    # the binding's own shape check, before the library is called: no code
    assert_error(lambda: sorted_index_range_query_expert(VALUES, VALUES_PERM[:3].copy(), 1.0, 2.0),
                 "values_perm of 3 for 4 values", argument="values_perm")


if __name__ == '__main__':
    run_all_tests(globals().values())

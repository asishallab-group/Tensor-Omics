"""
The `f42_kd_tree` suite: `build_kd_index`, `kd_knn_query`, `kd_range_query_mask`,
`kd_range_query_list` and `kd_range_query_count` can be called from Python, return the documented
types and shapes, and raise the documented errors, naming the argument. Whether the results are
right is the Fortran suite's job (test/mod_test_f42_kd_tree/), as the coding guide's "Where to Test
What" asks; the one result each entry point is checked for here, on three points whose index and
distances are worked out by hand, is there to show that the binding hands the points over in
order, that indices are 1-based, that the radius and k arrive, and that the list is cut to the
points found.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from tensor_omics import (build_kd_index, kd_knn_query, kd_range_query_mask, kd_range_query_list,
                          kd_range_query_count)
from test_helpers import run_all_tests, assert_error
from tensor_omics.error_handling import ERR_EMPTY_INPUT, ERR_INVALID_INPUT, ERR_NAN_INF

#: three 2-D points, one per column: P1 (3, 4), P2 (1, 0), P3 (-6, -8); from the origin they are at
#: 5, 1 and 10
POINTS = np.array([[3.0, 1.0, -6.0],
                   [4.0, 0.0, -8.0]], order="F")
ORDER = np.array([1, 2], dtype=np.int32)
#: the tree splits on x at its middle entry: x is -6 (P3), 1 (P2), 3 (P1), so the index is [3, 2, 1]
KD_INDICES = np.array([3, 2, 1], dtype=np.int32)
ORIGIN = np.array([0.0, 0.0])


def _assert_read_only(array, name, dtype, shape):
    assert isinstance(array, np.ndarray), f"{name}: expected a numpy array, got {type(array).__name__}"
    assert array.dtype == dtype, f"{name}: expected {dtype}, got {array.dtype}"
    assert array.shape == shape, f"{name}: expected shape {shape}, got {array.shape}"
    assert not array.flags.writeable, f"{name}: a result is a value, it should be read-only"


def _with(array, index, value):
    """A copy of `array` with element `index` set to `value`."""
    changed = np.array(array, order="F")
    changed[index] = value
    return changed


def test_build_kd_index():
    kd_indices = build_kd_index(POINTS, ORDER)
    _assert_read_only(kd_indices, "kd_indices", np.int32, (3,))
    assert np.array_equal(kd_indices, KD_INDICES), f"got {kd_indices}"


def test_kd_knn_query():
    # the two nearest to the origin are P2 at 1 and P1 at 5, in no documented order
    result = kd_knn_query(POINTS, KD_INDICES, ORDER, ORIGIN, 2)
    assert set(result) == {"neighbors", "distances"}, f"got the keys {sorted(result)}"
    _assert_read_only(result["neighbors"], "neighbors", np.int32, (2,))
    _assert_read_only(result["distances"], "distances", np.float64, (2,))
    pairs = sorted(zip(result["neighbors"].tolist(), result["distances"].tolist()))
    assert pairs == [(1, 5.0), (2, 1.0)], f"got {pairs}"


def test_kd_range_query_mask():
    # radius 5: P1 on the boundary and P2 inside, P3 at 10 outside
    in_radius_mask = kd_range_query_mask(POINTS, KD_INDICES, ORDER, ORIGIN, 5.0)
    _assert_read_only(in_radius_mask, "in_radius_mask", np.bool_, (3,))
    assert in_radius_mask.tolist() == [True, True, False], f"got {in_radius_mask}"


def test_kd_range_query_list():
    # only the points found, P1 and P2, in no documented order
    neighbors = kd_range_query_list(POINTS, KD_INDICES, ORDER, ORIGIN, 5.0)
    _assert_read_only(neighbors, "neighbors", np.int32, (2,))
    assert sorted(neighbors.tolist()) == [1, 2], f"got {neighbors}"


def test_kd_range_query_list_no_match():
    # nothing within 0.5 of (100, 100): the result is cut to no element at all
    far = np.array([100.0, 100.0])
    _assert_read_only(kd_range_query_list(POINTS, KD_INDICES, ORDER, far, 0.5), "neighbors", np.int32, (0,))


def test_kd_range_query_count():
    count = kd_range_query_count(POINTS, KD_INDICES, ORDER, ORIGIN, 5.0)
    assert type(count) is int, f"expected an int, got {type(count).__name__}"
    assert count == 2, f"got {count}"


def _queries(points=POINTS, kd_indices=KD_INDICES, order=ORDER, query=ORIGIN, radius=1.0, k=1):
    """Each of the four queries, as (name, call)."""
    return [
        ("knn", lambda: kd_knn_query(points, kd_indices, order, query, k)),
        ("mask", lambda: kd_range_query_mask(points, kd_indices, order, query, radius)),
        ("list", lambda: kd_range_query_list(points, kd_indices, order, query, radius)),
        ("count", lambda: kd_range_query_count(points, kd_indices, order, query, radius)),
    ]


def test_kd_tree_rejects_empty_points():
    # n_points is read off points
    empty = np.empty((2, 0), order="F")
    assert_error(lambda: build_kd_index(empty, ORDER), "no points (build)", ERR_EMPTY_INPUT, argument="points")
    for name, call in _queries(points=empty, kd_indices=np.empty(0, dtype=np.int32)):
        assert_error(call, f"no points ({name})", ERR_EMPTY_INPUT, argument="points")


def test_kd_tree_rejects_nan_in_points():
    with_nan = _with(POINTS, (1, 2), np.nan)
    assert_error(lambda: build_kd_index(with_nan, ORDER), "a NaN coordinate (build)", ERR_NAN_INF,
                 argument="points")
    for name, call in _queries(points=with_nan):
        assert_error(call, f"a NaN coordinate ({name})", ERR_NAN_INF, argument="points")


def test_kd_tree_rejects_a_dimension_order_entry_out_of_range():
    for entry in (0, 3):
        order = _with(ORDER, 0, entry)
        assert_error(lambda: build_kd_index(POINTS, order), f"dimension_order entry {entry} (build)",
                     ERR_INVALID_INPUT, argument="dimension_order")
        for name, call in _queries(order=order):
            assert_error(call, f"dimension_order entry {entry} ({name})", ERR_INVALID_INPUT,
                         argument="dimension_order")


def test_kd_tree_rejects_a_kd_indices_entry_out_of_range():
    for entry in (0, 4):
        kd_indices = _with(KD_INDICES, 2, entry)
        for name, call in _queries(kd_indices=kd_indices):
            assert_error(call, f"kd_indices entry {entry} ({name})", ERR_INVALID_INPUT, argument="kd_indices")


def test_kd_tree_rejects_nan_in_the_query_point():
    query = np.array([0.0, np.nan])
    for name, call in _queries(query=query):
        assert_error(call, f"a NaN query_point ({name})", ERR_NAN_INF, argument="query_point")


def test_kd_knn_query_rejects_k_out_of_range():
    for k in (0, 4):
        assert_error(lambda: kd_knn_query(POINTS, KD_INDICES, ORDER, ORIGIN, k), f"k {k} of 3 points",
                     ERR_INVALID_INPUT, argument="k_neighbors")


def test_kd_range_queries_reject_a_bad_radius():
    for radius, code, what in ((-1.0, ERR_INVALID_INPUT, "-1"), (np.nan, ERR_NAN_INF, "NaN")):
        for name, call in _queries(radius=radius)[1:]:
            assert_error(call, f"radius {what} ({name})", code, argument="radius")


def test_kd_tree_rejects_a_dimension_order_of_another_length():
    # the binding's own shape check, before the library is called: no code
    short = ORDER[:1].copy()
    assert_error(lambda: build_kd_index(POINTS, short), "dimension_order of 1 for 2 dimensions (build)",
                 argument="dimension_order")
    for name, call in _queries(order=short):
        assert_error(call, f"dimension_order of 1 for 2 dimensions ({name})", argument="dimension_order")


if __name__ == '__main__':
    run_all_tests(globals().values())

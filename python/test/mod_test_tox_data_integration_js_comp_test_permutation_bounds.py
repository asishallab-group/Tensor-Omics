"""
Python binding tests for the size bounds of the Permutation-Test (`calc_js_comp_test_permutation_bounds`, `calc_adaptive_js_comp_test_permutation_bounds`) (module `tox_data_integration_js_comp_test_permutation_bounds`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_data_integration_js_comp_test_permutation_common.F90`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    calc_js_comp_test_permutation_bounds, calc_adaptive_js_comp_test_permutation_bounds,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT,
)


def test_calc_js_comp_test_permutation_bounds():
    # Types first; then the exact values for the default and an optioned grid, so dropped grid options fail.
    result = calc_js_comp_test_permutation_bounds(300, 10, 30)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    for key in ("max_n_points_candidate", "max_n_neighbors_candidate", "n_bootstrapping_top_k_jsds"):
        assert isinstance(result[key], (int, np.integer)), f"{key}: wrong type {type(result[key])}"
        assert result[key] >= 1, f"{key}: expected at least 1"
    # Exact values, by hand (G = 300, n_points = 10, n_neighbors = 30):
    # defaults: ceiling(4*sqrt(300)) = ceiling(69.28) = 70, clamped up to the floor 200; n_points_low = 200;
    #   points max(10, 200) = 200, neighbors max(30, min(300, floor(300/(0.25*200)) = 6)) = 30.
    # grid_points_factor = 20, grid_min_points = 300: ceiling(20*sqrt(300)) = ceiling(346.41) = 347,
    #   n_points_low = max(300, ceiling(0.2*347) = 70) = 300; points max(10, 347) = 347,
    #   neighbors max(30, floor(300/(0.25*300)) = 4) = 30. The heap size does not depend on the grid.
    assert result["max_n_points_candidate"] == 200, f"defaults: expected 200 points, got {result['max_n_points_candidate']}"
    assert result["max_n_neighbors_candidate"] == 30, \
        f"defaults: expected 30 neighbors, got {result['max_n_neighbors_candidate']}"
    optioned = calc_js_comp_test_permutation_bounds(300, 10, 30, grid_points_factor=20.0, grid_min_points=300)
    assert optioned["max_n_points_candidate"] == 347, \
        f"grid options: expected 347 points, got {optioned['max_n_points_candidate']}"
    assert optioned["max_n_neighbors_candidate"] == 30, \
        f"grid options: expected 30 neighbors, got {optioned['max_n_neighbors_candidate']}"
    assert optioned["n_bootstrapping_top_k_jsds"] == result["n_bootstrapping_top_k_jsds"], \
        "grid options: the heap size does not depend on the grid"
    assert_error(lambda: calc_js_comp_test_permutation_bounds(300, 10, 30, grid_min_points=0),
                 "expected ERR_INVALID_INPUT for grid_min_points = 0", ERR_INVALID_INPUT)
    assert_error(lambda: calc_js_comp_test_permutation_bounds(300, 10, 301),
                 "expected ERR_INVALID_INPUT for n_neighbors above the gene count", ERR_INVALID_INPUT)


def test_calc_adaptive_js_comp_test_permutation_bounds():
    result = calc_adaptive_js_comp_test_permutation_bounds(300, 3, 30)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    for key in ("max_n_points_candidate", "n_bootstrapping_top_k_jsds"):
        assert isinstance(result[key], (int, np.integer)), f"{key}: wrong type {type(result[key])}"
        assert result[key] >= 1, f"{key}: expected at least 1"
    assert_error(lambda: calc_adaptive_js_comp_test_permutation_bounds(300, 3, 0),
                 "expected ERR_INVALID_INPUT for k_start = 0", ERR_INVALID_INPUT)


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

"""
Python binding tests for the adaptive parameter search and its bounds (module `tox_data_integration_js_comp_test_adaptive_search`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_tox_data_integration_js_comp_test_adaptive_search/`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    calc_adaptive_js_comp_test_bounds, run_js_comp_test_adaptive_parameter_search,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT, ERR_OK, STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED,
    STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY, STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED,
    STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED, STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED,
)

# Every `bin_count_mode` string of run_js_comp_test, run_js_comp_test_adaptive and both
# parameter searches.
BIN_COUNT_MODES = ("bin_count_occupancy", "bin_count_stone_equal", "bin_count_stone_size_weighted",
                   "bin_count_stone_pooled")


def test_calc_adaptive_js_comp_test_bounds():
    # Call-ability, return type and non-error only (numerics: test_adaptive_bounds_* in Fortran).
    max_n_points_candidate = calc_adaptive_js_comp_test_bounds(2000, 2)
    assert isinstance(max_n_points_candidate, int), f"expected an int, got {type(max_n_points_candidate)}"
    assert 1 <= max_n_points_candidate <= 2000 * 2, \
        f"capacity must lie in [1, G*S], got {max_n_points_candidate}"

    assert_error(lambda: calc_adaptive_js_comp_test_bounds(0, 2),
                 "expected ERR_INVALID_INPUT for max_n_genes_all_studies=0", ERR_INVALID_INPUT)
    assert_error(lambda: calc_adaptive_js_comp_test_bounds(2000, 0),
                 "expected ERR_INVALID_INPUT for n_studies=0", ERR_INVALID_INPUT)
    # 50000 * 50000 = 2.5e9 does not fit a 32-bit integer (the pool size is a 32-bit extent downstream).
    assert_error(lambda: calc_adaptive_js_comp_test_bounds(50000, 50000),
                 "expected ERR_INVALID_INPUT for a pool size beyond int32", ERR_INVALID_INPUT)


def test_run_js_comp_test_adaptive_parameter_search():
    # Call-ability, return types/shapes and non-error only -- plateau selection, fallbacks,
    # candidate statuses and the construct + run round trip are the Fortran suite's job
    # (test_adaptive_search_*). Two interleaved studies of 500 genes, 3 replicates, so the adaptive
    # sequence has several candidates; gates relaxed so candidates get evaluated.
    rng = np.random.default_rng(2171)
    n_genes, n_studies = 500, 2
    gene_means = np.array([[g + 0.5 * s for s in range(n_studies)] for g in range(1, n_genes + 1)], dtype=np.float64)
    residuals = rng.normal(0.0, 1.0, size=(3, n_genes, n_studies))
    capacity = calc_adaptive_js_comp_test_bounds(n_genes, n_studies)

    result = run_js_comp_test_adaptive_parameter_search(gene_means, residuals, n_bootstraps=10, join_method='join_min',
                                                        max_n_points_candidate=capacity, min_residuals_per_bin=0,
                                                        min_neighbor_overlap=0.0, plateau_mode='plateau_both',
                                                        tau=0.1, mad_distance_factor=1.0, max_pooled_residuals=0,
                                                        min_study_neighbors=1, random_seed=1, delta_abs_tolerance=0.001,
                                                        divergence_mode='divergence_symmetric')
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    for key in ("k_start", "k_step", "k_max", "n_points"):
        assert isinstance(result[key], (int, np.integer)), f"{key}: expected an int, got {type(result[key])}"
    assert 1 <= result["n_points"] <= capacity
    assert result["k_start"] <= result["k_max"]
    assert isinstance(result["plateau_established"], (bool, np.bool_))
    assert result["n_bins_per_point"].shape == (capacity,)
    assert result["shared_residual_range_low"].shape == (capacity,)
    assert result["best_candidate_confidence_interval"].shape == (2, n_studies)

    # Two independent DM_RESULT_SIZE_IS counters: the traces are trimmed to the admissible
    # candidates, the candidate log to the candidates tried; both counters are dropped.
    assert "n_admissible_evaluated" not in result and "n_candidates_tried" not in result
    n_admissible = result["trace_k_start"].shape[-1]
    n_tried = result["candidate_status"].shape[-1]
    assert 1 <= n_admissible <= n_tried <= 16, f"expected 1 <= {n_admissible} <= {n_tried} <= 16"
    for key in ("trace_k_step", "trace_k_max", "trace_n_points", "trace_delta_median", "trace_delta_max"):
        assert result[key].shape == (n_admissible,), f"{key}: wrong shape {result[key].shape}"
    for key in ("trace_global_js_divergence", "trace_ci_lower", "trace_ci_upper", "trace_ci_width",
                "trace_ci_width_relative", "trace_ci_overlap", "trace_delta"):
        assert result[key].shape == (n_studies, n_admissible), f"{key}: wrong shape {result[key].shape}"
    assert result["trace_ci_overlap"].dtype == np.float64
    # The first admissible candidate has no previous best to overlap with: the -1.0 sentinel.
    np.testing.assert_array_almost_equal(result["trace_ci_overlap"][:, 0], -1.0, decimal=12)
    for key in ("trace_selected_n_bins", "trace_occupancy_failed", "trace_n_pooled_residuals",
                "trace_shared_residual_range_low", "trace_shared_residual_range_high"):
        assert result[key].shape == (capacity, n_admissible), f"{key}: wrong shape {result[key].shape}"
    for key in ("candidate_k_start", "candidate_n_points"):
        assert result[key].shape == (n_tried,), f"{key}: wrong shape {result[key].shape}"
    assert result["candidate_status"].dtype == np.int32
    assert np.all(np.isin(result["candidate_status"], (
        ERR_OK, STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED, STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY,
        STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED, STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED,
        STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED))), f"unexpected status codes {result['candidate_status']}"

    assert_error(lambda: run_js_comp_test_adaptive_parameter_search(gene_means, residuals, n_bootstraps=10,
                                                                    join_method='join_min', max_n_points_candidate=0),
                 "expected ERR_INVALID_INPUT for max_n_points_candidate=0", ERR_INVALID_INPUT)

    # bin_count_mode: every mode string is accepted (type/shape only), an unknown one rejected.
    for mode in BIN_COUNT_MODES:
        result_mode = run_js_comp_test_adaptive_parameter_search(gene_means, residuals, n_bootstraps=10,
                                                                 join_method='join_min',
                                                                 max_n_points_candidate=capacity,
                                                                 min_residuals_per_bin=0, min_neighbor_overlap=0.0,
                                                                 random_seed=1, bin_count_mode=mode)
        assert isinstance(result_mode["n_points"], (int, np.integer)), f"{mode}: n_points type"
        assert result_mode["n_bins_per_point"].shape == (capacity,), f"{mode}: n_bins_per_point shape"
        n_admissible_mode = result_mode["trace_k_start"].shape[-1]
        assert result_mode["trace_selected_n_bins"].shape == (capacity, n_admissible_mode), \
            f"{mode}: trace_selected_n_bins shape"
        assert result_mode["trace_occupancy_failed"].dtype == np.bool_, f"{mode}: trace_occupancy_failed dtype"
    assert_error(lambda: run_js_comp_test_adaptive_parameter_search(gene_means, residuals, n_bootstraps=10,
                                                                    join_method='join_min',
                                                                    max_n_points_candidate=capacity,
                                                                    bin_count_mode="nonsense"),
                 "expected an unknown bin_count_mode string to be rejected before Fortran")
    assert_error(lambda: run_js_comp_test_adaptive_parameter_search(gene_means, residuals, n_bootstraps=10,
                                                                    join_method='join_min',
                                                                    max_n_points_candidate=capacity,
                                                                    divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

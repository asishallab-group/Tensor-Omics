"""
Python binding tests for the fixed-k parameter search and its bounds (module `tox_data_integration_js_comp_test_fixed_k_search`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_tox_data_integration_js_comp_test_fixed_k_search/`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    ToxError, calc_js_comp_test_candidate_bounds, run_js_comp_test_parameter_search,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT,
)

# Every `bin_count_mode` string of run_js_comp_test, run_js_comp_test_adaptive and both
# parameter searches.
BIN_COUNT_MODES = ("bin_count_occupancy", "bin_count_stone_equal", "bin_count_stone_size_weighted",
                   "bin_count_stone_pooled")


def test_calc_js_comp_test_candidate_bounds():
    # The bounds of the grid of the Fortran candidate-grid tests (8742 genes): the first
    # n_points 374, and floor(8742/(0.25*200)) = 174 neighbors at the floor; with
    # grid_min_points=300 the neighbor bound is floor(8742/(0.25*300)) = 116, and with
    # grid_points_factor=8 the first n_points is ceil(8*sqrt(8742)) = 748.
    bounds = calc_js_comp_test_candidate_bounds(8742)
    assert bounds["max_n_points_candidate"] == 374, \
        f"expected max_n_points_candidate=374, got {bounds['max_n_points_candidate']}"
    assert bounds["max_n_neighbors_candidate"] == 174, \
        f"expected max_n_neighbors_candidate=174, got {bounds['max_n_neighbors_candidate']}"

    floor_300 = calc_js_comp_test_candidate_bounds(8742, grid_min_points=300)
    assert (floor_300["max_n_points_candidate"], floor_300["max_n_neighbors_candidate"]) == (374, 116), \
        f"grid_min_points=300: got {floor_300}"
    factor_8 = calc_js_comp_test_candidate_bounds(8742, grid_points_factor=8.0)
    assert factor_8["max_n_points_candidate"] == 748, f"grid_points_factor=8: got {factor_8}"

    assert_error(lambda: calc_js_comp_test_candidate_bounds(0),
                 "expected ERR_INVALID_INPUT for max_n_genes_all_studies=0", ERR_INVALID_INPUT)


def test_run_js_comp_test_parameter_search():
    max_n_genes_all_studies = 2000
    max_n_reps_all_studies = 3
    n_studies = 2

    gene_means = np.empty((max_n_genes_all_studies, n_studies), dtype=np.float64, order='F')
    residuals = np.empty((max_n_reps_all_studies, max_n_genes_all_studies, n_studies), dtype=np.float64, order='F')
    for i_study in range(n_studies):
        gene_means[:, i_study] = np.arange(1, max_n_genes_all_studies + 1, dtype=np.float64)
        residuals[:, :, i_study] = np.array([-0.5, 0.0, 0.5]).reshape(3, 1)

    # ============================================================
    # Test 1 -- no candidate ever plateaus (min_residuals_per_bin impossibly high), so the
    # search falls back to the FIRST (finest-resolution) candidate and resets
    # best_candidate_pair_confidence_interval to -1.0 throughout
    # (test_param_search_no_plateau_falls_back_to_finest). With max_n_genes_all_studies=2000 the
    # default grid is the single candidate (200, 40): ceil(4*sqrt(2000)) = 179 is clamped up to the
    # floor 200, and floor(2000/(0.25*200)) = 40.
    # ============================================================
    bounds = calc_js_comp_test_candidate_bounds(max_n_genes_all_studies)
    result = run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=10,
                                                join_method='join_min',
                                                max_n_points_candidate=bounds["max_n_points_candidate"],
                                                max_n_neighbors_candidate=bounds["max_n_neighbors_candidate"],
                                                min_residuals_per_bin=1000000,
                                                random_seed=1)

    assert result["n_points"] == 200, f"expected n_points=200, got {result['n_points']}"
    assert result["n_neighbors"] == 40, f"expected n_neighbors=40, got {result['n_neighbors']}"
    assert result["plateau_established"] == False, "no candidate ever plateaus here"
    np.testing.assert_array_almost_equal(result["best_candidate_pair_confidence_interval"][:, 0], [-1.0, -1.0],
                                          decimal=12)
    np.testing.assert_array_almost_equal(result["best_candidate_pair_confidence_interval"][:, 1], [-1.0, -1.0],
                                          decimal=12)

    # ============================================================
    # Test 2 -- the GAMMA-decay grid collapses to exactly ONE candidate at
    # max_n_genes_all_studies=100 ((n_points, n_neighbors)=(200, 2): the floor 200 and
    # floor(100/(0.25*200)) = 2); with both admissibility
    # gates relaxed to their most permissive settings the sole candidate is returned regardless
    # of plateau, and the bootstrap actually runs, giving a real (not -1.0) confidence interval
    # (test_param_search_single_candidate_bypasses_plateau).
    # ============================================================
    max_n_genes_2 = 100
    gene_means_2 = np.empty((max_n_genes_2, n_studies), dtype=np.float64, order='F')
    residuals_2 = np.empty((max_n_reps_all_studies, max_n_genes_2, n_studies), dtype=np.float64, order='F')
    for i_study in range(n_studies):
        gene_means_2[:, i_study] = np.arange(1, max_n_genes_2 + 1, dtype=np.float64)
        residuals_2[:, :, i_study] = np.array([-0.5, 0.0, 0.5]).reshape(3, 1)

    bounds_2 = calc_js_comp_test_candidate_bounds(max_n_genes_2)
    result2 = run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                 n_bootstraps=5, join_method='join_min',
                                                 max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                 max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                 min_residuals_per_bin=0, min_neighbor_overlap=0.0,
                                                 random_seed=1)

    assert result2["n_points"] == 200, f"expected n_points=200, got {result2['n_points']}"
    assert result2["n_neighbors"] == 2, f"expected n_neighbors=2, got {result2['n_neighbors']}"
    assert result2["plateau_established"] == True, "the single-candidate bypass counts as established"
    ci = result2["best_candidate_pair_confidence_interval"]
    assert ci[0, 0] >= 0.0 and ci[1, 0] <= 1.0, \
        "relaxed gates should let bootstrap actually run, giving a real (not -1.0) CI"

    # ============================================================
    # Test 3 -- callability/shape coverage only (numerical correctness of the effect-size
    # criterion itself is Fortran-only, per this project's testing convention) for the new
    # Issue #178 diagnostics: plateau_mode as a mode string, the new threshold optionals, and the
    # trace_* outputs' presence, dtype and shape. Reuses Test 2's single-candidate setup so the
    # search actually reaches and bootstraps a candidate.
    # ============================================================
    result3 = run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                 n_bootstraps=5, join_method='join_min',
                                                 max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                 max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                 min_residuals_per_bin=0, min_neighbor_overlap=0.0,
                                                 plateau_mode='plateau_effect_size', delta_median_threshold=0.05,
                                                 delta_max_threshold=0.10, delta_epsilon=1e-10,
                                                 delta_min_consecutive_transitions=2, random_seed=1)

    # n_admissible_evaluated is DM_RESULT_SIZE_IS's own count argument, dropped from the Python
    # return since every trace_* array already comes back trimmed to exactly that length.
    for key in ("trace_n_points", "trace_n_neighbors", "trace_global_js_divergence", "trace_ci_lower",
                "trace_ci_upper", "trace_ci_width", "trace_ci_width_relative", "trace_delta",
                "trace_delta_median", "trace_delta_max", "plateau_established", "trace_ci_overlap"):
        assert key in result3, f"missing expected output key '{key}'"
    assert isinstance(result3["plateau_established"], (bool, np.bool_)), \
        f"expected plateau_established to be a bool, got {type(result3['plateau_established'])}"
    n_admissible = result3["trace_n_points"].shape[-1]
    assert n_admissible >= 1, f"expected at least one admissible candidate, got {n_admissible}"
    assert result3["trace_global_js_divergence"].shape[-1] == n_admissible
    assert result3["trace_ci_width"].shape[-1] == n_admissible
    assert result3["trace_ci_width_relative"].shape == result3["trace_ci_width"].shape
    assert result3["trace_ci_overlap"].shape == result3["trace_ci_width"].shape
    assert result3["trace_ci_overlap"].dtype == np.float64
    assert result3["trace_ci_width"].dtype == np.float64
    assert result3["trace_delta"].dtype == np.float64
    # The first (and here, only) admissible candidate has no predecessor to diff against.
    np.testing.assert_array_almost_equal(result3["trace_delta"][:, 0], [-1.0, -1.0], decimal=12)
    # Likewise no previous best to overlap with: the same -1.0 sentinel.
    np.testing.assert_array_almost_equal(result3["trace_ci_overlap"][:, 0], [-1.0, -1.0], decimal=12)

    # ============================================================
    # Test 4 -- callability/shape coverage for the Issue #187 per-point outputs added by this
    # signature change: n_bins_per_point (replacing the old scalar n_bins) and the 8 new
    # trace_* diagnostics from determine_bin_count_occupancy. Numerical correctness of the
    # occupancy search itself is Fortran-only (mod_test_data_integration_js_comp_test.F90's
    # test_param_search_occupancy_failure_rejects_candidate/
    # test_param_search_different_neighborhoods_different_m_j/
    # test_param_search_final_n_bins_matches_selected_trace_column).
    # ============================================================
    for key in ("n_bins_per_point", "shared_residual_range_low", "shared_residual_range_high",
                "trace_selected_n_bins", "trace_occupancy_failed",
                "trace_n_pooled_residuals", "trace_min_bin_occupancy", "trace_mean_bin_occupancy",
                "trace_max_bin_occupancy", "trace_sturges_bins", "trace_fd_bins",
                "trace_shared_residual_range_low", "trace_shared_residual_range_high"):
        assert key in result2, f"missing expected output key '{key}'"
    assert result2["n_bins_per_point"].dtype == np.int32
    assert result2["n_bins_per_point"].shape == (bounds_2["max_n_points_candidate"],)
    assert result2["shared_residual_range_low"].dtype == np.float64
    assert result2["shared_residual_range_low"].shape == (bounds_2["max_n_points_candidate"],)
    assert result2["shared_residual_range_high"].shape == result2["shared_residual_range_low"].shape
    assert result2["trace_selected_n_bins"].dtype == np.int32
    assert result2["trace_selected_n_bins"].shape[0] == bounds_2["max_n_points_candidate"]
    assert result2["trace_occupancy_failed"].dtype == np.bool_
    assert result2["trace_occupancy_failed"].shape == result2["trace_selected_n_bins"].shape
    assert result2["trace_mean_bin_occupancy"].dtype == np.float64
    for key in ("trace_n_pooled_residuals", "trace_min_bin_occupancy", "trace_max_bin_occupancy",
                "trace_sturges_bins", "trace_fd_bins"):
        assert result2[key].shape == result2["trace_selected_n_bins"].shape, \
            f"{key} shape mismatch: {result2[key].shape}"
    assert result2["trace_shared_residual_range_low"].dtype == np.float64
    assert result2["trace_shared_residual_range_low"].shape == result2["trace_selected_n_bins"].shape
    assert result2["trace_shared_residual_range_high"].shape == result2["trace_selected_n_bins"].shape
    # The n_points leading entries of n_bins_per_point must match the sole admissible candidate's
    # own trace_selected_n_bins column (test_param_search_final_n_bins_matches_selected_trace_column
    # is the Fortran suite's rigorous version of this same wiring check).
    n_points_2 = result2["n_points"]
    np.testing.assert_array_equal(result2["n_bins_per_point"][:n_points_2],
                                   result2["trace_selected_n_bins"][:n_points_2, 0])

    # ============================================================
    # Test 5 -- bin_count_mode: every mode string is accepted (type/shape only; the Stone bin
    # counts themselves are the Fortran suite's job, test_param_search_stone_matches_standalone),
    # an unknown one rejected. Reuses Test 2's single-candidate setup.
    # ============================================================
    for mode in BIN_COUNT_MODES:
        result_mode = run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                        n_bootstraps=5, join_method='join_min',
                                                        max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                        max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                        min_residuals_per_bin=0, min_neighbor_overlap=0.0,
                                                        random_seed=1, bin_count_mode=mode)
        n_points_mode = result_mode["n_points"]
        assert result_mode["n_bins_per_point"].dtype == np.int32, f"{mode}: n_bins_per_point dtype"
        assert result_mode["n_bins_per_point"].shape == (bounds_2["max_n_points_candidate"],), \
            f"{mode}: n_bins_per_point shape"
        assert np.all((result_mode["n_bins_per_point"][:n_points_mode] >= 3) &
                      (result_mode["n_bins_per_point"][:n_points_mode] <= 120)), \
            f"{mode}: bin counts within the default [m_min, m_max]"
        assert result_mode["trace_occupancy_failed"].dtype == np.bool_, f"{mode}: trace_occupancy_failed dtype"
        assert result_mode["trace_selected_n_bins"].shape[-1] >= 1, f"{mode}: at least one traced candidate"
        assert result_mode["trace_occupancy_failed"].shape == result_mode["trace_selected_n_bins"].shape, \
            f"{mode}: trace shapes"
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                           n_bootstraps=5, join_method='join_min',
                                                           max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                           max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                           bin_count_mode="nonsense"),
                 "expected an unknown bin_count_mode string to be rejected before Fortran")

    # ============================================================
    # Test 6 -- neighborhood_size_mode: every mode string is accepted (type/shape only; the
    # Fortran suite's test_param_search_neighborhood_size_mode checks the grid it walks).
    # ============================================================
    for mode in ("neighborhood_size_large", "neighborhood_size_small"):
        result_size = run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=10, join_method='join_min',
                                                        max_n_points_candidate=bounds["max_n_points_candidate"],
                                                        max_n_neighbors_candidate=bounds["max_n_neighbors_candidate"],
                                                        min_residuals_per_bin=1000000, random_seed=1,
                                                        neighborhood_size_mode=mode)
        assert int(result_size["n_points"]) >= 1, f"{mode}: n_points"
        assert int(result_size["n_neighbors"]) >= 1, f"{mode}: n_neighbors"
        assert result_size["n_bins_per_point"].shape == (bounds["max_n_points_candidate"],), f"{mode}: shape"
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=10, join_method='join_min',
                                                           max_n_points_candidate=bounds["max_n_points_candidate"],
                                                           max_n_neighbors_candidate=bounds["max_n_neighbors_candidate"],
                                                           neighborhood_size_mode="nonsense"),
                 "expected an unknown neighborhood_size_mode string to be rejected before Fortran")

    # ============================================================
    # Test 7 -- delta_abs_tolerance is accepted (call + shape; test_param_search_delta_abs_tolerance
    # is the Fortran check), a negative one rejected. Reuses Test 2's single-candidate setup.
    # ============================================================
    result_tol = run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps=5, join_method='join_min',
                                                   max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                   max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                   min_residuals_per_bin=0, min_neighbor_overlap=0.0, random_seed=1,
                                                   delta_abs_tolerance=0.001)
    assert int(result_tol["n_points"]) >= 1 and int(result_tol["n_neighbors"]) >= 1, "tolerance: a candidate"
    assert result_tol["trace_delta"].shape == (2, 1), f"tolerance: trace_delta shape {result_tol['trace_delta'].shape}"
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps=5,
                                                           join_method='join_min',
                                                           max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                           max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                           delta_abs_tolerance=-0.1),
                 "expected a negative delta_abs_tolerance to be rejected", ERR_INVALID_INPUT)

    # ============================================================
    # Test 8 -- divergence_mode: both mode strings are accepted (call + shape; the values are the
    # Fortran suite's job), an unknown one rejected before Fortran. Reuses Test 2's setup.
    # ============================================================
    for mode in ("divergence_symmetric", "divergence_pairwise_k2"):
        result_div = run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps=5, join_method='join_min',
                                                       max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                       max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                       min_residuals_per_bin=0, min_neighbor_overlap=0.0, random_seed=1,
                                                       divergence_mode=mode)
        ci_div = result_div["best_candidate_pair_confidence_interval"]
        assert ci_div.dtype == np.float64 and ci_div.shape == (2, 2), f"{mode}: CI shape {ci_div.shape}"
        assert result_div["trace_global_js_divergence"].shape == (2, 1), f"{mode}: trace shape"
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps=5,
                                                           join_method='join_min',
                                                           max_n_points_candidate=bounds_2["max_n_points_candidate"],
                                                           max_n_neighbors_candidate=bounds_2["max_n_neighbors_candidate"],
                                                           divergence_mode='no_such_mode'),
                 "expected an unknown divergence_mode to be rejected before Fortran")

    # ============================================================
    # Test 9 -- grid_points_factor and grid_min_points: with factor 6.7 and floor 240 the
    # 2000-gene grid is (300, 26), (240, 33) (ceil(6.7*sqrt(2000)) = 300, 0.8*300 = 240 = the
    # floor); no candidate is admissible here, so the search returns the first one. Capacities
    # sized for the default grid (200, 40) are too small for it and are rejected with invalid
    # input naming no argument (the search checks them against the options).
    # ============================================================
    bounds_grid = calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, grid_points_factor=6.7,
                                                     grid_min_points=240)
    assert (bounds_grid["max_n_points_candidate"], bounds_grid["max_n_neighbors_candidate"]) == (300, 33), \
        f"grid options: bounds {bounds_grid}"
    result_grid = run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=10, join_method='join_min',
                                                    max_n_points_candidate=bounds_grid["max_n_points_candidate"],
                                                    max_n_neighbors_candidate=bounds_grid["max_n_neighbors_candidate"],
                                                    min_residuals_per_bin=1000000, random_seed=1,
                                                    grid_points_factor=6.7, grid_min_points=240)
    assert (result_grid["n_points"], result_grid["n_neighbors"]) == (300, 26), \
        f"grid options: expected the first candidate (300, 26), got {result_grid['n_points']}, {result_grid['n_neighbors']}"
    assert result_grid["n_bins_per_point"].shape == (300,), "grid options: n_bins_per_point shape"

    def undersized_for_options():
        run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=10, join_method='join_min',
                                          max_n_points_candidate=bounds["max_n_points_candidate"],
                                          max_n_neighbors_candidate=bounds["max_n_neighbors_candidate"],
                                          min_residuals_per_bin=1000000, random_seed=1,
                                          grid_points_factor=6.7, grid_min_points=240)

    assert_error(undersized_for_options, "expected ERR_INVALID_INPUT for capacities below the optioned grid",
                 ERR_INVALID_INPUT)
    try:
        undersized_for_options()
    except ToxError as error:
        assert error.argument == "max_n_points_candidate", f"expected the points capacity named, got {error.argument!r}"
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=10,
                                                           join_method='join_min',
                                                           max_n_points_candidate=bounds["max_n_points_candidate"],
                                                           max_n_neighbors_candidate=bounds["max_n_neighbors_candidate"],
                                                           grid_points_factor=-1.0),
                 "expected ERR_INVALID_INPUT for a negative grid_points_factor", ERR_INVALID_INPUT)


def test_run_js_comp_test_parameter_search_rejects_undersized_bounds():
    # A max_n_points_candidate or max_n_neighbors_candidate one below what
    # calc_js_comp_test_candidate_bounds returns for the gene count (199 and 5 for 300 genes: the
    # default grid is the single candidate (200, 6)) is rejected with invalid input, checked by the
    # search against the grid options, instead of being written past
    # (test_param_search_rejects_undersized_max_n_points_candidate and
    # test_param_search_rejects_undersized_max_n_neighbors_candidate).
    n_genes, n_reps, n_studies = 300, 3, 2
    gene_means = np.empty((n_genes, n_studies), dtype=np.float64, order='F')
    residuals = np.empty((n_reps, n_genes, n_studies), dtype=np.float64, order='F')
    for i_study in range(n_studies):
        gene_means[:, i_study] = np.arange(1, n_genes + 1, dtype=np.float64)
        residuals[:, :, i_study] = np.array([-0.5, 0.0, 0.5]).reshape(3, 1)

    bounds = calc_js_comp_test_candidate_bounds(n_genes)
    max_points = bounds["max_n_points_candidate"]
    max_neighbors = bounds["max_n_neighbors_candidate"]
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=5,
                                                           join_method='join_min',
                                                           max_n_points_candidate=max_points - 1,
                                                           max_n_neighbors_candidate=max_neighbors,
                                                           min_neighbor_overlap=0.0, random_seed=1),
                 "expected ERR_INVALID_INPUT for max_n_points_candidate below its bound", ERR_INVALID_INPUT)
    assert_error(lambda: run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps=5,
                                                           join_method='join_min',
                                                           max_n_points_candidate=max_points,
                                                           max_n_neighbors_candidate=max_neighbors - 1,
                                                           min_neighbor_overlap=0.0, random_seed=1),
                 "expected ERR_INVALID_INPUT for max_n_neighbors_candidate below its bound", ERR_INVALID_INPUT)


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

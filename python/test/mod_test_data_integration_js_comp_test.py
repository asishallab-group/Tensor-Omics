"""
Comprehensive Python test suite for the gJCT/fJCT JSD-Comp-Test parameter-search building
blocks in tensoromics (Issue #126).
Uses tensor_omics.py wrapper functions (mirrors Fortran test suite
mod_test_data_integration_js_comp_test.F90 -- fixtures below are translated from that suite's
already hand-computed/verified numbers rather than re-derived).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    ToxError,
    estimate_bin_count,
    estimate_bin_count_expert,
    determine_bin_count_occupancy,
    determine_bin_count_occupancy_expert,
    determine_bin_count_occupancy_exhaustive,
    determine_bin_count_occupancy_exhaustive_expert,
    determine_bin_count_stone,
    determine_bin_count_stone_expert,
    generate_js_comp_test_candidates,
    generate_adaptive_js_comp_test_candidates,
    construct_adaptive_neighborhoods,
    check_neighborhood_overlaps,
    check_mean_pmf_min_counts,
    check_plateau_condition,
    check_effect_size_plateau_condition,
    create_mean_pmf,
    create_mean_pmf_only,
    bootstrap_histogram,
    calc_js_comp_test_candidate_bounds,
    calc_adaptive_js_comp_test_bounds,
    calc_js_comp_test_n_top_k_jsds,
    gather_pooled_neighborhood_residuals,
    run_js_comp_test,
    run_js_comp_test_expert,
    run_js_comp_test_parameter_search,
    run_js_comp_test_adaptive,
    run_js_comp_test_adaptive_parameter_search,
    run_js_comp_test_on_sample_assignment,
    run_js_comp_test_adaptive_on_sample_assignment,
    run_js_comp_test_permutation,
    run_js_comp_test_adaptive_permutation,
    calc_js_comp_test_permutation_bounds,
    calc_adaptive_js_comp_test_permutation_bounds,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT, ERR_NAN_INF, ERR_OK,
    STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED, STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY,
    STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED, STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED,
    STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS,
    STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS,
    STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_RESIDUAL_CAP,
    STAT_ADAPTIVE_STOP_EXHAUSTED, STAT_ADAPTIVE_STOP_ZERO_DISPERSION, STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS,
)

TOL = 1e-12


# Every `bin_count_mode` string of run_js_comp_test, run_js_comp_test_adaptive and both
# parameter searches.
BIN_COUNT_MODES = ("bin_count_occupancy", "bin_count_stone_equal", "bin_count_stone_size_weighted",
                   "bin_count_stone_pooled")


def test_estimate_bin_count():
    # NOTE: estimate_bin_count/estimate_bin_count_expert now return a dict with keys n_bins,
    # sturges_bins and fd_bins (Issue #187 checkpoint 1). Per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1), this suite only checks call-ability, return
    # type/shape, and the n_bins == max(sturges_bins, fd_bins) structural invariant --
    # individual numerical correctness of sturges_bins/fd_bins is the Fortran suite's job
    # (mod_test_data_integration_js_comp_test.F90).

    # ============================================================
    # Test 1 -- basic hand-computed (test_estimate_bin_count_basic_hand_computed):
    # residuals already ascending, no ties needed. Sturges gives 1 + nint(log(1)/LOG_2) = 1.
    # 25th/75th percentiles (rank 3.25 and 7.75) interpolate to -1.75 and 2.75, so the
    # Freedman-Diaconis half-width is (2.75 - (-1.75)) / 1^(1/3) = 4.5; with
    # shared_residual_range=9.0, nint(9.0/4.5) = 2, which beats Sturges.
    # ============================================================
    residuals = np.array([-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0], dtype=np.float64)

    result = estimate_bin_count(residuals, max_n_reps_all_studies=1, n_neighbors=1, shared_residual_range=9.0)
    assert isinstance(result, dict), f"Test 1 failed: expected a dict, got {type(result)}"
    for key in ("n_bins", "sturges_bins", "fd_bins"):
        assert key in result, f"Test 1 failed: missing expected output key '{key}'"
    assert result["n_bins"] == 2, f"Test 1 failed: expected n_bins=2, got {result['n_bins']}"
    assert result["n_bins"] == max(result["sturges_bins"], result["fd_bins"]), \
        "Test 1 failed: n_bins must equal max(sturges_bins, fd_bins)"

    # The expert entry point, given the same sorting permutation, must agree.
    residuals_perm = (np.argsort(residuals, kind="mergesort") + 1).astype(np.int32)
    result_expert = estimate_bin_count_expert(residuals, residuals_perm, max_n_reps_all_studies=1, n_neighbors=1,
                                               shared_residual_range=9.0)
    assert result_expert["n_bins"] == 2, f"Test 1 (expert) failed: expected n_bins=2, got {result_expert['n_bins']}"
    assert result_expert["n_bins"] == max(result_expert["sturges_bins"], result_expert["fd_bins"]), \
        "Test 1 (expert) failed: n_bins must equal max(sturges_bins, fd_bins)"

    # ============================================================
    # Test 2 -- all-NaN pool falls back to a single bin (test_estimate_bin_count_all_nan_gives_one_bin)
    # ============================================================
    residuals_nan = np.full(4, np.nan, dtype=np.float64)
    result_nan = estimate_bin_count(residuals_nan, max_n_reps_all_studies=1, n_neighbors=1, shared_residual_range=9.0)
    assert result_nan["n_bins"] == 1, f"Test 2 failed: expected n_bins=1, got {result_nan['n_bins']}"
    assert result_nan["sturges_bins"] == 1, f"Test 2 failed: expected sturges_bins=1, got {result_nan['sturges_bins']}"
    assert result_nan["fd_bins"] == 1, f"Test 2 failed: expected fd_bins=1, got {result_nan['fd_bins']}"

    # ============================================================
    # Test 3 -- clamped to MAX_N_BINS=256 (test_estimate_bin_count_clamped_to_max_n_bins):
    # same residuals, but shared_residual_range=5000.0 -> raw estimate nint(5000.0/4.5)=1111,
    # far above MAX_N_BINS.
    # ============================================================
    result_clamped = estimate_bin_count(residuals, max_n_reps_all_studies=1, n_neighbors=1,
                                         shared_residual_range=5000.0)
    assert result_clamped["n_bins"] == 256, f"Test 3 failed: expected n_bins=256, got {result_clamped['n_bins']}"
    assert result_clamped["n_bins"] == max(result_clamped["sturges_bins"], result_clamped["fd_bins"]), \
        "Test 3 failed: n_bins must equal max(sturges_bins, fd_bins)"


def test_determine_bin_count_occupancy():
    # Call-ability and return type/shape only, per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1) -- numerical branch coverage of Issue #187's
    # geometric-search-then-refinement algorithm is the Fortran suite's job
    # (mod_test_data_integration_js_comp_test.F90's own 9 enumerated
    # test_determine_bin_count_occupancy_* tests).
    residuals = np.arange(-60, 60, dtype=np.float64)  # 120 values, matches a Fortran fixture

    result = determine_bin_count_occupancy(residuals, max_n_reps_all_studies=1, n_neighbors=1)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    for key in ("selected_n_bins", "occupancy_failed", "shared_residual_range_low", "shared_residual_range_high",
                "n_pooled_residuals", "min_bin_occupancy", "mean_bin_occupancy", "max_bin_occupancy",
                "sturges_bins", "fd_bins"):
        assert key in result, f"missing expected output key '{key}'"
    assert isinstance(result["occupancy_failed"], (bool, np.bool_)), \
        f"expected occupancy_failed to be a bool, got {type(result['occupancy_failed'])}"
    assert result["n_pooled_residuals"] == 120, \
        f"expected n_pooled_residuals=120, got {result['n_pooled_residuals']}"
    # Call-ability/type/shape only, per this project's testing philosophy (Fortran_Coding_Guides.pdf
    # Sec 17.1) -- shared_residual_range_low/high are now this neighborhood's own 5th/95th
    # percentiles (Step 3), and selected_n_bins is Issue #187's own occupancy-search result; the
    # exact numerical values for this fixture are hand-derived and asserted in the Fortran suite's
    # own test_occupancy_finds_valid_below_m_max, not here.
    assert isinstance(result["shared_residual_range_low"], (float, np.floating)), \
        f"expected shared_residual_range_low to be a float, got {type(result['shared_residual_range_low'])}"
    assert isinstance(result["shared_residual_range_high"], (float, np.floating)), \
        f"expected shared_residual_range_high to be a float, got {type(result['shared_residual_range_high'])}"
    assert np.isfinite(result["shared_residual_range_low"]), "shared_residual_range_low must be finite"
    assert np.isfinite(result["shared_residual_range_high"]), "shared_residual_range_high must be finite"
    assert result["shared_residual_range_low"] < result["shared_residual_range_high"], \
        "shared_residual_range_low must be strictly below shared_residual_range_high on this non-degenerate fixture"
    assert isinstance(result["selected_n_bins"], (int, np.integer)), \
        f"expected selected_n_bins to be an int, got {type(result['selected_n_bins'])}"
    assert result["selected_n_bins"] > 0, "selected_n_bins must be positive"
    assert not result["occupancy_failed"]

    # The expert entry point, given the same sorting permutation, must agree.
    residuals_perm = (np.argsort(residuals, kind="mergesort") + 1).astype(np.int32)
    result_expert = determine_bin_count_occupancy_expert(residuals, residuals_perm, max_n_reps_all_studies=1,
                                                           n_neighbors=1)
    assert result_expert["selected_n_bins"] == result["selected_n_bins"], \
        "expert entry point should agree with the plain one given the same sorted permutation"

    # All-NaN pool: occupancy_failed must be True, and every occupancy diagnostic must be 0.
    residuals_nan = np.full(4, np.nan, dtype=np.float64)
    result_nan = determine_bin_count_occupancy(residuals_nan, max_n_reps_all_studies=1, n_neighbors=1)
    assert result_nan["occupancy_failed"]
    assert result_nan["n_pooled_residuals"] == 0
    assert result_nan["min_bin_occupancy"] == 0
    assert result_nan["max_bin_occupancy"] == 0
    assert result_nan["shared_residual_range_low"] == 0.0
    assert result_nan["shared_residual_range_high"] == 0.0


def test_determine_bin_count_occupancy_exhaustive():
    # Call-ability and return type/shape only, per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1) -- numerical correctness (including the adversarial
    # fixture proving this routine's own reason for existing) is the Fortran suite's job
    # (mod_test_data_integration_js_comp_test.F90's own test_occupancy_exhaustive_* tests).
    # Unlike determine_bin_count_occupancy, this routine takes shared_residual_range_low/high and
    # n_pooled_residuals as direct inputs rather than deriving them, so literal values are enough.
    residuals = np.arange(-60, 60, dtype=np.float64)  # 120 values, matches a Fortran fixture

    result = determine_bin_count_occupancy_exhaustive(residuals, n_pooled_residuals=120,
                                                        shared_residual_range_low=-60.0,
                                                        shared_residual_range_high=60.0)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    for key in ("selected_n_bins", "occupancy_failed", "min_bin_occupancy", "mean_bin_occupancy",
                "max_bin_occupancy"):
        assert key in result, f"missing expected output key '{key}'"
    assert isinstance(result["occupancy_failed"], (bool, np.bool_)), \
        f"expected occupancy_failed to be a bool, got {type(result['occupancy_failed'])}"
    assert isinstance(result["selected_n_bins"], (int, np.integer)), \
        f"expected selected_n_bins to be an int, got {type(result['selected_n_bins'])}"
    assert result["selected_n_bins"] > 0, "selected_n_bins must be positive"
    assert not result["occupancy_failed"]

    # The expert entry point, given the same sorting permutation, must agree.
    residuals_perm = (np.argsort(residuals, kind="mergesort") + 1).astype(np.int32)
    result_expert = determine_bin_count_occupancy_exhaustive_expert(residuals, residuals_perm,
                                                                      n_pooled_residuals=120,
                                                                      shared_residual_range_low=-60.0,
                                                                      shared_residual_range_high=60.0)
    assert result_expert["selected_n_bins"] == result["selected_n_bins"], \
        "expert entry point should agree with the plain one given the same sorted permutation"

    # All-NaN pool: occupancy_failed must be True (n_pooled_residuals=0, default min_residuals_per_bin=10).
    residuals_nan = np.full(4, np.nan, dtype=np.float64)
    result_nan = determine_bin_count_occupancy_exhaustive(residuals_nan, n_pooled_residuals=0,
                                                            shared_residual_range_low=0.0,
                                                            shared_residual_range_high=0.0)
    assert result_nan["occupancy_failed"]
    assert result_nan["min_bin_occupancy"] == 0
    assert result_nan["max_bin_occupancy"] == 0


def test_determine_bin_count_stone():
    # Call-ability and return type/shape only, per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1) -- the numerics of Stone's rule (Theorem 2 by hand,
    # brute-force leave-one-out, ties, floor, failure paths) are the Fortran suite's job
    # (mod_test_data_integration_js_comp_test.F90's own test_stone_* tests).
    rng = np.random.default_rng(7)
    residuals = rng.standard_normal(300)
    residual_to_study = np.repeat(np.array([1, 2, 3], dtype=np.int32), [120, 60, 120])
    rng.shuffle(residual_to_study)

    for mode in ("bin_count_stone_equal", "bin_count_stone_size_weighted", "bin_count_stone_pooled"):
        result = determine_bin_count_stone(residuals, residual_to_study, n_studies=3, max_n_reps_all_studies=1,
                                           n_neighbors=1, bin_count_mode=mode)
        assert isinstance(result, dict), f"expected a dict, got {type(result)}"
        for key in ("selected_n_bins", "stone_failed", "shared_residual_range_low", "shared_residual_range_high",
                    "n_pooled_residuals", "min_bin_occupancy", "mean_bin_occupancy", "max_bin_occupancy",
                    "sturges_bins", "fd_bins"):
            assert key in result, f"missing expected output key '{key}' ({mode})"
        assert isinstance(result["stone_failed"], (bool, np.bool_)), \
            f"expected stone_failed to be a bool, got {type(result['stone_failed'])} ({mode})"
        assert isinstance(result["selected_n_bins"], (int, np.integer)), \
            f"expected selected_n_bins to be an int, got {type(result['selected_n_bins'])} ({mode})"
        assert isinstance(result["mean_bin_occupancy"], (float, np.floating)), \
            f"expected mean_bin_occupancy to be a float ({mode})"
        assert not result["stone_failed"], f"Stone should not fail on this dense fixture ({mode})"
        assert 3 <= result["selected_n_bins"] <= 120, f"selected_n_bins within [m_min, m_max] ({mode})"
        assert result["shared_residual_range_low"] < result["shared_residual_range_high"], \
            f"non-degenerate range expected ({mode})"

    # The default mode is accepted without being named.
    result = determine_bin_count_stone(residuals, residual_to_study, n_studies=3, max_n_reps_all_studies=1,
                                       n_neighbors=1)
    assert not result["stone_failed"]

    # The expert entry point, given the same sorting permutation, must agree.
    residuals_perm = (np.argsort(residuals, kind="mergesort") + 1).astype(np.int32)
    result_expert = determine_bin_count_stone_expert(residuals, residuals_perm, residual_to_study, n_studies=3,
                                                     max_n_reps_all_studies=1, n_neighbors=1)
    assert result_expert["selected_n_bins"] == result["selected_n_bins"], \
        "expert entry point should agree with the plain one given the same sorted permutation"

    # An unknown mode string, and the occupancy mode (not a Stone mode), are rejected by the binding
    # before the library is called (ToxArgumentError, no tox code), as in the R suite.
    assert_error(lambda: determine_bin_count_stone(residuals, residual_to_study, n_studies=3, max_n_reps_all_studies=1,
                                                   n_neighbors=1, bin_count_mode="bin_count_occupancy"),
                 "expected the occupancy mode to be rejected")
    assert_error(lambda: determine_bin_count_stone(residuals, residual_to_study, n_studies=3, max_n_reps_all_studies=1,
                                                   n_neighbors=1, bin_count_mode="nonsense"),
                 "expected an unknown mode string to be rejected")
    # A study label outside [1, n_studies] is invalid input.
    assert_error(lambda: determine_bin_count_stone(residuals, residual_to_study, n_studies=2, max_n_reps_all_studies=1,
                                                   n_neighbors=1),
                 "expected ERR_INVALID_INPUT for a label above n_studies", ERR_INVALID_INPUT)

    # All-NaN pool: the search fails.
    result_nan = determine_bin_count_stone(np.full(4, np.nan), np.array([1, 2, 1, 2], dtype=np.int32), n_studies=2,
                                           max_n_reps_all_studies=1, n_neighbors=1)
    assert result_nan["stone_failed"], "all-NaN pool must fail"


def test_generate_js_comp_test_candidates():
    # ============================================================
    # Test 1 -- the default grid by hand (grid_points_factor 4, grid_min_points 200): with
    # max_n_genes_all_studies=8742, n_points_high = clamp(ceil(4*sqrt(8742)), 200, 1500) = 374 and
    # n_points_low = max(200, ceil(0.2*374)) = 200. The GAMMA decay gives 374, 299.2 -> 299,
    # 239.36 -> 239; 191.5 < 200 stops it, so the floor 200 is added as the last candidate.
    # n_neighbors = floor(8742/(0.25*n_points)): 93, 116, 146 and, at the floor, 174.
    # The routine's only DM_RESULT_SIZE_IS output, so the wrapper returns the trimmed array.
    # ============================================================
    candidates = generate_js_comp_test_candidates(8742)
    assert candidates.dtype == np.int32 and candidates.shape == (2, 4), \
        f"Test 1 failed: expected an int32 (2, 4) grid, got {candidates.dtype} {candidates.shape}"
    assert candidates[0, :].tolist() == [374, 299, 239, 200], f"Test 1 failed: n_points {candidates[0, :]}"
    assert candidates[1, :].tolist() == [93, 116, 146, 174], f"Test 1 failed: n_neighbors {candidates[1, :]}"

    # ============================================================
    # Test 2 -- the two grid options: grid_min_points=300 stops the decay after 374 (299.2 < 300)
    # and adds the floor 300 (n_neighbors floor(8742/75) = 116); grid_points_factor=2 gives
    # ceil(2*sqrt(8742)) = 187, clamped up to the floor 200, a single candidate (200, 174).
    # ============================================================
    floor_300 = generate_js_comp_test_candidates(8742, grid_min_points=300)
    assert floor_300.tolist() == [[374, 300], [93, 116]], f"Test 2 failed: grid_min_points=300 gave {floor_300}"
    factor_2 = generate_js_comp_test_candidates(8742, grid_points_factor=2.0)
    assert factor_2.tolist() == [[200], [174]], f"Test 2 failed: grid_points_factor=2 gave {factor_2}"
    assert_error(lambda: generate_js_comp_test_candidates(8742, grid_points_factor=0.0),
                 "Test 2 failed: expected ERR_INVALID_INPUT for grid_points_factor=0", ERR_INVALID_INPUT)
    assert_error(lambda: generate_js_comp_test_candidates(8742, grid_min_points=1501),
                 "Test 2 failed: expected ERR_INVALID_INPUT for grid_min_points above 1500", ERR_INVALID_INPUT)

    # ============================================================
    # Test 3 -- validation (test_generate_js_comp_test_candidates_validation):
    # max_n_genes_all_studies must be positive.
    # ============================================================
    assert_error(lambda: generate_js_comp_test_candidates(0),
                 "Test 3 failed: expected ERR_INVALID_INPUT for max_n_genes_all_studies=0", ERR_INVALID_INPUT)

    # ============================================================
    # Test 4 -- neighborhood_size_mode as a mode string (call, type, shape; the grids themselves
    # are checked in the Fortran suite): both modes give positive pairs on the same n_points, the
    # small one with fewer neighbors; an unknown string is rejected before Fortran.
    # ============================================================
    grids = {}
    for mode in ("neighborhood_size_large", "neighborhood_size_small"):
        candidates_mode = generate_js_comp_test_candidates(8742, neighborhood_size_mode=mode)
        assert candidates_mode.dtype == np.int32, f"Test 4 failed: {mode} dtype"
        assert candidates_mode.ndim == 2 and candidates_mode.shape[0] == 2, f"Test 4 failed: {mode} shape"
        assert np.all(candidates_mode > 0), f"Test 4 failed: {mode} values"
        grids[mode] = candidates_mode
    assert grids["neighborhood_size_small"][0, :].tolist() == grids["neighborhood_size_large"][0, :].tolist(), \
        "Test 4 failed: both modes share the n_points"
    assert np.all(grids["neighborhood_size_small"][1, :] < grids["neighborhood_size_large"][1, :]), \
        "Test 4 failed: the small neighborhoods have fewer neighbors"
    assert_error(lambda: generate_js_comp_test_candidates(2000, neighborhood_size_mode="nonsense"),
                 "Test 4 failed: expected an unknown neighborhood_size_mode to be rejected before Fortran")


def test_check_neighborhood_overlaps():
    # ============================================================
    # Test 1 -- identical ranges always pass, even at the strictest threshold
    # (test_neighborhood_overlaps_all_pass)
    # ============================================================
    neighborhood_range = np.array([[1, 1, 1], [10, 10, 10]], dtype=np.int32, order='F')
    all_pass = check_neighborhood_overlaps(neighborhood_range, min_neighbor_overlap=1.0)
    assert all_pass, "Test 1 failed: identical ranges should always pass"

    # ============================================================
    # Test 2 -- overlap exactly at threshold passes (test_neighborhood_overlaps_exactly_at_threshold_passes):
    # inclusive position ranges [1,10] and [6,10] share the 5 positions 6..10 of the first
    # range's 10, so overlap = 5/10 = 0.5. The gate is overlap >= min_neighbor_overlap, so setting
    # the threshold to that exact fraction must still pass.
    # ============================================================
    neighborhood_range_2 = np.array([[1, 6], [10, 10]], dtype=np.int32, order='F')
    all_pass_2 = check_neighborhood_overlaps(neighborhood_range_2, min_neighbor_overlap=0.5)
    assert all_pass_2, "Test 2 failed: overlap exactly at threshold must pass"

    # ============================================================
    # Test 3 -- same 5/10 overlap, threshold 0.51 > 0.5, must fail
    # (test_neighborhood_overlaps_below_threshold_fails)
    # ============================================================
    all_fail = check_neighborhood_overlaps(neighborhood_range_2, min_neighbor_overlap=0.51)
    assert not all_fail, "Test 3 failed: overlap below threshold must fail"

    # ============================================================
    # Test 4 -- the overlap counts shared positions of inclusive ranges
    # (test_neighborhood_overlaps_counts_inclusive_positions): [5,6] and [6,7] share 1 of 2
    # positions (0.5), [1,100] and [91,190] share 10 of 100 (exactly 0.1); both pass at those
    # exact thresholds, and the second still fails just above, at 0.11.
    # ============================================================
    neighborhood_range_3 = np.array([[5, 6], [6, 7]], dtype=np.int32, order='F')
    assert check_neighborhood_overlaps(neighborhood_range_3, min_neighbor_overlap=0.5), \
        "Test 4 failed: [5,6]/[6,7] share 1 of 2 positions, must pass at 0.5"
    neighborhood_range_4 = np.array([[1, 91], [100, 190]], dtype=np.int32, order='F')
    assert check_neighborhood_overlaps(neighborhood_range_4, min_neighbor_overlap=0.1), \
        "Test 4 failed: [1,100]/[91,190] share 10 of 100 positions, must pass at 0.1"
    assert not check_neighborhood_overlaps(neighborhood_range_4, min_neighbor_overlap=0.11), \
        "Test 4 failed: [1,100]/[91,190] share only 10 of 100 positions, must fail at 0.11"


def test_check_mean_pmf_min_counts():
    # ============================================================
    # Test 1 -- every bin comfortably above the minimum (test_mean_pmf_min_counts_all_pass)
    # n_bins_per_point uniformly equals n_bins (call-ability/shape only, per this file's convention)
    # ============================================================
    mean_pmf_counts = np.array([[10, 10], [10, 10]], dtype=np.int32, order='F')
    n_bins_per_point = np.array([2, 2], dtype=np.int32)
    assert check_mean_pmf_min_counts(mean_pmf_counts, n_bins_per_point, min_count=5), \
        "Test 1 failed: all bins above minimum should pass"

    # ============================================================
    # Test 2 -- every bin equals the minimum exactly: gate is >=, must pass
    # (test_mean_pmf_min_counts_exactly_at_threshold_passes)
    # ============================================================
    mean_pmf_counts_2 = np.array([[3, 3], [3, 3]], dtype=np.int32, order='F')
    n_bins_per_point_2 = np.array([2, 2], dtype=np.int32)
    assert check_mean_pmf_min_counts(mean_pmf_counts_2, n_bins_per_point_2, min_count=3), \
        "Test 2 failed: count exactly at minimum must pass"

    # ============================================================
    # Test 3 -- one bin one below the minimum: gate must fail
    # (test_mean_pmf_min_counts_below_threshold_fails)
    # ============================================================
    mean_pmf_counts_3 = np.array([[3, 3], [3, 2]], dtype=np.int32, order='F')
    n_bins_per_point_3 = np.array([2, 2], dtype=np.int32)
    assert not check_mean_pmf_min_counts(mean_pmf_counts_3, n_bins_per_point_3, min_count=3), \
        "Test 3 failed: one bin below minimum must fail the whole gate"


def test_check_plateau_condition():
    # ============================================================
    # Test 1 -- METHOD_JOIN_MIN requires every study to pass (test_check_plateau_condition_join_min_requires_all).
    # 2-of-3 studies passing must fail; 3-of-3 must succeed.
    # ============================================================
    confidence_interval = np.array([[0.4, 0.4, -2.0], [0.6, 0.6, -1.0]], dtype=np.float64, order='F')
    best_ci = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], dtype=np.float64, order='F')

    result = check_plateau_condition(confidence_interval, best_ci, best_candidate_index=0,
                                      best_exceeded_ci_overlap_count=0, candidate_index=1,
                                      join_method='join_min', succeeding_ci_overlap=0.9)
    assert not result["plateau_found"], "Test 1 failed: 2-of-3 studies must not plateau"
    # Studies 1,2 sit inside the best interval (overlap 1.0), study 3 is far outside (0.0).
    np.testing.assert_array_almost_equal(result["ci_overlap"], [1.0, 1.0, 0.0], decimal=12)

    confidence_interval[:, 2] = [0.4, 0.6]
    best_ci_2 = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], dtype=np.float64, order='F')
    result2 = check_plateau_condition(confidence_interval, best_ci_2, best_candidate_index=0,
                                       best_exceeded_ci_overlap_count=0, candidate_index=1,
                                       join_method='join_min', succeeding_ci_overlap=0.9)
    assert result2["plateau_found"], "Test 1 failed: 3-of-3 studies must plateau"
    np.testing.assert_array_almost_equal(result2["ci_overlap"], [1.0, 1.0, 1.0], decimal=12)

    # ============================================================
    # Test 2 -- METHOD_JOIN_MAX succeeds once any one study passes
    # (test_check_plateau_condition_join_max_requires_any). 0-of-3 must fail, 1-of-3 must succeed.
    # ============================================================
    confidence_interval_max = np.array([[-2.0, -2.0, -2.0], [-1.0, -1.0, -1.0]], dtype=np.float64, order='F')
    best_ci_max = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], dtype=np.float64, order='F')
    result_max_0 = check_plateau_condition(confidence_interval_max, best_ci_max, best_candidate_index=0,
                                            best_exceeded_ci_overlap_count=0, candidate_index=1,
                                            join_method='join_max', succeeding_ci_overlap=0.9)
    assert not result_max_0["plateau_found"], "Test 2 failed: 0-of-3 studies must not plateau"
    np.testing.assert_array_almost_equal(result_max_0["ci_overlap"], [0.0, 0.0, 0.0], decimal=12)

    confidence_interval_max[:, 0] = [0.4, 0.6]
    best_ci_max_2 = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], dtype=np.float64, order='F')
    result_max_1 = check_plateau_condition(confidence_interval_max, best_ci_max_2, best_candidate_index=0,
                                            best_exceeded_ci_overlap_count=0, candidate_index=1,
                                            join_method='join_max', succeeding_ci_overlap=0.9)
    assert result_max_1["plateau_found"], "Test 2 failed: 1-of-3 studies must plateau"
    np.testing.assert_array_almost_equal(result_max_1["ci_overlap"], [1.0, 0.0, 0.0], decimal=12)

    # ============================================================
    # Test 3 -- METHOD_JOIN_MEDIAN succeeds once a majority pass (n_studies=3 -> threshold 2)
    # (test_check_plateau_condition_join_median_requires_majority). 1-of-3 must fail, 2-of-3 must succeed.
    # ============================================================
    confidence_interval_med = np.array([[0.4, -2.0, -2.0], [0.6, -1.0, -1.0]], dtype=np.float64, order='F')
    best_ci_med = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], dtype=np.float64, order='F')
    result_med_1 = check_plateau_condition(confidence_interval_med, best_ci_med, best_candidate_index=0,
                                            best_exceeded_ci_overlap_count=0, candidate_index=1,
                                            join_method='join_median', succeeding_ci_overlap=0.9)
    assert not result_med_1["plateau_found"], "Test 3 failed: 1-of-3 must not plateau"
    np.testing.assert_array_almost_equal(result_med_1["ci_overlap"], [1.0, 0.0, 0.0], decimal=12)

    confidence_interval_med[:, 1] = [0.4, 0.6]
    best_ci_med_2 = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], dtype=np.float64, order='F')
    result_med_2 = check_plateau_condition(confidence_interval_med, best_ci_med_2, best_candidate_index=0,
                                            best_exceeded_ci_overlap_count=0, candidate_index=1,
                                            join_method='join_median', succeeding_ci_overlap=0.9)
    assert result_med_2["plateau_found"], "Test 3 failed: 2-of-3 must plateau"
    np.testing.assert_array_almost_equal(result_med_2["ci_overlap"], [1.0, 1.0, 0.0], decimal=12)

    # ============================================================
    # Test 4 -- a candidate worse than the previous best plateaus immediately, regardless of
    # join_method, and none of the best_* state is overwritten
    # (test_check_plateau_condition_worse_than_previous_short_circuits).
    # ============================================================
    confidence_interval_worse = np.array([[-5.0, -5.0], [-4.0, -4.0]], dtype=np.float64, order='F')
    best_ci_worse = np.array([[0.1, 0.3], [0.2, 0.4]], dtype=np.float64, order='F')
    expected_best_ci_worse = best_ci_worse.copy()

    result_worse = check_plateau_condition(confidence_interval_worse, best_ci_worse, best_candidate_index=5,
                                            best_exceeded_ci_overlap_count=2, candidate_index=9,
                                            join_method='join_min', succeeding_ci_overlap=0.5)
    assert result_worse["plateau_found"], "Test 4 failed: a worse candidate must plateau immediately"
    assert result_worse["best_candidate_index"] == 5, "Test 4 failed: best_candidate_index must not be overwritten"
    assert result_worse["best_exceeded_ci_overlap_count"] == 2, \
        "Test 4 failed: best_exceeded_ci_overlap_count must not be overwritten"
    np.testing.assert_array_almost_equal(best_ci_worse, expected_best_ci_worse, decimal=12)
    # The overlaps are still reported on the worse-than-best shortcut.
    np.testing.assert_array_almost_equal(result_worse["ci_overlap"], [0.0, 0.0], decimal=12)

    # ============================================================
    # Test 5 -- fractional overlaps (test_check_plateau_condition_ci_overlap_fractional_values):
    # against the best interval [0, 1], [0.4, 0.6] lies inside (1.0), [-0.5, 0.5] shares half of
    # its width (0.5), [-2, -1] shares nothing (0.0), and [0, 2] is twice as wide as the best
    # interval, so only half of the candidate is covered (0.5: the candidate's width is the denominator).
    # ============================================================
    confidence_interval_frac = np.array([[0.4, -0.5, -2.0, 0.0], [0.6, 0.5, -1.0, 2.0]], dtype=np.float64, order='F')
    best_ci_frac = np.array([[0.0] * 4, [1.0] * 4], dtype=np.float64, order='F')
    result_frac = check_plateau_condition(confidence_interval_frac, best_ci_frac, best_candidate_index=0,
                                           best_exceeded_ci_overlap_count=0, candidate_index=1,
                                           join_method='join_min', succeeding_ci_overlap=0.9)
    np.testing.assert_array_almost_equal(result_frac["ci_overlap"], [1.0, 0.5, 0.0, 0.5], decimal=12)


def test_check_effect_size_plateau_condition():
    # Call-ability and return type/shape (Fortran_Coding_Guides.pdf Sec 17.1); the counting rules
    # themselves are the Fortran suite's test_effect_size_plateau_* tests.
    # ============================================================
    # Test 1 -- first admissible candidate (test_effect_size_plateau_first_candidate_no_delta):
    # no transition, so delta/delta_median/delta_max are the documented -1.0 and the count resets.
    # ============================================================
    result = check_effect_size_plateau_condition(np.array([0.1, 0.2]), np.array([0.0, 0.0]), has_previous=False,
                                                 delta_median_threshold=0.05, delta_max_threshold=0.10,
                                                 delta_epsilon=1.0e-10, delta_min_consecutive_transitions=2,
                                                 n_consecutive_ok=5)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    assert isinstance(result["delta"], np.ndarray), f"expected an ndarray, got {type(result['delta'])}"
    assert result["delta"].dtype == np.float64, f"expected float64, got {result['delta'].dtype}"
    assert result["delta"].shape == (2,), f"expected shape (2,), got {result['delta'].shape}"
    np.testing.assert_array_equal(result["delta"], [-1.0, -1.0])
    assert result["delta_median"] == -1.0 and result["delta_max"] == -1.0, "Test 1 failed: expected the -1.0 sentinel"
    assert result["n_consecutive_ok"] == 0, "Test 1 failed: n_consecutive_ok must reset to 0"
    assert not result["plateau_found"], "Test 1 failed: no plateau on the first admissible candidate"

    # ============================================================
    # Test 2 -- a qualifying transition (|0.101 - 0.100| / 0.100 = 0.01 for both studies): one alone
    # is not enough (test_effect_size_plateau_single_transition_insufficient), the second in a row
    # is (test_effect_size_plateau_two_consecutive_transitions).
    # ============================================================
    for n_ok_before, plateau_expected in ((0, False), (1, True)):
        result = check_effect_size_plateau_condition(np.array([0.101, 0.101]), np.array([0.100, 0.100]),
                                                     has_previous=True, delta_median_threshold=0.05,
                                                     delta_max_threshold=0.10, delta_epsilon=1.0e-10,
                                                     delta_min_consecutive_transitions=2,
                                                     n_consecutive_ok=n_ok_before)
        assert result["n_consecutive_ok"] == n_ok_before + 1, \
            f"Test 2 failed: expected n_consecutive_ok={n_ok_before + 1}, got {result['n_consecutive_ok']}"
        assert bool(result["plateau_found"]) == plateau_expected, \
            f"Test 2 failed: plateau_found should be {plateau_expected} after {n_ok_before + 1} transition(s)"
        assert isinstance(result["delta_median"], float) and isinstance(result["delta_max"], float), \
            "Test 2 failed: delta_median and delta_max must be floats"

    # ============================================================
    # Test 3 -- delta_abs_tolerance (call, type, shape; the values themselves are
    # test_effect_size_abs_tolerance_*), a negative one rejected.
    # ============================================================
    result_tol = check_effect_size_plateau_condition(np.array([0.0012, 0.0012]), np.array([0.0010, 0.0010]),
                                                     has_previous=True, delta_median_threshold=0.05,
                                                     delta_max_threshold=0.10, delta_epsilon=1.0e-10,
                                                     delta_min_consecutive_transitions=2, n_consecutive_ok=0,
                                                     delta_abs_tolerance=0.0002)
    assert result_tol["delta"].shape == (2,) and result_tol["delta"].dtype == np.float64, "Test 3 failed: delta shape"
    assert np.all(np.isfinite(result_tol["delta"])) and np.all(result_tol["delta"] >= 0.0), "Test 3 failed: delta >= 0"
    result_no_tol = check_effect_size_plateau_condition(np.array([0.0012, 0.0012]), np.array([0.0010, 0.0010]),
                                                        has_previous=True, delta_median_threshold=0.05,
                                                        delta_max_threshold=0.10, delta_epsilon=1.0e-10,
                                                        delta_min_consecutive_transitions=2, n_consecutive_ok=0)
    assert result_no_tol["delta"].shape == (2,) and result_no_tol["delta"].dtype == np.float64, \
        "Test 3 failed: delta shape without the tolerance"
    assert_error(lambda: check_effect_size_plateau_condition(np.array([0.1]), np.array([0.1]), has_previous=True,
                                                             delta_median_threshold=0.05, delta_max_threshold=0.10,
                                                             delta_epsilon=1.0e-10,
                                                             delta_min_consecutive_transitions=2, n_consecutive_ok=0,
                                                             delta_abs_tolerance=-1.0),
                 "Test 3 failed: expected a negative delta_abs_tolerance to be rejected", ERR_INVALID_INPUT)


def test_create_mean_pmf():
    # ============================================================
    # Test 1 -- two studies, hand-computed (test_create_mean_pmf_two_studies_hand_computed):
    # S1 pmf=[0.3,0.7] counts=[3,7] included=10; S2 pmf=[0.5,0.5] counts=[5,5] included=10.
    # mean_pmf = ([0.3,0.7]+[0.5,0.5])/2 = [0.4,0.6], mean_pmf_counts=[8,12], included=20.
    # ============================================================
    pmfs = np.zeros((1, 2, 2), dtype=np.float64, order='F')
    pmfs[0, :, 0] = [0.3, 0.7]
    pmfs[0, :, 1] = [0.5, 0.5]
    counts = np.zeros((1, 2, 2), dtype=np.int32, order='F')
    counts[0, :, 0] = [3, 7]
    counts[0, :, 1] = [5, 5]
    included_n_reps = np.array([[10, 10]], dtype=np.int32, order='F')

    result = create_mean_pmf(pmfs, counts, included_n_reps)
    np.testing.assert_array_almost_equal(result["mean_pmf"][0, :], [0.4, 0.6], decimal=12)
    assert list(result["mean_pmf_counts"][0, :]) == [8, 12], "Test 1 failed: mean_pmf_counts mismatch"
    assert result["mean_pmf_included_n_reps"][0] == 20, "Test 1 failed: mean_pmf_included_n_reps mismatch"

    # ============================================================
    # Test 2 -- three studies, DOCUMENTS THE KNOWN LIMITATION: averages over ALL studies
    # including self, not a true leave-one-out background (test_create_mean_pmf_three_studies_includes_self).
    # S1 pmf=[0.2,0.8], S2 pmf=[0.4,0.6], S3 pmf=[0.9,0.1] -> mean_pmf=[0.5,0.5] over all three.
    # ============================================================
    pmfs3 = np.zeros((1, 2, 3), dtype=np.float64, order='F')
    pmfs3[0, :, 0] = [0.2, 0.8]
    pmfs3[0, :, 1] = [0.4, 0.6]
    pmfs3[0, :, 2] = [0.9, 0.1]
    counts3 = np.zeros((1, 2, 3), dtype=np.int32, order='F')
    counts3[0, :, 0] = [2, 8]
    counts3[0, :, 1] = [4, 6]
    counts3[0, :, 2] = [9, 1]
    included_n_reps3 = np.array([[10, 10, 10]], dtype=np.int32, order='F')

    result3 = create_mean_pmf(pmfs3, counts3, included_n_reps3)
    np.testing.assert_array_almost_equal(result3["mean_pmf"][0, :], [0.5, 0.5], decimal=12)
    assert list(result3["mean_pmf_counts"][0, :]) == [15, 15], "Test 2 failed: mean_pmf_counts mismatch"
    assert result3["mean_pmf_included_n_reps"][0] == 30, "Test 2 failed: mean_pmf_included_n_reps mismatch"

    # What a true leave-one-out background for study 1 would be, for contrast -- NOT what
    # mean_pmf above equals, and not asserted against it.
    leave_one_out_study1 = (np.array([0.4, 0.6]) + np.array([0.9, 0.1])) / 2.0
    assert abs(result3["mean_pmf"][0, 0] - leave_one_out_study1[0]) > TOL, \
        "Test 2 failed: mean_pmf must differ from the leave-one-out background -- known limitation was fixed " \
        "without updating this test"

    # ============================================================
    # Test 3 -- validation: pmfs must be in [0,1], counts must be non-negative
    # (test_create_mean_pmf_validation)
    # ============================================================
    pmfs_bad = np.array([[[1.5]]], dtype=np.float64, order='F')
    counts_bad = np.array([[[1]]], dtype=np.int32, order='F')
    included_n_reps_bad = np.array([[1]], dtype=np.int32, order='F')
    assert_error(lambda: create_mean_pmf(pmfs_bad, counts_bad, included_n_reps_bad),
                 "Test 3 failed: expected ERR_INVALID_INPUT for pmf above 1.0", ERR_INVALID_INPUT)

    pmfs_ok = np.array([[[0.5]]], dtype=np.float64, order='F')
    counts_neg = np.array([[[-1]]], dtype=np.int32, order='F')
    assert_error(lambda: create_mean_pmf(pmfs_ok, counts_neg, included_n_reps_bad),
                 "Test 3 failed: expected ERR_INVALID_INPUT for negative count", ERR_INVALID_INPUT)


def test_create_mean_pmf_only():
    # `create_mean_pmf_only` must produce exactly the same mean_pmf as `create_mean_pmf`
    # (test_create_mean_pmf_only_matches_create_mean_pmf).
    pmfs = np.zeros((1, 2, 2), dtype=np.float64, order='F')
    pmfs[0, :, 0] = [0.3, 0.7]
    pmfs[0, :, 1] = [0.5, 0.5]
    counts = np.zeros((1, 2, 2), dtype=np.int32, order='F')
    counts[0, :, 0] = [3, 7]
    counts[0, :, 1] = [5, 5]
    included_n_reps = np.array([[10, 10]], dtype=np.int32, order='F')

    full = create_mean_pmf(pmfs, counts, included_n_reps)
    only = create_mean_pmf_only(pmfs)

    np.testing.assert_array_almost_equal(only, full["mean_pmf"], decimal=12)


def _bootstrap_test_counts():
    """Two points, three bins, two studies: every study's own counts and their included totals."""
    counts = np.zeros((2, 3, 2), dtype=np.int32, order='F')
    counts[0, :, 0] = [2, 1, 1]
    counts[0, :, 1] = [3, 2, 1]
    counts[1, :, 0] = [1, 1, 2]
    counts[1, :, 1] = [1, 1, 4]
    mean_pmf_included_n_reps = np.array([10, 10], dtype=np.int32)
    included_n_reps = np.array([[4, 6], [4, 6]], dtype=np.int32, order='F')
    return counts, mean_pmf_included_n_reps, included_n_reps


def test_bootstrap_histogram():
    # ============================================================
    # Test 1 -- same random_seed twice must give bit-for-bit identical confidence_interval
    # (test_bootstrap_histogram_seeded_reproducibility).
    # ============================================================
    counts, mean_pmf_included_n_reps, included_n_reps = _bootstrap_test_counts()

    ci_first = np.array([[0.2, 0.3], [0.2, 0.3]], dtype=np.float64, order='F')
    bootstrap_histogram(15, counts, mean_pmf_included_n_reps, included_n_reps, ci_first, random_seed=123)

    ci_second = np.array([[0.2, 0.3], [0.2, 0.3]], dtype=np.float64, order='F')
    bootstrap_histogram(15, counts, mean_pmf_included_n_reps, included_n_reps, ci_second, random_seed=123)

    np.testing.assert_array_equal(ci_first, ci_second)
    assert ci_first.dtype == np.float64 and ci_first.shape == (2, 2), "Test 1 failed: dtype/shape"
    assert np.all(ci_first[0, :] <= ci_first[1, :]), "Test 1 failed: lower <= upper"

    # ============================================================
    # Test 2 -- degenerate single-bin histogram: JSD is always exactly 0.0, so seeding the
    # confidence interval at [0.0, 0.0] must leave it collapsed at [0.0, 0.0]
    # (test_bootstrap_histogram_degenerate_single_bin_zero_ci).
    # ============================================================
    mean_pmf_included_n_reps_deg = np.array([10], dtype=np.int32)
    included_n_reps_deg = np.array([[5, 5]], dtype=np.int32, order='F')
    confidence_interval_deg = np.zeros((2, 2), dtype=np.float64, order='F')

    counts_deg = np.array([[[5, 5]]], dtype=np.int32, order='F')
    bootstrap_histogram(5, counts_deg, mean_pmf_included_n_reps_deg, included_n_reps_deg,
                        confidence_interval_deg, random_seed=7)

    np.testing.assert_array_equal(confidence_interval_deg, np.zeros((2, 2)))


def test_bootstrap_histogram_rejects_draws_from_empty_pool():
    # Each study draws 3 residuals from its own counts, which are empty ([0, 0]) at the point, so
    # the call fails with invalid input, not tied to any one argument
    # (test_bootstrap_histogram_rejects_draws_from_empty_pool in the Fortran suite).
    counts = np.zeros((1, 2, 2), dtype=np.int32, order='F')
    mean_pmf_included_n_reps = np.array([6], dtype=np.int32)
    included_n_reps = np.array([[3, 3]], dtype=np.int32, order='F')

    def call():
        confidence_interval = np.zeros((2, 2), dtype=np.float64, order='F')
        bootstrap_histogram(3, counts, mean_pmf_included_n_reps, included_n_reps, confidence_interval,
                            random_seed=7)

    assert_error(call, "expected ERR_INVALID_INPUT for draws from an empty pool", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


def test_create_mean_pmf_rejects_zero_included_n_reps():
    # Every study needs at least one included residual at every reference point, so a single 0 in
    # included_n_reps is rejected on that argument
    # (test_create_mean_pmf_rejects_zero_included_n_reps in the Fortran suite).
    pmfs = np.zeros((2, 2, 2), dtype=np.float64, order='F')
    pmfs[0, :, 0] = [0.5, 0.5]
    pmfs[1, :, 0] = [0.25, 0.75]
    pmfs[0, :, 1] = [1.0, 0.0]
    counts = np.zeros((2, 2, 2), dtype=np.int32, order='F')
    counts[0, :, 0] = [1, 1]
    counts[1, :, 0] = [1, 3]
    counts[0, :, 1] = [2, 0]
    included_n_reps = np.array([[2, 2], [4, 0]], dtype=np.int32, order='F')

    def call():
        create_mean_pmf(pmfs, counts, included_n_reps)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument == "included_n_reps", f"expected the error on included_n_reps, got {error.argument!r}"


def test_bootstrap_histogram_rejects_zero_included_n_reps():
    # Every study needs at least one included residual at every reference point, so a single 0 in
    # included_n_reps is rejected on that argument, even where the counts otherwise add up
    # (test_bootstrap_histogram_rejects_zero_included_n_reps in the Fortran suite).
    counts = np.zeros((1, 2, 2), dtype=np.int32, order='F')
    counts[0, :, 1] = [2, 2]
    mean_pmf_included_n_reps = np.array([4], dtype=np.int32)
    included_n_reps = np.array([[0, 4]], dtype=np.int32, order='F')

    def call():
        confidence_interval = np.full((2, 2), 0.5, dtype=np.float64, order='F')
        bootstrap_histogram(3, counts, mean_pmf_included_n_reps, included_n_reps, confidence_interval,
                            random_seed=7)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument == "included_n_reps", f"expected the error on included_n_reps, got {error.argument!r}"


def test_bootstrap_histogram_divergence_mode():
    # Call + shape for both divergence modes (the numbers are checked in the Fortran suite): each
    # returns a float64 (2, n_studies) interval with lower <= upper; omitting the mode equals
    # passing the default "divergence_pairwise_k2" exactly; with two studies the pairwise mode gives
    # both studies the same interval. An unknown mode string is rejected before Fortran; per-study
    # counts that do not add up to included_n_reps, and studies whose draw sizes do not add up to
    # the pool total, are rejected with invalid input.
    counts, mean_pmf_included_n_reps, included_n_reps = _bootstrap_test_counts()

    intervals = {}
    for mode in (None, "divergence_symmetric", "divergence_pairwise_k2"):
        ci = np.array([[1.0, 1.0], [0.0, 0.0]], dtype=np.float64, order='F')
        kwargs = {} if mode is None else {"divergence_mode": mode}
        bootstrap_histogram(20, counts, mean_pmf_included_n_reps, included_n_reps, ci, random_seed=3, **kwargs)
        assert ci.dtype == np.float64 and ci.shape == (2, 2), f"{mode}: dtype/shape"
        assert np.all(np.isfinite(ci)) and np.all(ci[0, :] <= ci[1, :]), f"{mode}: lower <= upper"
        intervals[mode] = ci
    np.testing.assert_array_equal(intervals[None], intervals["divergence_pairwise_k2"])
    np.testing.assert_array_equal(intervals["divergence_pairwise_k2"][:, 0], intervals["divergence_pairwise_k2"][:, 1])

    def unknown_mode():
        ci = np.full((2, 2), 0.5, dtype=np.float64, order='F')
        bootstrap_histogram(3, counts, mean_pmf_included_n_reps, included_n_reps, ci, divergence_mode="no_such_mode")

    assert_error(unknown_mode, "expected an unknown divergence_mode to be rejected before Fortran")

    bad_counts = counts.copy(order='F')
    bad_counts[0, 0, 0] = 0

    def counts_not_adding_up():
        ci = np.full((2, 2), 0.5, dtype=np.float64, order='F')
        bootstrap_histogram(3, bad_counts, mean_pmf_included_n_reps, included_n_reps, ci)

    assert_error(counts_not_adding_up, "expected ERR_INVALID_INPUT for per-study counts not adding up",
                 ERR_INVALID_INPUT)

    def pool_total_mismatch():
        ci = np.full((2, 2), 0.5, dtype=np.float64, order='F')
        bootstrap_histogram(3, counts, np.array([10, 9], dtype=np.int32), included_n_reps, ci)

    assert_error(pool_total_mismatch, "expected ERR_INVALID_INPUT for a pool total that is not the studies' sum",
                 ERR_INVALID_INPUT)


def test_calc_js_comp_test_candidate_bounds():
    # The bounds of the grid of test_generate_js_comp_test_candidates (8742 genes): the first
    # n_points 374, and floor(8742/(0.25*200)) = 174 neighbors at the floor; with
    # grid_min_points=300 the neighbor bound is floor(8742/(0.25*300)) = 116, and with
    # grid_points_factor=8 the first n_points is ceil(8*sqrt(8742)) = 748.
    bounds = calc_js_comp_test_candidate_bounds(8742)
    assert bounds["max_n_points_candidate"] == 374, \
        f"expected max_n_points_candidate=374, got {bounds['max_n_points_candidate']}"
    assert bounds["max_n_neighbors_candidate"] == 174, \
        f"expected max_n_neighbors_candidate=174, got {bounds['max_n_neighbors_candidate']}"

    candidates = generate_js_comp_test_candidates(8742)
    assert bounds["max_n_neighbors_candidate"] >= int(np.max(candidates[1, :])), \
        "max_n_neighbors_candidate must be a safe upper bound on the grid's n_neighbors"

    floor_300 = calc_js_comp_test_candidate_bounds(8742, grid_min_points=300)
    assert (floor_300["max_n_points_candidate"], floor_300["max_n_neighbors_candidate"]) == (374, 116), \
        f"grid_min_points=300: got {floor_300}"
    factor_8 = calc_js_comp_test_candidate_bounds(8742, grid_points_factor=8.0)
    assert factor_8["max_n_points_candidate"] == 748, f"grid_points_factor=8: got {factor_8}"

    assert_error(lambda: calc_js_comp_test_candidate_bounds(0),
                 "expected ERR_INVALID_INPUT for max_n_genes_all_studies=0", ERR_INVALID_INPUT)
def test_gather_pooled_neighborhood_residuals():
    # Call-ability and return type/shape only, per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1) -- numerical correctness is the Fortran suite's job
    # (mod_test_data_integration_js_comp_test.F90's own test_gather_pooled_residuals_* tests).
    # max_n_reps_all_studies/max_n_genes_all_studies/n_neighbors/n_studies must all auto-derive
    # from residuals'/neighborhood_indices_point's own shapes, per calc_work_arr_paralog_subsets_size's
    # precedent -- not asked of the caller.
    max_n_reps_all_studies, max_n_genes_all_studies, n_neighbors, n_studies = 2, 3, 2, 2
    residuals = np.arange(max_n_reps_all_studies*max_n_genes_all_studies*n_studies, dtype=np.float64).reshape(
        (max_n_reps_all_studies, max_n_genes_all_studies, n_studies), order='F')
    neighborhood_indices_point = np.array([[1, 3], [2, 1]], dtype=np.int32)  # (n_neighbors, n_studies)

    pooled_residuals = gather_pooled_neighborhood_residuals(residuals, neighborhood_indices_point)

    assert isinstance(pooled_residuals, np.ndarray), f"expected an ndarray, got {type(pooled_residuals)}"
    assert pooled_residuals.dtype == np.float64, f"expected float64, got {pooled_residuals.dtype}"
    assert pooled_residuals.shape == (max_n_reps_all_studies*n_neighbors*n_studies,), \
        f"expected shape ({max_n_reps_all_studies*n_neighbors*n_studies},), got {pooled_residuals.shape}"

    # An out-of-range gene index must raise, confirming the wrapper's gene-index bounds check is wired through.
    bad_indices = np.array([[1, max_n_genes_all_studies + 1], [2, 1]], dtype=np.int32)
    assert_error(lambda: gather_pooled_neighborhood_residuals(residuals, bad_indices),
                 "expected ERR_INVALID_INPUT for an out-of-range gene index", ERR_INVALID_INPUT)


def test_calc_js_comp_test_n_top_k_jsds():
    # ============================================================
    # Test 1 -- default 2.5% significance level (test_calc_js_comp_test_n_top_k_jsds_default_hand_computed):
    # n_bootstraps=1000 -> n_top_k = max(1, floor(0.025*1000)) = 25.
    # ============================================================
    assert calc_js_comp_test_n_top_k_jsds(1000) == 25, "Test 1 failed: expected n_top_k=25"

    # ============================================================
    # Test 2 -- explicit significance level (test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level):
    # n_bootstraps=200, significance=5.0 -> n_top_k = max(1, floor(0.05*200)) = 10.
    # ============================================================
    assert calc_js_comp_test_n_top_k_jsds(200, two_sided_bootstrapping_significance_level=5.0) == 10, \
        "Test 2 failed: expected n_top_k=10"

    # ============================================================
    # Test 3 -- clamped to at least one (test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one):
    # n_bootstraps=10 -> floor(0.025*10)=0, must clamp up to 1.
    # ============================================================
    assert calc_js_comp_test_n_top_k_jsds(10) == 1, "Test 3 failed: expected n_top_k=1"

    # The routine validates its own arguments (test_calc_js_comp_test_n_top_k_jsds_validation).
    assert_error(lambda: calc_js_comp_test_n_top_k_jsds(0),
                 "expected ERR_INVALID_INPUT for n_bootstraps=0", ERR_INVALID_INPUT)
    assert_error(lambda: calc_js_comp_test_n_top_k_jsds(100, two_sided_bootstrapping_significance_level=100.5),
                 "expected ERR_INVALID_INPUT for a significance level above 100", ERR_INVALID_INPUT)


def test_run_js_comp_test_two_studies_hand_traceable():
    # Call-ability/shape check only (Fortran_Coding_Guides.pdf Sec 17.1) -- the same fixture as
    # the Fortran suite's own test_run_js_comp_test_two_studies_hand_traceable, which is where the
    # exact hand-derived closed-form JSD assertions live. Issue #187 removed the mandatory scalar
    # `n_bins` input (the bin count is now decided per reference point by an internal occupancy
    # search) and added `n_bins_per_point`/`max_n_bins_per_point` plus several per-point
    # diagnostics; `pmfs`/`counts`/`mean_pmf`/`mean_pmf_counts` are now always sized to the fixed
    # 256-bin ceiling (MAX_N_BINS) in their second axis, of which only the leading
    # `max_n_bins_per_point` bins are meaningful -- a caller must slice
    # `[:, :max_n_bins_per_point, ...]` themselves.
    gene_means = np.array([[1.0, 1.0], [5.0, 5.0]], dtype=np.float64, order='F')

    residuals = np.full((2, 2, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 0, 1] = [-3.0, 3.0]

    x_star = np.array([1.0], dtype=np.float64)

    # min_residuals_per_bin=1 (its default is 10, which this tiny 4-residual fixture could never
    # satisfy) so the occupancy search actually succeeds, matching the Fortran fixture's own
    # override -- exercised here for call-ability, not to reproduce that test's exact numbers.
    result = run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                               residuals=residuals, x_star=x_star, min_residuals_per_bin=1)

    n_points, n_studies = 1, 2
    assert result["neighborhood_indices"].shape == (1, n_points, n_studies)
    assert result["neighborhood_range"].shape == (2, n_points, n_studies)
    assert result["n_bins_per_point"].shape == (n_points,)
    assert result["shared_residual_range_low"].shape == (n_points,)
    assert result["shared_residual_range_high"].shape == (n_points,)
    assert isinstance(result["max_n_bins_per_point"], (int, np.integer))
    assert result["occupancy_failed"].shape == (n_points,)
    assert result["n_pooled_residuals"].shape == (n_points,)
    assert result["min_bin_occupancy"].shape == (n_points,)
    assert result["mean_bin_occupancy"].shape == (n_points,)
    assert result["max_bin_occupancy"].shape == (n_points,)
    assert result["sturges_bins"].shape == (n_points,)
    assert result["fd_bins"].shape == (n_points,)
    assert result["pmfs"].shape == (n_points, 256, n_studies)
    assert result["counts"].shape == (n_points, 256, n_studies)
    assert result["included_n_reps"].shape == (n_points, n_studies)
    assert result["mean_pmf"].shape == (n_points, 256)
    assert result["mean_pmf_counts"].shape == (n_points, 256)
    assert result["mean_pmf_included_n_reps"].shape == (n_points,)
    assert result["js_divergences"].shape == (n_points, n_studies)
    assert result["weights"].shape == (n_points, n_studies)
    assert result["global_js_divergence"].shape == (n_studies,)
    assert "p_values" not in result, "the final run has no permutation test (see run_js_comp_test_permutation)"

    # A caller must be able to slice down to the meaningful leading bins.
    max_n_bins = result["max_n_bins_per_point"]
    assert result["pmfs"][:, :max_n_bins, ...].shape == (n_points, max_n_bins, n_studies)

    assert list(result["neighborhood_indices"][:, 0, 0]) == [1], "study 1 neighbor should be gene 1"
    assert list(result["neighborhood_indices"][:, 0, 1]) == [1], "study 2 neighbor should be gene 1"

    # Two studies with the default divergence_mode (pairwise): both studies get the same value.
    assert result["global_js_divergence"][0] == result["global_js_divergence"][1], \
        "pairwise default: both studies share one global JSD"

    # bin_count_mode: every mode string is accepted (type/shape only; the bin counts themselves
    # are the Fortran suite's job), an unknown one is rejected by the C layer.
    for mode in BIN_COUNT_MODES:
        result_mode = run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                       residuals=residuals, x_star=x_star,
                                       min_residuals_per_bin=1, bin_count_mode=mode)
        assert result_mode["n_bins_per_point"].shape == (n_points,), f"{mode}: n_bins_per_point shape"
        assert result_mode["occupancy_failed"].shape == (n_points,), f"{mode}: occupancy_failed shape"
        assert result_mode["occupancy_failed"].dtype == np.bool_, f"{mode}: occupancy_failed dtype"
        assert result_mode["pmfs"].shape == (n_points, 256, n_studies), f"{mode}: pmfs shape"
        assert result_mode["global_js_divergence"].shape == (n_studies,), f"{mode}: global_js_divergence shape"
    assert_error(lambda: run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                          residuals=residuals, x_star=x_star,
                                          bin_count_mode="nonsense"),
                 "expected an unknown bin_count_mode string to be rejected before Fortran")

    # divergence_mode: both mode strings are accepted (type/shape; the values are the Fortran
    # suite's job), omitting it equals the default "divergence_pairwise_k2" exactly, and an unknown
    # string is rejected before Fortran.
    for mode in ("divergence_symmetric", "divergence_pairwise_k2"):
        result_mode = run_js_comp_test(n_neighbors=1, gene_means=gene_means, residuals=residuals, x_star=x_star,
                                       min_residuals_per_bin=1, divergence_mode=mode)
        assert result_mode["global_js_divergence"].dtype == np.float64, f"{mode}: dtype"
        assert result_mode["global_js_divergence"].shape == (n_studies,), f"{mode}: shape"
        assert result_mode["js_divergences"].shape == (n_points, n_studies), f"{mode}: js shape"
        if mode == "divergence_pairwise_k2":
            np.testing.assert_array_equal(result_mode["global_js_divergence"], result["global_js_divergence"])
    assert_error(lambda: run_js_comp_test(n_neighbors=1, gene_means=gene_means, residuals=residuals, x_star=x_star,
                                          min_residuals_per_bin=1, divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")


def test_run_js_comp_test_expert_takes_the_callers_permutations():
    # run_js_comp_test sorts each study's gene means itself; run_js_comp_test_expert takes that
    # order from the caller (1-based, one column per study). Fixture 1, no ties: the expert tier
    # with the ascending order (np.argsort + 1, the only ascending order without ties) gives exactly
    # what the plain call gives, every output. Fixture 2: study 1's genes 1 and 2 tie at 1.0 and
    # x_star = 0.5 lies below every mean, so with one neighbor study 1's neighborhood is the first
    # gene of the caller's order: [1, 2, 3] takes gene 1, [2, 1, 3] gene 2
    # (test_run_js_comp_test_expert_uses_caller_tie_order in the Fortran suite).
    gene_means = np.array([[1.0, 1.0], [5.0, 5.0]], dtype=np.float64, order='F')
    residuals = np.full((2, 2, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 0, 1] = [-3.0, 3.0]
    x_star = np.array([1.0], dtype=np.float64)
    options = dict(min_residuals_per_bin=1)

    plain = run_js_comp_test(n_neighbors=1, gene_means=gene_means, residuals=residuals, x_star=x_star, **options)
    ascending = np.asfortranarray(np.argsort(gene_means, axis=0, kind='stable') + 1, dtype=np.int32)
    expert = run_js_comp_test_expert(n_neighbors=1, gene_means=gene_means, gene_means_perms=ascending,
                                     residuals=residuals, x_star=x_star, **options)
    assert set(expert) == set(plain), "both tiers return the same outputs"
    for key, value in plain.items():
        value = np.asarray(value)
        is_real = np.issubdtype(value.dtype, np.floating)
        assert np.array_equal(np.asarray(expert[key]), value, equal_nan=is_real), \
            f"{key}: expert tier with the ascending order differs from the plain call"

    tied_means = np.array([[1.0, 1.0], [1.0, 5.0], [5.0, 9.0]], dtype=np.float64, order='F')
    tied_residuals = np.empty((2, 3, 2), dtype=np.float64, order='F')
    tied_residuals[:, 0, 0] = [-1.0, 1.0]
    tied_residuals[:, 1, 0] = [-3.0, 3.0]
    tied_residuals[:, 2, 0] = [0.5, -0.5]
    tied_residuals[:, 0, 1] = [-2.0, 2.0]
    tied_residuals[:, 1, 1] = [0.25, -0.25]
    tied_residuals[:, 2, 1] = [0.75, -0.75]
    below = np.array([0.5], dtype=np.float64)
    for order, gene in (([1, 2, 3], 1), ([2, 1, 3], 2)):
        perms = np.array([order, [1, 2, 3]], dtype=np.int32).T.copy(order='F')
        result = run_js_comp_test_expert(n_neighbors=1, gene_means=tied_means, gene_means_perms=perms,
                                         residuals=tied_residuals, x_star=below, min_residuals_per_bin=1)
        assert result["neighborhood_indices"][0, 0, 0] == gene, f"order {order}: study 1 should take gene {gene}"
        assert result["neighborhood_indices"][0, 0, 1] == 1, f"order {order}: study 2 should take gene 1"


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


def test_run_js_comp_test_rejects_reversed_residual_range_quantiles():
    # An upper residual-range quantile below the lower one (0.05 < 0.95) is rejected with invalid
    # input instead of collapsing every histogram into one bin
    # (test_run_js_comp_test_rejects_reversed_residual_range_quantiles in the Fortran suite).
    gene_means = np.array([[1.0, 1.0], [5.0, 5.0]], dtype=np.float64, order='F')
    residuals = np.full((2, 2, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 0, 1] = [-3.0, 3.0]
    x_star = np.array([1.0], dtype=np.float64)

    def call():
        return run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                residuals=residuals, x_star=x_star,
                                min_residuals_per_bin=1, lower_residual_range_quantile=0.95,
                                upper_residual_range_quantile=0.05)

    assert_error(call, "expected ERR_INVALID_INPUT for upper_residual_range_quantile below the lower one",
                 ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument == "upper_residual_range_quantile", \
            f"expected the error on upper_residual_range_quantile, got {error.argument!r}"


def test_run_js_comp_test_rejects_nan_x_star():
    # A NaN reference point is rejected with ERR_NAN_INF on x_star, instead of silently taking the
    # lowest-mean genes as its neighborhood (test_run_js_comp_test_rejects_nan_x_star in the
    # Fortran suite).
    gene_means = np.array([[1.0, 1.0], [5.0, 5.0]], dtype=np.float64, order='F')
    residuals = np.full((2, 2, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 0, 1] = [-3.0, 3.0]
    x_star = np.array([1.0, np.nan], dtype=np.float64)

    def call():
        return run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                residuals=residuals, x_star=x_star,
                                min_residuals_per_bin=1)

    assert_error(call, "expected ERR_NAN_INF for a NaN reference point", ERR_NAN_INF)
    try:
        call()
    except ToxError as error:
        assert error.argument == "x_star", f"expected the error on x_star, got {error.argument!r}"


def test_run_js_comp_test_rejects_empty_study():
    # A study whose gene means and residuals are all missing includes no residual at the reference
    # point, so the equal-weight consensus is undefined and the call fails with invalid input, not
    # tied to any one argument (test_run_js_comp_test_empty_study_sets_ierr in the Fortran suite).
    gene_means = np.array([[1.0, np.nan], [5.0, np.nan]], dtype=np.float64, order='F')
    residuals = np.full((2, 2, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 1, 0] = [-3.0, 3.0]
    x_star = np.array([1.0], dtype=np.float64)

    def call():
        return run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                residuals=residuals, x_star=x_star,
                                min_residuals_per_bin=1)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without any non-NaN residual", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


def test_generate_adaptive_js_comp_test_candidates():
    # Call-ability, return type/shape and non-error only -- the hand-derived sequences are the
    # Fortran suite's job (test_adaptive_candidates_*). G=2000, S=2 must not collapse to a single
    # candidate the way the fixed-k grid does at this size.
    candidates = generate_adaptive_js_comp_test_candidates(2000, 2)
    assert isinstance(candidates, np.ndarray), f"expected an ndarray, got {type(candidates)}"
    assert candidates.dtype == np.int32, f"expected int32, got {candidates.dtype}"
    assert candidates.ndim == 2 and candidates.shape[0] == 3, f"expected shape (3, n), got {candidates.shape}"
    assert 8 <= candidates.shape[1] <= 16, f"expected 8..16 candidates, got {candidates.shape[1]}"

    assert_error(lambda: generate_adaptive_js_comp_test_candidates(0, 2),
                 "expected ERR_INVALID_INPUT for max_n_genes_all_studies=0", ERR_INVALID_INPUT)
    assert_error(lambda: generate_adaptive_js_comp_test_candidates(2000, 0),
                 "expected ERR_INVALID_INPUT for n_studies=0", ERR_INVALID_INPUT)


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


def test_construct_adaptive_neighborhoods():
    # Call-ability, return types/shapes and non-error only -- the hand-derived constructions are
    # the Fortran suite's job (test_adaptive_*). Two studies of 6 genes, the second NaN-padded by
    # one gene, 10 replicates each; every output is trimmed to the same number of points.
    rng = np.random.default_rng(217)
    gene_means = rng.uniform(0.0, 10.0, size=(6, 2))
    gene_means[5, 1] = np.nan
    residuals = rng.normal(0.0, 1.0, size=(10, 6, 2))
    residuals[:, 5, 1] = np.nan
    result = construct_adaptive_neighborhoods(gene_means, residuals, 2, 1, 4)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    n_points = result["x_star"].shape[0]
    assert 1 <= n_points <= 12, f"expected 1..G*S points, got {n_points}"
    assert result["pooled_neighborhood_range"].shape == (2, n_points)
    assert result["n_neighbors_per_point"].shape == (2, n_points)
    for key in ("stop_reason", "neighborhood_dispersion", "neighborhood_mad"):
        assert result[key].shape == (n_points,), f"{key}: expected ({n_points},), got {result[key].shape}"
    assert result["stop_reason"].dtype == np.int32
    stop_codes = (STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_RESIDUAL_CAP,
                  STAT_ADAPTIVE_STOP_EXHAUSTED, STAT_ADAPTIVE_STOP_ZERO_DISPERSION, STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS)
    assert np.all(np.isin(result["stop_reason"], stop_codes)), f"unexpected stop codes {result['stop_reason']}"
    assert isinstance(result["construction_status"], int) and result["construction_status"] in (
        ERR_OK, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS, STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD,
        STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS)
    assert isinstance(result["max_n_neighbors"], int) and result["max_n_neighbors"] >= 1
    # structural: the per-study counts of a neighborhood partition its pooled range
    lengths = result["pooled_neighborhood_range"][1] - result["pooled_neighborhood_range"][0] + 1
    np.testing.assert_array_equal(result["n_neighbors_per_point"].sum(axis=0), lengths)

    optional = construct_adaptive_neighborhoods(gene_means, residuals, 2, 1, 4, tau=0.5, mad_distance_factor=0.5,
                                                max_pooled_residuals=60, min_study_neighbors=1)
    assert optional["x_star"].shape[0] >= 1

    assert_error(lambda: construct_adaptive_neighborhoods(gene_means, residuals, 3, 1, 2),
                 "expected ERR_INVALID_INPUT for k_max < k_start", ERR_INVALID_INPUT)


def test_run_js_comp_test_adaptive():
    # Call-ability, return types/shapes and non-error only -- the hand-derived values and the
    # fixed-k equivalence are the Fortran suite's job (test_run_adaptive_*). construct first, then
    # run on its trimmed pooled ranges, as a caller does. Three interleaved studies of 8 genes,
    # the third NaN-padded by one gene, 6 replicates each.
    rng = np.random.default_rng(2170)
    n_genes, n_studies = 8, 3
    gene_means = np.array([[g + 0.3 * s for s in range(n_studies)] for g in range(n_genes)], dtype=np.float64)
    gene_means[7, 2] = np.nan
    residuals = rng.normal(0.0, 1.0, size=(6, n_genes, n_studies))
    residuals[:, 7, 2] = np.nan
    construction = construct_adaptive_neighborhoods(gene_means, residuals, 6, 3, 12)
    assert construction["construction_status"] == ERR_OK, "expected a construction without empty studies"
    ranges = construction["pooled_neighborhood_range"]
    n_points = ranges.shape[1]

    result = run_js_comp_test_adaptive(gene_means, residuals, ranges, min_residuals_per_bin=2, m_min=2, m_max=8)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    assert result["n_neighbors_per_point"].shape == (n_studies, n_points)
    np.testing.assert_array_equal(result["n_neighbors_per_point"], construction["n_neighbors_per_point"])
    for key in ("n_bins_per_point", "shared_residual_range_low", "shared_residual_range_high", "occupancy_failed",
                "n_pooled_residuals", "min_bin_occupancy", "mean_bin_occupancy", "max_bin_occupancy",
                "sturges_bins", "fd_bins", "mean_pmf_included_n_reps"):
        assert result[key].shape == (n_points,), f"{key}: expected ({n_points},), got {result[key].shape}"
    assert isinstance(result["max_n_bins_per_point"], (int, np.integer))
    assert result["pmfs"].shape == (n_points, 256, n_studies)
    assert result["counts"].shape == (n_points, 256, n_studies)
    assert result["mean_pmf"].shape == (n_points, 256)
    assert result["mean_pmf_counts"].shape == (n_points, 256)
    for key in ("included_n_reps", "js_divergences", "weights"):
        assert result[key].shape == (n_points, n_studies), f"{key}: wrong shape {result[key].shape}"
    assert result["global_js_divergence"].shape == (n_studies,)
    assert "p_values" not in result, "the final run has no permutation test (see run_js_comp_test_adaptive_permutation)"
    assert np.all(np.isfinite(result["global_js_divergence"]))

    # divergence_mode reaches Fortran: on the first two studies (with three or more both modes
    # coincide) the symmetric mode gives each study its own JSD against the consensus, the pairwise
    # mode one value shared by both, and omitting the mode equals the pairwise mode.
    gene_means_two = np.asfortranarray(gene_means[:, :2])
    residuals_two = np.asfortranarray(residuals[:, :, :2])
    construction_two = construct_adaptive_neighborhoods(gene_means_two, residuals_two, 6, 3, 12)
    assert construction_two["construction_status"] == ERR_OK, "two studies: expected a construction"
    ranges_two = construction_two["pooled_neighborhood_range"]
    by_mode = {mode: run_js_comp_test_adaptive(gene_means_two, residuals_two, ranges_two, min_residuals_per_bin=2,
                                               m_min=2, m_max=8, **({} if mode is None else {"divergence_mode": mode}))
               ["global_js_divergence"]
               for mode in (None, "divergence_symmetric", "divergence_pairwise_k2")}
    _assert_two_study_divergence_modes(by_mode["divergence_symmetric"], by_mode["divergence_pairwise_k2"],
                                       "run_js_comp_test_adaptive")
    np.testing.assert_array_equal(by_mode[None], by_mode["divergence_pairwise_k2"])
    assert_error(lambda: run_js_comp_test_adaptive(gene_means, residuals, ranges, divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")

    # bin_count_mode: every mode string is accepted (type/shape only), an unknown one rejected.
    for mode in BIN_COUNT_MODES:
        result_mode = run_js_comp_test_adaptive(gene_means, residuals, ranges,
                                                min_residuals_per_bin=2, m_min=2, m_max=8, bin_count_mode=mode)
        assert result_mode["n_bins_per_point"].shape == (n_points,), f"{mode}: n_bins_per_point shape"
        assert result_mode["occupancy_failed"].shape == (n_points,), f"{mode}: occupancy_failed shape"
        assert result_mode["occupancy_failed"].dtype == np.bool_, f"{mode}: occupancy_failed dtype"
        assert np.all((result_mode["n_bins_per_point"] >= 2) & (result_mode["n_bins_per_point"] <= 8)), \
            f"{mode}: bin counts within [m_min, m_max]"
        assert result_mode["global_js_divergence"].shape == (n_studies,), f"{mode}: global_js_divergence shape"
    assert_error(lambda: run_js_comp_test_adaptive(gene_means, residuals, ranges,
                                                   bin_count_mode="nonsense"),
                 "expected an unknown bin_count_mode string to be rejected before Fortran")

    reversed_ranges = ranges.copy()
    reversed_ranges[:, 0] = [2, 1]
    assert_error(lambda: run_js_comp_test_adaptive(gene_means, residuals, reversed_ranges),
                 "expected ERR_INVALID_INPUT for a reversed pooled range", ERR_INVALID_INPUT)


def test_run_js_comp_test_adaptive_rejects_empty_study():
    # Study 2 has valid gene means, so both pooled ranges hold one of its genes, but all its
    # residuals are missing: it includes no residual at either reference point, so the
    # equal-weight consensus is undefined and the call fails with invalid input, not tied to any
    # one argument (test_run_adaptive_nan_residuals_only_study_sets_ierr in the Fortran suite).
    gene_means = np.array([[0.0, 1.0], [2.0, 3.0], [4.0, np.nan]], dtype=np.float64, order='F')
    residuals = np.full((2, 3, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 1, 0] = [0.5, np.nan]
    residuals[:, 2, 0] = [-0.5, 0.5]
    ranges = np.array([[1, 4], [3, 5]], dtype=np.int32, order='F')

    def call():
        return run_js_comp_test_adaptive(gene_means, residuals, ranges, min_residuals_per_bin=1)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without any non-NaN residual", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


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


def _assert_two_study_divergence_modes(symmetric, pairwise, label):
    """Two studies: the symmetric divergence gives the two studies different values, the pairwise
    one a single shared value, and the two modes differ -- so a mode dropped by the binding fails."""
    assert symmetric.shape == (2,) and pairwise.shape == (2,), f"{label}: one value per study"
    assert symmetric[0] != symmetric[1], f"{label}: symmetric, the two studies differ"
    assert pairwise[0] == pairwise[1], f"{label}: pairwise, one shared value"
    assert symmetric[0] != pairwise[0], f"{label}: the two modes give different values"


def _label_test_expression():
    # Three studies of 5, 4 and 4 samples (the last slot of studies 2 and 3 is NaN padding),
    # 300 genes spread over the expression range, as the Fortran suite's fixtures.
    rng = np.random.default_rng(9001)
    n_genes, n_reps = 300, (5, 4, 4)
    expression = np.full((5, n_genes, 3), np.nan, dtype=np.float64, order='F')
    centres = 2.0 + 6.0 * np.arange(n_genes) / (n_genes - 1)
    for study, reps in enumerate(n_reps):
        expression[:reps, :, study] = centres[None, :] + rng.normal(0.0, 0.5, size=(reps, n_genes))
    return expression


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


def test_run_js_comp_test_on_sample_assignment():
    # Call-ability and return types/shapes only; the identity/swap equalities are the Fortran
    # suite's job (test_knn_identity_matches_plain_pipeline and the swap tests).
    expression = _label_test_expression()
    assignment = np.array([2, 1] + list(range(3, 14)), dtype=np.int32)
    result = run_js_comp_test_on_sample_assignment(expression, assignment, 10, 30)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    assert result["global_js_divergence"].shape == (3,)
    assert np.all(np.isfinite(result["global_js_divergence"]))
    assert isinstance(result["used_n_points"], (int, np.integer))
    assert isinstance(result["used_n_neighbors"], (int, np.integer))

    repeated = assignment.copy()
    repeated[1] = repeated[0]
    assert_error(lambda: run_js_comp_test_on_sample_assignment(expression, repeated, 10, 30),
                 "expected ERR_INVALID_INPUT for an assignment that is not a permutation", ERR_INVALID_INPUT)

    # divergence_mode reaches Fortran: the first two studies (9 samples), see
    # _assert_two_study_divergence_modes.
    two_studies = np.asfortranarray(expression[:, :, :2])
    identity_two = np.arange(1, 10, dtype=np.int32)
    by_mode = {mode: run_js_comp_test_on_sample_assignment(two_studies, identity_two, 10, 30,
                                                           divergence_mode=mode)["global_js_divergence"]
               for mode in ("divergence_symmetric", "divergence_pairwise_k2")}
    _assert_two_study_divergence_modes(by_mode["divergence_symmetric"], by_mode["divergence_pairwise_k2"],
                                       "run_js_comp_test_on_sample_assignment")

    # The grid options reach the rerun search (they only matter with it). G = 300: the default grid
    # is the single candidate (200, 6) (ceiling(4*sqrt(300)) = 70 clamps up to the floor 200); with
    # grid_points_factor 17.32 and grid_min_points 240 it is (300, 4), (240, 5)
    # (ceiling(17.32*sqrt(300)) = 300, 0.8*300 = 240), so the rerun uses another n_points.
    identity = np.arange(1, 14, dtype=np.int32)
    default_rerun = run_js_comp_test_on_sample_assignment(expression, identity, 10, 30, rerun_parameter_search=True,
                                                          n_bootstraps=20)
    assert default_rerun["used_n_points"] == 200, f"default grid: expected 200, got {default_rerun['used_n_points']}"
    optioned_rerun = run_js_comp_test_on_sample_assignment(expression, identity, 10, 30, rerun_parameter_search=True,
                                                           n_bootstraps=20, grid_points_factor=17.32,
                                                           grid_min_points=240)
    assert optioned_rerun["used_n_points"] in (300, 240), \
        f"grid options: expected 300 or 240 points, got {optioned_rerun['used_n_points']}"
    assert_error(lambda: run_js_comp_test_on_sample_assignment(expression, assignment, 10, 30,
                                                               divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")
    assert_error(lambda: run_js_comp_test_on_sample_assignment(expression, assignment, 10, 30,
                                                               neighborhood_size_mode="neighborhood_size_both"),
                 "expected the removed neighborhood_size_mode 'both' to be rejected before Fortran")


def test_run_js_comp_test_adaptive_on_sample_assignment():
    expression = _label_test_expression()
    assignment = np.arange(1, 14, dtype=np.int32)
    result = run_js_comp_test_adaptive_on_sample_assignment(expression, assignment, 30, 10, 90)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    assert result["global_js_divergence"].shape == (3,)
    assert np.all(np.isfinite(result["global_js_divergence"]))
    for key in ("used_k_start", "used_k_step", "used_k_max", "n_points"):
        assert isinstance(result[key], (int, np.integer)), f"{key}: wrong type {type(result[key])}"

    # k_start beyond the data: the construction builds no neighborhood.
    assert_error(lambda: run_js_comp_test_adaptive_on_sample_assignment(expression, assignment, 2000, 10, 2000),
                 "expected ERR_INVALID_INPUT when no neighborhood is built", ERR_INVALID_INPUT)
    assert_error(lambda: run_js_comp_test_adaptive_on_sample_assignment(expression, assignment, 30, 10, 90,
                                                                        divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")
    two_studies = np.asfortranarray(expression[:, :, :2])
    identity_two = np.arange(1, 10, dtype=np.int32)
    by_mode = {mode: run_js_comp_test_adaptive_on_sample_assignment(two_studies, identity_two, 30, 10, 90,
                                                                    divergence_mode=mode)["global_js_divergence"]
               for mode in ("divergence_symmetric", "divergence_pairwise_k2")}
    _assert_two_study_divergence_modes(by_mode["divergence_symmetric"], by_mode["divergence_pairwise_k2"],
                                       "run_js_comp_test_adaptive_on_sample_assignment")
    # min_study_neighbors above every study's share of a neighborhood: construction status not ok.
    assert_error(lambda: run_js_comp_test_adaptive_on_sample_assignment(expression, assignment, 30, 10, 90,
                                                                        min_study_neighbors=1000),
                 "expected ERR_INVALID_INPUT when the construction status is not ok", ERR_INVALID_INPUT)


def test_run_js_comp_test_permutation():
    expression = _label_test_expression()
    n_permutations = 4
    result = run_js_comp_test_permutation(expression, 10, 30, n_permutations, random_seed=3)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    assert result["global_js_divergence_observed"].shape == (3,)
    assert result["p_values"].shape == (3,)
    assert result["jsd_null"].shape == (n_permutations, 3)
    assert isinstance(result["n_failed_permutations"], (int, np.integer))
    assert np.all((result["p_values"] > 0.0) & (result["p_values"] <= 1.0))

    assert_error(lambda: run_js_comp_test_permutation(expression, 10, 30, 0),
                 "expected ERR_INVALID_INPUT for n_permutations = 0", ERR_INVALID_INPUT)
    # divergence_mode reaches Fortran: the observed values on the first two studies.
    two_studies = np.asfortranarray(expression[:, :, :2])
    by_mode = {mode: run_js_comp_test_permutation(two_studies, 10, 30, 1, random_seed=3,
                                                  divergence_mode=mode)["global_js_divergence_observed"]
               for mode in ("divergence_symmetric", "divergence_pairwise_k2")}
    _assert_two_study_divergence_modes(by_mode["divergence_symmetric"], by_mode["divergence_pairwise_k2"],
                                       "run_js_comp_test_permutation")
    # The grid options reach the rerun search: the observed values equal the rerun on the identity
    # with the same options (whose n_points is checked in test_run_js_comp_test_on_sample_assignment)
    # and differ from the default grid's.
    identity = np.arange(1, 14, dtype=np.int32)
    optioned = run_js_comp_test_permutation(expression, 10, 30, 1, random_seed=3, rerun_parameter_search=True,
                                            n_bootstraps=20, grid_points_factor=17.32, grid_min_points=240)
    optioned_identity = run_js_comp_test_on_sample_assignment(expression, identity, 10, 30,
                                                              rerun_parameter_search=True, n_bootstraps=20,
                                                              grid_points_factor=17.32, grid_min_points=240)
    default_identity = run_js_comp_test_on_sample_assignment(expression, identity, 10, 30,
                                                             rerun_parameter_search=True, n_bootstraps=20)
    np.testing.assert_array_equal(optioned["global_js_divergence_observed"], optioned_identity["global_js_divergence"])
    assert not np.array_equal(optioned["global_js_divergence_observed"], default_identity["global_js_divergence"]), \
        "grid options: another observed value than the default grid's"
    assert_error(lambda: run_js_comp_test_permutation(expression, 10, 30, n_permutations, divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")


def test_run_js_comp_test_adaptive_permutation():
    expression = _label_test_expression()
    n_permutations = 3
    result = run_js_comp_test_adaptive_permutation(expression, 30, 10, 90, n_permutations, random_seed=3)
    assert isinstance(result, dict), f"expected a dict, got {type(result)}"
    assert result["global_js_divergence_observed"].shape == (3,)
    assert result["p_values"].shape == (3,)
    assert result["jsd_null"].shape == (n_permutations, 3)
    assert isinstance(result["n_failed_permutations"], (int, np.integer))

    assert_error(lambda: run_js_comp_test_adaptive_permutation(expression, 30, 10, 90, 0),
                 "expected ERR_INVALID_INPUT for n_permutations = 0", ERR_INVALID_INPUT)
    two_studies = np.asfortranarray(expression[:, :, :2])
    by_mode = {mode: run_js_comp_test_adaptive_permutation(two_studies, 30, 10, 90, 1, random_seed=3,
                                                           divergence_mode=mode)["global_js_divergence_observed"]
               for mode in ("divergence_symmetric", "divergence_pairwise_k2")}
    _assert_two_study_divergence_modes(by_mode["divergence_symmetric"], by_mode["divergence_pairwise_k2"],
                                       "run_js_comp_test_adaptive_permutation")
    assert_error(lambda: run_js_comp_test_adaptive_permutation(expression, 30, 10, 90, n_permutations,
                                                               divergence_mode="nonsense"),
                 "expected an unknown divergence_mode string to be rejected before Fortran")


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

"""
Python binding tests for `estimate_bin_count`, `determine_bin_count_occupancy` and `determine_bin_count_stone` (module `tox_data_integration_js_comp_test_binning`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_tox_data_integration_js_comp_test_binning/`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    estimate_bin_count, estimate_bin_count_expert, determine_bin_count_occupancy,
    determine_bin_count_occupancy_expert, determine_bin_count_stone,
    determine_bin_count_stone_expert,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT,
)


def test_estimate_bin_count():
    # NOTE: estimate_bin_count/estimate_bin_count_expert now return a dict with keys n_bins,
    # sturges_bins and fd_bins (Issue #187 checkpoint 1). Per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1), this suite only checks call-ability, return
    # type/shape, and the n_bins == max(sturges_bins, fd_bins) structural invariant --
    # individual numerical correctness of sturges_bins/fd_bins is the Fortran suite's job
    # (test/mod_test_tox_data_integration_js_comp_test_binning/).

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
    # (test/mod_test_tox_data_integration_js_comp_test_binning/'s own 9 enumerated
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


def test_determine_bin_count_stone():
    # Call-ability and return type/shape only, per this project's testing philosophy
    # (Fortran_Coding_Guides.pdf Sec 17.1) -- the numerics of Stone's rule (Theorem 2 by hand,
    # brute-force leave-one-out, ties, floor, failure paths) are the Fortran suite's job
    # (test/mod_test_tox_data_integration_js_comp_test_binning/'s own test_stone_* tests).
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


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

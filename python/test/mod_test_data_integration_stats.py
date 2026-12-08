"""
Python test suite for data integration stats functions (the K-study GSL permutation test) in
tensoromics. Uses tensor_omics.py wrapper function (mirrors Fortran test suite).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    ToxError, gjct_permutation_test, bootstrap_histogram, calc_js_comp_test_n_top_k_jsds,
)
from tensor_omics.error_handling import ERR_INVALID_INPUT

TOL = 1e-12


def test_gjct_permutation_test_basic():
    """Both p-value arrays must have one entry per study and land in (0, 1] for a simple
    2-study, 2-point scenario (the Laplace correction keeps them above 0)."""
    n_bins, n_points, n_studies, n_permutations = 3, 2, 2, 20

    mean_pmf_counts = np.zeros((n_points, n_bins), dtype=np.int32, order="F")
    mean_pmf_counts[0, :] = [5, 3, 2]
    mean_pmf_counts[1, :] = [2, 2, 6]
    mean_pmf_included_n_reps = np.array([10, 10], dtype=np.int32)
    included_n_reps = np.zeros((n_points, n_studies), dtype=np.int32, order="F")
    included_n_reps[:, 0] = [4, 4]
    included_n_reps[:, 1] = [6, 6]
    mean_pmf = mean_pmf_counts.astype(np.float64) / 10.0
    global_jsd_observed = np.array([0.3, 0.3], dtype=np.float64)

    result = gjct_permutation_test(
        n_permutations, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
        included_n_reps, global_jsd_observed, random_seed=123
    )

    for key in ("p_values", "p_values_observed_consensus"):
        p_values = result[key]
        assert len(p_values) == n_studies, key
        assert np.all(p_values > 0.0) and np.all(p_values <= 1.0), key


def test_gjct_permutation_test_zero_permutations_gives_nan_p_values():
    """n_permutations=0 skips the test: both p-value arrays are NaN ("not computed"), not 0.0 --
    mirrors the Fortran test of the same name (test/mod_test_data_integration.F90)."""
    n_bins, n_points, n_studies = 3, 2, 2

    mean_pmf_counts = np.zeros((n_points, n_bins), dtype=np.int32, order="F")
    mean_pmf_counts[0, :] = [5, 3, 2]
    mean_pmf_counts[1, :] = [2, 2, 6]
    mean_pmf_included_n_reps = np.array([10, 10], dtype=np.int32)
    included_n_reps = np.zeros((n_points, n_studies), dtype=np.int32, order="F")
    included_n_reps[:, 0] = [4, 4]
    included_n_reps[:, 1] = [6, 6]
    mean_pmf = mean_pmf_counts.astype(np.float64) / 10.0
    global_jsd_observed = np.array([0.3, 0.3], dtype=np.float64)

    result = gjct_permutation_test(
        0, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
        included_n_reps, global_jsd_observed, random_seed=123
    )

    for key in ("p_values", "p_values_observed_consensus"):
        assert len(result[key]) == n_studies, key
        assert np.all(np.isnan(result[key])), f"{key}: expected NaN for n_permutations=0"


def test_gjct_permutation_test_seeded_reproducibility():
    """Same random_seed twice must give identical p_values and p_values_observed_consensus --
    mirrors the Fortran test of the same name (test/mod_test_data_integration.F90)."""
    n_bins, n_points, n_studies, n_permutations = 3, 2, 2, 20

    mean_pmf_counts = np.zeros((n_points, n_bins), dtype=np.int32, order="F")
    mean_pmf_counts[0, :] = [5, 3, 2]
    mean_pmf_counts[1, :] = [2, 2, 6]
    mean_pmf_included_n_reps = np.array([10, 10], dtype=np.int32)
    included_n_reps = np.zeros((n_points, n_studies), dtype=np.int32, order="F")
    included_n_reps[:, 0] = [4, 4]
    included_n_reps[:, 1] = [6, 6]
    mean_pmf = mean_pmf_counts.astype(np.float64) / 10.0
    global_jsd_observed = np.array([0.3, 0.3], dtype=np.float64)

    p_first = gjct_permutation_test(
        n_permutations, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
        included_n_reps, global_jsd_observed, random_seed=123
    )
    p_second = gjct_permutation_test(
        n_permutations, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
        included_n_reps, global_jsd_observed, random_seed=123
    )

    for key in ("p_values", "p_values_observed_consensus"):
        np.testing.assert_allclose(p_first[key], p_second[key], atol=TOL, err_msg=key)


def test_gjct_permutation_test_rejects_draws_larger_than_pool():
    """Per-study draws that do not fit the pooled counts (pool [2, 2], each of two studies drawing
    4) fail with invalid input, not tied to any one argument -- mirrors the Fortran test of the
    same name (test/mod_test_data_integration.F90)."""
    mean_pmf_counts = np.array([[2, 2]], dtype=np.int32, order="F")
    mean_pmf = np.array([[0.5, 0.5]], dtype=np.float64, order="F")
    mean_pmf_included_n_reps = np.array([4], dtype=np.int32)  # consistent pool: only the draws exceed it
    included_n_reps = np.array([[4, 4]], dtype=np.int32, order="F")
    global_jsd_observed = np.array([0.1, 0.1], dtype=np.float64)

    def call():
        gjct_permutation_test(3, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                              included_n_reps, global_jsd_observed, random_seed=7)

    assert_error(call, "expected ERR_INVALID_INPUT for draws larger than the pooled counts", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


def test_gjct_permutation_test_rejects_zero_included_n_reps():
    """Every study needs at least one included residual at every reference point, so a single 0 in
    included_n_reps is rejected on that argument, even where the counts otherwise add up --
    mirrors the Fortran test of the same name (test/mod_test_data_integration.F90)."""
    mean_pmf_counts = np.array([[2, 2]], dtype=np.int32, order="F")
    mean_pmf = np.array([[0.5, 0.5]], dtype=np.float64, order="F")
    mean_pmf_included_n_reps = np.array([4], dtype=np.int32)
    included_n_reps = np.array([[0, 4]], dtype=np.int32, order="F")
    global_jsd_observed = np.array([0.1, 0.1], dtype=np.float64)

    def call():
        gjct_permutation_test(3, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                              included_n_reps, global_jsd_observed, random_seed=7)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument == "included_n_reps", f"expected the error on included_n_reps, got {error.argument!r}"


def test_bootstrap_histogram():
    # ============================================================
    # Test 1 -- same random_seed twice must give bit-for-bit identical confidence_interval
    # (test_bootstrap_histogram_seeded_reproducibility).
    # ============================================================
    mean_pmf_counts = np.array([[5, 3, 2], [2, 2, 6]], dtype=np.int32, order='F')
    mean_pmf_included_n_reps = np.array([10, 10], dtype=np.int32)
    included_n_reps = np.array([[4, 6], [4, 6]], dtype=np.int32, order='F')

    ci_first = np.array([[0.2, 0.3], [0.2, 0.3]], dtype=np.float64, order='F')
    bootstrap_histogram(15, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps, ci_first, random_seed=123)

    ci_second = np.array([[0.2, 0.3], [0.2, 0.3]], dtype=np.float64, order='F')
    bootstrap_histogram(15, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps, ci_second, random_seed=123)

    np.testing.assert_array_almost_equal(ci_first, ci_second, decimal=12)

    # ============================================================
    # Test 2 -- degenerate single-bin histogram: JSD is always exactly 0.0, so seeding the
    # confidence interval at [0.0, 0.0] must leave it collapsed at [0.0, 0.0]
    # (test_bootstrap_histogram_degenerate_single_bin_zero_ci).
    # ============================================================
    mean_pmf_counts_deg = np.array([[10]], dtype=np.int32, order='F')
    mean_pmf_included_n_reps_deg = np.array([10], dtype=np.int32)
    included_n_reps_deg = np.array([[5, 5]], dtype=np.int32, order='F')
    confidence_interval_deg = np.zeros((2, 2), dtype=np.float64, order='F')

    bootstrap_histogram(5, mean_pmf_counts_deg, mean_pmf_included_n_reps_deg, included_n_reps_deg,
                         confidence_interval_deg, random_seed=7)

    np.testing.assert_array_almost_equal(confidence_interval_deg, np.zeros((2, 2)), decimal=12)


def test_bootstrap_histogram_rejects_draws_from_empty_pool():
    # A study drawing from a point whose pool is empty (counts [0, 0], 0 included replicates) fails
    # with invalid input, not tied to any one argument
    # (test_bootstrap_histogram_rejects_draws_from_empty_pool in the Fortran suite).
    mean_pmf_counts = np.array([[0, 0]], dtype=np.int32, order='F')
    mean_pmf_included_n_reps = np.array([0], dtype=np.int32)
    included_n_reps = np.array([[3, 3]], dtype=np.int32, order='F')

    def call():
        confidence_interval = np.zeros((2, 2), dtype=np.float64, order='F')
        bootstrap_histogram(3, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps,
                            confidence_interval, random_seed=7)

    assert_error(call, "expected ERR_INVALID_INPUT for draws from an empty pool", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


def test_bootstrap_histogram_rejects_zero_included_n_reps():
    # Every study needs at least one included residual at every reference point, so a single 0 in
    # included_n_reps is rejected on that argument, even where the counts otherwise add up
    # (test_bootstrap_histogram_rejects_zero_included_n_reps in the Fortran suite).
    mean_pmf_counts = np.array([[2, 2]], dtype=np.int32, order='F')
    mean_pmf_included_n_reps = np.array([4], dtype=np.int32)
    included_n_reps = np.array([[0, 4]], dtype=np.int32, order='F')

    def call():
        confidence_interval = np.full((2, 2), 0.5, dtype=np.float64, order='F')
        bootstrap_histogram(3, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps,
                            confidence_interval, random_seed=7)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument == "included_n_reps", f"expected the error on included_n_reps, got {error.argument!r}"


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


if __name__ == '__main__':
    run_all_tests(globals().values())

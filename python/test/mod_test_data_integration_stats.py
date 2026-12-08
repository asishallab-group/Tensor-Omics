"""
Python binding tests for the data integration stats functions in tensoromics: the bootstrap of the
JS-Comp-Test (`bootstrap_histogram`, in both divergence modes) and its heap-size routine
(`calc_js_comp_test_n_top_k_jsds`). The numbers are checked in the Fortran suite
(test/mod_test_data_integration.F90).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    ToxError, bootstrap_histogram, calc_js_comp_test_n_top_k_jsds,
)
from tensor_omics.error_handling import ERR_INVALID_INPUT

TOL = 1e-12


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


if __name__ == '__main__':
    run_all_tests(globals().values())

"""
Python binding tests for the final runs `run_js_comp_test` and `run_js_comp_test_adaptive` (module `tox_data_integration_js_comp_test_run`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_tox_data_integration_js_comp_test_run/`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    ToxError, construct_adaptive_neighborhoods, run_js_comp_test, run_js_comp_test_expert,
    run_js_comp_test_adaptive,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT, ERR_NAN_INF, ERR_OK,
)

# Every `bin_count_mode` string of run_js_comp_test, run_js_comp_test_adaptive and both
# parameter searches.
BIN_COUNT_MODES = ("bin_count_occupancy", "bin_count_stone_equal", "bin_count_stone_size_weighted",
                   "bin_count_stone_pooled")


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
                               residuals=residuals, x_star=x_star,
                               n_permutations=0, random_seed=1, min_residuals_per_bin=1)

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
    assert result["p_values"].shape == (n_studies,)
    assert result["p_values_observed_consensus"].shape == (n_studies,)

    # A caller must be able to slice down to the meaningful leading bins.
    max_n_bins = result["max_n_bins_per_point"]
    assert result["pmfs"][:, :max_n_bins, ...].shape == (n_points, max_n_bins, n_studies)

    assert list(result["neighborhood_indices"][:, 0, 0]) == [1], "study 1 neighbor should be gene 1"
    assert list(result["neighborhood_indices"][:, 0, 1]) == [1], "study 2 neighbor should be gene 1"

    assert np.all(np.isnan(result["p_values"])), "n_permutations=0 -> p_values are NaN (not computed)"
    assert np.all(np.isnan(result["p_values_observed_consensus"])), \
        "n_permutations=0 -> p_values_observed_consensus are NaN (not computed)"

    # bin_count_mode: every mode string is accepted (type/shape only; the bin counts themselves
    # are the Fortran suite's job), an unknown one is rejected by the C layer.
    for mode in BIN_COUNT_MODES:
        result_mode = run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                       residuals=residuals, x_star=x_star, n_permutations=0, random_seed=1,
                                       min_residuals_per_bin=1, bin_count_mode=mode)
        assert result_mode["n_bins_per_point"].shape == (n_points,), f"{mode}: n_bins_per_point shape"
        assert result_mode["occupancy_failed"].shape == (n_points,), f"{mode}: occupancy_failed shape"
        assert result_mode["occupancy_failed"].dtype == np.bool_, f"{mode}: occupancy_failed dtype"
        assert result_mode["pmfs"].shape == (n_points, 256, n_studies), f"{mode}: pmfs shape"
        assert result_mode["global_js_divergence"].shape == (n_studies,), f"{mode}: global_js_divergence shape"
    assert_error(lambda: run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                                          residuals=residuals, x_star=x_star, n_permutations=0,
                                          bin_count_mode="nonsense"),
                 "expected an unknown bin_count_mode string to be rejected before Fortran")


def test_run_js_comp_test_zero_permutations_gives_nan_p_values():
    # n_permutations=0 skips the permutation test: both p-value arrays are NaN ("not computed"), not
    # 0.0 (which would read as "maximally significant"). The control with permutations gives finite
    # p-values in (0, 1]. Same tiny fixture as test_run_js_comp_test_two_studies_hand_traceable.
    gene_means = np.array([[1.0, 1.0], [5.0, 5.0]], dtype=np.float64, order='F')
    residuals = np.full((2, 2, 2), np.nan, dtype=np.float64, order='F')
    residuals[:, 0, 0] = [-1.0, 1.0]
    residuals[:, 0, 1] = [-3.0, 3.0]
    x_star = np.array([1.0], dtype=np.float64)

    skipped = run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                               residuals=residuals, x_star=x_star, n_permutations=0, random_seed=1,
                               min_residuals_per_bin=1)
    for key in ("p_values", "p_values_observed_consensus"):
        assert np.all(np.isnan(skipped[key])), f"{key}: n_permutations=0 must give NaN"
    assert np.all(np.isfinite(skipped["global_js_divergence"])), "the JSDs are still computed"

    control = run_js_comp_test(n_neighbors=1, gene_means=gene_means,
                               residuals=residuals, x_star=x_star, n_permutations=2, random_seed=1,
                               min_residuals_per_bin=1)
    for key in ("p_values", "p_values_observed_consensus"):
        assert np.all((control[key] > 0.0) & (control[key] <= 1.0)), f"{key}: control expected in (0, 1]"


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
    options = dict(n_permutations=2, random_seed=1, min_residuals_per_bin=1)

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
                                         residuals=tied_residuals, x_star=below, n_permutations=0,
                                         min_residuals_per_bin=1)
        assert result["neighborhood_indices"][0, 0, 0] == gene, f"order {order}: study 1 should take gene {gene}"
        assert result["neighborhood_indices"][0, 0, 1] == 1, f"order {order}: study 2 should take gene 1"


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
                                residuals=residuals, x_star=x_star, n_permutations=0, random_seed=1,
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
                                residuals=residuals, x_star=x_star, n_permutations=0, random_seed=1,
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
                                residuals=residuals, x_star=x_star, n_permutations=0, random_seed=1,
                                min_residuals_per_bin=1)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without any non-NaN residual", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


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

    result = run_js_comp_test_adaptive(gene_means, residuals, ranges, n_permutations=50, random_seed=3,
                                       min_residuals_per_bin=2, m_min=2, m_max=8)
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
    assert result["p_values"].shape == (n_studies,)
    assert result["p_values_observed_consensus"].shape == (n_studies,)
    for key in ("p_values", "p_values_observed_consensus"):
        assert np.all((result[key] > 0.0) & (result[key] <= 1.0)), f"{key}: expected values in (0, 1]"
    assert np.all(np.isfinite(result["global_js_divergence"]))

    # bin_count_mode: every mode string is accepted (type/shape only), an unknown one rejected.
    for mode in BIN_COUNT_MODES:
        result_mode = run_js_comp_test_adaptive(gene_means, residuals, ranges, n_permutations=0,
                                                min_residuals_per_bin=2, m_min=2, m_max=8, bin_count_mode=mode)
        assert result_mode["n_bins_per_point"].shape == (n_points,), f"{mode}: n_bins_per_point shape"
        assert result_mode["occupancy_failed"].shape == (n_points,), f"{mode}: occupancy_failed shape"
        assert result_mode["occupancy_failed"].dtype == np.bool_, f"{mode}: occupancy_failed dtype"
        assert np.all((result_mode["n_bins_per_point"] >= 2) & (result_mode["n_bins_per_point"] <= 8)), \
            f"{mode}: bin counts within [m_min, m_max]"
        assert result_mode["global_js_divergence"].shape == (n_studies,), f"{mode}: global_js_divergence shape"
    assert_error(lambda: run_js_comp_test_adaptive(gene_means, residuals, ranges, n_permutations=0,
                                                   bin_count_mode="nonsense"),
                 "expected an unknown bin_count_mode string to be rejected before Fortran")

    reversed_ranges = ranges.copy()
    reversed_ranges[:, 0] = [2, 1]
    assert_error(lambda: run_js_comp_test_adaptive(gene_means, residuals, reversed_ranges, n_permutations=0),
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
        return run_js_comp_test_adaptive(gene_means, residuals, ranges, n_permutations=0, min_residuals_per_bin=1)

    assert_error(call, "expected ERR_INVALID_INPUT for a study without any non-NaN residual", ERR_INVALID_INPUT)
    try:
        call()
    except ToxError as error:
        assert error.argument is None, f"expected no argument named, got {error.argument!r}"


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

"""
Comprehensive Python test suite for data integration preprocessing functions in tensoromics.
Uses tensor_omics.py wrapper function (mirrors Fortran test suite)
"""
import numpy as np
import sys
import os
from pathlib import Path

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    euclidean_distance, distance_to_centroid, construct_adaptive_neighborhoods,
    gather_pooled_neighborhood_residuals,
)

# Import your functions
from tensor_omics import (
    compute_gene_means,
    compute_residuals,
    pool_means,
    pool_study_means,
    construct_neighborhoods,
    pool_means_expert,
    calc_neighborhood_size,
    construct_neighborhoods,
    construct_neighborhoods_ranged,
    construct_neighborhoods_ranged_expert,
    ToxError,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT, ERR_NAN_INF, ERR_OK, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS,
    STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD,
    STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS, STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX,
    STAT_ADAPTIVE_STOP_RESIDUAL_CAP, STAT_ADAPTIVE_STOP_EXHAUSTED,
    STAT_ADAPTIVE_STOP_ZERO_DISPERSION, STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS,
)


def test_compute_gene_means():
    """Test compute_gene_means function"""

    # Test 1: Basic 3x3 matrix
    expr = np.array([[10, 20, 30],
                     [12, 22, 32],
                     [14, 24, 34]], dtype=np.float64, order='F')

    means = compute_gene_means(expr)

    # Verify calculations
    expected = np.array([12.0, 22.0, 32.0])  # (10+12+14)/3, (20+22+24)/3, (30+32+34)/3
    np.testing.assert_array_almost_equal(means, expected, decimal=10)
    assert means.shape == (3,)

    # Test 2: With NaN values
    expr_with_nan = np.array([[10, 20, np.nan],
                              [12, np.nan, 32],
                              [14, 24, 34]], dtype=np.float64, order='F')

    means_with_nan = compute_gene_means(expr_with_nan)

    # Gene 1: (10+12+14)/3 = 12
    # Gene 2: (20+24)/2 = 22 (NaN excluded)
    # Gene 3: (32+34)/2 = 33 (NaN excluded)
    expected_nan = np.array([12.0, 22.0, 33.0])
    np.testing.assert_array_almost_equal(means_with_nan, expected_nan, decimal=10)



def test_compute_residuals():
    """Test compute_residuals function"""

    expr = np.array([[10, 20, 30],
                     [12, 22, 32],
                     [14, 24, 34]], dtype=np.float64, order='F')

    means = np.array([12.0, 22.0, 32.0], dtype=np.float64, order='F')

    residuals = compute_residuals(expr, means)

    # Verify calculations: residuals = expr - means
    expected = np.array([[10-12, 20-22, 30-32],
                         [12-12, 22-22, 32-32],
                         [14-12, 24-22, 34-32]], dtype=np.float64)

    np.testing.assert_array_almost_equal(residuals, expected, decimal=10)
    assert residuals.shape == (3, 3)

    # Test with NaN values
    expr_nan = np.array([[10, np.nan, 30],
                         [12, 22, np.nan],
                         [np.nan, 24, 34]], dtype=np.float64, order='F')

    means_nan = np.array([11.0, 23.0, 32.0], dtype=np.float64, order='F')

    residuals_nan = compute_residuals(expr_nan, means_nan)

    # Check that residuals at NaN positions are also NaN
    assert np.isnan(residuals_nan[0, 1])
    assert np.isnan(residuals_nan[1, 2])
    assert np.isnan(residuals_nan[2, 0])



def test_pool_means_uses_bare_fraction_level():
    """Test pool_means (the plain, auto-sorting tier) directly.

    Call-ability and shape, plus the case the Fortran test test_pool_means_uses_bare_fraction_level
    (test/mod_test_data_integration.F90) pins exactly: n_points=647 on the sequential pool
    [1.0, ..., 1000.0], where reference point 216 (1-based) lies at rank 334, since the level is
    the bare fraction 216/648.
    """
    pooled_means = np.arange(1, 1001, dtype=np.float64)
    n_points = 647

    result = pool_means(pooled_means, n_points)

    assert result['n_pool'] == 1000
    assert len(result['x_star']) == n_points
    # index 216 (1-based, Fortran) == index 215 (0-based, Python)
    assert abs(result['x_star'][215] - 334.0) < 1e-12


def test_pool_study_means():
    """Test pool_study_means function"""

    # Test 1: Basic pooling
    mean_S1 = np.array([1.0, 3.0, 5.0, 7.0, 9.0], dtype=np.float64, order='F')
    mean_S2 = np.array([2.0, 4.0, 6.0, 8.0, 10.0], dtype=np.float64, order='F')
    n_points = 3

    def pooled(mean_S1, mean_S2, n_points):
        """The expert entry point, given the pooling and sorting the other one does."""
        pool = np.concatenate([mean_S1, mean_S2])
        perm = (np.argsort(pool, kind="mergesort").astype(np.int32) + 1)
        return pool_means_expert(pool, perm, n_points)

    for pool in (pool_study_means, pooled):
        result = pool(mean_S1, mean_S2, n_points)

        # Verify n_pool (no NaN values, so should be 10)
        assert result['n_pool'] == 10

        # Verify x_star has correct length
        assert len(result['x_star']) == n_points

        # Test 2: With NaN values
        mean_S1_nan = np.array([1.0, np.nan, 5.0, 7.0, 9.0], dtype=np.float64, order='F')
        mean_S2_nan = np.array([2.0, 4.0, np.nan, 8.0, 10.0], dtype=np.float64, order='F')

        result_nan = pool(mean_S1_nan, mean_S2_nan, n_points)

        # Should exclude NaN values: 4 from S1 + 4 from S2 = 8
        assert result_nan['n_pool'] == 8



def test_construct_neighborhoods():
    """Test construct_neighborhoods function"""

    # Create test data
    n_points = 3
    x_star = np.array([10.0, 20.0, 30.0], dtype=np.float64, order='F')

    # 5 genes, 2 replicates
    mean_S = np.array([8.0, 12.0, 18.0, 22.0, 28.0], dtype=np.float64, order='F')
    resid_S = np.array([[1.0, -1.0, 2.0, -2.0, 3.0],
                        [-1.0, 1.0, -2.0, 2.0, -3.0]],
                       dtype=np.float64, order='F')

    n_pool = 10
    neighborhood_size = 50  # Explicit size

    expected_n_neighbors = calc_neighborhood_size(n_pool, n_points, mean_S, neighborhood_size)
    result = construct_neighborhoods(x_star, mean_S, resid_S, expected_n_neighbors)

    # Basic assertions
    assert result['neighborhood_residuals'].shape[2] == n_points
    assert result['neighborhood_residuals'].shape[1] == expected_n_neighbors
    assert result['neighborhood_residuals'].shape[0] == 2
    assert result['neighborhood_indices'].shape[1] == n_points
    assert result['neighborhood_indices'].shape[0] == expected_n_neighbors

    # Check that indices are 1-based (from Fortran)
    # Should be >= 1 (valid) or -1 (invalid)
    indices = result['neighborhood_indices']
    assert np.all(indices[indices != -1] >= 1)

    # Test with automatic neighborhood size
    expected_n_neighbors = calc_neighborhood_size(n_pool, n_points, mean_S)
    result_auto = construct_neighborhoods(x_star, mean_S, resid_S, expected_n_neighbors)
    assert result_auto['neighborhood_residuals'].shape[1] == expected_n_neighbors



def test_construct_neighborhoods_ranged_basic():
    """Test construct_neighborhoods_ranged / _expert: basic two-point case, hand-computed
    from a sorted mean_S with no ties."""

    x_star = np.array([2.0, 10.0], dtype=np.float64, order='F')
    mean_S = np.array([1.0, 2.5, 9.0, 10.5, 20.0], dtype=np.float64, order='F')
    mean_S_perm = np.array([1, 2, 3, 4, 5], dtype=np.int32, order='F')  # already ascending, no ties
    n_neighbors = 2

    def plain(x_star, mean_S, mean_S_perm, n_neighbors):
        """The plain entry point sorts mean_S itself; mean_S_perm is unused here."""
        return construct_neighborhoods_ranged(x_star, mean_S, n_neighbors)

    for func in (construct_neighborhoods_ranged_expert, plain):
        result = func(x_star, mean_S, mean_S_perm, n_neighbors)

        # x_star[0]=2.0: distances to [1,2.5,9,10.5,20] are [1,0.5,7,8.5,18] -> nearest are gene 2, then gene 1
        np.testing.assert_array_almost_equal(result['neighborhood_indices'][:, 0], [2, 1], decimal=10)
        np.testing.assert_array_almost_equal(result['neighborhood_range'][:, 0], [1, 2], decimal=10)

        # x_star[1]=10.0: distances to [1,2.5,9,10.5,20] are [9,7.5,1,0.5,10] -> nearest are gene 4, then gene 3
        np.testing.assert_array_almost_equal(result['neighborhood_indices'][:, 1], [4, 3], decimal=10)
        np.testing.assert_array_almost_equal(result['neighborhood_range'][:, 1], [3, 4], decimal=10)



def test_construct_neighborhoods_ranged_tie_extends_range():
    """Three genes tie on the same mean at the boundary of a single-neighbor neighborhood: only
    one of them is picked as the neighbor, but neighborhood_range must still be extended to span
    all three, because a later admissibility gate reasons about the range, not just the picked
    neighbor."""

    x_star = np.array([3.0], dtype=np.float64, order='F')
    mean_S = np.array([1.0, 3.0, 3.0, 3.0, 5.0], dtype=np.float64, order='F')
    mean_S_perm = np.array([1, 2, 3, 4, 5], dtype=np.int32, order='F')  # already ascending
    n_neighbors = 1

    result = construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, n_neighbors)

    # Binary search lands on the first "3.0" (gene 2); it is closer than gene 1 (distance 0 vs 2),
    # so gene 2 is the sole neighbor -- but genes 3 and 4 share its mean and must extend the range.
    np.testing.assert_array_almost_equal(result['neighborhood_indices'][:, 0], [2], decimal=10)
    np.testing.assert_array_almost_equal(result['neighborhood_range'][:, 0], [2, 4], decimal=10)



def test_construct_neighborhoods_ranged_all_nan_means():
    """When every gene's mean is NaN, the reference point's own value is irrelevant: the routine
    falls back to the first min(n_genes_S, n_neighbors) positions."""

    x_star = np.array([5.0], dtype=np.float64, order='F')
    mean_S = np.array([np.nan, np.nan, np.nan], dtype=np.float64, order='F')
    mean_S_perm = np.array([1, 2, 3], dtype=np.int32, order='F')
    n_neighbors = 2

    result = construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, n_neighbors)

    np.testing.assert_array_almost_equal(result['neighborhood_indices'][:, 0], [1, 2], decimal=10)
    np.testing.assert_array_almost_equal(result['neighborhood_range'][:, 0], [1, 2], decimal=10)



def test_construct_neighborhoods_ranged_fewer_genes_than_neighbors():
    """n_neighbors exceeding the number of genes is a documented, deliberately-preserved
    limitation: the leftover slots are filled with out-of-range sentinel indices
    (n_genes_S+1, n_genes_S+2, ...) rather than left undefined."""

    x_star = np.array([2.0], dtype=np.float64, order='F')
    mean_S = np.array([1.0, 2.0], dtype=np.float64, order='F')
    mean_S_perm = np.array([1, 2], dtype=np.int32, order='F')
    n_neighbors = 3

    result = construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, n_neighbors)

    # gene 2 (distance 0), then gene 1 (distance 1), then both pointers are exhausted -> sentinel 3
    np.testing.assert_array_almost_equal(result['neighborhood_indices'][:, 0], [2, 1, 3], decimal=10)
    np.testing.assert_array_almost_equal(result['neighborhood_range'][:, 0], [1, 2], decimal=10)


def test_pool_means_expert_rejects_out_of_range_perm():
    """pool_means_expert rejects a pooled_means_perm entry outside 1..pool_size with
    ERR_INVALID_INPUT on pooled_means_perm, instead of reading outside pooled_means
    (test_pool_means_expert_rejects_out_of_range_perm in the Fortran suite)."""
    pool = np.array([1.0, 2.0, 3.0, 4.0], dtype=np.float64)

    for bad_entry in (0, 5):
        perm = np.array([1, 2, 3, bad_entry], dtype=np.int32)
        assert_error(lambda: pool_means_expert(pool, perm, 1),
                     f"expected ERR_INVALID_INPUT for pooled_means_perm entry {bad_entry}", ERR_INVALID_INPUT)
        try:
            pool_means_expert(pool, perm, 1)
        except ToxError as error:
            assert error.argument == "pooled_means_perm", \
                f"expected the error on pooled_means_perm, got {error.argument!r}"


def test_construct_neighborhoods_ranged_expert_rejects_bad_perm():
    """construct_neighborhoods_ranged_expert rejects a mean_S_perm entry outside 1..n_genes_S
    with ERR_INVALID_INPUT on mean_S_perm, instead of reading outside mean_S
    (test_construct_neighborhoods_ranged_expert_rejects_bad_perm in the Fortran suite)."""
    x_star = np.array([2.5], dtype=np.float64)
    mean_S = np.array([1.0, 2.0, 3.0], dtype=np.float64)
    mean_S_perm = np.array([1, 2, 7], dtype=np.int32)

    assert_error(lambda: construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, 2),
                 "expected ERR_INVALID_INPUT for mean_S_perm entry 7 > n_genes_S", ERR_INVALID_INPUT)
    try:
        construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, 2)
    except ToxError as error:
        assert error.argument == "mean_S_perm", f"expected the error on mean_S_perm, got {error.argument!r}"


def test_construct_neighborhoods_ranged_rejects_nan_x_star():
    """construct_neighborhoods_ranged and its expert tier reject a NaN reference point with
    ERR_NAN_INF on x_star, instead of silently taking the lowest-mean genes as its neighborhood
    (test_construct_neighborhoods_ranged_rejects_nan_x_star in the Fortran suite)."""
    x_star = np.array([2.5, np.nan], dtype=np.float64)
    mean_S = np.array([1.0, 2.0, 3.0], dtype=np.float64)
    mean_S_perm = np.array([1, 2, 3], dtype=np.int32)

    for call in (lambda: construct_neighborhoods_ranged(x_star, mean_S, 2),
                 lambda: construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, 2)):
        assert_error(call, "expected ERR_NAN_INF for a NaN reference point", ERR_NAN_INF)
        try:
            call()
        except ToxError as error:
            assert error.argument == "x_star", f"expected the error on x_star, got {error.argument!r}"


def test_integration():
    """Test integration of multiple functions"""

    # Create test expression data
    expr_S1 = np.array([[10.0, 20.0, 30.0, 40.0],
                        [12.0, 22.0, 32.0, 42.0],
                        [14.0, 24.0, 34.0, 44.0]],
                       dtype=np.float64, order='F')

    expr_S2 = np.array([[15.0, 25.0, 35.0, 45.0],
                        [17.0, 27.0, 37.0, 47.0],
                        [19.0, 29.0, 39.0, 49.0],
                        [21.0, 31.0, 41.0, 51.0]],
                       dtype=np.float64, order='F')

    # Step 1: Compute means for both studies
    means_S1 = compute_gene_means(expr_S1)
    means_S2 = compute_gene_means(expr_S2)

    assert means_S1.shape == (4,)
    assert means_S2.shape == (4,)

    # Step 2: Compute residuals
    resid_S1 = compute_residuals(expr_S1, means_S1)
    resid_S2 = compute_residuals(expr_S2, means_S2)

    assert resid_S1.shape == expr_S1.shape
    assert resid_S2.shape == expr_S2.shape

    # Step 3: Pool means
    n_points = 5
    pool_result = pool_study_means(means_S1, means_S2, n_points)

    assert pool_result['n_pool'] == 8  # 4 + 4, no NaN values
    assert len(pool_result['x_star']) == n_points

    # Step 4: Construct neighborhoods
    n_neighbors = calc_neighborhood_size(
        pool_result['n_pool'], n_points, means_S1, desired_size=50)
    neighborhoods = construct_neighborhoods(
        pool_result['x_star'], means_S1, resid_S1, n_neighbors
    )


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


if __name__ == "__main__":
    run_all_tests(globals().values())

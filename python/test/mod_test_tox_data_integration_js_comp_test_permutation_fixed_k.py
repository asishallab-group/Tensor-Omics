"""
Python binding tests for the fixed-k Permutation-Test and its sample-assignment entry point (module `tox_data_integration_js_comp_test_permutation_fixed_k`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_data_integration_js_comp_test_permutation_fixed_k.F90`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    run_js_comp_test_on_sample_assignment, run_js_comp_test_permutation,
)
from tensor_omics.error_handling import (
    ERR_INVALID_INPUT,
)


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


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

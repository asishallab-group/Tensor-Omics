"""
Python binding tests for the adaptive Permutation-Test and its sample-assignment entry point (module `tox_data_integration_js_comp_test_permutation_adaptive`):
every published procedure can be called and returns the documented type and shape, and the
documented errors are raised. Numerical correctness is the Fortran suite's job
(`test/mod_test_data_integration_js_comp_test_permutation_adaptive.F90`).
"""
import numpy as np
import sys
import os

# Add parent directory to path to import tensor_omics
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from test_helpers import run_all_tests, assert_error
from tensor_omics import (
    run_js_comp_test_adaptive_on_sample_assignment, run_js_comp_test_adaptive_permutation,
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


def main():
    run_all_tests(globals().values())


if __name__ == "__main__":
    main()

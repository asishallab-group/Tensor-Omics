# R binding tests for the adaptive Permutation-Test and its sample-assignment entry point (module `tox_data_integration_js_comp_test_permutation_adaptive`):
# every published procedure can be called and returns the documented type and shape, and the
# documented errors are raised. Numerical correctness is the Fortran suite's job
# (test/mod_test_data_integration_js_comp_test_permutation_adaptive.F90).
source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# Two studies: the symmetric divergence gives the two studies different values, the pairwise one a
# single shared value, and the two modes differ -- so a mode dropped by the binding fails.
assert_two_study_divergence_modes <- function(symmetric, pairwise, label) {
  assert_true(length(symmetric) == 2 && length(pairwise) == 2, paste(label, ": one value per study"))
  assert_true(symmetric[1] != symmetric[2], paste(label, ": symmetric, the two studies differ"))
  assert_true(pairwise[1] == pairwise[2], paste(label, ": pairwise, one shared value"))
  assert_true(symmetric[1] != pairwise[1], paste(label, ": the two modes give different values"))
}

# Three studies of 5, 4 and 4 samples (the last slot of studies 2 and 3 is NaN padding), 300
# genes spread over the expression range, as the Fortran suite's fixtures.
label_test_expression <- function() {
  set.seed(9001)
  n_genes <- 300L
  n_reps <- c(5L, 4L, 4L)
  expression <- array(NaN, dim = c(5L, n_genes, 3L))
  centres <- 2.0 + 6.0 * (seq_len(n_genes) - 1) / (n_genes - 1)
  for (study in 1:3) {
    for (rep in seq_len(n_reps[study])) {
      expression[rep, , study] <- centres + rnorm(n_genes, 0.0, 0.5)
    }
  }
  expression
}

test_run_js_comp_test_adaptive_permutation <- function() {
  expression <- label_test_expression()
  result <- run_js_comp_test_adaptive_permutation(expression, 30L, 10L, 90L, 3L, random_seed = 3L)
  assert_true(is.list(result), "expected a list")
  assert_equal_int(length(result$global_js_divergence_observed), 3L, "observed length")
  assert_equal_int(length(result$p_values), 3L, "p_values length")
  assert_equal_int(dim(result$jsd_null), c(3L, 3L), "jsd_null shape")
  assert_true(length(result$n_failed_permutations) == 1, "n_failed_permutations scalar")
  assert_error(run_js_comp_test_adaptive_permutation(expression, 30L, 10L, 90L, 0L),
               "expected ERR_INVALID_INPUT for n_permutations = 0", ERR_INVALID_INPUT)
  two_studies <- expression[, , 1:2]
  by_mode <- lapply(c(symmetric = "divergence_symmetric", pairwise = "divergence_pairwise_k2"), function(mode) {
    run_js_comp_test_adaptive_permutation(two_studies, 30L, 10L, 90L, 1L, random_seed = 3L,
                                          divergence_mode = mode)$global_js_divergence_observed
  })
  assert_two_study_divergence_modes(by_mode$symmetric, by_mode$pairwise, "run_js_comp_test_adaptive_permutation")
  assert_error(run_js_comp_test_adaptive_permutation(expression, 30L, 10L, 90L, 3L, divergence_mode = "nonsense"),
               "expected an unknown divergence_mode string to be rejected before Fortran")
}

test_run_js_comp_test_adaptive_on_sample_assignment <- function() {
  expression <- label_test_expression()
  result <- run_js_comp_test_adaptive_on_sample_assignment(expression, 1:13, 30L, 10L, 90L)
  assert_true(is.list(result), "expected a list")
  assert_equal_int(length(result$global_js_divergence), 3L, "global_js_divergence length")
  assert_true(all(is.finite(result$global_js_divergence)), "global_js_divergence finite")
  for (key in c("used_k_start", "used_k_step", "used_k_max", "n_points")) {
    assert_true(length(result[[key]]) == 1, paste(key, "must be a scalar"))
  }
  assert_error(run_js_comp_test_adaptive_on_sample_assignment(expression, 1:13, 2000L, 10L, 2000L),
               "expected ERR_INVALID_INPUT when no neighborhood is built", ERR_INVALID_INPUT)
  assert_error(run_js_comp_test_adaptive_on_sample_assignment(expression, 1:13, 30L, 10L, 90L,
                                                              divergence_mode = "nonsense"),
               "expected an unknown divergence_mode string to be rejected before Fortran")
  two_studies <- expression[, , 1:2]
  by_mode <- lapply(c(symmetric = "divergence_symmetric", pairwise = "divergence_pairwise_k2"), function(mode) {
    run_js_comp_test_adaptive_on_sample_assignment(two_studies, 1:9, 30L, 10L, 90L,
                                                   divergence_mode = mode)$global_js_divergence
  })
  assert_two_study_divergence_modes(by_mode$symmetric, by_mode$pairwise,
                                    "run_js_comp_test_adaptive_on_sample_assignment")
  # min_study_neighbors above every study's share of a neighborhood: construction status not ok.
  assert_error(run_js_comp_test_adaptive_on_sample_assignment(expression, 1:13, 30L, 10L, 90L,
                                                              min_study_neighbors = 1000L),
               "expected ERR_INVALID_INPUT when the construction status is not ok", ERR_INVALID_INPUT)
}

run_all_tests()

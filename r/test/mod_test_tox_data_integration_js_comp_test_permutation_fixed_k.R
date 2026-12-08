# R binding tests for the fixed-k Permutation-Test and its sample-assignment entry point (module `tox_data_integration_js_comp_test_permutation_fixed_k`):
# every published procedure can be called and returns the documented type and shape, and the
# documented errors are raised. Numerical correctness is the Fortran suite's job
# (test/mod_test_data_integration_js_comp_test_permutation_fixed_k.F90).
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

test_run_js_comp_test_permutation <- function() {
  expression <- label_test_expression()
  result <- run_js_comp_test_permutation(expression, 10L, 30L, 4L, random_seed = 3L)
  assert_true(is.list(result), "expected a list")
  assert_equal_int(length(result$global_js_divergence_observed), 3L, "observed length")
  assert_equal_int(length(result$p_values), 3L, "p_values length")
  assert_equal_int(dim(result$jsd_null), c(4L, 3L), "jsd_null shape")
  assert_true(length(result$n_failed_permutations) == 1, "n_failed_permutations scalar")
  assert_true(all(result$p_values > 0 & result$p_values <= 1), "p-values in (0, 1]")
  assert_error(run_js_comp_test_permutation(expression, 10L, 30L, 0L),
               "expected ERR_INVALID_INPUT for n_permutations = 0", ERR_INVALID_INPUT)
  # divergence_mode reaches Fortran: the observed values on the first two studies.
  two_studies <- expression[, , 1:2]
  by_mode <- lapply(c(symmetric = "divergence_symmetric", pairwise = "divergence_pairwise_k2"), function(mode) {
    run_js_comp_test_permutation(two_studies, 10L, 30L, 1L, random_seed = 3L,
                                 divergence_mode = mode)$global_js_divergence_observed
  })
  assert_two_study_divergence_modes(by_mode$symmetric, by_mode$pairwise, "run_js_comp_test_permutation")
  # The grid options reach the rerun search: the observed values equal the rerun on the identity
  # with the same options (whose n_points is checked in test_run_js_comp_test_on_sample_assignment)
  # and differ from the default grid's.
  optioned <- run_js_comp_test_permutation(expression, 10L, 30L, 1L, random_seed = 3L, rerun_parameter_search = TRUE,
                                           n_bootstraps = 20L, grid_points_factor = 17.32, grid_min_points = 240L)
  optioned_identity <- run_js_comp_test_on_sample_assignment(expression, 1:13, 10L, 30L,
                                                             rerun_parameter_search = TRUE, n_bootstraps = 20L,
                                                             grid_points_factor = 17.32, grid_min_points = 240L)
  default_identity <- run_js_comp_test_on_sample_assignment(expression, 1:13, 10L, 30L,
                                                            rerun_parameter_search = TRUE, n_bootstraps = 20L)
  assert_true(identical(optioned$global_js_divergence_observed, optioned_identity$global_js_divergence),
              "grid options: the observed values are the rerun's with the same options")
  assert_true(!identical(optioned$global_js_divergence_observed, default_identity$global_js_divergence),
              "grid options: another observed value than the default grid's")
  assert_error(run_js_comp_test_permutation(expression, 10L, 30L, 4L, divergence_mode = "nonsense"),
               "expected an unknown divergence_mode string to be rejected before Fortran")
}

test_run_js_comp_test_on_sample_assignment <- function() {
  # Call-ability and return types/shapes only; the identity/swap equalities are the Fortran
  # suite's job.
  expression <- label_test_expression()
  assignment <- c(2L, 1L, 3:13)
  result <- run_js_comp_test_on_sample_assignment(expression, assignment, 10L, 30L)
  assert_true(is.list(result), "expected a list")
  assert_equal_int(length(result$global_js_divergence), 3L, "global_js_divergence length")
  assert_true(all(is.finite(result$global_js_divergence)), "global_js_divergence finite")
  assert_true(length(result$used_n_points) == 1 && length(result$used_n_neighbors) == 1, "used parameters scalars")

  repeated <- assignment
  repeated[2] <- repeated[1]
  assert_error(run_js_comp_test_on_sample_assignment(expression, repeated, 10L, 30L),
               "expected ERR_INVALID_INPUT for an assignment that is not a permutation", ERR_INVALID_INPUT)

  # divergence_mode reaches Fortran: the first two studies (9 samples), see
  # assert_two_study_divergence_modes.
  two_studies <- expression[, , 1:2]
  by_mode <- lapply(c(symmetric = "divergence_symmetric", pairwise = "divergence_pairwise_k2"), function(mode) {
    run_js_comp_test_on_sample_assignment(two_studies, 1:9, 10L, 30L, divergence_mode = mode)$global_js_divergence
  })
  assert_two_study_divergence_modes(by_mode$symmetric, by_mode$pairwise, "run_js_comp_test_on_sample_assignment")

  # The grid options reach the rerun search (they only matter with it). G = 300: the default grid
  # is the single candidate (200, 6) (ceiling(4*sqrt(300)) = 70 clamps up to the floor 200); with
  # grid_points_factor 17.32 and grid_min_points 240 it is (300, 4), (240, 5)
  # (ceiling(17.32*sqrt(300)) = 300, 0.8*300 = 240), so the rerun uses another n_points.
  default_rerun <- run_js_comp_test_on_sample_assignment(expression, 1:13, 10L, 30L, rerun_parameter_search = TRUE,
                                                         n_bootstraps = 20L)
  assert_true(default_rerun$used_n_points == 200, "default grid: expected 200 points")
  optioned_rerun <- run_js_comp_test_on_sample_assignment(expression, 1:13, 10L, 30L, rerun_parameter_search = TRUE,
                                                          n_bootstraps = 20L, grid_points_factor = 17.32,
                                                          grid_min_points = 240L)
  assert_true(optioned_rerun$used_n_points %in% c(300, 240), "grid options: expected 300 or 240 points")
  assert_error(run_js_comp_test_on_sample_assignment(expression, assignment, 10L, 30L, divergence_mode = "nonsense"),
               "expected an unknown divergence_mode string to be rejected before Fortran")
  assert_error(run_js_comp_test_on_sample_assignment(expression, assignment, 10L, 30L,
                                                     neighborhood_size_mode = "neighborhood_size_both"),
               "expected the removed neighborhood_size_mode 'both' to be rejected before Fortran")
}

run_all_tests()

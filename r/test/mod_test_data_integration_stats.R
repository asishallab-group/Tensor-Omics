source("r/load_tensor_omics.R")
source("r/test_helpers.R")

TOL <- 1e-12

test_gjct_permutation_test_basic <- function() {
  # Both p-value vectors must have one entry per study and land in (0, 1] for a simple 2-study,
  # 2-point scenario (the Laplace correction keeps them above 0).
  n_bins <- 3; n_points <- 2; n_studies <- 2; n_permutations <- 20

  mean_pmf_counts <- matrix(0L, n_points, n_bins)
  mean_pmf_counts[1, ] <- c(5, 3, 2)
  mean_pmf_counts[2, ] <- c(2, 2, 6)
  mean_pmf_included_n_reps <- c(10L, 10L)
  included_n_reps <- matrix(0L, n_points, n_studies)
  included_n_reps[, 1] <- c(4, 4)
  included_n_reps[, 2] <- c(6, 6)
  mean_pmf <- mean_pmf_counts / 10.0
  global_jsd_observed <- c(0.3, 0.3)

  result <- gjct_permutation_test(n_permutations, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                                  included_n_reps, global_jsd_observed, random_seed = 123L)

  for (key in c("p_values", "p_values_observed_consensus")) {
    p_values <- result[[key]]
    assert_true(length(p_values) == n_studies)
    assert_true(all(p_values > 0.0 & p_values <= 1.0))
  }
}

# n_permutations = 0 skips the test: both p-value vectors are NaN ("not computed"), not 0.0 -- mirrors
# the Fortran test of the same name (test/mod_test_data_integration.F90).
test_gjct_permutation_test_zero_permutations_gives_nan_p_values <- function() {
  n_bins <- 3; n_points <- 2; n_studies <- 2

  mean_pmf_counts <- matrix(0L, n_points, n_bins)
  mean_pmf_counts[1, ] <- c(5, 3, 2)
  mean_pmf_counts[2, ] <- c(2, 2, 6)
  mean_pmf_included_n_reps <- c(10L, 10L)
  included_n_reps <- matrix(0L, n_points, n_studies)
  included_n_reps[, 1] <- c(4, 4)
  included_n_reps[, 2] <- c(6, 6)
  mean_pmf <- mean_pmf_counts / 10.0
  global_jsd_observed <- c(0.3, 0.3)

  result <- gjct_permutation_test(0L, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                                  included_n_reps, global_jsd_observed, random_seed = 123L)

  for (key in c("p_values", "p_values_observed_consensus")) {
    assert_true(length(result[[key]]) == n_studies)
    assert_true(all(is.nan(result[[key]])), paste(key, "expected NaN for n_permutations=0"))
  }
}

# Same random_seed twice must give identical p_values and p_values_observed_consensus -- mirrors
# the Fortran test of the same name (test/mod_test_data_integration.F90).
test_gjct_permutation_test_seeded_reproducibility <- function() {
  n_bins <- 3; n_points <- 2; n_studies <- 2; n_permutations <- 20

  mean_pmf_counts <- matrix(0L, n_points, n_bins)
  mean_pmf_counts[1, ] <- c(5, 3, 2)
  mean_pmf_counts[2, ] <- c(2, 2, 6)
  mean_pmf_included_n_reps <- c(10L, 10L)
  included_n_reps <- matrix(0L, n_points, n_studies)
  included_n_reps[, 1] <- c(4, 4)
  included_n_reps[, 2] <- c(6, 6)
  mean_pmf <- mean_pmf_counts / 10.0
  global_jsd_observed <- c(0.3, 0.3)

  p_first <- gjct_permutation_test(n_permutations, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                                   included_n_reps, global_jsd_observed, random_seed = 123L)
  p_second <- gjct_permutation_test(n_permutations, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                                    included_n_reps, global_jsd_observed, random_seed = 123L)

  for (key in c("p_values", "p_values_observed_consensus")) {
    assert_equal_numeric(p_first[[key]], p_second[[key]], TOL, paste("same random_seed twice must give identical", key))
  }
}

# Per-study draws that do not fit the pooled counts (pool c(2, 2), each of two studies drawing 4)
# fail with invalid input, not tied to any one argument -- mirrors the Fortran test of the same
# name (test/mod_test_data_integration.F90).
test_gjct_permutation_test_rejects_draws_larger_than_pool <- function() {
  mean_pmf_counts <- matrix(c(2L, 2L), nrow = 1)
  mean_pmf <- matrix(c(0.5, 0.5), nrow = 1)
  mean_pmf_included_n_reps <- c(4L) # consistent pool: only the draws exceed it
  included_n_reps <- matrix(c(4L, 4L), nrow = 1)
  global_jsd_observed <- c(0.1, 0.1)

  call <- function() {
    gjct_permutation_test(3L, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                          included_n_reps, global_jsd_observed, random_seed = 7L)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for draws larger than the pooled counts", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(is.na(err$argument), "expected no argument named")
}

# Every study needs at least one included residual at every reference point, so a single 0 in
# included_n_reps is rejected on that argument, even where the counts otherwise add up -- mirrors
# the Fortran test of the same name (test/mod_test_data_integration.F90).
test_gjct_permutation_test_rejects_zero_included_n_reps <- function() {
  mean_pmf_counts <- matrix(c(2L, 2L), nrow = 1)
  mean_pmf <- matrix(c(0.5, 0.5), nrow = 1)
  mean_pmf_included_n_reps <- c(4L)
  included_n_reps <- matrix(c(0L, 4L), nrow = 1)
  global_jsd_observed <- c(0.1, 0.1)

  call <- function() {
    gjct_permutation_test(3L, mean_pmf_counts, mean_pmf, mean_pmf_included_n_reps,
                          included_n_reps, global_jsd_observed, random_seed = 7L)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(identical(err$argument, "included_n_reps"), "expected the error on included_n_reps")
}

test_bootstrap_histogram <- function() {
  # ============================================================
  # Test 1 -- same random_seed twice must give bit-for-bit identical confidence_interval
  # (test_bootstrap_histogram_seeded_reproducibility).
  # ============================================================
  mean_pmf_counts <- matrix(c(5, 3, 2, 2, 2, 6), nrow = 2, byrow = TRUE)
  mean_pmf_included_n_reps <- c(10L, 10L)
  included_n_reps <- matrix(c(4L, 4L, 6L, 6L), nrow = 2)

  ci_first <- matrix(c(0.2, 0.2, 0.3, 0.3), nrow = 2)
  ci_first <- bootstrap_histogram(15L, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps, ci_first,
                                   random_seed = 123L)

  ci_second <- matrix(c(0.2, 0.2, 0.3, 0.3), nrow = 2)
  ci_second <- bootstrap_histogram(15L, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps, ci_second,
                                    random_seed = 123L)

  assert_equal_numeric(ci_first, ci_second, TOL, "same random_seed twice must give identical confidence_interval")

  # ============================================================
  # Test 2 -- degenerate single-bin histogram: JSD is always exactly 0.0, so the CI must
  # collapse to [0.0, 0.0] (test_bootstrap_histogram_degenerate_single_bin_zero_ci).
  # ============================================================
  mean_pmf_counts_deg <- matrix(10L, nrow = 1, ncol = 1)
  mean_pmf_included_n_reps_deg <- c(10L)
  included_n_reps_deg <- matrix(c(5L, 5L), nrow = 1)
  confidence_interval_deg <- matrix(0.0, nrow = 2, ncol = 2)

  confidence_interval_deg <- bootstrap_histogram(5L, mean_pmf_counts_deg, mean_pmf_included_n_reps_deg,
                                                  included_n_reps_deg, confidence_interval_deg, random_seed = 7L)

  assert_equal_numeric(confidence_interval_deg, matrix(0.0, nrow = 2, ncol = 2), TOL,
                        "a single-bin histogram always has JSD=0, so the CI must collapse to [0,0]")
}

test_bootstrap_histogram_rejects_draws_from_empty_pool <- function() {
  # A study drawing from a point whose pool is empty (counts c(0, 0), 0 included replicates) fails
  # with invalid input, not tied to any one argument
  # (test_bootstrap_histogram_rejects_draws_from_empty_pool in the Fortran suite).
  mean_pmf_counts <- matrix(c(0L, 0L), nrow = 1)
  mean_pmf_included_n_reps <- c(0L)
  included_n_reps <- matrix(c(3L, 3L), nrow = 1)

  call <- function() {
    bootstrap_histogram(3L, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps,
                        matrix(0.0, nrow = 2, ncol = 2), random_seed = 7L)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for draws from an empty pool", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(is.na(err$argument), "expected no argument named")
}

test_bootstrap_histogram_rejects_zero_included_n_reps <- function() {
  # Every study needs at least one included residual at every reference point, so a single 0 in
  # included_n_reps is rejected on that argument, even where the counts otherwise add up
  # (test_bootstrap_histogram_rejects_zero_included_n_reps in the Fortran suite).
  mean_pmf_counts <- matrix(c(2L, 2L), nrow = 1)
  mean_pmf_included_n_reps <- c(4L)
  included_n_reps <- matrix(c(0L, 4L), nrow = 1)

  call <- function() {
    bootstrap_histogram(3L, mean_pmf_counts, mean_pmf_included_n_reps, included_n_reps,
                        matrix(0.5, nrow = 2, ncol = 2), random_seed = 7L)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(identical(err$argument, "included_n_reps"), "expected the error on included_n_reps")
}

test_calc_js_comp_test_n_top_k_jsds <- function() {
  # Test 1 -- default 2.5% (test_calc_js_comp_test_n_top_k_jsds_default_hand_computed): n_bootstraps=1000 -> 25.
  assert_equal_int(as.integer(calc_js_comp_test_n_top_k_jsds(1000L)), 25L, "Test 1 failed: expected n_top_k=25")

  # Test 2 -- explicit level (test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level): 200, 5.0% -> 10.
  assert_equal_int(as.integer(calc_js_comp_test_n_top_k_jsds(200L, two_sided_bootstrapping_significance_level = 5.0)),
                    10L, "Test 2 failed: expected n_top_k=10")

  # Test 3 -- clamped to 1 (test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one): 10 -> floor(0.25)=0 -> 1.
  assert_equal_int(as.integer(calc_js_comp_test_n_top_k_jsds(10L)), 1L, "Test 3 failed: expected n_top_k=1")

  # The routine validates its own arguments (test_calc_js_comp_test_n_top_k_jsds_validation).
  assert_error(calc_js_comp_test_n_top_k_jsds(0L),
               "expected ERR_INVALID_INPUT for n_bootstraps=0", ERR_INVALID_INPUT)
  assert_error(calc_js_comp_test_n_top_k_jsds(100L, two_sided_bootstrapping_significance_level = 100.5),
               "expected ERR_INVALID_INPUT for a significance level above 100", ERR_INVALID_INPUT)
}

run_all_tests()

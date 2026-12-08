source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# The data integration stats functions: the bootstrap of the JS-Comp-Test (bootstrap_histogram, in
# both divergence modes) and its heap-size routine (calc_js_comp_test_n_top_k_jsds). The numbers are
# checked in the Fortran suite (test/mod_test_data_integration.F90).

# Test helper: the studies' own counts (points x bins x studies) of the bootstrap fixture: two
# points, three bins, studies of 4 and 6 residuals (pool totals 10 and 10).
bootstrap_test_counts <- function() {
  counts <- array(0L, dim = c(2, 3, 2))
  counts[1, , 1] <- c(2L, 1L, 1L)
  counts[1, , 2] <- c(3L, 2L, 1L)
  counts[2, , 1] <- c(1L, 1L, 2L)
  counts[2, , 2] <- c(1L, 1L, 4L)
  counts
}

test_bootstrap_histogram <- function() {
  # ============================================================
  # Test 1 -- same random_seed twice must give bit-for-bit identical confidence_interval
  # (test_bootstrap_histogram_seeded_reproducibility).
  # ============================================================
  counts <- bootstrap_test_counts()
  mean_pmf_included_n_reps <- c(10L, 10L)
  included_n_reps <- matrix(c(4L, 4L, 6L, 6L), nrow = 2)

  ci_first <- matrix(c(0.2, 0.2, 0.3, 0.3), nrow = 2)
  ci_first <- bootstrap_histogram(15L, counts, mean_pmf_included_n_reps, included_n_reps, ci_first,
                                   random_seed = 123L)

  ci_second <- matrix(c(0.2, 0.2, 0.3, 0.3), nrow = 2)
  ci_second <- bootstrap_histogram(15L, counts, mean_pmf_included_n_reps, included_n_reps, ci_second,
                                    random_seed = 123L)

  assert_true(identical(ci_first, ci_second), "same random_seed twice must give identical confidence_interval")

  # ============================================================
  # Test 2 -- degenerate single-bin histogram: JSD is always exactly 0.0, so the CI must
  # collapse to [0.0, 0.0] (test_bootstrap_histogram_degenerate_single_bin_zero_ci).
  # ============================================================
  mean_pmf_included_n_reps_deg <- c(10L)
  included_n_reps_deg <- matrix(c(5L, 5L), nrow = 1)
  confidence_interval_deg <- matrix(0.0, nrow = 2, ncol = 2)

  counts_deg <- array(c(5L, 5L), dim = c(1, 1, 2))
  confidence_interval_deg <- bootstrap_histogram(5L, counts_deg, mean_pmf_included_n_reps_deg,
                                                  included_n_reps_deg, confidence_interval_deg, random_seed = 7L)

  assert_true(identical(confidence_interval_deg, matrix(0.0, nrow = 2, ncol = 2)),
              "a single-bin histogram always has JSD=0, so the CI must collapse to [0,0]")
}

test_bootstrap_histogram_rejects_draws_from_empty_pool <- function() {
  # Each study draws 3 residuals from its own counts, which are empty (c(0, 0)) at the point, so
  # the call fails with invalid input, not tied to any one argument
  # (test_bootstrap_histogram_rejects_draws_from_empty_pool in the Fortran suite).
  counts <- array(0L, dim = c(1, 2, 2))
  mean_pmf_included_n_reps <- c(6L)
  included_n_reps <- matrix(c(3L, 3L), nrow = 1)

  call <- function() {
    bootstrap_histogram(3L, counts, mean_pmf_included_n_reps, included_n_reps,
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
  counts <- array(0L, dim = c(1, 2, 2))
  counts[1, , 2] <- c(2L, 2L)
  mean_pmf_included_n_reps <- c(4L)
  included_n_reps <- matrix(c(0L, 4L), nrow = 1)

  call <- function() {
    bootstrap_histogram(3L, counts, mean_pmf_included_n_reps, included_n_reps,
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

test_bootstrap_histogram_divergence_mode <- function() {
  # Call + shape for both divergence modes (the numbers are checked in the Fortran suite): each
  # returns a 2 x n_studies numeric interval with lower <= upper; omitting the mode equals the
  # default "divergence_pairwise_k2" exactly, which with two studies gives both the same interval.
  # An unknown mode is rejected before Fortran; per-study counts that do not add up, and a pool
  # total that is not the studies' sum, are invalid input.
  counts <- bootstrap_test_counts()
  mean_pmf_included_n_reps <- c(10L, 10L)
  included_n_reps <- matrix(c(4L, 4L, 6L, 6L), nrow = 2)
  seed_ci <- matrix(c(1.0, 0.0, 1.0, 0.0), nrow = 2)

  results <- list(
    default = bootstrap_histogram(20L, counts, mean_pmf_included_n_reps, included_n_reps, seed_ci,
                                  random_seed = 3L),
    symmetric = bootstrap_histogram(20L, counts, mean_pmf_included_n_reps, included_n_reps, seed_ci,
                                    random_seed = 3L, divergence_mode = "divergence_symmetric"),
    pairwise = bootstrap_histogram(20L, counts, mean_pmf_included_n_reps, included_n_reps, seed_ci,
                                   random_seed = 3L, divergence_mode = "divergence_pairwise_k2"))
  for (name in names(results)) {
    ci <- results[[name]]
    assert_true(is.numeric(ci) && identical(dim(ci), c(2L, 2L)), paste(name, ": numeric 2 x 2"))
    assert_true(all(is.finite(ci)) && all(ci[1, ] <= ci[2, ]), paste(name, ": lower <= upper"))
  }
  assert_true(identical(results$default, results$pairwise), "the default is divergence_pairwise_k2")
  assert_true(identical(results$pairwise[, 1], results$pairwise[, 2]), "pairwise: both studies alike")

  assert_error(bootstrap_histogram(3L, counts, mean_pmf_included_n_reps, included_n_reps,
                                   matrix(0.5, nrow = 2, ncol = 2), divergence_mode = "no_such_mode"),
               "expected an unknown divergence_mode to be rejected before Fortran")
  bad_counts <- counts
  bad_counts[1, 1, 1] <- 0L
  assert_error(bootstrap_histogram(3L, bad_counts, mean_pmf_included_n_reps, included_n_reps,
                                   matrix(0.5, nrow = 2, ncol = 2)),
               "expected ERR_INVALID_INPUT for per-study counts not adding up", ERR_INVALID_INPUT)
  assert_error(bootstrap_histogram(3L, counts, c(10L, 9L), included_n_reps, matrix(0.5, nrow = 2, ncol = 2)),
               "expected ERR_INVALID_INPUT for a pool total that is not the studies' sum", ERR_INVALID_INPUT)
}

run_all_tests()

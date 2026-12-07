# R binding tests for the final runs `run_js_comp_test` and `run_js_comp_test_adaptive` (module `tox_data_integration_js_comp_test_run`):
# every published procedure can be called and returns the documented type and shape, and the
# documented errors are raised. Numerical correctness is the Fortran suite's job
# (test/mod_test_tox_data_integration_js_comp_test_run/).
source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# Every `bin_count_mode` string of run_js_comp_test, run_js_comp_test_adaptive and both
# parameter searches.
BIN_COUNT_MODES <- c("bin_count_occupancy", "bin_count_stone_equal", "bin_count_stone_size_weighted",
                     "bin_count_stone_pooled")

# Two studies: the symmetric divergence gives the two studies different values, the pairwise one a
# single shared value, and the two modes differ -- so a mode dropped by the binding fails.
assert_two_study_divergence_modes <- function(symmetric, pairwise, label) {
  assert_true(length(symmetric) == 2 && length(pairwise) == 2, paste(label, ": one value per study"))
  assert_true(symmetric[1] != symmetric[2], paste(label, ": symmetric, the two studies differ"))
  assert_true(pairwise[1] == pairwise[2], paste(label, ": pairwise, one shared value"))
  assert_true(symmetric[1] != pairwise[1], paste(label, ": the two modes give different values"))
}

test_run_js_comp_test_two_studies_hand_traceable <- function() {
  # Call-ability/shape check only (Fortran_Coding_Guides.pdf Sec 17.1) -- the same fixture as the
  # Fortran suite's own test_run_js_comp_test_two_studies_hand_traceable, which is where the exact
  # hand-derived closed-form JSD assertions live. Issue #187 removed the mandatory scalar `n_bins`
  # input (the bin count is now decided per reference point by an internal occupancy search) and
  # added `n_bins_per_point`/`max_n_bins_per_point` plus several per-point diagnostics;
  # `pmfs`/`counts`/`mean_pmf`/`mean_pmf_counts` are now always sized to the fixed 256-bin ceiling
  # (MAX_N_BINS) in their second dimension, of which only the leading `max_n_bins_per_point` bins
  # are meaningful -- a caller must slice `[, seq_len(max_n_bins_per_point), ]` themselves.
  gene_means <- matrix(c(1.0, 5.0, 1.0, 5.0), nrow = 2)

  residuals <- array(NaN, dim = c(2, 2, 2))
  residuals[, 1, 1] <- c(-1.0, 1.0)
  residuals[, 1, 2] <- c(-3.0, 3.0)

  x_star <- c(1.0)

  # min_residuals_per_bin=1 (its default is 10, which this tiny 4-residual fixture could never
  # satisfy) so the occupancy search actually succeeds, matching the Fortran fixture's own
  # override -- exercised here for call-ability, not to reproduce that test's exact numbers.
  result <- run_js_comp_test(n_neighbors = 1L, gene_means = gene_means,
                              residuals = residuals, x_star = x_star, min_residuals_per_bin = 1L)

  n_points <- 1L
  n_studies <- 2L
  assert_equal_int(dim(result$neighborhood_indices), c(1L, n_points, n_studies), "neighborhood_indices shape")
  assert_equal_int(dim(result$neighborhood_range), c(2L, n_points, n_studies), "neighborhood_range shape")
  assert_equal_int(length(result$n_bins_per_point), n_points, "n_bins_per_point shape")
  assert_equal_int(length(result$shared_residual_range_low), n_points, "shared_residual_range_low shape")
  assert_equal_int(length(result$shared_residual_range_high), n_points, "shared_residual_range_high shape")
  assert_true(is.numeric(result$max_n_bins_per_point), "max_n_bins_per_point must be numeric")
  assert_equal_int(length(result$occupancy_failed), n_points, "occupancy_failed shape")
  assert_equal_int(length(result$n_pooled_residuals), n_points, "n_pooled_residuals shape")
  assert_equal_int(length(result$min_bin_occupancy), n_points, "min_bin_occupancy shape")
  assert_equal_int(length(result$mean_bin_occupancy), n_points, "mean_bin_occupancy shape")
  assert_equal_int(length(result$max_bin_occupancy), n_points, "max_bin_occupancy shape")
  assert_equal_int(length(result$sturges_bins), n_points, "sturges_bins shape")
  assert_equal_int(length(result$fd_bins), n_points, "fd_bins shape")
  assert_equal_int(dim(result$pmfs), c(n_points, 256L, n_studies), "pmfs shape")
  assert_equal_int(dim(result$counts), c(n_points, 256L, n_studies), "counts shape")
  assert_equal_int(dim(result$included_n_reps), c(n_points, n_studies), "included_n_reps shape")
  assert_equal_int(dim(result$mean_pmf), c(n_points, 256L), "mean_pmf shape")
  assert_equal_int(dim(result$mean_pmf_counts), c(n_points, 256L), "mean_pmf_counts shape")
  assert_equal_int(length(result$mean_pmf_included_n_reps), n_points, "mean_pmf_included_n_reps shape")
  assert_equal_int(dim(result$js_divergences), c(n_points, n_studies), "js_divergences shape")
  assert_equal_int(dim(result$weights), c(n_points, n_studies), "weights shape")
  assert_equal_int(length(result$global_js_divergence), n_studies, "global_js_divergence shape")
  assert_true(is.null(result$p_values), "the final run has no permutation test (see run_js_comp_test_permutation)")

  # A caller must be able to slice down to the meaningful leading bins.
  max_n_bins <- as.integer(result$max_n_bins_per_point)
  assert_equal_int(dim(result$pmfs[, seq_len(max_n_bins), , drop = FALSE]), c(n_points, max_n_bins, n_studies),
                    "pmfs slices down to max_n_bins_per_point")

  assert_equal_int(as.integer(result$neighborhood_indices[, 1, 1]), 1L, "study 1 neighbor should be gene 1")
  assert_equal_int(as.integer(result$neighborhood_indices[, 1, 2]), 1L, "study 2 neighbor should be gene 1")

  # Two studies with the default divergence_mode (pairwise): both studies get the same value.
  assert_true(result$global_js_divergence[1] == result$global_js_divergence[2],
              "pairwise default: both studies share one global JSD")

  # bin_count_mode: every mode string is accepted (type/shape only; the bin counts themselves are
  # the Fortran suite's job), an unknown one is rejected before Fortran.
  for (mode in BIN_COUNT_MODES) {
    result_mode <- run_js_comp_test(n_neighbors = 1L, gene_means = gene_means,
                                    residuals = residuals, x_star = x_star,
                                    min_residuals_per_bin = 1L, bin_count_mode = mode)
    assert_equal_int(length(result_mode$n_bins_per_point), n_points, paste(mode, "n_bins_per_point length"))
    assert_true(is.logical(result_mode$occupancy_failed), paste(mode, "occupancy_failed must be logical"))
    assert_equal_int(dim(result_mode$pmfs), c(n_points, 256L, n_studies), paste(mode, "pmfs shape"))
    assert_equal_int(length(result_mode$global_js_divergence), n_studies, paste(mode, "global_js_divergence length"))
  }
  assert_error(run_js_comp_test(n_neighbors = 1L, gene_means = gene_means,
                                residuals = residuals, x_star = x_star,
                                bin_count_mode = "nonsense"),
               "expected an unknown bin_count_mode string to be rejected before Fortran")

  # divergence_mode: both strings accepted (type/shape), omitting it equals the default
  # "divergence_pairwise_k2" exactly, an unknown string is rejected before Fortran.
  for (mode in c("divergence_symmetric", "divergence_pairwise_k2")) {
    result_mode <- run_js_comp_test(n_neighbors = 1L, gene_means = gene_means, residuals = residuals,
                                    x_star = x_star, min_residuals_per_bin = 1L, divergence_mode = mode)
    assert_equal_int(length(result_mode$global_js_divergence), n_studies, paste(mode, "global_js_divergence length"))
    assert_equal_int(dim(result_mode$js_divergences), c(n_points, n_studies), paste(mode, "js_divergences shape"))
    if (mode == "divergence_pairwise_k2")
      assert_true(identical(result_mode$global_js_divergence, result$global_js_divergence), "default is pairwise")
  }
  assert_error(run_js_comp_test(n_neighbors = 1L, gene_means = gene_means, residuals = residuals, x_star = x_star,
                                min_residuals_per_bin = 1L, divergence_mode = "nonsense"),
               "expected an unknown divergence_mode string to be rejected before Fortran")
}

test_run_js_comp_test_expert_takes_the_callers_permutations <- function() {
  # run_js_comp_test sorts each study's gene means itself; run_js_comp_test_expert takes that order
  # from the caller (one column per study). Fixture 1, no ties: the expert tier with the ascending
  # order (order(), the only ascending order without ties) gives exactly what the plain call gives,
  # every output. Fixture 2: study 1's genes 1 and 2 tie at 1.0 and x_star = 0.5 lies below every
  # mean, so with one neighbor study 1's neighborhood is the first gene of the caller's order:
  # c(1, 2, 3) takes gene 1, c(2, 1, 3) gene 2
  # (test_run_js_comp_test_expert_uses_caller_tie_order in the Fortran suite).
  gene_means <- matrix(c(1.0, 5.0, 1.0, 5.0), nrow = 2)
  residuals <- array(NaN, dim = c(2, 2, 2))
  residuals[, 1, 1] <- c(-1.0, 1.0)
  residuals[, 1, 2] <- c(-3.0, 3.0)
  x_star <- c(1.0)

  plain <- run_js_comp_test(n_neighbors = 1L, gene_means = gene_means, residuals = residuals, x_star = x_star,
                            min_residuals_per_bin = 1L)
  ascending <- apply(gene_means, 2, order)
  storage.mode(ascending) <- "integer"
  expert <- run_js_comp_test_expert(n_neighbors = 1L, gene_means = gene_means, gene_means_perms = ascending,
                                    residuals = residuals, x_star = x_star, min_residuals_per_bin = 1L)
  assert_true(identical(sort(names(expert)), sort(names(plain))), "both tiers return the same outputs")
  for (key in names(plain)) {
    assert_true(identical(expert[[key]], plain[[key]]),
                paste(key, "expert tier with the ascending order differs from the plain call"))
  }

  tied_means <- matrix(c(1.0, 1.0, 5.0, 1.0, 5.0, 9.0), nrow = 3)
  tied_residuals <- array(0.0, dim = c(2, 3, 2))
  tied_residuals[, 1, 1] <- c(-1.0, 1.0)
  tied_residuals[, 2, 1] <- c(-3.0, 3.0)
  tied_residuals[, 3, 1] <- c(0.5, -0.5)
  tied_residuals[, 1, 2] <- c(-2.0, 2.0)
  tied_residuals[, 2, 2] <- c(0.25, -0.25)
  tied_residuals[, 3, 2] <- c(0.75, -0.75)
  for (case in list(list(order = c(1L, 2L, 3L), gene = 1L), list(order = c(2L, 1L, 3L), gene = 2L))) {
    perms <- cbind(case$order, c(1L, 2L, 3L))
    result <- run_js_comp_test_expert(n_neighbors = 1L, gene_means = tied_means, gene_means_perms = perms,
                                      residuals = tied_residuals, x_star = c(0.5), min_residuals_per_bin = 1L)
    label <- paste0("order c(", paste(case$order, collapse = ", "), "): ")
    assert_equal_int(as.integer(result$neighborhood_indices[1, 1, 1]), case$gene,
                     paste0(label, "study 1 should take gene ", case$gene))
    assert_equal_int(as.integer(result$neighborhood_indices[1, 1, 2]), 1L, paste0(label, "study 2 should take gene 1"))
  }
}

test_run_js_comp_test_rejects_reversed_residual_range_quantiles <- function() {
  # An upper residual-range quantile below the lower one (0.05 < 0.95) is rejected with invalid
  # input instead of collapsing every histogram into one bin
  # (test_run_js_comp_test_rejects_reversed_residual_range_quantiles in the Fortran suite).
  gene_means <- matrix(c(1.0, 5.0, 1.0, 5.0), nrow = 2)
  residuals <- array(NaN, dim = c(2, 2, 2))
  residuals[, 1, 1] <- c(-1.0, 1.0)
  residuals[, 1, 2] <- c(-3.0, 3.0)
  x_star <- c(1.0)

  call <- function() {
    run_js_comp_test(n_neighbors = 1L, gene_means = gene_means,
                     residuals = residuals, x_star = x_star,
                     min_residuals_per_bin = 1L, lower_residual_range_quantile = 0.95,
                     upper_residual_range_quantile = 0.05)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for upper_residual_range_quantile below the lower one",
               ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(identical(err$argument, "upper_residual_range_quantile"),
              "expected the error on upper_residual_range_quantile")
}

test_run_js_comp_test_rejects_nan_x_star <- function() {
  # A NaN reference point is rejected with ERR_NAN_INF on x_star, instead of silently taking the
  # lowest-mean genes as its neighborhood (test_run_js_comp_test_rejects_nan_x_star in the
  # Fortran suite).
  gene_means <- matrix(c(1.0, 5.0, 1.0, 5.0), nrow = 2)
  residuals <- array(NaN, dim = c(2, 2, 2))
  residuals[, 1, 1] <- c(-1.0, 1.0)
  residuals[, 1, 2] <- c(-3.0, 3.0)
  x_star <- c(1.0, NaN)

  call <- function() {
    run_js_comp_test(n_neighbors = 1L, gene_means = gene_means,
                     residuals = residuals, x_star = x_star,
                     min_residuals_per_bin = 1L)
  }
  assert_error(call(), "expected ERR_NAN_INF for a NaN reference point", ERR_NAN_INF)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(identical(err$argument, "x_star"), "expected the error on x_star")
}

test_run_js_comp_test_rejects_empty_study <- function() {
  # A study whose gene means and residuals are all missing includes no residual at the reference
  # point, so the equal-weight consensus is undefined and the call fails with invalid input, not
  # tied to any one argument (test_run_js_comp_test_empty_study_sets_ierr in the Fortran suite).
  gene_means <- matrix(c(1.0, 5.0, NaN, NaN), nrow = 2)
  residuals <- array(NaN, dim = c(2, 2, 2))
  residuals[, 1, 1] <- c(-1.0, 1.0)
  residuals[, 2, 1] <- c(-3.0, 3.0)
  x_star <- c(1.0)

  call <- function() {
    run_js_comp_test(n_neighbors = 1L, gene_means = gene_means,
                     residuals = residuals, x_star = x_star,
                     min_residuals_per_bin = 1L)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for a study without any non-NaN residual", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(is.na(err$argument), "expected no argument named")
}

test_run_js_comp_test_adaptive <- function() {
  # Call-ability, return types/shapes and non-error only -- the hand-derived values and the
  # fixed-k equivalence are the Fortran suite's job (test_run_adaptive_*). construct first, then
  # run on its trimmed pooled ranges, as a caller does. Three interleaved studies of 8 genes,
  # the third NaN-padded by one gene, 6 replicates each.
  set.seed(2170)
  n_genes <- 8L
  n_studies <- 3L
  gene_means <- outer(seq_len(n_genes) - 1, 0.3 * (seq_len(n_studies) - 1), "+")
  gene_means[8, 3] <- NaN
  residuals <- array(rnorm(6 * n_genes * n_studies), dim = c(6, n_genes, n_studies))
  residuals[, 8, 3] <- NaN
  construction <- construct_adaptive_neighborhoods(gene_means, residuals, 6L, 3L, 12L)
  assert_true(construction$construction_status == ERR_OK, "expected a construction without empty studies")
  ranges <- construction$pooled_neighborhood_range
  n_points <- ncol(ranges)

  result <- run_js_comp_test_adaptive(gene_means, residuals, ranges, min_residuals_per_bin = 2L, m_min = 2L, m_max = 8L)
  assert_true(is.list(result), "expected a list")
  assert_true(is.matrix(result$n_neighbors_per_point) &&
                all(dim(result$n_neighbors_per_point) == c(n_studies, n_points)),
              "n_neighbors_per_point must be n_studies x n_points")
  assert_true(all(result$n_neighbors_per_point == construction$n_neighbors_per_point),
              "per-study counts equal the construction's")
  for (key in c("n_bins_per_point", "shared_residual_range_low", "shared_residual_range_high", "occupancy_failed",
                "n_pooled_residuals", "min_bin_occupancy", "mean_bin_occupancy", "max_bin_occupancy",
                "sturges_bins", "fd_bins", "mean_pmf_included_n_reps")) {
    assert_equal_int(length(result[[key]]), n_points, paste(key, "length"))
  }
  assert_true(is.numeric(result$max_n_bins_per_point), "max_n_bins_per_point must be numeric")
  assert_equal_int(dim(result$pmfs), c(n_points, 256L, n_studies), "pmfs shape")
  assert_equal_int(dim(result$counts), c(n_points, 256L, n_studies), "counts shape")
  assert_equal_int(dim(result$mean_pmf), c(n_points, 256L), "mean_pmf shape")
  assert_equal_int(dim(result$mean_pmf_counts), c(n_points, 256L), "mean_pmf_counts shape")
  for (key in c("included_n_reps", "js_divergences", "weights")) {
    assert_equal_int(dim(result[[key]]), c(n_points, n_studies), paste(key, "shape"))
  }
  assert_equal_int(length(result$global_js_divergence), n_studies, "global_js_divergence length")
  assert_true(is.null(result$p_values), "the final run has no permutation test")
  assert_true(all(is.finite(result$global_js_divergence)), "global JSD finite")

  # divergence_mode reaches Fortran: on the first two studies (with three or more both modes
  # coincide) the symmetric mode gives each study its own JSD against the consensus, the pairwise
  # mode one value shared by both, and omitting the mode equals the pairwise mode.
  gene_means_two <- gene_means[, 1:2]
  residuals_two <- residuals[, , 1:2]
  construction_two <- construct_adaptive_neighborhoods(gene_means_two, residuals_two, 6L, 3L, 12L)
  assert_true(construction_two$construction_status == ERR_OK, "two studies: expected a construction")
  ranges_two <- construction_two$pooled_neighborhood_range
  two_study_run <- function(...) {
    run_js_comp_test_adaptive(gene_means_two, residuals_two, ranges_two, min_residuals_per_bin = 2L, m_min = 2L,
                              m_max = 8L, ...)$global_js_divergence
  }
  pairwise <- two_study_run(divergence_mode = "divergence_pairwise_k2")
  assert_two_study_divergence_modes(two_study_run(divergence_mode = "divergence_symmetric"), pairwise,
                                    "run_js_comp_test_adaptive")
  assert_true(identical(two_study_run(), pairwise), "default is pairwise")
  assert_error(run_js_comp_test_adaptive(gene_means, residuals, ranges, divergence_mode = "nonsense"),
               "expected an unknown divergence_mode string to be rejected before Fortran")

  # bin_count_mode: every mode string is accepted (type/shape only), an unknown one rejected.
  for (mode in BIN_COUNT_MODES) {
    result_mode <- run_js_comp_test_adaptive(gene_means, residuals, ranges,
                                             min_residuals_per_bin = 2L, m_min = 2L, m_max = 8L, bin_count_mode = mode)
    assert_equal_int(length(result_mode$n_bins_per_point), n_points, paste(mode, "n_bins_per_point length"))
    assert_true(is.logical(result_mode$occupancy_failed), paste(mode, "occupancy_failed must be logical"))
    assert_true(all(result_mode$n_bins_per_point >= 2 & result_mode$n_bins_per_point <= 8),
                paste(mode, "bin counts within [m_min, m_max]"))
    assert_equal_int(length(result_mode$global_js_divergence), n_studies, paste(mode, "global_js_divergence length"))
  }
  assert_error(run_js_comp_test_adaptive(gene_means, residuals, ranges,
                                         bin_count_mode = "nonsense"),
               "expected an unknown bin_count_mode string to be rejected before Fortran")

  reversed_ranges <- ranges
  reversed_ranges[, 1] <- c(2L, 1L)
  assert_error(run_js_comp_test_adaptive(gene_means, residuals, reversed_ranges),
               "expected ERR_INVALID_INPUT for a reversed pooled range", ERR_INVALID_INPUT)
}

test_run_js_comp_test_adaptive_rejects_empty_study <- function() {
  # Study 2 has valid gene means, so both pooled ranges hold one of its genes, but all its
  # residuals are missing: it includes no residual at either reference point, so the
  # equal-weight consensus is undefined and the call fails with invalid input, not tied to any
  # one argument (test_run_adaptive_nan_residuals_only_study_sets_ierr in the Fortran suite).
  gene_means <- matrix(c(0.0, 2.0, 4.0, 1.0, 3.0, NaN), nrow = 3)
  residuals <- array(NaN, dim = c(2, 3, 2))
  residuals[, 1, 1] <- c(-1.0, 1.0)
  residuals[, 2, 1] <- c(0.5, NaN)
  residuals[, 3, 1] <- c(-0.5, 0.5)
  ranges <- matrix(c(1L, 3L, 4L, 5L), nrow = 2)

  call <- function() {
    run_js_comp_test_adaptive(gene_means, residuals, ranges, min_residuals_per_bin = 1L)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for a study without any non-NaN residual", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(is.na(err$argument), "expected no argument named")
}

run_all_tests()

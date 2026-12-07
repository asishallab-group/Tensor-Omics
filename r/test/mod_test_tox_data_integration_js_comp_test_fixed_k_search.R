# R binding tests for the fixed-k parameter search and its bounds (module `tox_data_integration_js_comp_test_fixed_k_search`):
# every published procedure can be called and returns the documented type and shape, and the
# documented errors are raised. Numerical correctness is the Fortran suite's job
# (test/mod_test_tox_data_integration_js_comp_test_fixed_k_search/).
source("r/load_tensor_omics.R")
source("r/test_helpers.R")

TOL <- 1e-12

# Every `bin_count_mode` string of run_js_comp_test, run_js_comp_test_adaptive and both
# parameter searches.
BIN_COUNT_MODES <- c("bin_count_occupancy", "bin_count_stone_equal", "bin_count_stone_size_weighted",
                     "bin_count_stone_pooled")

test_calc_js_comp_test_candidate_bounds <- function() {
  # The bounds of the grid of the Fortran candidate-grid tests (8742 genes): the first
  # n_points 374 and floor(8742/(0.25*200)) = 174 neighbors at the floor; with
  # grid_min_points = 300 the neighbor bound is 116, with grid_points_factor = 8 the first
  # n_points is ceiling(8*sqrt(8742)) = 748.
  bounds <- calc_js_comp_test_candidate_bounds(8742L)
  assert_equal_int(as.integer(bounds$max_n_points_candidate), 374L, "expected max_n_points_candidate=374")
  assert_equal_int(as.integer(bounds$max_n_neighbors_candidate), 174L, "expected max_n_neighbors_candidate=174")

  floor_300 <- calc_js_comp_test_candidate_bounds(8742L, grid_min_points = 300L)
  assert_equal_int(as.integer(c(floor_300$max_n_points_candidate, floor_300$max_n_neighbors_candidate)),
                   c(374L, 116L), "grid_min_points = 300")
  factor_8 <- calc_js_comp_test_candidate_bounds(8742L, grid_points_factor = 8.0)
  assert_equal_int(as.integer(factor_8$max_n_points_candidate), 748L, "grid_points_factor = 8")

  assert_error(calc_js_comp_test_candidate_bounds(0L),
               "expected ERR_INVALID_INPUT for max_n_genes_all_studies=0", ERR_INVALID_INPUT)
}

test_run_js_comp_test_parameter_search <- function() {
  max_n_genes_all_studies <- 2000L
  max_n_reps_all_studies <- 3L
  n_studies <- 2L

  gene_means <- matrix(0.0, nrow = max_n_genes_all_studies, ncol = n_studies)
  residuals <- array(0.0, dim = c(max_n_reps_all_studies, max_n_genes_all_studies, n_studies))
  for (i_study in 1:n_studies) {
    gene_means[, i_study] <- seq_len(max_n_genes_all_studies)
    for (i_gene in 1:max_n_genes_all_studies) {
      residuals[, i_gene, i_study] <- c(-0.5, 0.0, 0.5)
    }
  }

  # ============================================================
  # Test 1 -- no candidate ever plateaus (min_residuals_per_bin impossibly high): falls back to
  # the FIRST (finest-resolution) candidate, (n_points, n_neighbors)=(200, 40): the default grid of
  # 2000 genes is that single candidate (ceiling(4*sqrt(2000)) = 179 clamped up to the floor 200,
  # floor(2000/(0.25*200)) = 40), and resets
  # best_candidate_pair_confidence_interval to -1.0 throughout
  # (test_param_search_no_plateau_falls_back_to_finest).
  # ============================================================
  bounds <- calc_js_comp_test_candidate_bounds(max_n_genes_all_studies)
  result <- run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 10L,
                                               join_method = "join_min",
                                               max_n_points_candidate = bounds$max_n_points_candidate,
                                               max_n_neighbors_candidate = bounds$max_n_neighbors_candidate,
                                               min_residuals_per_bin = 1000000L,
                                               random_seed = 1L)

  assert_equal_int(as.integer(result$n_points), 200L, "expected n_points=200")
  assert_equal_int(as.integer(result$n_neighbors), 40L, "expected n_neighbors=40")
  assert_false(result$plateau_established, "no candidate ever plateaus here")
  assert_equal_numeric(result$best_candidate_pair_confidence_interval[, 1], c(-1.0, -1.0), TOL, "study 1 CI reset")
  assert_equal_numeric(result$best_candidate_pair_confidence_interval[, 2], c(-1.0, -1.0), TOL, "study 2 CI reset")

  # ============================================================
  # Test 2 -- the GAMMA-decay grid collapses to exactly ONE candidate at
  # max_n_genes_all_studies=100 ((n_points, n_neighbors)=(200, 2): the floor 200 and
  # floor(100/(0.25*200)) = 2); with both admissibility
  # gates relaxed, the sole candidate is returned regardless of plateau, and the bootstrap
  # actually runs (test_param_search_single_candidate_bypasses_plateau).
  # ============================================================
  max_n_genes_2 <- 100L
  gene_means_2 <- matrix(0.0, nrow = max_n_genes_2, ncol = n_studies)
  residuals_2 <- array(0.0, dim = c(max_n_reps_all_studies, max_n_genes_2, n_studies))
  for (i_study in 1:n_studies) {
    gene_means_2[, i_study] <- seq_len(max_n_genes_2)
    for (i_gene in 1:max_n_genes_2) {
      residuals_2[, i_gene, i_study] <- c(-0.5, 0.0, 0.5)
    }
  }

  bounds_2 <- calc_js_comp_test_candidate_bounds(max_n_genes_2)
  result2 <- run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                n_bootstraps = 5L, join_method = "join_min",
                                                max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                min_residuals_per_bin = 0L, min_neighbor_overlap = 0.0,
                                                random_seed = 1L)

  assert_equal_int(as.integer(result2$n_points), 200L, "expected n_points=200")
  assert_equal_int(as.integer(result2$n_neighbors), 2L, "expected n_neighbors=2")
  assert_true(result2$plateau_established, "the single-candidate bypass counts as established")
  ci <- result2$best_candidate_pair_confidence_interval
  assert_true(ci[1, 1] >= 0.0 && ci[2, 1] <= 1.0,
              "relaxed gates should let bootstrap actually run, giving a real (not -1.0) CI")

  # ============================================================
  # Test 3 -- callability/shape coverage only (numerical correctness of the effect-size criterion
  # itself is Fortran-only, per this project's testing convention) for the new Issue #178
  # diagnostics: plateau_mode as a mode string, the new threshold optionals, and the trace_*
  # outputs' presence and shape. Reuses Test 2's single-candidate setup.
  # ============================================================
  result3 <- run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                n_bootstraps = 5L, join_method = "join_min",
                                                max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                min_residuals_per_bin = 0L, min_neighbor_overlap = 0.0,
                                                plateau_mode = "plateau_effect_size", delta_median_threshold = 0.05,
                                                delta_max_threshold = 0.10, delta_epsilon = 1e-10,
                                                delta_min_consecutive_transitions = 2L, random_seed = 1L)

  # n_admissible_evaluated is DM_RESULT_SIZE_IS's own count argument, dropped from the R return
  # since every trace_* output already comes back trimmed to exactly that length.
  for (key in c("trace_n_points", "trace_n_neighbors", "trace_global_js_divergence", "trace_ci_lower",
                "trace_ci_upper", "trace_ci_width", "trace_ci_width_relative", "trace_delta",
                "trace_delta_median", "trace_delta_max", "plateau_established", "trace_ci_overlap")) {
    assert_true(!is.null(result3[[key]]), paste0("missing expected output '", key, "'"))
  }
  assert_true(is.logical(result3$plateau_established), "plateau_established should be logical")
  n_admissible <- length(result3$trace_n_points)
  assert_true(n_admissible >= 1L, "expected at least one admissible candidate")
  assert_true(ncol(result3$trace_ci_width) == n_admissible, "trace_ci_width has n_admissible columns")
  assert_true(all(dim(result3$trace_ci_width_relative) == dim(result3$trace_ci_width)),
              "trace_ci_width_relative shape matches trace_ci_width")
  assert_true(all(dim(result3$trace_ci_overlap) == dim(result3$trace_ci_width)),
              "trace_ci_overlap shape matches trace_ci_width")
  # The first (and here, only) admissible candidate has no predecessor to diff against.
  assert_equal_numeric(result3$trace_delta[, 1], c(-1.0, -1.0), TOL, "first candidate's delta is the -1.0 sentinel")
  # Likewise no previous best to overlap with: the same -1.0 sentinel.
  assert_equal_numeric(result3$trace_ci_overlap[, 1], c(-1.0, -1.0), TOL, "first candidate's overlap is the -1.0 sentinel")

  # ============================================================
  # Test 4 -- callability/shape coverage for the Issue #187 per-point outputs added by this
  # signature change: n_bins_per_point (replacing the old scalar n_bins) and the 8 new trace_*
  # diagnostics from determine_bin_count_occupancy. Numerical correctness of the occupancy search
  # itself is Fortran-only (mod_test_data_integration_js_comp_test.F90's
  # test_param_search_occupancy_failure_rejects_candidate/
  # test_param_search_different_neighborhoods_different_m_j/
  # test_param_search_final_n_bins_matches_selected_trace_column).
  # ============================================================
  for (key in c("n_bins_per_point", "shared_residual_range_low", "shared_residual_range_high",
                "trace_selected_n_bins", "trace_occupancy_failed",
                "trace_n_pooled_residuals", "trace_min_bin_occupancy", "trace_mean_bin_occupancy",
                "trace_max_bin_occupancy", "trace_sturges_bins", "trace_fd_bins",
                "trace_shared_residual_range_low", "trace_shared_residual_range_high")) {
    assert_true(!is.null(result2[[key]]), paste0("missing expected output '", key, "'"))
  }
  assert_true(is.integer(result2$n_bins_per_point), "n_bins_per_point should be an integer vector")
  assert_true(length(result2$n_bins_per_point) == bounds_2$max_n_points_candidate,
              "n_bins_per_point should be sized to max_n_points_candidate")
  assert_true(is.numeric(result2$shared_residual_range_low), "shared_residual_range_low should be numeric")
  assert_true(length(result2$shared_residual_range_low) == bounds_2$max_n_points_candidate,
              "shared_residual_range_low should be sized to max_n_points_candidate")
  assert_true(length(result2$shared_residual_range_high) == length(result2$shared_residual_range_low),
              "shared_residual_range_high shape matches shared_residual_range_low")
  assert_true(is.integer(result2$trace_selected_n_bins), "trace_selected_n_bins should be an integer matrix")
  assert_true(nrow(result2$trace_selected_n_bins) == bounds_2$max_n_points_candidate,
              "trace_selected_n_bins should have max_n_points_candidate rows")
  assert_true(is.logical(result2$trace_occupancy_failed), "trace_occupancy_failed should be logical")
  assert_true(all(dim(result2$trace_occupancy_failed) == dim(result2$trace_selected_n_bins)),
              "trace_occupancy_failed shape matches trace_selected_n_bins")
  for (key in c("trace_n_pooled_residuals", "trace_min_bin_occupancy", "trace_max_bin_occupancy",
                "trace_sturges_bins", "trace_fd_bins",
                "trace_shared_residual_range_low", "trace_shared_residual_range_high")) {
    assert_true(all(dim(result2[[key]]) == dim(result2$trace_selected_n_bins)),
                paste0(key, " shape mismatch"))
  }
  # The n_points leading entries of n_bins_per_point must match the sole admissible candidate's
  # own trace_selected_n_bins column (test_param_search_final_n_bins_matches_selected_trace_column
  # is the Fortran suite's rigorous version of this same wiring check).
  n_points_2 <- result2$n_points
  assert_true(all(result2$n_bins_per_point[1:n_points_2] == result2$trace_selected_n_bins[1:n_points_2, 1]),
              "n_bins_per_point matches the sole admissible candidate's trace column")

  # ============================================================
  # Test 5 -- bin_count_mode: every mode string is accepted (type/shape only; the Stone bin counts
  # themselves are the Fortran suite's job, test_param_search_stone_matches_standalone), an
  # unknown one rejected. Reuses Test 2's single-candidate setup.
  # ============================================================
  for (mode in BIN_COUNT_MODES) {
    result_mode <- run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                     n_bootstraps = 5L, join_method = "join_min",
                                                     max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                     max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                     min_residuals_per_bin = 0L, min_neighbor_overlap = 0.0,
                                                     random_seed = 1L, bin_count_mode = mode)
    n_points_mode <- result_mode$n_points
    assert_true(is.integer(result_mode$n_bins_per_point), paste(mode, "n_bins_per_point must be integer"))
    assert_equal_int(length(result_mode$n_bins_per_point), bounds_2$max_n_points_candidate,
                     paste(mode, "n_bins_per_point length"))
    assert_true(all(result_mode$n_bins_per_point[1:n_points_mode] >= 3 &
                    result_mode$n_bins_per_point[1:n_points_mode] <= 120),
                paste(mode, "bin counts within the default [m_min, m_max]"))
    assert_true(is.logical(result_mode$trace_occupancy_failed), paste(mode, "trace_occupancy_failed must be logical"))
    assert_true(ncol(result_mode$trace_selected_n_bins) >= 1L, paste(mode, "at least one traced candidate"))
    assert_true(all(dim(result_mode$trace_occupancy_failed) == dim(result_mode$trace_selected_n_bins)),
                paste(mode, "trace shapes"))
  }
  assert_error(run_js_comp_test_parameter_search(gene_means_2, residuals_2,
                                                 n_bootstraps = 5L, join_method = "join_min",
                                                 max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                 max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                 bin_count_mode = "nonsense"),
               "expected an unknown bin_count_mode string to be rejected before Fortran")

  # ============================================================
  # Test 6 -- neighborhood_size_mode: every mode string is accepted (type/shape only; the Fortran
  # suite's test_param_search_neighborhood_size_mode checks the grid it walks).
  # ============================================================
  for (mode in c("neighborhood_size_large", "neighborhood_size_small")) {
    result_size <- run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 10L, join_method = "join_min",
                                                     max_n_points_candidate = bounds$max_n_points_candidate,
                                                     max_n_neighbors_candidate = bounds$max_n_neighbors_candidate,
                                                     min_residuals_per_bin = 1000000L, random_seed = 1L,
                                                     neighborhood_size_mode = mode)
    assert_true(result_size$n_points >= 1L, paste(mode, "n_points"))
    assert_true(result_size$n_neighbors >= 1L, paste(mode, "n_neighbors"))
    assert_equal_int(length(result_size$n_bins_per_point), bounds$max_n_points_candidate, paste(mode, "length"))
  }
  assert_error(run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 10L, join_method = "join_min",
                                                 max_n_points_candidate = bounds$max_n_points_candidate,
                                                 max_n_neighbors_candidate = bounds$max_n_neighbors_candidate,
                                                 neighborhood_size_mode = "nonsense"),
               "expected an unknown neighborhood_size_mode string to be rejected before Fortran")

  # ============================================================
  # Test 7 -- delta_abs_tolerance is accepted (call + shape; test_param_search_delta_abs_tolerance
  # is the Fortran check), a negative one rejected. Reuses Test 2's single-candidate setup.
  # ============================================================
  result_tol <- run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps = 5L, join_method = "join_min",
                                                  max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                  max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                  min_residuals_per_bin = 0L, min_neighbor_overlap = 0.0,
                                                  random_seed = 1L, delta_abs_tolerance = 0.001)
  assert_true(result_tol$n_points >= 1L && result_tol$n_neighbors >= 1L, "tolerance: a candidate")
  assert_equal_int(dim(result_tol$trace_delta), c(2L, 1L), "tolerance: trace_delta shape")
  assert_error(run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps = 5L, join_method = "join_min",
                                                 max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                 max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                 delta_abs_tolerance = -0.1),
               "expected a negative delta_abs_tolerance to be rejected", ERR_INVALID_INPUT)

  # ============================================================
  # Test 8 -- divergence_mode: both strings accepted (call + shape; the values are the Fortran
  # suite's job), an unknown one rejected before Fortran. Reuses Test 2's setup.
  # ============================================================
  for (mode in c("divergence_symmetric", "divergence_pairwise_k2")) {
    result_div <- run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps = 5L,
                                                    join_method = "join_min",
                                                    max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                    max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                    min_residuals_per_bin = 0L, min_neighbor_overlap = 0.0,
                                                    random_seed = 1L, divergence_mode = mode)
    assert_equal_int(dim(result_div$best_candidate_pair_confidence_interval), c(2L, 2L), paste(mode, "CI shape"))
    assert_equal_int(dim(result_div$trace_global_js_divergence), c(2L, 1L), paste(mode, "trace shape"))
  }
  assert_error(run_js_comp_test_parameter_search(gene_means_2, residuals_2, n_bootstraps = 5L, join_method = "join_min",
                                                 max_n_points_candidate = bounds_2$max_n_points_candidate,
                                                 max_n_neighbors_candidate = bounds_2$max_n_neighbors_candidate,
                                                 divergence_mode = "no_such_mode"),
               "expected an unknown divergence_mode to be rejected before Fortran")

  # ============================================================
  # Test 9 -- grid_points_factor and grid_min_points: factor 6.7 and floor 240 give the 2000-gene
  # grid (300, 26), (240, 33); no candidate is admissible, so the first is returned. Capacities
  # sized for the default grid are too small for it: invalid input naming no argument.
  # ============================================================
  bounds_grid <- calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, grid_points_factor = 6.7,
                                                    grid_min_points = 240L)
  assert_equal_int(as.integer(c(bounds_grid$max_n_points_candidate, bounds_grid$max_n_neighbors_candidate)),
                   c(300L, 33L), "grid options: bounds")
  result_grid <- run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 10L, join_method = "join_min",
                                                   max_n_points_candidate = bounds_grid$max_n_points_candidate,
                                                   max_n_neighbors_candidate = bounds_grid$max_n_neighbors_candidate,
                                                   min_residuals_per_bin = 1000000L, random_seed = 1L,
                                                   grid_points_factor = 6.7, grid_min_points = 240L)
  assert_equal_int(as.integer(c(result_grid$n_points, result_grid$n_neighbors)), c(300L, 26L),
                   "grid options: the first candidate")
  undersized <- function() {
    run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 10L, join_method = "join_min",
                                      max_n_points_candidate = bounds$max_n_points_candidate,
                                      max_n_neighbors_candidate = bounds$max_n_neighbors_candidate,
                                      min_residuals_per_bin = 1000000L, random_seed = 1L,
                                      grid_points_factor = 6.7, grid_min_points = 240L)
  }
  assert_error(undersized(), "expected ERR_INVALID_INPUT for capacities below the optioned grid", ERR_INVALID_INPUT)
  err <- tryCatch({ undersized(); NULL }, error = function(e) e)
  assert_true(identical(err$argument, "max_n_points_candidate"), "expected the points capacity named")
  assert_error(run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 10L, join_method = "join_min",
                                                 max_n_points_candidate = bounds$max_n_points_candidate,
                                                 max_n_neighbors_candidate = bounds$max_n_neighbors_candidate,
                                                 grid_points_factor = -1.0),
               "expected ERR_INVALID_INPUT for a negative grid_points_factor", ERR_INVALID_INPUT)
}

test_run_js_comp_test_parameter_search_rejects_undersized_bounds <- function() {
  # A max_n_points_candidate or max_n_neighbors_candidate one below what
  # calc_js_comp_test_candidate_bounds returns for the gene count (199 and 5 for 300 genes: the
  # default grid is the single candidate (200, 6)) is rejected with invalid input, checked by the
  # search against the grid options, instead of being written past
  # (test_param_search_rejects_undersized_max_n_points_candidate and
  # test_param_search_rejects_undersized_max_n_neighbors_candidate).
  n_genes <- 300L
  n_reps <- 3L
  n_studies <- 2L
  gene_means <- matrix(rep(as.numeric(seq_len(n_genes)), n_studies), nrow = n_genes, ncol = n_studies)
  residuals <- array(rep(c(-0.5, 0.0, 0.5), n_genes * n_studies), dim = c(n_reps, n_genes, n_studies))

  bounds <- calc_js_comp_test_candidate_bounds(n_genes)
  assert_error(run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 5L, join_method = "join_min",
                                                 max_n_points_candidate = bounds$max_n_points_candidate - 1L,
                                                 max_n_neighbors_candidate = bounds$max_n_neighbors_candidate,
                                                 min_neighbor_overlap = 0.0, random_seed = 1L),
               "expected ERR_INVALID_INPUT for max_n_points_candidate below its bound", ERR_INVALID_INPUT)
  assert_error(run_js_comp_test_parameter_search(gene_means, residuals, n_bootstraps = 5L, join_method = "join_min",
                                                 max_n_points_candidate = bounds$max_n_points_candidate,
                                                 max_n_neighbors_candidate = bounds$max_n_neighbors_candidate - 1L,
                                                 min_neighbor_overlap = 0.0, random_seed = 1L),
               "expected ERR_INVALID_INPUT for max_n_neighbors_candidate below its bound", ERR_INVALID_INPUT)
}

run_all_tests()

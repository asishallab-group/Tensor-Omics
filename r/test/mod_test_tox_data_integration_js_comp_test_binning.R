# R binding tests for `estimate_bin_count`, `determine_bin_count_occupancy` and `determine_bin_count_stone` (module `tox_data_integration_js_comp_test_binning`):
# every published procedure can be called and returns the documented type and shape, and the
# documented errors are raised. Numerical correctness is the Fortran suite's job
# (test/mod_test_tox_data_integration_js_comp_test_binning/).
source("r/load_tensor_omics.R")
source("r/test_helpers.R")

test_estimate_bin_count <- function() {
  # NOTE: estimate_bin_count/estimate_bin_count_expert now return a named list with n_bins,
  # sturges_bins and fd_bins (Issue #187 checkpoint 1). Per this project's testing philosophy
  # (Fortran_Coding_Guides.pdf Sec 17.1), the R suite only checks call-ability, return
  # shape/type, and the n_bins == max(sturges_bins, fd_bins) structural invariant -- individual
  # numerical correctness of sturges_bins/fd_bins is the Fortran suite's job
  # (test/mod_test_tox_data_integration_js_comp_test_binning/).

  # ============================================================
  # Test 1 -- basic hand-computed (test_estimate_bin_count_basic_hand_computed):
  # Sturges gives 1 + nint(log(1)/LOG_2) = 1. 25th/75th percentiles (rank 3.25 and 7.75)
  # interpolate to -1.75 and 2.75, so the Freedman-Diaconis half-width is
  # (2.75 - (-1.75)) / 1^(1/3) = 4.5; with shared_residual_range=9.0, nint(9.0/4.5)=2.
  # ============================================================
  residuals <- c(-4, -3, -2, -1, 0, 1, 2, 3, 4, 5)

  out <- estimate_bin_count(residuals, max_n_reps_all_studies = 1, n_neighbors = 1,
                             shared_residual_range = 9.0)
  assert_equal_int(out$n_bins, 2L, "Test 1 failed: expected n_bins=2")
  assert_true(is.numeric(out$sturges_bins) && is.numeric(out$fd_bins),
              "Test 1 failed: sturges_bins/fd_bins must be numeric")
  assert_equal_int(out$n_bins, max(as.integer(out$sturges_bins), as.integer(out$fd_bins)),
                    "Test 1 failed: n_bins must equal max(sturges_bins, fd_bins)")

  residuals_perm <- order(residuals)
  out_expert <- estimate_bin_count_expert(residuals, residuals_perm, max_n_reps_all_studies = 1,
                                           n_neighbors = 1, shared_residual_range = 9.0)
  assert_equal_int(out_expert$n_bins, 2L, "Test 1 (expert) failed: expected n_bins=2")
  assert_equal_int(out_expert$n_bins, max(as.integer(out_expert$sturges_bins), as.integer(out_expert$fd_bins)),
                    "Test 1 (expert) failed: n_bins must equal max(sturges_bins, fd_bins)")

  # ============================================================
  # Test 2 -- all-NaN pool falls back to a single bin (test_estimate_bin_count_all_nan_gives_one_bin)
  # ============================================================
  residuals_nan <- rep(NaN, 4)
  out_nan <- estimate_bin_count(residuals_nan, max_n_reps_all_studies = 1, n_neighbors = 1,
                                 shared_residual_range = 9.0)
  assert_equal_int(out_nan$n_bins, 1L, "Test 2 failed: expected n_bins=1")
  assert_equal_int(as.integer(out_nan$sturges_bins), 1L, "Test 2 failed: expected sturges_bins=1")
  assert_equal_int(as.integer(out_nan$fd_bins), 1L, "Test 2 failed: expected fd_bins=1")

  # ============================================================
  # Test 3 -- clamped to MAX_N_BINS=256 (test_estimate_bin_count_clamped_to_max_n_bins)
  # ============================================================
  out_clamped <- estimate_bin_count(residuals, max_n_reps_all_studies = 1, n_neighbors = 1,
                                     shared_residual_range = 5000.0)
  assert_equal_int(out_clamped$n_bins, 256L, "Test 3 failed: expected n_bins=256")
  assert_equal_int(out_clamped$n_bins, max(as.integer(out_clamped$sturges_bins), as.integer(out_clamped$fd_bins)),
                    "Test 3 failed: n_bins must equal max(sturges_bins, fd_bins)")
}

test_determine_bin_count_occupancy <- function() {
  # Call-ability and return type/shape only, per this project's testing philosophy
  # (Fortran_Coding_Guides.pdf Sec 17.1) -- numerical branch coverage of Issue #187's
  # geometric-search-then-refinement algorithm is the Fortran suite's job
  # (test/mod_test_tox_data_integration_js_comp_test_binning/'s own 9 enumerated
  # test_determine_bin_count_occupancy_* tests).
  residuals <- seq(-60, 59, by = 1) # 120 values, matches a Fortran fixture

  out <- determine_bin_count_occupancy(residuals, max_n_reps_all_studies = 1, n_neighbors = 1)
  for (key in c("selected_n_bins", "occupancy_failed", "shared_residual_range_low", "shared_residual_range_high",
                "n_pooled_residuals", "min_bin_occupancy", "mean_bin_occupancy", "max_bin_occupancy",
                "sturges_bins", "fd_bins")) {
    assert_true(key %in% names(out), paste0("missing expected output key '", key, "'"))
  }
  assert_true(is.logical(out$occupancy_failed), "occupancy_failed should be logical")
  assert_equal_int(as.integer(out$n_pooled_residuals), 120L, "expected n_pooled_residuals=120")
  # Call-ability/type/shape only, per this project's testing philosophy (Fortran_Coding_Guides.pdf
  # Sec 17.1) -- shared_residual_range_low/high are now this neighborhood's own 5th/95th
  # percentiles (Step 3), and selected_n_bins is Issue #187's own occupancy-search result; the
  # exact numerical values for this fixture are hand-derived and asserted in the Fortran suite's
  # own test_occupancy_finds_valid_below_m_max, not here.
  assert_true(is.numeric(out$shared_residual_range_low), "shared_residual_range_low should be numeric")
  assert_true(is.numeric(out$shared_residual_range_high), "shared_residual_range_high should be numeric")
  assert_true(is.finite(out$shared_residual_range_low), "shared_residual_range_low must be finite")
  assert_true(is.finite(out$shared_residual_range_high), "shared_residual_range_high must be finite")
  assert_true(out$shared_residual_range_low < out$shared_residual_range_high,
              "shared_residual_range_low must be strictly below shared_residual_range_high on this non-degenerate fixture")
  assert_true(is.numeric(out$selected_n_bins), "selected_n_bins should be numeric")
  assert_true(as.integer(out$selected_n_bins) > 0L, "selected_n_bins must be positive")
  assert_true(!out$occupancy_failed, "occupancy should not fail on this dense fixture")

  # The expert entry point, given the same sorting permutation, must agree.
  residuals_perm <- order(residuals)
  out_expert <- determine_bin_count_occupancy_expert(residuals, residuals_perm, max_n_reps_all_studies = 1,
                                                       n_neighbors = 1)
  assert_equal_int(as.integer(out_expert$selected_n_bins), as.integer(out$selected_n_bins),
                    "expert entry point should agree with the plain one given the same sorted permutation")

  # All-NaN pool: occupancy_failed must be TRUE, and every occupancy diagnostic must be 0.
  residuals_nan <- rep(NaN, 4)
  out_nan <- determine_bin_count_occupancy(residuals_nan, max_n_reps_all_studies = 1, n_neighbors = 1)
  assert_true(out_nan$occupancy_failed, "all-NaN pool must FAIL")
  assert_equal_int(as.integer(out_nan$n_pooled_residuals), 0L, "expected n_pooled_residuals=0")
  assert_equal_int(as.integer(out_nan$min_bin_occupancy), 0L, "expected min_bin_occupancy=0")
  assert_equal_int(as.integer(out_nan$max_bin_occupancy), 0L, "expected max_bin_occupancy=0")
  assert_equal_numeric(out_nan$shared_residual_range_low, 0.0, msg = "expected shared_residual_range_low=0")
  assert_equal_numeric(out_nan$shared_residual_range_high, 0.0, msg = "expected shared_residual_range_high=0")
}

test_determine_bin_count_stone <- function() {
  # Call-ability and return type/shape only, per this project's testing philosophy
  # (Fortran_Coding_Guides.pdf Sec 17.1) -- the numerics of Stone's rule are the Fortran suite's
  # job (test/mod_test_tox_data_integration_js_comp_test_binning/'s own test_stone_* tests).
  set.seed(7)
  residuals <- rnorm(300)
  residual_to_study <- sample(rep(1:3, times = c(120, 60, 120)))

  for (mode in c("bin_count_stone_equal", "bin_count_stone_size_weighted", "bin_count_stone_pooled")) {
    out <- determine_bin_count_stone(residuals, residual_to_study, n_studies = 3L, max_n_reps_all_studies = 1L,
                                     n_neighbors = 1L, bin_count_mode = mode)
    for (key in c("selected_n_bins", "stone_failed", "shared_residual_range_low", "shared_residual_range_high",
                  "n_pooled_residuals", "min_bin_occupancy", "mean_bin_occupancy", "max_bin_occupancy",
                  "sturges_bins", "fd_bins")) {
      assert_true(key %in% names(out), paste0("missing expected output key '", key, "' (", mode, ")"))
    }
    assert_true(is.logical(out$stone_failed), paste("stone_failed should be logical", mode))
    assert_true(is.numeric(out$selected_n_bins), paste("selected_n_bins should be numeric", mode))
    assert_true(is.numeric(out$mean_bin_occupancy), paste("mean_bin_occupancy should be numeric", mode))
    assert_true(!out$stone_failed, paste("Stone should not fail on this dense fixture", mode))
    assert_true(out$selected_n_bins >= 3 && out$selected_n_bins <= 120,
                paste("selected_n_bins within [m_min, m_max]", mode))
    assert_true(out$shared_residual_range_low < out$shared_residual_range_high,
                paste("non-degenerate range expected", mode))
  }

  # The default mode is accepted without being named.
  out <- determine_bin_count_stone(residuals, residual_to_study, n_studies = 3L, max_n_reps_all_studies = 1L,
                                   n_neighbors = 1L)
  assert_true(!out$stone_failed, "default mode should not fail")

  # The expert entry point, given the same sorting permutation, must agree.
  out_expert <- determine_bin_count_stone_expert(residuals, order(residuals), residual_to_study, n_studies = 3L,
                                                 max_n_reps_all_studies = 1L, n_neighbors = 1L)
  assert_equal_int(as.integer(out_expert$selected_n_bins), as.integer(out$selected_n_bins),
                   "expert entry point should agree with the plain one given the same sorted permutation")

  # An unknown mode string, and the occupancy mode (not a Stone mode), are rejected before Fortran.
  assert_error(determine_bin_count_stone(residuals, residual_to_study, n_studies = 3L, max_n_reps_all_studies = 1L,
                                         n_neighbors = 1L, bin_count_mode = "bin_count_occupancy"),
               "expected the occupancy mode to be rejected")
  assert_error(determine_bin_count_stone(residuals, residual_to_study, n_studies = 3L, max_n_reps_all_studies = 1L,
                                         n_neighbors = 1L, bin_count_mode = "nonsense"),
               "expected an unknown mode string to be rejected")
  # A study label outside [1, n_studies] is invalid input.
  assert_error(determine_bin_count_stone(residuals, residual_to_study, n_studies = 2L, max_n_reps_all_studies = 1L,
                                         n_neighbors = 1L),
               "expected ERR_INVALID_INPUT for a label above n_studies", ERR_INVALID_INPUT)

  # All-NaN pool: the search fails.
  out_nan <- determine_bin_count_stone(rep(NaN, 4), c(1L, 2L, 1L, 2L), n_studies = 2L,
                                       max_n_reps_all_studies = 1L, n_neighbors = 1L)
  assert_true(out_nan$stone_failed, "all-NaN pool must fail")
}

run_all_tests()

source("r/load_tensor_omics.R")
source("r/test_helpers.R")

TOL <- 1e-12

# Test determine_shared_residual_range (the plain, auto-sorting tier) directly, by cross-checking
# it against the already-tested _expert tier given the same pool pre-sorted.
test_determine_shared_residual_range <- function() {
  pool <- c(1.0, 5.0, 3.0, 8.0, 2.0, 7.0, 4.0)
  perm <- order(pool)

  R_plain <- determine_shared_residual_range(pool, 0.95)
  R_expert <- determine_shared_residual_range_expert(pool, perm, 0.95)
  assert_true(abs(R_plain - R_expert) < TOL)

  # Default residual_range_quantile (0.95)
  R_plain_default <- determine_shared_residual_range(pool)
  assert_true(abs(R_plain_default - R_expert) < TOL)
}

test_determine_study_shared_residual_range <- function() {

  # Helper
  approx_equal <- function(a, b) abs(a - b) < TOL

  # Test 1 — Basic correctness
  S1 <- array(c(
    1,2,3,4,
    5,6,-7,8,
    9,10,11,12,
    1,1,1,1
  ), dim = c(4, 2, 2))

  S2 <- array(c(
    2,-4,6,8,
    1,3,5,7,
    9,0,1,2
  ), dim = c(3, 2, 2))

  R <- determine_study_shared_residual_range(S1, S2, 0.95)
  assert_true(approx_equal(R, 10.65), "Test 1 failed: expected ~10.65")

  # Test 2 — Custom quantile
  R <- determine_study_shared_residual_range(S1, S2, 0.5)
  assert_true(approx_equal(R, 4.0), "Test 2 failed: expected ~4.0")

  # Test 3 — Quantile < 0 → error
  assert_error(
    determine_study_shared_residual_range(S1, S2, -1),
    "Test 3 failed: expected error for negative quantile", ERR_INVALID_INPUT
  )

  # Test 4 — Quantile > 1 → error
  assert_error(
    determine_study_shared_residual_range(S1, S2, 1.5),
    "Test 4 failed: expected error for quantile > 1", ERR_INVALID_INPUT
  )

  # Test 5 — NaNs ignored
  S1 <- array(c(
    NA_real_,2,3,
    4,5,6,
    -7,8,-11,
    9,10,12,
    1,1,1,1
  ), dim = c(4,2,2))
  S2 <- array(c(
    -1,2,3,
    4,5,6,
    -7,8,-11,
    9,10,NA_real_
  ), dim = c(3,2,2))

  R <- determine_study_shared_residual_range(S1, S2, 0.95)
  assert_true(approx_equal(R, 11.0), "Test 5 failed: expected ~11.0")

  # Test 6 — All zeros
  S1 <- array(0, dim = c(4,2,2))
  S2 <- array(0, dim = c(3,2,2))
  R <- determine_study_shared_residual_range(S1, S2, 0.95)
  assert_true(approx_equal(R, 0.0), "Test 6 failed: expected 0")

  # Test 7 — Single residual
  S1 <- array(3, dim = c(1, 1, 1))
  S2 <- array(-4, dim = c(1, 1, 1))
  R <- determine_study_shared_residual_range(S1, S2, 0.95)
  assert_true(approx_equal(R, 3.95), "Test 7 failed: expected ~3.95")
}

test_determine_shared_residual_range_expert <- function() {
  TOL <- 1e-12
  approx_equal <- function(a, b) abs(a - b) < TOL

  make_pool <- function(S1, S2) {
    pool <- abs(c(S1, S2))
     perm <- order(pool)
    list(pool = pool, perm = perm)
  }

  S1 <- array(c(
    1,2,3,4,
    5,6,-7,8,
    9,10,11,12,
    1,1,1,1
  ), dim = c(4, 2, 2))

  S2 <- array(c(
    2,-4,6,8,
    1,3,5,7,
    9,0,1,2
  ), dim = c(3, 2, 2))

  pp <- make_pool(S1, S2)

  # Test 1
  R <- determine_shared_residual_range_expert(pp$pool, pp$perm, 0.95)
  assert_true(approx_equal(R, 10.65), "Test 1 failed")

  # Test 2
  R <- determine_shared_residual_range_expert(pp$pool, pp$perm, 0.5)
  assert_true(approx_equal(R, 4.0), "Test 2 failed")

  # Test 3
  assert_error(
    determine_shared_residual_range_expert(pp$pool, pp$perm, -1),
    "Test 3 failed", ERR_INVALID_INPUT
  )

  # Test 4
  assert_error(
    determine_shared_residual_range_expert(pp$pool, pp$perm, 1.5),
    "Test 4 failed", ERR_INVALID_INPUT
  )

  # Test 5 — NaNs ignored
  S1 <- array(c(
    NA_real_,2,3,
    4,5,6,
    -7,8,-11,
    9,10,12,
    1,1,1,1
  ), dim = c(4,2,2))
  S2 <- array(c(
    -1,2,3,
    4,5,6,
    -7,8,-11,
    9,10,NA_real_
  ), dim = c(3,2,2))

  pp <- make_pool(S1, S2)
  R <- determine_shared_residual_range_expert(pp$pool, pp$perm, 0.95)
  assert_true(approx_equal(R, 11.0), "Test 5 failed")

  # Test 6 — All zeros
  S1 <- array(0, dim = c(4,2,2))
  S2 <- array(0, dim = c(3,2,2))
  pp <- make_pool(S1, S2)
  R <- determine_shared_residual_range_expert(pp$pool, pp$perm, 0.95)
  assert_true(approx_equal(R, 0.0), "Test 6 failed")

  # Test 7 — Single residual
  S1 <- array(3, dim = c(1, 1, 1))
  S2 <- array(-4, dim = c(1, 1, 1))
  pp <- make_pool(S1, S2)
  R <- determine_shared_residual_range_expert(pp$pool, pp$perm, 0.95)
  assert_true(approx_equal(R, 3.95), "Test 7 failed")
}

test_tox_build_residual_histograms <- function() {
    n_reps      <- 3
    n_neighbors <- 2
    n_points    <- 3
    n_bins      <- 4
    n_bins_per_point <- rep(as.integer(n_bins), n_points)
    Rval        <- 2.0
    R_low       <- rep(-Rval, n_points)
    R_high      <- rep(Rval, n_points)

    # ============================================================
    # Test 1 — Simple symmetric case, no NaNs
    # ============================================================
    E <- array(0, dim = c(n_reps, n_neighbors, n_points))

    E[,1,1] <- c(-2.0, -0.5, 0.2)
    E[,2,1] <- c( 1.7,  0.9, -1.2)
    E[,,2]  <- 0.0
    E[,1,3] <- c( 2.5, -3.0, 1.2)
    E[,2,3] <- c( 0.4, -0.1, 0.0)

    neighbor_mask <- array(FALSE, dim = c(n_neighbors, n_points))

    out <- build_residual_histograms(
        E, R_low, R_high, n_bins, n_bins_per_point, neighbor_mask = neighbor_mask
    )

    counts   <- out$counts
    pmf      <- out$pmf
    included <- out$included_n_residuals

    assert_true(all(counts == 0), "All counts should be zero")
    assert_true(all(abs(pmf - 0.0) < 1e-12), "All pmfs should be zero")
    assert_true(all(included == 0), "All included should be zero")

    filtered <- function(E, R_low, R_high, n_bins, n_bins_per_point) {
        build_residual_histograms(
            E, R_low, R_high, n_bins, n_bins_per_point,
            neighbor_mask = matrix(TRUE, nrow = dim(E)[2], ncol = dim(E)[3])
        )
    }

    for (func in list(build_residual_histograms, filtered)) {

        E <- array(0, dim = c(n_reps, n_neighbors, n_points))
        E[,1,1] <- c(-2.0, -0.5, 0.2)
        E[,2,1] <- c( 1.7,  0.9, -1.2)
        E[,,2]  <- 0.0
        E[,1,3] <- c( 2.5, -3.0, 1.2)
        E[,2,3] <- c( 0.4, -0.1, 0.0)

        out <- func(E, R_low, R_high, n_bins, n_bins_per_point)
        counts   <- out$counts
        pmf      <- out$pmf
        included <- out$included_n_residuals

        expected_counts <- matrix(
            c(2L,1L,2L,1L,
              0L,0L,6L,0L,
              1L,1L,2L,2L),
            nrow = n_points, byrow = TRUE
        )

        expected_pmf <- expected_counts / 6

        assert_equal_int(out$counts, expected_counts, "Test 1: counts mismatch")
        assert_equal_numeric(out$pmf, expected_pmf, "Test 1: pmf mismatch")
        assert_equal_int(out$included, as.integer(c(6,6,6)), "Test 1: included mismatch")

        # ============================================================
        # Test 2 — NaNs must be ignored
        # ============================================================
        E[,,] <- 0
        E[1,1,1] <- NaN
        E[3,1,1] <- NaN
        E[2,1,2] <- NaN
        E[3,2,3] <- NaN

        out <- func(E, R_low, R_high, n_bins, n_bins_per_point)
        counts   <- out$counts
        pmf      <- out$pmf
        included <- out$included_n_residuals

        expected_counts <- matrix(
            as.integer(
            c(0,0,4,0,
              0,0,5,0,
              0,0,5,0)
            ),
            nrow = 3, byrow = TRUE
        )

        expected_pmf <- matrix(
            c(0,0,1,0,
              0,0,1,0,
              0,0,1,0),
            nrow = 3, byrow = TRUE
        )
        assert_equal_int(out$counts, expected_counts, "Test 2: counts mismatch")
        assert_equal_int(out$pmf, expected_pmf, "Test 2: pmf mismatch")
        assert_equal_int(out$included, as.integer(c(4,5,5)), "Test 2: included mismatch")

        # ============================================================
        # Test 3 — All NaN → pmf = 0, counts = 0, included = 0
        # ============================================================
        E[,,] <- NaN

        out <- func(E, R_low, R_high, n_bins, n_bins_per_point)
        assert_true(all(out$counts == 0), "test 3: All counts should be zero")
        assert_true(all(abs(out$pmf - 0.0) < 1e-12), "test 3: All pmfs should be zero")
        assert_true(all(out$included == 0), "test 3: All included should be zero")

        # ============================================================
        # Test 4 — Residuals exactly on boundaries
        # ============================================================
        E <- array(c(
          -2,-1,0,1,2,0,
          -2,-1,0,1,2,0,
          -2,-1,0,1,2,0
        ), dim = c(3,2,3))

        out <- func(E, R_low, R_high, n_bins, n_bins_per_point)
        counts   <- out$counts
        pmf      <- out$pmf
        included <- out$included_n_residuals

        expected_counts <- matrix(
            as.integer(
            c(1,1,2,2,
              1,1,2,2,
              1,1,2,2)
            ),
            nrow = 3, byrow = TRUE
        )

        expected_pmf <- expected_counts / 6

        assert_equal_int(out$counts, expected_counts, "Test 4: counts mismatch")
        assert_equal_int(out$pmf, expected_pmf, "Test 4: pmf mismatch")
        assert_equal_int(out$included, as.integer(c(6,6,6)), "Test 4: included mismatch")
    }
}

test_compute_divergence_per_reference_point <- function() {
  TOL <- 1e-12
  approx_equal <- function(a, b) abs(a - b) < TOL

  # Test 1 — identical PMFs
  p <- matrix(c(
    0.1,0.2,0.3,0.4,
    0.25,0.25,0.25,0.25,
    1,0,0,0
  ), 3, 4, byrow = TRUE)

  q <- p

  jsd <- compute_divergence_per_reference_point(p, q)
  assert_true(all(abs(jsd) < TOL), "Test 1 failed")

  # Test 2 — disjoint PMFs
  p <- matrix(0, 3, 4)
  q <- matrix(0, 3, 4)
  p[1,1] <- 1
  q[1,2] <- 1

  jsd <- compute_divergence_per_reference_point(p, q)
  assert_true(approx_equal(jsd[1], log(2) / log(2)), "Test 2 failed")  # rescaled onto 0..1: log(2)/log(2) = 1.0
  assert_true(jsd[2] == 0, "Test 2 row 2 failed")
  assert_true(jsd[3] == 0, "Test 2 row 3 failed")

  # Test 3 — partial overlap
  p <- matrix(0, 3, 4)
  q <- matrix(0, 3, 4)
  p[1,] <- c(0.5,0.5,0,0)
  q[1,] <- c(0,1,0,0)

  jsd <- compute_divergence_per_reference_point(p, q)

  expected <- (0.5 * (
    0.5 * log(2) +
    0.5 * log(2/3) +
    log(1/0.75)
  )) / log(2)  # rescaled onto 0..1 by dividing through LOG_2 = log(2)

  assert_true(approx_equal(jsd[1], expected), "Test 3 failed")

  # Test 4 — zero-probability bins
  p <- matrix(0, 3, 4)
  q <- matrix(0, 3, 4)
  p[1,1] <- 1
  q[1,3] <- 1

  jsd <- compute_divergence_per_reference_point(p, q)
  assert_true(approx_equal(jsd[1], log(2) / log(2)), "Test 4 failed")  # rescaled onto 0..1: log(2)/log(2) = 1.0

  # Test 5 — mixed patterns
  p <- matrix(
    c(
      0.2, 0.3, 0.5,
      0.0, 1.0, 0.0,
      0.0, 0.0, 0.25,
      0.25, 0.25, 0.25
    ),
    nrow = 3,
    ncol = 4
  )

  q <- matrix(
    c(
      0.2, 0.3, 0.5,
      0.0, 0.0, 1.0,
      0.0, 0.0, 0.25,
      0.25, 0.25, 0.25
    ),
    nrow = 3,
    ncol = 4
  )

  jsd <- compute_divergence_per_reference_point(p, q)

  assert_true(approx_equal(jsd[2], (0.5 * log(2)) / log(2)), "Test 5 row 2 failed")  # rescaled: 0.5*log(2)/log(2) = 0.5
  assert_true(approx_equal(jsd[3], (0.5 * log(2)) / log(2)), "Test 5 row 3 failed")
}

test_compute_weighted_global_divergence <- function() {
  TOL <- 1e-12
  approx_equal <- function(a, b) abs(a - b) < TOL

  # Test 1 — uniform weights
  jsd <- c(0.1,0.2,0.3,0.4)
  n1 <- c(5L,5L,5L,5L)
  n2 <- c(5L,5L,5L,5L)
  out <- compute_weighted_global_divergence(jsd, n1, n2)

  assert_true(all(out$weights == 0.25), "Test 1 weights mismatch")
  assert_true(approx_equal(out$global_js_divergence, 0.25), "Test 1 global JSD mismatch")

  # Test 2 — unequal sample counts
  jsd <- c(1,2,3,4)
  n1 <- c(10L,20L,30L,40L)
  n2 <- c(0L,10L,10L,10L)

  out <- compute_weighted_global_divergence(jsd, n1, n2)

  expected_w <- c(10,30,40,50) / 130
  assert_true(all(abs(out$weights - expected_w) < TOL), "Test 2 weights mismatch")

  expected <- sum(jsd * expected_w)
  assert_true(approx_equal(out$global_js_divergence, expected), "Test 2 global JSD mismatch")

  # Test 3 — zero-sample neighborhoods
  jsd <- c(0.5,1.0,2.0,4.0)
  n1 <- c(0L,10L,0L,5L)
  n2 <- c(0L,0L,0L,5L)

  out <- compute_weighted_global_divergence(jsd, n1, n2)

  expected_w <- c(0,0.5,0,0.5)
  assert_true(all(abs(out$weights - expected_w) < TOL), "Test 3 weights mismatch")
  assert_true(approx_equal(out$global_js_divergence, 2.5), "Test 3 global JSD mismatch")

  # Test 4 — all zero samples
  jsd <- c(1,2,3,4)
  n1 <- c(0L,0L,0L,0L)
  n2 <- c(0L,0L,0L,0L)

  out <- compute_weighted_global_divergence(jsd, n1, n2)

  assert_true(all(out$weights == 0), "Test 4 weights mismatch")
  assert_true(out$global_js_divergence == 0, "Test 4 global JSD mismatch")

  # Test 5 — mixed jsd values, mixed sample counts
  jsd <- c(0.0, 0.5, 1.0, 2.0)
  n1  <- c(5L, 0L, 10L, 5L)
  n2  <- c(5L, 5L,  0L, 5L)

  out <- compute_weighted_global_divergence(jsd, n1, n2)

  expected_w <- c(10, 5, 10, 10) / 35
  assert_true(all(abs(out$weights - expected_w) < TOL),
             "Test 5 failed: weights mismatch")

  expected <- sum(jsd * expected_w)
  assert_true(abs(out$global_js_divergence - expected) < TOL,
             "Test 5 failed: global JSD mismatch")
}

test_calc_pmf <- function() {
  TOL <- 1e-12

  # ============================================================
  # Test 1 — matches build_residual_histograms's own basic fixture (see
  # test_tox_build_residual_histograms Test 1 above): feeding it the exact counts/
  # included_n_reps that routine produces must reproduce that fixture's expected pmf exactly.
  # ============================================================
  counts <- matrix(
      as.integer(
      c(2,1,2,1,
        0,0,6,0,
        1,1,2,2)
      ),
      nrow = 3, byrow = TRUE
  )
  included_n_reps <- as.integer(c(6, 6, 6))

  expected_pmf <- counts / matrix(included_n_reps, nrow = 3, ncol = 4)

  pmf <- calc_pmf(counts, included_n_reps)
  assert_equal_numeric(pmf, expected_pmf, tol = TOL, msg = "Test 1: pmf mismatch")

  # ============================================================
  # Test 2 — a reference point with zero included replicates (every residual there was NaN)
  # must report an all-zero pmf row rather than dividing by zero.
  # ============================================================
  counts <- matrix(as.integer(c(3, 5, 0, 0)), nrow = 2, byrow = TRUE)
  included_n_reps <- as.integer(c(8, 0))

  expected_pmf <- matrix(c(0.375, 0.625, 0.0, 0.0), nrow = 2, byrow = TRUE)

  pmf <- calc_pmf(counts, included_n_reps)
  assert_equal_numeric(pmf, expected_pmf, tol = TOL, msg = "Test 2: pmf mismatch")

  # ============================================================
  # Test 3 — counts is documented as non-negative; a negative entry must be rejected.
  # ============================================================
  counts <- matrix(as.integer(-1), nrow = 1, ncol = 1)
  included_n_reps <- as.integer(1)

  assert_error(
    calc_pmf(counts, included_n_reps),
    "Test 3 failed: expected ERR_INVALID_INPUT", ERR_INVALID_INPUT
  )
}

# test_gjct_permutation_test was removed here: gjct_permutation_test was replaced by a K-study,
# consensus-based version (see tox_data_integration_js_comp_test) -- the old 2-study test that
# lived in this file was removed rather than adapted, since the signature is unrelated. Its own
# direct test coverage now lives in mod_test_data_integration_stats.R.

# an optional mask was compared with nothing, and a 1x1 one read past (#221 attack-shape F1);
# adapted to this branch's signature: build_residual_histograms takes the range bounds and the
# per-point bin counts
test_a_mask_smaller_than_its_neighbourhoods_is_refused <- function() {
  small <- matrix(TRUE, 1, 1)
  assert_error(build_residual_histograms(array(0, dim = c(1L, 2L, 4L)), rep(-2.0, 4L), rep(2.0, 4L), 4L,
                                         rep(4L, 4L), neighbor_mask = small),
               "a 1x1 mask for 2x4 neighbourhoods must be refused")
}

test_create_mean_pmf <- function() {
  # ============================================================
  # Test 1 -- two studies, hand-computed (test_create_mean_pmf_two_studies_hand_computed):
  # mean_pmf = ([0.3,0.7]+[0.5,0.5])/2 = [0.4,0.6], mean_pmf_counts=[8,12], included=20.
  # ============================================================
  pmfs <- array(0, dim = c(1, 2, 2))
  pmfs[1, , 1] <- c(0.3, 0.7)
  pmfs[1, , 2] <- c(0.5, 0.5)
  counts <- array(0L, dim = c(1, 2, 2))
  counts[1, , 1] <- c(3L, 7L)
  counts[1, , 2] <- c(5L, 5L)
  included_n_reps <- matrix(c(10L, 10L), nrow = 1)

  result <- create_mean_pmf(pmfs, counts, included_n_reps)
  assert_equal_numeric(result$mean_pmf[1, ], c(0.4, 0.6), TOL, "Test 1 failed: mean_pmf mismatch")
  assert_equal_int(as.integer(result$mean_pmf_counts[1, ]), c(8L, 12L), "Test 1 failed: mean_pmf_counts mismatch")
  assert_equal_int(as.integer(result$mean_pmf_included_n_reps[1]), 20L,
                    "Test 1 failed: mean_pmf_included_n_reps mismatch")

  # ============================================================
  # Test 2 -- three studies, DOCUMENTS THE KNOWN LIMITATION: averages over ALL studies including
  # self, not a true leave-one-out background (test_create_mean_pmf_three_studies_includes_self).
  # ============================================================
  pmfs3 <- array(0, dim = c(1, 2, 3))
  pmfs3[1, , 1] <- c(0.2, 0.8)
  pmfs3[1, , 2] <- c(0.4, 0.6)
  pmfs3[1, , 3] <- c(0.9, 0.1)
  counts3 <- array(0L, dim = c(1, 2, 3))
  counts3[1, , 1] <- c(2L, 8L)
  counts3[1, , 2] <- c(4L, 6L)
  counts3[1, , 3] <- c(9L, 1L)
  included_n_reps3 <- matrix(c(10L, 10L, 10L), nrow = 1)

  result3 <- create_mean_pmf(pmfs3, counts3, included_n_reps3)
  assert_equal_numeric(result3$mean_pmf[1, ], c(0.5, 0.5), TOL, "Test 2 failed: mean_pmf mismatch")
  assert_equal_int(as.integer(result3$mean_pmf_counts[1, ]), c(15L, 15L), "Test 2 failed: mean_pmf_counts mismatch")
  assert_equal_int(as.integer(result3$mean_pmf_included_n_reps[1]), 30L,
                    "Test 2 failed: mean_pmf_included_n_reps mismatch")

  leave_one_out_study1 <- (c(0.4, 0.6) + c(0.9, 0.1)) / 2.0
  assert_true(abs(result3$mean_pmf[1, 1] - leave_one_out_study1[1]) > TOL,
              "Test 2 failed: mean_pmf must differ from the leave-one-out background -- known limitation was fixed "
              %+% "without updating this test")

  # ============================================================
  # Test 3 -- validation: pmfs must be in [0,1], counts must be non-negative
  # (test_create_mean_pmf_validation)
  # ============================================================
  pmfs_bad <- array(1.5, dim = c(1, 1, 1))
  counts_bad <- array(1L, dim = c(1, 1, 1))
  included_n_reps_bad <- matrix(1L, nrow = 1)
  assert_error(create_mean_pmf(pmfs_bad, counts_bad, included_n_reps_bad),
               "Test 3 failed: expected ERR_INVALID_INPUT for pmf above 1.0", ERR_INVALID_INPUT)

  pmfs_ok <- array(0.5, dim = c(1, 1, 1))
  counts_neg <- array(-1L, dim = c(1, 1, 1))
  assert_error(create_mean_pmf(pmfs_ok, counts_neg, included_n_reps_bad),
               "Test 3 failed: expected ERR_INVALID_INPUT for negative count", ERR_INVALID_INPUT)
}

test_create_mean_pmf_rejects_zero_included_n_reps <- function() {
  # Every study needs at least one included residual at every reference point, so a single 0 in
  # included_n_reps is rejected on that argument
  # (test_create_mean_pmf_rejects_zero_included_n_reps in the Fortran suite).
  pmfs <- array(0.0, dim = c(2, 2, 2))
  pmfs[1, , 1] <- c(0.5, 0.5)
  pmfs[2, , 1] <- c(0.25, 0.75)
  pmfs[1, , 2] <- c(1.0, 0.0)
  counts <- array(0L, dim = c(2, 2, 2))
  counts[1, , 1] <- c(1L, 1L)
  counts[2, , 1] <- c(1L, 3L)
  counts[1, , 2] <- c(2L, 0L)
  included_n_reps <- matrix(c(2L, 4L, 2L, 0L), nrow = 2)

  call <- function() {
    create_mean_pmf(pmfs, counts, included_n_reps)
  }
  assert_error(call(), "expected ERR_INVALID_INPUT for a study without a residual at a point", ERR_INVALID_INPUT)
  err <- tryCatch({ call(); NULL }, error = function(e) e)
  assert_true(identical(err$argument, "included_n_reps"), "expected the error on included_n_reps")
}

run_all_tests()

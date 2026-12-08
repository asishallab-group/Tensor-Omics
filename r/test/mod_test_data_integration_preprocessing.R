# test_tox_jensen_shannon_test.R
source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# Test 1: Basic compute_gene_means
test_compute_gene_means_basic <- function() {
  
  # Create simple expression matrix: 3 replicates, 4 genes
  expr <- matrix(c(
    10, 20, 30, 40,
    12, 22, 32, 42,
    14, 24, 34, 44
  ), nrow = 3, ncol = 4, byrow = TRUE)
  
  result <- compute_gene_means(expr)
  
  # Verify calculations
  expected <- c(12, 22, 32, 42)  # (10+12+14)/3 = 12, etc.
  assert_true(all(abs(result - expected) < 1e-12))
  
}

# Test 2: compute_gene_means with NA values
test_compute_gene_means_with_na <- function() {
  
  expr <- matrix(c(
    10,  20,  NA,  40,
    12,  NA,  32,  42,
    14,  24,  34,  NA
  ), nrow = 3, ncol = 4, byrow = TRUE)
  
  result <- compute_gene_means(expr)
  
  # Verify calculations (skip NA values)
  # Gene 1: (10+12+14)/3 = 12
  # Gene 2: (20+24)/2 = 22 (NA excluded)
  # Gene 3: (32+34)/2 = 33 (NA excluded)
  # Gene 4: (40+42)/2 = 41 (NA excluded)
  expected <- c(12, 22, 33, 41)
  assert_true(all(abs(result - expected) < 1e-12, na.rm = TRUE))
  
}

# Test 3: Basic compute_residuals
test_compute_residuals_basic <- function() {
  
  expr <- matrix(c(
    10, 20, 30,
    12, 22, 32,
    14, 24, 34
  ), nrow = 3, ncol = 3, byrow = TRUE)
  
  means <- c(12, 22, 32)  # Known means
  result <- compute_residuals(expr, means)
  
  # Verify calculations: residuals = expr - means
  expected <- matrix(c(
    10-12, 20-22, 30-32,
    12-12, 22-22, 32-32,
    14-12, 24-22, 34-32
  ), nrow = 3, ncol = 3, byrow = TRUE)
  
  assert_true(all(abs(result - expected) < 1e-12))
  
}

# Test 4: Basic pool_study_means
test_pool_study_means_basic <- function() {

  mean_S1 <- c(10, 12, 14, NA, 18)
  mean_S2 <- c(20, 22, NA, 26, 28)
  n_points <- 3

  result <- pool_study_means(mean_S1, mean_S2, n_points)

  # Verify
  # Non-NA values: 10,12,14,18 from S1 and 20,22,26,28 from S2 = 8 total
  assert_true(result$n_pool == 8)
  assert_true(length(result$x_star) == n_points)

}

# Test 4b: pool_means (the plain, auto-sorting tier) directly.
# Call-ability and shape, plus the case the Fortran test test_pool_means_uses_bare_fraction_level
# (test/mod_test_data_integration.F90) pins exactly: n_points=647 on the sequential pool
# [1.0, ..., 1000.0], where reference point 216 lies at rank 334, since the level is the bare
# fraction 216/648.
test_pool_means_uses_bare_fraction_level <- function() {

  pooled_means <- as.numeric(1:1000)
  n_points <- 647

  result <- pool_means(pooled_means, n_points)

  assert_true(result$n_pool == 1000)
  assert_true(length(result$x_star) == n_points)
  assert_true(abs(result$x_star[216] - 334.0) < 1e-12)

}

# Test 5: Basic construct_neighborhoods
test_construct_neighborhoods_basic <- function() {
  
  # Small test case
  n_points <- 3
  x_star <- c(10, 20, 30)  # Reference points
  
  # 5 genes, 2 replicates
  mean_S <- c(8, 12, 18, 22, 28)
  resid_S <- matrix(c(
    1, -1, 2, -2, 3,
    -1, 1, -2, 2, -3
  ), nrow = 2, ncol = 5, byrow = TRUE)
  
  n_pool <- 10  # Arbitrary value for test
  
  # the routine takes the actual neighbour count now, not a desired size
  n_neighbors <- calc_neighborhood_size(n_pool, length(x_star), mean_S, n_pool)
  result <- construct_neighborhoods(x_star, mean_S, resid_S, n_neighbors)
  force(result)
}

# Test: construct_neighborhoods_ranged / _expert basic two-point case, hand-computed from a
# sorted mean_S with no ties.
test_construct_neighborhoods_ranged_basic <- function() {

  x_star <- c(2.0, 10.0)
  mean_S <- c(1.0, 2.5, 9.0, 10.5, 20.0)
  mean_S_perm <- as.integer(c(1, 2, 3, 4, 5))  # already ascending, no ties
  n_neighbors <- 2L

  # The plain entry point sorts mean_S itself; mean_S_perm is unused here.
  plain <- function(x_star, mean_S, mean_S_perm, n_neighbors) {
    construct_neighborhoods_ranged(x_star, mean_S, n_neighbors)
  }

  for (func in list(construct_neighborhoods_ranged_expert, plain)) {
    result <- func(x_star, mean_S, mean_S_perm, n_neighbors)

    # x_star[1]=2.0: distances to [1,2.5,9,10.5,20] are [1,0.5,7,8.5,18] -> nearest are gene 2, then gene 1
    assert_true(all(result$neighborhood_indices[, 1] == c(2, 1)), "indices for point 1")
    assert_true(all(result$neighborhood_range[, 1] == c(1, 2)), "range for point 1")

    # x_star[2]=10.0: distances to [1,2.5,9,10.5,20] are [9,7.5,1,0.5,10] -> nearest are gene 4, then gene 3
    assert_true(all(result$neighborhood_indices[, 2] == c(4, 3)), "indices for point 2")
    assert_true(all(result$neighborhood_range[, 2] == c(3, 4)), "range for point 2")
  }
}

# Test: three genes tie on the same mean at the boundary of a single-neighbor neighborhood: only
# one of them is picked as the neighbor, but neighborhood_range must still be extended to span
# all three, because a later admissibility gate reasons about the range, not just the picked
# neighbor.
test_construct_neighborhoods_ranged_tie_extends_range <- function() {

  x_star <- c(3.0)
  mean_S <- c(1.0, 3.0, 3.0, 3.0, 5.0)
  mean_S_perm <- as.integer(c(1, 2, 3, 4, 5))  # already ascending
  n_neighbors <- 1L

  result <- construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, n_neighbors)

  # Binary search lands on the first "3.0" (gene 2); it is closer than gene 1 (distance 0 vs 2),
  # so gene 2 is the sole neighbor -- but genes 3 and 4 share its mean and must extend the range.
  assert_true(all(result$neighborhood_indices[, 1] == c(2)), "picked neighbor")
  assert_true(all(result$neighborhood_range[, 1] == c(2, 4)), "range must include all ties")
}

# Test: when every gene's mean is NA, the reference point's own value is irrelevant: the routine
# falls back to the first min(n_genes_S, n_neighbors) positions.
test_construct_neighborhoods_ranged_all_nan_means <- function() {

  x_star <- c(5.0)
  mean_S <- c(NA_real_, NA_real_, NA_real_)
  mean_S_perm <- as.integer(c(1, 2, 3))
  n_neighbors <- 2L

  result <- construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, n_neighbors)

  assert_true(all(result$neighborhood_indices[, 1] == c(1, 2)), "fallback indices")
  assert_true(all(result$neighborhood_range[, 1] == c(1, 2)), "fallback range")
}

# Test: n_neighbors exceeding the number of genes is a documented, deliberately-preserved
# limitation: the leftover slots are filled with out-of-range sentinel indices
# (n_genes_S+1, n_genes_S+2, ...) rather than left undefined.
test_construct_neighborhoods_ranged_fewer_genes_than_neighbors <- function() {

  x_star <- c(2.0)
  mean_S <- c(1.0, 2.0)
  mean_S_perm <- as.integer(c(1, 2))
  n_neighbors <- 3L

  result <- construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, n_neighbors)

  # gene 2 (distance 0), then gene 1 (distance 1), then both pointers are exhausted -> sentinel 3
  assert_true(all(result$neighborhood_indices[, 1] == c(2, 1, 3)), "indices")
  assert_true(all(result$neighborhood_range[, 1] == c(1, 2)), "range")
}

# Test 7: Error handling test
test_error_handling <- function() {
  
  # Test with invalid dimensions
  expr <- matrix(1:6, nrow = 2, ncol = 3)
  means_wrong <- c(1, 2)  # Wrong length
  
  assert_error(compute_residuals(expr, means_wrong), "Test failed - should have caught dimension mismatch")
  
  # Test with invalid n_points
  mean_S1 <- c(1, 2, 3)
  mean_S2 <- c(4, 5, 6)
  
  assert_error(pool_study_means(mean_S1, mean_S2, n_points = 0), "Test failed - should have caught invalid n_points", ERR_EMPTY_INPUT)
  
}

# Test with explicit neighborhood size
test_construct_neighborhoods_explicit <- function() {
  
  n_points <- 3
  x_star <- c(10, 20, 30)
  mean_S <- c(8, 12, 18, 22, 28, 8, 12, 18, 22, 28, 8, 12, 18, 22, 28, 8, 12, 18, 22, 28)
  resid_S <- matrix(c(
    1, -1, 2, -2, 3, 1, -1, 2, -2, 3, 1, -1, 2, -2, 3, 1, -1, 2, -2, 3,
    -1, 1, -2, 2, -3, -1, 1, -2, 2, -3, -1, 1, -2, 2, -3, -1, 1, -2, 2, -3
  ), nrow = 2, ncol = 20, byrow = TRUE)
  n_pool <- 20
  explicit_size <- 5
  
  # Test with explicit size
  n_neighbors <- calc_neighborhood_size(n_pool, n_points, mean_S, explicit_size)
  result <- construct_neighborhoods(x_star, mean_S, resid_S, n_neighbors)
  
  assert_true(dim(result$neighborhood_residuals)[2] == explicit_size)  # Should use the explicit size
  
}

# Test: pool_means_expert rejects a pooled_means_perm entry outside 1..pool_size with
# ERR_INVALID_INPUT on pooled_means_perm, instead of reading outside pooled_means
# (test_pool_means_expert_rejects_out_of_range_perm in the Fortran suite).
test_pool_means_expert_rejects_out_of_range_perm <- function() {
  pool <- c(1.0, 2.0, 3.0, 4.0)

  for (bad_entry in c(0L, 5L)) {
    perm <- c(1L, 2L, 3L, bad_entry)
    assert_error(pool_means_expert(pool, perm, 1L),
                 sprintf("expected ERR_INVALID_INPUT for pooled_means_perm entry %d", bad_entry), ERR_INVALID_INPUT)
    err <- tryCatch({ pool_means_expert(pool, perm, 1L); NULL }, error = function(e) e)
    assert_true(identical(err$argument, "pooled_means_perm"), "expected the error on pooled_means_perm")
  }
}

# Test: construct_neighborhoods_ranged_expert rejects a mean_S_perm entry outside 1..n_genes_S
# with ERR_INVALID_INPUT on mean_S_perm, instead of reading outside mean_S
# (test_construct_neighborhoods_ranged_expert_rejects_bad_perm in the Fortran suite).
test_construct_neighborhoods_ranged_expert_rejects_bad_perm <- function() {
  x_star <- c(2.5)
  mean_S <- c(1.0, 2.0, 3.0)
  mean_S_perm <- c(1L, 2L, 7L)

  assert_error(construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, 2L),
               "expected ERR_INVALID_INPUT for mean_S_perm entry 7 > n_genes_S", ERR_INVALID_INPUT)
  err <- tryCatch({ construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, 2L); NULL },
                  error = function(e) e)
  assert_true(identical(err$argument, "mean_S_perm"), "expected the error on mean_S_perm")
}

# Test: construct_neighborhoods_ranged and its expert tier reject a NaN reference point with
# ERR_NAN_INF on x_star, instead of silently taking the lowest-mean genes as its neighborhood
# (test_construct_neighborhoods_ranged_rejects_nan_x_star in the Fortran suite).
test_construct_neighborhoods_ranged_rejects_nan_x_star <- function() {
  x_star <- c(2.5, NaN)
  mean_S <- c(1.0, 2.0, 3.0)
  mean_S_perm <- c(1L, 2L, 3L)

  calls <- list(function() construct_neighborhoods_ranged(x_star, mean_S, 2L),
                function() construct_neighborhoods_ranged_expert(x_star, mean_S, mean_S_perm, 2L))
  for (call in calls) {
    assert_error(call(), "expected ERR_NAN_INF for a NaN reference point", ERR_NAN_INF)
    err <- tryCatch({ call(); NULL }, error = function(e) e)
    assert_true(identical(err$argument, "x_star"), "expected the error on x_star")
  }
}

test_gather_pooled_neighborhood_residuals <- function() {
  # Call-ability and return type/shape only, per this project's testing philosophy
  # (Fortran_Coding_Guides.pdf Sec 17.1) -- numerical correctness is the Fortran suite's job
  # (mod_test_data_integration_js_comp_test.F90's own test_gather_pooled_residuals_* tests).
  # max_n_reps_all_studies/max_n_genes_all_studies/n_neighbors/n_studies must all auto-derive
  # from residuals'/neighborhood_indices_point's own shapes -- not asked of the caller.
  max_n_reps_all_studies <- 2L
  max_n_genes_all_studies <- 3L
  n_neighbors <- 2L
  n_studies <- 2L
  residuals <- array(as.double(seq_len(max_n_reps_all_studies*max_n_genes_all_studies*n_studies)),
                      dim = c(max_n_reps_all_studies, max_n_genes_all_studies, n_studies))
  neighborhood_indices_point <- matrix(c(1L, 2L, 3L, 1L), nrow = n_neighbors, ncol = n_studies)

  pooled_residuals <- gather_pooled_neighborhood_residuals(residuals, neighborhood_indices_point)

  assert_true(is.numeric(pooled_residuals), "expected a numeric vector")
  assert_equal_int(length(pooled_residuals), max_n_reps_all_studies*n_neighbors*n_studies,
                    "expected pooled_residuals of length max_n_reps_all_studies*n_neighbors*n_studies")

  # An out-of-range gene index must raise, confirming the wrapper's gene-index bounds check is wired through.
  bad_indices <- matrix(c(1L, 2L, max_n_genes_all_studies + 1L, 1L), nrow = n_neighbors, ncol = n_studies)
  assert_error(gather_pooled_neighborhood_residuals(residuals, bad_indices),
               "expected ERR_INVALID_INPUT for an out-of-range gene index", ERR_INVALID_INPUT)
}

test_construct_adaptive_neighborhoods <- function() {
  # Call-ability, return types/shapes and non-error only -- the hand-derived constructions are
  # the Fortran suite's job (test_adaptive_*). Two studies of 6 genes, the second NaN-padded by
  # one gene, 10 replicates each; every output is trimmed to the same number of points.
  set.seed(217)
  gene_means <- matrix(runif(12, 0, 10), nrow = 6, ncol = 2)
  gene_means[6, 2] <- NaN
  residuals <- array(rnorm(120), dim = c(10, 6, 2))
  residuals[, 6, 2] <- NaN
  result <- construct_adaptive_neighborhoods(gene_means, residuals, 2L, 1L, 4L)
  assert_true(is.list(result), "expected a list")
  n_points <- length(result$x_star)
  assert_true(n_points >= 1 && n_points <= 12, "expected 1..G*S points")
  assert_true(is.matrix(result$pooled_neighborhood_range) && all(dim(result$pooled_neighborhood_range) == c(2, n_points)),
              "pooled_neighborhood_range must be 2 x n_points")
  assert_true(is.matrix(result$n_neighbors_per_point) && all(dim(result$n_neighbors_per_point) == c(2, n_points)),
              "n_neighbors_per_point must be n_studies x n_points")
  assert_equal_int(length(result$stop_reason), n_points, "stop_reason length")
  assert_equal_int(length(result$neighborhood_dispersion), n_points, "neighborhood_dispersion length")
  assert_equal_int(length(result$neighborhood_mad), n_points, "neighborhood_mad length")
  assert_true(all(result$stop_reason %in% c(STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX,
                                            STAT_ADAPTIVE_STOP_RESIDUAL_CAP, STAT_ADAPTIVE_STOP_EXHAUSTED,
                                            STAT_ADAPTIVE_STOP_ZERO_DISPERSION, STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS)),
              "stop reasons are STAT_ADAPTIVE_STOP_* codes")
  assert_true(result$construction_status %in% c(ERR_OK, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS,
                                                STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD,
                                                STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS),
              "construction status is ERR_OK or a STAT_ADAPTIVE_CONSTRUCTION_* code")
  assert_true(result$max_n_neighbors >= 1, "max_n_neighbors >= 1")
  # structural: the per-study counts of a neighborhood partition its pooled range
  lengths <- result$pooled_neighborhood_range[2, ] - result$pooled_neighborhood_range[1, ] + 1L
  assert_true(all(colSums(result$n_neighbors_per_point) == lengths), "counts partition each range")

  optional <- construct_adaptive_neighborhoods(gene_means, residuals, 2L, 1L, 4L, tau = 0.5, mad_distance_factor = 0.5,
                                               max_pooled_residuals = 60L, min_study_neighbors = 1L)
  assert_true(length(optional$x_star) >= 1, "optionals accepted")

  assert_error(construct_adaptive_neighborhoods(gene_means, residuals, 3L, 1L, 2L),
               "expected ERR_INVALID_INPUT for k_max < k_start", ERR_INVALID_INPUT)
}

run_all_tests()

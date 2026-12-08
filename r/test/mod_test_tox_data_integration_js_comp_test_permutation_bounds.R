# R binding tests for the size bounds of the Permutation-Test (`calc_js_comp_test_permutation_bounds`, `calc_adaptive_js_comp_test_permutation_bounds`) (module `tox_data_integration_js_comp_test_permutation_bounds`):
# every published procedure can be called and returns the documented type and shape, and the
# documented errors are raised. Numerical correctness is the Fortran suite's job
# (test/mod_test_data_integration_js_comp_test_permutation_common.F90).
source("r/load_tensor_omics.R")
source("r/test_helpers.R")

test_calc_js_comp_test_permutation_bounds <- function() {
  # Types first; then the exact values for the default and an optioned grid, so dropped grid options fail.
  bounds <- calc_js_comp_test_permutation_bounds(300L, 10L, 30L)
  for (key in c("max_n_points_candidate", "max_n_neighbors_candidate", "n_bootstrapping_top_k_jsds")) {
    assert_true(is.numeric(bounds[[key]]) && length(bounds[[key]]) == 1 && bounds[[key]] >= 1,
                paste(key, "must be a single number of at least 1"))
  }
  assert_error(calc_js_comp_test_permutation_bounds(300L, 10L, 301L),
               "expected ERR_INVALID_INPUT for n_neighbors above the gene count", ERR_INVALID_INPUT)
  # Exact values, by hand (G = 300, n_points = 10, n_neighbors = 30):
  # defaults: ceiling(4*sqrt(300)) = ceiling(69.28) = 70, clamped up to the floor 200; n_points_low = 200;
  #   points max(10, 200) = 200, neighbors max(30, min(300, floor(300/(0.25*200)) = 6)) = 30.
  # grid_points_factor = 20, grid_min_points = 300: ceiling(20*sqrt(300)) = ceiling(346.41) = 347,
  #   n_points_low = max(300, ceiling(0.2*347) = 70) = 300; points max(10, 347) = 347,
  #   neighbors max(30, floor(300/(0.25*300)) = 4) = 30. The heap size does not depend on the grid.
  assert_true(bounds$max_n_points_candidate == 200, "defaults: expected 200 points")
  assert_true(bounds$max_n_neighbors_candidate == 30, "defaults: expected 30 neighbors")
  optioned <- calc_js_comp_test_permutation_bounds(300L, 10L, 30L, grid_points_factor = 20.0, grid_min_points = 300L)
  assert_true(optioned$max_n_points_candidate == 347, "grid options: expected 347 points")
  assert_true(optioned$max_n_neighbors_candidate == 30, "grid options: expected 30 neighbors")
  assert_true(optioned$n_bootstrapping_top_k_jsds == bounds$n_bootstrapping_top_k_jsds,
              "grid options: the heap size does not depend on the grid")
  assert_error(calc_js_comp_test_permutation_bounds(300L, 10L, 30L, grid_min_points = 0L),
               "expected ERR_INVALID_INPUT for grid_min_points = 0", ERR_INVALID_INPUT)
}

test_calc_adaptive_js_comp_test_permutation_bounds <- function() {
  bounds <- calc_adaptive_js_comp_test_permutation_bounds(300L, 3L, 30L)
  for (key in c("max_n_points_candidate", "n_bootstrapping_top_k_jsds")) {
    assert_true(is.numeric(bounds[[key]]) && length(bounds[[key]]) == 1 && bounds[[key]] >= 1,
                paste(key, "must be a single number of at least 1"))
  }
  assert_error(calc_adaptive_js_comp_test_permutation_bounds(300L, 3L, 0L),
               "expected ERR_INVALID_INPUT for k_start = 0", ERR_INVALID_INPUT)
}

run_all_tests()

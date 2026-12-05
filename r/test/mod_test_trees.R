source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# A pure-R indexing helper. It never called into Fortran -- the old hand-written
# wrapper defined it in R -- so it lives with the test rather than in the
# generated binding.
get_kd_point <- function(X, kd_ix, position) X[, kd_ix[position], drop = FALSE]

test_kd_functions <- function() {
  # Test KD-Tree
  X <- matrix(c(1.0, 4.0, 2.0, 5.0, 3.0, 6.0), nrow = 2, ncol = 3)
  kd_ix <- build_kd_index(X, c(1, 2))
  
  # Test get_kd_point
  point <- get_kd_point(X, kd_ix, 2)
  
  # Test Spherical KD-Tree
  V <- matrix(rnorm(6), nrow = 2, ncol = 3)
  V <- V / sqrt(colSums(V^2))  # Normalize to unit length
  sphere_ix <- build_spherical_kd(V, c(1, 2))
  
  # Test get_kd_point for spherical
  sphere_point <- get_kd_point(V, sphere_ix, 1)
  force(sphere_point)
}

run_all_tests()

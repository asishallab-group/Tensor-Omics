# The `f42_stats` suite: `loess_smooth_2d`, `compute_edf`, `calc_quantile` and
# `compute_scaled_distance_tail_probability`, each with its expert tier where it has one, can be
# called from R, return the documented types and shapes, and raise the documented errors, naming
# the argument. Whether the numbers are right is the Fortran suite's job (test/mod_test_f42_stats/),
# as the coding guide's "Where to Test What" asks; the one value each entry point is checked for
# here, all exact, is there to show that the binding hands the vectors over in order, that indices
# and permutations are 1-based, and that the scalars arrive.

source("r/load_tensor_omics.R")
source("r/test_helpers.R")

.assert_double_vector <- function(value, name, length) {
  assert_true(is.double(value) && is.null(dim(value)) && length(value) == length,
              paste0(name, ": expected a numeric vector of ", length, ", got ", class(value)[1], " of ",
                     length(value)))
}

# `vector` with element `index` set to `value`.
.with <- function(vector, index, value) {
  vector[index] <- value
  vector
}

# =====================
# loess_smooth_2d
# =====================

X_REF <- c(0, 1, 2)
Y_REF <- c(5, 6, 7)

test_loess_smooth_2d <- function() {
  # indices_used is 1-based: c(3, 1) are the points at x = 2 and x = 0, which the two queries
  # match in that order
  y_out <- loess_smooth_2d(X_REF, Y_REF, c(3L, 1L), c(2, 0), 1, 3)
  .assert_double_vector(y_out, "y_out", 2L)
  assert_true(identical(y_out, c(7, 5)), paste("got", toString(y_out)))
}

test_loess_smooth_2d_rejects_an_index_past_the_points <- function() {
  for (index in c(0L, 4L))
    assert_error(loess_smooth_2d(X_REF, Y_REF, c(1L, index), 0.5, 1, 3),
                 paste("indices_used", index, "for 3 points"), ERR_INVALID_INPUT, argument = "indices_used")
}

test_loess_smooth_2d_rejects_a_negative_sigma_or_cutoff <- function() {
  assert_error(loess_smooth_2d(X_REF, Y_REF, 1:3, 0.5, -1, 3), "sigma -1", ERR_INVALID_INPUT,
               argument = "kernel_sigma")
  assert_error(loess_smooth_2d(X_REF, Y_REF, 1:3, 0.5, 1, -1), "cutoff -1", ERR_INVALID_INPUT,
               argument = "kernel_cutoff")
}

test_loess_smooth_2d_rejects_nan_and_inf <- function() {
  query <- c(0.5, 1.5)
  assert_error(loess_smooth_2d(.with(X_REF, 2L, NaN), Y_REF, 1:3, query, 1, 3), "a NaN x_ref", ERR_NAN_INF,
               argument = "x_ref")
  assert_error(loess_smooth_2d(X_REF, .with(Y_REF, 3L, Inf), 1:3, query, 1, 3), "an infinite y_ref",
               ERR_NAN_INF, argument = "y_ref")
  assert_error(loess_smooth_2d(X_REF, Y_REF, 1:3, .with(query, 1L, -Inf), 1, 3), "an infinite x_query",
               ERR_NAN_INF, argument = "x_query")
}

test_loess_smooth_2d_rejects_empty_input <- function() {
  # n_total, n_target and n_used are read off x_ref, x_query and indices_used
  assert_error(loess_smooth_2d(numeric(0), numeric(0), 1L, 0.5, 1, 3), "no reference points", ERR_EMPTY_INPUT,
               argument = "x_ref")
  assert_error(loess_smooth_2d(X_REF, Y_REF, 1L, numeric(0), 1, 3), "no queries", ERR_EMPTY_INPUT,
               argument = "x_query")
  assert_error(loess_smooth_2d(X_REF, Y_REF, integer(0), 0.5, 1, 3), "no used points", ERR_EMPTY_INPUT,
               argument = "indices_used")
}

# =====================
# compute_edf, compute_edf_expert
# =====================

VALUES <- c(3, 1, 2, 1)
# the 1-based permutation that sorts VALUES
VALUES_PERM <- c(2L, 4L, 3L, 1L)

.assert_edf <- function(result, name) {
  assert_true(setequal(names(result), c("unique_values", "cdf_values")),
              paste0(name, ": got names ", toString(names(result))))
  # n_unique is 3, and both vectors come back cut to it
  .assert_double_vector(result$unique_values, paste0(name, ": unique_values"), 3L)
  .assert_double_vector(result$cdf_values, paste0(name, ": cdf_values"), 3L)
  assert_true(identical(result$unique_values, c(1, 2, 3)), paste0(name, ": got ", toString(result$unique_values)))
  assert_true(identical(result$cdf_values, c(0.5, 0.75, 1)), paste0(name, ": got ", toString(result$cdf_values)))
}

test_compute_edf <- function() {
  .assert_edf(compute_edf(VALUES), "compute_edf")
}

test_compute_edf_expert <- function() {
  .assert_edf(compute_edf_expert(VALUES, VALUES_PERM), "compute_edf_expert")
}

test_compute_edf_rejects_nan_and_inf <- function() {
  assert_error(compute_edf(.with(VALUES, 1L, NaN)), "a NaN value", ERR_NAN_INF, argument = "values")
  assert_error(compute_edf_expert(.with(VALUES, 4L, Inf), VALUES_PERM), "an infinite value (expert)", ERR_NAN_INF,
               argument = "values")
}

test_compute_edf_rejects_empty_values <- function() {
  # n_values is read off values
  assert_error(compute_edf(numeric(0)), "no values", ERR_EMPTY_INPUT, argument = "values")
  assert_error(compute_edf_expert(numeric(0), integer(0)), "no values (expert)", ERR_EMPTY_INPUT,
               argument = "values")
}

test_compute_edf_expert_rejects_a_permutation_entry_out_of_range <- function() {
  for (entry in c(0L, 5L))
    assert_error(compute_edf_expert(VALUES, .with(VALUES_PERM, 1L, entry)),
                 paste("values_perm entry", entry, "for 4 values"), ERR_INVALID_INPUT, argument = "values_perm")
}

# =====================
# calc_quantile, calc_quantile_expert
# =====================

ARRAY <- c(40, 10, 30, 20)
# the 1-based permutation that sorts ARRAY
ARRAY_PERM <- c(2L, 4L, 3L, 1L)

test_calc_quantile <- function() {
  # rank 2.5 of 10, 20, 30, 40; with n_considered 2 the quantile is over 10 and 20 only
  value <- calc_quantile(ARRAY, 0.5)
  assert_true(is.double(value) && length(value) == 1L, paste("expected a number, got", class(value)[1]))
  assert_true(identical(value, 25), paste("got", value))
  assert_true(identical(calc_quantile(ARRAY, 0.5, n_considered = 2L), 15), "n_considered 2")
}

test_calc_quantile_expert <- function() {
  value <- calc_quantile_expert(ARRAY, ARRAY_PERM, 0.5)
  assert_true(is.double(value) && length(value) == 1L, paste("expected a number, got", class(value)[1]))
  assert_true(identical(value, 25), paste("got", value))
  assert_true(identical(calc_quantile_expert(ARRAY, ARRAY_PERM, 0.5, n_considered = 2L), 15), "n_considered 2")
}

test_calc_quantile_rejects_a_level_outside_zero_to_one <- function() {
  for (level in c(-0.5, 1.5)) {
    assert_error(calc_quantile(ARRAY, level), paste("level", level), ERR_INVALID_INPUT, argument = "level")
    assert_error(calc_quantile_expert(ARRAY, ARRAY_PERM, level), paste("level", level, "(expert)"),
                 ERR_INVALID_INPUT, argument = "level")
  }
}

test_calc_quantile_rejects_n_considered_outside_zero_to_n <- function() {
  for (n_considered in c(-1L, 5L)) {
    assert_error(calc_quantile(ARRAY, 0.5, n_considered = n_considered),
                 paste("n_considered", n_considered, "of 4"), ERR_INVALID_INPUT, argument = "n_considered")
    assert_error(calc_quantile_expert(ARRAY, ARRAY_PERM, 0.5, n_considered = n_considered),
                 paste("n_considered", n_considered, "of 4 (expert)"), ERR_INVALID_INPUT, argument = "n_considered")
  }
}

test_calc_quantile_rejects_nan_and_inf <- function() {
  assert_error(calc_quantile(.with(ARRAY, 3L, NaN), 0.5), "a NaN entry", ERR_NAN_INF, argument = "array")
  assert_error(calc_quantile_expert(.with(ARRAY, 1L, -Inf), ARRAY_PERM, 0.5), "an infinite entry (expert)",
               ERR_NAN_INF, argument = "array")
}

test_calc_quantile_rejects_an_empty_array <- function() {
  # n_array is read off array
  assert_error(calc_quantile(numeric(0), 0.5), "no entries", ERR_EMPTY_INPUT, argument = "array")
  assert_error(calc_quantile_expert(numeric(0), integer(0), 0.5), "no entries (expert)", ERR_EMPTY_INPUT,
               argument = "array")
}

test_calc_quantile_expert_rejects_a_permutation_entry_out_of_range <- function() {
  for (entry in c(0L, 5L))
    assert_error(calc_quantile_expert(ARRAY, .with(ARRAY_PERM, 4L, entry), 0.5),
                 paste("array_perm entry", entry, "for 4 entries"), ERR_INVALID_INPUT, argument = "array_perm")
}

# =====================
# compute_scaled_distance_tail_probability and its expert tier
# =====================

DISTRIBUTION <- c(4, 1, 3, 2)
# the 1-based permutation that sorts DISTRIBUTION
DISTRIBUTION_PERM <- c(2L, 4L, 3L, 1L)
# DISTRIBUTION scored against itself with c = 1: (#{D >= d} + 1)/5
TAIL_PROBABILITIES <- c(2 / 5, 1, 3 / 5, 4 / 5)

test_compute_scaled_distance_tail_probability <- function() {
  tail_probability <- compute_scaled_distance_tail_probability(DISTRIBUTION, DISTRIBUTION, 1)
  .assert_double_vector(tail_probability, "tail_probability", 4L)
  assert_true(identical(tail_probability, TAIL_PROBABILITIES), paste("got", toString(tail_probability)))
}

test_compute_scaled_distance_tail_probability_expert <- function() {
  tail_probability <- compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION,
                                                                      DISTRIBUTION_PERM, 1)
  .assert_double_vector(tail_probability, "tail_probability", 4L)
  assert_true(identical(tail_probability, TAIL_PROBABILITIES), paste("got", toString(tail_probability)))
}

test_compute_scaled_distance_tail_probability_rejects_nan_and_inf <- function() {
  assert_error(compute_scaled_distance_tail_probability(.with(DISTRIBUTION, 2L, NaN), DISTRIBUTION, 1),
               "a NaN rdi", ERR_NAN_INF, argument = "rdi")
  assert_error(compute_scaled_distance_tail_probability(DISTRIBUTION, .with(DISTRIBUTION, 4L, Inf), 1),
               "an infinite sorted_rdi", ERR_NAN_INF, argument = "sorted_rdi")
  assert_error(compute_scaled_distance_tail_probability(DISTRIBUTION, DISTRIBUTION, NaN),
               "a NaN c_const", ERR_NAN_INF, argument = "c_const")
  assert_error(compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION, DISTRIBUTION_PERM, Inf),
               "an infinite c_const (expert)", ERR_NAN_INF, argument = "c_const")
}

test_compute_scaled_distance_tail_probability_rejects_a_negative_c_const <- function() {
  assert_error(compute_scaled_distance_tail_probability(DISTRIBUTION, DISTRIBUTION, -1), "c_const -1",
               ERR_INVALID_INPUT, argument = "c_const")
  assert_error(compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION, DISTRIBUTION_PERM, -1),
               "c_const -1 (expert)", ERR_INVALID_INPUT, argument = "c_const")
}

test_compute_scaled_distance_tail_probability_rejects_empty_input <- function() {
  # n_genes is read off rdi
  assert_error(compute_scaled_distance_tail_probability(numeric(0), numeric(0), 1), "no distances",
               ERR_EMPTY_INPUT, argument = "rdi")
  assert_error(compute_scaled_distance_tail_probability_expert(numeric(0), numeric(0), integer(0), 1),
               "no distances (expert)", ERR_EMPTY_INPUT, argument = "rdi")
}

test_compute_scaled_distance_tail_probability_expert_rejects_a_permutation_entry_out_of_range <- function() {
  for (entry in c(0L, 5L))
    assert_error(compute_scaled_distance_tail_probability_expert(DISTRIBUTION, DISTRIBUTION,
                                                                 .with(DISTRIBUTION_PERM, 3L, entry), 1),
                 paste("sorted_rdi_perm entry", entry, "for 4 values"), ERR_INVALID_INPUT,
                 argument = "sorted_rdi_perm")
}

run_all_tests()

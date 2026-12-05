# The `f42_sorted_index` suite: `build_sorted_index`, `sorted_index_range_query` and
# `sorted_index_value_at`, each with its expert tier where it has one, can be called from R, return
# the documented types and shapes, and raise the documented errors, naming the argument. Whether the
# results are right is the Fortran suite's job (test/mod_test_f42_sorted_index/), as the coding
# guide's "Where to Test What" asks; the one result each entry point is checked for here, all of
# distinct values, is there to show that the binding hands the vectors over in order, that indices
# and ranks are 1-based, that the bounds arrive, and that a query result is cut to its matches.

source("r/load_tensor_omics.R")
source("r/test_helpers.R")

VALUES <- c(3, 1, 4, 2)
# the 1-based index that sorts VALUES: 1 is at position 2, 2 at 4, 3 at 1 and 4 at 3
VALUES_PERM <- c(2L, 4L, 1L, 3L)

.assert_integer_vector <- function(value, name, length) {
  assert_true(is.integer(value) && is.null(dim(value)) && length(value) == length,
              paste0(name, ": expected an integer vector of ", length, ", got ", class(value)[1], " of ",
                     length(value)))
}

# `vector` with element `index` set to `value`.
.with <- function(vector, index, value) {
  vector[index] <- value
  vector
}

test_build_sorted_index <- function() {
  sorted_indices <- build_sorted_index(VALUES)
  .assert_integer_vector(sorted_indices, "sorted_indices", 4L)
  assert_true(identical(sorted_indices, VALUES_PERM), paste("got", toString(sorted_indices)))
}

test_sorted_index_range_query <- function() {
  # [1.5, 3.5] holds 2 (position 4) and 3 (position 1), in that order, and only those two
  output_indices <- sorted_index_range_query(VALUES, 1.5, 3.5)
  .assert_integer_vector(output_indices, "output_indices", 2L)
  assert_true(identical(output_indices, c(4L, 1L)), paste("got", toString(output_indices)))
}

test_sorted_index_range_query_expert <- function() {
  output_indices <- sorted_index_range_query_expert(VALUES, VALUES_PERM, 1.5, 3.5)
  .assert_integer_vector(output_indices, "output_indices (expert)", 2L)
  assert_true(identical(output_indices, c(4L, 1L)), paste("got", toString(output_indices)))
}

test_sorted_index_range_query_no_match <- function() {
  # nothing lies in [5, 6]: the result is cut to integer(0)
  assert_true(identical(sorted_index_range_query(VALUES, 5, 6), integer(0)), "plain: expected integer(0)")
  assert_true(identical(sorted_index_range_query_expert(VALUES, VALUES_PERM, 5, 6), integer(0)),
              "expert: expected integer(0)")
}

test_sorted_index_value_at <- function() {
  # rank 2 of 1, 2, 3, 4 is 2, which sits at position 4: neither VALUES[2] nor VALUES[3]
  value <- sorted_index_value_at(VALUES, 2L)
  assert_true(is.double(value) && length(value) == 1L, paste("expected a double scalar, got", class(value)[1]))
  assert_true(identical(value, 2), paste("got", value))
}

test_sorted_index_value_at_expert <- function() {
  value <- sorted_index_value_at_expert(VALUES, VALUES_PERM, 4L)
  assert_true(is.double(value) && length(value) == 1L, paste("expected a double scalar, got", class(value)[1]))
  assert_true(identical(value, 4), paste("got", value))
}

test_sorted_index_value_at_rejects_a_position_out_of_range <- function() {
  for (position in c(0L, 5L)) {
    assert_error(sorted_index_value_at(VALUES, position), paste("rank", position, "of 4 values"), ERR_INVALID_INPUT,
                 argument = "position")
    assert_error(sorted_index_value_at_expert(VALUES, VALUES_PERM, position),
                 paste("rank", position, "of 4 values (expert)"), ERR_INVALID_INPUT, argument = "position")
  }
}

test_sorted_index_rejects_empty_values <- function() {
  # n_values is read off values
  assert_error(build_sorted_index(numeric(0)), "no values (build)", ERR_EMPTY_INPUT, argument = "values")
  assert_error(sorted_index_range_query(numeric(0), 1, 2), "no values (query)", ERR_EMPTY_INPUT,
               argument = "values")
  assert_error(sorted_index_range_query_expert(numeric(0), integer(0), 1, 2), "no values (query, expert)",
               ERR_EMPTY_INPUT, argument = "values")
  assert_error(sorted_index_value_at(numeric(0), 1L), "no values (value_at)", ERR_EMPTY_INPUT, argument = "values")
  assert_error(sorted_index_value_at_expert(numeric(0), integer(0), 1L), "no values (value_at, expert)",
               ERR_EMPTY_INPUT, argument = "values")
}

test_sorted_index_rejects_nan_and_inf <- function() {
  with_nan <- .with(VALUES, 4L, NaN)
  assert_error(build_sorted_index(with_nan), "a NaN value (build)", ERR_NAN_INF, argument = "values")
  assert_error(sorted_index_range_query(with_nan, 1, 2), "a NaN value (query)", ERR_NAN_INF, argument = "values")
  assert_error(sorted_index_range_query_expert(with_nan, VALUES_PERM, 1, 2), "a NaN value (query, expert)",
               ERR_NAN_INF, argument = "values")
  assert_error(sorted_index_value_at(with_nan, 1L), "a NaN value (value_at)", ERR_NAN_INF, argument = "values")
  assert_error(sorted_index_value_at_expert(with_nan, VALUES_PERM, 1L), "a NaN value (value_at, expert)",
               ERR_NAN_INF, argument = "values")
  assert_error(sorted_index_range_query(VALUES, -Inf, 2), "an infinite lower_bound", ERR_NAN_INF,
               argument = "lower_bound")
  assert_error(sorted_index_range_query_expert(VALUES, VALUES_PERM, 1, NaN), "a NaN upper_bound (expert)",
               ERR_NAN_INF, argument = "upper_bound")
  assert_error(sorted_index_range_query(VALUES, 1, -Inf), "a -Inf upper_bound", ERR_NAN_INF,
               argument = "upper_bound")
  assert_error(sorted_index_range_query_expert(VALUES, VALUES_PERM, 1, -Inf), "a -Inf upper_bound (expert)",
               ERR_NAN_INF, argument = "upper_bound")
}

test_sorted_index_range_query_rejects_lower_above_upper <- function() {
  # upper_bound carries the bound, so a crossed pair names it
  assert_error(sorted_index_range_query(VALUES, 3, 2), "[3, 2]", ERR_INVALID_INPUT, argument = "upper_bound")
  assert_error(sorted_index_range_query_expert(VALUES, VALUES_PERM, 3, 2), "[3, 2] (expert)", ERR_INVALID_INPUT,
               argument = "upper_bound")
}

test_sorted_index_expert_rejects_a_permutation_entry_out_of_range <- function() {
  for (entry in c(0L, 5L)) {
    values_perm <- .with(VALUES_PERM, 1L, entry)
    assert_error(sorted_index_range_query_expert(VALUES, values_perm, 1, 2),
                 paste("values_perm entry", entry, "for 4 values (query)"), ERR_INVALID_INPUT, argument = "values_perm")
    assert_error(sorted_index_value_at_expert(VALUES, values_perm, 2L),
                 paste("values_perm entry", entry, "for 4 values (value_at)"), ERR_INVALID_INPUT,
                 argument = "values_perm")
  }
}

test_sorted_index_expert_rejects_a_permutation_of_another_length <- function() {
  # the binding's own shape check, before the library is called: no code
  assert_error(sorted_index_range_query_expert(VALUES, VALUES_PERM[1:3], 1, 2), "values_perm of 3 for 4 values (query)",
               argument = "values_perm")
  assert_error(sorted_index_value_at_expert(VALUES, VALUES_PERM[1:3], 1L), "values_perm of 3 for 4 values (value_at)",
               argument = "values_perm")
}

run_all_tests()

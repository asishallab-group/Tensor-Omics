# The `f42_kd_tree` suite: `build_kd_index`, `kd_knn_query`, `kd_range_query_mask`,
# `kd_range_query_list` and `kd_range_query_count` can be called from R, return the documented types
# and shapes, and raise the documented errors, naming the argument. Whether the results are right is
# the Fortran suite's job (test/mod_test_f42_kd_tree/), as the coding guide's "Where to Test What"
# asks; the one result each entry point is checked for here, on three points whose index and
# distances are worked out by hand, is there to show that the binding hands the points over in
# order, that indices are 1-based, that the radius and k arrive, and that the list is cut to the
# points found.

source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# three 2-D points, one per column: P1 (3, 4), P2 (1, 0), P3 (-6, -8); from the origin they are at
# 5, 1 and 10
POINTS <- matrix(c(3, 4, 1, 0, -6, -8), nrow = 2L)
ORDER <- c(1L, 2L)
# the tree splits on x at its middle entry: x is -6 (P3), 1 (P2), 3 (P1), so the index is [3, 2, 1]
KD_INDICES <- c(3L, 2L, 1L)
ORIGIN <- c(0, 0)

.assert_vector <- function(value, name, is_type, type_name, length) {
  assert_true(is_type(value) && is.null(dim(value)) && length(value) == length,
              paste0(name, ": expected a ", type_name, " vector of ", length, ", got ", class(value)[1], " of ",
                     length(value)))
}

# `x` with element `index` set to `value`.
.with <- function(x, index, value) {
  x[index] <- value
  x
}

# Each of the four queries, as a named list of functions.
.queries <- function(points = POINTS, kd_indices = KD_INDICES, order = ORDER, query = ORIGIN, radius = 1,
                     k = 1L) {
  list(
    knn = function() kd_knn_query(points, kd_indices, order, query, k),
    mask = function() kd_range_query_mask(points, kd_indices, order, query, radius),
    list = function() kd_range_query_list(points, kd_indices, order, query, radius),
    count = function() kd_range_query_count(points, kd_indices, order, query, radius)
  )
}

test_build_kd_index <- function() {
  kd_indices <- build_kd_index(POINTS, ORDER)
  .assert_vector(kd_indices, "kd_indices", is.integer, "integer", 3L)
  assert_true(identical(kd_indices, KD_INDICES), paste("got", toString(kd_indices)))
}

test_kd_knn_query <- function() {
  # the two nearest to the origin are P2 at 1 and P1 at 5, in no documented order
  result <- kd_knn_query(POINTS, KD_INDICES, ORDER, ORIGIN, 2L)
  assert_true(identical(sort(names(result)), c("distances", "neighbors")),
              paste("got the names", toString(names(result))))
  .assert_vector(result$neighbors, "neighbors", is.integer, "integer", 2L)
  .assert_vector(result$distances, "distances", is.double, "double", 2L)
  by_index <- order(result$neighbors)
  assert_true(identical(result$neighbors[by_index], c(1L, 2L)), paste("got", toString(result$neighbors)))
  assert_true(identical(result$distances[by_index], c(5, 1)), paste("got", toString(result$distances)))
}

test_kd_range_query_mask <- function() {
  # radius 5: P1 on the boundary and P2 inside, P3 at 10 outside
  in_radius_mask <- kd_range_query_mask(POINTS, KD_INDICES, ORDER, ORIGIN, 5)
  .assert_vector(in_radius_mask, "in_radius_mask", is.logical, "logical", 3L)
  assert_true(identical(in_radius_mask, c(TRUE, TRUE, FALSE)), paste("got", toString(in_radius_mask)))
}

test_kd_range_query_list <- function() {
  # only the points found, P1 and P2, in no documented order
  neighbors <- kd_range_query_list(POINTS, KD_INDICES, ORDER, ORIGIN, 5)
  .assert_vector(neighbors, "neighbors", is.integer, "integer", 2L)
  assert_true(identical(sort(neighbors), c(1L, 2L)), paste("got", toString(neighbors)))
}

test_kd_range_query_list_no_match <- function() {
  # nothing within 0.5 of (100, 100): the result is cut to integer(0)
  neighbors <- kd_range_query_list(POINTS, KD_INDICES, ORDER, c(100, 100), 0.5)
  assert_true(identical(neighbors, integer(0)), paste("expected integer(0), got", toString(neighbors)))
}

test_kd_range_query_count <- function() {
  count <- kd_range_query_count(POINTS, KD_INDICES, ORDER, ORIGIN, 5)
  assert_true(is.integer(count) && length(count) == 1L, paste("expected an integer scalar, got", class(count)[1]))
  assert_true(identical(count, 2L), paste("got", count))
}

test_kd_tree_rejects_empty_points <- function() {
  # n_points is read off points
  empty <- matrix(numeric(0), nrow = 2L)
  assert_error(build_kd_index(empty, ORDER), "no points (build)", ERR_EMPTY_INPUT, argument = "points")
  queries <- .queries(points = empty, kd_indices = integer(0))
  for (name in names(queries))
    assert_error(queries[[name]](), paste0("no points (", name, ")"), ERR_EMPTY_INPUT, argument = "points")
}

test_kd_tree_rejects_nan_in_points <- function() {
  with_nan <- .with(POINTS, 6L, NaN)
  assert_error(build_kd_index(with_nan, ORDER), "a NaN coordinate (build)", ERR_NAN_INF, argument = "points")
  queries <- .queries(points = with_nan)
  for (name in names(queries))
    assert_error(queries[[name]](), paste0("a NaN coordinate (", name, ")"), ERR_NAN_INF, argument = "points")
}

test_kd_tree_rejects_a_dimension_order_entry_out_of_range <- function() {
  for (entry in c(0L, 3L)) {
    order <- .with(ORDER, 1L, entry)
    assert_error(build_kd_index(POINTS, order), paste("dimension_order entry", entry, "(build)"), ERR_INVALID_INPUT,
                 argument = "dimension_order")
    queries <- .queries(order = order)
    for (name in names(queries))
      assert_error(queries[[name]](), paste0("dimension_order entry ", entry, " (", name, ")"), ERR_INVALID_INPUT,
                   argument = "dimension_order")
  }
}

test_kd_tree_rejects_a_kd_indices_entry_out_of_range <- function() {
  for (entry in c(0L, 4L)) {
    queries <- .queries(kd_indices = .with(KD_INDICES, 3L, entry))
    for (name in names(queries))
      assert_error(queries[[name]](), paste0("kd_indices entry ", entry, " (", name, ")"), ERR_INVALID_INPUT,
                   argument = "kd_indices")
  }
}

test_kd_tree_rejects_nan_in_the_query_point <- function() {
  queries <- .queries(query = c(0, NaN))
  for (name in names(queries))
    assert_error(queries[[name]](), paste0("a NaN query_point (", name, ")"), ERR_NAN_INF, argument = "query_point")
}

test_kd_knn_query_rejects_k_out_of_range <- function() {
  for (k in c(0L, 4L))
    assert_error(kd_knn_query(POINTS, KD_INDICES, ORDER, ORIGIN, k), paste("k", k, "of 3 points"), ERR_INVALID_INPUT,
                 argument = "k_neighbors")
}

test_kd_range_queries_reject_a_bad_radius <- function() {
  for (radius in c(-1, NaN)) {
    code <- if (is.nan(radius)) ERR_NAN_INF else ERR_INVALID_INPUT
    queries <- .queries(radius = radius)[c("mask", "list", "count")]
    for (name in names(queries))
      assert_error(queries[[name]](), paste0("radius ", radius, " (", name, ")"), code, argument = "radius")
  }
}

test_kd_tree_rejects_a_dimension_order_of_another_length <- function() {
  # the binding's own shape check, before the library is called: no code
  assert_error(build_kd_index(POINTS, 1L), "dimension_order of 1 for 2 dimensions (build)",
               argument = "dimension_order")
  queries <- .queries(order = 1L)
  for (name in names(queries))
    assert_error(queries[[name]](), paste0("dimension_order of 1 for 2 dimensions (", name, ")"),
                 argument = "dimension_order")
}

run_all_tests()

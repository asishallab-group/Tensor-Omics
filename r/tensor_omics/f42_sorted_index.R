# Generated. Do not edit.

#' The value at a rank of the sorted index: the position-th smallest of `values`
#'
#' Generated from the Fortran procedure \code{f42_sorted_index::sorted_index_value_at}, whose argument names
#' are the ones an error message reports.
#'
#' This entry point seeds \code{values_perm} and sorts it by \code{values}.
#' Call \code{sorted_index_value_at_expert} to do that yourself.
#'
#' @param values a numeric vector. The values to look up
#' @param position a integer scalar. The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
#'   The minimum valid value is `1`.
#'   The maximum valid value is `n_values`.
#' @return a numeric scalar. The value at that rank: the position-th smallest of `values`
#' @export
sorted_index_value_at <- function(values, position) {
    values <- .tox_as_double_vector(values, "values")
    position <- .tox_as_integer_scalar(position, "position")
    .result <- .Call("sorted_index_value_at_call", values, position)
    .arguments <- c("values", "n_values", "position", "sorted_value", "ierr")
    .sources <- c(NA_character_, "values", NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    .result$sorted_value
}

#' The value at a rank of the sorted index: the position-th smallest of `values`
#'
#' Generated from the Fortran procedure \code{f42_sorted_index::sorted_index_value_at_expert}, whose argument names
#' are the ones an error message reports.
#'
#' The expert entry point: you supply \code{values_perm} yourself.
#' \code{sorted_index_value_at} seeds \code{values_perm} and sorts it by \code{values}.
#'
#' @param values a numeric vector. The values to look up
#' @param values_perm a integer vector. The sorted index of `values`, as
#'   \code{\link{build_sorted_index}} returns it. The allocating entry point
#'   builds it for you; the expert one takes the index you supply as it is, so a caller
#'   that already holds one can reuse it: the result is the value its `position`-th entry
#'   points to.
#'   The minimum valid value is `1`.
#'   The maximum valid value is `n_values`.
#' @param position a integer scalar. The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
#'   The minimum valid value is `1`.
#'   The maximum valid value is `n_values`.
#' @return a numeric scalar. The value at that rank: the position-th smallest of `values`
#' @export
sorted_index_value_at_expert <- function(values, values_perm, position) {
    values <- .tox_as_double_vector(values, "values")
    values_perm <- .tox_as_integer_vector(values_perm, "values_perm")
    position <- .tox_as_integer_scalar(position, "position")
    if (length(values_perm) != length(values))
        .tox_shape_error("values_perm", 1L, length(values_perm), "'values' implies n_values == ", length(values), "n_values")

    .result <- .Call("sorted_index_value_at_expert_call", values, values_perm, position)
    .arguments <- c("values", "values_perm", "n_values", "position", "sorted_value", "ierr")
    .sources <- c(NA_character_, NA_character_, "values", NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    .result$sorted_value
}

#' The sorted index of `values`: the positions that put it in ascending order
#'
#' Generated from the Fortran procedure \code{f42_sorted_index::build_sorted_index}, whose argument names
#' are the ones an error message reports.
#'
#' @param values a numeric vector. The values to index
#' @return a integer vector. The 1-based positions of the values in ascending order of value: the first points
#'   to the smallest value, the last to the largest. Equal values come in an unspecified
#'   order.
#' @export
build_sorted_index <- function(values) {
    values <- .tox_as_double_vector(values, "values")
    .result <- .Call("build_sorted_index_call", values)
    .arguments <- c("values", "n_values", "sorted_indices", "ierr")
    .sources <- c(NA_character_, "values", NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    .result$sorted_indices
}

#' The positions of the values in [lower_bound, upper_bound], in ascending order of value
#'
#' Finds the values between two inclusive bounds through the sorted index of `values`.
#' With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
#' index, O(log n_values + n_matches). Each entry point first validates every value (and the
#' expert one every index entry), O(n_values); the allocating one also builds the index, an
#' O(n_values log n_values) sort.
#'
#' Generated from the Fortran procedure \code{f42_sorted_index::sorted_index_range_query}, whose argument names
#' are the ones an error message reports.
#'
#' This entry point seeds \code{values_perm} and sorts it by \code{values}.
#' Call \code{sorted_index_range_query_expert} to do that yourself.
#'
#' @param values a numeric vector. The values to search
#' @param lower_bound a numeric scalar. The smallest value to match, inclusive
#'   The maximum valid value is `upper_bound`.
#' @param upper_bound a numeric scalar. The largest value to match, inclusive
#' @return a integer vector. The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
#'   ascending order of value; equal values come in an unspecified order.
#'   The first `n_matches` elements will hold the results.
#' @export
sorted_index_range_query <- function(values, lower_bound, upper_bound) {
    values <- .tox_as_double_vector(values, "values")
    lower_bound <- .tox_as_double_scalar(lower_bound, "lower_bound")
    upper_bound <- .tox_as_double_scalar(upper_bound, "upper_bound")
    .result <- .Call("sorted_index_range_query_call", values, lower_bound, upper_bound)
    .arguments <- c("values", "n_values", "lower_bound", "upper_bound", "output_indices", "n_matches", "ierr")
    .sources <- c(NA_character_, "values", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    utils::head(.result$output_indices, .result$n_matches)
}

#' The positions of the values in [lower_bound, upper_bound], in ascending order of value
#'
#' Finds the values between two inclusive bounds through the sorted index of `values`.
#' With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
#' index, O(log n_values + n_matches). Each entry point first validates every value (and the
#' expert one every index entry), O(n_values); the allocating one also builds the index, an
#' O(n_values log n_values) sort.
#'
#' Generated from the Fortran procedure \code{f42_sorted_index::sorted_index_range_query_expert}, whose argument names
#' are the ones an error message reports.
#'
#' The expert entry point: you supply \code{values_perm} yourself.
#' \code{sorted_index_range_query} seeds \code{values_perm} and sorts it by \code{values}.
#'
#' @param values a numeric vector. The values to search
#' @param values_perm a integer vector. The sorted index of `values`, as \code{\link{build_sorted_index}}
#'   returns it. The allocating entry point builds it for you; the expert one takes the
#'   index you supply, so a caller that already holds one can reuse it across queries.
#'   Its entries are only checked to lie within `values`: an index that does not sort
#'   `values` gives unspecified positions, possibly repeated, each within `values`.
#'   The minimum valid value is `1`.
#'   The maximum valid value is `n_values`.
#' @param lower_bound a numeric scalar. The smallest value to match, inclusive
#'   The maximum valid value is `upper_bound`.
#' @param upper_bound a numeric scalar. The largest value to match, inclusive
#' @return a integer vector. The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
#'   ascending order of value; equal values come in an unspecified order.
#'   The first `n_matches` elements will hold the results.
#' @export
sorted_index_range_query_expert <- function(values, values_perm, lower_bound, upper_bound) {
    values <- .tox_as_double_vector(values, "values")
    values_perm <- .tox_as_integer_vector(values_perm, "values_perm")
    lower_bound <- .tox_as_double_scalar(lower_bound, "lower_bound")
    upper_bound <- .tox_as_double_scalar(upper_bound, "upper_bound")
    if (length(values_perm) != length(values))
        .tox_shape_error("values_perm", 1L, length(values_perm), "'values' implies n_values == ", length(values), "n_values")

    .result <- .Call("sorted_index_range_query_expert_call", values, values_perm, lower_bound, upper_bound)
    .arguments <- c("values", "values_perm", "n_values", "lower_bound", "upper_bound", "output_indices", "n_matches", "ierr")
    .sources <- c(NA_character_, NA_character_, "values", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    utils::head(.result$output_indices, .result$n_matches)
}

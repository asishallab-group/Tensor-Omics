# Generated. Do not edit.

#' Subroutine to deserialize a flat character array from a file
#'
#' Generated from the Fortran procedure \code{f42_serde_arrays_deserialize_char::deserialize_char_helper}, whose argument names
#' are the ones an error message reports.
#'
#' @param filename a string. Name of the file
#'   Trailing blanks are not part of the value, as in Fortran: they are dropped.
#' @return a character vector. Pre-allocated array to read the data into
#' @export
deserialize_char_helper <- function(filename) {
    filename <- .tox_as_string(filename, "filename")
    .arguments <- c("arr", "n_strings", "strlen", "arr_shape", "filename", "ierr")
    .sources <- c(NA_character_, "arr", NA_character_, "arr", NA_character_, NA_character_)
    .shapes <- c("n_strings", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .get_array_metadata_result <- tryCatch(get_array_metadata(filename = filename, dims_out_capacity = 15L), tox_error = function(e) .tox_consumer_error(e, c(filename = 5L), .arguments, .sources))
    strlen <- .get_array_metadata_result$type_code
    arr_shape <- .get_array_metadata_result$dims_out

    .result <- .Call("deserialize_char_helper_call", strlen, arr_shape, filename)
    .status <- check_err_code(.result$ierr, .arguments, .sources, shapes = .shapes)

    .result$arr
}

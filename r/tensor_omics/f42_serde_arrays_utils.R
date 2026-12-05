# Generated. Do not edit.

#' Get the metadata of an array file
#'
#' Generated from the Fortran procedure \code{f42_serde_arrays_utils::get_array_metadata}, whose argument names
#' are the ones an error message reports.
#'
#' @param filename a string. Name of the file
#'   Trailing blanks are not part of the value, as in Fortran: they are dropped.
#' @param dims_out_capacity a integer scalar. Capacity of `dims_out`: at least the file's number of dimensions (15 holds any file)
#' @return a named list with elements:
#'   \item{dims_out}{a integer vector. Array to store output dimensions
#'     The first `ndims` elements will hold the results.}
#'   \item{type_code}{a integer scalar. Type code of the serialized array}
#' @export
get_array_metadata <- function(filename, dims_out_capacity) {
    filename <- .tox_as_string(filename, "filename")
    dims_out_capacity <- .tox_as_integer_scalar(dims_out_capacity, "dims_out_capacity")
    .tox_check_extent(dims_out_capacity, "dims_out_capacity")
    .result <- .Call("get_array_metadata_call", filename, dims_out_capacity)
    .arguments <- c("filename", "dims_out", "dims_out_capacity", "ndims", "type_code", "ierr")
    .status <- check_err_code(.result$ierr, .arguments)

    list(
        dims_out = utils::head(.result$dims_out, .result$ndims),
        type_code = .result$type_code
    )
}

# Generated from tox_errors. Do not edit.

ARG_POS_FACTOR <- 10000L

# the codes, exported so a caller can compare against a name
ERR_OK <- 0L
ERR_FILE_OPEN <- 101L
ERR_READ_MAGIC <- 102L
ERR_READ_TYPE <- 103L
ERR_READ_NDIMS <- 104L
ERR_READ_DIMS <- 105L
ERR_READ_CHARLEN <- 106L
ERR_READ_DATA <- 107L
ERR_WRITE_MAGIC <- 112L
ERR_WRITE_TYPE <- 113L
ERR_WRITE_NDIMS <- 114L
ERR_WRITE_DIMS <- 115L
ERR_WRITE_CHARLEN <- 116L
ERR_WRITE_DATA <- 117L
ERR_FILE_ADD <- 121L
ERR_FILE_EXTRACT <- 122L
ERR_FILE_CLOSE <- 123L
ERR_INVALID_FORMAT <- 200L
ERR_INVALID_INPUT <- 201L
ERR_EMPTY_INPUT <- 202L
ERR_DIM_MISMATCH <- 203L
ERR_NAN_INF <- 204L
ERR_UNSUPPORTED_TYPE <- 205L
ERR_SIZE_MISMATCH <- 206L
ERR_TYPE_MISMATCH <- 207L
ERR_STRING_TOO_LONG <- 208L
ERR_IDX_OUT_OF_BOUNDS <- 209L
ERR_DIVISION_BY_ZERO <- 210L
ERR_ALLOC_FAIL <- 301L
ERR_POINTER_NULL <- 302L
STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED <- 401L
STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY <- 402L
STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED <- 403L
STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED <- 404L
STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED <- 405L
STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS <- 411L
STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD <- 412L
STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS <- 413L
STAT_ADAPTIVE_STOP_TAU <- 421L
STAT_ADAPTIVE_STOP_K_MAX <- 422L
STAT_ADAPTIVE_STOP_RESIDUAL_CAP <- 423L
STAT_ADAPTIVE_STOP_EXHAUSTED <- 424L
STAT_ADAPTIVE_STOP_ZERO_DISPERSION <- 425L
STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS <- 426L
ERR_UNIT_NOT_CONNECTED <- 5002L
ERR_INTERNAL <- 9001L
ERR_UNKNOWN <- 9999L

.tox_messages <- c(
    "101" = "could not open file",
    "102" = "could not read magic number",
    "103" = "could not read array type error",
    "104" = "could not read number of dimensions",
    "105" = "could not read array dimensions",
    "106" = "could not read character length",
    "107" = "could not read array data",
    "112" = "could not write magic number",
    "113" = "could not write array type error",
    "114" = "could not write number of dimensions",
    "115" = "could not write array dimensions",
    "116" = "could not write character length",
    "117" = "could not write array data",
    "121" = "Could not add file to archive",
    "122" = "Could not extract file from archive",
    "123" = "Failed to close the file",
    "200" = "invalid format detected",
    "201" = "invalid input arguments",
    "202" = "empty input arrays",
    "203" = "dimensions do not match expected shape",
    "204" = "NaN or Inf found where not allowed",
    "205" = "unsupported data type encountered",
    "206" = "Array size mismatch",
    "207" = "Array type read does not match expected type",
    "208" = "String exceeds buffer size",
    "209" = "Array index out of bounds",
    "210" = "Division by zero encountered",
    "301" = "memory allocation failed",
    "302" = "null pointer dereference",
    "5002" = "Fortran runtime error: unit not connected",
    "9001" = "unexpected internal state or logic error",
    "9999" = "unknown error"
)

.tox_names <- c(
    "101" = "ERR_FILE_OPEN",
    "102" = "ERR_READ_MAGIC",
    "103" = "ERR_READ_TYPE",
    "104" = "ERR_READ_NDIMS",
    "105" = "ERR_READ_DIMS",
    "106" = "ERR_READ_CHARLEN",
    "107" = "ERR_READ_DATA",
    "112" = "ERR_WRITE_MAGIC",
    "113" = "ERR_WRITE_TYPE",
    "114" = "ERR_WRITE_NDIMS",
    "115" = "ERR_WRITE_DIMS",
    "116" = "ERR_WRITE_CHARLEN",
    "117" = "ERR_WRITE_DATA",
    "121" = "ERR_FILE_ADD",
    "122" = "ERR_FILE_EXTRACT",
    "123" = "ERR_FILE_CLOSE",
    "200" = "ERR_INVALID_FORMAT",
    "201" = "ERR_INVALID_INPUT",
    "202" = "ERR_EMPTY_INPUT",
    "203" = "ERR_DIM_MISMATCH",
    "204" = "ERR_NAN_INF",
    "205" = "ERR_UNSUPPORTED_TYPE",
    "206" = "ERR_SIZE_MISMATCH",
    "207" = "ERR_TYPE_MISMATCH",
    "208" = "ERR_STRING_TOO_LONG",
    "209" = "ERR_IDX_OUT_OF_BOUNDS",
    "210" = "ERR_DIVISION_BY_ZERO",
    "301" = "ERR_ALLOC_FAIL",
    "302" = "ERR_POINTER_NULL",
    "5002" = "ERR_UNIT_NOT_CONNECTED",
    "9001" = "ERR_INTERNAL",
    "9999" = "ERR_UNKNOWN"
)

.tox_classes <- c(
    "101" = "tox_io_error",
    "102" = "tox_io_error",
    "103" = "tox_io_error",
    "104" = "tox_io_error",
    "105" = "tox_io_error",
    "106" = "tox_io_error",
    "107" = "tox_io_error",
    "112" = "tox_io_error",
    "113" = "tox_io_error",
    "114" = "tox_io_error",
    "115" = "tox_io_error",
    "116" = "tox_io_error",
    "117" = "tox_io_error",
    "121" = "tox_io_error",
    "122" = "tox_io_error",
    "123" = "tox_io_error",
    "200" = "tox_input_error",
    "201" = "tox_input_error",
    "202" = "tox_input_error",
    "203" = "tox_input_error",
    "204" = "tox_input_error",
    "205" = "tox_input_error",
    "206" = "tox_input_error",
    "207" = "tox_input_error",
    "208" = "tox_input_error",
    "209" = "tox_input_error",
    "210" = "tox_input_error",
    "301" = "tox_memory_error",
    "302" = "tox_memory_error",
    "5002" = "tox_runtime_error",
    "9001" = "tox_internal_error",
    "9999" = "tox_internal_error"
)

# status codes are outcomes, not failures, and never raise
.tox_statuses <- c(
    "401" = "STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED",
    "402" = "STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY",
    "403" = "STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED",
    "404" = "STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED",
    "405" = "STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED",
    "411" = "STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS",
    "412" = "STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD",
    "413" = "STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS",
    "421" = "STAT_ADAPTIVE_STOP_TAU",
    "422" = "STAT_ADAPTIVE_STOP_K_MAX",
    "423" = "STAT_ADAPTIVE_STOP_RESIDUAL_CAP",
    "424" = "STAT_ADAPTIVE_STOP_EXHAUSTED",
    "425" = "STAT_ADAPTIVE_STOP_ZERO_DISPERSION",
    "426" = "STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS"
)

#' Signal a tensor-omics error
#'
#' @param message the human-readable message
#' @param class the specific condition class, a subclass of `tox_error`
#' @param code the tox_errors code, position stripped
#' @param name the code's name, e.g. `"ERR_INVALID_INPUT"`
#' @param argument the offending argument, if the code named one
#' @keywords internal
.tox_raise <- function(message, class, code = NA_integer_,
                    name = NA_character_, argument = NA_character_) {
    cond <- structure(
        class = c(class, "tox_error", "error", "condition"),
        list(message = message, call = sys.call(-1),
                        code = code, name = name, argument = argument)
    )
    stop(cond)
}

#' Signal an argument the binding refused before calling the library
#'
#' A `tox_input_error`, like an input error the Fortran reports, with `code` NA.
#' @keywords internal
.tox_argument_error <- function(message, class, argument) {
    .tox_raise(message, c(class, "tox_input_error"), argument = argument)
}

#' @keywords internal
.tox_type_error <- function(argument, expected, value) {
    .tox_argument_error(
        sprintf("'%s' must be %s, not %s", argument, expected, class(value)[1]),
        "tox_type_error", argument
    )
}

#' @keywords internal
.tox_na_error <- function(argument) {
    .tox_argument_error(
        sprintf("'%s' contains NA, which tensor-omics cannot represent", argument),
        "tox_na_error", argument
    )
}

#' Signal an input whose shape is not the one it is declared with
#'
#' @param dimension the 1-based dimension compared, or NA for the element count
#' @param reason why it must have `expected`, up to the value itself
#' @param shape the declared shape, for the reader
#' @keywords internal
.tox_shape_error <- function(argument, dimension, actual, reason, expected, shape) {
    where <- if (is.na(dimension)) "elements" else sprintf("along dimension %d", dimension)
    .tox_argument_error(
        sprintf("'%s' has %d %s, but %s%d; '%s' is declared with shape (%s)",
        argument, actual, where, reason, expected, argument, shape),
        "tox_shape_error", argument
    )
}

#' Raise if a tox_errors code reports an error
#'
#' @param ierr the encoded error code, argument position included
#' @param sources positionally alongside `arguments`: the argument the caller
#'   actually passed, where the Fortran one was derived from it -- an extent read
#'   off a matrix names that matrix here. NA where the Fortran argument is the
#'   caller's own.
#' @param arguments the wrapped procedure's argument names, in order, so the
#'   message can name the offending one
#' @param shapes positionally alongside `arguments`: the declared shape of an array
#'   whose size the C wrapper compares, which the message of ERR_SIZE_MISMATCH
#'   then states. NA elsewhere.
#' @param equals positionally alongside `arguments`: what an argument documented
#'   with DM_EQUALS must equal, which the message of ERR_SIZE_MISMATCH then
#'   states. NA elsewhere.
#' @return invisibly, the name of the status code if the call reported one;
#'   status codes are outcomes, not failures, and never raise
#' @keywords internal
check_err_code <- function(ierr, arguments = character(), sources = character(),
                                    shapes = character(), equals = character()) {
    code <- ierr %% ARG_POS_FACTOR
    if (code == 0L) return(invisible(NULL))

    key <- as.character(code)
    if (key %in% names(.tox_statuses))
        return(invisible(.tox_statuses[[key]]))

    arg_pos <- ierr %/% ARG_POS_FACTOR
    message <- if (key %in% names(.tox_messages)) .tox_messages[[key]]
                                                else sprintf("unmapped error code %d", code)
    argument <- NA_character_
    if (arg_pos > 0L) {
        if (arg_pos <= length(arguments)) {
            argument <- arguments[[arg_pos]]
            source <- if (arg_pos <= length(sources)) sources[[arg_pos]]
                                                else NA_character_
            if (!is.na(source)) {
                # the caller's word first, then the Fortran argument it
                # was derived from, which is what the signature calls it
                message <- sprintf("%s (argument '%s', via '%s')", message,
                                                    source, argument)
                argument <- source
            } else {
                message <- sprintf("%s (argument '%s')", message, argument)
            }
            shape <- if (arg_pos <= length(shapes)) shapes[[arg_pos]] else NA_character_
            if (!is.na(shape) && code == 206L)
                # what the array must be, which no code can carry
                message <- sprintf("%s; '%s' is declared with shape (%s)", message, arguments[[arg_pos]], shape)
            expected <- if (arg_pos <= length(equals)) equals[[arg_pos]] else NA_character_
            if (!is.na(expected) && code == 206L)
                message <- sprintf("%s; '%s' must equal %s", message, arguments[[arg_pos]], expected)
        } else {
            message <- sprintf("%s (argument %d)", message, arg_pos)
        }
    }

    class <- if (key %in% names(.tox_classes)) .tox_classes[[key]]
                                        else "tox_error"
    .tox_raise(message, class, code = code, name = .tox_names[key],
                                                argument = argument)
}

#' Signal a producer's error again, naming the caller's argument
#'
#' @param e the condition the producer raised
#' @param supplied_by for each producer argument the calling function supplied,
#'   named by it, the position of the argument that supplied it in `arguments`
#' @param arguments,sources the calling function's, as `check_err_code` takes them
#' @keywords internal
.tox_consumer_error <- function(e, supplied_by, arguments, sources = character()) {
    known <- !is.na(e$argument) && e$argument %in% names(supplied_by)
    position <- if (known) supplied_by[[e$argument]] else 0L
    if (is.na(e$code)) {
        # refused by the producer's binding before any code existed
        argument <- NA_character_
        if (position > 0L && position <= length(arguments)) {
            source <- if (position <= length(sources)) sources[[position]] else NA_character_
            argument <- if (is.na(source)) arguments[[position]] else source
        }
        .tox_argument_error(conditionMessage(e), class(e)[1], argument)
    }
    check_err_code(e$code + position * ARG_POS_FACTOR, arguments, sources)
}

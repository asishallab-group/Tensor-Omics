source("r/load_tensor_omics.R")
source("r/test_helpers.R")

# Binding tests for the serde arrays: each serializer, deserializer and get_array_metadata can be
# called, returns the documented type and shape, and raises the documented errors.
#
# The values and the byte layout are tested in Fortran (test/mod_test_f42_serde_arrays/); here a
# round trip proves the binding passes an array through (identical() also checks the type and
# the dim), and the bytes of one written file prove the binding's order: R's own column-major
# order. Every case works in a temporary directory of its own.

MAGIC <- 1178677808L
INTEGER_CODE <- -1L
REAL_CODE <- -2L
LOGICAL_CODE <- -3L
COMPLEX_CODE <- -4L

# A new temporary directory; the case removes it with on.exit(unlink(directory, recursive = TRUE))
.scratch <- function() {
  directory <- tempfile("f42_serde_arrays_")
  dir.create(directory)
  directory
}

# The header of a file, in the machine's byte order.
.header <- function(type_code, extents) {
  connection <- rawConnection(raw(0), "wb")
  on.exit(close(connection))
  writeBin(as.integer(c(MAGIC, type_code, length(extents), extents)), connection, size = 4L)
  rawConnectionValue(connection)
}

.read_bytes <- function(path) readBin(path, "raw", n = file.size(path))

.assert_round_trip <- function(serialize, deserialize, array, msg) {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "array.bin")
  serialize(array, path)
  back <- deserialize(path)
  assert_true(identical(back, array),
              paste0(msg, ": not identical: ", paste(deparse(back), collapse = " ")))
}

test_int_round_trip <- function() {
  .assert_round_trip(serialize_int_helper, deserialize_int_helper, array(c(1L, -2L, 3L), dim = 3L), "int, 3")
  .assert_round_trip(serialize_int_helper, deserialize_int_helper, matrix(1:6, nrow = 2L), "int, 2x3")
  .assert_round_trip(serialize_int_helper, deserialize_int_helper, array(1:12, dim = c(2L, 3L, 2L)), "int, 2x3x2")
  .assert_round_trip(serialize_int_helper, deserialize_int_helper, matrix(integer(0), nrow = 0L, ncol = 3L),
                     "int, 0x3")
}

test_real_round_trip <- function() {
  .assert_round_trip(serialize_real_helper, deserialize_real_helper, array(c(1.5, -2.5, 3.5), dim = 3L), "real, 3")
  .assert_round_trip(serialize_real_helper, deserialize_real_helper, matrix(c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5), nrow = 2L),
                     "real, 2x3")
  .assert_round_trip(serialize_real_helper, deserialize_real_helper, matrix(numeric(0), nrow = 0L, ncol = 3L),
                     "real, 0x3")
}

test_real_keeps_na <- function() {
  # R's NA is a NaN with a payload; the file keeps its bits, so it comes back as NA
  .assert_round_trip(serialize_real_helper, deserialize_real_helper, array(c(NA_real_, NaN, Inf, -Inf), dim = 4L),
                     "real, NA NaN Inf -Inf")
}

test_complex_round_trip <- function() {
  .assert_round_trip(serialize_complex_helper, deserialize_complex_helper,
                     array(complex(real = c(1.5, -2.5), imaginary = c(-1, 2)), dim = 2L), "complex, 2")
  .assert_round_trip(serialize_complex_helper, deserialize_complex_helper,
                     matrix(complex(real = 1:6, imaginary = -(1:6)), nrow = 2L), "complex, 2x3")
}

test_logical_round_trip <- function() {
  .assert_round_trip(serialize_logical_helper, deserialize_logical_helper, array(c(TRUE, FALSE, TRUE), dim = 3L),
                     "logical, 3")
  .assert_round_trip(serialize_logical_helper, deserialize_logical_helper,
                     matrix(c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE), nrow = 2L), "logical, 2x3")
}

test_char_round_trip <- function() {
  # trailing blanks are not kept: the strings are padded to the longest in the file
  .assert_round_trip(serialize_char_helper, deserialize_char_helper, array(c("a", "bb", "ccc"), dim = 3L), "char, 3")
  .assert_round_trip(serialize_char_helper, deserialize_char_helper,
                     matrix(c("r1c1", "r2c1", "r1c2", "r2c2", "r1c3", "r2c3x"), nrow = 2L), "char, 2x3")
}

test_every_rank_the_format_holds <- function() {
  # ranks 6 and 15 come back in every type; 16, one more than Fortran's maximum, is refused
  dims_6 <- c(2L, 1L, 1L, 1L, 1L, 3L)
  dims_15 <- c(rep(1L, 14L), 2L)
  cases <- list(list("int", serialize_int_helper, deserialize_int_helper, function(n) seq_len(n)),
                list("real", serialize_real_helper, deserialize_real_helper, function(n) seq_len(n) + 0.5),
                list("complex", serialize_complex_helper, deserialize_complex_helper,
                     function(n) complex(real = seq_len(n), imaginary = -seq_len(n))),
                list("logical", serialize_logical_helper, deserialize_logical_helper, function(n) seq_len(n) %% 2L == 0L),
                list("char", serialize_char_helper, deserialize_char_helper, function(n) paste0("s", seq_len(n))))
  for (case in cases) {
    for (dims in list(dims_6, dims_15)) {
      .assert_round_trip(case[[2]], case[[3]], array(case[[4]](prod(dims)), dim = dims),
                         paste0(case[[1]], ", rank ", length(dims)))
    }
    directory <- .scratch()
    path <- file.path(directory, "rank_16.bin")
    assert_error(case[[2]](array(case[[4]](1L), dim = rep(1L, 16L)), path), paste0(case[[1]], ", rank 16"),
                 ERR_INVALID_INPUT, argument = "arr")
    assert_false(file.exists(path), paste0(case[[1]], ", rank 16: a file was written"))
    unlink(directory, recursive = TRUE)
  }
}

test_file_is_column_major <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "order.bin")
  serialize_int_helper(matrix(c(0L, 3L, 1L, 4L, 2L, 5L), nrow = 2L), path)
  connection <- file(path, "rb")
  words <- readBin(connection, "integer", n = 11L, size = 4L)
  close(connection)
  assert_true(identical(words, c(MAGIC, INTEGER_CODE, 2L, 2L, 3L, 0L, 3L, 1L, 4L, 2L, 5L)),
              paste("unexpected words:", toString(words)))
}

test_logical_written_as_01 <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "flags.bin")
  serialize_logical_helper(c(TRUE, FALSE), path)
  assert_true(identical(.read_bytes(path), c(.header(LOGICAL_CODE, 2L), as.raw(c(1L, 0L)))),
              paste("unexpected file:", toString(.read_bytes(path))))
}

test_logical_any_nonzero_byte_is_true <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "flags.bin")
  writeBin(c(.header(LOGICAL_CODE, 4L), as.raw(c(0L, 1L, 2L, 255L))), path)
  back <- deserialize_logical_helper(path)
  assert_true(identical(back, array(c(FALSE, TRUE, TRUE, TRUE), dim = 4L)),
              paste("unexpected flags:", toString(back)))
}

test_get_array_metadata <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "metadata.bin")
  cases <- list(list(serialize_int_helper, matrix(0L, 2L, 3L), INTEGER_CODE),
                list(serialize_real_helper, matrix(0, 2L, 3L), REAL_CODE),
                list(serialize_logical_helper, matrix(FALSE, 2L, 3L), LOGICAL_CODE),
                list(serialize_complex_helper, matrix(0i, 2L, 3L), COMPLEX_CODE),
                list(serialize_char_helper, matrix("seven77", 2L, 3L), 7L))
  for (case in cases) {
    case[[1]](case[[2]], path)
    metadata <- get_array_metadata(path, 5L)
    assert_true(identical(sort(names(metadata)), c("dims_out", "type_code")),
                paste("names:", toString(names(metadata))))
    assert_true(identical(metadata$dims_out, c(2L, 3L)), paste("dims_out:", toString(metadata$dims_out)))
    assert_true(identical(metadata$type_code, case[[3]]), paste("type code:", metadata$type_code))
  }
}

test_get_array_metadata_refuses_a_negative_capacity <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "metadata.bin")
  serialize_int_helper(c(1L, 2L), path)
  assert_error(get_array_metadata(path, -1L), "a capacity of -1", argument = "dims_out_capacity")
}

test_get_array_metadata_refuses_a_capacity_below_ndims <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "metadata.bin")
  serialize_int_helper(matrix(0L, 2L, 3L), path)
  assert_error(get_array_metadata(path, 1L), "a capacity of 1 for 2 dimensions", ERR_DIM_MISMATCH,
               argument = "dims_out_capacity")
}

test_missing_file <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "missing.bin")
  assert_error(get_array_metadata(path, 5L), "get_array_metadata of a missing file", ERR_FILE_OPEN)
  assert_error(deserialize_int_helper(path), "deserialize of a missing file", ERR_FILE_OPEN)
}

test_type_mismatch <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "ints.bin")
  serialize_int_helper(c(1L, 2L), path)
  assert_error(deserialize_real_helper(path), "an int file read as real", ERR_TYPE_MISMATCH)
}

test_bad_magic <- function() {
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "bad.bin")
  connection <- file(path, "wb")
  writeBin(c(MAGIC + 1L, INTEGER_CODE, 1L, 1L, 7L), connection, size = 4L)
  close(connection)
  assert_error(deserialize_int_helper(path), "a wrong magic number", ERR_INVALID_FORMAT)
}

test_corrupt_headers_raise_a_tox_error <- function() {
  # a header that cannot describe its file is refused by the library, before the binding sizes
  # an array by it
  directory <- .scratch()
  on.exit(unlink(directory, recursive = TRUE))
  path <- file.path(directory, "corrupt.bin")
  cases <- list(list(.header(INTEGER_CODE, c(-1L, -2L)), deserialize_int_helper, "extents -1 x -2"),
                list(.header(INTEGER_CODE, -1L), deserialize_int_helper, "extent -1"),
                list(.header(LOGICAL_CODE, c(65536L, 65536L)), deserialize_logical_helper,
                     "65536 x 65536 logicals in 20 bytes"),
                list(c(.header(INTEGER_CODE, 2L), writeBin(c(5L, 6L), raw(), size = 4L), as.raw(0L)),
                     deserialize_int_helper, "a trailing byte"))
  for (case in cases) {
    writeBin(case[[1]], path)
    assert_error(case[[2]](path), case[[3]], ERR_INVALID_FORMAT)
    assert_error(get_array_metadata(path, 15L), paste("get_array_metadata,", case[[3]]), ERR_INVALID_FORMAT)
  }
}

run_all_tests()

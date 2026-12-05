!> The `get_array_metadata` cases: what it reports of a file's header, and the broken files the
!| header reader every deserializer shares refuses. `dims_out` past `ndims` is not pinned: it is
!| not documented.
module mod_test_get_array_metadata
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_READ_MAGIC, ERR_READ_TYPE, ERR_READ_NDIMS, ERR_READ_DIMS, &
                          ERR_INVALID_FORMAT, ERR_DIM_MISMATCH, ERR_READ_DATA
    use f42_serde_arrays_utils, only: get_array_metadata
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_get_array_metadata

contains

    !> Every case of `get_array_metadata`.
    function get_all_tests_get_array_metadata() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_get_array_metadata_values", test_get_array_metadata_values)
        all_tests(2) = test_case("test_get_array_metadata_rank_0", test_get_array_metadata_rank_0)
        all_tests(3) = test_case("test_get_array_metadata_broken_headers", test_get_array_metadata_broken_headers)
        all_tests(4) = test_case("test_get_array_metadata_missing_file", test_get_array_metadata_missing_file)
        all_tests(5) = test_case("test_get_array_metadata_capacity", test_get_array_metadata_capacity)
        all_tests(6) = test_case("test_get_array_metadata_corrupt_headers", test_get_array_metadata_corrupt_headers)
    end function get_all_tests_get_array_metadata

    !> The number of dimensions, the extents and the type code of a 2x3 file of each type and of
    !| strings of length 7, and of a file of rank 15.
    subroutine test_get_array_metadata_values()
        integer(int32), parameter :: TYPE_CODES(5) = [INTEGER_CODE, REAL_CODE, LOGICAL_CODE, COMPLEX_CODE, 7]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: dims_out(15), ndims, type_code, ierr, i_code

        call create_scratch_directory(scratch, "get_array_metadata_values")
        filename = scratch_file(scratch, "metadata.bin")
        do i_code = 1, size(TYPE_CODES, kind=int32)
            call write_scratch_file(filename, header_bytes(TYPE_CODES(i_code), SHAPE_RANK_2) &
                                    //zero_bytes(6*element_width(TYPE_CODES(i_code))))
            call get_array_metadata(filename, dims_out, 2, ndims, type_code, ierr)
            call assert_err(ierr, ERR_OK, "test_get_array_metadata_values: type code "//TYPE_CODES(i_code))
            call assert_equal_int(ndims, 2, "test_get_array_metadata_values: ndims, type code "//TYPE_CODES(i_code))
            call assert_equal_array_int(dims_out, SHAPE_RANK_2, 2, &
                                        "test_get_array_metadata_values: extents, type code "//TYPE_CODES(i_code))
            call assert_equal_int(type_code, TYPE_CODES(i_code), "test_get_array_metadata_values: type code "//TYPE_CODES(i_code))
        end do

        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_RANK_15)//zero_bytes(6*4))
        call get_array_metadata(filename, dims_out, 15, ndims, type_code, ierr)
        call assert_err(ierr, ERR_OK, "test_get_array_metadata_values: rank 15")
        call assert_equal_int(ndims, 15, "test_get_array_metadata_values: rank 15, ndims")
        call assert_equal_array_int(dims_out, SHAPE_RANK_15, 15, "test_get_array_metadata_values: rank 15, extents")
        call remove_scratch_directory(scratch)
    end subroutine test_get_array_metadata_values

    !> A file with 0 dimensions: ndims 0, and any capacity holds its no extents, 0 too.
    subroutine test_get_array_metadata_rank_0()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: no_extents(0), dims_out(1), ndims, type_code, ierr

        call create_scratch_directory(scratch, "get_array_metadata_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call write_scratch_file(filename, header_bytes(REAL_CODE, no_extents)//zero_bytes(8))
        call get_array_metadata(filename, dims_out, 0, ndims, type_code, ierr)
        call assert_err(ierr, ERR_OK, "test_get_array_metadata_rank_0")
        call assert_equal_int(ndims, 0, "test_get_array_metadata_rank_0: ndims")
        call assert_equal_int(type_code, REAL_CODE, "test_get_array_metadata_rank_0: type code")
        call remove_scratch_directory(scratch)
    end subroutine test_get_array_metadata_rank_0

    !> The broken headers every reader refuses, each with the code of what it lacks: an empty file
    !| and three bytes have no magic number; a wrong one, and the right one in the other byte
    !| order (a file from a machine of the other endianness), are not this format; then a file that
    !| ends after the magic number, after the type code, and one extent short; -1 and 16
    !| dimensions are not this format.
    subroutine test_get_array_metadata_broken_headers()
        integer(int32), parameter :: N_BROKEN = 9
        integer(int32), parameter :: EXPECTED_CODES(N_BROKEN) = [ERR_READ_MAGIC, ERR_READ_MAGIC, ERR_INVALID_FORMAT, &
                                                                 ERR_INVALID_FORMAT, ERR_READ_TYPE, ERR_READ_NDIMS, &
                                                                 ERR_READ_DIMS, ERR_INVALID_FORMAT, ERR_INVALID_FORMAT]
        character(len=32), parameter :: NAMES(N_BROKEN) = [character(len=32) :: "empty", "three bytes", &
                                                           "a wrong magic number", "the magic number byte-swapped", &
                                                           "only the magic number", "no number of dimensions", &
                                                           "an extent missing", "-1 dimensions", "16 dimensions"]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, magic_bytes, swapped_magic, content
        integer(int32) :: dims_out(15), ndims, type_code, ierr, i_broken, i_byte

        call create_scratch_directory(scratch, "get_array_metadata_broken_headers")
        filename = scratch_file(scratch, "broken.bin")
        magic_bytes = int32_bytes(MAGIC)
        swapped_magic = ""
        do i_byte = 4, 1, -1
            swapped_magic = swapped_magic//magic_bytes(i_byte:i_byte)
        end do
        do i_broken = 1, N_BROKEN
            select case (i_broken)
            case (1); content = ""
            case (2); content = magic_bytes(1:3)
            case (3); content = int32_bytes(MAGIC + 1)//int32_bytes(INTEGER_CODE)//int32_bytes(1)//int32_bytes(1) &
                                //int32_bytes(5)
            case (4); content = swapped_magic//int32_bytes(INTEGER_CODE)//int32_bytes(1)//int32_bytes(1)//int32_bytes(5)
            case (5); content = magic_bytes
            case (6); content = magic_bytes//int32_bytes(INTEGER_CODE)
            case (7); content = magic_bytes//int32_bytes(INTEGER_CODE)//int32_bytes(2)//int32_bytes(3)
            case (8); content = magic_bytes//int32_bytes(INTEGER_CODE)//int32_bytes(-1)
            case (9); content = magic_bytes//int32_bytes(INTEGER_CODE)//int32_bytes(16)//zero_bytes(16*4)
            end select
            call write_scratch_file(filename, content)
            call get_array_metadata(filename, dims_out, 15, ndims, type_code, ierr)
            call assert_err(ierr, EXPECTED_CODES(i_broken), "test_get_array_metadata_broken_headers: "//trim(NAMES(i_broken)))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_get_array_metadata_broken_headers

    !> A missing file is refused, and no unit it never opened is closed.
    subroutine test_get_array_metadata_missing_file()
        type(scratch_directory_type) :: scratch
        integer(int32) :: dims_out(5), ndims, type_code, ierr

        call create_scratch_directory(scratch, "get_array_metadata_missing_file")
        call clear_stack()
        call get_array_metadata(scratch%path//"/missing.bin", dims_out, 5, ndims, type_code, ierr)
        call check_error_unit_connected("test_get_array_metadata_missing_file")
        call assert_err(ierr, ERR_FILE_OPEN, "test_get_array_metadata_missing_file")
        call remove_scratch_directory(scratch)
    end subroutine test_get_array_metadata_missing_file

    !> A capacity of exactly ndims holds the extents; one less is refused, naming the capacity
    !| (argument 3).
    subroutine test_get_array_metadata_capacity()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: dims_out(2), ndims, type_code, ierr

        call create_scratch_directory(scratch, "get_array_metadata_capacity")
        filename = scratch_file(scratch, "two_by_three.bin")
        call write_scratch_file(filename, int_ranks_image(2))
        call get_array_metadata(filename, dims_out, 2, ndims, type_code, ierr)
        call assert_err(ierr, ERR_OK, "test_get_array_metadata_capacity: capacity 2 for 2 dimensions")
        call assert_equal_array_int(dims_out, SHAPE_RANK_2, 2, "test_get_array_metadata_capacity: capacity 2 for 2 dimensions")
        call get_array_metadata(filename, dims_out, 1, ndims, type_code, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_get_array_metadata_capacity: capacity 1 for 2 dimensions", 3)
        call remove_scratch_directory(scratch)
    end subroutine test_get_array_metadata_capacity

    !> A header that cannot describe the file it heads is refused before anything is sized by it:
    !| a negative extent, an unknown type code, 65536 x 65536 elements (more than an int32
    !| counts) in a file of 20 bytes, one trailing byte, and a logical file of the old four-byte
    !| width are not this format; a file one element short is short of data. Two that the file's
    !| size alone would let through: extents -1 x -2 with the two elements their product claims,
    !| and 65536^4 elements in a header-only file (2^64, which an int64 product wraps around to 0).
    subroutine test_get_array_metadata_corrupt_headers()
        integer(int32), parameter :: N_CORRUPT = 8
        integer(int32), parameter :: EXPECTED_CODES(N_CORRUPT) = [ERR_INVALID_FORMAT, ERR_INVALID_FORMAT, &
                                                                  ERR_INVALID_FORMAT, ERR_INVALID_FORMAT, &
                                                                  ERR_INVALID_FORMAT, ERR_READ_DATA, &
                                                                  ERR_INVALID_FORMAT, ERR_INVALID_FORMAT]
        character(len=40), parameter :: NAMES(N_CORRUPT) = [character(len=40) :: "a negative extent", &
                                                            "type code -5", "65536 x 65536 logicals", &
                                                            "one trailing byte", "four-byte logicals", &
                                                            "one element short", &
                                                            "-1 x -2 with two elements", &
                                                            "65536^4 in a header-only file"]
        integer(int32), parameter :: NEGATIVE(2) = [3, -1], ONE(1) = [1], HUGE_COUNT(2) = [65536, 65536]
        integer(int32), parameter :: TWO(1) = [2], THREE(1) = [3]
        integer(int32), parameter :: BOTH_NEGATIVE(2) = [-1, -2], WRAPPING(4) = [65536, 65536, 65536, 65536]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, content
        integer(int32) :: dims_out(15), ndims, type_code, ierr, i_corrupt

        call create_scratch_directory(scratch, "get_array_metadata_corrupt_headers")
        filename = scratch_file(scratch, "corrupt.bin")
        do i_corrupt = 1, N_CORRUPT
            select case (i_corrupt)
            case (1); content = header_bytes(INTEGER_CODE, NEGATIVE)
            case (2); content = header_bytes(-5, ONE)//zero_bytes(4)
            case (3); content = header_bytes(LOGICAL_CODE, HUGE_COUNT)
            case (4); content = header_bytes(INTEGER_CODE, TWO)//int32_bytes(1)//int32_bytes(2)//achar(0)
            case (5); content = header_bytes(LOGICAL_CODE, TWO)//int32_bytes(1)//int32_bytes(0)
            case (6); content = header_bytes(INTEGER_CODE, THREE)//int32_bytes(1)//int32_bytes(2)
            case (7); content = header_bytes(INTEGER_CODE, BOTH_NEGATIVE)//int32_bytes(1)//int32_bytes(2)
            case (8); content = header_bytes(INTEGER_CODE, WRAPPING)
            end select
            call write_scratch_file(filename, content)
            call get_array_metadata(filename, dims_out, 15, ndims, type_code, ierr)
            call assert_err(ierr, EXPECTED_CODES(i_corrupt), "test_get_array_metadata_corrupt_headers: "//trim(NAMES(i_corrupt)))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_get_array_metadata_corrupt_headers
end module mod_test_get_array_metadata

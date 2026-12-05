!> The `deserialize_int_helper` cases, and through them its five `deserialize_int_<n>d` wrappers:
!| each reads a file whose bytes the case spells out.
module mod_test_deserialize_int_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_TYPE_MISMATCH, ERR_DIM_MISMATCH, ERR_READ_DATA, &
                          ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_deserialize_int
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_deserialize_int_helper

contains

    !> Every case of `deserialize_int_helper`.
    function get_all_tests_deserialize_int_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(11))
        all_tests(1) = test_case("test_deserialize_int_ranks_1_to_5", test_deserialize_int_ranks_1_to_5)
        all_tests(2) = test_case("test_deserialize_int_helper_rank_0", test_deserialize_int_helper_rank_0)
        all_tests(3) = test_case("test_deserialize_int_helper_rank_15", test_deserialize_int_helper_rank_15)
        all_tests(4) = test_case("test_deserialize_int_empty", test_deserialize_int_empty)
        all_tests(5) = test_case("test_deserialize_int_type_mismatch", test_deserialize_int_type_mismatch)
        all_tests(6) = test_case("test_deserialize_int_shape_mismatch", test_deserialize_int_shape_mismatch)
        all_tests(7) = test_case("test_deserialize_int_short_payload", test_deserialize_int_short_payload)
        all_tests(8) = test_case("test_deserialize_int_missing_file", test_deserialize_int_missing_file)
        all_tests(9) = test_case("test_deserialize_int_extremes", test_deserialize_int_extremes)
        all_tests(10) = test_case("test_deserialize_int_negative_n", test_deserialize_int_negative_n)
        all_tests(11) = test_case("test_deserialize_int_shape_must_hold_n", test_deserialize_int_shape_must_hold_n)
    end function get_all_tests_deserialize_int_helper

    !> Each wrapper reads the elements of a file in column-major order; a 1x1 array too.
    subroutine test_deserialize_int_ranks_1_to_5()
        integer(int32), parameter :: SHAPE_ONE_BY_ONE(2) = [1, 1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: rank_1(3), rank_2(2, 3), rank_3(2, 1, 2), rank_4(2, 1, 1, 2), rank_5(1, 2, 1, 1, 2)
        integer(int32) :: one_by_one(1, 1), ierr

        call create_scratch_directory(scratch, "deserialize_int_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call write_scratch_file(filename, int_ranks_image(1))
        call deserialize_int_1d(rank_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_ranks_1_to_5: rank 1")
        call assert_equal_array_int(rank_1, INT_RANK_1, size(rank_1), "test_deserialize_int_ranks_1_to_5: rank 1")
        call write_scratch_file(filename, int_ranks_image(2))
        call deserialize_int_2d(rank_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_ranks_1_to_5: rank 2")
        call assert_equal_array_int(rank_2, INT_RANK_2, size(rank_2), "test_deserialize_int_ranks_1_to_5: rank 2")
        call write_scratch_file(filename, int_ranks_image(3))
        call deserialize_int_3d(rank_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_ranks_1_to_5: rank 3")
        call assert_equal_array_int(rank_3, INT_RANK_3, size(rank_3), "test_deserialize_int_ranks_1_to_5: rank 3")
        call write_scratch_file(filename, int_ranks_image(4))
        call deserialize_int_4d(rank_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_ranks_1_to_5: rank 4")
        call assert_equal_array_int(rank_4, INT_RANK_4, size(rank_4), "test_deserialize_int_ranks_1_to_5: rank 4")
        call write_scratch_file(filename, int_ranks_image(5))
        call deserialize_int_5d(rank_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_ranks_1_to_5: rank 5")
        call assert_equal_array_int(rank_5, INT_RANK_5, size(rank_5), "test_deserialize_int_ranks_1_to_5: rank 5")

        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_ONE_BY_ONE)//int32_bytes(7))
        call deserialize_int_2d(one_by_one, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_ranks_1_to_5: 1x1")
        call assert_equal_int(one_by_one(1, 1), 7, "test_deserialize_int_ranks_1_to_5: 1x1")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_ranks_1_to_5

    !> A file with 0 dimensions holds one element, read with no extents.
    subroutine test_deserialize_int_helper_rank_0()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: no_extents(0), scalar(1), ierr

        call create_scratch_directory(scratch, "deserialize_int_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, no_extents)//int32_bytes(42))
        call deserialize_int_helper(scalar, 1, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_helper_rank_0")
        call assert_equal_int(scalar(1), 42, "test_deserialize_int_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_helper_rank_0

    !> A file of Fortran's maximum rank is read like any other.
    subroutine test_deserialize_int_helper_rank_15()
        integer(int32), parameter :: EXPECTED(6) = [1, 2, 3, 4, 5, 6]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: values(6), ierr

        call create_scratch_directory(scratch, "deserialize_int_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_RANK_15)//int32_bytes(1)//int32_bytes(2) &
                                //int32_bytes(3)//int32_bytes(4)//int32_bytes(5)//int32_bytes(6))
        call deserialize_int_helper(values, 6, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_helper_rank_15")
        call assert_equal_array_int(values, EXPECTED, 6, "test_deserialize_int_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_helper_rank_15

    !> A header with no elements reads into an empty array: length 0, and 0x3.
    subroutine test_deserialize_int_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: empty_1d(0), empty_2d(0, 3), ierr

        call create_scratch_directory(scratch, "deserialize_int_empty")
        filename = scratch_file(scratch, "empty.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_EMPTY_1D))
        call deserialize_int_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_empty: length 0")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_EMPTY_2D))
        call deserialize_int_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_empty

    !> A file of every other type is refused: real, logical, complex, and strings of length 4.
    subroutine test_deserialize_int_type_mismatch()
        integer(int32), parameter :: OTHER_CODES(4) = [REAL_CODE, LOGICAL_CODE, COMPLEX_CODE, 4]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: values(2), ierr, i_code

        call create_scratch_directory(scratch, "deserialize_int_type_mismatch")
        filename = scratch_file(scratch, "other_type.bin")
        do i_code = 1, size(OTHER_CODES, kind=int32)
            call write_scratch_file(filename, other_type_file(OTHER_CODES(i_code)))
            call deserialize_int_1d(values, filename, ierr)
            call assert_err(ierr, ERR_TYPE_MISMATCH, "test_deserialize_int_type_mismatch: type code "//OTHER_CODES(i_code))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_type_mismatch

    !> A 2x3 file is refused by 2x4, 3x3, 2x3x1 and 2 arrays, and read by a 2x3 one.
    subroutine test_deserialize_int_shape_mismatch()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: more_columns(2, 4), more_rows(3, 3), more_dims(2, 3, 1), fewer_dims(2), same_shape(2, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_int_shape_mismatch")
        filename = scratch_file(scratch, "two_by_three.bin")
        call write_scratch_file(filename, int_ranks_image(2))
        call deserialize_int_2d(more_columns, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_int_shape_mismatch: 2x3 into 2x4")
        call deserialize_int_2d(more_rows, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_int_shape_mismatch: 2x3 into 3x3")
        call deserialize_int_3d(more_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_int_shape_mismatch: 2x3 into 2x3x1")
        call deserialize_int_1d(fewer_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_int_shape_mismatch: 2x3 into 2")
        call deserialize_int_2d(same_shape, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_shape_mismatch: 2x3 into 2x3")
        call assert_equal_array_int(same_shape, INT_RANK_2, size(same_shape), "test_deserialize_int_shape_mismatch: values")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_shape_mismatch

    !> A file one element short is refused.
    subroutine test_deserialize_int_short_payload()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: values(3), ierr

        call create_scratch_directory(scratch, "deserialize_int_short_payload")
        filename = scratch_file(scratch, "short.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_RANK_1)//int32_bytes(1)//int32_bytes(-2))
        call deserialize_int_1d(values, filename, ierr)
        call assert_err(ierr, ERR_READ_DATA, "test_deserialize_int_short_payload")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_short_payload

    !> A missing file is refused, and no unit it never opened is closed.
    subroutine test_deserialize_int_missing_file()
        type(scratch_directory_type) :: scratch
        integer(int32) :: values(3), ierr

        call create_scratch_directory(scratch, "deserialize_int_missing_file")
        call clear_stack()
        call deserialize_int_1d(values, scratch%path//"/missing.bin", ierr)
        call check_error_unit_connected("test_deserialize_int_missing_file")
        call assert_err(ierr, ERR_FILE_OPEN, "test_deserialize_int_missing_file")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_missing_file

    !> The smallest and the largest int32 are read as they are.
    subroutine test_deserialize_int_extremes()
        integer(int32), parameter :: EXPECTED(2) = [MOST_NEGATIVE_INT32, huge(1_int32)]
        integer(int32), parameter :: SHAPE_EXTREMES(1) = [2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: values(2), ierr

        call create_scratch_directory(scratch, "deserialize_int_extremes")
        filename = scratch_file(scratch, "extremes.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_EXTREMES) &
                                //int32_bytes(MOST_NEGATIVE_INT32)//int32_bytes(huge(1_int32)))
        call deserialize_int_1d(values, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_extremes")
        call assert_equal_array_int(values, EXPECTED, 2, "test_deserialize_int_extremes")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_extremes

    !> A negative number of elements is refused, naming it (argument 2).
    subroutine test_deserialize_int_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_int_negative_n")
        filename = scratch_file(scratch, "one.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, SHAPE_ONE)//int32_bytes(1))
        call deserialize_int_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_int_negative_n", 2)
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument
    !| 3): asked for 3x3 with room for two, a 3x3 file is refused instead of read in part;
    !| -1x-2, whose product is two, is refused too; 2x0 with room for none reads a 2x0 file.
    subroutine test_deserialize_int_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: values(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_int_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, THREE_BY_THREE)//zero_bytes(9*4))
        call deserialize_int_helper(values, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_deserialize_int_shape_must_hold_n: 3x3 into two", 3)
        call deserialize_int_helper(values, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_int_shape_must_hold_n: -1x-2", 3)
        call write_scratch_file(filename, header_bytes(INTEGER_CODE, TWO_BY_ZERO))
        call deserialize_int_helper(values, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_int_shape_must_hold_n: 2x0 into none")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_int_shape_must_hold_n
end module mod_test_deserialize_int_helper

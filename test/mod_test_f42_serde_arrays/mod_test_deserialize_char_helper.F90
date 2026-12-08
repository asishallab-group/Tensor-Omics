!> The `deserialize_char_helper` cases, and through them its five `deserialize_char_<n>d` wrappers:
!| each reads a file whose bytes the case spells out. The strings' length is part of the type: a
!| file of another length is another type.
module mod_test_deserialize_char_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_TYPE_MISMATCH, ERR_DIM_MISMATCH, ERR_READ_DATA, &
                          ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_deserialize_char
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_deserialize_char_helper

contains

    !> Every case of `deserialize_char_helper`.
    function get_all_tests_deserialize_char_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(12))
        all_tests(1) = test_case("test_deserialize_char_ranks_1_to_5", test_deserialize_char_ranks_1_to_5)
        all_tests(2) = test_case("test_deserialize_char_helper_rank_0", test_deserialize_char_helper_rank_0)
        all_tests(3) = test_case("test_deserialize_char_helper_rank_15", test_deserialize_char_helper_rank_15)
        all_tests(4) = test_case("test_deserialize_char_empty", test_deserialize_char_empty)
        all_tests(5) = test_case("test_deserialize_char_type_mismatch", test_deserialize_char_type_mismatch)
        all_tests(6) = test_case("test_deserialize_char_shape_mismatch", test_deserialize_char_shape_mismatch)
        all_tests(7) = test_case("test_deserialize_char_short_payload", test_deserialize_char_short_payload)
        all_tests(8) = test_case("test_deserialize_char_missing_file", test_deserialize_char_missing_file)
        all_tests(9) = test_case("test_deserialize_char_negative_n", test_deserialize_char_negative_n)
        all_tests(10) = test_case("test_deserialize_char_shape_must_hold_n", test_deserialize_char_shape_must_hold_n)
        all_tests(11) = test_case("test_deserialize_char_negative_strlen", test_deserialize_char_negative_strlen)
        all_tests(12) = test_case("test_deserialize_char_length_0", test_deserialize_char_length_0)
    end function get_all_tests_deserialize_char_helper

    !> Each wrapper reads the strings of a file in column-major order, trailing blanks included:
    !| lengths 3, 5 and 10.
    subroutine test_deserialize_char_ranks_1_to_5()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: rank_1(3), rank_4(2, 1, 1, 2)
        character(len=5) :: rank_2(2, 3), rank_5(1, 2, 1, 1, 2)
        character(len=10) :: rank_3(2, 1, 2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call write_scratch_file(filename, char_ranks_image(1))
        call deserialize_char_1d(rank_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_ranks_1_to_5: rank 1")
        call assert_equal_array_char(rank_1, CHAR_RANK_1, 3, size(rank_1), "test_deserialize_char_ranks_1_to_5: rank 1")
        call write_scratch_file(filename, char_ranks_image(2))
        call deserialize_char_2d(rank_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_ranks_1_to_5: rank 2")
        call assert_equal_array_char(rank_2, CHAR_RANK_2, 5, size(rank_2), "test_deserialize_char_ranks_1_to_5: rank 2")
        call write_scratch_file(filename, char_ranks_image(3))
        call deserialize_char_3d(rank_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_ranks_1_to_5: rank 3")
        call assert_equal_array_char(rank_3, CHAR_RANK_3, 10, size(rank_3), "test_deserialize_char_ranks_1_to_5: rank 3")
        call write_scratch_file(filename, char_ranks_image(4))
        call deserialize_char_4d(rank_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_ranks_1_to_5: rank 4")
        call assert_equal_array_char(rank_4, CHAR_RANK_4, 3, size(rank_4), "test_deserialize_char_ranks_1_to_5: rank 4")
        call write_scratch_file(filename, char_ranks_image(5))
        call deserialize_char_5d(rank_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_ranks_1_to_5: rank 5")
        call assert_equal_array_char(rank_5, CHAR_RANK_5, 5, size(rank_5), "test_deserialize_char_ranks_1_to_5: rank 5")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_ranks_1_to_5

    !> A file with 0 dimensions holds one string, read with no extents.
    subroutine test_deserialize_char_helper_rank_0()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=2) :: scalar(1)
        integer(int32) :: no_extents(0), ierr

        call create_scratch_directory(scratch, "deserialize_char_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call write_scratch_file(filename, header_bytes(2, no_extents)//"ab")
        call deserialize_char_helper(scalar, 1, 2, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_helper_rank_0")
        call assert_string_equal(scalar(1), "ab", "test_deserialize_char_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_helper_rank_0

    !> A file of Fortran's maximum rank is read like any other.
    subroutine test_deserialize_char_helper_rank_15()
        character(len=2), parameter :: EXPECTED(6) = ["s1", "s2", "s3", "s4", "s5", "s6"]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=2) :: values(6)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call write_scratch_file(filename, header_bytes(2, SHAPE_RANK_15)//"s1s2s3s4s5s6")
        call deserialize_char_helper(values, 6, 2, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_helper_rank_15")
        call assert_equal_array_char(values, EXPECTED, 2, 6, "test_deserialize_char_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_helper_rank_15

    !> A header with no strings reads into an empty array: length 0, and 0x3.
    subroutine test_deserialize_char_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=4) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_empty")
        filename = scratch_file(scratch, "empty.bin")
        call write_scratch_file(filename, header_bytes(4, SHAPE_EMPTY_1D))
        call deserialize_char_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_empty: length 0")
        call write_scratch_file(filename, header_bytes(4, SHAPE_EMPTY_2D))
        call deserialize_char_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_empty

    !> A file of every numeric type is refused, and so are strings of another length: 4 and 2
    !| into strings of length 3.
    subroutine test_deserialize_char_type_mismatch()
        integer(int32), parameter :: OTHER_CODES(6) = [INTEGER_CODE, REAL_CODE, LOGICAL_CODE, COMPLEX_CODE, 4, 2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: values(2)
        integer(int32) :: ierr, i_code

        call create_scratch_directory(scratch, "deserialize_char_type_mismatch")
        filename = scratch_file(scratch, "other_type.bin")
        do i_code = 1, size(OTHER_CODES, kind=int32)
            call write_scratch_file(filename, other_type_file(OTHER_CODES(i_code)))
            call deserialize_char_1d(values, filename, ierr)
            call assert_err(ierr, ERR_TYPE_MISMATCH, "test_deserialize_char_type_mismatch: type code "//OTHER_CODES(i_code))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_type_mismatch

    !> A 2x3 file is refused by 2x4, 3x3, 2x3x1 and 2 arrays, and read by a 2x3 one.
    subroutine test_deserialize_char_shape_mismatch()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=5) :: more_columns(2, 4), more_rows(3, 3), more_dims(2, 3, 1), fewer_dims(2), same_shape(2, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_shape_mismatch")
        filename = scratch_file(scratch, "two_by_three.bin")
        call write_scratch_file(filename, char_ranks_image(2))
        call deserialize_char_2d(more_columns, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_char_shape_mismatch: 2x3 into 2x4")
        call deserialize_char_2d(more_rows, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_char_shape_mismatch: 2x3 into 3x3")
        call deserialize_char_3d(more_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_char_shape_mismatch: 2x3 into 2x3x1")
        call deserialize_char_1d(fewer_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_char_shape_mismatch: 2x3 into 2")
        call deserialize_char_2d(same_shape, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_shape_mismatch: 2x3 into 2x3")
        call assert_equal_array_char(same_shape, CHAR_RANK_2, 5, size(same_shape), "test_deserialize_char_shape_mismatch: values")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_shape_mismatch

    !> A file one string short is refused.
    subroutine test_deserialize_char_short_payload()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: values(3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_short_payload")
        filename = scratch_file(scratch, "short.bin")
        call write_scratch_file(filename, header_bytes(3, SHAPE_RANK_1)//"a  "//"bb ")
        call deserialize_char_1d(values, filename, ierr)
        call assert_err(ierr, ERR_READ_DATA, "test_deserialize_char_short_payload")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_short_payload

    !> A missing file is refused, and no unit it never opened is closed.
    subroutine test_deserialize_char_missing_file()
        type(scratch_directory_type) :: scratch
        character(len=3) :: values(3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_missing_file")
        call clear_stack()
        call deserialize_char_1d(values, scratch%path//"/missing.bin", ierr)
        call check_error_unit_connected("test_deserialize_char_missing_file")
        call assert_err(ierr, ERR_FILE_OPEN, "test_deserialize_char_missing_file")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_missing_file

    !> A negative number of elements is refused, naming it (argument 2).
    subroutine test_deserialize_char_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_negative_n")
        filename = scratch_file(scratch, "one.bin")
        call write_scratch_file(filename, header_bytes(3, SHAPE_ONE)//"abc")
        call deserialize_char_helper(values, -1, 3, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_char_negative_n", 2)
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument
    !| 4): asked for 3x3 with room for two, a 3x3 file is refused instead of read in part;
    !| -1x-2, whose product is two, is refused too; 2x0 with room for none reads a 2x0 file.
    subroutine test_deserialize_char_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: values(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call write_scratch_file(filename, header_bytes(3, THREE_BY_THREE)//zero_bytes(9*3))
        call deserialize_char_helper(values, 2, 3, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_deserialize_char_shape_must_hold_n: 3x3 into two", 4)
        call deserialize_char_helper(values, 2, 3, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_char_shape_must_hold_n: -1x-2", 4)
        call write_scratch_file(filename, header_bytes(3, TWO_BY_ZERO))
        call deserialize_char_helper(values, 0, 3, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_shape_must_hold_n: 2x0 into none")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_shape_must_hold_n

    !> A negative string length is refused, naming it (argument 3): not a type mismatch against
    !| strings of length 3, and not accepted against strings of length 0.
    subroutine test_deserialize_char_negative_strlen()
        integer(int32), parameter :: SHAPE_TWO(1) = [2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: values(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_negative_strlen")
        filename = scratch_file(scratch, "strings.bin")
        call write_scratch_file(filename, header_bytes(3, SHAPE_TWO)//"abc"//"def")
        call deserialize_char_helper(values, 2, -1, SHAPE_TWO, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_char_negative_strlen: strings of length 3", 3)
        call write_scratch_file(filename, header_bytes(0, SHAPE_TWO))
        call deserialize_char_helper(values, 2, -1, SHAPE_TWO, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_char_negative_strlen: strings of length 0", 3)
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_negative_strlen

    !> A file of strings of length 0 (type code 0, no payload) reads into strings of length 0,
    !| under every compiler.
    subroutine test_deserialize_char_length_0()
        integer(int32), parameter :: SHAPE_TWO(1) = [2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=0) :: empty_strings(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_char_length_0")
        filename = scratch_file(scratch, "length_0.bin")
        call write_scratch_file(filename, header_bytes(0, SHAPE_TWO))
        call deserialize_char_1d(empty_strings, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_char_length_0")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_char_length_0
end module mod_test_deserialize_char_helper

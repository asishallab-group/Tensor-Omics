!> The `serialize_char_helper` cases, and through them its five `serialize_char_<n>d` wrappers:
!| each file compared byte for byte with the image the fixtures spell out. A string array's type
!| code is its length, and every string is written blank-padded to it.
module mod_test_serialize_char_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use file_contents, only: assert_file_equals, assert_no_file
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_serialize_char
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_serialize_char_helper

contains

    !> Every case of `serialize_char_helper`.
    function get_all_tests_serialize_char_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(9))
        all_tests(1) = test_case("test_serialize_char_ranks_1_to_5", test_serialize_char_ranks_1_to_5)
        all_tests(2) = test_case("test_serialize_char_helper_rank_0", test_serialize_char_helper_rank_0)
        all_tests(3) = test_case("test_serialize_char_helper_rank_15", test_serialize_char_helper_rank_15)
        all_tests(4) = test_case("test_serialize_char_empty", test_serialize_char_empty)
        all_tests(5) = test_case("test_serialize_char_length_0", test_serialize_char_length_0)
        all_tests(6) = test_case("test_serialize_char_unwritable_path", test_serialize_char_unwritable_path)
        all_tests(7) = test_case("test_serialize_char_negative_n", test_serialize_char_negative_n)
        all_tests(8) = test_case("test_serialize_char_shape_must_hold_n", test_serialize_char_shape_must_hold_n)
        all_tests(9) = test_case("test_serialize_char_helper_rank_16_refused", test_serialize_char_helper_rank_16_refused)
    end function get_all_tests_serialize_char_helper

    !> Each wrapper writes the header, the length as the type code, and then the strings in
    !| column-major order, trailing blanks included: lengths 3, 5 and 10.
    subroutine test_serialize_char_ranks_1_to_5()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call serialize_char_1d(CHAR_RANK_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_ranks_1_to_5: rank 1")
        call assert_file_equals(filename, char_ranks_image(1), "test_serialize_char_ranks_1_to_5: rank 1")
        call serialize_char_2d(CHAR_RANK_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_ranks_1_to_5: rank 2")
        call assert_file_equals(filename, char_ranks_image(2), "test_serialize_char_ranks_1_to_5: rank 2")
        call serialize_char_3d(CHAR_RANK_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_ranks_1_to_5: rank 3")
        call assert_file_equals(filename, char_ranks_image(3), "test_serialize_char_ranks_1_to_5: rank 3")
        call serialize_char_4d(CHAR_RANK_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_ranks_1_to_5: rank 4")
        call assert_file_equals(filename, char_ranks_image(4), "test_serialize_char_ranks_1_to_5: rank 4")
        call serialize_char_5d(CHAR_RANK_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_ranks_1_to_5: rank 5")
        call assert_file_equals(filename, char_ranks_image(5), "test_serialize_char_ranks_1_to_5: rank 5")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_ranks_1_to_5

    !> No extents and one string: a scalar, with 0 dimensions in the header.
    subroutine test_serialize_char_helper_rank_0()
        character(len=2), parameter :: SCALAR(1) = ["ab"]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: no_extents(0), ierr

        call create_scratch_directory(scratch, "serialize_char_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call serialize_char_helper(SCALAR, 1, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_helper_rank_0")
        call assert_file_equals(filename, header_bytes(2, no_extents)//"ab", "test_serialize_char_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_helper_rank_0

    !> Fortran's maximum rank, the most the format holds, is written like any other.
    subroutine test_serialize_char_helper_rank_15()
        character(len=2), parameter :: VALUES(6) = ["s1", "s2", "s3", "s4", "s5", "s6"]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call serialize_char_helper(VALUES, 6, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_helper_rank_15")
        call assert_file_equals(filename, header_bytes(2, SHAPE_RANK_15)//"s1s2s3s4s5s6", "test_serialize_char_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_helper_rank_15

    !> An empty array is a header with no strings: a 1-d one of length 0, and a 0x3 one.
    subroutine test_serialize_char_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=4) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_empty")
        filename = scratch_file(scratch, "empty.bin")
        call serialize_char_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_empty: length 0")
        call assert_file_equals(filename, header_bytes(4, SHAPE_EMPTY_1D), "test_serialize_char_empty: length 0")
        call serialize_char_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_empty: 0x3")
        call assert_file_equals(filename, header_bytes(4, SHAPE_EMPTY_2D), "test_serialize_char_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_empty

    !> Strings of length 0 are written with type code 0 and take no bytes.
    subroutine test_serialize_char_length_0()
        integer(int32), parameter :: SHAPE_TWO(1) = [2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=0) :: empty_strings(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_length_0")
        filename = scratch_file(scratch, "length_0.bin")
        call serialize_char_1d(empty_strings, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_length_0")
        call assert_file_equals(filename, header_bytes(0, SHAPE_TWO), "test_serialize_char_length_0")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_length_0

    !> A path in a missing directory is refused, creates nothing, and closes no unit it never opened.
    subroutine test_serialize_char_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/out.bin"
        call clear_stack()
        call serialize_char_1d(CHAR_RANK_1, filename, ierr)
        call check_error_unit_connected("test_serialize_char_unwritable_path")
        call assert_err(ierr, ERR_FILE_OPEN, "test_serialize_char_unwritable_path")
        call assert_no_file(filename, "test_serialize_char_unwritable_path")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_unwritable_path

    !> A negative number of elements is refused, naming it (argument 2), before a file is created.
    subroutine test_serialize_char_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        character(len=3) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_negative_n")
        filename = scratch_file(scratch, "negative_n.bin")
        values = "abc"
        call serialize_char_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_char_negative_n", 2)
        call assert_no_file(filename, "test_serialize_char_negative_n")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument 3), or
    !| the header would contradict the elements after it: 3x3 for two elements, and -1x-2, whose
    !| product is two, are refused before a file is created; 2x0 for no elements is an empty array.
    subroutine test_serialize_char_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        character(len=3), parameter :: VALUES(2) = ["abc", "def"]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call serialize_char_helper(VALUES, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_serialize_char_shape_must_hold_n: 3x3 for two", 3)
        call assert_no_file(filename, "test_serialize_char_shape_must_hold_n: 3x3 for two")
        call serialize_char_helper(VALUES, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_char_shape_must_hold_n: -1x-2", 3)
        call assert_no_file(filename, "test_serialize_char_shape_must_hold_n: -1x-2")
        call serialize_char_helper(VALUES, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_char_shape_must_hold_n: 2x0 for none")
        call assert_file_equals(filename, header_bytes(3, TWO_BY_ZERO), "test_serialize_char_shape_must_hold_n: 2x0 for none")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_shape_must_hold_n

    !> One dimension more than Fortran's maximum, which the format holds, is refused, naming the
    !| extents (argument 3), before a file is created: no reader could read it back.
    subroutine test_serialize_char_helper_rank_16_refused()
        character(len=2), parameter :: VALUES(1) = ["ab"]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_char_helper_rank_16_refused")
        filename = scratch_file(scratch, "rank_16.bin")
        call serialize_char_helper(VALUES, 1, SHAPE_RANK_16, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_char_helper_rank_16_refused", 3)
        call assert_no_file(filename, "test_serialize_char_helper_rank_16_refused")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_char_helper_rank_16_refused
end module mod_test_serialize_char_helper

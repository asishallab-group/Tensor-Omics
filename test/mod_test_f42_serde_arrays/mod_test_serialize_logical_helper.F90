!> The `serialize_logical_helper` cases, and through them its five `serialize_logical_<n>d` wrappers:
!| each file compared byte for byte with the image the fixtures spell out, so a true flag must be
!| written as 01 whatever bytes the compiler holds it in.
module mod_test_serialize_logical_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use test_suite, only: test_case
    use scratch_directory
    use file_contents, only: assert_no_file
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_serialize_logical
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_serialize_logical_helper

contains

    !> Every case of `serialize_logical_helper`.
    function get_all_tests_serialize_logical_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(5))
        all_tests(1) = test_case("test_serialize_logical_empty", test_serialize_logical_empty)
        all_tests(2) = test_case("test_serialize_logical_unwritable_path", test_serialize_logical_unwritable_path)
        all_tests(3) = test_case("test_serialize_logical_negative_n", test_serialize_logical_negative_n)
        all_tests(4) = test_case("test_serialize_logical_shape_must_hold_n", test_serialize_logical_shape_must_hold_n)
        all_tests(5) = test_case("test_serialize_logical_helper_rank_16_refused", test_serialize_logical_helper_rank_16_refused)
    end function get_all_tests_serialize_logical_helper

    !> An empty array is a header with no elements: a 1-d one of length 0, and a 0x3 one.
    subroutine test_serialize_logical_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_empty")
        filename = scratch_file(scratch, "empty.bin")
        call serialize_logical_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_empty: length 0")
        call assert_file_bytes(filename, header_bytes(LOGICAL_CODE, SHAPE_EMPTY_1D), "test_serialize_logical_empty: length 0")
        call serialize_logical_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_empty: 0x3")
        call assert_file_bytes(filename, header_bytes(LOGICAL_CODE, SHAPE_EMPTY_2D), "test_serialize_logical_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_empty

    !> A path in a missing directory is refused, creates nothing, and closes no unit it never opened.
    subroutine test_serialize_logical_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/out.bin"
        call clear_stack()
        call serialize_logical_1d(LOGICAL_RANK_1, filename, ierr)
        call check_error_unit_connected("test_serialize_logical_unwritable_path")
        call assert_err(ierr, ERR_FILE_OPEN, "test_serialize_logical_unwritable_path")
        call assert_no_file(filename, "test_serialize_logical_unwritable_path")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_unwritable_path

    !> A negative number of elements is refused, naming it (argument 2), before a file is created.
    subroutine test_serialize_logical_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_negative_n")
        filename = scratch_file(scratch, "negative_n.bin")
        values = .true._c_bool
        call serialize_logical_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_logical_negative_n", 2)
        call assert_no_file(filename, "test_serialize_logical_negative_n")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument 3), or
    !| the header would contradict the elements after it: 3x3 for two elements, and -1x-2, whose
    !| product is two, are refused before a file is created; 2x0 for no elements is an empty array.
    subroutine test_serialize_logical_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        logical(c_bool), parameter :: VALUES(2) = [.true._c_bool, .false._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call serialize_logical_helper(VALUES, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_serialize_logical_shape_must_hold_n: 3x3 for two", 3)
        call assert_no_file(filename, "test_serialize_logical_shape_must_hold_n: 3x3 for two")
        call serialize_logical_helper(VALUES, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_logical_shape_must_hold_n: -1x-2", 3)
        call assert_no_file(filename, "test_serialize_logical_shape_must_hold_n: -1x-2")
        call serialize_logical_helper(VALUES, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_shape_must_hold_n: 2x0 for none")
        call assert_file_bytes(filename, header_bytes(LOGICAL_CODE, TWO_BY_ZERO), "test_serialize_logical_shape_must_hold_n: 2x0 for none")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_shape_must_hold_n

    !> One dimension more than Fortran's maximum, which the format holds, is refused, naming the
    !| extents (argument 3), before a file is created: no reader could read it back.
    subroutine test_serialize_logical_helper_rank_16_refused()
        logical(c_bool), parameter :: VALUES(1) = [.true._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_helper_rank_16_refused")
        filename = scratch_file(scratch, "rank_16.bin")
        call serialize_logical_helper(VALUES, 1, SHAPE_RANK_16, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_logical_helper_rank_16_refused", 3)
        call assert_no_file(filename, "test_serialize_logical_helper_rank_16_refused")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_helper_rank_16_refused
end module mod_test_serialize_logical_helper

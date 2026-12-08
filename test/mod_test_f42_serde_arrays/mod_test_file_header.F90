!> The header procedures every typed procedure calls, which Fortran callers may call too:
!| `write_file_header`, `read_file_header_helper` and `check_file_header`; and the published values
!| of `ARRAY_FILE_MAGIC`, the four type codes and `MAX_ARRAY_RANK`.
module mod_test_file_header
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use file_contents, only: assert_file_equals, assert_no_file
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_TYPE_MISMATCH, ERR_DIM_MISMATCH
    use f42_serde_arrays_utils, only: write_file_header, read_file_header_helper, check_file_header, ARRAY_FILE_MAGIC, &
                                      INTEGER_TYPE_CODE, REAL_TYPE_CODE, LOGICAL_TYPE_CODE, COMPLEX_TYPE_CODE, MAX_ARRAY_RANK
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_file_header

contains

    !> Every case of the header procedures.
    function get_all_tests_file_header() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_write_file_header_layout", test_write_file_header_layout)
        all_tests(2) = test_case("test_write_file_header_unwritable_path", test_write_file_header_unwritable_path)
        all_tests(3) = test_case("test_read_file_header_helper_fields", test_read_file_header_helper_fields)
        all_tests(4) = test_case("test_read_file_header_helper_missing_file", test_read_file_header_helper_missing_file)
        all_tests(5) = test_case("test_check_file_header_unit", test_check_file_header_unit)
        all_tests(6) = test_case("test_published_constants", test_published_constants)
    end function get_all_tests_file_header

    !> The header alone, and the unit left open after it for the elements.
    subroutine test_write_file_header_layout()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: unit, ierr
        logical :: connected

        call create_scratch_directory(scratch, "write_file_header_layout")
        filename = scratch_file(scratch, "header.bin")
        call write_file_header(filename, unit, REAL_CODE, SHAPE_RANK_2, ierr)
        call assert_err(ierr, ERR_OK, "test_write_file_header_layout")
        inquire (unit=unit, opened=connected)
        call assert_true(connected, "test_write_file_header_layout: the unit is left open")
        if (connected) close (unit)
        call assert_file_equals(filename, header_bytes(REAL_CODE, SHAPE_RANK_2), "test_write_file_header_layout")
        call remove_scratch_directory(scratch)
    end subroutine test_write_file_header_layout

    !> A path in a missing directory is refused with no unit, and creates nothing.
    subroutine test_write_file_header_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: unit, ierr

        call create_scratch_directory(scratch, "write_file_header_unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/header.bin"
        call clear_stack()
        call write_file_header(filename, unit, REAL_CODE, SHAPE_RANK_2, ierr)
        call check_error_unit_connected("test_write_file_header_unwritable_path")
        call assert_err(ierr, ERR_FILE_OPEN, "test_write_file_header_unwritable_path")
        call assert_equal_int(unit, -1, "test_write_file_header_unwritable_path: no unit")
        call assert_no_file(filename, "test_write_file_header_unwritable_path")
        call remove_scratch_directory(scratch)
    end subroutine test_write_file_header_unwritable_path

    !> The fields of the header, and the unit left open at the first element.
    subroutine test_read_file_header_helper_fields()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), allocatable :: dims(:)
        integer(int32) :: unit, type_code, ndims, ierr, position, first_element
        logical :: connected

        call create_scratch_directory(scratch, "read_file_header_helper_fields")
        filename = scratch_file(scratch, "fields.bin")
        call write_scratch_file(filename, int_ranks_image(2))
        call read_file_header_helper(filename, unit, type_code, ndims, dims, ierr)
        call assert_err(ierr, ERR_OK, "test_read_file_header_helper_fields")
        call assert_equal_int(type_code, INTEGER_CODE, "test_read_file_header_helper_fields: type code")
        call assert_equal_int(ndims, 2, "test_read_file_header_helper_fields: ndims")
        call assert_equal_int(size(dims, kind=int32), 2, "test_read_file_header_helper_fields: size of dims")
        if (size(dims) == 2) call assert_equal_array_int(dims, SHAPE_RANK_2, 2, "test_read_file_header_helper_fields: dims")
        inquire (unit=unit, opened=connected)
        call assert_true(connected, "test_read_file_header_helper_fields: the unit is left open")
        if (connected) then
            ! 5 header words of 4 bytes: the first element starts at byte 21
            inquire (unit=unit, pos=position)
            call assert_equal_int(position, 21, "test_read_file_header_helper_fields: position")
            read (unit) first_element
            call assert_equal_int(first_element, 11, "test_read_file_header_helper_fields: the first element is next")
            close (unit)
        end if
        call remove_scratch_directory(scratch)
    end subroutine test_read_file_header_helper_fields

    !> A missing file is refused with no unit, and no unit it never opened is closed.
    subroutine test_read_file_header_helper_missing_file()
        type(scratch_directory_type) :: scratch
        integer(int32), allocatable :: dims(:)
        integer(int32) :: unit, type_code, ndims, ierr

        call create_scratch_directory(scratch, "read_file_header_helper_missing_file")
        call clear_stack()
        call read_file_header_helper(scratch%path//"/missing.bin", unit, type_code, ndims, dims, ierr)
        call check_error_unit_connected("test_read_file_header_helper_missing_file")
        call assert_err(ierr, ERR_FILE_OPEN, "test_read_file_header_helper_missing_file")
        call assert_equal_int(unit, -1, "test_read_file_header_helper_missing_file: no unit")
        call remove_scratch_directory(scratch)
    end subroutine test_read_file_header_helper_missing_file

    !> On success the unit is left open at the first element for the caller; on a type or a shape
    !| mismatch it is closed.
    subroutine test_check_file_header_unit()
        integer(int32), parameter :: OTHER_SHAPE(2) = [3, 2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: unit, ierr
        logical :: connected

        call create_scratch_directory(scratch, "check_file_header_unit")
        filename = scratch_file(scratch, "check.bin")
        call write_scratch_file(filename, int_ranks_image(2))

        call check_file_header(filename, INTEGER_CODE, SHAPE_RANK_2, unit, ierr)
        call assert_err(ierr, ERR_OK, "test_check_file_header_unit: a match")
        inquire (unit=unit, opened=connected)
        call assert_true(connected, "test_check_file_header_unit: open after a match")
        if (connected) close (unit)

        call check_file_header(filename, REAL_CODE, SHAPE_RANK_2, unit, ierr)
        call assert_err(ierr, ERR_TYPE_MISMATCH, "test_check_file_header_unit: another type")
        inquire (unit=unit, opened=connected)
        call assert_false(connected, "test_check_file_header_unit: closed after another type")

        call check_file_header(filename, INTEGER_CODE, OTHER_SHAPE, unit, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_check_file_header_unit: another shape")
        inquire (unit=unit, opened=connected)
        call assert_false(connected, "test_check_file_header_unit: closed after another shape")
        call remove_scratch_directory(scratch)
    end subroutine test_check_file_header_unit

    !> The values a file holds, published in the module: the magic number, the type codes and the
    !| most dimensions a file holds.
    subroutine test_published_constants()
        call assert_equal_int(ARRAY_FILE_MAGIC, 1178677808, "test_published_constants: ARRAY_FILE_MAGIC")
        call assert_equal_int(INTEGER_TYPE_CODE, -1, "test_published_constants: INTEGER_TYPE_CODE")
        call assert_equal_int(REAL_TYPE_CODE, -2, "test_published_constants: REAL_TYPE_CODE")
        call assert_equal_int(LOGICAL_TYPE_CODE, -3, "test_published_constants: LOGICAL_TYPE_CODE")
        call assert_equal_int(COMPLEX_TYPE_CODE, -4, "test_published_constants: COMPLEX_TYPE_CODE")
        call assert_equal_int(MAX_ARRAY_RANK, 15, "test_published_constants: MAX_ARRAY_RANK")
    end subroutine test_published_constants
end module mod_test_file_header

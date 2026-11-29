!> The `json_open` cases: opening twice, an existing file, a path that cannot be created.
module mod_test_json_open
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_FILE_OPEN, ERR_JSON_SEQUENCE
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: assert_file_equals, assert_no_file
    implicit none
    private
    public :: get_all_tests_json_open

contains

    !> Every case of `json_open`.
    function get_all_tests_json_open() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(3))
        all_tests(1) = test_case("test_open_twice", test_open_twice)
        all_tests(2) = test_case("test_existing_file_refused", test_existing_file_refused)
        all_tests(3) = test_case("test_unwritable_path", test_unwritable_path)
    end function get_all_tests_json_open

    !> Opening an open writer fails it and removes the file it was writing.
    subroutine test_open_twice()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: first_file, second_file
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "open_twice")
        first_file = scratch_file(scratch, "open_twice_1.json")
        second_file = scratch_file(scratch, "open_twice_2.json")
        call json_open(w, first_file, ierr)
        call json_begin_array(w)
        call json_open(w, second_file, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "second open")
        call assert_equal_int(int(w%failing_call, int32), 3, "the second open is the failing call")
        call assert_no_file(first_file, "the first file is deleted")
        call assert_no_file(second_file, "the second file is never created")
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "close returns the first error")
        call remove_scratch_directory(scratch)
    end subroutine test_open_twice

    subroutine test_existing_file_refused()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "existing_file_refused")
        filename = scratch_file(scratch, "existing.json")
        call write_scratch_file(filename, "keep me")

        call clear_stack()
        call json_open(w, filename, ierr)
        call check_error_unit_connected("an existing file is refused")
        call assert_err(ierr, ERR_FILE_OPEN, "an existing file is refused")
        call assert_equal_int(int(w%failing_call, int32), 1, "open is the failing call")
        call json_element(w, 1_int32)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_FILE_OPEN, "close returns the open error")
        call assert_file_equals(filename, "keep me", "the existing file is untouched")
        call remove_scratch_directory(scratch)
    end subroutine test_existing_file_refused

    subroutine test_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/out.json"
        call clear_stack()
        call json_open(w, filename, ierr)
        call check_error_unit_connected("a path in a missing directory")
        call assert_err(ierr, ERR_FILE_OPEN, "a path in a missing directory")
        call json_close(w, ierr)
        call assert_err(ierr, ERR_FILE_OPEN, "close returns the open error")
        call assert_no_file(filename, "nothing is created")
        call remove_scratch_directory(scratch)
    end subroutine test_unwritable_path

end module mod_test_json_open

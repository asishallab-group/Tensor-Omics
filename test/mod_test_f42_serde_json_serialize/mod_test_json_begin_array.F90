!> The `json_begin_array` cases: an empty array as the root.
module mod_test_json_begin_array
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: LF
    use file_contents, only: assert_file_equals
    implicit none
    private
    public :: get_all_tests_json_begin_array

contains

    !> Every case of `json_begin_array`.
    function get_all_tests_json_begin_array() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(1))
        all_tests(1) = test_case("test_empty_array_root", test_empty_array_root)
    end function get_all_tests_json_begin_array

    subroutine test_empty_array_root()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "empty_array_root")
        filename = scratch_file(scratch, "empty_array.json")
        call json_open(w, filename, ierr)
        call json_begin_array(w)
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "an empty array is a document")
        call assert_file_equals(filename, "[]"//LF, "empty array")
        call remove_scratch_directory(scratch)
    end subroutine test_empty_array_root

end module mod_test_json_begin_array

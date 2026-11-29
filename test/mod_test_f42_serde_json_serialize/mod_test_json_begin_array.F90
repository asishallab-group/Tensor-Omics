!> The `json_begin_array` cases: an empty array as the root, and a value with a key inside an array.
module mod_test_json_begin_array
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: LF, open_fresh, assert_sequence_failure
    use file_contents, only: assert_file_equals
    implicit none
    private
    public :: get_all_tests_json_begin_array

contains

    !> Every case of `json_begin_array`.
    function get_all_tests_json_begin_array() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(2))
        all_tests(1) = test_case("test_empty_array_root", test_empty_array_root)
        all_tests(2) = test_case("test_key_in_array", test_key_in_array)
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

    subroutine test_key_in_array()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "key_in_array")
        filename = scratch_file(scratch, "seq_keyarray.json")
        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_member(w, "k", 1_int32)
        call assert_sequence_failure(w, filename, 3, "member in an array")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_element(w, 1_int32)
        call json_null(w, "k")
        call assert_sequence_failure(w, filename, 4, "keyed null in an array")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_begin_object(w, "k")
        call assert_sequence_failure(w, filename, 3, "keyed object in an array")
        call remove_scratch_directory(scratch)
    end subroutine test_key_in_array

end module mod_test_json_begin_array

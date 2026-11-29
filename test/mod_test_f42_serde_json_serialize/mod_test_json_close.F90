!> The `json_close` cases: closing with a container open, and without a root.
module mod_test_json_close
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_JSON_SEQUENCE
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: open_fresh
    use file_contents, only: assert_no_file
    implicit none
    private
    public :: get_all_tests_json_close

contains

    !> Every case of `json_close`.
    function get_all_tests_json_close() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(2))
        all_tests(1) = test_case("test_unclosed_container_at_close", test_unclosed_container_at_close)
        all_tests(2) = test_case("test_no_root_at_close", test_no_root_at_close)
    end function get_all_tests_json_close

    subroutine test_unclosed_container_at_close()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "unclosed_container_at_close")
        filename = scratch_file(scratch, "seq_unclosed.json")
        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_begin_array(w, "a")
        call json_end_array(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "close with an open object")
        call assert_equal_int(int(w%failing_call, int32), 5, "close is the failing call")
        call assert_no_file(filename, "unclosed object leaves no file")
        call remove_scratch_directory(scratch)
    end subroutine test_unclosed_container_at_close

    subroutine test_no_root_at_close()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "no_root_at_close")
        filename = scratch_file(scratch, "seq_noroot.json")
        call open_fresh(w, filename)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_JSON_SEQUENCE, "close without a root")
        call assert_equal_int(int(w%failing_call, int32), 2, "close is the failing call")
        call assert_no_file(filename, "no root leaves no file")
        call remove_scratch_directory(scratch)
    end subroutine test_no_root_at_close

end module mod_test_json_close

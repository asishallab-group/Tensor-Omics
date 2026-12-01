!> The `json_begin_object` cases: an empty object as the root, a value without a key inside an
!| object, and nesting deeper than the initial stack (the first `json_begin_object` past it grows
!| the stack).
module mod_test_json_begin_object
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
    public :: get_all_tests_json_begin_object

contains

    !> Every case of `json_begin_object`.
    function get_all_tests_json_begin_object() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(3))
        all_tests(1) = test_case("test_empty_object_root", test_empty_object_root)
        all_tests(2) = test_case("test_value_without_key_in_object", test_value_without_key_in_object)
        all_tests(3) = test_case("test_deep_nesting", test_deep_nesting)
    end function get_all_tests_json_begin_object

    subroutine test_empty_object_root()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "empty_object_root")
        filename = scratch_file(scratch, "empty_object.json")
        call json_open(w, filename, ierr)
        call assert_err(ierr, ERR_OK, "open succeeds")
        call json_begin_object(w)
        call json_end_object(w)
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "an empty object is a document")
        call assert_file_equals(filename, "{}"//LF, "empty object")
        call remove_scratch_directory(scratch)
    end subroutine test_empty_object_root

    subroutine test_value_without_key_in_object()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "value_without_key_in_object")
        filename = scratch_file(scratch, "seq_nokey.json")
        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_element(w, 1_int32)
        call assert_sequence_failure(w, filename, 3, "value without key in an object")

        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_begin_array(w)
        call assert_sequence_failure(w, filename, 3, "array without key in an object")

        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_null(w)
        call assert_sequence_failure(w, filename, 3, "null without key in an object")
        call remove_scratch_directory(scratch)
    end subroutine test_value_without_key_in_object

    !> Nesting deeper than the initial stack grows it.
    subroutine test_deep_nesting()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32), parameter :: depth = 100
        type(json_writer) :: w
        integer(int32) :: ierr, level

        call create_scratch_directory(scratch, "deep_nesting")
        filename = scratch_file(scratch, "deep.json")
        call json_open(w, filename, ierr)
        do level = 1, depth
            if (mod(level, 2) == 1) then
                call json_begin_array(w)
            else
                call json_begin_object(w)
                call json_begin_array(w, "k")
                call json_end_array(w)
                call json_begin_array(w, "a")
            end if
        end do
        call json_element(w, 1_int32)
        do level = depth, 1, -1
            call json_end_array(w)
            if (mod(level, 2) == 0) call json_end_object(w)
        end do
        call json_close(w, ierr)
        call assert_err(ierr, ERR_OK, "deep nesting")
        call assert_file_equals(filename, repeat('[{"k":[],"a":[', depth/2)//"1"//repeat("]}]", depth/2)//LF, &
                                "deep nesting")
        call remove_scratch_directory(scratch)
    end subroutine test_deep_nesting

end module mod_test_json_begin_object

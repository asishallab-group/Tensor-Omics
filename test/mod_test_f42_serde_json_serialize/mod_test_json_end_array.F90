!> The `json_end_array` cases: an end that does not match the innermost open container. The case
!| also ends an array as an object, which `json_end_object` refuses by the same rule.
module mod_test_json_end_array
    use test_suite, only: test_case
    use scratch_directory
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: open_fresh, assert_sequence_failure
    implicit none
    private
    public :: get_all_tests_json_end_array

contains

    !> Every case of `json_end_array`.
    function get_all_tests_json_end_array() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(1))
        all_tests(1) = test_case("test_mismatched_end", test_mismatched_end)
    end function get_all_tests_json_end_array

    subroutine test_mismatched_end()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "mismatched_end")
        filename = scratch_file(scratch, "seq_mismatch.json")
        call open_fresh(w, filename)
        call json_begin_object(w)
        call json_end_array(w)
        call assert_sequence_failure(w, filename, 3, "object ended as an array")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_begin_array(w)
        call json_end_array(w)
        call json_end_object(w)
        call assert_sequence_failure(w, filename, 5, "array ended as an object")
        call remove_scratch_directory(scratch)
    end subroutine test_mismatched_end

end module mod_test_json_end_array

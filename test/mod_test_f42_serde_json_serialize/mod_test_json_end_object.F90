!> The `json_end_object` cases: an end with no container open. The case also ends one array too
!| many, which `json_end_array` refuses by the same rule.
module mod_test_json_end_object
    use test_suite, only: test_case
    use scratch_directory
    use f42_serde_json_serialize
    use mod_test_f42_serde_json_serialize_fixtures, only: open_fresh, assert_sequence_failure
    implicit none
    private
    public :: get_all_tests_json_end_object

contains

    !> Every case of `json_end_object`.
    function get_all_tests_json_end_object() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(1))
        all_tests(1) = test_case("test_end_without_container", test_end_without_container)
    end function get_all_tests_json_end_object

    subroutine test_end_without_container()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        type(json_writer) :: w

        call create_scratch_directory(scratch, "end_without_container")
        filename = scratch_file(scratch, "seq_noopen.json")
        call open_fresh(w, filename)
        call json_end_object(w)
        call assert_sequence_failure(w, filename, 2, "end with nothing open")

        call open_fresh(w, filename)
        call json_begin_array(w)
        call json_end_array(w)
        call json_end_array(w)
        call assert_sequence_failure(w, filename, 4, "one end too many")
        call remove_scratch_directory(scratch)
    end subroutine test_end_without_container

end module mod_test_json_end_object

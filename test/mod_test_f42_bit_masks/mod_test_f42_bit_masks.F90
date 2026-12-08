!> The `f42_bit_masks` suite: one suite for the module, as #194 asks. Each of the six published
!| procedures has a child module, `mod_test_<procedure>.F90`, that calls it through the generated
!| `f42_bit_masks`, so its bounds and the argument each refusal names are tested too. The twenty
!| Fortran-only procedures, which validate nothing, are tested through `f42_bit_masks_impl` in four
!| children named for the module's own sections: single flags, whole masks, queries and positions.
!| The whole suite lives in `test/mod_test_f42_bit_masks/`, with the fixtures the children share.
!| This module only gathers the children's cases; `run_tests` sees one suite and never knows the
!| children exist.
module mod_test_f42_bit_masks
    use test_suite, only: test_case
    use mod_test_bitmask_n_words, only: get_all_tests_bitmask_n_words
    use mod_test_bitmask_test, only: get_all_tests_bitmask_test
    use mod_test_bitmask_from_logical, only: get_all_tests_bitmask_from_logical
    use mod_test_bitmask_to_logical, only: get_all_tests_bitmask_to_logical
    use mod_test_bitmasks_from_logical_2D, only: get_all_tests_bitmasks_from_logical_2D
    use mod_test_bitmasks_to_logical_2D, only: get_all_tests_bitmasks_to_logical_2D
    use mod_test_bitmask_single_flags, only: get_all_tests_bitmask_single_flags
    use mod_test_bitmask_whole_masks, only: get_all_tests_bitmask_whole_masks
    use mod_test_bitmask_queries, only: get_all_tests_bitmask_queries
    use mod_test_bitmask_positions, only: get_all_tests_bitmask_positions
    implicit none
    private
    public :: get_all_tests_f42_bit_masks

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_f42_bit_masks() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_bitmask_n_words(), &
                     get_all_tests_bitmask_test(), &
                     get_all_tests_bitmask_from_logical(), &
                     get_all_tests_bitmask_to_logical(), &
                     get_all_tests_bitmasks_from_logical_2D(), &
                     get_all_tests_bitmasks_to_logical_2D(), &
                     get_all_tests_bitmask_single_flags(), &
                     get_all_tests_bitmask_whole_masks(), &
                     get_all_tests_bitmask_queries(), &
                     get_all_tests_bitmask_positions()]
    end function get_all_tests_f42_bit_masks
end module mod_test_f42_bit_masks

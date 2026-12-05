!> The `f42_sorted_index` suite: one suite for the module, as #194 asks, with a child module per
!| published procedure, `mod_test_<procedure>.F90`, and the fixtures they share. Each child tests
!| both tiers of its procedure where it has two. The whole suite lives in
!| `test/mod_test_f42_sorted_index/`. This module only gathers the children's cases; `run_tests`
!| sees one suite and never knows the children exist.
module mod_test_f42_sorted_index
    use test_suite, only: test_case
    use mod_test_build_sorted_index, only: get_all_tests_build_sorted_index
    use mod_test_sorted_index_range_query, only: get_all_tests_sorted_index_range_query
    use mod_test_sorted_index_value_at, only: get_all_tests_sorted_index_value_at
    implicit none
    private
    public :: get_all_tests_f42_sorted_index

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_f42_sorted_index() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_build_sorted_index(), &
                     get_all_tests_sorted_index_range_query(), &
                     get_all_tests_sorted_index_value_at()]
    end function get_all_tests_f42_sorted_index
end module mod_test_f42_sorted_index

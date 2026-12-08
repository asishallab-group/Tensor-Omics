!> The `f42_kd_tree` suite: one suite for the module, as #194 asks, with a child module per
!| published procedure, `mod_test_<procedure>.F90` -- the three range queries share one, as they
!| share one contract -- and the fixtures they share. Each child tests both tiers of its
!| procedures. The whole suite lives in `test/mod_test_f42_kd_tree/`. This module only gathers the
!| children's cases; `run_tests` sees one suite and never knows the children exist.
module mod_test_f42_kd_tree
    use test_suite, only: test_case
    use mod_test_build_kd_index, only: get_all_tests_build_kd_index
    use mod_test_kd_knn_query, only: get_all_tests_kd_knn_query
    use mod_test_kd_range_query, only: get_all_tests_kd_range_query
    implicit none
    private
    public :: get_all_tests_f42_kd_tree

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_f42_kd_tree() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_build_kd_index(), &
                     get_all_tests_kd_knn_query(), &
                     get_all_tests_kd_range_query()]
    end function get_all_tests_f42_kd_tree
end module mod_test_f42_kd_tree

!> The `f42_stats` suite: one suite for the module, as #194 asks, with a child module per
!| published procedure, `mod_test_<procedure>.F90`, and the fixtures they share. Each child tests
!| both tiers of its procedure; `calc_quantile_rank`, the Fortran-only helper of `calc_quantile`,
!| is tested in that child. The whole suite lives in `test/mod_test_f42_stats/`. This module only
!| gathers the children's cases; `run_tests` sees one suite and never knows the children exist.
module mod_test_f42_stats
    use test_suite, only: test_case
    use mod_test_loess_smooth_2d, only: get_all_tests_loess_smooth_2d
    use mod_test_compute_edf, only: get_all_tests_compute_edf
    use mod_test_calc_quantile, only: get_all_tests_calc_quantile
    use mod_test_compute_scaled_distance_tail_probability, only: get_all_tests_compute_scaled_distance_tail_probability
    implicit none
    private
    public :: get_all_tests_f42_stats

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_f42_stats() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_loess_smooth_2d(), &
                     get_all_tests_compute_edf(), &
                     get_all_tests_calc_quantile(), &
                     get_all_tests_compute_scaled_distance_tail_probability()]
    end function get_all_tests_f42_stats
end module mod_test_f42_stats

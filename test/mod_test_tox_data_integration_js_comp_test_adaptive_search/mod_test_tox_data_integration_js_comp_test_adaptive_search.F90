!> The `tox_data_integration_js_comp_test_adaptive_search` suite: a child module per published procedure,
!| `mod_test_<procedure>.F90`, plus the fixtures they share. This module only gathers the
!| children's cases; `run_tests` sees one suite.
module mod_test_tox_data_integration_js_comp_test_adaptive_search
    use test_suite, only: test_case
    use mod_test_run_js_comp_test_adaptive_parameter_search, only: get_all_tests_run_js_comp_test_adaptive_parameter_search
    use mod_test_calc_adaptive_js_comp_test_bounds, only: get_all_tests_calc_adaptive_js_comp_test_bounds
    implicit none
    private
    public :: get_all_tests_tox_data_integration_js_comp_test_adaptive_search

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_tox_data_integration_js_comp_test_adaptive_search() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_run_js_comp_test_adaptive_parameter_search(), &
                     get_all_tests_calc_adaptive_js_comp_test_bounds()]
    end function get_all_tests_tox_data_integration_js_comp_test_adaptive_search
end module mod_test_tox_data_integration_js_comp_test_adaptive_search

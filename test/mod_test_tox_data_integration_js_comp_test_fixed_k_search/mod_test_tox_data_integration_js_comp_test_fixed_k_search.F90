!> The `tox_data_integration_js_comp_test_fixed_k_search` suite: a child module per published procedure,
!| `mod_test_<procedure>.F90`, plus the fixtures they share. This module only gathers the
!| children's cases; `run_tests` sees one suite.
module mod_test_tox_data_integration_js_comp_test_fixed_k_search
    use test_suite, only: test_case
    use mod_test_calc_js_comp_test_candidate_bounds, only: get_all_tests_calc_js_comp_test_candidate_bounds
    use mod_test_run_js_comp_test_parameter_search, only: get_all_tests_run_js_comp_test_parameter_search
    implicit none
    private
    public :: get_all_tests_tox_data_integration_js_comp_test_fixed_k_search

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_tox_data_integration_js_comp_test_fixed_k_search() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_calc_js_comp_test_candidate_bounds(), &
                     get_all_tests_run_js_comp_test_parameter_search()]
    end function get_all_tests_tox_data_integration_js_comp_test_fixed_k_search
end module mod_test_tox_data_integration_js_comp_test_fixed_k_search

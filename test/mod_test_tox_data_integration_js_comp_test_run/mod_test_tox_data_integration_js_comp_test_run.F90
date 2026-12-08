!> The `tox_data_integration_js_comp_test_run` suite: a child module per published procedure,
!| `mod_test_<procedure>.F90`, plus the fixtures they share. This module only gathers the
!| children's cases; `run_tests` sees one suite.
module mod_test_tox_data_integration_js_comp_test_run
    use test_suite, only: test_case
    use mod_test_run_js_comp_test, only: get_all_tests_run_js_comp_test
    use mod_test_run_js_comp_test_adaptive, only: get_all_tests_run_js_comp_test_adaptive
    implicit none
    private
    public :: get_all_tests_tox_data_integration_js_comp_test_run

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_tox_data_integration_js_comp_test_run() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_run_js_comp_test(), &
                     get_all_tests_run_js_comp_test_adaptive()]
    end function get_all_tests_tox_data_integration_js_comp_test_run
end module mod_test_tox_data_integration_js_comp_test_run

!> The `tox_data_integration_js_comp_test_binning` suite: a child module per published procedure,
!| `mod_test_<procedure>.F90`, plus the fixtures they share. This module only gathers the
!| children's cases; `run_tests` sees one suite.
module mod_test_tox_data_integration_js_comp_test_binning
    use test_suite, only: test_case
    use mod_test_estimate_bin_count, only: get_all_tests_estimate_bin_count
    use mod_test_determine_bin_count_occupancy, only: get_all_tests_determine_bin_count_occupancy
    use mod_test_determine_bin_count_stone, only: get_all_tests_determine_bin_count_stone
    implicit none
    private
    public :: get_all_tests_tox_data_integration_js_comp_test_binning

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_tox_data_integration_js_comp_test_binning() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_estimate_bin_count(), &
                     get_all_tests_determine_bin_count_occupancy(), &
                     get_all_tests_determine_bin_count_stone()]
    end function get_all_tests_tox_data_integration_js_comp_test_binning
end module mod_test_tox_data_integration_js_comp_test_binning

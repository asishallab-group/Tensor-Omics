!> The `tox_data_flyer_json` suite: one suite for the module, with a child module per published
!| procedure, `mod_test_<procedure>.F90`. The whole suite lives in
!| `test/mod_test_tox_data_flyer_json/`. This module only gathers the children's cases;
!| `run_tests` sees one suite and never knows the children exist.
module mod_test_tox_data_flyer_json
    use test_suite, only: test_case
    use mod_test_save_flyer_json, only: get_all_tests_save_flyer_json
    implicit none
    private
    public :: get_all_tests_tox_data_flyer_json

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_tox_data_flyer_json() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = get_all_tests_save_flyer_json()
    end function get_all_tests_tox_data_flyer_json
end module mod_test_tox_data_flyer_json

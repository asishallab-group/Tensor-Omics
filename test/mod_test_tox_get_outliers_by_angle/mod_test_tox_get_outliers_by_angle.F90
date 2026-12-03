!> The `tox_get_outliers_by_angle` suite: one suite for the module, with a child module per
!| published procedure, `mod_test_<procedure>.F90`, and the fixtures they share. The expert tier of
!| a procedure is tested in its child. A case that holds the spherical and the RAP family
!| statistics side by side lives in the `compute_family_direction` child; a case that calls a
!| pipeline's steps one by one lives with the step whose value it is about. The whole suite lives
!| in `test/mod_test_tox_get_outliers_by_angle/`. This module only gathers the children's cases;
!| `run_tests` sees one suite and never knows the children exist. `wrap_angle`, which the module
!| builds on, is an f42 helper and is tested in the `f42_math` suite.
!|
!| Expected values are derived by hand in the comments, from inputs chosen so the angles are
!| exact: axis-aligned, orthogonal and antipodal vectors, and `cos = 1/2` for 60 degrees. A
!| tolerance appears only where a transcendental function (`acos`, `log`, `sqrt`, `atan2`, `sin`)
!| or the rounded constant `PI` stands between the input and the value, and is then a few units
!| in the last place of an O(1) result. Outputs are pre-filled with `UNWRITTEN` values so an
!| entry the procedure forgot to write cannot pass by accident.
module mod_test_tox_get_outliers_by_angle
    use test_suite, only: test_case
    use mod_test_compute_family_direction, only: get_all_tests_compute_family_direction
    use mod_test_compute_angular_deviations, only: get_all_tests_compute_angular_deviations
    use mod_test_compute_family_direction_rap, only: get_all_tests_compute_family_direction_rap
    use mod_test_compute_angular_deviations_rap, only: get_all_tests_compute_angular_deviations_rap
    use mod_test_compute_relative_angular_deviations, only: get_all_tests_compute_relative_angular_deviations
    use mod_test_compute_angle_outlier_threshold, only: get_all_tests_compute_angle_outlier_threshold
    use mod_test_flag_angle_outliers, only: get_all_tests_flag_angle_outliers
    use mod_test_detect_angle_outliers, only: get_all_tests_detect_angle_outliers
    use mod_test_detect_angle_outliers_rap, only: get_all_tests_detect_angle_outliers_rap
    implicit none
    private
    public :: get_all_tests_tox_get_outliers_by_angle

contains

    !> Every case of every child, in the order of the module's procedures.
    function get_all_tests_tox_get_outliers_by_angle() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        all_tests = [get_all_tests_compute_family_direction(), &
                     get_all_tests_compute_angular_deviations(), &
                     get_all_tests_compute_family_direction_rap(), &
                     get_all_tests_compute_angular_deviations_rap(), &
                     get_all_tests_compute_relative_angular_deviations(), &
                     get_all_tests_compute_angle_outlier_threshold(), &
                     get_all_tests_flag_angle_outliers(), &
                     get_all_tests_detect_angle_outliers(), &
                     get_all_tests_detect_angle_outliers_rap()]
    end function get_all_tests_tox_get_outliers_by_angle
end module mod_test_tox_get_outliers_by_angle

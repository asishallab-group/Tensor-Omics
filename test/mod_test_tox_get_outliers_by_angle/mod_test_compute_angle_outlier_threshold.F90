!> The `compute_angle_outlier_threshold` cases: the type-7 quantile of the values that exist, in
!| both tiers, fewer than two values, and every input check.
module mod_test_compute_angle_outlier_threshold
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use tox_get_outliers_by_angle, only: compute_angle_outlier_threshold, compute_angle_outlier_threshold_expert, &
                                         flag_angle_outliers
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, NAN_VALUE, INF_VALUE, UNWRITTEN, UNWRITTEN_INT, &
                                                          RELATIVE_SENTINEL
    implicit none
    private
    public :: get_all_tests_compute_angle_outlier_threshold

contains

    !> Every case of `compute_angle_outlier_threshold`.
    function get_all_tests_compute_angle_outlier_threshold() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(3))
        all_tests(1) = test_case("test_threshold_quantile", test_threshold_quantile)
        all_tests(2) = test_case("test_threshold_fewer_than_two_values", test_threshold_fewer_than_two_values)
        all_tests(3) = test_case("test_validation_compute_angle_outlier_threshold", &
                                 test_validation_compute_angle_outlier_threshold)
    end function get_all_tests_compute_angle_outlier_threshold

    !> The type-7 quantile of the values that exist, in both tiers.
    subroutine test_threshold_quantile()
        integer(int32), parameter :: n_genes = 5
        integer(int32), parameter :: expected_perm(n_genes) = [1, 4, 5, 2, 0]
        real(real64) :: values(n_genes), threshold
        integer(int32) :: perm(n_genes), ierr

        ! valid values sorted: 0.5, 1, 2, 4 (n = 4); the sentinel does not count.
        ! Type 7: rank h = level*(n - 1) + 1, value = x(floor h) + frac(h)*(x(floor h + 1) - x(floor h))
        values = [0.5_real64, 4.0_real64, RELATIVE_SENTINEL, 1.0_real64, 2.0_real64]

        ! level 0.5: h = 2.5, so 1 + 0.5*(2 - 1) = 1.5
        threshold = UNWRITTEN
        call compute_angle_outlier_threshold(n_genes, values, threshold, quantile_level=0.5_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "threshold 0.5: ierr")
        call assert_equal_real(threshold, 1.5_real64, 0.0_real64, "threshold 0.5: 1.5")
        ! level 0: h = 1, the smallest value; level 1: h = 4, the largest
        call compute_angle_outlier_threshold(n_genes, values, threshold, quantile_level=0.0_real64, ierr=ierr)
        call assert_equal_real(threshold, 0.5_real64, 0.0_real64, "threshold 0: smallest value")
        call compute_angle_outlier_threshold(n_genes, values, threshold, quantile_level=1.0_real64, ierr=ierr)
        call assert_equal_real(threshold, 4.0_real64, 0.0_real64, "threshold 1: largest value")
        ! the default 0.95: h = 3.85, so 2 + 0.85*(4 - 2) = 3.7 (0.95 is not exact in binary)
        call compute_angle_outlier_threshold(n_genes, values, threshold, ierr=ierr)
        call assert_err(ierr, ERR_OK, "threshold default: ierr")
        call assert_equal_real(threshold, 3.7_real64, TOL_ULP*4, "threshold default 0.95: 3.7")

        ! the expert tier takes the work array and leaves the sorted valid indices in front
        threshold = UNWRITTEN
        perm = UNWRITTEN_INT
        call compute_angle_outlier_threshold_expert(n_genes, values, perm, threshold, quantile_level=0.5_real64, &
                                                    ierr=ierr)
        call assert_err(ierr, ERR_OK, "threshold expert: ierr")
        call assert_equal_real(threshold, 1.5_real64, 0.0_real64, "threshold expert: 1.5")
        call assert_equal_array_int(perm, expected_perm, n_genes, "threshold expert: sorted valid indices, then 0")
    end subroutine test_threshold_quantile

    !> Fewer than two values leave nothing to rank: the threshold is huge and nothing is flagged.
    subroutine test_threshold_fewer_than_two_values()
        real(real64) :: one_valid(3), none_valid(2), single(1), threshold
        logical(c_bool) :: is_outlier(3)
        integer(int32) :: ierr

        one_valid = [RELATIVE_SENTINEL, 3.0_real64, RELATIVE_SENTINEL]
        none_valid = RELATIVE_SENTINEL
        single = 0.7_real64

        threshold = UNWRITTEN
        call compute_angle_outlier_threshold(3, one_valid, threshold, ierr=ierr)
        call assert_err(ierr, ERR_OK, "one valid value: ierr")
        call assert_equal_real(threshold, huge(1.0_real64), 0.0_real64, "one valid value: huge")
        is_outlier = .true.
        call flag_angle_outliers(3, one_valid, threshold, is_outlier, ierr=ierr)
        call assert_false(any(is_outlier), "one valid value: nothing flagged")

        threshold = UNWRITTEN
        call compute_angle_outlier_threshold(2, none_valid, threshold, quantile_level=0.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "no valid value: ierr")
        call assert_equal_real(threshold, huge(1.0_real64), 0.0_real64, "no valid value: huge")

        threshold = UNWRITTEN
        call compute_angle_outlier_threshold(1, single, threshold, ierr=ierr)
        call assert_err(ierr, ERR_OK, "single gene: ierr")
        call assert_equal_real(threshold, huge(1.0_real64), 0.0_real64, "single gene: huge")
    end subroutine test_threshold_fewer_than_two_values

    subroutine test_validation_compute_angle_outlier_threshold()
        real(real64), parameter :: value_negative(3) = [0.0_real64, -0.5_real64, 1.0_real64]
        real(real64), parameter :: value_nan(3) = [0.0_real64, NAN_VALUE, 1.0_real64]
        real(real64), parameter :: value_inf(3) = [0.0_real64, INF_VALUE, 1.0_real64]
        real(real64), parameter :: value_negative_expert(3) = [0.0_real64, -2.0_real64, 1.0_real64]
        real(real64) :: values(3), threshold
        integer(int32) :: perm(3), ierr

        values = [0.0_real64, 2.0_real64, RELATIVE_SENTINEL]

        call compute_angle_outlier_threshold(3, values, threshold, quantile_level=1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "threshold: valid input, level 1 included")
        call compute_angle_outlier_threshold(0, values, threshold, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "threshold: n_genes 0", 1)
        call compute_angle_outlier_threshold(3, value_negative, threshold, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "threshold: negative value other than the sentinel", 2)
        call compute_angle_outlier_threshold(3, value_nan, threshold, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "threshold: NaN value", 2)
        call compute_angle_outlier_threshold(3, value_inf, threshold, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "threshold: infinite value", 2)
        call compute_angle_outlier_threshold(3, values, threshold, quantile_level=-0.1_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "threshold: level below 0", 4)
        ! a percentage is not a level: 95 is rejected, not silently clamped
        call compute_angle_outlier_threshold(3, values, threshold, quantile_level=95.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "threshold: level 95 above 1", 4)
        call compute_angle_outlier_threshold(3, values, threshold, quantile_level=NAN_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "threshold: NaN level", 4)

        ! the expert tier numbers the work array too, so the level is argument 5
        call compute_angle_outlier_threshold_expert(3, values, perm, threshold, quantile_level=0.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "threshold expert: valid input, level 0 included")
        call compute_angle_outlier_threshold_expert(0, values, perm, threshold, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "threshold expert: n_genes 0", 1)
        call compute_angle_outlier_threshold_expert(3, value_negative_expert, perm, threshold, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "threshold expert: negative value", 2)
        call compute_angle_outlier_threshold_expert(3, values, perm, threshold, quantile_level=1.5_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "threshold expert: level above 1", 5)
    end subroutine test_validation_compute_angle_outlier_threshold
end module mod_test_compute_angle_outlier_threshold

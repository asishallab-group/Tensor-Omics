!> The `compute_angular_deviations_rap` cases: the distance around the circle from each signed
!| angle to its family's mean, wrapped into [0, pi], the sentinels, and every input check.
module mod_test_compute_angular_deviations_rap
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_math_impl, only: PI
    use tox_get_outliers_by_angle, only: compute_angular_deviations_rap
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, NAN_VALUE, INF_VALUE, UNWRITTEN, &
                                                          ANGULAR_DEVIATIONS_SENTINEL, FAMILY_MEAN_ANGLE_SENTINEL
    implicit none
    private
    public :: get_all_tests_compute_angular_deviations_rap

contains

    !> Every case of `compute_angular_deviations_rap`.
    function get_all_tests_compute_angular_deviations_rap() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(2))
        all_tests(1) = test_case("test_angular_deviations_rap_wrapping", test_angular_deviations_rap_wrapping)
        all_tests(2) = test_case("test_validation_compute_angular_deviations_rap", &
                                 test_validation_compute_angular_deviations_rap)
    end function get_all_tests_compute_angular_deviations_rap

    !> The deviation is the distance around the circle, in [0, pi].
    subroutine test_angular_deviations_rap_wrapping()
        integer(int32), parameter :: n_genes = 7, n_families = 4
        real(real64) :: signed_angles(n_genes), family_mean_angles(n_families), angular_deviations(n_genes)
        integer(int32) :: gene_to_fam(n_genes), ierr

        ! family 1 mean pi/2, family 2 mean pi, family 3 mean -pi/2, family 4 has none
        family_mean_angles = [PI/2, PI, -PI/2, FAMILY_MEAN_ANGLE_SENTINEL]
        ! gene 1: -pi/2 against pi/2 is half a turn: |wrap(-pi)| = pi exactly
        ! gene 2: pi/2 against pi/2: 0 exactly
        ! gene 3: -pi + 0.5 against pi: -2 pi + 0.5 wraps to 0.5 -- not 2 pi - 0.5
        ! gene 4: pi against -pi/2: 3 pi/2 wraps to -pi/2, so pi/2
        ! gene 5: pi - 0.25 against pi: 0.25
        ! gene 6: family without a mean: sentinel;  gene 7: no family: sentinel
        signed_angles = [-PI/2, PI/2, -PI + 0.5_real64, PI, PI - 0.25_real64, 1.0_real64, 1.0_real64]
        gene_to_fam = [1, 1, 2, 3, 2, 4, 0]
        angular_deviations = UNWRITTEN

        call compute_angular_deviations_rap(n_genes, n_families, signed_angles, family_mean_angles, gene_to_fam, &
                                            angular_deviations, ierr=ierr)

        call assert_err(ierr, ERR_OK, "rap deviations: ierr")
        call assert_equal_real(angular_deviations(1), PI, 0.0_real64, "rap deviations: half a turn is pi")
        call assert_equal_real(angular_deviations(2), 0.0_real64, 0.0_real64, "rap deviations: same angle is 0")
        call assert_equal_real(angular_deviations(3), 0.5_real64, TOL_ULP, "rap deviations: wraps across -pi")
        call assert_equal_real(angular_deviations(4), PI/2, TOL_ULP, "rap deviations: 3pi/2 wraps to pi/2")
        call assert_equal_real(angular_deviations(5), 0.25_real64, TOL_ULP, "rap deviations: near pi")
        call assert_equal_real(angular_deviations(6), ANGULAR_DEVIATIONS_SENTINEL, 0.0_real64, &
                               "rap deviations: family without mean")
        call assert_equal_real(angular_deviations(7), ANGULAR_DEVIATIONS_SENTINEL, 0.0_real64, "rap deviations: no family")
    end subroutine test_angular_deviations_rap_wrapping

    subroutine test_validation_compute_angular_deviations_rap()
        real(real64), parameter :: angle_minus_pi(2) = [-PI, 0.0_real64], angle_nan(2) = [NAN_VALUE, 0.0_real64]
        real(real64), parameter :: mean_minus_pi(2) = [-PI, 0.0_real64], mean_above_pi(2) = [3.5_real64, 0.0_real64]
        real(real64), parameter :: mean_inf(2) = [-1.0_real64, INF_VALUE]
        integer(int32), parameter :: fam_above_n_families(2) = [3, 1], fam_below_1(2) = [1, -1]
        real(real64) :: signed_angles(2), means(2), deviations(2)
        integer(int32) :: gene_to_fam(2), ierr

        signed_angles = [0.5_real64, PI]
        means = [PI, FAMILY_MEAN_ANGLE_SENTINEL]
        gene_to_fam = [1, 2]

        call compute_angular_deviations_rap(2, 2, signed_angles, means, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_OK, "rap deviations: valid input, the mean sentinel included")
        call compute_angular_deviations_rap(0, 2, signed_angles, means, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "rap deviations: n_genes 0", 1)
        call compute_angular_deviations_rap(2, 0, signed_angles, means, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "rap deviations: n_families 0", 2)
        call compute_angular_deviations_rap(2, 2, angle_minus_pi, means, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap deviations: angle -pi", 3)
        call compute_angular_deviations_rap(2, 2, angle_nan, means, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "rap deviations: NaN angle", 3)
        call compute_angular_deviations_rap(2, 2, signed_angles, mean_minus_pi, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap deviations: mean -pi", 4)
        call compute_angular_deviations_rap(2, 2, signed_angles, mean_above_pi, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap deviations: mean above pi", 4)
        call compute_angular_deviations_rap(2, 2, signed_angles, mean_inf, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "rap deviations: infinite mean", 4)
        call compute_angular_deviations_rap(2, 2, signed_angles, means, fam_above_n_families, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap deviations: gene_to_fam above n_families", 5)
        call compute_angular_deviations_rap(2, 2, signed_angles, means, fam_below_1, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap deviations: gene_to_fam below 1", 5)
    end subroutine test_validation_compute_angular_deviations_rap
end module mod_test_compute_angular_deviations_rap

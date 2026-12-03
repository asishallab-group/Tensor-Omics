!> The `compute_family_direction_rap` cases: circular means and dispersions of signed angles,
!| a family straddling +-pi, too few members, identical angles, sums that cancel exactly, pi
!| mixed with -pi + ulp, and every input check.
module mod_test_compute_family_direction_rap
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_math_impl, only: PI, wrap_angle
    use tox_get_outliers_by_angle, only: compute_family_direction_rap
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, TOL_CHAIN, NAN_VALUE, INF_VALUE, UNWRITTEN, &
                                                          UNWRITTEN_INT, ANGULAR_DISPERSION_SENTINEL, &
                                                          FAMILY_MEAN_ANGLE_SENTINEL, MAX_DISPERSION_LIMIT, &
                                                          assert_all_finite
    implicit none
    private
    public :: get_all_tests_compute_family_direction_rap

contains

    !> Every case of `compute_family_direction_rap`.
    function get_all_tests_compute_family_direction_rap() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(5))
        all_tests(1) = test_case("test_family_direction_rap_exact", test_family_direction_rap_exact)
        all_tests(2) = test_case("test_family_direction_rap_too_few_and_clamp", &
                                 test_family_direction_rap_too_few_and_clamp)
        all_tests(3) = test_case("test_validation_compute_family_direction_rap", &
                                 test_validation_compute_family_direction_rap)
        all_tests(4) = test_case("test_rap_exact_cancellation", test_rap_exact_cancellation)
        all_tests(5) = test_case("test_rap_pi_mixed_with_minus_pi", test_rap_pi_mixed_with_minus_pi)
    end function get_all_tests_compute_family_direction_rap

    !> Circular means and dispersions, including a family straddling +-pi.
    subroutine test_family_direction_rap_exact()
        integer(int32), parameter :: n_genes = 11, n_families = 3
        integer(int32), parameter :: expected_counts(n_families) = [4, 3, 3]
        integer(int32), parameter :: expected_status(n_families) = [ERR_OK, ERR_OK, STAT_NO_STABLE_DIRECTION]
        real(real64) :: signed_angles(n_genes), family_mean_angles(n_families), angular_dispersions(n_families)
        integer(int32) :: gene_to_fam(n_genes), member_counts(n_families), status(n_families), ierr
        real(real64) :: mean_resultant_length

        ! family 1: 0, pi/2, 0, pi/2 -- unit vectors e1, e2, e1, e2 (cos(pi/2) is 6e-17, not 0):
        !   sum (2,2), R = sqrt(2)/2, sigma = sqrt(ln 2), mean angle pi/4
        ! family 2: pi, -pi + 0.2, pi - 0.2 -- straddling the cut at +-pi. The sines cancel, the
        !   cosines sum to -(1 + 2 cos 0.2): R = (1 + 2 cos 0.2)/3, sigma = sqrt(-2 ln R) = 0.1633,
        !   mean angle pi (or, the same direction, just above -pi)
        ! family 3: 0, pi/2, pi -- the sum is (0, 1) up to the rounding of PI: R = 1/3,
        !   sigma = sqrt(2 ln 3) > max: no stable direction, so no mean angle
        ! gene 11 belongs to no family; its angle must not count
        signed_angles = [0.0_real64, PI/2, 0.0_real64, PI/2, PI, -PI + 0.2_real64, PI - 0.2_real64, &
                         0.0_real64, PI/2, PI, -PI/2]
        gene_to_fam = [1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 0]
        family_mean_angles = UNWRITTEN
        angular_dispersions = UNWRITTEN
        member_counts = UNWRITTEN_INT
        status = UNWRITTEN_INT

        call compute_family_direction_rap(n_genes, n_families, signed_angles, gene_to_fam, family_mean_angles, &
                                          angular_dispersions, member_counts, status, ierr=ierr)

        call assert_err(ierr, ERR_OK, "rap family exact: ierr")
        call assert_equal_array_int(member_counts, expected_counts, n_families, "rap family exact: member counts")
        call assert_equal_array_int(status, expected_status, n_families, "rap family exact: status")
        call assert_equal_real(family_mean_angles(1), PI/4, TOL_ULP, "rap family exact: family 1 mean pi/4")
        call assert_equal_real(angular_dispersions(1), sqrt(log(2.0_real64)), TOL_ULP, &
                               "rap family exact: family 1 dispersion sqrt(ln 2)")
        call assert_true(family_mean_angles(2) > -PI .and. family_mean_angles(2) <= PI, &
                         "rap family exact: family 2 mean inside (-pi, pi]")
        call assert_equal_real(abs(wrap_angle(family_mean_angles(2) - PI)), 0.0_real64, TOL_CHAIN, &
                               "rap family exact: family 2 mean is the direction pi")
        mean_resultant_length = (1.0_real64 + 2.0_real64*cos(0.2_real64))/3.0_real64
        call assert_equal_real(angular_dispersions(2), sqrt(-2.0_real64*log(mean_resultant_length)), TOL_CHAIN, &
                               "rap family exact: family 2 dispersion across the cut")
        call assert_equal_real(family_mean_angles(3), FAMILY_MEAN_ANGLE_SENTINEL, 0.0_real64, &
                               "rap family exact: family 3 without a stable direction has the mean sentinel")
        call assert_equal_real(angular_dispersions(3), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                               "rap family exact: family 3 dispersion above max is the sentinel")
        call assert_all_finite(family_mean_angles, n_families, "rap family exact: means")
        call assert_all_finite(angular_dispersions, n_families, "rap family exact: dispersions")
    end subroutine test_family_direction_rap_exact

    !> One and two members are too few, the mean is the sentinel rather than the raw sum of sines;
    !| identical angles deviate by rounding noise only: no angular variation, never NaN.
    subroutine test_family_direction_rap_too_few_and_clamp()
        integer(int32), parameter :: n_genes = 9, n_families = 4
        integer(int32), parameter :: expected_counts(n_families) = [1, 2, 3, 0]
        real(real64) :: signed_angles(n_genes), family_mean_angles(n_families), angular_dispersions(n_families)
        integer(int32) :: gene_to_fam(n_genes), member_counts(n_families), status(n_families), ierr, i_family

        ! family 1: one member; family 2: two; family 3: 0.3 three times (every deviation from the
        ! mean is rounding noise, so no angular variation even with a minimum of 0); family 4 empty
        signed_angles = [1.0_real64, 1.0_real64, 2.0_real64, 0.3_real64, 0.3_real64, 0.3_real64, &
                         0.5_real64, 0.5_real64, 0.5_real64]
        gene_to_fam = [1, 2, 2, 3, 3, 3, 0, 0, 0]
        family_mean_angles = UNWRITTEN
        angular_dispersions = UNWRITTEN
        member_counts = UNWRITTEN_INT
        status = UNWRITTEN_INT

        call compute_family_direction_rap(n_genes, n_families, signed_angles, gene_to_fam, family_mean_angles, &
                                          angular_dispersions, member_counts, status, min_angular_dispersion=0.0_real64, &
                                          ierr=ierr)

        call assert_err(ierr, ERR_OK, "rap too few: ierr")
        call assert_equal_array_int(member_counts, expected_counts, n_families, "rap too few: member counts")
        call assert_equal_int(status(1), STAT_TOO_FEW_MEMBERS, "rap too few: one member")
        call assert_equal_int(status(2), STAT_TOO_FEW_MEMBERS, "rap too few: two members")
        call assert_equal_int(status(4), STAT_TOO_FEW_MEMBERS, "rap too few: no member")
        do i_family = 1, n_families
            if (i_family == 3) cycle
            call assert_equal_real(family_mean_angles(i_family), FAMILY_MEAN_ANGLE_SENTINEL, 0.0_real64, &
                                   "rap too few: mean angle sentinel, never the raw sum, for family "//i_family)
            call assert_equal_real(angular_dispersions(i_family), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                                   "rap too few: dispersion sentinel for family "//i_family)
        end do
        call assert_all_finite(angular_dispersions, n_families, "rap identical angles")
        call assert_equal_real(family_mean_angles(3), 0.3_real64, TOL_ULP, "rap identical angles: mean kept")
        call assert_equal_int(status(3), STAT_NO_ANGULAR_VARIATION, &
                              "rap identical angles: no angular variation, even with min 0")
        call assert_equal_real(angular_dispersions(3), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                               "rap identical angles: sentinel dispersion")
    end subroutine test_family_direction_rap_too_few_and_clamp

    subroutine test_validation_compute_family_direction_rap()
        real(real64), parameter :: angle_minus_pi(3) = [0.0_real64, -PI, 0.0_real64]
        real(real64), parameter :: angle_above_pi(3) = [0.0_real64, nearest(PI, 1.0_real64), 0.0_real64]
        real(real64), parameter :: angle_out_of_range_without_family(3) = [0.0_real64, 0.0_real64, -1.0_real64 - PI]
        real(real64), parameter :: angle_nan(3) = [0.0_real64, NAN_VALUE, 0.0_real64]
        real(real64), parameter :: angle_inf(3) = [0.0_real64, INF_VALUE, 0.0_real64]
        integer(int32), parameter :: fam_above_n_families(3) = [1, 2, 0], fam_below_1(3) = [1, -1, 0]
        real(real64) :: signed_angles(3), means(1), dispersions(1)
        integer(int32) :: gene_to_fam(3), counts(1), status(1), ierr

        ! pi itself is accepted, -pi is not: the range is (-pi, pi]
        signed_angles = [PI, 0.0_real64, nearest(-PI, 1.0_real64)]
        gene_to_fam = [1, 1, 0]

        call compute_family_direction_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "rap family: valid input, pi and just above -pi included")
        call compute_family_direction_rap(0, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "rap family: n_genes 0", 1)
        call compute_family_direction_rap(3, 0, signed_angles, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "rap family: n_families 0", 2)
        call compute_family_direction_rap(3, -2, signed_angles, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: n_families negative", 2)
        call compute_family_direction_rap(3, 1, angle_minus_pi, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: -pi is outside (-pi, pi]", 3)
        call compute_family_direction_rap(3, 1, angle_above_pi, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: above pi", 3)
        ! a gene without a family still needs an angle in range: there is no angle sentinel
        call compute_family_direction_rap(3, 1, angle_out_of_range_without_family, gene_to_fam, means, dispersions, counts, &
                                          status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: out of range even without a family", 3)
        call compute_family_direction_rap(3, 1, angle_nan, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "rap family: NaN angle", 3)
        call compute_family_direction_rap(3, 1, angle_inf, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "rap family: infinite angle", 3)
        call compute_family_direction_rap(3, 1, signed_angles, fam_above_n_families, means, dispersions, counts, status, &
                                          ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: gene_to_fam above n_families", 4)
        call compute_family_direction_rap(3, 1, signed_angles, fam_below_1, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: gene_to_fam below 1", 4)
        call compute_family_direction_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          min_angular_dispersion=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: negative min", 9)
        call compute_family_direction_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          max_angular_dispersion=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: negative max", 10)
        call compute_family_direction_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          max_angular_dispersion=NAN_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "rap family: NaN max", 10)
        call compute_family_direction_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          max_angular_dispersion=MAX_DISPERSION_LIMIT, ierr=ierr)
        call assert_err(ierr, ERR_OK, "rap family: max at the limit 5")
        call compute_family_direction_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          max_angular_dispersion=nearest(MAX_DISPERSION_LIMIT, 1.0_real64), ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "rap family: max above the limit 5", 10)
    end subroutine test_validation_compute_family_direction_rap

    !> Sines and cosines that cancel to exactly zero: no mean angle, not atan2(0, 0) = 0.
    !|
    !| The angles x, -x, y, -y with y = pi - x have sines summing to exactly 0 (the library sine is
    !| odd) and cosines summing to 2 cos x + 2 cos y, which is exactly 0 wherever the library gives
    !| cos y = -cos x to the bit. Such an x is searched for, since which ones qualify depends on
    !| the library; that at least one qualifies is asserted too.
    subroutine test_rap_exact_cancellation()
        real(real64) :: signed_angles(4), family_mean_angles(1), angular_dispersions(1), x, y
        integer(int32) :: gene_to_fam(4), member_counts(1), status(1), ierr, i_candidate
        logical :: found

        found = .false.
        do i_candidate = 1, 150
            x = 0.01_real64*real(i_candidate, real64)
            y = PI - x
            ! summed in the order the implementation sums them; `.not. abs(v) > 0` is `v == 0`
            if (.not. (abs(sin(-x) + sin(x)) > 0.0_real64 .or. abs(sin(-y) + sin(y)) > 0.0_real64 &
                       .or. abs((cos(x) + cos(-x)) + cos(y) + cos(-y)) > 0.0_real64)) then
                found = .true.
                exit
            end if
        end do
        call assert_true(found, "rap exact cancellation: an angle whose cosines cancel exactly exists")
        if (.not. found) return

        signed_angles(1) = x
        signed_angles(2) = -x
        signed_angles(3) = y
        signed_angles(4) = -y
        gene_to_fam = 1
        family_mean_angles = UNWRITTEN
        angular_dispersions = UNWRITTEN
        call compute_family_direction_rap(4, 1, signed_angles, gene_to_fam, family_mean_angles, angular_dispersions, &
                                          member_counts, status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "rap exact cancellation: ierr")
        call assert_equal_int(status(1), STAT_NO_STABLE_DIRECTION, "rap exact cancellation: no stable direction")
        call assert_equal_real(family_mean_angles(1), FAMILY_MEAN_ANGLE_SENTINEL, 0.0_real64, &
                               "rap exact cancellation: no mean angle")
        call assert_equal_real(angular_dispersions(1), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                               "rap exact cancellation: no dispersion")
    end subroutine test_rap_exact_cancellation

    !> pi and -pi + ulp are 4.4e-16 rad apart around the circle: no angular variation, and the
    !| mean is the direction pi -- atan2 of these sums returns exactly -pi, which must be wrapped.
    subroutine test_rap_pi_mixed_with_minus_pi()
        real(real64) :: signed_angles(4), means(1), dispersions(1)
        integer(int32) :: gene_to_fam(4), counts(1), status(1), ierr

        signed_angles = [PI, nearest(-PI, 1.0_real64), PI, nearest(-PI, 1.0_real64)]
        gene_to_fam = 1
        call compute_family_direction_rap(4, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "pi and -pi + ulp: ierr")
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "pi and -pi + ulp: no angular variation")
        call assert_true(means(1) > -PI .and. means(1) <= PI, "pi and -pi + ulp: mean inside (-pi, pi]")
        call assert_equal_real(abs(wrap_angle(means(1) - PI)), 0.0_real64, TOL_ULP, "pi and -pi + ulp: mean is pi")
    end subroutine test_rap_pi_mixed_with_minus_pi
end module mod_test_compute_family_direction_rap

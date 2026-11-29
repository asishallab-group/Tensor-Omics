!> The `compute_relative_angular_deviations` cases: exact quotients of deviation by dispersion,
!| every case that gives the sentinel, a single deviating member among identical ones (the
!| spherical steps called one by one), and every input check.
module mod_test_compute_relative_angular_deviations
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use f42_math_impl, only: PI
    use tox_get_outliers_by_angle, only: compute_family_direction, compute_angular_deviations, &
                                         compute_relative_angular_deviations, compute_angle_outlier_threshold, &
                                         flag_angle_outliers
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, NAN_VALUE, INF_VALUE, UNWRITTEN, &
                                                          ANGULAR_DEVIATIONS_SENTINEL, ANGULAR_DISPERSION_SENTINEL, &
                                                          RELATIVE_SENTINEL
    implicit none
    private
    public :: get_all_tests_compute_relative_angular_deviations

contains

    !> Every case of `compute_relative_angular_deviations`.
    function get_all_tests_compute_relative_angular_deviations() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(3))
        all_tests(1) = test_case("test_relative_angular_deviations_exact", test_relative_angular_deviations_exact)
        all_tests(2) = test_case("test_validation_compute_relative_angular_deviations", &
                                 test_validation_compute_relative_angular_deviations)
        all_tests(3) = test_case("test_single_deviating_member", test_single_deviating_member)
    end function get_all_tests_compute_relative_angular_deviations

    !> Quotients of exactly representable values, and every case that gives the sentinel.
    subroutine test_relative_angular_deviations_exact()
        integer(int32), parameter :: n_genes = 10, n_families = 6
        real(real64), parameter :: expected_first_nine(9) = [2.0_real64, 1.0_real64, 0.0_real64, RELATIVE_SENTINEL, &
                                                             3.0_real64, RELATIVE_SENTINEL, RELATIVE_SENTINEL, &
                                                             RELATIVE_SENTINEL, RELATIVE_SENTINEL]
        real(real64) :: angular_deviations(n_genes), angular_dispersions(n_families), relative(n_genes)
        integer(int32) :: gene_to_fam(n_genes), ierr
        real(real64) :: smallest_normal, subnormal

        ! a subnormal dispersion, computed at run time; a flush-to-zero build makes it zero,
        ! which gives the same sentinel
        smallest_normal = tiny(1.0_real64)
        subnormal = smallest_normal/4.0_real64

        ! dispersions: 0.5, 0.25, sentinel, 0, subnormal, smallest normal
        angular_dispersions(1:4) = [0.5_real64, 0.25_real64, ANGULAR_DISPERSION_SENTINEL, 0.0_real64]
        angular_dispersions(5) = subnormal
        angular_dispersions(6) = smallest_normal
        ! gene 1: 1/0.5 = 2          gene 2: 0.5/0.5 = 1        gene 3: 0/0.5 = 0
        ! gene 4: deviation sentinel gene 5: 0.75/0.25 = 3      gene 6: dispersion sentinel
        ! gene 7: no family          gene 8: dispersion 0       gene 9: subnormal dispersion
        ! gene 10: pi / tiny, finite (pi/tiny = 1.4e308 < huge)
        angular_deviations = [1.0_real64, 0.5_real64, 0.0_real64, ANGULAR_DEVIATIONS_SENTINEL, 0.75_real64, &
                              1.0_real64, 1.0_real64, 1.0_real64, PI, PI]
        gene_to_fam = [1, 1, 1, 1, 2, 3, 0, 4, 5, 6]
        relative = UNWRITTEN

        call compute_relative_angular_deviations(n_genes, n_families, angular_deviations, angular_dispersions, &
                                                 gene_to_fam, relative, ierr=ierr)

        call assert_err(ierr, ERR_OK, "relative: ierr")
        call assert_equal_array_real(relative(1:9), expected_first_nine, 9, 0.0_real64, &
                                     "relative: exact quotients and sentinels")
        call assert_true(ieee_is_finite(relative(10)), "relative: pi over the smallest normal dispersion is finite")
        call assert_equal_real(relative(10)/(PI/smallest_normal), 1.0_real64, TOL_ULP, "relative: pi / tiny")
    end subroutine test_relative_angular_deviations_exact

    subroutine test_validation_compute_relative_angular_deviations()
        real(real64), parameter :: deviation_negative(3) = [0.0_real64, -0.5_real64, 0.0_real64]
        real(real64), parameter :: deviation_above_pi(3) = [0.0_real64, 3.2_real64, 0.0_real64]
        real(real64), parameter :: deviation_nan(3) = [0.0_real64, NAN_VALUE, 0.0_real64]
        real(real64), parameter :: dispersion_negative(2) = [-0.5_real64, 1.0_real64]
        real(real64), parameter :: dispersion_inf(2) = [1.0_real64, INF_VALUE]
        integer(int32), parameter :: fam_above_n_families(3) = [1, 3, 0], fam_below_1(3) = [1, -1, 0]
        real(real64) :: deviations(3), dispersions(2), relative(3)
        integer(int32) :: gene_to_fam(3), ierr

        deviations = [0.0_real64, PI, ANGULAR_DEVIATIONS_SENTINEL]
        dispersions = [0.0_real64, ANGULAR_DISPERSION_SENTINEL]
        gene_to_fam = [1, 2, 0]

        call compute_relative_angular_deviations(3, 2, deviations, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_OK, "relative: valid input, bounds and sentinels included")
        call compute_relative_angular_deviations(0, 2, deviations, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "relative: n_genes 0", 1)
        call compute_relative_angular_deviations(3, 0, deviations, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "relative: n_families 0", 2)
        call compute_relative_angular_deviations(3, 2, deviation_negative, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "relative: negative deviation other than the sentinel", 3)
        call compute_relative_angular_deviations(3, 2, deviation_above_pi, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "relative: deviation above pi", 3)
        call compute_relative_angular_deviations(3, 2, deviation_nan, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "relative: NaN deviation", 3)
        call compute_relative_angular_deviations(3, 2, deviations, dispersion_negative, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "relative: negative dispersion other than the sentinel", 4)
        call compute_relative_angular_deviations(3, 2, deviations, dispersion_inf, gene_to_fam, relative, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "relative: infinite dispersion", 4)
        call compute_relative_angular_deviations(3, 2, deviations, dispersions, fam_above_n_families, relative, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "relative: gene_to_fam above n_families", 5)
        call compute_relative_angular_deviations(3, 2, deviations, dispersions, fam_below_1, relative, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "relative: gene_to_fam below 1", 5)
    end subroutine test_validation_compute_relative_angular_deviations

    !> m - 1 identical members and one at angle a: the direction turns by phi = atan2(sin a,
    !| m - 1 + cos a) towards it, R = ((m - 1) cos phi + cos(a - phi))/m, and the deviating
    !| member's relative angular deviation (a - phi)/sigma is about sqrt(m).
    subroutine test_single_deviating_member()
        integer(int32), parameter :: m = 100
        real(real64), parameter :: a = 0.3_real64
        real(real64) :: vectors(2, m), directions(2, 1), dispersions(1), deviations(m), relative(m)
        real(real64) :: phi, sigma, expected_relative, threshold
        integer(int32) :: gene_to_fam(m), counts(1), status(1), ierr
        logical(c_bool) :: is_outlier(m)

        vectors(1, :) = 1.0_real64
        vectors(2, :) = 0.0_real64
        vectors(:, m) = [cos(a), sin(a)]
        gene_to_fam = 1
        phi = atan2(sin(a), real(m - 1, real64) + cos(a))
        sigma = sqrt(-2.0_real64*log((real(m - 1, real64)*cos(phi) + cos(a - phi))/real(m, real64)))
        expected_relative = (a - phi)/sigma

        call compute_family_direction(2, m, 1, vectors, gene_to_fam, directions, dispersions, counts, status, ierr=ierr)
        call assert_equal_int(status(1), ERR_OK, "single deviating member: family accepted")
        call assert_equal_real(dispersions(1)/sigma, 1.0_real64, 1.0e-9_real64, "single deviating member: sigma")
        call compute_angular_deviations(2, m, 1, vectors, directions, gene_to_fam, deviations, ierr=ierr)
        call compute_relative_angular_deviations(m, 1, deviations, dispersions, gene_to_fam, relative, ierr=ierr)
        call assert_equal_real(relative(m)/expected_relative, 1.0_real64, 1.0e-9_real64, &
                               "single deviating member: relative deviation (a - phi)/sigma")
        call assert_in_range_real(relative(m)/sqrt(real(m, real64)), 0.99_real64, 1.01_real64, &
                                  "single deviating member: about sqrt(m)")
        call compute_angle_outlier_threshold(m, relative, threshold, ierr=ierr)
        call flag_angle_outliers(m, relative, threshold, is_outlier, ierr=ierr)
        ! the 99 identical members tie at the threshold and are not flagged; only the deviating one is
        call assert_true(is_outlier(m), "single deviating member: flagged")
        call assert_equal_int(count(is_outlier), 1, "single deviating member: the only one flagged")
    end subroutine test_single_deviating_member
end module mod_test_compute_relative_angular_deviations

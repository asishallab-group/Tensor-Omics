!> The `compute_family_direction` cases: three families with exact statistics, a zero gene that
!| must not count, too few members, identical and proportional members within the noise floor,
!| the dispersion bounds, magnitudes whose squares overflow, and every input check.
!|
!| The cases that hold the spherical and the RAP family statistics side by side live here too:
!| the noise floor of large families and at its boundary, dispersions just above and below it,
!| nearly cancelling resultants, and the cap on the maximum dispersion. So do the published
!| defaults, of the dispersion bounds and of `compute_angle_outlier_threshold`'s quantile level.
module mod_test_compute_family_direction
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_math_impl, only: PI, wrap_angle
    use tox_get_outliers_by_angle, only: compute_family_direction, compute_angular_deviations, &
                                         compute_family_direction_rap, compute_angular_deviations_rap, &
                                         compute_angle_outlier_threshold, detect_angle_outliers_rap
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, NAN_VALUE, INF_VALUE, UNWRITTEN, UNWRITTEN_INT, &
                                                          ZERO_DIRECTION, DIAGONAL_DIRECTION, ONE_FAMILY_OF_THREE, &
                                                          ANGULAR_DEVIATIONS_SENTINEL, ANGULAR_DISPERSION_SENTINEL, &
                                                          FAMILY_MEAN_ANGLE_SENTINEL, MIN_DISPERSION_DEFAULT, &
                                                          MAX_DISPERSION_DEFAULT, MAX_DISPERSION_LIMIT, &
                                                          assert_all_finite
    implicit none
    private
    public :: get_all_tests_compute_family_direction

contains

    !> Every case of `compute_family_direction`.
    function get_all_tests_compute_family_direction() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_family_direction_exact", test_family_direction_exact)
        all_tests(2) = test_case("test_family_direction_zero_gene_skipped", test_family_direction_zero_gene_skipped)
        all_tests(3) = test_case("test_family_direction_too_few_members", test_family_direction_too_few_members)
        all_tests(4) = test_case("test_family_direction_identical_vectors_never_nan", &
                                 test_family_direction_identical_vectors_never_nan)
        all_tests(5) = test_case("test_family_direction_dispersion_bounds", test_family_direction_dispersion_bounds)
        all_tests(6) = test_case("test_family_direction_extreme_magnitudes", test_family_direction_extreme_magnitudes)
        all_tests(7) = test_case("test_validation_compute_family_direction", test_validation_compute_family_direction)
        all_tests(8) = test_case("test_noise_floor_large_families", test_noise_floor_large_families)
        all_tests(9) = test_case("test_tiny_dispersion_above_and_below_floor", &
                                 test_tiny_dispersion_above_and_below_floor)
        all_tests(10) = test_case("test_noise_floor_at_its_boundary", test_noise_floor_at_its_boundary)
        all_tests(11) = test_case("test_nearly_cancelling_resultant", test_nearly_cancelling_resultant)
        all_tests(12) = test_case("test_published_defaults", test_published_defaults)
        all_tests(13) = test_case("test_cancellation_never_stable_up_to_the_limit", &
                                  test_cancellation_never_stable_up_to_the_limit)
    end function get_all_tests_compute_family_direction

    !> Three families with exact statistics, and one unassigned gene.
    subroutine test_family_direction_exact()
        integer(int32), parameter :: n_axes = 2, n_genes = 12, n_families = 3
        integer(int32), parameter :: expected_counts(n_families) = [4, 3, 4]
        integer(int32), parameter :: expected_status(n_families) = [ERR_OK, STAT_NO_STABLE_DIRECTION, STAT_NO_STABLE_DIRECTION]
        real(real64) :: expression_vectors(n_axes, n_genes)
        integer(int32) :: gene_to_fam(n_genes)
        real(real64) :: family_directions(n_axes, n_families), angular_dispersions(n_families)
        integer(int32) :: member_counts(n_families), status(n_families), ierr

        ! family 1: (1,0), (3,0), (0,2), (0,0.5) have the unit vectors e1, e1, e2, e2. Their sum is
        !   (2,2), of length 2*sqrt(2), so R = 2*sqrt(2)/4 = sqrt(2)/2, the direction is
        !   (1,1)/sqrt(2), and sigma = sqrt(-2 ln(sqrt(2)/2)) = sqrt(ln 2) = 0.8326, accepted.
        ! family 2: (1,0), (0,1), (-1,0) sum to (0,1) exactly: R = 1/3 and
        !   sigma = sqrt(2 ln 3) = 1.4823 > 1.1774, so no stable direction: the zero vector.
        ! family 3: (1,0), (-1,0), (2,0), (-2,0) sum to exactly zero: no direction at all.
        ! gene 12 belongs to no family and must not reach any sum.
        expression_vectors = reshape([1.0_real64, 0.0_real64, 3.0_real64, 0.0_real64, &
                                      0.0_real64, 2.0_real64, 0.0_real64, 0.5_real64, &
                                      1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, -1.0_real64, 0.0_real64, &
                                      1.0_real64, 0.0_real64, -1.0_real64, 0.0_real64, &
                                      2.0_real64, 0.0_real64, -2.0_real64, 0.0_real64, &
                                      5.0_real64, 5.0_real64], [n_axes, n_genes])
        gene_to_fam = [1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 0]
        family_directions = UNWRITTEN
        angular_dispersions = UNWRITTEN
        member_counts = UNWRITTEN_INT
        status = UNWRITTEN_INT

        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, &
                                      family_directions, angular_dispersions, member_counts, status, ierr=ierr)

        call assert_err(ierr, ERR_OK, "family direction exact: ierr")
        call assert_equal_array_int(member_counts, expected_counts, n_families, "family direction exact: member counts")
        call assert_equal_array_int(status, expected_status, n_families, "family direction exact: status")
        call assert_equal_array_real(family_directions(:, 1), DIAGONAL_DIRECTION, n_axes, TOL_ULP, &
                                     "family direction exact: family 1 direction")
        call assert_equal_real(angular_dispersions(1), sqrt(log(2.0_real64)), TOL_ULP, &
                               "family direction exact: family 1 dispersion sqrt(ln 2)")
        call assert_equal_array_real(family_directions(:, 2), ZERO_DIRECTION, n_axes, 0.0_real64, &
                                     "family direction exact: family 2 without a stable direction gets the zero vector")
        call assert_equal_real(angular_dispersions(2), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                               "family direction exact: family 2 dispersion above max is the sentinel")
        call assert_equal_array_real(family_directions(:, 3), ZERO_DIRECTION, n_axes, 0.0_real64, &
                                     "family direction exact: family 3 cancelling out gets the zero vector")
        call assert_equal_real(angular_dispersions(3), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                               "family direction exact: family 3 dispersion is the sentinel")
        ! the assertions above let NaN through; a family whose unit vectors cancel out exactly
        ! must not divide by its zero resultant
        call assert_all_finite(family_directions, n_axes*n_families, "family direction exact: directions")
        call assert_all_finite(angular_dispersions, n_families, "family direction exact: dispersions")
    end subroutine test_family_direction_exact

    !> A zero expression vector is neither counted nor summed: its family's statistics are the
    !| same, bit for bit, as without it.
    subroutine test_family_direction_zero_gene_skipped()
        integer(int32), parameter :: n_axes = 2, n_families = 1
        real(real64) :: with_zero(n_axes, 5), without_zero(n_axes, 4)
        integer(int32) :: gene_to_fam_with(5), gene_to_fam_without(4)
        real(real64) :: directions_with(n_axes, n_families), directions_without(n_axes, n_families)
        real(real64) :: dispersions_with(n_families), dispersions_without(n_families)
        integer(int32) :: counts_with(n_families), counts_without(n_families)
        integer(int32) :: status_with(n_families), status_without(n_families), ierr

        ! family 1 of test_family_direction_exact, once with a zero gene in the middle
        without_zero = reshape([1.0_real64, 0.0_real64, 3.0_real64, 0.0_real64, &
                                0.0_real64, 2.0_real64, 0.0_real64, 0.5_real64], [n_axes, 4])
        with_zero = reshape([1.0_real64, 0.0_real64, 3.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, &
                             0.0_real64, 2.0_real64, 0.0_real64, 0.5_real64], [n_axes, 5])
        gene_to_fam_with = 1
        gene_to_fam_without = 1
        directions_with = UNWRITTEN
        dispersions_with = UNWRITTEN
        counts_with = UNWRITTEN_INT
        status_with = UNWRITTEN_INT

        call compute_family_direction(n_axes, 4, n_families, without_zero, gene_to_fam_without, directions_without, &
                                      dispersions_without, counts_without, status_without, ierr=ierr)
        call assert_err(ierr, ERR_OK, "zero gene: ierr without it")
        call compute_family_direction(n_axes, 5, n_families, with_zero, gene_to_fam_with, directions_with, &
                                      dispersions_with, counts_with, status_with, ierr=ierr)
        call assert_err(ierr, ERR_OK, "zero gene: a zero vector does not abort the call")

        call assert_equal_int(counts_with(1), 4, "zero gene: not counted as a member")
        call assert_equal_int(status_with(1), ERR_OK, "zero gene: family still usable")
        call assert_equal_array_real(directions_with(:, 1), directions_without(:, 1), n_axes, 0.0_real64, &
                                     "zero gene: direction unchanged")
        call assert_equal_real(dispersions_with(1), dispersions_without(1), 0.0_real64, "zero gene: dispersion unchanged")
    end subroutine test_family_direction_zero_gene_skipped

    !> A family needs three members with a direction: none, one, two, or three of which one is
    !| zero, all give STAT_TOO_FEW_MEMBERS, the zero vector and the sentinel.
    subroutine test_family_direction_too_few_members()
        integer(int32), parameter :: n_axes = 2, n_genes = 11, n_families = 5
        integer(int32), parameter :: expected_counts(n_families) = [1, 2, 2, 0, 3]
        integer(int32), parameter :: expected_status(n_families) = [STAT_TOO_FEW_MEMBERS, STAT_TOO_FEW_MEMBERS, &
                                                                    STAT_TOO_FEW_MEMBERS, STAT_TOO_FEW_MEMBERS, ERR_OK]
        real(real64) :: expression_vectors(n_axes, n_genes)
        integer(int32) :: gene_to_fam(n_genes)
        real(real64) :: family_directions(n_axes, n_families), angular_dispersions(n_families)
        integer(int32) :: member_counts(n_families), status(n_families), ierr, i_family

        ! family 1: one member; family 2: two; family 3: (1,0), (0,1) and a zero vector, so two
        ! with a direction; family 4: none. Family 5 is a usable control: (1,0), (1,1), (0,1).
        expression_vectors = reshape([1.0_real64, 0.0_real64, &
                                      1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, &
                                      1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, 0.0_real64, &
                                      1.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, 0.0_real64, 1.0_real64, &
                                      7.0_real64, 7.0_real64, 8.0_real64, 9.0_real64], [n_axes, n_genes])
        gene_to_fam = [1, 2, 2, 3, 3, 3, 5, 5, 5, 0, 0]
        family_directions = UNWRITTEN
        angular_dispersions = UNWRITTEN
        member_counts = UNWRITTEN_INT
        status = UNWRITTEN_INT

        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, &
                                      family_directions, angular_dispersions, member_counts, status, ierr=ierr)

        call assert_err(ierr, ERR_OK, "too few members: ierr")
        call assert_equal_array_int(member_counts, expected_counts, n_families, "too few members: member counts")
        call assert_equal_array_int(status, expected_status, n_families, "too few members: status")
        do i_family = 1, 4
            call assert_equal_array_real(family_directions(:, i_family), ZERO_DIRECTION, n_axes, 0.0_real64, &
                                         "too few members: zero vector, never the raw sum, for family "//i_family)
            call assert_equal_real(angular_dispersions(i_family), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                                   "too few members: sentinel dispersion for family "//i_family)
        end do
    end subroutine test_family_direction_too_few_members

    !> Identical and proportional members deviate from their direction by rounding noise only,
    !| within the noise floor: STAT_NO_ANGULAR_VARIATION whatever the minimum, and never NaN.
    subroutine test_family_direction_identical_vectors_never_nan()
        integer(int32), parameter :: n_axes = 3, n_sweep = 200
        integer(int32), parameter :: no_variation_twice(2) = STAT_NO_ANGULAR_VARIATION
        real(real64), parameter :: two_sentinels(2) = ANGULAR_DISPERSION_SENTINEL
        real(real64), parameter :: e1(3) = [1.0_real64, 0.0_real64, 0.0_real64]
        real(real64) :: exact(n_axes, 6), sweep(n_axes, 3*n_sweep)
        integer(int32) :: gene_to_fam_exact(6), gene_to_fam_sweep(3*n_sweep)
        real(real64) :: directions_exact(n_axes, 2), dispersions_exact(2)
        real(real64) :: directions_sweep(n_axes, n_sweep), dispersions_sweep(n_sweep)
        real(real64), parameter :: sweep_sentinels(n_sweep) = ANGULAR_DISPERSION_SENTINEL
        integer(int32) :: counts_exact(2), status_exact(2), counts_sweep(n_sweep), status_sweep(n_sweep)
        integer(int32) :: ierr, i_family, i_copy
        real(real64) :: base(n_axes)

        ! family 1: (1,0,0) three times, family 2: (1,0,0), (2,0,0), (5,0,0). Both sum to (3,0,0)
        ! exactly, every deviation is exactly 0, so sigma = 0 -- STAT_NO_ANGULAR_VARIATION even with
        ! a minimum of 0.
        exact = 0.0_real64
        exact(1, :) = [1.0_real64, 1.0_real64, 1.0_real64, 1.0_real64, 2.0_real64, 5.0_real64]
        gene_to_fam_exact = [1, 1, 1, 2, 2, 2]
        directions_exact = UNWRITTEN
        dispersions_exact = UNWRITTEN
        call compute_family_direction(n_axes, 6, 2, exact, gene_to_fam_exact, directions_exact, dispersions_exact, &
                                      counts_exact, status_exact, min_angular_dispersion=0.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "identical vectors: ierr")
        call assert_equal_array_int(status_exact, no_variation_twice, 2, &
                                    "identical vectors: sigma 0 is no angular variation, even with min 0")
        call assert_equal_array_real(dispersions_exact, two_sentinels, 2, 0.0_real64, "identical vectors: sentinel dispersion")
        call assert_equal_array_real(directions_exact(:, 2), e1, n_axes, 0.0_real64, &
                                     "proportional vectors: direction kept")

        ! 200 families of three copies of a generic vector, scaled by 1, 3 and 1/7: their unit
        ! vectors differ in the last bits, which once gave a rounded R above 1 (sigma NaN), then a
        ! sigma of about 1e-8 with status OK
        do i_family = 1, n_sweep
            base(1) = real(i_family, real64)
            base(2) = 2.0_real64*i_family + 1.0_real64
            base(3) = 3.0_real64*i_family + 7.0_real64
            do i_copy = 1, 3
                gene_to_fam_sweep(3*(i_family - 1) + i_copy) = i_family
            end do
            sweep(:, 3*i_family - 2) = base
            sweep(:, 3*i_family - 1) = 3.0_real64*base
            sweep(:, 3*i_family) = base/7.0_real64
        end do

        ! with the default minimum (0), the noise floor rejects every one of them
        call compute_family_direction(n_axes, 3*n_sweep, n_sweep, sweep, gene_to_fam_sweep, directions_sweep, &
                                      dispersions_sweep, counts_sweep, status_sweep, ierr=ierr)
        call assert_err(ierr, ERR_OK, "identical sweep, default min: ierr")
        call assert_true(all(status_sweep == STAT_NO_ANGULAR_VARIATION), "identical sweep, default min: all no variation")
        call assert_all_finite(dispersions_sweep, n_sweep, "identical sweep, default min: dispersions")

        ! with a minimum of 0 too: the members' deviations are rounding noise, within the noise floor
        call compute_family_direction(n_axes, 3*n_sweep, n_sweep, sweep, gene_to_fam_sweep, directions_sweep, &
                                      dispersions_sweep, counts_sweep, status_sweep, min_angular_dispersion=0.0_real64, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_OK, "identical sweep, min 0: ierr")
        call assert_true(all(status_sweep == STAT_NO_ANGULAR_VARIATION), "identical sweep, min 0: all no variation")
        call assert_equal_array_real(dispersions_sweep, sweep_sentinels, n_sweep, 0.0_real64, &
                                     "identical sweep, min 0: all sentinels")
        call assert_all_finite(directions_sweep, n_axes*n_sweep, "identical sweep, min 0: directions")
    end subroutine test_family_direction_identical_vectors_never_nan

    !> The dispersion bounds are inclusive, each reports its own status, and min > max rejects
    !| every dispersion.
    subroutine test_family_direction_dispersion_bounds()
        integer(int32), parameter :: n_axes = 2, n_genes = 7, n_families = 2
        integer(int32), parameter :: expected_status_min_above_max(n_families) = [STAT_NO_ANGULAR_VARIATION, &
                                                                                  STAT_NO_STABLE_DIRECTION]
        real(real64) :: expression_vectors(n_axes, n_genes)
        integer(int32) :: gene_to_fam(n_genes)
        real(real64) :: family_directions(n_axes, n_families), angular_dispersions(n_families), sigma_1
        integer(int32) :: member_counts(n_families), status(n_families), ierr

        ! family 1 has sigma = sqrt(ln 2) = 0.8326, family 2 sigma = sqrt(2 ln 3) = 1.4823
        ! (see test_family_direction_exact)
        expression_vectors = reshape([1.0_real64, 0.0_real64, 3.0_real64, 0.0_real64, &
                                      0.0_real64, 2.0_real64, 0.0_real64, 0.5_real64, &
                                      1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, -1.0_real64, 0.0_real64], &
                                     [n_axes, n_genes])
        gene_to_fam = [1, 1, 1, 1, 2, 2, 2]

        ! a maximum of 0.8 rejects family 1 as unstable: no direction
        family_directions = UNWRITTEN
        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                      angular_dispersions, member_counts, status, max_angular_dispersion=0.8_real64, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_OK, "bounds, max 0.8: ierr")
        call assert_equal_int(status(1), STAT_NO_STABLE_DIRECTION, "bounds, max 0.8: family 1 above max")
        call assert_equal_real(angular_dispersions(1), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, &
                               "bounds, max 0.8: sentinel")
        call assert_equal_array_real(family_directions(:, 1), ZERO_DIRECTION, n_axes, 0.0_real64, &
                                     "bounds, max 0.8: zero vector")

        ! a minimum of 0.9 rejects family 1 as too tight
        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                      angular_dispersions, member_counts, status, min_angular_dispersion=0.9_real64, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_OK, "bounds, min 0.9: ierr")
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "bounds, min 0.9: family 1 below min")
        call assert_equal_real(angular_dispersions(1), ANGULAR_DISPERSION_SENTINEL, 0.0_real64, "bounds, min 0.9: sentinel")

        ! both bounds exactly at family 1's own sigma: accepted, the bounds are inclusive
        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                      angular_dispersions, member_counts, status, ierr=ierr)
        sigma_1 = angular_dispersions(1)
        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                      angular_dispersions, member_counts, status, min_angular_dispersion=sigma_1, &
                                      max_angular_dispersion=sigma_1, ierr=ierr)
        call assert_err(ierr, ERR_OK, "bounds, min = max = sigma: ierr")
        call assert_equal_int(status(1), ERR_OK, "bounds, min = max = sigma: accepted")
        call assert_equal_real(angular_dispersions(1), sigma_1, 0.0_real64, "bounds, min = max = sigma: value")

        ! min 1.0 > max 0.5: family 1 (0.83 < min) is too tight, family 2 (1.48, not below min)
        ! is too loose -- nothing is accepted
        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                      angular_dispersions, member_counts, status, min_angular_dispersion=1.0_real64, &
                                      max_angular_dispersion=0.5_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "bounds, min > max: ierr")
        call assert_equal_array_int(status, expected_status_min_above_max, n_families, &
                                    "bounds, min > max: every family reported")
    end subroutine test_family_direction_dispersion_bounds

    !> Magnitudes whose squares overflow or underflow still give exact directions: the length is
    !| taken on the vector scaled by a power of two that brings its largest component into
    !| [2^-470, 2^496].
    subroutine test_family_direction_extreme_magnitudes()
        integer(int32), parameter :: n_axes = 2, n_genes = 3, n_families = 1
        real(real64) :: expression_vectors(n_axes, n_genes)
        integer(int32) :: gene_to_fam(n_genes)
        real(real64) :: family_directions(n_axes, n_families), angular_dispersions(n_families), mean_resultant_length
        integer(int32) :: member_counts(n_families), status(n_families), ierr

        ! (1e300, 0), (0, 1e-300) and (1e300, 1e300) -- squares far beyond the range of a double --
        ! have the unit vectors e1, e2 and (1,1)/sqrt(2): the sum is (1 + 1/sqrt(2)) * (1,1),
        ! R = sqrt(2) * (1 + 1/sqrt(2)) / 3 = (sqrt(2) + 1)/3, sigma = sqrt(-2 ln R) = 0.6590, and the
        ! direction is (1,1)/sqrt(2).
        expression_vectors = reshape([1.0e300_real64, 0.0_real64, 0.0_real64, 1.0e-300_real64, &
                                      1.0e300_real64, 1.0e300_real64], [n_axes, n_genes])
        gene_to_fam = 1
        mean_resultant_length = (sqrt(2.0_real64) + 1.0_real64)/3.0_real64
        family_directions = UNWRITTEN

        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                      angular_dispersions, member_counts, status, ierr=ierr)

        call assert_err(ierr, ERR_OK, "extreme magnitudes: ierr")
        call assert_equal_int(status(1), ERR_OK, "extreme magnitudes: status")
        call assert_all_finite(family_directions, n_axes, "extreme magnitudes: direction")
        call assert_equal_array_real(family_directions(:, 1), DIAGONAL_DIRECTION, n_axes, TOL_ULP, &
                                     "extreme magnitudes: direction")
        call assert_equal_real(angular_dispersions(1), sqrt(-2.0_real64*log(mean_resultant_length)), TOL_ULP, &
                               "extreme magnitudes: dispersion")
    end subroutine test_family_direction_extreme_magnitudes

    subroutine test_validation_compute_family_direction()
        integer(int32), parameter :: fam_below_1(3) = [1, -1, 1], fam_above_n_families(3) = [1, 2, 1]
        real(real64) :: expression_vectors(2, 3), bad(2, 3), directions(2, 1), dispersions(1)
        integer(int32) :: gene_to_fam(3), counts(1), status(1), ierr

        expression_vectors = reshape([1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, 1.0_real64], [2, 3])
        gene_to_fam = [1, 1, 0]

        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_OK, "family direction: valid input, the sentinel 0 included")
        call compute_family_direction(0, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "family direction: n_axes 0", 1)
        call compute_family_direction(-1, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "family direction: n_axes negative", 1)
        call compute_family_direction(2, 0, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "family direction: n_genes 0", 2)
        call compute_family_direction(2, 3, 0, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "family direction: n_families 0", 3)
        bad = expression_vectors
        bad(2, 2) = NAN_VALUE
        call compute_family_direction(2, 3, 1, bad, gene_to_fam, directions, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "family direction: NaN expression", 4)
        bad(2, 2) = -INF_VALUE
        call compute_family_direction(2, 3, 1, bad, gene_to_fam, directions, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "family direction: infinite expression", 4)
        call compute_family_direction(2, 3, 1, expression_vectors, fam_below_1, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "family direction: gene_to_fam below 1", 5)
        call compute_family_direction(2, 3, 1, expression_vectors, fam_above_n_families, directions, dispersions, counts, &
                                      status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "family direction: gene_to_fam above n_families", 5)
        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      min_angular_dispersion=-0.1_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "family direction: negative min", 10)
        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      min_angular_dispersion=NAN_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "family direction: NaN min", 10)
        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      max_angular_dispersion=-0.1_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "family direction: negative max", 11)
        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      max_angular_dispersion=INF_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "family direction: infinite max", 11)
        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      max_angular_dispersion=MAX_DISPERSION_LIMIT, ierr=ierr)
        call assert_err(ierr, ERR_OK, "family direction: max at the limit 5")
        call compute_family_direction(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      max_angular_dispersion=nearest(MAX_DISPERSION_LIMIT, 1.0_real64), ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "family direction: max above the limit 5", 11)
    end subroutine test_validation_compute_family_direction

    !> Identical and proportional members stay within the noise floor at any size: 10000 axes,
    !| 10000 members, 10000 signed angles at a generic angle -- no angular variation, with the
    !| default minimum of 0.
    subroutine test_noise_floor_large_families()
        integer(int32), parameter :: n_wide = 10000, n_many = 10000
        real(real64), allocatable :: wide(:, :), many(:, :), wide_directions(:, :), many_directions(:, :)
        real(real64), allocatable :: angles(:)
        integer(int32), allocatable :: gene_to_fam_many(:), gene_to_fam_angles(:)
        real(real64) :: dispersions(1), means(1), scale
        integer(int32) :: counts(1), status(1), ierr, i_axis, i_gene

        ! 3 members of 10000 axes: the same generic vector at scales 1, 1e200 and 3e-150
        allocate (wide(n_wide, 3), wide_directions(n_wide, 1))
        do i_axis = 1, n_wide
            wide(i_axis, 1) = 1.0_real64 + real(mod(37*i_axis, 101), real64)/7.0_real64
        end do
        wide(:, 2) = 1.0e200_real64*wide(:, 1)
        wide(:, 3) = 3.0e-150_real64*wide(:, 1)
        call compute_family_direction(n_wide, 3, 1, wide, ONE_FAMILY_OF_THREE, wide_directions, dispersions, counts, status, &
                                      ierr=ierr)
        call assert_err(ierr, ERR_OK, "noise floor, 10000 axes: ierr")
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "noise floor, 10000 axes: no angular variation")
        call assert_all_finite(wide_directions, n_wide, "noise floor, 10000 axes: direction")

        ! 10000 members of 3 axes: identical, then proportional over 1e-300..1e300
        allocate (many(3, n_many), many_directions(3, 1), gene_to_fam_many(n_many))
        gene_to_fam_many = 1
        many(1, :) = 0.3_real64
        many(2, :) = -1.7_real64
        many(3, :) = 2.9_real64
        call compute_family_direction(3, n_many, 1, many, gene_to_fam_many, many_directions, dispersions, counts, &
                                      status, ierr=ierr)
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "noise floor, 10000 identical: no variation")
        do i_gene = 1, n_many
            scale = 10.0_real64**(real(mod(97*i_gene, 601) - 300, real64))
            many(1, i_gene) = scale*0.3_real64
            many(2, i_gene) = scale*(-1.7_real64)
            many(3, i_gene) = scale*2.9_real64
        end do
        call compute_family_direction(3, n_many, 1, many, gene_to_fam_many, many_directions, dispersions, counts, &
                                      status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "noise floor, 10000 proportional: ierr")
        call assert_equal_int(counts(1), n_many, "noise floor, 10000 proportional: all members")
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "noise floor, 10000 proportional: no variation")

        ! 10000 signed angles of 0.7
        allocate (angles(n_many), gene_to_fam_angles(n_many))
        angles = 0.7_real64
        gene_to_fam_angles = 1
        call compute_family_direction_rap(n_many, 1, angles, gene_to_fam_angles, means, dispersions, counts, status, &
                                          ierr=ierr)
        call assert_err(ierr, ERR_OK, "noise floor, 10000 angles: ierr")
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "noise floor, 10000 angles: no variation")
        ! the sums of 10000 sines and cosines turn the mean by up to (m - 1) eps
        call assert_equal_real(means(1), 0.7_real64, real(n_many, real64)*epsilon(1.0_real64), &
                               "noise floor, 10000 angles: mean")
    end subroutine test_noise_floor_large_families

    !> Deviations {-d, 0, d}: 1 - R = (2/3)(1 - cos d) = (4/3) sin^2(d/2), so
    !| sigma = sqrt(-2 ln(1 - (4/3) sin^2(d/2))) = sqrt(8/3) sin(d/2) (1 + O(d^2)).
    !|
    !| d = 1e-10 and 1e-13 must come out to 1e-9 relative. Both lie above the noise floor of three
    !| members in two axes, (3 + 3 + 16) eps = 4.9e-15, by 17x at 1e-13; each would vanish if
    !| 1 - cos d were taken instead of 2 sin^2(d/2), or ln(1 - x) without its series (both round
    !| to 0 here), and 1e-13 falls below a floor a hundred times larger. The inputs make the
    !| deviations exact: the members are (1, -d), (1, 0), (1, d) -- cos d rounds to 1 -- whose sum
    !| (3, 0) is exact, and the angles -d, 0, d, whose sines cancel exactly. d = 1e-17 is below any
    !| rounding floor and counts as no angular variation.
    subroutine test_tiny_dispersion_above_and_below_floor()
        real(real64), parameter :: accepted(2) = [1.0e-10_real64, 1.0e-13_real64], d_rejected = 1.0e-17_real64
        real(real64) :: vectors(2, 3), directions(2, 1), dispersions(1), means(1), angles(3), d, sigma
        integer(int32) :: counts(1), status(1), ierr, i_d

        do i_d = 1, size(accepted)
            d = accepted(i_d)
            sigma = sqrt(8.0_real64/3.0_real64)*sin(0.5_real64*d)

            vectors(1, :) = 1.0_real64
            vectors(2, 1) = -d
            vectors(2, 2) = 0.0_real64
            vectors(2, 3) = d
            call compute_family_direction(2, 3, 1, vectors, ONE_FAMILY_OF_THREE, directions, dispersions, counts, status, &
                                          ierr=ierr)
            call assert_err(ierr, ERR_OK, "tiny dispersion: ierr")
            call assert_equal_int(status(1), ERR_OK, "tiny dispersion: accepted at d = "//d)
            call assert_equal_real(dispersions(1)/sigma, 1.0_real64, 1.0e-9_real64, "tiny dispersion: sigma at d = "//d)

            angles(1) = -d
            angles(2) = 0.0_real64
            angles(3) = d
            call compute_family_direction_rap(3, 1, angles, ONE_FAMILY_OF_THREE, means, dispersions, counts, status, ierr=ierr)
            call assert_equal_int(status(1), ERR_OK, "rap tiny dispersion: accepted at d = "//d)
            call assert_equal_real(dispersions(1)/sigma, 1.0_real64, 1.0e-9_real64, "rap tiny dispersion: sigma at d = "//d)
        end do

        vectors(1, :) = 1.0_real64
        vectors(2, :) = [-d_rejected, 0.0_real64, d_rejected]
        call compute_family_direction(2, 3, 1, vectors, ONE_FAMILY_OF_THREE, directions, dispersions, counts, status, ierr=ierr)
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "tiny dispersion 1e-17: below the floor")
        angles = [-d_rejected, 0.0_real64, d_rejected]
        call compute_family_direction_rap(3, 1, angles, ONE_FAMILY_OF_THREE, means, dispersions, counts, status, ierr=ierr)
        call assert_equal_int(status(1), STAT_NO_ANGULAR_VARIATION, "rap tiny dispersion 1e-17: below the floor")
    end subroutine test_tiny_dispersion_above_and_below_floor

    !> The noise floor at its boundary, for three members: (3 + 16) eps = 4.2e-15 for signed
    !| angles, which have no axis term, and (3 + 1.5*2 + 16) eps = 4.9e-15 in two axes.
    !|
    !| The members of test_tiny_dispersion_above_and_below_floor, with deviations {-d, 0, d} exact
    !| in both variants, have sigma = sqrt(8/3) sin(d/2) = 0.8165 d to 1e-15 relative (d is tiny,
    !| and the logarithm keeps its digits). d = 22 eps gives 17.96 eps, below both floors;
    !| d = 25 eps gives 20.41 eps, above the angles' floor and below the vectors' one; d = 29 eps
    !| gives 23.68 eps, above both. Each margin is at least 1 eps, 5% of the value, far more than
    !| the rounding of sigma. A floor with an axis term for signed angles, or without one for
    !| vectors, fails at d = 25 eps.
    subroutine test_noise_floor_at_its_boundary()
        real(real64), parameter :: d_values(3) = [22.0_real64, 25.0_real64, 29.0_real64]*epsilon(1.0_real64)
        ! the expected status per d: rejected, accepted only as signed angles, accepted by both
        integer(int32), parameter :: expected_rap(3) = [STAT_NO_ANGULAR_VARIATION, ERR_OK, ERR_OK]
        integer(int32), parameter :: expected_spherical(3) = [STAT_NO_ANGULAR_VARIATION, STAT_NO_ANGULAR_VARIATION, &
                                                              ERR_OK]
        real(real64) :: vectors(2, 3), directions(2, 1), dispersions(1), means(1), angles(3), d, sigma
        integer(int32) :: counts(1), status(1), ierr, i_d

        do i_d = 1, size(d_values)
            d = d_values(i_d)
            sigma = sqrt(8.0_real64/3.0_real64)*sin(0.5_real64*d)

            angles(1) = -d
            angles(2) = 0.0_real64
            angles(3) = d
            dispersions = UNWRITTEN
            call compute_family_direction_rap(3, 1, angles, ONE_FAMILY_OF_THREE, means, dispersions, counts, status, ierr=ierr)
            call assert_err(ierr, ERR_OK, "rap floor boundary: ierr")
            call assert_equal_int(status(1), expected_rap(i_d), &
                                  "rap floor boundary: status at d/eps = "//d_values(i_d)/epsilon(1.0_real64))
            if (expected_rap(i_d) == ERR_OK) then
                call assert_true(abs(dispersions(1)/sigma - 1.0_real64) <= 1.0e-12_real64, &
                                 "rap floor boundary: sigma at d/eps = "//d_values(i_d)/epsilon(1.0_real64))
            end if

            vectors(1, :) = 1.0_real64
            vectors(2, 1) = -d
            vectors(2, 2) = 0.0_real64
            vectors(2, 3) = d
            dispersions = UNWRITTEN
            call compute_family_direction(2, 3, 1, vectors, ONE_FAMILY_OF_THREE, directions, dispersions, counts, status, &
                                          ierr=ierr)
            call assert_err(ierr, ERR_OK, "spherical floor boundary: ierr")
            call assert_equal_int(status(1), expected_spherical(i_d), &
                                  "spherical floor boundary: status at d/eps = "//d_values(i_d)/epsilon(1.0_real64))
            if (expected_spherical(i_d) == ERR_OK) then
                call assert_true(abs(dispersions(1)/sigma - 1.0_real64) <= 1.0e-12_real64, &
                                 "spherical floor boundary: sigma at d/eps = "//d_values(i_d)/epsilon(1.0_real64))
            end if
        end do
    end subroutine test_noise_floor_at_its_boundary

    !> A nearly cancelling resultant is no stable direction, and like an exactly cancelling one it
    !| has no direction: RAP {0, pi/2, pi, -pi/2} (the sums are rounding residue, their atan2 an
    !| arbitrary angle) and spherical {e1, -e1, 2 e2, -3 e2} (unit vectors e1, -e1, e2, -e2, which
    !| a fast floating-point model need not cancel exactly). Their genes then get no deviation.
    subroutine test_nearly_cancelling_resultant()
        real(real64), parameter :: no_deviations(4) = ANGULAR_DEVIATIONS_SENTINEL
        real(real64) :: signed_angles(4), vectors(2, 4), means(1), directions(2, 1), dispersions(1)
        real(real64) :: deviations(4), relative(4), threshold
        integer(int32) :: gene_to_fam(4), counts(1), status(1), gene_status(4), ierr
        logical(c_bool) :: is_outlier(4)

        gene_to_fam = 1
        signed_angles = [0.0_real64, PI/2, PI, -PI/2]
        means = UNWRITTEN
        call compute_family_direction_rap(4, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          ierr=ierr)
        call assert_err(ierr, ERR_OK, "nearly cancelling rap: ierr")
        call assert_equal_int(status(1), STAT_NO_STABLE_DIRECTION, "nearly cancelling rap: no stable direction")
        call assert_equal_real(means(1), FAMILY_MEAN_ANGLE_SENTINEL, 0.0_real64, "nearly cancelling rap: no mean angle")
        call compute_angular_deviations_rap(4, 1, signed_angles, means, gene_to_fam, deviations, ierr=ierr)
        call assert_equal_array_real(deviations, no_deviations, 4, 0.0_real64, &
                                     "nearly cancelling rap: no deviations")
        call detect_angle_outliers_rap(4, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_true(all(gene_status == STAT_NO_STABLE_DIRECTION), "nearly cancelling rap: gene status")
        call assert_false(any(is_outlier), "nearly cancelling rap: nothing flagged")

        vectors = reshape([1.0_real64, 0.0_real64, -1.0_real64, 0.0_real64, 0.0_real64, 2.0_real64, &
                           0.0_real64, -3.0_real64], [2, 4])
        directions = UNWRITTEN
        call compute_family_direction(2, 4, 1, vectors, gene_to_fam, directions, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "nearly cancelling spherical: ierr")
        call assert_equal_int(status(1), STAT_NO_STABLE_DIRECTION, "nearly cancelling spherical: no stable direction")
        call assert_equal_array_real(directions(:, 1), ZERO_DIRECTION, 2, 0.0_real64, &
                                     "nearly cancelling spherical: zero vector")
        call compute_angular_deviations(2, 4, 1, vectors, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_equal_array_real(deviations, no_deviations, 4, 0.0_real64, &
                                     "nearly cancelling spherical: no deviations")
    end subroutine test_nearly_cancelling_resultant

    !> The documented defaults are what an absent argument means.
    subroutine test_published_defaults()
        integer(int32), parameter :: gene_to_fam(7) = [1, 1, 1, 1, 2, 2, 2]
        real(real64) :: vectors(2, 7), directions(2, 2), dispersions(2), directions_explicit(2, 2)
        real(real64) :: dispersions_explicit(2), threshold, threshold_explicit, values(4)
        integer(int32) :: counts(2), status(2), status_explicit(2), ierr

        ! family 1 has sigma sqrt(ln 2), family 2 sigma sqrt(2 ln 3) (see test_family_direction_exact)
        vectors = reshape([1.0_real64, 0.0_real64, 3.0_real64, 0.0_real64, 0.0_real64, 2.0_real64, 0.0_real64, 0.5_real64, &
                           1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, -1.0_real64, 0.0_real64], [2, 7])
        call compute_family_direction(2, 7, 2, vectors, gene_to_fam, directions, dispersions, counts, status, &
                                      ierr=ierr)
        call compute_family_direction(2, 7, 2, vectors, gene_to_fam, directions_explicit, &
                                      dispersions_explicit, counts, status_explicit, &
                                      min_angular_dispersion=MIN_DISPERSION_DEFAULT, &
                                      max_angular_dispersion=MAX_DISPERSION_DEFAULT, ierr=ierr)
        call assert_equal_array_int(status, status_explicit, 2, "defaults: dispersion bounds")
        call assert_equal_array_real(dispersions, dispersions_explicit, 2, 0.0_real64, "defaults: dispersions")

        values = [0.5_real64, 4.0_real64, 1.0_real64, 2.0_real64]
        call compute_angle_outlier_threshold(4, values, threshold, ierr=ierr)
        call compute_angle_outlier_threshold(4, values, threshold_explicit, quantile_level=0.95_real64, ierr=ierr)
        call assert_equal_real(threshold, threshold_explicit, 0.0_real64, "defaults: quantile level 0.95")
    end subroutine test_published_defaults

    !> Unit vectors that cancel out up to rounding leave a resultant of about 1e-16, whose
    !| dispersion sqrt(-2 ln R) is about 8.6 -- a "stable direction" for any maximum above that.
    !| The maximum is capped at 5 (R >= exp(-12.5)), so they are never one: RAP {t, t + pi/2,
    !| t + pi, t - pi/2} over 400 angles t, and spherical {u, -2u, v, -3v} over 400 pairs of
    !| generic directions, give STAT_NO_STABLE_DIRECTION at the default maximum and at the limit,
    !| and a maximum above the limit is refused.
    subroutine test_cancellation_never_stable_up_to_the_limit()
        integer(int32), parameter :: n_cases = 400
        real(real64) :: signed_angles(4), means(1), dispersions(1), vectors(3, 4), directions(3, 1), t
        real(real64) :: u(3), v(3), maxima(2)
        integer(int32) :: gene_to_fam(4), counts(1), status(1), ierr, i_case, i_max, n_stable

        gene_to_fam = 1
        maxima = [MAX_DISPERSION_DEFAULT, MAX_DISPERSION_LIMIT]
        do i_max = 1, size(maxima)
            n_stable = 0
            do i_case = 1, n_cases
                t = PI*(2.0_real64*real(i_case, real64)/real(n_cases, real64) - 1.0_real64) + 1.0e-3_real64
                signed_angles(1) = wrap_angle(t)
                signed_angles(2) = wrap_angle(t + PI/2)
                signed_angles(3) = wrap_angle(t + PI)
                signed_angles(4) = wrap_angle(t - PI/2)
                call compute_family_direction_rap(4, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                                  max_angular_dispersion=maxima(i_max), ierr=ierr)
                if (status(1) /= STAT_NO_STABLE_DIRECTION .or. ierr /= ERR_OK) n_stable = n_stable + 1
            end do
            call assert_equal_int(n_stable, 0, "cancelling rap families: none stable, max "//maxima(i_max))

            n_stable = 0
            do i_case = 1, n_cases
                u(1) = cos(0.37_real64*i_case)
                u(2) = sin(0.37_real64*i_case)
                u(3) = 0.3_real64 + 0.001_real64*i_case
                v(1) = 0.5_real64 - 0.002_real64*i_case
                v(2) = cos(1.3_real64*i_case)
                v(3) = sin(0.7_real64*i_case)
                vectors(:, 1) = u
                vectors(:, 2) = -2.0_real64*u
                vectors(:, 3) = v
                vectors(:, 4) = -3.0_real64*v
                call compute_family_direction(3, 4, 1, vectors, gene_to_fam, directions, dispersions, counts, status, &
                                              max_angular_dispersion=maxima(i_max), ierr=ierr)
                if (status(1) /= STAT_NO_STABLE_DIRECTION .or. ierr /= ERR_OK) n_stable = n_stable + 1
            end do
            call assert_equal_int(n_stable, 0, "cancelling spherical families: none stable, max "//maxima(i_max))
        end do

        ! the cap is what keeps them out: a maximum above it is refused
        call compute_family_direction_rap(4, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                          max_angular_dispersion=100.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "cancelling families: max 100 refused", 10)
    end subroutine test_cancellation_never_stable_up_to_the_limit
end module mod_test_compute_family_direction

!> The `detect_angle_outliers` cases: the spherical pipeline end to end against the expert tier
!| and the steps called one by one, no family with statistics, a family of identical members, a
!| clear outlier among 999 identical genes, a vector made only of subnormal numbers, every input
!| check, and the status codes it reports per gene, which are distinct.
module mod_test_detect_angle_outliers
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_support_underflow_control, ieee_get_underflow_mode, &
                                             ieee_set_underflow_mode
    use f42_math_impl, only: PI
    use tox_get_outliers_by_angle, only: compute_family_direction, compute_angular_deviations, &
                                         compute_relative_angular_deviations, compute_angle_outlier_threshold, &
                                         detect_angle_outliers, detect_angle_outliers_expert
    use tox_errors
    use test_suite, only: test_case
    use floating_point_environment, only: reads_subnormal_inputs
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, NAN_VALUE, INF_VALUE, UNWRITTEN, UNWRITTEN_INT, &
                                                          ZERO_DIRECTION, DIAGONAL_DIRECTION, &
                                                          ANGULAR_DEVIATIONS_SENTINEL, RELATIVE_SENTINEL, &
                                                          MAX_DISPERSION_LIMIT, assert_all_finite
    implicit none
    private
    public :: get_all_tests_detect_angle_outliers

contains

    !> Every case of `detect_angle_outliers`.
    function get_all_tests_detect_angle_outliers() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(7))
        all_tests(1) = test_case("test_detect_angle_outliers", test_detect_angle_outliers)
        all_tests(2) = test_case("test_detect_angle_outliers_no_family_has_statistics", &
                                 test_detect_angle_outliers_no_family_has_statistics)
        all_tests(3) = test_case("test_validation_detect_angle_outliers", test_validation_detect_angle_outliers)
        all_tests(4) = test_case("test_status_codes_are_distinct_statuses", test_status_codes_are_distinct_statuses)
        all_tests(5) = test_case("test_subnormal_vector_in_both_underflow_modes", &
                                 test_subnormal_vector_in_both_underflow_modes)
        all_tests(6) = test_case("test_detect_identical_family_default_min", test_detect_identical_family_default_min)
        all_tests(7) = test_case("test_detect_999_plus_1_not_masked", test_detect_999_plus_1_not_masked)
    end function get_all_tests_detect_angle_outliers

    !> The spherical pipeline end to end: every family status and gene status, hand-derived
    !| relative angular deviations, the flags, the expert tier, and every output of the steps
    !| called one by one.
    subroutine test_detect_angle_outliers()
        integer(int32), parameter :: n_axes = 2, n_genes = 17, n_families = 6
        integer(int32), parameter :: expected_counts(n_families) = [4, 2, 3, 3, 3, 0]
        integer(int32), parameter :: expected_status(n_families) = [ERR_OK, STAT_TOO_FEW_MEMBERS, STAT_NO_STABLE_DIRECTION, &
                                                                    STAT_NO_ANGULAR_VARIATION, ERR_OK, STAT_TOO_FEW_MEMBERS]
        integer(int32), parameter :: expected_gene_status(n_genes) = [ERR_OK, ERR_OK, ERR_OK, ERR_OK, STAT_ZERO_VECTOR, &
                                                                      STAT_TOO_FEW_MEMBERS, STAT_TOO_FEW_MEMBERS, &
                                                                      STAT_NO_STABLE_DIRECTION, STAT_NO_STABLE_DIRECTION, &
                                                                      STAT_NO_STABLE_DIRECTION, STAT_NO_FAMILY, ERR_OK, ERR_OK, &
                                                                      ERR_OK, STAT_NO_ANGULAR_VARIATION, &
                                                                      STAT_NO_ANGULAR_VARIATION, STAT_NO_ANGULAR_VARIATION]
        real(real64), parameter :: four_angles_pi_over_4(4) = PI/4
        real(real64) :: expression_vectors(n_axes, n_genes)
        integer(int32) :: gene_to_fam(n_genes)
        real(real64) :: family_directions(n_axes, n_families), angular_dispersions(n_families)
        real(real64) :: relative(n_genes), threshold
        integer(int32) :: member_counts(n_families), status(n_families), gene_status(n_genes), ierr
        logical(c_bool) :: is_outlier(n_genes), expected_outlier(n_genes)
        ! the expert tier and the steps, for comparison
        real(real64) :: expert_directions(n_axes, n_families), expert_dispersions(n_families), expert_relative(n_genes)
        real(real64) :: expert_threshold, tmp_angular_deviations(n_genes)
        integer(int32) :: expert_counts(n_families), expert_status(n_families), expert_gene_status(n_genes)
        integer(int32) :: tmp_perm(n_genes)
        logical(c_bool) :: expert_is_outlier(n_genes)
        real(real64) :: step_directions(n_axes, n_families), step_dispersions(n_families), step_deviations(n_genes)
        real(real64) :: step_relative(n_genes)
        integer(int32) :: step_counts(n_families), step_status(n_families)
        real(real64) :: level, relative_family_1, relative_family_5, sigma_family_5, expected_relative(n_genes)

        ! family 1, genes 1-4: e1, e1, e2, e2 (scaled) -- direction (1,1)/sqrt(2), sigma sqrt(ln 2),
        !   every angle pi/4, so each relative angular deviation is (pi/4)/sqrt(ln 2) = 0.9433
        ! gene 5: zero vector in family 1           -> STAT_ZERO_VECTOR, not counted
        ! family 2, genes 6-7: two members          -> STAT_TOO_FEW_MEMBERS
        ! family 3, genes 8-10: e1, e2, -e1, R = 1/3 -> STAT_NO_STABLE_DIRECTION
        ! gene 11: no family                        -> STAT_NO_FAMILY
        ! family 5, genes 12-14: e1, (1,1), e2 -- R = (sqrt(2) + 1)/3, sigma = 0.6590, direction
        !   (1,1)/sqrt(2); angles pi/4, 0, pi/4, relative (pi/4)/sigma = 1.1918, 0, 1.1918
        ! family 4, genes 15-17: e1 three times     -> sigma 0, STAT_NO_ANGULAR_VARIATION
        ! family 6: no gene at all                  -> STAT_TOO_FEW_MEMBERS, reported although
        !   it is the last family
        expression_vectors = reshape([1.0_real64, 0.0_real64, 3.0_real64, 0.0_real64, 0.0_real64, 2.0_real64, &
                                      0.0_real64, 0.5_real64, 0.0_real64, 0.0_real64, &
                                      1.0_real64, 2.0_real64, 2.0_real64, 1.0_real64, &
                                      1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, -1.0_real64, 0.0_real64, &
                                      4.0_real64, 4.0_real64, &
                                      1.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, 0.0_real64, 1.0_real64, &
                                      1.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, 1.0_real64, 0.0_real64], &
                                     [n_axes, n_genes])
        gene_to_fam = [1, 1, 1, 1, 1, 2, 2, 3, 3, 3, 0, 5, 5, 5, 4, 4, 4]
        relative_family_1 = (PI/4)/sqrt(log(2.0_real64))
        sigma_family_5 = sqrt(-2.0_real64*log((sqrt(2.0_real64) + 1.0_real64)/3.0_real64))
        relative_family_5 = (PI/4)/sigma_family_5

        ! 7 relative angular deviations exist: 0, 0.9433 (4x), 1.1918 (2x). Level 0.75 puts the
        ! type-7 rank at 0.75 * 6 + 1 = 5.5 (exact), halfway between 0.9433 and 1.1918 -- so exactly
        ! the two 1.1918 genes are flagged, however their last bits differ
        level = 0.75_real64
        expected_outlier = .false.
        expected_outlier([12, 14]) = .true.

        family_directions = UNWRITTEN
        angular_dispersions = UNWRITTEN
        member_counts = UNWRITTEN_INT
        status = UNWRITTEN_INT
        relative = UNWRITTEN
        threshold = UNWRITTEN
        is_outlier = .true.
        gene_status = UNWRITTEN_INT

        call detect_angle_outliers(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                   angular_dispersions, member_counts, status, relative, threshold, is_outlier, &
                                   gene_status, quantile_level=level, ierr=ierr)

        call assert_err(ierr, ERR_OK, "detect: ierr")
        call assert_equal_array_int(member_counts, expected_counts, n_families, "detect: member counts")
        call assert_equal_array_int(status, expected_status, n_families, "detect: family status")
        call assert_equal_array_int(gene_status, expected_gene_status, n_genes, "detect: gene status")
        ! the sentinel exactly where the gene status is not zero
        expected_relative = RELATIVE_SENTINEL
        expected_relative(1:4) = relative_family_1
        expected_relative(12) = relative_family_5
        expected_relative(13) = 0.0_real64
        expected_relative(14) = relative_family_5
        call assert_equal_array_real(relative, expected_relative, n_genes, TOL_ULP*4, "detect: relative deviations")
        call assert_equal_real(angular_dispersions(5), sigma_family_5, TOL_ULP, "detect: family 5 dispersion")
        call assert_equal_array_real(family_directions(:, 5), DIAGONAL_DIRECTION, n_axes, TOL_ULP, &
                                     "detect: family 5 direction")
        call assert_equal_array_real(family_directions(:, 6), ZERO_DIRECTION, n_axes, 0.0_real64, &
                                     "detect: empty family has the zero vector")
        call assert_in_range_real(threshold, relative_family_1, relative_family_5 + TOL_ULP*4, &
                                  "detect: threshold between the two groups")
        call assert_equal_array_logical(is_outlier, expected_outlier, n_genes, "detect: exactly the two largest flagged")

        ! the expert tier with its own work arrays gives the same, bit for bit
        tmp_angular_deviations = UNWRITTEN
        tmp_perm = UNWRITTEN_INT
        call detect_angle_outliers_expert(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, &
                                          expert_directions, expert_dispersions, expert_counts, expert_status, &
                                          expert_relative, expert_threshold, expert_is_outlier, expert_gene_status, &
                                          tmp_angular_deviations, tmp_perm, quantile_level=level, ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect expert: ierr")
        call assert_equal_array_real(expert_relative, relative, n_genes, 0.0_real64, "detect expert: relative")
        call assert_equal_real(expert_threshold, threshold, 0.0_real64, "detect expert: threshold")
        call assert_equal_array_logical(expert_is_outlier, is_outlier, n_genes, "detect expert: flags")
        call assert_equal_array_int(expert_gene_status, gene_status, n_genes, "detect expert: gene status")
        call assert_equal_array_int(expert_status, status, n_families, "detect expert: status")
        call assert_equal_array_int(expert_counts, member_counts, n_families, "detect expert: counts")
        call assert_equal_array_real(expert_directions, family_directions, n_axes*n_families, 0.0_real64, &
                                     "detect expert: directions")
        call assert_equal_array_real(expert_dispersions, angular_dispersions, n_families, 0.0_real64, &
                                     "detect expert: dispersions")
        call assert_equal_array_real(tmp_angular_deviations(1:4), four_angles_pi_over_4, 4, TOL_ULP, &
                                     "detect expert: the work array held the angles")

        ! and the same as the steps, called one by one
        call compute_family_direction(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, step_directions, &
                                      step_dispersions, step_counts, step_status, ierr=ierr)
        call compute_angular_deviations(n_axes, n_genes, n_families, expression_vectors, step_directions, gene_to_fam, &
                                        step_deviations, ierr=ierr)
        call compute_relative_angular_deviations(n_genes, n_families, step_deviations, step_dispersions, gene_to_fam, &
                                                 step_relative, ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect steps: ierr")
        call assert_equal_array_real(step_directions, family_directions, n_axes*n_families, 0.0_real64, &
                                     "detect: directions as the steps give them")
        call assert_equal_array_real(step_dispersions, angular_dispersions, n_families, 0.0_real64, &
                                     "detect: dispersions as the steps give them")
        call assert_equal_array_int(step_counts, member_counts, n_families, "detect: counts as the steps give them")
        call assert_equal_array_int(step_status, status, n_families, "detect: status as the steps give it")
        call assert_equal_array_real(step_deviations, tmp_angular_deviations, n_genes, 0.0_real64, &
                                     "detect: angles as the steps give them")
        call assert_equal_array_real(step_relative, relative, n_genes, 0.0_real64, &
                                     "detect: relative deviations as the steps give them")

        ! the default level is 0.95
        call detect_angle_outliers(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                   angular_dispersions, member_counts, status, relative, threshold, is_outlier, &
                                   gene_status, ierr=ierr)
        call compute_angle_outlier_threshold(n_genes, relative, expert_threshold, quantile_level=0.95_real64, ierr=ierr)
        call assert_equal_real(threshold, expert_threshold, 0.0_real64, "detect: the default level is 0.95")
    end subroutine test_detect_angle_outliers

    !> No family has statistics: the threshold is huge and nothing is flagged, and nothing aborts.
    subroutine test_detect_angle_outliers_no_family_has_statistics()
        integer(int32), parameter :: n_axes = 2, n_genes = 4, n_families = 2
        real(real64), parameter :: all_sentinels(n_genes) = RELATIVE_SENTINEL
        real(real64) :: expression_vectors(n_axes, n_genes)
        integer(int32) :: gene_to_fam(n_genes)
        real(real64) :: family_directions(n_axes, n_families), angular_dispersions(n_families)
        real(real64) :: relative(n_genes), threshold
        integer(int32) :: member_counts(n_families), status(n_families), gene_status(n_genes), ierr
        logical(c_bool) :: is_outlier(n_genes)

        ! two families of two members each
        expression_vectors = reshape([1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, &
                                      1.0_real64, 1.0_real64, 2.0_real64, 1.0_real64], [n_axes, n_genes])
        gene_to_fam = [1, 1, 2, 2]
        relative = UNWRITTEN
        threshold = UNWRITTEN
        is_outlier = .true.

        call detect_angle_outliers(n_axes, n_genes, n_families, expression_vectors, gene_to_fam, family_directions, &
                                   angular_dispersions, member_counts, status, relative, threshold, is_outlier, &
                                   gene_status, ierr=ierr)

        call assert_err(ierr, ERR_OK, "no statistics: ierr")
        call assert_true(all(status == STAT_TOO_FEW_MEMBERS), "no statistics: every family too small")
        call assert_true(all(gene_status == STAT_TOO_FEW_MEMBERS), "no statistics: every gene reports its family")
        call assert_equal_array_real(relative, all_sentinels, n_genes, 0.0_real64, &
                                     "no statistics: all relative deviations are sentinels")
        call assert_equal_real(threshold, huge(1.0_real64), 0.0_real64, "no statistics: threshold huge")
        call assert_false(any(is_outlier), "no statistics: nothing flagged")
    end subroutine test_detect_angle_outliers_no_family_has_statistics

    subroutine test_validation_detect_angle_outliers()
        integer(int32), parameter :: fam_above_n_families(3) = [1, 2, 1], fam_below_1(3) = [1, -1, 1]
        real(real64) :: expression_vectors(2, 3), bad(2, 3), directions(2, 1), dispersions(1), relative(3), threshold
        real(real64) :: tmp_deviations(3)
        integer(int32) :: gene_to_fam(3), counts(1), status(1), gene_status(3), tmp_perm(3), ierr
        logical(c_bool) :: is_outlier(3)

        expression_vectors = reshape([1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, 1.0_real64], [2, 3])
        gene_to_fam = [1, 1, 1]

        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect: valid input")
        call detect_angle_outliers(0, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "detect: n_axes 0", 1)
        call detect_angle_outliers(2, 0, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "detect: n_genes 0", 2)
        call detect_angle_outliers(2, 3, 0, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "detect: n_families 0", 3)
        bad = expression_vectors
        bad(1, 3) = NAN_VALUE
        call detect_angle_outliers(2, 3, 1, bad, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect: NaN expression", 4)
        bad(1, 3) = INF_VALUE
        call detect_angle_outliers(2, 3, 1, bad, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect: infinite expression", 4)
        call detect_angle_outliers(2, 3, 1, expression_vectors, fam_above_n_families, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect: gene_to_fam above n_families", 5)
        call detect_angle_outliers(2, 3, 1, expression_vectors, fam_below_1, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect: gene_to_fam below 1", 5)
        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, quantile_level=95.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect: level 95 above 1", 14)
        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, quantile_level=-0.5_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect: level below 0", 14)
        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, min_angular_dispersion=-1.0_real64, &
                                   ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect: negative min", 15)
        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, max_angular_dispersion=NAN_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect: NaN max", 16)
        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, max_angular_dispersion=MAX_DISPERSION_LIMIT, &
                                   ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect: max at the limit 5")
        call detect_angle_outliers(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, &
                                   max_angular_dispersion=nearest(MAX_DISPERSION_LIMIT, 1.0_real64), ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect: max above the limit 5", 16)

        ! the expert tier numbers its two work arrays, so the optionals move by two
        call detect_angle_outliers_expert(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, &
                                          status, relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                          ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect expert: valid input")
        call detect_angle_outliers_expert(2, 3, 1, bad, gene_to_fam, directions, dispersions, counts, &
                                          status, relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                          ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect expert: infinite expression", 4)
        call detect_angle_outliers_expert(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, &
                                          status, relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                          quantile_level=2.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect expert: level above 1", 16)
        call detect_angle_outliers_expert(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, &
                                          status, relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                          min_angular_dispersion=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect expert: negative min", 17)
        call detect_angle_outliers_expert(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, &
                                          status, relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                          max_angular_dispersion=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect expert: negative max", 18)
        call detect_angle_outliers_expert(2, 3, 1, expression_vectors, gene_to_fam, directions, dispersions, counts, &
                                          status, relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                          max_angular_dispersion=nearest(MAX_DISPERSION_LIMIT, 1.0_real64), ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect expert: max above the limit 5", 18)
    end subroutine test_validation_detect_angle_outliers

    !> The status codes are distinct from each other, none is zero -- the "nothing to report"
    !| status -- and none carries an argument position.
    subroutine test_status_codes_are_distinct_statuses()
        integer(int32), parameter :: codes(5) = [STAT_NO_STABLE_DIRECTION, STAT_NO_ANGULAR_VARIATION, &
                                                 STAT_TOO_FEW_MEMBERS, STAT_NO_FAMILY, STAT_ZERO_VECTOR]
        integer(int32) :: i_code, j_code

        do i_code = 1, size(codes)
            call assert_not_equal_int(codes(i_code), ERR_OK, "status code is not zero")
            call assert_equal_int(get_err_code(codes(i_code)), codes(i_code), "status code carries no argument position")
            do j_code = i_code + 1, size(codes)
                call assert_not_equal_int(codes(i_code), codes(j_code), "status codes distinct")
            end do
        end do
    end subroutine test_status_codes_are_distinct_statuses

    !> A vector made only of subnormal numbers is not the zero vector: three copies of
    !| (0, 0, -1e-310, 0, 0, 0) and (1, ..., 6) make a family of four, and against e1 each copy is
    !| at pi/2. Where the build reads subnormal inputs as zero, the copies are zero vectors instead:
    !| one member, too few, no angle, STAT_ZERO_VECTOR. Either way every result is finite (the
    !| vector once gave NaN with ifx's fast floating-point model). Where the underflow mode can be
    !| switched, both modes are tried, and the mode is restored after.
    subroutine test_subnormal_vector_in_both_underflow_modes()
        logical :: gradual_at_start
        integer :: i_mode

        call ieee_get_underflow_mode(gradual_at_start)
        do i_mode = 1, 2
            if (ieee_support_underflow_control(1.0_real64)) then
                call ieee_set_underflow_mode(i_mode == 1)
            else if (i_mode == 2) then
                exit  ! the mode cannot be switched: the build's own mode was tried once
            end if
            call check_subnormal_vector()
        end do
        if (ieee_support_underflow_control(1.0_real64)) call ieee_set_underflow_mode(gradual_at_start)
    end subroutine test_subnormal_vector_in_both_underflow_modes

    subroutine check_subnormal_vector()
        real(real64), parameter :: three_right_angles(3) = PI/2, three_sentinels(3) = ANGULAR_DEVIATIONS_SENTINEL
        integer(int32), parameter :: three_ok(3) = ERR_OK, three_zero_vectors(3) = STAT_ZERO_VECTOR
        real(real64) :: vectors(6, 4), directions(6, 1), dispersions(1), deviations(4), relative(4), threshold
        integer(int32) :: gene_to_fam(4), counts(1), status(1), gene_status(4), ierr
        logical(c_bool) :: is_outlier(4)
        logical :: gradual, subnormals_read
        character(len=:), allocatable :: label

        call ieee_get_underflow_mode(gradual)
        subnormals_read = reads_subnormal_inputs()
        if (gradual) then
            label = "subnormal vector, gradual underflow"
        else
            label = "subnormal vector, flush to zero"
        end if
        if (.not. subnormals_read) label = label//", subnormals read as 0"
        label = label//": "
        vectors = 0.0_real64
        vectors(3, 1:3) = -1.0e-310_real64
        vectors(:, 4) = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64]
        gene_to_fam = 1

        call compute_family_direction(6, 4, 1, vectors, gene_to_fam, directions, dispersions, counts, status, ierr=ierr)
        call assert_err(ierr, ERR_OK, label//"ierr")
        if (subnormals_read) then
            call assert_equal_int(counts(1), 4, label//"counted as members")
            call assert_equal_int(status(1), ERR_OK, label//"family status")
        else
            call assert_equal_int(counts(1), 1, label//"not counted as members")
            call assert_equal_int(status(1), STAT_TOO_FEW_MEMBERS, label//"too few members")
        end if
        call assert_all_finite(directions, 6, label//"direction")
        call assert_all_finite(dispersions, 1, label//"dispersion")

        ! against e1: (0, 0, -1, 0, 0, 0) is orthogonal, 2 atan2(sqrt 2, sqrt 2) = pi/2
        directions(:, 1) = [1.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64]
        call compute_angular_deviations(6, 4, 1, vectors, directions, gene_to_fam, deviations, ierr=ierr)
        if (subnormals_read) then
            call assert_equal_array_real(deviations(1:3), three_right_angles, 3, TOL_ULP, label//"angle pi/2")
        else
            call assert_equal_array_real(deviations(1:3), three_sentinels, 3, 0.0_real64, label//"no angle")
        end if
        call assert_all_finite(deviations, 4, label//"angles")

        call detect_angle_outliers(6, 4, 1, vectors, gene_to_fam, directions, dispersions, counts, status, relative, &
                                   threshold, is_outlier, gene_status, ierr=ierr)
        if (subnormals_read) then
            call assert_equal_array_int(gene_status(1:3), three_ok, 3, label//"gene status")
        else
            call assert_equal_array_int(gene_status(1:3), three_zero_vectors, 3, label//"gene status")
        end if
        call assert_all_finite(relative, 4, label//"relative deviations")
    end subroutine check_subnormal_vector

    !> With the default minimum (0), a family of identical members still has no angular
    !| variation: its genes report it and none is flagged, while a usable family beside it is ranked.
    subroutine test_detect_identical_family_default_min()
        integer(int32), parameter :: n_genes = 6
        integer(int32), parameter :: expected_status(2) = [STAT_NO_ANGULAR_VARIATION, ERR_OK]
        integer(int32), parameter :: three_no_variation(3) = STAT_NO_ANGULAR_VARIATION, three_ok(3) = ERR_OK
        real(real64) :: vectors(2, n_genes), directions(2, 2), dispersions(2), relative(n_genes), threshold
        integer(int32) :: gene_to_fam(n_genes), counts(2), status(2), gene_status(n_genes), ierr
        logical(c_bool) :: is_outlier(n_genes)

        ! family 1: (2, 5) three times; family 2: e1, (1, 1), e2 (see test_detect_angle_outliers)
        vectors = reshape([2.0_real64, 5.0_real64, 2.0_real64, 5.0_real64, 2.0_real64, 5.0_real64, &
                           1.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, 0.0_real64, 1.0_real64], [2, n_genes])
        gene_to_fam = [1, 1, 1, 2, 2, 2]
        is_outlier = .true.
        call detect_angle_outliers(2, n_genes, 2, vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "identical family, default min: ierr")
        call assert_equal_array_int(status, expected_status, 2, "identical family, default min: status")
        call assert_equal_array_int(gene_status(1:3), three_no_variation, 3, "identical family, default min: gene status")
        call assert_false(any(is_outlier(1:3)), "identical family, default min: none flagged")
        call assert_equal_array_int(gene_status(4:6), three_ok, 3, &
                                    "identical family, default min: the other family ranked")
    end subroutine test_detect_identical_family_default_min

    !> 999 identical genes and one 0.3 rad off: sigma is 9.45e-3, which a minimum of 0.01 used
    !| to reject, so the clear outlier was never flagged. With the default minimum of 0 it is.
    subroutine test_detect_999_plus_1_not_masked()
        integer(int32), parameter :: n_genes = 1000
        real(real64), parameter :: a = 0.3_real64
        real(real64) :: vectors(2, n_genes), directions(2, 1), dispersions(1), relative(n_genes), threshold
        real(real64) :: phi, sigma
        integer(int32) :: gene_to_fam(n_genes), counts(1), status(1), gene_status(n_genes), ierr
        logical(c_bool) :: is_outlier(n_genes)

        vectors(1, :) = 1.0_real64
        vectors(2, :) = 0.0_real64
        vectors(:, n_genes) = [cos(a), sin(a)]
        gene_to_fam = 1
        ! see test_single_deviating_member: sigma = 9.45e-3
        phi = atan2(sin(a), real(n_genes - 1, real64) + cos(a))
        sigma = sqrt(-2.0_real64*log((real(n_genes - 1, real64)*cos(phi) + cos(a - phi))/real(n_genes, real64)))

        call detect_angle_outliers(2, n_genes, 1, vectors, gene_to_fam, directions, dispersions, counts, status, &
                                   relative, threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "999 + 1: ierr")
        call assert_equal_int(status(1), ERR_OK, "999 + 1: family accepted by the default minimum")
        call assert_in_range_real(sigma, 9.4e-3_real64, 9.5e-3_real64, "999 + 1: the hand-derived sigma is 9.45e-3")
        call assert_equal_real(dispersions(1)/sigma, 1.0_real64, 1.0e-9_real64, "999 + 1: sigma")
        ! the 999 identical genes tie at the threshold, so only the outlier lies above it
        call assert_true(is_outlier(n_genes), "999 + 1: the outlier is flagged")
        call assert_equal_int(count(is_outlier), 1, "999 + 1: only the outlier is flagged")
    end subroutine test_detect_999_plus_1_not_masked
end module mod_test_detect_angle_outliers

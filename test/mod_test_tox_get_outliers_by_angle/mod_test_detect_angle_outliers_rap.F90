!> The `detect_angle_outliers_rap` cases: the RAP pipeline end to end across the +-pi cut,
!| against the expert tier and the steps called one by one, and every input check.
module mod_test_detect_angle_outliers_rap
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_math_impl, only: PI
    use tox_get_outliers_by_angle, only: compute_family_direction_rap, compute_angular_deviations_rap, &
                                         compute_relative_angular_deviations, detect_angle_outliers_rap, &
                                         detect_angle_outliers_rap_expert
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_CHAIN, NAN_VALUE, INF_VALUE, UNWRITTEN, UNWRITTEN_INT, &
                                                          RELATIVE_SENTINEL, FAMILY_MEAN_ANGLE_SENTINEL, &
                                                          MAX_DISPERSION_LIMIT
    implicit none
    private
    public :: get_all_tests_detect_angle_outliers_rap

contains

    !> Every case of `detect_angle_outliers_rap`.
    function get_all_tests_detect_angle_outliers_rap() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(2))
        all_tests(1) = test_case("test_detect_angle_outliers_rap", test_detect_angle_outliers_rap)
        all_tests(2) = test_case("test_validation_detect_angle_outliers_rap", test_validation_detect_angle_outliers_rap)
    end function get_all_tests_detect_angle_outliers_rap

    !> The RAP pipeline end to end, across the +-pi cut, with the expert tier and every output of the
    !| steps called one by one.
    subroutine test_detect_angle_outliers_rap()
        integer(int32), parameter :: n_genes = 10, n_families = 3
        integer(int32), parameter :: expected_counts(n_families) = [4, 3, 2]
        integer(int32), parameter :: expected_status(n_families) = [ERR_OK, ERR_OK, STAT_TOO_FEW_MEMBERS]
        integer(int32), parameter :: expected_gene_status(n_genes) = [ERR_OK, ERR_OK, ERR_OK, ERR_OK, ERR_OK, ERR_OK, ERR_OK, &
                                                                      STAT_TOO_FEW_MEMBERS, STAT_TOO_FEW_MEMBERS, STAT_NO_FAMILY]
        real(real64) :: signed_angles(n_genes), family_mean_angles(n_families), angular_dispersions(n_families)
        real(real64) :: relative(n_genes), threshold
        integer(int32) :: gene_to_fam(n_genes), member_counts(n_families), status(n_families), gene_status(n_genes)
        integer(int32) :: ierr
        logical(c_bool) :: is_outlier(n_genes), expected_outlier(n_genes)
        real(real64) :: expert_means(n_families), expert_dispersions(n_families), expert_relative(n_genes)
        real(real64) :: expert_threshold, tmp_angular_deviations(n_genes)
        integer(int32) :: expert_counts(n_families), expert_status(n_families), expert_gene_status(n_genes)
        integer(int32) :: tmp_perm(n_genes)
        logical(c_bool) :: expert_is_outlier(n_genes)
        real(real64) :: step_means(n_families), step_dispersions(n_families), step_deviations(n_genes)
        real(real64) :: step_relative(n_genes)
        integer(int32) :: step_counts(n_families), step_status(n_families)
        real(real64) :: level, sigma_family_2, relative_family_1, relative_family_2, expected_relative(n_genes)

        ! family 1, genes 1-4: 0, pi/2, 0, pi/2 -- mean pi/4, sigma sqrt(ln 2), each deviation
        !   pi/4, relative (pi/4)/sqrt(ln 2) = 0.9433
        ! family 2, genes 5-7: pi, -pi + 0.2, pi - 0.2 -- mean pi, sigma = 0.1633 (see
        !   test_family_direction_rap_exact); deviations 0, 0.2, 0.2 (around the circle, not
        !   2 pi - 0.2), relative 0, 1.2247, 1.2247
        ! family 3, genes 8-9: too few; gene 10: no family
        signed_angles = [0.0_real64, PI/2, 0.0_real64, PI/2, PI, -PI + 0.2_real64, PI - 0.2_real64, &
                         1.0_real64, 2.0_real64, 3.0_real64]
        gene_to_fam = [1, 1, 1, 1, 2, 2, 2, 3, 3, 0]
        sigma_family_2 = sqrt(-2.0_real64*log((1.0_real64 + 2.0_real64*cos(0.2_real64))/3.0_real64))
        relative_family_1 = (PI/4)/sqrt(log(2.0_real64))
        relative_family_2 = 0.2_real64/sigma_family_2

        ! 7 values: 0, 0.9433 (4x), 1.2247 (2x): level 0.75 puts the threshold halfway between
        ! 0.9433 and 1.2247, so exactly the two largest are flagged (see test_detect_angle_outliers)
        level = 0.75_real64
        expected_outlier = .false.
        expected_outlier([6, 7]) = .true.

        family_mean_angles = UNWRITTEN
        angular_dispersions = UNWRITTEN
        member_counts = UNWRITTEN_INT
        status = UNWRITTEN_INT
        relative = UNWRITTEN
        threshold = UNWRITTEN
        is_outlier = .true.
        gene_status = UNWRITTEN_INT

        call detect_angle_outliers_rap(n_genes, n_families, signed_angles, gene_to_fam, family_mean_angles, &
                                       angular_dispersions, member_counts, status, relative, threshold, is_outlier, &
                                       gene_status, quantile_level=level, ierr=ierr)

        call assert_err(ierr, ERR_OK, "detect rap: ierr")
        call assert_equal_array_int(member_counts, expected_counts, n_families, "detect rap: member counts")
        call assert_equal_array_int(status, expected_status, n_families, "detect rap: status")
        call assert_equal_array_int(gene_status, expected_gene_status, n_genes, "detect rap: gene status")
        call assert_equal_real(family_mean_angles(3), FAMILY_MEAN_ANGLE_SENTINEL, 0.0_real64, &
                               "detect rap: too small family has the mean sentinel")
        ! family 1 at (pi/4)/sqrt(ln 2); the gene at pi deviates by 0 and the two across the cut by
        ! 0.2; the sentinel where the gene status is not 0
        expected_relative = RELATIVE_SENTINEL
        expected_relative(1:4) = relative_family_1
        expected_relative(5) = 0.0_real64
        expected_relative(6:7) = relative_family_2
        call assert_equal_array_real(relative, expected_relative, n_genes, TOL_CHAIN, "detect rap: relative deviations")
        call assert_equal_array_logical(is_outlier, expected_outlier, n_genes, "detect rap: exactly the two largest")

        tmp_angular_deviations = UNWRITTEN
        tmp_perm = UNWRITTEN_INT
        call detect_angle_outliers_rap_expert(n_genes, n_families, signed_angles, gene_to_fam, expert_means, &
                                              expert_dispersions, expert_counts, expert_status, expert_relative, &
                                              expert_threshold, expert_is_outlier, expert_gene_status, &
                                              tmp_angular_deviations, tmp_perm, quantile_level=level, ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect rap expert: ierr")
        call assert_equal_array_real(expert_relative, relative, n_genes, 0.0_real64, "detect rap expert: relative")
        call assert_equal_real(expert_threshold, threshold, 0.0_real64, "detect rap expert: threshold")
        call assert_equal_array_logical(expert_is_outlier, is_outlier, n_genes, "detect rap expert: flags")
        call assert_equal_array_int(expert_gene_status, gene_status, n_genes, "detect rap expert: gene status")
        call assert_equal_array_int(expert_status, status, n_families, "detect rap expert: status")
        call assert_equal_array_int(expert_counts, member_counts, n_families, "detect rap expert: counts")
        call assert_equal_array_real(expert_means, family_mean_angles, n_families, 0.0_real64, "detect rap expert: means")
        call assert_equal_array_real(expert_dispersions, angular_dispersions, n_families, 0.0_real64, &
                                     "detect rap expert: dispersions")

        call compute_family_direction_rap(n_genes, n_families, signed_angles, gene_to_fam, step_means, step_dispersions, &
                                          step_counts, step_status, ierr=ierr)
        call compute_angular_deviations_rap(n_genes, n_families, signed_angles, step_means, gene_to_fam, &
                                            step_deviations, ierr=ierr)
        call compute_relative_angular_deviations(n_genes, n_families, step_deviations, step_dispersions, gene_to_fam, &
                                                 step_relative, ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect rap steps: ierr")
        call assert_equal_array_real(step_means, family_mean_angles, n_families, 0.0_real64, &
                                     "detect rap: means as the steps give them")
        call assert_equal_array_real(step_dispersions, angular_dispersions, n_families, 0.0_real64, &
                                     "detect rap: dispersions as the steps give them")
        call assert_equal_array_int(step_counts, member_counts, n_families, "detect rap: counts as the steps give them")
        call assert_equal_array_int(step_status, status, n_families, "detect rap: status as the steps give it")
        call assert_equal_array_real(step_deviations, tmp_angular_deviations, n_genes, 0.0_real64, &
                                     "detect rap: deviations as the steps give them")
        call assert_equal_array_real(step_relative, relative, n_genes, 0.0_real64, &
                                     "detect rap: relative deviations as the steps give them")
    end subroutine test_detect_angle_outliers_rap

    subroutine test_validation_detect_angle_outliers_rap()
        real(real64), parameter :: angle_minus_pi(3) = [0.1_real64, -PI, 0.3_real64]
        real(real64), parameter :: angle_above_pi(3) = [0.1_real64, 4.0_real64, 0.3_real64]
        real(real64), parameter :: angle_nan(3) = [0.1_real64, NAN_VALUE, 0.3_real64]
        integer(int32), parameter :: fam_above_n_families(3) = [1, 2, 1], fam_below_1(3) = [1, -5, 1]
        real(real64) :: signed_angles(3), means(1), dispersions(1), relative(3), threshold, tmp_deviations(3)
        integer(int32) :: gene_to_fam(3), counts(1), status(1), gene_status(3), tmp_perm(3), ierr
        logical(c_bool) :: is_outlier(3)

        signed_angles = [0.1_real64, 0.2_real64, PI]
        gene_to_fam = [1, 1, 1]

        call detect_angle_outliers_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect rap: valid input")
        call detect_angle_outliers_rap(0, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "detect rap: n_genes 0", 1)
        call detect_angle_outliers_rap(3, 0, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "detect rap: n_families 0", 2)
        call detect_angle_outliers_rap(3, 1, angle_minus_pi, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: angle -pi", 3)
        call detect_angle_outliers_rap(3, 1, angle_above_pi, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: angle above pi", 3)
        call detect_angle_outliers_rap(3, 1, angle_nan, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect rap: NaN angle", 3)
        call detect_angle_outliers_rap(3, 1, signed_angles, fam_above_n_families, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: gene_to_fam above n_families", 4)
        call detect_angle_outliers_rap(3, 1, signed_angles, fam_below_1, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: gene_to_fam below 1", 4)
        call detect_angle_outliers_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, quantile_level=95.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: level 95 above 1", 13)
        call detect_angle_outliers_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, min_angular_dispersion=NAN_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect rap: NaN min", 14)
        call detect_angle_outliers_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, max_angular_dispersion=-0.1_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: negative max", 15)
        call detect_angle_outliers_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, max_angular_dispersion=MAX_DISPERSION_LIMIT, &
                                       ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect rap: max at the limit 5")
        call detect_angle_outliers_rap(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, relative, &
                                       threshold, is_outlier, gene_status, &
                                       max_angular_dispersion=nearest(MAX_DISPERSION_LIMIT, 1.0_real64), ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap: max above the limit 5", 15)

        call detect_angle_outliers_rap_expert(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                              relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                              ierr=ierr)
        call assert_err(ierr, ERR_OK, "detect rap expert: valid input")
        call detect_angle_outliers_rap_expert(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                              relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                              quantile_level=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap expert: level below 0", 15)
        call detect_angle_outliers_rap_expert(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                              relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                              min_angular_dispersion=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap expert: negative min", 16)
        call detect_angle_outliers_rap_expert(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                              relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                              max_angular_dispersion=INF_VALUE, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "detect rap expert: infinite max", 17)
        call detect_angle_outliers_rap_expert(3, 1, signed_angles, gene_to_fam, means, dispersions, counts, status, &
                                              relative, threshold, is_outlier, gene_status, tmp_deviations, tmp_perm, &
                                              max_angular_dispersion=nearest(MAX_DISPERSION_LIMIT, 1.0_real64), ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "detect rap expert: max above the limit 5", 17)
    end subroutine test_validation_detect_angle_outliers_rap
end module mod_test_detect_angle_outliers_rap

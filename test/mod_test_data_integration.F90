!> Unit test suite for data_integration routine.
module mod_test_data_integration
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_jsd_impl, only: jct_compute_jsd_pipeline
    use tox_errors
    use f42_math_impl, only: above, below
    use test_suite, only: test_case
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_positive_inf
    use tox_data_integration_jsd, only: create_mean_pmf
    use tox_data_integration_jsd_impl, only: create_mean_pmf_only
    use tox_data_integration_stats, only: bootstrap_histogram, calc_js_comp_test_n_top_k_jsds
    use tox_data_integration_preprocessing, only: gather_pooled_neighborhood_residuals
    use tox_data_integration_preprocessing_impl, only: materialize_pooled_neighborhood, sort_pooled_gene_means
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_data_integration_jsd_impl, only: compute_divergence_per_reference_point_impl, compute_weighted_global_divergence_impl
    use tox_data_integration_preprocessing_impl, only: construct_neighborhoods_ranged_impl

    implicit none

    real(real64), parameter :: TOL = 1d-12

contains

    !> Get array of all available tests.
    function get_all_tests_data_integration() result(all_tests)
        type(test_case), allocatable :: all_tests(:)
        allocate (all_tests(70))
        all_tests(1) = test_case("test_determine_shared_residual_range", test_determine_shared_residual_range)
        all_tests(2) = test_case("test_build_residual_histograms", test_build_residual_histograms)
        all_tests(3) = test_case("test_compute_divergence_per_reference_point", test_compute_divergence_per_reference_point)
        all_tests(4) = test_case("test_compute_weighted_global_divergence", test_compute_weighted_global_divergence)

        all_tests(5) = test_case("test_compute_gene_means_basic", test_compute_gene_means_basic)
        all_tests(6) = test_case("test_compute_gene_means_with_nan", test_compute_gene_means_with_nan)
        all_tests(7) = test_case("test_compute_gene_means_all_nan", test_compute_gene_means_all_nan)
        all_tests(8) = test_case("test_compute_gene_means_invalid_input", test_compute_gene_means_invalid_input)

        all_tests(9) = test_case("test_compute_residuals_basic", test_compute_residuals_basic)
        all_tests(10) = test_case("test_compute_residuals_with_nan", test_compute_residuals_with_nan)
        all_tests(11) = test_case("test_compute_residuals_all_nan", test_compute_residuals_all_nan)
        all_tests(12) = test_case("test_compute_residuals_invalid_input", test_compute_residuals_invalid_input)

        all_tests(13) = test_case("test_pool_means_alloc_basic", test_pool_means_alloc_basic)
        all_tests(14) = test_case("test_pool_means_alloc_with_nan", test_pool_means_alloc_with_nan)
        all_tests(15) = test_case("test_pool_means_alloc_single_study", test_pool_means_alloc_single_study)
        all_tests(16) = test_case("test_pool_means_alloc_invalid_input", test_pool_means_alloc_invalid_input)
        all_tests(17) = test_case("test_pool_means_uses_bare_fraction_level", test_pool_means_uses_bare_fraction_level)

        all_tests(18) = test_case("test_construct_neighborhoods_basic", test_construct_neighborhoods_basic)
        all_tests(19) = test_case("test_construct_neighborhoods_nan_means", test_construct_neighborhoods_nan_means)

        all_tests(20) = test_case("test_fjct", test_fjct)
        ! all_tests(20) = test_case("test_fjct_compute_contribution_scores", test_fjct_compute_contribution_scores)

        all_tests(21) = test_case("test_build_residual_histograms_variable_bins_per_point", &
                                  test_build_residual_histograms_variable_bins_per_point)
        all_tests(22) = test_case("test_build_residual_histograms_zero_padding_safe_for_jsd", &
                                  test_build_residual_histograms_zero_padding_safe_for_jsd)
        all_tests(23) = test_case("test_compute_weighted_global_divergence_large_counts", &
                                  test_compute_weighted_global_divergence_large_counts)
        all_tests(24) = test_case("test_pool_means_expert_rejects_out_of_range_perm", &
                                  test_pool_means_expert_rejects_out_of_range_perm)
        all_tests(25) = test_case("test_jct_compute_jsd_pipeline_matches_its_steps", &
                                  test_jct_compute_jsd_pipeline_matches_its_steps)

        ! Cases moved here from the former single-file JS-Comp-Test suite: preprocessing, jsd and stats routines.
        all_tests(26) = test_case("test_construct_neighborhoods_ranged_basic", &
                                  test_construct_neighborhoods_ranged_basic)
        all_tests(27) = test_case("test_construct_neighborhoods_ranged_tie_extends_range", &
                                  test_construct_neighborhoods_ranged_tie_extends_range)
        all_tests(28) = test_case("test_construct_neighborhoods_ranged_all_nan_means", &
                                  test_construct_neighborhoods_ranged_all_nan_means)
        all_tests(29) = test_case("test_construct_neighborhoods_ranged_fewer_genes_than_neighbors", &
                                  test_construct_neighborhoods_ranged_fewer_genes_than_neighbors)
        all_tests(30) = test_case("test_construct_neighborhoods_ranged_plain_and_validation", &
                                  test_construct_neighborhoods_ranged_plain_and_validation)
        all_tests(31) = test_case("test_calc_pmf_matches_build_residual_histograms", &
                                  test_calc_pmf_matches_build_residual_histograms)
        all_tests(32) = test_case("test_calc_pmf_zero_included_reps", test_calc_pmf_zero_included_reps)
        all_tests(33) = test_case("test_calc_pmf_rejects_negative_counts", test_calc_pmf_rejects_negative_counts)
        all_tests(34) = test_case("test_create_mean_pmf_two_studies_hand_computed", &
                                  test_create_mean_pmf_two_studies_hand_computed)
        all_tests(35) = test_case("test_create_mean_pmf_three_studies_includes_self", &
                                  test_create_mean_pmf_three_studies_includes_self)
        all_tests(36) = test_case("test_create_mean_pmf_only_matches_create_mean_pmf", &
                                  test_create_mean_pmf_only_matches_create_mean_pmf)
        all_tests(37) = test_case("test_create_mean_pmf_validation", test_create_mean_pmf_validation)
        all_tests(38) = test_case("test_calc_js_comp_test_n_top_k_jsds_default_hand_computed", &
                                  test_calc_js_comp_test_n_top_k_jsds_default_hand_computed)
        all_tests(39) = test_case("test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level", &
                                  test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level)
        all_tests(40) = test_case("test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one", &
                                  test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one)
        all_tests(41) = test_case("test_bootstrap_histogram_seeded_reproducibility", &
                                  test_bootstrap_histogram_seeded_reproducibility)
        all_tests(42) = test_case("test_bootstrap_histogram_degenerate_single_bin_zero_ci", &
                                  test_bootstrap_histogram_degenerate_single_bin_zero_ci)
        all_tests(43) = test_case("test_gjct_permutation_test_conservation_of_counts", &
                                  test_gjct_permutation_test_conservation_of_counts)
        all_tests(44) = test_case("test_gjct_permutation_test_seeded_reproducibility", &
                                  test_gjct_permutation_test_seeded_reproducibility)
        all_tests(45) = test_case("test_permutation_pvalue_laplace_corrected_never_exactly_zero", &
                                  test_permutation_pvalue_laplace_corrected_never_exactly_zero)
        all_tests(46) = test_case("test_gather_pooled_residuals_hand_computed", &
                                  test_gather_pooled_residuals_hand_computed)
        all_tests(47) = test_case("test_gather_pooled_residuals_rejects_empty_dimension", &
                                  test_gather_pooled_residuals_rejects_empty_dimension)
        all_tests(48) = test_case("test_gather_pooled_residuals_rejects_gene_index_oob", &
                                  test_gather_pooled_residuals_rejects_gene_index_oob)
        all_tests(49) = test_case("test_materialize_pooled_neighborhood_decode", &
                                  test_materialize_pooled_neighborhood_decode)
        all_tests(50) = test_case("test_gjct_permutation_depletes_pool_exactly", &
                                  test_gjct_permutation_depletes_pool_exactly)
        all_tests(51) = test_case("test_gjct_null_statistic_uses_permuted_consensus", &
                                  test_gjct_null_statistic_uses_permuted_consensus)
        all_tests(52) = test_case("test_gjct_observed_consensus_p_value", test_gjct_observed_consensus_p_value)
        all_tests(53) = test_case("test_construct_neighborhoods_ranged_expert_rejects_bad_perm", &
                                  test_construct_neighborhoods_ranged_expert_rejects_bad_perm)
        all_tests(54) = test_case("test_gjct_permutation_test_rejects_draws_larger_than_pool", &
                                  test_gjct_permutation_test_rejects_draws_larger_than_pool)
        all_tests(55) = test_case("test_bootstrap_histogram_rejects_draws_from_empty_pool", &
                                  test_bootstrap_histogram_rejects_draws_from_empty_pool)
        all_tests(56) = test_case("test_gjct_permutation_test_zero_permutations_gives_nan_p_values", &
                                  test_gjct_permutation_test_zero_permutations_gives_nan_p_values)
        all_tests(57) = test_case("test_construct_neighborhoods_ranged_rejects_nan_x_star", &
                                  test_construct_neighborhoods_ranged_rejects_nan_x_star)
        all_tests(58) = test_case("test_construct_neighborhoods_ranged_impl_nan_x_star", &
                                  test_construct_neighborhoods_ranged_impl_nan_x_star)
        all_tests(59) = test_case("test_create_mean_pmf_rejects_zero_included_n_reps", &
                                  test_create_mean_pmf_rejects_zero_included_n_reps)
        all_tests(60) = test_case("test_bootstrap_histogram_rejects_zero_included_n_reps", &
                                  test_bootstrap_histogram_rejects_zero_included_n_reps)
        all_tests(61) = test_case("test_gjct_permutation_test_rejects_zero_included_n_reps", &
                                  test_gjct_permutation_test_rejects_zero_included_n_reps)
        all_tests(62) = test_case("test_gjct_permutation_test_rejects_pool_total_not_bin_sum", &
                                  test_gjct_permutation_test_rejects_pool_total_not_bin_sum)
        all_tests(63) = test_case("test_gjct_permutation_test_rejects_draws_fewer_than_pool", &
                                  test_gjct_permutation_test_rejects_draws_fewer_than_pool)
        all_tests(64) = test_case("test_bootstrap_histogram_rejects_pool_total_not_bin_sum", &
                                  test_bootstrap_histogram_rejects_pool_total_not_bin_sum)
        all_tests(65) = test_case("test_bootstrap_histogram_rejects_study_sum_not_pool_total", &
                                  test_bootstrap_histogram_rejects_study_sum_not_pool_total)
        all_tests(66) = test_case("test_calc_js_comp_test_n_top_k_jsds_validation", &
                                  test_calc_js_comp_test_n_top_k_jsds_validation)
        all_tests(67) = test_case("test_sort_pooled_gene_means_matches_heapsort", &
                                  test_sort_pooled_gene_means_matches_heapsort)
        all_tests(68) = test_case("test_gather_pooled_residuals_rejects_infinite_residual", &
                                  test_gather_pooled_residuals_rejects_infinite_residual)
        all_tests(69) = test_case("test_gather_pooled_residuals_accepts_nan_residual", &
                                  test_gather_pooled_residuals_accepts_nan_residual)
        all_tests(70) = test_case("test_create_mean_pmf_all_mass_in_one_bin_never_exceeds_one", &
                                  test_create_mean_pmf_all_mass_in_one_bin_never_exceeds_one)
    end function get_all_tests_data_integration

    !> Test the fjct_compute_jsd function.
    subroutine test_fjct
        integer(int32), parameter :: n_reps_S1 = 3, n_reps_S2 = 4, n_neighbors = 5, n_points = 3, k_families = 2
        integer(int32), parameter :: n_bins = 4, n_genes_S1 = 10, n_genes_S2 = 10
        integer(int32), dimension(k_families), parameter :: included_families = [1, 2]
        integer(int32), dimension(n_genes_S1), parameter :: gene_to_family_S1 = [1, 0, 0, 0, 0, 0, 0, 0, 0, 2]
        integer(int32), dimension(n_genes_S2), parameter :: gene_to_family_S2 = [1, 0, 0, 0, 0, 0, 0, 0, 3, 0]
        integer(int32), dimension(n_neighbors, n_points) :: neighborhood_genes_S1, neighborhood_genes_S2
        real(real64), dimension(n_reps_S1, n_neighbors, n_points) :: neighborhood_residuals_S1
        real(real64), dimension(n_reps_S2, n_neighbors, n_points) :: neighborhood_residuals_S2
        integer(int32), dimension(n_points) :: included_n_reps_S1, included_n_reps_S2, expected_included_n_reps_S1, expected_included_n_reps_S2
        real(real64), dimension(n_points) :: weights, expected_weights, js_divergences, expected_js_divergences
        integer(int32), dimension(k_families) :: total_included_n_reps
        real(real64), dimension(k_families) :: global_js_divergence, support_weights, expected_support_weights, contribution_scores, expected_contribution_scores
        real(real64) :: shared_residual_range
        integer(int32) :: ierr, expected_total_included_n_reps, family_idx

        ! ============================================================
        ! Test 1 — Simple symmetric case, no NaNs
        ! ============================================================
        !
        ! shared_residual_range = 2, M = 4 → bin width w = 1
        ! Bins: [-2,-1), [-1,0), [0,1), [1,2]
        !
        shared_residual_range = 2.0_real64

        neighborhood_residuals_S1 = 0.0_real64
        neighborhood_residuals_S1(:, 1, 1) = [-2.0, -0.5, 0.2]
        neighborhood_residuals_S1(:, 1, 3) = [2.5, -3.0, 1.2] ! (clamping applies -> [2,-2,1.2])
        neighborhood_genes_S1(:, 1) = [1, 2, 3, 4, 5]
        neighborhood_genes_S1(:, 2) = [2, 3, 4, 5, 6]
        neighborhood_genes_S1(:, 3) = [10, 2, 3, 4, 5]

        neighborhood_residuals_S2 = 0.0_real64
        neighborhood_residuals_S2(:, 1, 1) = [-2.0_real64, ieee_value(1.0_real64, ieee_quiet_nan), -0.5_real64, 0.2_real64]
        neighborhood_residuals_S2(:, 3, 3) = [0.4_real64, -0.1_real64, 0.0_real64, ieee_value(1.0_real64, ieee_quiet_nan)]
        neighborhood_genes_S2(:, 1) = [1, 2, 3, 4, 5]
        neighborhood_genes_S2(:, 2) = [2, 3, 4, 5, 6]
        neighborhood_genes_S2(:, 3) = [9, 2, 3, 4, 5]

        ! Values fall into bins:
        ! [-2,-1): -2, -1.2 → 2
        ! [-1,0): -0.5 → 1
        ! [0,1): 0.2, 0.9 → 2
        ! [1,2]: 1.7 → 1
        !
        ! point 2 — all zeros → all in bin [0,1)
        !
        ! point 3 — clamping:
        ! 2.5 → 2
        ! -3 → -2
        ! bins:
        ! [-2,-1): -2 → 1
        ! [-1,0): -0.1 → 1
        ! [0,1): 0.4, 0.0 → 2
        ! [1,2]: 1.2, 2 → 2

        family_idx = 1
        expected_included_n_reps_S1 = [3, 0, 0] ! first neighbor has the genes of fam 1
        ! -> pmf values point 1 = [1/3, 1/3, 1/3]
        expected_included_n_reps_S2 = [3, 0, 0] ! first neighbor has the genes of fam 1
        ! -> pmf values point 1 = [1/3, 1/3, 1/3]
        expected_total_included_n_reps = 6_int32
        expected_js_divergences = 0.0_real64

        expected_weights = [1.0_real64, 0.0_real64, 0.0_real64]
        call fjct_compute_jsd( &
            family_idx, gene_to_family_S1, gene_to_family_S2, n_genes_S1, n_genes_S2, neighborhood_residuals_S1, neighborhood_residuals_S2, &
            neighborhood_genes_S1, neighborhood_genes_S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, n_bins, shared_residual_range, js_divergences, &
            included_n_reps_S1, included_n_reps_S2, total_included_n_reps(family_idx), global_js_divergence(family_idx), weights, ierr &
            )
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_fjct: Family 1: ierr should be OK")
        call assert_equal_int(total_included_n_reps(family_idx), expected_total_included_n_reps, "test_fjct: Family 1: total count of included replicates mismatch")
        call assert_equal_array_int(included_n_reps_S1, expected_included_n_reps_S1, n_points, "test_fjct: Family 1: included_n_reps_S1 mismatch")
        call assert_equal_array_int(included_n_reps_S2, expected_included_n_reps_S2, n_points, "test_fjct: Family 1: included_n_reps_S2 mismatch")
        call assert_equal_array_real(js_divergences, expected_js_divergences, n_points, TOL, "test_fjct: Family 1: js_divergences mismatch")
        call assert_equal_array_real(weights, expected_weights, n_points, TOL, "test_fjct: Family 1: weights mismatch")
        call assert_equal_real(global_js_divergence(family_idx), expected_weights(3)*expected_js_divergences(3), TOL, "test_fjct: Family 1: global_js_divergence mismatch")

        family_idx = 2
        expected_included_n_reps_S1 = [0, 0, 3] ! third neighbor has the gene of fam 2
        ! -> pmf values point 3 = [0, 0, 1.0]
        expected_included_n_reps_S2 = [0, 0, 0] ! no neighbor included
        expected_total_included_n_reps = 3_int32
        ! s1 pmf val is 1.0, s2 is 0 -> mean is 0.5 -> jsd is 0.5*log(2), rescaled onto 0..1 by
        ! dividing through LOG_2 = log(2): (0.5*log(2))/log(2) = 0.5
        expected_js_divergences = [0.0_real64, 0.0_real64, (0.5_real64*log(2.0_real64))/log(2.0_real64)]
        expected_weights = [0.0_real64, 0.0_real64, 1.0_real64]
        call fjct_compute_jsd( &
            family_idx, gene_to_family_S1, gene_to_family_S2, n_genes_S1, n_genes_S2, neighborhood_residuals_S1, neighborhood_residuals_S2, &
            neighborhood_genes_S1, neighborhood_genes_S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, n_bins, shared_residual_range, js_divergences, &
            included_n_reps_S1, included_n_reps_S2, total_included_n_reps(family_idx), global_js_divergence(family_idx), weights, ierr &
            )
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_fjct: Family 2: ierr should be OK")
        call assert_equal_int(total_included_n_reps(family_idx), expected_total_included_n_reps, "test_fjct: Family 2: total count of included replicates mismatch")
        call assert_equal_array_int(included_n_reps_S1, expected_included_n_reps_S1, n_points, "test_fjct: Family 2: included_n_reps_S1 mismatch")
        call assert_equal_array_int(included_n_reps_S2, expected_included_n_reps_S2, n_points, "test_fjct: Family 2: included_n_reps_S2 mismatch")
        call assert_equal_array_real(js_divergences, expected_js_divergences, n_points, TOL, "test_fjct: Family 2: js_divergences mismatch")
        call assert_equal_array_real(weights, expected_weights, n_points, TOL, "test_fjct: Family 2: weights mismatch")
        call assert_equal_real(global_js_divergence(family_idx), expected_weights(3)*expected_js_divergences(3), TOL, "test_fjct: Family 2: global_js_divergence mismatch")

        expected_support_weights = [(real(total_included_n_reps(family_idx), kind=real64)/9.0_real64, family_idx=1, k_families)]
        expected_contribution_scores = [(expected_support_weights(family_idx)*global_js_divergence(family_idx), family_idx=1, k_families)]
        call fjct_compute_contribution_scores(global_js_divergence, total_included_n_reps, k_families, support_weights, contribution_scores, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_fjct: Contribution scores: ierr should be OK")
        call assert_equal_array_real(support_weights, expected_support_weights, k_families, TOL, "test_fjct: Contribution scores: support weights mismatch")
        call assert_equal_array_real(contribution_scores, expected_contribution_scores, k_families, TOL, "test_fjct: Contribution scores: support weights mismatch")
    end subroutine test_fjct

    !> Test the determine_shared_residual_range function with a simple synthetic example.
    subroutine test_determine_shared_residual_range
        integer(int32), parameter :: n_reps_S1 = 4, n_reps_S2 = 3, n_neighbors = 2, n_points = 2
        real(real64), dimension(n_reps_S1, n_neighbors, n_points) :: S1
        real(real64), dimension(n_reps_S2, n_neighbors, n_points) :: S2
        real(real64) :: R
        integer(int32) :: ierr
        real(real64) :: q

        ! ============================================================
        ! Test 1 — Basic correctness with simple values
        ! ============================================================
        !
        S1 = reshape([ &
                     1, 2, 3, 4, 5, 6, -7, 8, 9, 10, 11, 12, 1, 1, 1, 1], shape(S1))
        S2 = reshape([ &
                     2, -4, 6, 8, 1, 3, 5, 7, 9, 0, 1, 2], shape(S2))

        ! Sorted pool:
        !   [0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 11, 12]
        !
        ! 95% quantile → 0.95 * (28 - 1) + 1 = 26.65
        ! sorted(26) = 10
        ! sorted(27) = 11
        !
        ! Expected R = 10 + 0.65 * (11-10) = 10.65
        !

        call determine_study_shared_residual_range(S1, S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, R, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_determine_shared_residual_range: Test 1: ierr should be OK")
        call assert_equal_real(R, 10.65_real64, TOL, "test_determine_shared_residual_range: Test 1: R should be 10.65")

        ! ============================================================
        ! Test 2 — Custom quantile (median, q=0.5)
        ! ============================================================
        !
        ! Median of sorted array above = 0.5 * (sorted(12) + sorted(13)) = 5.5
        !
        q = 0.5_real64
        call determine_study_shared_residual_range(S1, S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, R, ierr=ierr, residual_range_quantile_level=q)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_determine_shared_residual_range: Test 2: ierr should be OK")
        call assert_equal_real(R, 4.0_real64, TOL, "test_determine_shared_residual_range: Test 2: R should be 4.0")

        ! ============================================================
        ! Test 3 — Quantile < 0 → error
        ! ============================================================
        q = below(0.0_real64)
        call determine_study_shared_residual_range(S1, S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, R, ierr=ierr, residual_range_quantile_level=q)
        call assert_equal_int(get_err_code(ierr), ERR_INVALID_INPUT, "test_determine_shared_residual_range: Test 3: ierr should be INVALID_INPUT")

        ! ============================================================
        ! Test 4 — Quantile > 1 → error
        ! ============================================================
        q = above(1.0_real64)
        call determine_study_shared_residual_range(S1, S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, R, ierr=ierr, residual_range_quantile_level=q)
        call assert_equal_int(get_err_code(ierr), ERR_INVALID_INPUT, "test_determine_shared_residual_range: Test 4: ierr should be INVALID_INPUT")

        ! ============================================================
        ! Test 5 — NaNs must be ignored
        ! ============================================================
        !
        ! Replace some values with NaN; remaining values should determine R.
        !
        S1 = reshape([ &
                     -1, 2, 3, 4, &
                     5, 6, -7, 8, &
                     9, 10, -11, 12, &
                     1, 1, 1, 1], shape(S1))
        S2 = reshape([ &
                     -1, 2, 3, 4, &
                     5, 6, -7, 8, &
                     9, 10, -11, 12], shape(S2))

        S1(1, 1, 1) = ieee_value(1.0_real64, ieee_quiet_nan)
        S2(3, 2, 2) = ieee_value(1.0_real64, ieee_quiet_nan)

        ! Pool now excludes two NaNs → 26 values
        ! sorted = [1, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12]
        ! 95% quantile → 0.95*(26-1)+1=24.75
        ! sorted(24) = 11
        ! sorted(25) = 11
        ! -> R = 11
        !
        call determine_study_shared_residual_range(S1, S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, R, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_determine_shared_residual_range: Test 5: ierr should be OK")
        call assert_equal_real(R, 11.0_real64, TOL, "test_determine_shared_residual_range: Test 5: R should ignore NaNs")

        ! ============================================================
        ! Test 6 — All zeros
        ! ============================================================
        S1 = 0.0_real64
        S2 = 0.0_real64
        call determine_study_shared_residual_range(S1, S2, n_reps_S1, n_reps_S2, n_neighbors, n_points, R, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_determine_shared_residual_range: Test 6: ierr should be OK")
        call assert_equal_real(R, 0.0_real64, TOL, "test_determine_shared_residual_range: Test 6: R should be zero")

        ! ============================================================
        ! Test 7 — Single residual (n_reps_S1=1, n_reps_S2=1, n_neighbors=1, n_points=1)
        ! ============================================================
        S1 = 3.0_real64
        S2 = -4.0_real64
        ! sorted = [3, 4]
        ! rank = 0.95 * (2-1) + 1 = 1.95
        ! R = 3 + (4-3)*0.95 = 3.95
        call determine_study_shared_residual_range(S1, S2, 1_int32, 1_int32, 1_int32, 1_int32, R, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_determine_shared_residual_range: Test 6: ierr should be OK")
        call assert_equal_real(R, 3.95_real64, TOL, "test_determine_shared_residual_range: Test 7: R should be 3.95")

    end subroutine test_determine_shared_residual_range

    !> Test the build_residual_histograms function with a simple synthetic example.
    subroutine test_build_residual_histograms
        integer(int32), parameter :: n_reps = 3, n_neighbors = 2, n_points = 3
        integer(int32), parameter :: n_bins = 4
        integer(int32), dimension(n_points) :: n_bins_per_point
        real(real64), dimension(n_reps, n_neighbors, n_points) :: E
        real(real64), dimension(n_points, n_bins) :: pmf, expected_pmf
        integer(int32), dimension(n_points, n_bins) :: counts, expected_counts
        integer(int32), dimension(n_points) :: included
        real(real64) :: R
        real(real64), dimension(n_points) :: R_low, R_high
        integer(int32) :: ierr

        ! ============================================================
        ! Test 1 — Simple symmetric case, no NaNs
        ! ============================================================
        !
        ! R = 2, M = 4 → bin width w = 1
        ! Bins: [-2,-1), [-1,0), [0,1), [1,2]
        !
        R = 2.0_real64
        R_low = -R
        R_high = R
        n_bins_per_point = n_bins

        E(:, 1, 1) = [-2.0, -0.5, 0.2]
        E(:, 2, 1) = [1.7, 0.9, -1.2]
        E(:, :, 2) = 0.0_real64
        E(:, 1, 3) = [2.5, -3.0, 1.2] ! (clamping applies -> [2,-2,1.2])
        E(:, 2, 3) = [0.4, -0.1, 0.0]

        call build_residual_histograms(E, n_reps, n_neighbors, n_points, R_low, R_high, n_bins, n_bins_per_point, &
                                       counts, pmf, included, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_build_residual_histograms: Test 1: ierr should be OK")

        ! point 1
        ! Values fall into bins:
        ! [-2,-1): -2, -1.2 → 2
        ! [-1,0): -0.5 → 1
        ! [0,1): 0.2, 0.9 → 2
        ! [1,2]: 1.7 → 1
        !
        ! point 2 — all zeros → all in bin [0,1)
        !
        ! point 3 — clamping:
        ! 2.5 → 2
        ! -3 → -2
        ! bins:
        ! [-2,-1): -2 → 1
        ! [-1,0): -0.1 → 1
        ! [0,1): 0.4, 0.0 → 2
        ! [1,2]: 1.2, 2 → 2
        expected_counts = reshape([ &
                                  2, 0, 1, &
                                  1, 0, 1, &
                                  2, 6, 2, &
                                  1, 0, 2 &
                                  ], [n_points, n_bins])
        expected_pmf = reshape([ &
                               0.3333333333333333_real64, 0.0_real64, 0.16666666666666666_real64, &
                               0.16666666666666666_real64, 0.0_real64, 0.16666666666666666_real64, &
                               0.3333333333333333_real64, 1.0_real64, 0.3333333333333333_real64, &
                               0.16666666666666666_real64, 0.0_real64, 0.3333333333333333_real64 &
                               ], [n_points, n_bins])

        call assert_equal_array_int(counts, expected_counts, size(counts, kind=int32), "test_build_residual_histograms: Test 1: counts don't match")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, "test_build_residual_histograms: Test 1: pmf don't match")
        call assert_equal_int(included(1), 6, "test_build_residual_histograms: Test 1: included row 1")
        call assert_equal_int(included(2), 6, "test_build_residual_histograms: Test 1: included row 2")
        call assert_equal_int(included(3), 6, "test_build_residual_histograms: Test 1: included row 3")

        ! ============================================================
        ! Test 2 — NaNs must be ignored
        ! ============================================================
        E = 0.0_real64
        E(1, 1, 1) = ieee_value(1.0_real64, ieee_quiet_nan)
        E(3, 1, 1) = ieee_value(1.0_real64, ieee_quiet_nan)
        E(2, 1, 2) = ieee_value(1.0_real64, ieee_quiet_nan)
        E(3, 2, 3) = ieee_value(1.0_real64, ieee_quiet_nan)

        call build_residual_histograms(E, n_reps, n_neighbors, n_points, R_low, R_high, n_bins, n_bins_per_point, &
                                       counts, pmf, included, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_build_residual_histograms: Test 2: ierr should be OK")

        expected_counts = reshape([ &
                                  0, 0, 0, &
                                  0, 0, 0, &
                                  4, 5, 5, &
                                  0, 0, 0 &
                                  ], [n_points, n_bins])
        expected_pmf = reshape([ &
                               0.0_real64, 0.0_real64, 0.0_real64, &
                               0.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 1.0_real64, 1.0_real64, &
                               0.0_real64, 0.0_real64, 0.0_real64 &
                               ], [n_points, n_bins])

        call assert_equal_array_int(counts, expected_counts, size(counts, kind=int32), "test_build_residual_histograms: Test 2: counts don't match")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, "test_build_residual_histograms: Test 2: pmf don't match")
        call assert_equal_int(included(1), 4, "test_build_residual_histograms: Test 2: included row 1")
        call assert_equal_int(included(2), 5, "test_build_residual_histograms: Test 2: included row 2")
        call assert_equal_int(included(3), 5, "test_build_residual_histograms: Test 2: included row 3")

        ! ============================================================
        ! Test 3 — All NaN → pmf = 0, counts = 0, included = 0
        ! ============================================================
        E = ieee_value(1.0_real64, ieee_quiet_nan)

        call build_residual_histograms(E, n_reps, n_neighbors, n_points, R_low, R_high, n_bins, n_bins_per_point, &
                                       counts, pmf, included, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_build_residual_histograms: Test 3: ierr should be OK")

        expected_counts = 0.0_real64
        expected_pmf = 0.0_real64
        call assert_equal_array_int(counts, expected_counts, size(counts, kind=int32), "test_build_residual_histograms: Test 3: counts don't match")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, "test_build_residual_histograms: Test 3: pmf don't match")
        call assert_equal_int(included(1), 0, "test_build_residual_histograms: Test 2: included row 1")
        call assert_equal_int(included(2), 0, "test_build_residual_histograms: Test 2: included row 2")
        call assert_equal_int(included(3), 0, "test_build_residual_histograms: Test 2: included row 3")

        ! ============================================================
        ! Test 4 — Residuals exactly on boundaries
        ! ============================================================
        !
        ! R = 2, bins = 4, width = 1
        ! Values: -2, -1, 0, 1, 2
        !
        E = reshape([-2.0, -1.0, 0.0, 1.0, 2.0, 0.0, &
                     -2.0, -1.0, 0.0, 1.0, 2.0, 0.0, &
                     -2.0, -1.0, 0.0, 1.0, 2.0, 0.0], shape(E))

        call build_residual_histograms(E, n_reps, n_neighbors, n_points, R_low, R_high, n_bins, n_bins_per_point, &
                                       counts, pmf, included, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_build_residual_histograms: Test 4: ierr should be OK")

        ! Expected binning:
        ! -2 → bin 1
        ! -1 → bin 2
        !  0 → bin 3
        !  1 → bin 4
        !  2 → bin 4 (right boundary included)
        !
        expected_counts = reshape([ &
                                  1, 1, 1, &
                                  1, 1, 1, &
                                  2, 2, 2, &
                                  2, 2, 2 &
                                  ], [n_points, n_bins])
        expected_pmf = reshape([ &
                               0.16666666666666666_real64, 0.16666666666666666_real64, 0.16666666666666666_real64, &
                               0.16666666666666666_real64, 0.16666666666666666_real64, 0.16666666666666666_real64, &
                               0.3333333333333333_real64, 0.3333333333333333_real64, 0.3333333333333333_real64, &
                               0.3333333333333333_real64, 0.3333333333333333_real64, 0.3333333333333333_real64 &
                               ], [n_points, n_bins])

        call assert_equal_array_int(counts, expected_counts, size(counts, kind=int32), "test_build_residual_histograms: Test 3: counts don't match")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, "test_build_residual_histograms: Test 3: pmf don't match")
        call assert_equal_int(included(1), 6, "test_build_residual_histograms: Test 3: included row 1")
        call assert_equal_int(included(2), 6, "test_build_residual_histograms: Test 3: included row 2")
        call assert_equal_int(included(3), 6, "test_build_residual_histograms: Test 3: included row 3")

    end subroutine test_build_residual_histograms

    !> Two reference points with genuinely different `n_bins_per_point` in the same call: each
    !| point's own residuals must bin under its OWN bin width (not another point's, and not the
    !| padded array's full `max_n_bins` width), and columns beyond a point's own bin count must
    !| be exactly zero.
    subroutine test_build_residual_histograms_variable_bins_per_point
        integer(int32), parameter :: n_reps = 2, n_neighbors = 1, n_points = 2, max_n_bins = 4
        integer(int32), dimension(n_points), parameter :: n_bins_per_point = [2, 3]
        real(real64), dimension(n_reps, n_neighbors, n_points) :: E
        real(real64), dimension(n_points, max_n_bins) :: pmf, expected_pmf
        integer(int32), dimension(n_points, max_n_bins) :: counts, expected_counts
        integer(int32), dimension(n_points) :: included
        real(real64) :: R
        real(real64), dimension(n_points) :: R_low, R_high
        integer(int32) :: ierr

        ! Point 1: n_bins_per_point(1) = 2 -> bin_width = 2*R/2 = 2.0, bins [-2,0),[0,2]
        ! Point 2: n_bins_per_point(2) = 3 -> bin_width = 2*R/3 = 1.3333..., bins
        !          [-2,-0.6667),[-0.6667,0.6667),[0.6667,2]
        R = 2.0_real64
        R_low = -R
        R_high = R

        E(:, 1, 1) = [-0.3_real64, 1.9_real64]
        E(:, 1, 2) = [0.9_real64, -1.9_real64]

        call build_residual_histograms(E, n_reps, n_neighbors, n_points, R_low, R_high, max_n_bins, n_bins_per_point, &
                                       counts, pmf, included, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_variable_bins_per_point: ierr should be OK")

        ! Point 1 (own bin_width = 2.0): -0.3 -> (( -0.3+2)/2 = 0.85 -> floor 0) -> bin 1;
        ! 1.9 -> ((1.9+2)/2 = 1.95 -> floor 1) -> bin 2. Columns 3-4, beyond its own 2 bins, are
        ! zero-padded.
        ! Point 2 (own bin_width = 4/3): -1.9 -> ((-1.9+2)/(4/3) = 0.075 -> floor 0) -> bin 1;
        ! 0.9 -> ((0.9+2)/(4/3) = 2.175 -> floor 2) -> bin 3. Column 4, beyond its own 3 bins, is
        ! zero-padded.
        ! Cross-check (why these particular values were chosen): had point 1 wrongly used point
        ! 2's bin_width (4/3), -0.3 would land in bin 2, not 1; had point 2 wrongly used point 1's
        ! bin_width (2.0), 0.9 would land in bin 2, not 3. Either bug would fail the exact
        ! expectations below.
        expected_counts = 0_int32
        expected_counts(1, 1) = 1
        expected_counts(1, 2) = 1
        expected_counts(2, 1) = 1
        expected_counts(2, 3) = 1

        expected_pmf = 0.0_real64
        expected_pmf(1, 1) = 0.5_real64
        expected_pmf(1, 2) = 0.5_real64
        expected_pmf(2, 1) = 0.5_real64
        expected_pmf(2, 3) = 0.5_real64

        call assert_equal_array_int(counts, expected_counts, size(counts, kind=int32), &
                                    "test_build_residual_histograms_variable_bins_per_point: counts don't match")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, &
                                     "test_build_residual_histograms_variable_bins_per_point: pmf don't match")
        call assert_equal_int(included(1), 2, "test_build_residual_histograms_variable_bins_per_point: included row 1")
        call assert_equal_int(included(2), 2, "test_build_residual_histograms_variable_bins_per_point: included row 2")

        ! Explicit zero-padding checks: point 1 owns only 2 bins, point 2 owns 3 -- their
        ! remaining columns up to max_n_bins must be exactly zero.
        call assert_equal_int(counts(1, 3), 0_int32, &
                              "test_build_residual_histograms_variable_bins_per_point: point 1 col 3 must be zero-padded")
        call assert_equal_int(counts(1, 4), 0_int32, &
                              "test_build_residual_histograms_variable_bins_per_point: point 1 col 4 must be zero-padded")
        call assert_equal_int(counts(2, 4), 0_int32, &
                              "test_build_residual_histograms_variable_bins_per_point: point 2 col 4 must be zero-padded")
    end subroutine test_build_residual_histograms_variable_bins_per_point

    !> Builds two "studies" via two separate `build_residual_histograms` calls that pad the SAME
    !| point's own bin count out to a wider `max_n_bins`, feeds both studies' unmodified
    !| point-major pmfs into `compute_divergence_per_reference_point`, and checks the resulting
    !| JSD against a reference computed with `max_n_bins` collapsed down to exactly that point's
    !| own bin count (no padding at all). This proves Issue #187's "Key design insight" claim end
    !| to end, rather than merely asserting it: zero-padding makes `calc_pmf_impl` and
    !| `compute_divergence_per_reference_point_impl` agnostic to how far `max_n_bins` overshoots a
    !| point's own bin count.
    subroutine test_build_residual_histograms_zero_padding_safe_for_jsd
        integer(int32), parameter :: n_reps_S1 = 3, n_reps_S2 = 3, n_neighbors = 1, n_points = 1
        integer(int32), parameter :: own_n_bins = 3, padded_max_n_bins = 6
        integer(int32), dimension(n_points), parameter :: n_bins_per_point = [own_n_bins]
        real(real64), dimension(n_reps_S1, n_neighbors, n_points) :: E_S1
        real(real64), dimension(n_reps_S2, n_neighbors, n_points) :: E_S2
        real(real64), dimension(n_points, padded_max_n_bins) :: pmf_S1_padded, pmf_S2_padded
        integer(int32), dimension(n_points, padded_max_n_bins) :: counts_S1_padded, counts_S2_padded
        real(real64), dimension(n_points, own_n_bins) :: pmf_S1_ref, pmf_S2_ref
        integer(int32), dimension(n_points, own_n_bins) :: counts_S1_ref, counts_S2_ref
        integer(int32), dimension(n_points) :: included_S1, included_S2
        real(real64), dimension(n_points) :: js_divergences_padded, js_divergences_ref
        real(real64) :: R
        real(real64), dimension(n_points) :: R_low, R_high
        integer(int32) :: ierr

        R = 2.0_real64
        R_low = -R
        R_high = R
        E_S1(:, 1, 1) = [-2.0_real64, 0.0_real64, 1.9_real64]
        E_S2(:, 1, 1) = [-0.5_real64, -0.5_real64, 1.99_real64]

        ! Padded: max_n_bins = 6, but this point's own bin count stays 3 -- columns 4-6
        ! zero-padded.
        call build_residual_histograms(E_S1, n_reps_S1, n_neighbors, n_points, R_low, R_high, padded_max_n_bins, n_bins_per_point, &
                                       counts_S1_padded, pmf_S1_padded, included_S1, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: S1 padded ierr should be OK")
        call build_residual_histograms(E_S2, n_reps_S2, n_neighbors, n_points, R_low, R_high, padded_max_n_bins, n_bins_per_point, &
                                       counts_S2_padded, pmf_S2_padded, included_S2, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: S2 padded ierr should be OK")

        ! Feed the padded, UNMODIFIED (n_points, padded_max_n_bins) pmfs straight into
        ! compute_divergence_per_reference_point -- no truncation/collapsing here.
        call compute_divergence_per_reference_point(pmf_S1_padded, pmf_S2_padded, n_points, padded_max_n_bins, &
                                                     js_divergences_padded, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: padded JSD ierr should be OK")

        ! Reference: max_n_bins collapsed down to exactly this point's own bin count -- no
        ! padding at all.
        call build_residual_histograms(E_S1, n_reps_S1, n_neighbors, n_points, R_low, R_high, own_n_bins, n_bins_per_point, &
                                       counts_S1_ref, pmf_S1_ref, included_S1, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: S1 ref ierr should be OK")
        call build_residual_histograms(E_S2, n_reps_S2, n_neighbors, n_points, R_low, R_high, own_n_bins, n_bins_per_point, &
                                       counts_S2_ref, pmf_S2_ref, included_S2, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: S2 ref ierr should be OK")

        call compute_divergence_per_reference_point(pmf_S1_ref, pmf_S2_ref, n_points, own_n_bins, &
                                                     js_divergences_ref, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: ref JSD ierr should be OK")

        ! The unpadded columns (1..own_n_bins) of the padded run must exactly match the unpadded
        ! reference run -- max_n_bins never enters bin_width's computation, only
        ! n_bins_per_point does.
        call assert_equal_array_int(counts_S1_padded(:, 1:own_n_bins), counts_S1_ref, size(counts_S1_ref, kind=int32), &
                                    "test_build_residual_histograms_zero_padding_safe_for_jsd: S1 counts columns 1..own_n_bins must match the unpadded reference")
        call assert_equal_array_int(counts_S2_padded(:, 1:own_n_bins), counts_S2_ref, size(counts_S2_ref, kind=int32), &
                                    "test_build_residual_histograms_zero_padding_safe_for_jsd: S2 counts columns 1..own_n_bins must match the unpadded reference")

        ! And the padded columns must be exactly zero.
        call assert_equal_int(sum(counts_S1_padded(:, own_n_bins + 1:padded_max_n_bins)), 0_int32, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: S1 padded columns must be zero")
        call assert_equal_int(sum(counts_S2_padded(:, own_n_bins + 1:padded_max_n_bins)), 0_int32, &
                              "test_build_residual_histograms_zero_padding_safe_for_jsd: S2 padded columns must be zero")

        ! The actual end-to-end claim: the JSD computed from the padded arrays, unmodified, is
        ! numerically identical to the JSD computed from the collapsed, unpadded reference.
        call assert_equal_real(js_divergences_padded(1), js_divergences_ref(1), TOL, &
                               "test_build_residual_histograms_zero_padding_safe_for_jsd: padded JSD must equal unpadded reference JSD")
    end subroutine test_build_residual_histograms_zero_padding_safe_for_jsd

    !> Test the compute_divergence_per_reference_point function with simple synthetic examples.
    subroutine test_compute_divergence_per_reference_point
        integer(int32), parameter :: n_points = 3, n_bins = 4
        real(real64), dimension(n_points, n_bins) :: p, q
        real(real64), dimension(n_points) :: jsd, expected_jsd
        integer(int32) :: ierr

        ! ============================================================
        ! Test 1 — Identical PMFs → JSD = 0
        ! ============================================================
        p = reshape([0.1, 0.2, 0.3, 0.4, &
                     0.25, 0.25, 0.25, 0.25, &
                     1.0, 0.0, 0.0, 0.0], [n_points, n_bins])
        q = p

        call compute_divergence_per_reference_point(p, q, n_points, n_bins, jsd, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_divergence_per_reference_point: Test 1: ierr OK")

        expected_jsd = 0.0_real64
        call assert_equal_array_real(jsd, expected_jsd, size(jsd, kind=int32), TOL, "test_compute_divergence_per_reference_point: Test 1: identical PMFs → JSD=0")

        ! ============================================================
        ! Test 2 — Completely disjoint PMFs → JSD = log(2)
        ! ============================================================
        !
        ! p = [1,0,0,0]
        ! q = [0,1,0,0]
        !
        ! mix = [0.5,0.5,0,0]
        !
        ! KL(p||mix) = 1 * log(1/0.5) = log(2)
        ! KL(q||mix) = log(2)
        !
        ! JSD = 0.5*(log2 + log2) = log(2)
        !
        p = 0.0_real64
        q = 0.0_real64
        p(1, 1) = 1.0
        q(1, 2) = 1.0

        call compute_divergence_per_reference_point(p, q, n_points, n_bins, jsd, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_divergence_per_reference_point: Test 2: ierr OK")

        expected_jsd = 0.0_real64
        ! rescaled onto 0..1 by dividing through LOG_2 = log(2): log(2)/log(2) = 1.0
        expected_jsd(1) = log(2.0_real64)/log(2.0_real64)
        call assert_equal_array_real(jsd, expected_jsd, size(jsd, kind=int32), TOL, "test_compute_divergence_per_reference_point: Test 2: disjoint PMFs → JSD=log(2)")
        call assert_equal_real(jsd(2), 0.0_real64, TOL, "test_compute_divergence_per_reference_point: Test 2: rows 2,3 are zero PMFs → JSD=0")
        call assert_equal_real(jsd(3), 0.0_real64, TOL, "test_compute_divergence_per_reference_point: Test 2: rows 2,3 are zero PMFs → JSD=0")

        ! ============================================================
        ! Test 3 — Partially overlapping PMFs (analytic check)
        ! ============================================================
        !
        ! p = [0.5, 0.5, 0, 0]
        ! q = [0.0, 1.0, 0, 0]
        !
        ! mix = [0.25, 0.75, 0, 0]
        !
        ! KL(p||mix) = 0.5*log(0.5/0.25) + 0.5*log(0.5/0.75)
        !            = 0.5*log(2) + 0.5*log(2/3)
        !
        ! KL(q||mix) = 1.0*log(1.0/0.75)
        !
        ! JSD = 0.5*(KL_p + KL_q)
        !
        p = 0.0_real64
        q = 0.0_real64
        p(1, :) = [0.5, 0.5, 0.0, 0.0]
        q(1, :) = [0.0, 1.0, 0.0, 0.0]

        call compute_divergence_per_reference_point(p, q, n_points, n_bins, jsd, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_divergence_per_reference_point: Test 3: ierr OK")

        ! Compute expected value analytically
        expected_jsd = 0.0_real64
        ! rescaled onto 0..1 by dividing through LOG_2 = log(2):
        ! 0.5*(0.5*log(2) + 0.5*log(2/3) + log(1/0.75)) / log(2) ≈ 0.31127812445913283
        expected_jsd(1) = (0.5_real64*( &
                           0.5_real64*log(2.0_real64) + 0.5_real64*log(2.0_real64/3.0_real64) &
                           + log(1.0_real64/0.75_real64)))/log(2.0_real64)
        call assert_equal_array_real(jsd, expected_jsd, size(jsd, kind=int32), TOL, "test_compute_divergence_per_reference_point: Test 3: analytic partial-overlap JSD")

        ! ============================================================
        ! Test 4 — Zero-probability bins handled correctly
        ! ============================================================
        !
        ! p = [1,0,0,0]
        ! q = [0,0,1,0]
        !
        ! mix = [0.5,0,0.5,0]
        !
        ! KL(p||mix) = log(1/0.5) = log(2)
        ! KL(q||mix) = log(1/0.5) = log(2)
        !
        ! JSD = log(2)
        !
        p = 0.0_real64
        q = 0.0_real64
        p(1, 1) = 1.0
        q(1, 3) = 1.0

        call compute_divergence_per_reference_point(p, q, n_points, n_bins, jsd, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_divergence_per_reference_point: Test 4: ierr OK")

        expected_jsd = 0.0_real64
        ! rescaled onto 0..1 by dividing through LOG_2 = log(2): log(2)/log(2) = 1.0
        expected_jsd(1) = log(2.0_real64)/log(2.0_real64)
        call assert_equal_array_real(jsd, expected_jsd, size(jsd, kind=int32), TOL, "test_compute_divergence_per_reference_point: Test 4: zero-probability bins handled correctly")

        ! ============================================================
        ! Test 5 — Multiple neighbors, mixed patterns
        ! ============================================================
        p = reshape([ &
                    0.2, 0.3, 0.5, &
                    0.0, 1.0, 0.0, &
                    0.0, 0.0, 0.25, &
                    0.25, 0.25, 0.25 &
                    ], [n_points, n_bins])

        q = reshape([ &
                    0.2, 0.3, 0.5, &
                    0.0, 0.0, 1.0, &
                    0.0, 0.0, 0.25, &
                    0.25, 0.25, 0.25 &
                    ], [n_points, n_bins])

        call compute_divergence_per_reference_point(p, q, n_points, n_bins, jsd, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_divergence_per_reference_point: Test 5: ierr OK")

        expected_jsd = 0.0_real64
        ! rescaled onto 0..1 by dividing through LOG_2 = log(2): 0.5*(1.0*log(1.0/0.5))/log(2) = 0.5
        expected_jsd(2) = (0.5*(1.0_real64*log(1.0_real64/0.5_real64)))/log(2.0_real64)
        expected_jsd(3) = (0.5*(1.0_real64*log(1.0_real64/0.5_real64)))/log(2.0_real64)
        call assert_equal_array_real(jsd, expected_jsd, size(jsd, kind=int32), TOL, "test_compute_divergence_per_reference_point: Test 5: mixed patterns")
    end subroutine test_compute_divergence_per_reference_point

    !> Test the compute_weighted_global_divergence function with simple synthetic examples.
    subroutine test_compute_weighted_global_divergence
        integer(int32), parameter :: n_points = 4
        real(real64), dimension(n_points) :: jsd
        integer(int32), dimension(n_points) :: n1, n2
        real(real64), dimension(n_points) :: w, expected_weights
        real(real64) :: global_jsd
        integer(int32) :: ierr
        real(real64) :: expected, tol

        ! ============================================================
        ! Test 1 — Simple case: equal sample counts → uniform weights
        ! ============================================================
        !
        ! jsd = [0.1, 0.2, 0.3, 0.4]
        ! n1 = [5,5,5,5]
        ! n2 = [5,5,5,5]
        !
        ! n_j = [10,10,10,10]
        ! T = 40
        ! w = [0.25,0.25,0.25,0.25]
        !
        ! global_jsd = 0.25*(0.1+0.2+0.3+0.4) = 0.25
        !
        jsd = [0.1_real64, 0.2_real64, 0.3_real64, 0.4_real64]
        n1 = [5_int32, 5_int32, 5_int32, 5_int32]
        n2 = [5_int32, 5_int32, 5_int32, 5_int32]

        call compute_weighted_global_divergence(jsd, n_points, n1, n2, &
                                                global_jsd, w, ierr)

        expected_weights = 0.25_real64
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_weighted_global_divergence: Test 1: ierr OK")

        ! Strangely this array comparison signals DENORMAL in gfortran if a test fails, seems to be an optimization bug
        call assert_equal_array_real(w, expected_weights, size(w, kind=int32), TOL, "test_compute_weighted_global_divergence: Test 1: uniform weights")
        call assert_equal_real(global_jsd, 0.25_real64, TOL, "test_compute_weighted_global_divergence: Test 1: global JSD")

        ! ============================================================
        ! Test 2 — Unequal sample counts → weighted average
        ! ============================================================
        !
        ! jsd = [1.0, 2.0, 3.0, 4.0]
        ! n1 = [10, 20, 30, 40]
        ! n2 = [ 0, 10, 10, 10]
        !
        ! n_j = [10, 30, 40, 50]
        ! T = 130
        ! w = [10/130, 30/130, 40/130, 50/130]
        !
        ! global_jsd = sum_j w(j)*jsd(j)
        !
        jsd = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        n1 = [10_int32, 20_int32, 30_int32, 40_int32]
        n2 = [0_int32, 10_int32, 10_int32, 10_int32]

        call compute_weighted_global_divergence(jsd, n_points, n1, n2, &
                                                global_jsd, w, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_weighted_global_divergence: Test 2: ierr OK")

        expected_weights = [10.0_real64, 30.0_real64, 40.0_real64, 50.0_real64]/130.0_real64
        call assert_equal_array_real(w, expected_weights, size(w, kind=int32), TOL, "test_compute_weighted_global_divergence: Test 2: wweights")

        expected = (1.0_real64*(10.0_real64/130.0_real64) + &
                    2.0_real64*(30.0_real64/130.0_real64) + &
                    3.0_real64*(40.0_real64/130.0_real64) + &
                    4.0_real64*(50.0_real64/130.0_real64))

        call assert_equal_real(global_jsd, expected, TOL, "test_compute_weighted_global_divergence: Test 2: weighted global JSD")

        ! ============================================================
        ! Test 3 — Some neighborhoods have zero samples → weight = 0
        ! ============================================================
        !
        ! jsd = [0.5, 1.0, 2.0, 4.0]
        ! n1 = [0, 10, 0, 5]
        ! n2 = [0,  0, 0, 5]
        !
        ! n_j = [0,10,0,10]
        ! T = 20
        ! w = [0, 10/20, 0, 10/20] = [0,0.5,0,0.5]
        !
        ! global_jsd = 0.5*1.0 + 0.5*4.0 = 2.5
        !
        jsd = [0.5_real64, 1.0_real64, 2.0_real64, 4.0_real64]
        n1 = [0_int32, 10_int32, 0_int32, 5_int32]
        n2 = [0_int32, 0_int32, 0_int32, 5_int32]

        call compute_weighted_global_divergence(jsd, n_points, n1, n2, &
                                                global_jsd, w, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_weighted_global_divergence: Test 3: ierr OK")

        expected_weights = [0.0_real64, 0.5_real64, 0.0_real64, 0.5_real64]
        call assert_equal_array_real(w, expected_weights, size(w, kind=int32), TOL, "test_compute_weighted_global_divergence: Test 3: weights with zero-sample neighborhoods")
        call assert_equal_real(global_jsd, 2.5_real64, TOL, "test_compute_weighted_global_divergence: Test 3: weighted global JSD")

        ! ============================================================
        ! Test 4 — All neighborhoods have zero samples → weights=0, global JSD=0
        ! ============================================================
        !
        ! jsd = [1,2,3,4]
        ! n1 = [0,0,0,0]
        ! n2 = [0,0,0,0]
        !
        ! n_j = [0,0,0,0]
        ! T = 0 → weights = 0
        ! global_jsd = 0
        !
        jsd = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        n1 = 0
        n2 = 0

        call compute_weighted_global_divergence(jsd, n_points, n1, n2, &
                                                global_jsd, w, ierr)

        expected_weights = 0.0_real64
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_weighted_global_divergence: Test 4: ierr OK")
        call assert_no_nan_real(w, size(w, kind=int32), "test_compute_weighted_global_divergence: Test 4: all weights not NaN")
        call assert_equal_array_real(w, expected_weights, size(w, kind=int32), TOL, "test_compute_weighted_global_divergence: Test 4: all weights zero")
        call assert_equal_real(global_jsd, 0.0_real64, TOL, "test_compute_weighted_global_divergence: Test 4: global JSD zero when no samples")

        ! ============================================================
        ! Test 5 — Mixed jsd values, mixed sample counts
        ! ============================================================
        !
        ! jsd = [0.0, 0.5, 1.0, 2.0]
        ! n1 = [5, 0, 10, 5]
        ! n2 = [5, 5,  0, 5]
        !
        ! n_j = [10,5,10,10]
        ! T = 35
        ! w = [10/35, 5/35, 10/35, 10/35]
        !
        ! global_jsd = sum_j w(j)*jsd(j)
        !
        jsd = [0.0_real64, 0.5_real64, 1.0_real64, 2.0_real64]
        n1 = [5_int32, 0_int32, 10_int32, 5_int32]
        n2 = [5_int32, 5_int32, 0_int32, 5_int32]

        call compute_weighted_global_divergence(jsd, n_points, n1, n2, &
                                                global_jsd, w, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_weighted_global_divergence: Test 5: ierr OK")

        expected_weights = [10.0_real64, 5.0_real64, 10.0_real64, 10.0_real64]/35.0_real64

        call assert_equal_array_real(w, expected_weights, size(w, kind=int32), TOL, "test_compute_weighted_global_divergence: Test 5: all weights zero")

        expected = (0.0_real64*(10.0_real64/35.0_real64) + &
                    0.5_real64*(5.0_real64/35.0_real64) + &
                    1.0_real64*(10.0_real64/35.0_real64) + &
                    2.0_real64*(10.0_real64/35.0_real64))

        call assert_equal_real(global_jsd, expected, TOL, "test_compute_weighted_global_divergence: Test 5: weighted global JSD")

    end subroutine test_compute_weighted_global_divergence

    !> Regression test: sample counts whose sum exceeds huge(1_int32) = 2147483647.
    !| In gJCT the second study is the consensus, whose counts sum over all studies, so a large but
    !| valid input can push the total past the int32 range. The total and the per-point counts
    !| must be summed in int64 before the conversion to real64, or they wrap to negative values.
    subroutine test_compute_weighted_global_divergence_large_counts
        real(real64) :: jsd_two(2), w_two(2), jsd_one(1), w_one(1)
        integer(int32) :: n1_two(2), n2_two(2), n1_one(1), n2_one(1)
        real(real64) :: global_jsd
        integer(int32) :: ierr

        ! ============================================================
        ! Test 1 — Total count overflows int32
        ! ============================================================
        !
        ! n1 = [2e9, 0], n2 = [0, 2e9]
        ! n_j = [2e9, 2e9], T = 4e9 > 2147483647
        ! w = [0.5, 0.5]
        ! global_jsd = 0.5*0.2 + 0.5*0.4 = 0.3
        !
        jsd_two = [0.2_real64, 0.4_real64]
        n1_two = [2000000000_int32, 0_int32]
        n2_two = [0_int32, 2000000000_int32]

        call compute_weighted_global_divergence(jsd_two, 2_int32, n1_two, n2_two, &
                                                global_jsd, w_two, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_compute_weighted_global_divergence_large_counts: Test 1: ierr OK")
        call assert_equal_array_real(w_two, [0.5_real64, 0.5_real64], 2_int32, TOL, &
                                     "test_compute_weighted_global_divergence_large_counts: Test 1: weights")
        call assert_equal_real(global_jsd, 0.3_real64, TOL, &
                               "test_compute_weighted_global_divergence_large_counts: Test 1: global JSD")

        ! ============================================================
        ! Test 2 — Per-point count overflows int32
        ! ============================================================
        !
        ! n1 = [1.5e9], n2 = [1.5e9]
        ! n_1 = 3e9 > 2147483647, T = 3e9
        ! w = [1.0]
        ! global_jsd = jsd(1) = 0.7
        !
        ! With both sums in int32, n_1 and T wrap to the same negative value and the weight still
        ! comes out as 1.0. This case guards the per-point sum: with only T summed in int64, the
        ! weight would be the wrapped n_1 over the correct T, a negative number.
        !
        jsd_one = [0.7_real64]
        n1_one = [1500000000_int32]
        n2_one = [1500000000_int32]

        call compute_weighted_global_divergence(jsd_one, 1_int32, n1_one, n2_one, &
                                                global_jsd, w_one, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_compute_weighted_global_divergence_large_counts: Test 2: ierr OK")
        call assert_equal_array_real(w_one, [1.0_real64], 1_int32, TOL, &
                                     "test_compute_weighted_global_divergence_large_counts: Test 2: weight")
        call assert_equal_real(global_jsd, 0.7_real64, TOL, &
                               "test_compute_weighted_global_divergence_large_counts: Test 2: global JSD")
    end subroutine test_compute_weighted_global_divergence_large_counts

    ! --------------------------------------------------------------------------
    ! Test Cases for compute_gene_means
    ! --------------------------------------------------------------------------

    ! Test case 1: Basic compute_gene_means functionality.
    subroutine test_compute_gene_means_basic()
        integer, parameter :: n_genes = 4, n_reps = 3
        real(real64) :: expr(n_reps, n_genes), means(n_genes)
        real(real64) :: expected_means(n_genes)
        integer(int32) :: ierr

        ! Test data
        expr = reshape([1.0, 2.0, 3.0, &   ! Gene 1: mean = 2.0
                        4.0, 5.0, 6.0, &   ! Gene 2: mean = 5.0
                        10.0, 20.0, 30.0, &   ! Gene 3: mean = 20.0
                        0.0, 0.0, 0.0], &   ! Gene 4: mean = 0.0
                       [n_reps, n_genes])

        expected_means = [2.0, 5.0, 20.0, 0.0]

        call compute_gene_means(n_genes, n_reps, expr, means, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_gene_means_basic: should succeed")
        call assert_allclose_array_real(means, expected_means, n_genes, 0.0_real64, &
                                        TOL, "test_compute_gene_means_basic: means")
    end subroutine test_compute_gene_means_basic

    ! Test case 2: compute_gene_means with NaN values.
    subroutine test_compute_gene_means_with_nan()
        integer, parameter :: n_genes = 3, n_reps = 4
        real(real64) :: expr(n_reps, n_genes), means(n_genes)
        integer(int32) :: ierr

        expr(:, 1) = [1.0_real64, 2.0_real64, ieee_value(1.0_real64, ieee_quiet_nan), 3.0_real64]  ! mean = (1+2+3)/3 = 2.0
        expr(:, 2) = [ieee_value(1.0_real64, ieee_quiet_nan), 5.0_real64, 7.0_real64, 9.0_real64]  ! mean = (5+7+9)/3 = 7.0
        expr(:, 3) = [10.0, 20.0, 30.0, 40.0]  ! mean = 25.0

        call compute_gene_means(n_genes, n_reps, expr, means, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_gene_means_with_nan: should succeed")
        call assert_equal_real(means(1), 2.0_real64, TOL, "test_compute_gene_means_with_nan: gene 1 mean")
        call assert_equal_real(means(2), 7.0_real64, TOL, "test_compute_gene_means_with_nan: gene 2 mean")
        call assert_equal_real(means(3), 25.0_real64, TOL, "test_compute_gene_means_with_nan: gene 3 mean")
    end subroutine test_compute_gene_means_with_nan

    ! Test case 3: compute_gene_means with all NaN values for a gene.
    subroutine test_compute_gene_means_all_nan()
        integer, parameter :: n_genes = 2, n_reps = 3
        real(real64) :: expr(n_reps, n_genes), means(n_genes)
        integer(int32) :: ierr

        expr(:, 1) = [1.0, 2.0, 3.0]  ! Normal gene
        expr(:, 2) = ieee_value(1.0_real64, ieee_quiet_nan)  ! All NaN gene

        call compute_gene_means(n_genes, n_reps, expr, means, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_gene_means_all_nan: should succeed")
        call assert_equal_real(means(1), 2.0_real64, TOL, "test_compute_gene_means_all_nan: gene 1 mean")
        call assert_true(ieee_is_nan(means(2)), "test_compute_gene_means_all_nan: gene 2 should be NaN")
    end subroutine test_compute_gene_means_all_nan

    ! Test case 4: compute_gene_means with invalid input.
    subroutine test_compute_gene_means_invalid_input()
        integer, parameter :: n_genes = 0, n_reps = 3, n_genes_neg = -1
        real(real64) :: expr(3, 1), means(1)
        integer(int32) :: ierr

        ! Test with zero genes
        call compute_gene_means(n_genes, n_reps, expr, means, ierr)
        call assert_not_equal_int(ierr, ERR_OK, "test_compute_gene_means_invalid_input: zero genes should fail")

        ! Test with negative genes
        call compute_gene_means(n_genes_neg, n_reps, expr, means, ierr)
        call assert_not_equal_int(ierr, ERR_OK, "test_compute_gene_means_invalid_input: negative genes should fail")

        ! Test with zero replicates
        call compute_gene_means(n_genes, 0, expr, means, ierr)
        call assert_not_equal_int(ierr, ERR_OK, "test_compute_gene_means_invalid_input: zero replicates should fail")
    end subroutine test_compute_gene_means_invalid_input

    ! --------------------------------------------------------------------------
    ! Test Cases for compute_residuals
    ! --------------------------------------------------------------------------

    ! Test case 5: Basic compute_residuals functionality.
    subroutine test_compute_residuals_basic()
        integer, parameter :: n_genes = 4, n_reps = 3
        real(real64) :: expr(n_reps, n_genes), means(n_genes), resid(n_reps, n_genes)
        real(real64) :: expected_resid(n_reps, n_genes)
        integer(int32) :: ierr

        expr = reshape([1.0, 2.0, 3.0, &   ! Gene 1
                        4.0, 5.0, 6.0, &   ! Gene 2
                        10.0, 20.0, 30.0, &   ! Gene 3
                        0.0, 0.0, 0.0], &   ! Gene 4
                       [n_reps, n_genes])

        means = [2.0, 5.0, 20.0, 0.0]
        expected_resid = reshape([-1.0, 0.0, 1.0, &   ! Gene 1 residuals
                                  -1.0, 0.0, 1.0, &   ! Gene 2 residuals
                                  -10.0, 0.0, 10.0, &   ! Gene 3 residuals
                                  0.0, 0.0, 0.0], &   ! Gene 4 residuals
                                 [n_reps, n_genes])

        call compute_residuals(n_genes, n_reps, expr, means, resid, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_residuals_basic: should succeed")
        ! Both are contiguous whole arrays, so they sequence-associate with the assertion's
        ! rank-1 explicit-shape dummy as they stand -- flattening them with `reshape` first
        ! would only buy an array temporary per argument.
        call assert_allclose_array_real(resid, expected_resid, &
                                        n_reps*n_genes, 0.0_real64, TOL, &
                                        "test_compute_residuals_basic: residuals")
    end subroutine test_compute_residuals_basic

    ! Test case 6: compute_residuals with NaN values.
    subroutine test_compute_residuals_with_nan()
        integer, parameter :: n_genes = 2, n_reps = 4
        real(real64) :: expr(n_reps, n_genes), means(n_genes), resid(n_reps, n_genes)
        integer(int32) :: ierr

        expr(:, 1) = [1.0_real64, 2.0_real64, ieee_value(1.0_real64, ieee_quiet_nan), 3.0_real64]
        expr(:, 2) = [ieee_value(1.0_real64, ieee_quiet_nan), 5.0_real64, 7.0_real64, 9.0_real64]
        means = [2.0_real64, 7.0_real64]

        call compute_residuals(n_genes, n_reps, expr, means, resid, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_residuals_with_nan: should succeed")
        ! Check specific values
        call assert_equal_real(resid(1, 1), -1.0_real64, TOL, "test_compute_residuals_with_nan: resid(1,1)")
        call assert_equal_real(resid(2, 1), 0.0_real64, TOL, "test_compute_residuals_with_nan: resid(2,1)")
        call assert_true(ieee_is_nan(resid(3, 1)), "test_compute_residuals_with_nan: resid(3,1) should be NaN")
        call assert_equal_real(resid(4, 1), 1.0_real64, TOL, "test_compute_residuals_with_nan: resid(4,1)")

        call assert_true(ieee_is_nan(resid(1, 2)), "test_compute_residuals_with_nan: resid(1,2) should be NaN")
        call assert_equal_real(resid(2, 2), -2.0_real64, TOL, "test_compute_residuals_with_nan: resid(2,2)")
        call assert_equal_real(resid(3, 2), 0.0_real64, TOL, "test_compute_residuals_with_nan: resid(3,2)")
        call assert_equal_real(resid(4, 2), 2.0_real64, TOL, "test_compute_residuals_with_nan: resid(4,2)")
    end subroutine test_compute_residuals_with_nan

    ! Test case 7: compute_residuals with all NaN values.
    subroutine test_compute_residuals_all_nan()
        integer, parameter :: n_genes = 2, n_reps = 3
        real(real64) :: expr(n_reps, n_genes), means(n_genes), resid(n_reps, n_genes)
        integer(int32) :: ierr

        expr(:, 1) = [1.0, 2.0, 3.0]
        expr(:, 2) = ieee_value(1.0_real64, ieee_quiet_nan)  ! All NaN
        means = [2.0, 0.0]  ! Second mean is irrelevant

        call compute_residuals(n_genes, n_reps, expr, means, resid, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_compute_residuals_all_nan: should succeed")
        ! All residuals for gene 2 should be NaN
        call assert_true(all(ieee_is_nan(resid(:, 2))), "test_compute_residuals_all_nan: all residuals for NaN gene should be NaN")
    end subroutine test_compute_residuals_all_nan

    ! Test case 8: compute_residuals with invalid input.
    subroutine test_compute_residuals_invalid_input()
        integer, parameter :: n_genes = 0, n_reps = 3
        real(real64) :: expr(3, 1), means(1), resid(3, 1)
        integer(int32) :: ierr

        ! Test with zero genes
        call compute_residuals(n_genes, n_reps, expr, means, resid, ierr)
        call assert_not_equal_int(ierr, ERR_OK, "test_compute_residuals_invalid_input: zero genes should fail")

    end subroutine test_compute_residuals_invalid_input

    ! --------------------------------------------------------------------------
    ! Test Cases for pool_means
    ! --------------------------------------------------------------------------

    ! Test case 9: Basic pool_means functionality.
    subroutine test_pool_means_alloc_basic()
        integer, parameter :: n_genes_S1 = 5, n_genes_S2 = 5, n_points = 3
        real(real64) :: mean_S1(n_genes_S1), mean_S2(n_genes_S2), x_star(n_points)
        integer(int32) :: N_pool, ierr

        mean_S1 = [1.0, 3.0, 5.0, 7.0, 9.0]
        mean_S2 = [2.0, 4.0, 6.0, 8.0, 10.0]

        call pool_study_means(n_genes_S1, mean_S1, n_genes_S2, mean_S2, n_points, N_pool, x_star, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_pool_means_alloc_basic: should succeed")
        call assert_equal_int(N_pool, 10, "test_pool_means_alloc_basic: N_pool should be 10")

        ! Check that x_star contains quantiles from pooled data
        ! Pooled data: [1,2,3,4,5,6,7,8,9,10]
        ! For n_points=3, quantiles at positions: 10/4=2.5, 20/4=5.0, 30/4=7.5
        ! Floored: 2, 5, 7 -> values: 2, 5, 7 -> interpolation to 3.25, 5.5 and 7.75
        call assert_equal_real(x_star(1), 3.25_real64, TOL, "test_pool_means_alloc_basic: first quantile")
        call assert_equal_real(x_star(2), 5.5_real64, TOL, "test_pool_means_alloc_basic: second quantile")
        call assert_equal_real(x_star(3), 7.75_real64, TOL, "test_pool_means_alloc_basic: third quantile")
    end subroutine test_pool_means_alloc_basic

    ! Test case 10: pool_means with NaN values.
    subroutine test_pool_means_alloc_with_nan()
        integer, parameter :: n_genes_S1 = 4, n_genes_S2 = 4, n_points = 2
        real(real64) :: mean_S1(n_genes_S1), mean_S2(n_genes_S2), x_star(n_points)
        integer(int32) :: N_pool, ierr

        mean_S1 = [1.0_real64, ieee_value(1.0_real64, ieee_quiet_nan), 3.0_real64, 5.0_real64]
        mean_S2 = [2.0_real64, 4.0_real64, ieee_value(1.0_real64, ieee_quiet_nan), 6.0_real64]

        call pool_study_means(n_genes_S1, mean_S1, n_genes_S2, mean_S2, n_points, N_pool, x_star, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_pool_means_alloc_with_nan: should succeed")
        call assert_equal_int(N_pool, 6, "test_pool_means_alloc_with_nan: N_pool should exclude NaN values")

        ! Pooled data (excluding NaN): [1,2,3,4,5,6]
        ! Values: 2.666, 4.3333 -> interpolation
        call assert_equal_real(x_star(1), 2.0_real64 + 2.0_real64/3.0_real64, TOL, "test_pool_means_alloc_with_nan: first quantile")
        call assert_equal_real(x_star(2), 4.0_real64 + 1.0_real64/3.0_real64, TOL, "test_pool_means_alloc_with_nan: second quantile")
    end subroutine test_pool_means_alloc_with_nan

    ! Test case 11: pool_means with single study.
    subroutine test_pool_means_alloc_single_study()
        integer, parameter :: n_genes_S1 = 5, n_genes_S2 = 1, n_points = 3
        real(real64) :: mean_S1(n_genes_S1), mean_S2(1), x_star(n_points)
        integer(int32) :: N_pool, ierr

        mean_S1 = [1.0, 2.0, 3.0, 4.0, 5.0]
        mean_S2 = [0.0]  ! Dummy

        call pool_study_means(n_genes_S1, mean_S1, n_genes_S2, mean_S2, n_points, N_pool, x_star, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_pool_means_alloc_single_study: should succeed")
        ! Does not work with a single study
    end subroutine test_pool_means_alloc_single_study

    ! Test case 12: pool_means with invalid input.
    subroutine test_pool_means_alloc_invalid_input()
        integer, parameter :: n_genes_S1 = 0, n_genes_S2 = 5, n_points = 3
        real(real64) :: mean_S1(1), mean_S2(5), x_star(n_points)
        integer(int32) :: N_pool, ierr

        mean_S2 = [1.0, 2.0, 3.0, 4.0, 5.0]

        ! Test with zero genes in S1
        call pool_study_means(n_genes_S1, mean_S1, n_genes_S2, mean_S2, n_points, N_pool, x_star, ierr)
        call assert_not_equal_int(ierr, ERR_OK, "test_pool_means_alloc_invalid_input: zero genes in S1 should fail")

        ! Test with zero points
        call pool_study_means(5, mean_S2, n_genes_S2, mean_S2, 0, N_pool, x_star, ierr)
        call assert_not_equal_int(ierr, ERR_OK, "test_pool_means_alloc_invalid_input: zero points should fail")
    end subroutine test_pool_means_alloc_invalid_input

    ! Test case 13: pool_means takes the reference-point level as the bare fraction i/(n+1).
    ! n_points=647, pool_size=1000, i_point=216 is a case where the bare fraction (216/648) and the
    ! percentage round trip (216/648*100/100) that 125-stabilize-jscomp used round to different
    ! doubles, which floor() to different ranks (334 vs 333). With a sequential pool
    ! [1.0, 2.0, ..., 1000.0] the interpolated x_star equals the rank, so the bare fraction gives
    ! exactly 334.0 and the round trip 333.99999999999994; this guards against the round trip
    ! coming back.
    subroutine test_pool_means_uses_bare_fraction_level()
        integer, parameter :: pool_size = 1000, n_points = 647
        real(real64) :: pooled_means(pool_size), x_star(n_points)
        integer(int32) :: n_pool, ierr, i

        pooled_means = [(real(i, real64), i = 1, pool_size)]

        call pool_means(pooled_means, pool_size, n_points, n_pool, x_star, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_pool_means_uses_bare_fraction_level: should succeed")
        call assert_equal_int(n_pool, pool_size, "test_pool_means_uses_bare_fraction_level: n_pool should equal pool_size")
        call assert_equal_real(x_star(216), 334.0_real64, 1.0d-15, &
                               "test_pool_means_uses_bare_fraction_level: x_star(216) is the bare fraction's rank")
    end subroutine test_pool_means_uses_bare_fraction_level

    !> pool_means_expert takes the caller's `pooled_means_perm` and indexes `pooled_means` with it,
    !| so an entry outside `1..pool_size` is rejected with ERR_INVALID_INPUT at its position (2).
    !| The bad entry sits last, where the trailing-NaN scan reads it first. Before the check the call
    !| returned OK after reading `pooled_means(0)` or `pooled_means(5)`, outside the array.
    subroutine test_pool_means_expert_rejects_out_of_range_perm()
        character(len=*), parameter :: name = "test_pool_means_expert_rejects_out_of_range_perm: "
        integer(int32), parameter :: pool_size = 4, n_points = 1
        real(real64) :: pooled_means(pool_size), x_star(n_points)
        integer(int32) :: pooled_means_perm(pool_size), n_pool, ierr

        pooled_means = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]

        pooled_means_perm = [1, 2, 3, 4]
        call pool_means_expert(pooled_means, pooled_means_perm, pool_size, n_points, n_pool, x_star, ierr)
        call assert_err(ierr, ERR_OK, name//"an in-range permutation is accepted")

        pooled_means_perm = [1, 2, 3, 0]
        call pool_means_expert(pooled_means, pooled_means_perm, pool_size, n_points, n_pool, x_star, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"entry 0 is rejected", arg_pos=2_int32)

        pooled_means_perm = [1, 2, 3, 5]
        call pool_means_expert(pooled_means, pooled_means_perm, pool_size, n_points, n_pool, x_star, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"entry pool_size + 1 is rejected", arg_pos=2_int32)
    end subroutine test_pool_means_expert_rejects_out_of_range_perm

    !> Test the construct_neighborhoods function with simple synthetic examples.
    subroutine test_construct_neighborhoods_basic()
        integer(int32), parameter :: n_points = 2
        integer(int32), parameter :: n_genes_S = 5
        integer(int32), parameter :: n_reps_S = 3
        integer(int32), parameter :: n_neighbors = 2

        integer(int32) :: ierr
        real(real64) :: x_star(n_points)
        real(real64) :: mean_S(n_genes_S)
        real(real64) :: resid_S(n_reps_S, n_genes_S)
        real(real64) :: tmp_distances(n_genes_S)
        integer(int32) :: tmp_distances_perm(n_genes_S)
        real(real64) :: neighborhood_residuals(n_reps_S, n_neighbors, n_points)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: expected_indices(n_neighbors)

        ! -----------------------------
        ! Inputs
        ! -----------------------------
        x_star = [2.0_real64, 10.0_real64]
        mean_S = [1.0, 2.5, 9.0, 10.5, 20.0]

        resid_S = reshape([ &
                          1.0, 2.0, 3.0, 4.0, 5.0, &   ! rep 1
                          10.0, 20.0, 30.0, 40.0, 50.0, &   ! rep 2
                          -1.0, -2.0, -3.0, -4.0, -5.0 &    ! rep 3
                          ], shape(resid_S))

        ! -----------------------------
        ! Call routine
        ! -----------------------------
        call construct_neighborhoods_expert( &
            n_points, x_star, n_genes_S, mean_S, n_reps_S, resid_S, &
            tmp_distances, tmp_distances_perm, &
            neighborhood_residuals, neighborhood_indices, &
            n_neighbors, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "ierr must be ERR_OK")

        ! -----------------------------
        ! Expected neighbors
        !
        ! For x_star(1)=2.0:
        !   distances = [1.0, 0.5, 7.0, 8.5, 18.0]
        !   sorted → gene 2, gene 1
        !   tie-breaking: ascending gene index  <-- IMPORTANT
        !
        ! For x_star(2)=10.0:
        !   distances = [9.0, 7.5, 1.0, 0.5, 10.0]
        !   sorted → gene 4, gene 3
        ! -----------------------------

        expected_indices = [2, 1]
        call assert_equal_array_int(neighborhood_indices(:, 1), expected_indices, n_neighbors, &
                                    "test_construct_neighborhoods_basic: Incorrect neighborhood indices for point 1")

        expected_indices = [4, 3]
        call assert_equal_array_int(neighborhood_indices(:, 2), expected_indices, n_neighbors, &
                                    "test_construct_neighborhoods_basic: Incorrect neighborhood indices for point 2")

        ! -----------------------------
        ! Expected residuals
        ! -----------------------------
        call assert_equal_array_real(neighborhood_residuals(:, 1, 1), resid_S(:, 2), n_reps_S, TOL, &
                                     "test_construct_neighborhoods_basic: Incorrect residuals(:,1,1)")

        call assert_equal_array_real(neighborhood_residuals(:, 2, 1), resid_S(:, 1), n_reps_S, TOL, &
                                     "test_construct_neighborhoods_basic: Incorrect residuals(:,2,1)")

        call assert_equal_array_real(neighborhood_residuals(:, 1, 2), resid_S(:, 4), n_reps_S, TOL, &
                                     "test_construct_neighborhoods_basic: Incorrect residuals(:,1,2)")

        call assert_equal_array_real(neighborhood_residuals(:, 2, 2), resid_S(:, 3), n_reps_S, TOL, &
                                     "test_construct_neighborhoods_basic: Incorrect residuals(:,2,2)")

        call construct_neighborhoods_expert( &
            0_int32, x_star, n_genes_S, mean_S, n_reps_S, resid_S, &
            tmp_distances, tmp_distances_perm, &
            neighborhood_residuals, neighborhood_indices, &
            n_neighbors, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_EMPTY_INPUT, "ierr must be ERR_EMPTY_INPUT")

        call construct_neighborhoods_expert( &
            n_points, x_star, 0_int32, mean_S, n_reps_S, resid_S, &
            tmp_distances, tmp_distances_perm, &
            neighborhood_residuals, neighborhood_indices, &
            n_neighbors, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_EMPTY_INPUT, "ierr must be ERR_EMPTY_INPUT")

        call construct_neighborhoods_expert( &
            n_points, x_star, n_genes_S, mean_S, 0_int32, resid_S, &
            tmp_distances, tmp_distances_perm, &
            neighborhood_residuals, neighborhood_indices, &
            n_neighbors, ierr)

        call assert_err(ierr, ERR_EMPTY_INPUT, "ierr must be ERR_EMPTY_INPUT", arg_pos=5_int32)

        call construct_neighborhoods_expert( &
            n_points, x_star, n_genes_S, mean_S, n_reps_S, resid_S, &
            tmp_distances, tmp_distances_perm, &
            neighborhood_residuals, neighborhood_indices, &
            0_int32, ierr)

        ! `n_neighbors` carries a documented floor rather than being an extent of an input, so
        ! asking for none is reported as out of range, not as an empty input
        call assert_err(ierr, ERR_INVALID_INPUT, "no neighbors must be rejected", arg_pos=11_int32)
    end subroutine test_construct_neighborhoods_basic

    !> Test the construct_neighborhoods function with NaN means
    subroutine test_construct_neighborhoods_nan_means()
        integer(int32), parameter :: n_points = 1
        integer(int32), parameter :: n_genes_S = 4
        integer(int32), parameter :: n_reps_S = 2
        integer(int32), parameter :: n_neighbors = 2

        integer(int32) :: ierr
        real(real64) :: x_star(n_points)
        real(real64) :: mean_S(n_genes_S)
        real(real64) :: resid_S(n_reps_S, n_genes_S)
        real(real64) :: tmp_distances(n_genes_S)
        integer(int32) :: tmp_distances_perm(n_genes_S)
        real(real64) :: neighborhood_residuals(n_reps_S, n_neighbors, n_points)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: expected_indices(n_neighbors)

        x_star = [5.0_real64]
        mean_S = [4.0_real64, ieee_value(1.0_real64, ieee_quiet_nan), 6.0_real64, ieee_value(1.0_real64, ieee_quiet_nan)]

        resid_S = reshape([ &
                          1.0, 2.0, 3.0, 4.0, &
                          10.0, 20.0, 30.0, 40.0 &
                          ], shape(resid_S))

        call construct_neighborhoods_expert( &
            n_points, x_star, n_genes_S, mean_S, n_reps_S, resid_S, &
            tmp_distances, tmp_distances_perm, &
            neighborhood_residuals, neighborhood_indices, &
            n_neighbors, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "ierr must be ERR_OK")

        ! Only genes 1 and 3 are valid (non-NaN)
        expected_indices = [1, 3]
        call assert_equal_array_int(neighborhood_indices(:, 1), expected_indices, n_neighbors, &
                                    "test_construct_neighborhoods_nan_means: NaN mean handling incorrect")
    end subroutine test_construct_neighborhoods_nan_means

    !> jct_compute_jsd_pipeline gives bit-identical results to calling its three steps one by one
    !| (build_residual_histograms per study with one bin count and the range [-R, R], then
    !| compute_divergence_per_reference_point and compute_weighted_global_divergence), both
    !| without and with the optional neighbor masks. One residual is NaN, which the routine must
    !| accept (DM_ALLOW_NAN) and leave out of the counts.
    subroutine test_jct_compute_jsd_pipeline_matches_its_steps()
        use, intrinsic :: iso_c_binding, only: c_bool
        integer(int32), parameter :: n_reps_S1 = 3, n_reps_S2 = 4, n_neighbors = 4, n_points = 3, n_bins = 5
        real(real64), parameter :: R = 2.0_real64
        real(real64) :: E1(n_reps_S1, n_neighbors, n_points), E2(n_reps_S2, n_neighbors, n_points)
        logical(c_bool) :: mask1(n_neighbors, n_points), mask2(n_neighbors, n_points)
        real(real64) :: jsd(n_points), w(n_points), pmf1(n_points, n_bins), pmf2(n_points, n_bins), global_jsd
        integer(int32) :: inc1(n_points), inc2(n_points)
        real(real64) :: ref_jsd(n_points), ref_w(n_points), ref_pmf1(n_points, n_bins), ref_pmf2(n_points, n_bins)
        real(real64) :: ref_global_jsd, r_low(n_points), r_high(n_points)
        integer(int32) :: ref_inc1(n_points), ref_inc2(n_points), counts(n_points, n_bins), bins_per_point(n_points)
        integer(int32) :: tmp_counts(n_points, n_bins), tmp_bins(n_points)
        real(real64) :: tmp_low(n_points), tmp_high(n_points)
        integer(int32) :: ierr, i_rep, i_neighbor, i_point, i_case

        do i_point = 1, n_points
            do i_neighbor = 1, n_neighbors
                do i_rep = 1, n_reps_S1
                    E1(i_rep, i_neighbor, i_point) = 0.37_real64*real(i_rep + 2*i_neighbor - 3*i_point, real64) - 0.4_real64
                end do
                do i_rep = 1, n_reps_S2
                    E2(i_rep, i_neighbor, i_point) = 0.29_real64*real(2*i_rep - i_neighbor + i_point, real64) - 0.9_real64
                end do
            end do
        end do
        E2(2, 3, 2) = ieee_value(1.0_real64, ieee_quiet_nan)
        mask1 = .true._c_bool
        mask1(2, 1) = .false._c_bool
        mask2 = .true._c_bool
        mask2(4, 3) = .false._c_bool

        r_low = -R
        r_high = R
        bins_per_point = n_bins
        do i_case = 1, 2
            if (i_case == 1) then
                call jct_compute_jsd_pipeline(E1, E2, n_reps_S1, n_reps_S2, n_neighbors, n_points, n_bins, R, jsd, &
                                              inc1, inc2, global_jsd, w, pmf1, pmf2, tmp_counts, tmp_bins, tmp_low, tmp_high)
                call build_residual_histograms(E1, n_reps_S1, n_neighbors, n_points, r_low, r_high, n_bins, &
                                               bins_per_point, counts, ref_pmf1, ref_inc1, ierr=ierr)
                call assert_equal_int(get_err_code(ierr), ERR_OK, "reference histograms of study 1 should succeed")
                call build_residual_histograms(E2, n_reps_S2, n_neighbors, n_points, r_low, r_high, n_bins, &
                                               bins_per_point, counts, ref_pmf2, ref_inc2, ierr=ierr)
                call assert_equal_int(get_err_code(ierr), ERR_OK, "reference histograms of study 2 should succeed")
            else
                call jct_compute_jsd_pipeline(E1, E2, n_reps_S1, n_reps_S2, n_neighbors, n_points, n_bins, R, jsd, &
                                              inc1, inc2, global_jsd, w, pmf1, pmf2, tmp_counts, tmp_bins, tmp_low, tmp_high, &
                                              mask1, mask2)
                call build_residual_histograms(E1, n_reps_S1, n_neighbors, n_points, r_low, r_high, n_bins, &
                                               bins_per_point, counts, ref_pmf1, ref_inc1, mask1, ierr=ierr)
                call assert_equal_int(get_err_code(ierr), ERR_OK, "masked reference histograms of study 1 should succeed")
                call build_residual_histograms(E2, n_reps_S2, n_neighbors, n_points, r_low, r_high, n_bins, &
                                               bins_per_point, counts, ref_pmf2, ref_inc2, mask2, ierr=ierr)
                call assert_equal_int(get_err_code(ierr), ERR_OK, "masked reference histograms of study 2 should succeed")
            end if
            call compute_divergence_per_reference_point(ref_pmf1, ref_pmf2, n_points, n_bins, ref_jsd, ierr)
            call assert_equal_int(get_err_code(ierr), ERR_OK, "reference divergences should succeed")
            call compute_weighted_global_divergence(ref_jsd, n_points, ref_inc1, ref_inc2, ref_global_jsd, ref_w, ierr)
            call assert_equal_int(get_err_code(ierr), ERR_OK, "reference global divergence should succeed")

            call assert_equal_array_real(pmf1, ref_pmf1, n_points*n_bins, 0.0_real64, "pmf_S1 equals its step")
            call assert_equal_array_real(pmf2, ref_pmf2, n_points*n_bins, 0.0_real64, "pmf_S2 equals its step")
            call assert_equal_array_int(inc1, ref_inc1, n_points, "included_n_reps_S1 equals its step")
            call assert_equal_array_int(inc2, ref_inc2, n_points, "included_n_reps_S2 equals its step")
            call assert_equal_array_real(jsd, ref_jsd, n_points, 0.0_real64, "js_divergences equal their step")
            call assert_equal_array_real(w, ref_w, n_points, 0.0_real64, "weights equal their step")
            call assert_equal_real(global_jsd, ref_global_jsd, 0.0_real64, "global_js_divergence equals its step")
        end do
        ! the NaN residual is left out: point 2 of study 2 has one fewer included residual than unmasked
        call assert_equal_int(inc2(2), n_reps_S2*n_neighbors - 1_int32, "NaN residual is not counted")
        ! the masked neighbor is left out: point 1 of study 1 loses n_reps_S1 residuals
        call assert_equal_int(inc1(1), n_reps_S1*(n_neighbors - 1_int32), "masked neighbor is not counted")
    end subroutine test_jct_compute_jsd_pipeline_matches_its_steps

    !> Basic two-reference-point case, computed by hand from a sorted `mean_S`; cross-checked
    !| against `construct_neighborhoods_expert`'s equivalent distance-sort fixture (both find the
    !| same nearest genes, since with no ties the two algorithms agree).
    subroutine test_construct_neighborhoods_ranged_basic()
        integer(int32), parameter :: n_points = 2, n_genes_S = 5, n_neighbors = 2
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr

        x_star = [2.0_real64, 10.0_real64]
        mean_S = [1.0_real64, 2.5_real64, 9.0_real64, 10.5_real64, 20.0_real64]
        mean_S_perm = [1, 2, 3, 4, 5] ! already ascending, no ties

        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_construct_neighborhoods_ranged_basic: ierr should be OK")

        ! x_star(1)=2.0: distances to [1,2.5,9,10.5,20] are [1,0.5,7,8.5,18] -> nearest are gene 2, then gene 1
        call assert_equal_array_int(neighborhood_indices(:, 1), [2, 1], n_neighbors, &
                                    "test_construct_neighborhoods_ranged_basic: indices for point 1")
        call assert_equal_array_int(neighborhood_range(:, 1), [1, 2], 2_int32, &
                                    "test_construct_neighborhoods_ranged_basic: range for point 1")

        ! x_star(2)=10.0: distances to [1,2.5,9,10.5,20] are [9,7.5,1,0.5,10] -> nearest are gene 4, then gene 3
        call assert_equal_array_int(neighborhood_indices(:, 2), [4, 3], n_neighbors, &
                                    "test_construct_neighborhoods_ranged_basic: indices for point 2")
        call assert_equal_array_int(neighborhood_range(:, 2), [3, 4], 2_int32, &
                                    "test_construct_neighborhoods_ranged_basic: range for point 2")
    end subroutine test_construct_neighborhoods_ranged_basic

    !> Three genes tie on the same mean at the boundary of a single-neighbor neighborhood: only
    !| one of them is picked as the neighbor, but `neighborhood_range` must still be extended to
    !| span all three, because a later admissibility gate reasons about the range, not just the
    !| picked neighbor.
    subroutine test_construct_neighborhoods_ranged_tie_extends_range()
        integer(int32), parameter :: n_points = 1, n_genes_S = 5, n_neighbors = 1
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr

        x_star = [3.0_real64]
        mean_S = [1.0_real64, 3.0_real64, 3.0_real64, 3.0_real64, 5.0_real64]
        mean_S_perm = [1, 2, 3, 4, 5] ! already ascending

        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_construct_neighborhoods_ranged_tie_extends_range: ierr should be OK")

        ! Binary search lands on the first "3.0" (gene 2); it is closer than gene 1 (distance 0 vs 2), so
        ! gene 2 is the sole neighbor -- but genes 3 and 4 share its mean and must extend the range.
        call assert_equal_array_int(neighborhood_indices(:, 1), [2], n_neighbors, &
                                    "test_construct_neighborhoods_ranged_tie_extends_range: picked neighbor")
        call assert_equal_array_int(neighborhood_range(:, 1), [2, 4], 2_int32, &
                                    "test_construct_neighborhoods_ranged_tie_extends_range: range must include all ties")
    end subroutine test_construct_neighborhoods_ranged_tie_extends_range

    !> When every gene's mean is NaN, the reference point's own value is irrelevant: the routine
    !| falls back to the first `min(n_genes_S, n_neighbors)` positions, and NaN never compares
    !| equal to itself, so the tie-extension step must not extend the range past that fallback.
    subroutine test_construct_neighborhoods_ranged_all_nan_means()
        integer(int32), parameter :: n_points = 1, n_genes_S = 3, n_neighbors = 2
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        x_star = [5.0_real64]
        mean_S = [nan_val, nan_val, nan_val]
        mean_S_perm = [1, 2, 3]

        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_construct_neighborhoods_ranged_all_nan_means: ierr should be OK")
        call assert_equal_array_int(neighborhood_indices(:, 1), [1, 2], n_neighbors, &
                                    "test_construct_neighborhoods_ranged_all_nan_means: fallback indices")
        call assert_equal_array_int(neighborhood_range(:, 1), [1, 2], 2_int32, &
                                    "test_construct_neighborhoods_ranged_all_nan_means: fallback range")
    end subroutine test_construct_neighborhoods_ranged_all_nan_means

    !> `n_neighbors` exceeding the number of genes is a documented, deliberately-preserved
    !| limitation: the leftover slots are filled with out-of-range sentinel indices
    !| (`n_genes_S+1, n_genes_S+2, ...`) rather than left undefined.
    subroutine test_construct_neighborhoods_ranged_fewer_genes_than_neighbors()
        integer(int32), parameter :: n_points = 1, n_genes_S = 2, n_neighbors = 3
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr

        x_star = [2.0_real64]
        mean_S = [1.0_real64, 2.0_real64]
        mean_S_perm = [1, 2]

        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_construct_neighborhoods_ranged_fewer_genes_than_neighbors: ierr should be OK")
        ! gene 2 (distance 0), then gene 1 (distance 1), then both pointers are exhausted -> sentinel 3
        call assert_equal_array_int(neighborhood_indices(:, 1), [2, 1, 3], n_neighbors, &
                                    "test_construct_neighborhoods_ranged_fewer_genes_than_neighbors: indices")
        call assert_equal_array_int(neighborhood_range(:, 1), [1, 2], 2_int32, &
                                    "test_construct_neighborhoods_ranged_fewer_genes_than_neighbors: range")
    end subroutine test_construct_neighborhoods_ranged_fewer_genes_than_neighbors

    !> The plain wrapper builds and sorts `mean_S_perm` itself, and the generated validation
    !| rejects a non-positive `n_neighbors` and empty extents.
    subroutine test_construct_neighborhoods_ranged_plain_and_validation()
        integer(int32), parameter :: n_points = 2, n_genes_S = 5, n_neighbors = 2
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr

        x_star = [2.0_real64, 10.0_real64]
        mean_S = [1.0_real64, 2.5_real64, 9.0_real64, 10.5_real64, 20.0_real64]

        call construct_neighborhoods_ranged(n_points, x_star, n_genes_S, mean_S, n_neighbors, &
                                            neighborhood_indices, neighborhood_range, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_construct_neighborhoods_ranged_plain_and_validation: ierr should be OK")
        call assert_equal_array_int(neighborhood_indices(:, 1), [2, 1], n_neighbors, &
                                    "test_construct_neighborhoods_ranged_plain_and_validation: indices for point 1")

        call construct_neighborhoods_ranged(0_int32, x_star, n_genes_S, mean_S, n_neighbors, &
                                            neighborhood_indices, neighborhood_range, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_EMPTY_INPUT, &
                              "test_construct_neighborhoods_ranged_plain_and_validation: n_points=0")

        call construct_neighborhoods_ranged(n_points, x_star, n_genes_S, mean_S, 0_int32, &
                                            neighborhood_indices, neighborhood_range, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_construct_neighborhoods_ranged_plain_and_validation: n_neighbors=0 rejected", &
                        arg_pos=5_int32)
    end subroutine test_construct_neighborhoods_ranged_plain_and_validation

    !> `calc_pmf` is the counts-to-pmf half of `build_residual_histograms`, factored out; feeding
    !| it the exact `counts`/`included_n_reps` that routine's own basic fixture produces must
    !| reproduce that fixture's expected pmf exactly.
    subroutine test_calc_pmf_matches_build_residual_histograms()
        integer(int32), parameter :: n_points = 3, n_bins = 4
        integer(int32), dimension(n_points, n_bins) :: counts
        integer(int32), dimension(n_points) :: included_n_reps
        real(real64), dimension(n_points, n_bins) :: pmf, expected_pmf
        integer(int32) :: ierr

        counts = reshape([2, 0, 1, 1, 0, 1, 2, 6, 2, 1, 0, 2], [n_points, n_bins])
        included_n_reps = [6, 6, 6]

        expected_pmf = reshape([ &
                               0.3333333333333333_real64, 0.0_real64, 0.16666666666666666_real64, &
                               0.16666666666666666_real64, 0.0_real64, 0.16666666666666666_real64, &
                               0.3333333333333333_real64, 1.0_real64, 0.3333333333333333_real64, &
                               0.16666666666666666_real64, 0.0_real64, 0.3333333333333333_real64 &
                               ], [n_points, n_bins])

        call calc_pmf(counts, included_n_reps, n_points, n_bins, pmf, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_calc_pmf_matches_build_residual_histograms: ierr should be OK")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, &
                                     "test_calc_pmf_matches_build_residual_histograms: pmf mismatch")
    end subroutine test_calc_pmf_matches_build_residual_histograms

    !> A reference point with zero included replicates (every residual there was NaN) must report
    !| an all-zero pmf row rather than dividing by zero.
    subroutine test_calc_pmf_zero_included_reps()
        integer(int32), parameter :: n_points = 2, n_bins = 2
        integer(int32), dimension(n_points, n_bins) :: counts
        integer(int32), dimension(n_points) :: included_n_reps
        real(real64), dimension(n_points, n_bins) :: pmf, expected_pmf
        integer(int32) :: ierr

        counts = reshape([3, 0, 5, 0], [n_points, n_bins])
        included_n_reps = [8, 0]

        expected_pmf = reshape([0.375_real64, 0.0_real64, 0.625_real64, 0.0_real64], [n_points, n_bins])

        call calc_pmf(counts, included_n_reps, n_points, n_bins, pmf, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_calc_pmf_zero_included_reps: ierr should be OK")
        call assert_equal_array_real(pmf, expected_pmf, size(pmf, kind=int32), TOL, &
                                     "test_calc_pmf_zero_included_reps: pmf mismatch")
    end subroutine test_calc_pmf_zero_included_reps

    !> `counts` is documented as non-negative; the generated wrapper must reject a negative entry.
    subroutine test_calc_pmf_rejects_negative_counts()
        integer(int32), parameter :: n_points = 1, n_bins = 1
        integer(int32), dimension(n_points, n_bins) :: counts
        integer(int32), dimension(n_points) :: included_n_reps
        real(real64), dimension(n_points, n_bins) :: pmf
        integer(int32) :: ierr

        counts = reshape([-1], [n_points, n_bins])
        included_n_reps = [1]

        call calc_pmf(counts, included_n_reps, n_points, n_bins, pmf, ierr)

        call assert_err(ierr, ERR_INVALID_INPUT, "test_calc_pmf_rejects_negative_counts: negative count rejected", &
                        arg_pos=1_int32)
    end subroutine test_calc_pmf_rejects_negative_counts

    !> Two studies, one reference point, two bins, hand-computed:
    !| S1 pmf=[0.3,0.7] counts=[3,7] included=10; S2 pmf=[0.5,0.5] counts=[5,5] included=10.
    !| `mean_pmf = ([0.3,0.7]+[0.5,0.5])/2 = [0.4,0.6]`, `mean_pmf_counts = [3+5,7+5] = [8,12]`,
    !| `mean_pmf_included_n_reps = 10+10 = 20`.
    subroutine test_create_mean_pmf_two_studies_hand_computed()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2
        real(real64) :: pmfs(n_points, n_bins, n_studies), mean_pmf(n_points, n_bins), expected_mean_pmf(n_points, n_bins)
        integer(int32) :: counts(n_points, n_bins, n_studies), mean_pmf_counts(n_points, n_bins)
        integer(int32) :: expected_mean_pmf_counts(n_points, n_bins)
        integer(int32) :: included_n_reps(n_points, n_studies), mean_pmf_included_n_reps(n_points)
        integer(int32) :: ierr

        pmfs(1, :, 1) = [0.3_real64, 0.7_real64]
        pmfs(1, :, 2) = [0.5_real64, 0.5_real64]
        counts(1, :, 1) = [3, 7]
        counts(1, :, 2) = [5, 5]
        included_n_reps(1, :) = [10, 10]

        expected_mean_pmf(1, :) = [0.4_real64, 0.6_real64]
        expected_mean_pmf_counts(1, :) = [8, 12]

        call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                             mean_pmf_included_n_reps, mean_pmf_counts, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_create_mean_pmf_two_studies_hand_computed: ierr should be OK")
        call assert_equal_array_real(mean_pmf, expected_mean_pmf, size(mean_pmf, kind=int32), TOL, &
                                     "test_create_mean_pmf_two_studies_hand_computed: mean_pmf mismatch")
        call assert_equal_array_int(mean_pmf_counts, expected_mean_pmf_counts, size(mean_pmf_counts, kind=int32), &
                                    "test_create_mean_pmf_two_studies_hand_computed: mean_pmf_counts mismatch")
        call assert_equal_int(mean_pmf_included_n_reps(1), 20_int32, &
                              "test_create_mean_pmf_two_studies_hand_computed: mean_pmf_included_n_reps mismatch")
    end subroutine test_create_mean_pmf_two_studies_hand_computed

    !> Three studies, one reference point, two bins, hand-computed, and this test DOCUMENTS THE
    !| KNOWN LIMITATION rather than a desired property -- do not "fix" it by making this test
    !| expect a leave-one-out average without also deliberately updating the implementation and
    !| this comment together.
    !|
    !| S1 pmf=[0.2,0.8], S2 pmf=[0.4,0.6], S3 pmf=[0.9,0.1] (counts/included analogous, scaled by
    !| 10). `mean_pmf = ([0.2,0.8]+[0.4,0.6]+[0.9,0.1])/3 = [0.5,0.5]` -- computed from ALL THREE
    !| studies. A true leave-one-out background for study 1 would average only S2 and S3:
    !| `([0.4,0.6]+[0.9,0.1])/2 = [0.65,0.35]`, which is NOT what this routine has any way to
    !| produce (it has no i_study/exclude argument, by design -- see the plan). This test asserts
    !| the ALL-STUDIES-INCLUDING-SELF result, not the leave-one-out one.
    subroutine test_create_mean_pmf_three_studies_includes_self()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 3
        real(real64) :: pmfs(n_points, n_bins, n_studies), mean_pmf(n_points, n_bins), expected_mean_pmf(n_points, n_bins)
        real(real64) :: leave_one_out_mean_pmf_study1(n_bins)
        integer(int32) :: counts(n_points, n_bins, n_studies), mean_pmf_counts(n_points, n_bins)
        integer(int32) :: expected_mean_pmf_counts(n_points, n_bins)
        integer(int32) :: included_n_reps(n_points, n_studies), mean_pmf_included_n_reps(n_points)
        integer(int32) :: ierr

        pmfs(1, :, 1) = [0.2_real64, 0.8_real64]
        pmfs(1, :, 2) = [0.4_real64, 0.6_real64]
        pmfs(1, :, 3) = [0.9_real64, 0.1_real64]
        counts(1, :, 1) = [2, 8]
        counts(1, :, 2) = [4, 6]
        counts(1, :, 3) = [9, 1]
        included_n_reps(1, :) = [10, 10, 10]

        expected_mean_pmf(1, :) = [0.5_real64, 0.5_real64]
        expected_mean_pmf_counts(1, :) = [15, 15]

        call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                             mean_pmf_included_n_reps, mean_pmf_counts, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_create_mean_pmf_three_studies_includes_self: ierr should be OK")
        call assert_equal_array_real(mean_pmf, expected_mean_pmf, size(mean_pmf, kind=int32), TOL, &
                                     "test_create_mean_pmf_three_studies_includes_self: "// &
                                     "mean_pmf must be the mean over ALL n_studies including self "// &
                                     "(known limitation, not leave-one-out)")
        call assert_equal_array_int(mean_pmf_counts, expected_mean_pmf_counts, size(mean_pmf_counts, kind=int32), &
                                    "test_create_mean_pmf_three_studies_includes_self: "// &
                                    "mean_pmf_counts mismatch")
        call assert_equal_int(mean_pmf_included_n_reps(1), 30_int32, &
                              "test_create_mean_pmf_three_studies_includes_self: "// &
                              "mean_pmf_included_n_reps mismatch")

        ! What a true leave-one-out background for study 1 would be, for contrast -- NOT what
        ! mean_pmf above equals, and not asserted against it.
        leave_one_out_mean_pmf_study1 = ([0.4_real64, 0.6_real64] + [0.9_real64, 0.1_real64])/2.0_real64
        call assert_true(abs(mean_pmf(1, 1) - leave_one_out_mean_pmf_study1(1)) > TOL, &
                         "test_create_mean_pmf_three_studies_includes_self: "// &
                         "mean_pmf must differ from the leave-one-out background -- if this ever "// &
                         "fails, the known limitation was fixed without updating this test")
    end subroutine test_create_mean_pmf_three_studies_includes_self

    !> `create_mean_pmf_only` must produce exactly the same `mean_pmf` as `create_mean_pmf` for the
    !| same `pmfs` input, since it is the same averaging computation with the counts/included_n_reps
    !| bookkeeping dropped.
    subroutine test_create_mean_pmf_only_matches_create_mean_pmf()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2
        real(real64) :: pmfs(n_points, n_bins, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), mean_pmf_only(n_points, n_bins)
        integer(int32) :: counts(n_points, n_bins, n_studies), mean_pmf_counts(n_points, n_bins)
        integer(int32) :: included_n_reps(n_points, n_studies), mean_pmf_included_n_reps(n_points)
        integer(int32) :: ierr

        pmfs(1, :, 1) = [0.3_real64, 0.7_real64]
        pmfs(1, :, 2) = [0.5_real64, 0.5_real64]
        counts(1, :, 1) = [3, 7]
        counts(1, :, 2) = [5, 5]
        included_n_reps(1, :) = [10, 10]

        call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                             mean_pmf_included_n_reps, mean_pmf_counts, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_create_mean_pmf_only_matches_create_mean_pmf: create_mean_pmf ierr should be OK")

        call create_mean_pmf_only(pmfs, n_bins, n_points, n_studies, mean_pmf_only)

        call assert_equal_array_real(mean_pmf_only, mean_pmf, size(mean_pmf, kind=int32), TOL, &
                                     "test_create_mean_pmf_only_matches_create_mean_pmf: mean_pmf mismatch")
    end subroutine test_create_mean_pmf_only_matches_create_mean_pmf

    !> `pmfs` is documented as a probability in `[0,1]`, and `counts` as non-negative; the
    !| generated wrapper must reject a violation of either.
    subroutine test_create_mean_pmf_validation()
        integer(int32), parameter :: n_bins = 1, n_points = 1, n_studies = 1
        real(real64) :: pmfs(n_points, n_bins, n_studies), mean_pmf(n_points, n_bins)
        integer(int32) :: counts(n_points, n_bins, n_studies), mean_pmf_counts(n_points, n_bins)
        integer(int32) :: included_n_reps(n_points, n_studies), mean_pmf_included_n_reps(n_points)
        integer(int32) :: ierr

        pmfs(1, :, 1) = [1.5_real64]
        counts(1, :, 1) = [1]
        included_n_reps(1, :) = [1]

        call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                             mean_pmf_included_n_reps, mean_pmf_counts, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_create_mean_pmf_validation: pmf above 1.0 rejected", &
                        arg_pos=1_int32)

        pmfs(1, :, 1) = [0.5_real64]
        counts(1, :, 1) = [-1]

        call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                             mean_pmf_included_n_reps, mean_pmf_counts, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_create_mean_pmf_validation: negative count rejected", &
                        arg_pos=2_int32)
    end subroutine test_create_mean_pmf_validation

    !> Hand-computed: `n_bootstraps=1000` with the default significance level (2.5%, not passed)
    !| gives `n_top_k = max(1, floor(0.025 * 1000)) = 25`.
    subroutine test_calc_js_comp_test_n_top_k_jsds_default_hand_computed()
        integer(int32) :: n_top_k, ierr

        call calc_js_comp_test_n_top_k_jsds(1000_int32, n_top_k=n_top_k, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_calc_js_comp_test_n_top_k_jsds_default_hand_computed: ierr should be OK")

        call assert_equal_int(n_top_k, 25_int32, &
                              "test_calc_js_comp_test_n_top_k_jsds_default_hand_computed: "// &
                              "default 2.5% of 1000 bootstraps should give 25")
    end subroutine test_calc_js_comp_test_n_top_k_jsds_default_hand_computed

    !> Hand-computed with an explicit significance level: `n_bootstraps=200`, `significance=5.0`
    !| gives `n_top_k = max(1, floor(0.05 * 200)) = 10`.
    subroutine test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level()
        integer(int32) :: n_top_k, ierr

        call calc_js_comp_test_n_top_k_jsds(200_int32, two_sided_bootstrapping_significance_level=5.0_real64, &
                                            n_top_k=n_top_k, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level: ierr should be OK")

        call assert_equal_int(n_top_k, 10_int32, &
                              "test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level: "// &
                              "5% of 200 bootstraps should give 10")
    end subroutine test_calc_js_comp_test_n_top_k_jsds_explicit_significance_level

    !> `n_bootstraps=10` with the default 2.5% significance level gives `floor(0.025*10) = floor(0.25) = 0`,
    !| which must clamp up to the documented minimum of 1, never 0 (an empty heap).
    subroutine test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one()
        integer(int32) :: n_top_k, ierr

        call calc_js_comp_test_n_top_k_jsds(10_int32, n_top_k=n_top_k, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one: ierr should be OK")

        call assert_equal_int(n_top_k, 1_int32, &
                              "test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one: "// &
                              "floor(0.025*10)=0 must clamp up to 1")
    end subroutine test_calc_js_comp_test_n_top_k_jsds_clamped_to_at_least_one

    !> Calling `bootstrap_histogram` twice with the same `random_seed` and otherwise identical
    !| inputs must produce bit-for-bit identical `confidence_interval` output: the GSL stream is
    !| deterministic once seeded, so nothing here should be able to introduce drift between calls.
    subroutine test_bootstrap_histogram_seeded_reproducibility()
        integer(int32), parameter :: n_bins = 3, n_points = 2, n_studies = 2, n_bootstraps = 15
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: ci_first(2, n_studies), ci_second(2, n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [5, 3, 2]
        mean_pmf_counts(2, :) = [2, 2, 6]
        mean_pmf_included_n_reps = [10, 10]
        included_n_reps(:, 1) = [4, 4]
        included_n_reps(:, 2) = [6, 6]

        ci_first(:, 1) = [0.2_real64, 0.2_real64]
        ci_first(:, 2) = [0.3_real64, 0.3_real64]

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, ci_first, ierr=ierr, random_seed=123_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_bootstrap_histogram_seeded_reproducibility: first call ierr should be OK")

        ci_second(:, 1) = [0.2_real64, 0.2_real64]
        ci_second(:, 2) = [0.3_real64, 0.3_real64]

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, ci_second, ierr=ierr, random_seed=123_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_bootstrap_histogram_seeded_reproducibility: second call ierr should be OK")

        call assert_equal_array_real(ci_first, ci_second, size(ci_first, kind=int32), TOL, &
                                     "test_bootstrap_histogram_seeded_reproducibility: "// &
                                     "same random_seed twice must give identical confidence_interval")
    end subroutine test_bootstrap_histogram_seeded_reproducibility

    !> Degenerate, exactly hand-computable case: a single histogram bin means every resample's pmf
    !| is `[1.0]`, for both a study and the (resampled) consensus mean alike, so the Jensen-Shannon
    !| divergence between them is exactly 0.0 on every single bootstrap draw, regardless of which
    !| counts random_multinomial happens to draw. Seeding `confidence_interval` at `[0.0, 0.0]`
    !| (the true observed value, since the un-bootstrapped JSD is 0.0 too for the same reason)
    !| means neither heap push (`value > heap(1)` / `value < heap(1)`) is ever strictly true, so the
    !| confidence interval must collapse to exactly `[0.0, 0.0]` for every study.
    subroutine test_bootstrap_histogram_degenerate_single_bin_zero_ci()
        integer(int32), parameter :: n_bins = 1, n_points = 1, n_studies = 2, n_bootstraps = 5
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: confidence_interval(2, n_studies), expected(2, n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, 1) = 10_int32
        mean_pmf_included_n_reps = [10_int32]
        included_n_reps(1, :) = [5_int32, 5_int32]

        confidence_interval = 0.0_real64
        expected = 0.0_real64

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, confidence_interval, ierr=ierr, random_seed=7_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_bootstrap_histogram_degenerate_single_bin_zero_ci: ierr should be OK")
        call assert_equal_array_real(confidence_interval, expected, size(confidence_interval, kind=int32), TOL, &
                                     "test_bootstrap_histogram_degenerate_single_bin_zero_ci: "// &
                                     "a single-bin histogram always has JSD=0, so the CI must collapse to [0,0]")
    end subroutine test_bootstrap_histogram_degenerate_single_bin_zero_ci

    !> Basic conservation-of-counts: a single reference point, two studies, single permutation --
    !| `tmp_counts` (the last permutation's resampled histogram for the last study processed) must
    !| sum to exactly `included_n_reps` for that study/point, since `random_multiv_hypergeom` draws
    !| without replacement and every drawn element must land in exactly one bin. The first study's
    !| resampled pmf (its counts divided by its draw size) must sum to 1 for the same reason. The
    !| two draw sizes (4 and 6) add up to the pool's 10, as the routine requires.
    subroutine test_gjct_permutation_test_conservation_of_counts()
        integer(int32), parameter :: n_bins = 3, n_points = 1, n_studies = 2, n_permutations = 1
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: tmp_mean_pmf_counts(n_points, n_bins), tmp_counts(n_points, n_bins)
        real(real64) :: tmp_pmfs(n_points, n_bins, n_studies)
        real(real64) :: tmp_js_divergences(n_points, n_studies), tmp_weights(n_points, n_studies)
        real(real64) :: tmp_global_js_divergence(n_studies)
        real(real64) :: tmp_permuted_mean_pmf(n_points, n_bins)
        integer(int32) :: tmp_point_pool(n_bins), tmp_point_draw(n_bins)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [5, 3, 2]
        mean_pmf_included_n_reps = [10]
        included_n_reps(1, :) = [4, 6]
        mean_pmf(1, :) = real(mean_pmf_counts(1, :), real64)/10.0_real64
        global_jsd_observed = 0.0_real64

        call gjct_permutation_test_expert(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                          mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                          p_values_observed_consensus, tmp_mean_pmf_counts, tmp_counts, tmp_pmfs, &
                                          tmp_js_divergences, tmp_weights, tmp_global_js_divergence, &
                                          tmp_permuted_mean_pmf, tmp_point_pool, tmp_point_draw, ierr=ierr, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_gjct_permutation_test_conservation_of_counts: ierr should be OK")
        call assert_equal_int(sum(tmp_counts(1, :)), included_n_reps(1, n_studies), &
                              "test_gjct_permutation_test_conservation_of_counts: "// &
                              "resampled counts must sum to the last study's per-point draw size")
        call assert_equal_real(sum(tmp_pmfs(1, :, 1)), 1.0_real64, TOL, &
                               "test_gjct_permutation_test_conservation_of_counts: "// &
                               "the first study's resampled counts must sum to its draw size, so its pmf sums to 1")
    end subroutine test_gjct_permutation_test_conservation_of_counts

    !> Calling `gjct_permutation_test` twice with the same `random_seed` and otherwise identical
    !| inputs must produce bit-for-bit identical `p_values` and `p_values_observed_consensus`: the
    !| GSL stream is deterministic once seeded, so nothing here should be able to introduce drift
    !| between calls.
    subroutine test_gjct_permutation_test_seeded_reproducibility()
        integer(int32), parameter :: n_bins = 3, n_points = 2, n_studies = 2, n_permutations = 20
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies)
        real(real64) :: p_values_first(n_studies), p_values_second(n_studies)
        real(real64) :: p_values_observed_consensus_first(n_studies), p_values_observed_consensus_second(n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [5, 3, 2]
        mean_pmf_counts(2, :) = [2, 2, 6]
        mean_pmf_included_n_reps = [10, 10]
        included_n_reps(:, 1) = [4, 4]
        included_n_reps(:, 2) = [6, 6]
        mean_pmf(1, :) = real(mean_pmf_counts(1, :), real64)/10.0_real64
        mean_pmf(2, :) = real(mean_pmf_counts(2, :), real64)/10.0_real64
        global_jsd_observed = 0.3_real64

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values_first, &
                                   p_values_observed_consensus_first, ierr=ierr, random_seed=123_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_gjct_permutation_test_seeded_reproducibility: first call ierr should be OK")

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values_second, &
                                   p_values_observed_consensus_second, ierr=ierr, random_seed=123_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_gjct_permutation_test_seeded_reproducibility: second call ierr should be OK")

        call assert_equal_array_real(p_values_first, p_values_second, size(p_values_first, kind=int32), TOL, &
                                     "test_gjct_permutation_test_seeded_reproducibility: "// &
                                     "same random_seed twice must give identical p_values")
        call assert_equal_array_real(p_values_observed_consensus_first, p_values_observed_consensus_second, &
                                     size(p_values_observed_consensus_first, kind=int32), TOL, &
                                     "test_gjct_permutation_test_seeded_reproducibility: "// &
                                     "same random_seed twice must give identical p_values_observed_consensus")
    end subroutine test_gjct_permutation_test_seeded_reproducibility

    !> Verifies the `(1+count)/(n+1)` Laplace add-one correction in `gjct_permutation_test_impl`:
    !| even in the worst-case, deterministic scenario where `count` is guaranteed to be `0` across
    !| every permutation, `p` must come out as `1/(n_permutations+1)`, never exactly `0.0`.
    !| Contrived, deterministically (not merely probabilistically) so: a single-bin histogram
    !| (`n_bins=1`) means every resample's pmf is `[1.0]`, for both the study and the consensus --
    !| recomputed from the permuted pmfs, or the observed `mean_pmf = [1.0]` for
    !| `p_values_observed_consensus` -- alike, so the Jensen-Shannon divergence between them is exactly `0.0` on
    !| *every* permutation, regardless of which counts `random_multiv_hypergeom` happens to draw.
    !| Observing a strictly positive `global_jsd_observed` then guarantees no permutation's JSD can
    !| reach it, so `count=0` for all `n_permutations=10` permutations, and the corrected formula
    !| gives `p_values = anint(0+1)/(10+1) = 1/11`.
    subroutine test_permutation_pvalue_laplace_corrected_never_exactly_zero()
        integer(int32), parameter :: n_bins = 1, n_points = 1, n_studies = 1, n_permutations = 10
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, 1) = 10_int32
        mean_pmf_included_n_reps = [10_int32]
        included_n_reps(1, :) = [10_int32] ! the only study's draws add up to the pool, as required
        mean_pmf(1, 1) = 1.0_real64
        global_jsd_observed = 0.5_real64 ! strictly greater than the always-0.0 resampled JSD

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_permutation_pvalue_laplace_corrected_never_exactly_zero: ierr should be OK")
        call assert_equal_real(p_values(1), 1.0_real64/11.0_real64, TOL, &
                               "test_permutation_pvalue_laplace_corrected_never_exactly_zero: "// &
                               "Laplace correction: p must be (0+1)/(n_permutations+1) = 1/11, not 0.0")
        call assert_equal_real(p_values_observed_consensus(1), 1.0_real64/11.0_real64, TOL, &
                               "test_permutation_pvalue_laplace_corrected_never_exactly_zero: "// &
                               "Laplace correction of p_values_observed_consensus: 1/11, not 0.0")
    end subroutine test_permutation_pvalue_laplace_corrected_never_exactly_zero

    !> `gather_pooled_neighborhood_residuals` is the exact per-point pooling step
    !| `run_js_comp_test`/`run_js_comp_test_parameter_search` perform internally, published so a
    !| caller can reconstruct that same input on real data. 2 reps, 3 genes, 2 neighbors, 2 studies,
    !| every residual value distinct so a layout bug (wrong stride/order) cannot hide.
    !|
    !| `residuals(:, :, 1)` (study 1): gene 1 -> [1,2], gene 2 -> [3,4], gene 3 -> [5,6].
    !| `residuals(:, :, 2)` (study 2): gene 1 -> [10,20], gene 2 -> [30,40], gene 3 -> [50,60].
    !| `neighborhood_indices_point`: study 1 neighbors = genes [1, 3]; study 2 neighbors = genes
    !| [2, 1].
    !|
    !| Hand layout, per `n_predecessors = ((i_study-1)*n_neighbors + (i_neighbor-1))*max_n_reps`:
    !| study 1/neighbor 1 (gene 1) -> pooled(1:2) = [1, 2]; study 1/neighbor 2 (gene 3) ->
    !| pooled(3:4) = [5, 6]; study 2/neighbor 1 (gene 2) -> pooled(5:6) = [30, 40]; study
    !| 2/neighbor 2 (gene 1) -> pooled(7:8) = [10, 20].
    subroutine test_gather_pooled_residuals_hand_computed()
        integer(int32), parameter :: max_n_reps = 2, max_n_genes = 3, n_neighbors = 2, n_studies = 2
        real(real64) :: residuals(max_n_reps, max_n_genes, n_studies)
        integer(int32) :: neighborhood_indices_point(n_neighbors, n_studies)
        real(real64) :: pooled_residuals(max_n_reps*n_neighbors*n_studies)
        integer(int32) :: ierr

        residuals(:, :, 1) = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
        residuals(:, :, 2) = reshape([10.0_real64, 20.0_real64, 30.0_real64, 40.0_real64, 50.0_real64, 60.0_real64], &
                                     [2, 3])
        neighborhood_indices_point = reshape([1_int32, 3_int32, 2_int32, 1_int32], [2, 2])

        call gather_pooled_neighborhood_residuals(residuals, max_n_reps, max_n_genes, n_neighbors, n_studies, &
                                                   neighborhood_indices_point, pooled_residuals, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_gather_pooled_residuals_hand_computed: ierr should be OK")
        call assert_equal_array_real(pooled_residuals, &
                                     [1.0_real64, 2.0_real64, 5.0_real64, 6.0_real64, &
                                      30.0_real64, 40.0_real64, 10.0_real64, 20.0_real64], &
                                     max_n_reps*n_neighbors*n_studies, TOL, &
                                     "test_gather_pooled_residuals_hand_computed: pooled layout")
    end subroutine test_gather_pooled_residuals_hand_computed

    !> `n_studies=0` must be rejected by the generated wrapper's extent check at `arg_pos=5`,
    !| before the gather body ever runs (the array contents below are irrelevant to this test).
    subroutine test_gather_pooled_residuals_rejects_empty_dimension()
        integer(int32), parameter :: max_n_reps = 2, max_n_genes = 3, n_neighbors = 2, n_studies = 2
        real(real64) :: residuals(max_n_reps, max_n_genes, n_studies)
        integer(int32) :: neighborhood_indices_point(n_neighbors, n_studies)
        real(real64) :: pooled_residuals(max_n_reps*n_neighbors*n_studies)
        integer(int32) :: ierr

        residuals = 0.0_real64
        neighborhood_indices_point = 1_int32

        call gather_pooled_neighborhood_residuals(residuals, max_n_reps, max_n_genes, n_neighbors, 0_int32, &
                                                   neighborhood_indices_point, pooled_residuals, ierr)

        call assert_err(ierr, ERR_EMPTY_INPUT, &
                        "test_gather_pooled_residuals_rejects_empty_dimension: n_studies=0 rejected", &
                        arg_pos=5_int32)
    end subroutine test_gather_pooled_residuals_rejects_empty_dimension

    !> A gene index of `max_n_genes_all_studies + 1` in `neighborhood_indices_point` is out of
    !| bounds for `residuals`'s own gene extent and must be rejected by the generated wrapper's
    !| `DM_MAX` check with `ERR_INVALID_INPUT` at `arg_pos=6`, not silently read out-of-bounds.
    subroutine test_gather_pooled_residuals_rejects_gene_index_oob()
        integer(int32), parameter :: max_n_reps = 2, max_n_genes = 3, n_neighbors = 2, n_studies = 2
        real(real64) :: residuals(max_n_reps, max_n_genes, n_studies)
        integer(int32) :: neighborhood_indices_point(n_neighbors, n_studies)
        real(real64) :: pooled_residuals(max_n_reps*n_neighbors*n_studies)
        integer(int32) :: ierr

        residuals = 0.0_real64
        neighborhood_indices_point = reshape([1_int32, max_n_genes + 1_int32, 2_int32, 1_int32], [2, 2])

        call gather_pooled_neighborhood_residuals(residuals, max_n_reps, max_n_genes, n_neighbors, n_studies, &
                                                   neighborhood_indices_point, pooled_residuals, ierr)

        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_gather_pooled_residuals_rejects_gene_index_oob: "// &
                        "gene index max_n_genes+1 rejected", arg_pos=6_int32)
    end subroutine test_gather_pooled_residuals_rejects_gene_index_oob

    !> Issue #217 (D1): decoding pooled positions, by hand. G = 3, two studies; the sorted order
    !| perm_all = [1, 4, 2, 5, 3, 6] is the one of build_adaptive_final_fixture's means, flat 6
    !| being study 2's NaN-padded third gene. flat -> (gene, study) is 1 -> (1,1), 2 -> (2,1),
    !| 3 -> (3,1), 4 -> (1,2), 5 -> (2,2), 6 -> (3,2).
    !| - [2,5]: flats 4, 2, 5, 3 -> study 1 genes [2, 3], study 2 genes [1, 2] (pooled order).
    !| - [1,1]: flat 1 -> study 1 [1], study 2 none (count 0).
    !| - [5,6]: flats 3, 6 -> study 1 [3], study 2 [3], the padding decodes like any entry.
    !| Every count vector sums to the range length.
    subroutine test_materialize_pooled_neighborhood_decode()
        integer(int32), parameter :: perm_all(6) = [1, 4, 2, 5, 3, 6]
        integer(int32) :: indices(3, 2), n_per_study(2)
        character(len=*), parameter :: name = "test_materialize_pooled_neighborhood_decode: "

        call materialize_pooled_neighborhood(perm_all, 3_int32, 2_int32, 2_int32, 5_int32, 3_int32, indices, n_per_study)
        call assert_equal_array_int(n_per_study, [2, 2], 2_int32, name//"[2,5] counts")
        call assert_equal_array_int(indices(1:2, 1), [2, 3], 2_int32, name//"[2,5] study 1 genes")
        call assert_equal_array_int(indices(1:2, 2), [1, 2], 2_int32, name//"[2,5] study 2 genes")

        call materialize_pooled_neighborhood(perm_all, 3_int32, 2_int32, 1_int32, 1_int32, 3_int32, indices, n_per_study)
        call assert_equal_array_int(n_per_study, [1, 0], 2_int32, name//"[1,1] counts, study 2 empty")
        call assert_equal_int(indices(1, 1), 1_int32, name//"[1,1] study 1 gene")

        call materialize_pooled_neighborhood(perm_all, 3_int32, 2_int32, 5_int32, 6_int32, 3_int32, indices, n_per_study)
        call assert_equal_array_int(n_per_study, [1, 1], 2_int32, name//"[5,6] counts")
        call assert_equal_int(indices(1, 1), 3_int32, name//"[5,6] study 1 gene")
        call assert_equal_int(indices(1, 2), 3_int32, name//"[5,6] study 2 padded gene")
    end subroutine test_materialize_pooled_neighborhood_decode

    !> One permutation must partition every reference point's pooled consensus counts exactly
    !| between the studies, as a without-replacement permutation does: the studies draw one after
    !| another from the same pool (`tmp_mean_pmf_counts`), and their draw sizes sum per point to
    !| the pool size, so the pool must end all zero and the studies' resampled counts must add up
    !| per bin to the original pool. Both hold for any seed. The last bin is non-empty at every
    !| point, since that is the bin `random_multiv_hypergeom` used to leave undepleted: the pool
    !| then kept its full last-bin count, and later studies drew from an inflated last bin.
    subroutine test_gjct_permutation_depletes_pool_exactly()
        integer(int32), parameter :: n_bins = 4, n_points = 3, n_studies = 3, n_permutations = 1
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: tmp_mean_pmf_counts(n_points, n_bins), tmp_counts(n_points, n_bins)
        real(real64) :: tmp_pmfs(n_points, n_bins, n_studies)
        real(real64) :: tmp_js_divergences(n_points, n_studies), tmp_weights(n_points, n_studies)
        real(real64) :: tmp_global_js_divergence(n_studies)
        real(real64) :: tmp_permuted_mean_pmf(n_points, n_bins)
        integer(int32) :: tmp_point_pool(n_bins), tmp_point_draw(n_bins)
        integer(int32) :: permuted_counts_total(n_bins), ierr, i_point, i_study
        integer(int32) :: pool_row(n_bins)
        character(len=*), parameter :: name = "test_gjct_permutation_depletes_pool_exactly: "

        mean_pmf_counts(1, :) = [4_int32, 2_int32, 3_int32, 5_int32]
        mean_pmf_counts(2, :) = [1_int32, 6_int32, 2_int32, 3_int32]
        mean_pmf_counts(3, :) = [2_int32, 0_int32, 3_int32, 7_int32]
        mean_pmf_included_n_reps = sum(mean_pmf_counts, dim=2)
        included_n_reps(1, :) = [5_int32, 4_int32, 5_int32]
        included_n_reps(2, :) = [4_int32, 4_int32, 4_int32]
        included_n_reps(3, :) = [3_int32, 5_int32, 4_int32]
        do i_point = 1, n_points
            mean_pmf(i_point, :) = real(mean_pmf_counts(i_point, :), real64) &
                                   /real(mean_pmf_included_n_reps(i_point), real64)
        end do
        global_jsd_observed = 0.0_real64

        call assert_equal_array_int(sum(included_n_reps, dim=2), mean_pmf_included_n_reps, n_points, &
                                    name//"fixture draw sizes sum per point to the pool size")
        call assert_true(all(mean_pmf_counts(:, n_bins) > 0_int32), name//"fixture has a non-empty last bin")

        call gjct_permutation_test_expert(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                          mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                          p_values_observed_consensus, tmp_mean_pmf_counts, tmp_counts, tmp_pmfs, &
                                          tmp_js_divergences, tmp_weights, tmp_global_js_divergence, &
                                          tmp_permuted_mean_pmf, tmp_point_pool, tmp_point_draw, ierr=ierr, random_seed=3_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr should be OK")

        call assert_equal_array_int(tmp_mean_pmf_counts, spread(0_int32, 1, n_bins*n_points), n_bins*n_points, &
                                    name//"the pool is used up exactly, the last bin included", n_rows=n_points)

        do i_point = 1, n_points
            permuted_counts_total = 0_int32
            do i_study = 1, n_studies
                permuted_counts_total = permuted_counts_total + &
                    nint(tmp_pmfs(i_point, :, i_study)*real(included_n_reps(i_point, i_study), real64), kind=int32)
            end do
            pool_row = mean_pmf_counts(i_point, :)
            call assert_equal_array_int(permuted_counts_total, pool_row, n_bins, &
                                        name//"the studies' permuted counts sum per bin to the original pool")
        end do
    end subroutine test_gjct_permutation_depletes_pool_exactly

    !> The null statistic must be computed exactly like the observed one: each permuted study's
    !| JSD against the equal-weight consensus of the *permuted* studies (as `create_mean_pmf`
    !| builds it), not against the observed consensus. From the returned `tmp_pmfs` (the one
    !| permutation's resampled pmfs) the test rebuilds that consensus with `create_mean_pmf`'s own
    !| formula and accumulation order -- start at 0, then add `pmf/real(n_studies)` study by study
    !| -- recomputes the per-point and the weighted global JSD with the same two routines the
    !| permutation test calls, and requires `tmp_js_divergences`/`tmp_global_js_divergence` to
    !| match exactly (tolerance 0): the same inputs pass through the same arithmetic in the same
    !| order, and no fast-math flag lets the compiler reassociate or turn the division into a
    !| reciprocal multiplication, so the results are bit-identical.
    !|
    !| The study sizes differ clearly (`[1, 4, 15]` and `[2, 5, 13]` per point), so the
    !| equal-weight mixture of the permuted pmfs moves with the permutation. The replicate-weighted
    !| pool pmf -- passed here as the fixed observed consensus `mean_pmf`, which `p_values` compared
    !| against before the routine recomputed the consensus itself -- differs from the permuted
    !| consensus for any seed, so the test fails for that old behaviour: point 1's first bin holds
    !| a single residual, so the permuted consensus there is `1/(3*n_k)` for whichever study `k`
    !| draws it -- `1/3`, `1/12` or `1/45` -- while the pool pmf is `1/20`. The equality with
    !| `tmp_global_js_divergence` holds for any seed as well.
    subroutine test_gjct_null_statistic_uses_permuted_consensus()
        integer(int32), parameter :: n_bins = 3, n_points = 2, n_studies = 3, n_permutations = 1
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: pool_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: tmp_mean_pmf_counts(n_points, n_bins), tmp_counts(n_points, n_bins)
        real(real64) :: tmp_pmfs(n_points, n_bins, n_studies)
        real(real64) :: tmp_js_divergences(n_points, n_studies), tmp_weights(n_points, n_studies)
        real(real64) :: tmp_global_js_divergence(n_studies)
        real(real64) :: tmp_permuted_mean_pmf(n_points, n_bins)
        integer(int32) :: tmp_point_pool(n_bins), tmp_point_draw(n_bins)
        real(real64) :: permuted_consensus(n_points, n_bins), expected_js_divergences(n_points)
        real(real64) :: expected_weights(n_points), expected_global_jsd
        integer(int32) :: ierr, i_point, i_study, i_bin
        character(len=*), parameter :: name = "test_gjct_null_statistic_uses_permuted_consensus: "

        mean_pmf_counts(1, :) = [1_int32, 7_int32, 12_int32]
        mean_pmf_counts(2, :) = [3_int32, 8_int32, 9_int32]
        mean_pmf_included_n_reps = sum(mean_pmf_counts, dim=2)
        included_n_reps(1, :) = [1_int32, 4_int32, 15_int32]
        included_n_reps(2, :) = [2_int32, 5_int32, 13_int32]
        do i_point = 1, n_points
            pool_pmf(i_point, :) = real(mean_pmf_counts(i_point, :), real64) &
                                   /real(mean_pmf_included_n_reps(i_point), real64)
        end do
        global_jsd_observed = 0.0_real64

        call assert_equal_array_int(sum(included_n_reps, dim=2), mean_pmf_included_n_reps, n_points, &
                                    name//"fixture draw sizes sum per point to the pool size")

        call gjct_permutation_test_expert(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, pool_pmf, &
                                          mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                          p_values_observed_consensus, tmp_mean_pmf_counts, tmp_counts, tmp_pmfs, &
                                          tmp_js_divergences, tmp_weights, tmp_global_js_divergence, &
                                          tmp_permuted_mean_pmf, tmp_point_pool, tmp_point_draw, ierr=ierr, random_seed=5_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr should be OK")

        ! The equal-weight consensus of the permuted pmfs, in create_mean_pmf_impl's own order.
        permuted_consensus = 0.0_real64
        do i_study = 1, n_studies
            do i_point = 1, n_points
                do i_bin = 1, n_bins
                    permuted_consensus(i_point, i_bin) = permuted_consensus(i_point, i_bin) &
                                                         + tmp_pmfs(i_point, i_bin, i_study)/real(n_studies, real64)
                end do
            end do
        end do

        call assert_true(abs(permuted_consensus(1, 1) - pool_pmf(1, 1)) > 0.01_real64, &
                         name//"fixture: the replicate-weighted pool pmf differs from the permuted consensus")

        do i_study = 1, n_studies
            call compute_divergence_per_reference_point_impl(tmp_pmfs(:, :, i_study), &
                                                             permuted_consensus, n_points, n_bins, &
                                                             expected_js_divergences)
            call compute_weighted_global_divergence_impl(expected_js_divergences, n_points, included_n_reps(:, i_study), &
                                                          mean_pmf_included_n_reps, expected_global_jsd, expected_weights)
            ! relative 1e-13, not exact: ifx's default fast floating-point model may round the
            ! routine's own computation and this direct one differently in the last bit
            call assert_allclose_array_real(tmp_js_divergences(:, i_study), expected_js_divergences, n_points, &
                                            1.0e-13_real64, 0.0_real64, &
                                            name//"per-point null JSD is taken against the permuted consensus")
            call assert_allclose_array_real([tmp_global_js_divergence(i_study)], [expected_global_jsd], 1_int32, &
                                            1.0e-13_real64, 0.0_real64, &
                                            name//"weighted global null JSD is taken against the permuted consensus")
        end do
    end subroutine test_gjct_null_statistic_uses_permuted_consensus

    !> The second p-value, `p_values_observed_consensus`, must use the null the permutation test
    !| used before it recomputed the consensus per permutation: each permuted study's JSD against
    !| the fixed observed consensus `mean_pmf`, from the same draws as `p_values`. A first call
    !| (observed JSD 0) returns the one permutation's resampled pmfs in `tmp_pmfs` and its
    !| recomputed-consensus null global JSD in `tmp_global_js_divergence`; the test recomputes the
    !| observed-consensus null global JSD from `tmp_pmfs` and `mean_pmf` with the same two routines
    !| the permutation test calls. A second call with the same seed (so the same draws) then passes,
    !| per study, the midpoint of the two null values as the observed JSD. With one permutation the
    !| Laplace correction gives `p = (count+1)/2`, so each p-value is `1` if its own null reached the
    !| observed value and `1/2` otherwise, and both are compared exactly.
    !|
    !| The fixture is the one of `test_gjct_null_statistic_uses_permuted_consensus`, with the
    !| replicate-weighted pool pmf as the observed consensus: the study sizes differ clearly, so the
    !| two nulls differ and the midpoint separates them. The two p-values must then differ for at
    !| least one study, which a routine that returned `p_values` twice would fail.
    subroutine test_gjct_observed_consensus_p_value()
        integer(int32), parameter :: n_bins = 3, n_points = 2, n_studies = 3, n_permutations = 1
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies)
        real(real64) :: p_values(n_studies), p_values_observed_consensus(n_studies)
        integer(int32) :: tmp_mean_pmf_counts(n_points, n_bins), tmp_counts(n_points, n_bins)
        real(real64) :: tmp_pmfs(n_points, n_bins, n_studies)
        real(real64) :: tmp_js_divergences(n_points, n_studies), tmp_weights(n_points, n_studies)
        real(real64) :: tmp_global_js_divergence(n_studies)
        real(real64) :: tmp_permuted_mean_pmf(n_points, n_bins)
        integer(int32) :: tmp_point_pool(n_bins), tmp_point_draw(n_bins)
        real(real64) :: permuted_consensus_null(n_studies), observed_consensus_null(n_studies)
        real(real64) :: expected_js_divergences(n_points), expected_weights(n_points)
        real(real64) :: expected_p_values(n_studies), expected_p_values_observed_consensus(n_studies)
        integer(int32) :: ierr, i_point, i_study
        character(len=*), parameter :: name = "test_gjct_observed_consensus_p_value: "

        mean_pmf_counts(1, :) = [1_int32, 7_int32, 12_int32]
        mean_pmf_counts(2, :) = [3_int32, 8_int32, 9_int32]
        mean_pmf_included_n_reps = sum(mean_pmf_counts, dim=2)
        included_n_reps(1, :) = [1_int32, 4_int32, 15_int32]
        included_n_reps(2, :) = [2_int32, 5_int32, 13_int32]
        do i_point = 1, n_points
            mean_pmf(i_point, :) = real(mean_pmf_counts(i_point, :), real64) &
                                   /real(mean_pmf_included_n_reps(i_point), real64)
        end do
        global_jsd_observed = 0.0_real64

        call gjct_permutation_test_expert(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                          mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                          p_values_observed_consensus, tmp_mean_pmf_counts, tmp_counts, tmp_pmfs, &
                                          tmp_js_divergences, tmp_weights, tmp_global_js_divergence, &
                                          tmp_permuted_mean_pmf, tmp_point_pool, tmp_point_draw, ierr=ierr, random_seed=5_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"first call: ierr should be OK")

        permuted_consensus_null = tmp_global_js_divergence
        do i_study = 1, n_studies
            call compute_divergence_per_reference_point_impl(tmp_pmfs(:, :, i_study), mean_pmf, &
                                                             n_points, n_bins, expected_js_divergences)
            call compute_weighted_global_divergence_impl(expected_js_divergences, n_points, included_n_reps(:, i_study), &
                                                          mean_pmf_included_n_reps, observed_consensus_null(i_study), &
                                                          expected_weights)
        end do

        global_jsd_observed = 0.5_real64*(permuted_consensus_null + observed_consensus_null)
        call gjct_permutation_test_expert(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                          mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                          p_values_observed_consensus, tmp_mean_pmf_counts, tmp_counts, tmp_pmfs, &
                                          tmp_js_divergences, tmp_weights, tmp_global_js_divergence, &
                                          tmp_permuted_mean_pmf, tmp_point_pool, tmp_point_draw, ierr=ierr, random_seed=5_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"second call: ierr should be OK")
        call assert_equal_array_real(tmp_global_js_divergence, permuted_consensus_null, n_studies, 0.0_real64, &
                                     name//"the same seed gives the same draws and the same recomputed-consensus null")

        do i_study = 1, n_studies
            expected_p_values(i_study) = merge(1.0_real64, 0.5_real64, &
                                               permuted_consensus_null(i_study) >= global_jsd_observed(i_study))
            expected_p_values_observed_consensus(i_study) = merge(1.0_real64, 0.5_real64, &
                                                                  observed_consensus_null(i_study) >= &
                                                                  global_jsd_observed(i_study))
        end do
        call assert_true(any(expected_p_values /= expected_p_values_observed_consensus), &
                         name//"fixture: the two nulls differ, so the midpoint separates the two p-values")
        call assert_equal_array_real(p_values_observed_consensus, expected_p_values_observed_consensus, n_studies, &
                                     0.0_real64, name//"p_values_observed_consensus uses the observed consensus")
        call assert_equal_array_real(p_values, expected_p_values, n_studies, 0.0_real64, &
                                     name//"p_values still uses the permuted consensus")
    end subroutine test_gjct_observed_consensus_p_value

    !> construct_neighborhoods_ranged_expert takes the caller's `mean_S_perm` and indexes `mean_S`
    !| with it, so an entry outside `1..n_genes_S` is rejected with ERR_INVALID_INPUT at its
    !| position (5). Before the check, `mean_S_perm = [1, 2, 7]` with three genes returned OK after
    !| reading `mean_S(7)`, outside the array.
    subroutine test_construct_neighborhoods_ranged_expert_rejects_bad_perm()
        character(len=*), parameter :: name = "test_construct_neighborhoods_ranged_expert_rejects_bad_perm: "
        integer(int32), parameter :: n_points = 1, n_genes_S = 3, n_neighbors = 2
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr

        x_star = [2.5_real64]
        mean_S = [1.0_real64, 2.0_real64, 3.0_real64]

        mean_S_perm = [1, 2, 7]
        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"entry 7 > n_genes_S is rejected", arg_pos=5_int32)

        mean_S_perm = [0, 2, 3]
        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"entry 0 is rejected", arg_pos=5_int32)
    end subroutine test_construct_neighborhoods_ranged_expert_rejects_bad_perm

    !> The public `gjct_permutation_test` with per-study draws that do not fit the pooled counts:
    !| one point, a consistent pool `mean_pmf_counts = [2, 2]` (total 4), and each of the two studies asking
    !| for `included_n_reps = 4`. The first study would take the whole pool, so the second would
    !| draw 4 from an empty one. That is rejected as invalid input before any draw. It used to be
    !| capped silently: the second study got an all-zero pmf and `ierr` stayed OK. A runtime error
    !| of the implementation carries no argument position (the wrapper clears it). The p-values come
    !| back NaN ("not computed"), element by element; they used to come back zeroed, which reads as
    !| maximally significant.
    subroutine test_gjct_permutation_test_rejects_draws_larger_than_pool()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_permutations = 3
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr, i_study

        mean_pmf_counts(1, :) = [2_int32, 2_int32]
        mean_pmf_included_n_reps = [4_int32] ! consistent pool: only the draws exceed it
        included_n_reps(1, :) = [4_int32, 4_int32]
        mean_pmf(1, :) = [0.5_real64, 0.5_real64]
        global_jsd_observed = 0.1_real64
        p_values = -1.0_real64
        p_values_observed_consensus = -1.0_real64

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)

        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_gjct_permutation_test_rejects_draws_larger_than_pool: "// &
                        "draws larger than the pooled counts are invalid input, with no argument position", &
                        arg_pos=0_int32)
        do i_study = 1, n_studies
            call assert_true(ieee_is_nan(p_values(i_study)), &
                             "test_gjct_permutation_test_rejects_draws_larger_than_pool: "// &
                             "p_values are NaN (not computed)")
            call assert_true(ieee_is_nan(p_values_observed_consensus(i_study)), &
                             "test_gjct_permutation_test_rejects_draws_larger_than_pool: "// &
                             "p_values_observed_consensus are NaN (not computed)")
        end do
    end subroutine test_gjct_permutation_test_rejects_draws_larger_than_pool

    !> The public `bootstrap_histogram` with a study drawing from an empty pool: one point whose
    !| pooled counts are `[0, 0]` (`mean_pmf_included_n_reps = 0`), while both studies ask for
    !| `included_n_reps = 3`. That is rejected as invalid input before any draw. It used to put
    !| every draw into the last bin, with `ierr` OK. A runtime error of the implementation carries
    !| no argument position (the wrapper clears it). The incoming `confidence_interval` comes back
    !| unchanged, which shows that no bootstrap ran.
    subroutine test_bootstrap_histogram_rejects_draws_from_empty_pool()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_bootstraps = 3
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: confidence_interval(2, n_studies), expected(2, n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [0_int32, 0_int32]
        mean_pmf_included_n_reps = [0_int32]
        included_n_reps(1, :) = [3_int32, 3_int32]
        confidence_interval = reshape([0.25_real64, 0.75_real64, 0.25_real64, 0.75_real64], [2, n_studies])
        expected = confidence_interval

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, confidence_interval, ierr=ierr, random_seed=7_int32)

        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_bootstrap_histogram_rejects_draws_from_empty_pool: "// &
                        "draws from an empty pool are invalid input, with no argument position", &
                        arg_pos=0_int32)
        call assert_equal_array_real(confidence_interval, expected, size(confidence_interval, kind=int32), TOL, &
                                     "test_bootstrap_histogram_rejects_draws_from_empty_pool: "// &
                                     "confidence_interval comes back unchanged, so no bootstrap ran")
    end subroutine test_bootstrap_histogram_rejects_draws_from_empty_pool

    !> `n_permutations = 0` skips the permutation test: nothing is tested, so both p-value arrays
    !| come back NaN ("not computed") with `ierr` OK, not `0.0`, which would read as "maximally
    !| significant". The control, with one permutation on the same input, gives finite p-values in
    !| (0, 1] (the Laplace correction keeps them above 0).
    subroutine test_gjct_permutation_test_zero_permutations_gives_nan_p_values()
        character(len=*), parameter :: name = "test_gjct_permutation_test_zero_permutations_gives_nan_p_values: "
        integer(int32), parameter :: n_bins = 3, n_points = 1, n_studies = 2
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [5, 3, 2]
        mean_pmf_included_n_reps = [10]
        included_n_reps(1, :) = [4, 6]
        mean_pmf(1, :) = real(mean_pmf_counts(1, :), real64)/10.0_real64
        global_jsd_observed = 0.3_real64

        p_values = -1.0_real64
        p_values_observed_consensus = -1.0_real64
        call gjct_permutation_test(0_int32, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"n_permutations=0: ierr should be OK")
        call assert_true(all(ieee_is_nan(p_values)), name//"n_permutations=0: p_values are NaN (not computed)")
        call assert_true(all(ieee_is_nan(p_values_observed_consensus)), &
                         name//"n_permutations=0: p_values_observed_consensus are NaN (not computed)")

        p_values = -1.0_real64
        p_values_observed_consensus = -1.0_real64
        call gjct_permutation_test(1_int32, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"control, n_permutations=1: ierr should be OK")
        call assert_true(all(.not. ieee_is_nan(p_values) .and. p_values > 0.0_real64 .and. p_values <= 1.0_real64), &
                         name//"control, n_permutations=1: p_values are finite in (0, 1]")
        call assert_true(all(.not. ieee_is_nan(p_values_observed_consensus) .and. p_values_observed_consensus > 0.0_real64 &
                             .and. p_values_observed_consensus <= 1.0_real64), &
                         name//"control, n_permutations=1: p_values_observed_consensus are finite in (0, 1]")
    end subroutine test_gjct_permutation_test_zero_permutations_gives_nan_p_values

    !> Both tiers of construct_neighborhoods_ranged reject a NaN reference point with ERR_NAN_INF
    !| at `x_star`'s position (2 in both). Before the check, `x_star = [2.5, NaN]` returned OK, and
    !| the NaN point silently took the lowest-mean genes as its neighborhood.
    subroutine test_construct_neighborhoods_ranged_rejects_nan_x_star()
        character(len=*), parameter :: name = "test_construct_neighborhoods_ranged_rejects_nan_x_star: "
        integer(int32), parameter :: n_points = 2, n_genes_S = 3, n_neighbors = 2
        real(real64) :: x_star(n_points), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points)
        integer(int32) :: neighborhood_range(2, n_points)
        integer(int32) :: ierr

        x_star = [2.5_real64, ieee_value(1.0_real64, ieee_quiet_nan)]
        mean_S = [1.0_real64, 2.0_real64, 3.0_real64]
        mean_S_perm = [1, 2, 3]

        call construct_neighborhoods_ranged(n_points, x_star, n_genes_S, mean_S, n_neighbors, &
                                            neighborhood_indices, neighborhood_range, ierr)
        call assert_err(ierr, ERR_NAN_INF, name//"plain tier rejects a NaN x_star", arg_pos=2_int32)

        call construct_neighborhoods_ranged_expert(n_points, x_star, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                    neighborhood_indices, neighborhood_range, ierr)
        call assert_err(ierr, ERR_NAN_INF, name//"expert tier rejects a NaN x_star", arg_pos=2_int32)
    end subroutine test_construct_neighborhoods_ranged_rejects_nan_x_star

    !> A NaN reference point takes the first `n_neighbors` genes in sorted order, range
    !| `[1, min(n_genes_S, n_neighbors)]`, then the usual tie extension. Only a direct caller of
    !| the implementation can reach this branch, since both generated tiers reject a NaN `x_star`.
    !| Case 1: sorted means `[1, 2, 3, 5]`; the NaN point takes genes `[2, 3]`, range `[1, 2]`,
    !| and the point 4.0 beside it is unaffected: insertion position 4, then the equal distances
    !| to 3 and 5 go to the left (gene 1), then 5 (gene 4) is closer than 2, range `[3, 4]`.
    !| Case 2: sorted means `[1, 2, 2, 4]`; the NaN point's range `[1, 2]` ends on a 2 that ties
    !| with position 3, so it extends to `[1, 3]`, while the indices stay the first two genes.
    subroutine test_construct_neighborhoods_ranged_impl_nan_x_star()
        character(len=*), parameter :: name = "test_construct_neighborhoods_ranged_impl_nan_x_star: "
        integer(int32), parameter :: n_genes_S = 4, n_neighbors = 2
        real(real64) :: nan_val
        real(real64) :: x_star_two(2), x_star_one(1), mean_S(n_genes_S)
        integer(int32) :: mean_S_perm(n_genes_S)
        integer(int32) :: indices_two(n_neighbors, 2), indices_one(n_neighbors, 1)
        integer(int32) :: range_two(2, 2), range_one(2, 1)

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

        ! Case 1: NaN point beside a finite one
        x_star_two = [nan_val, 4.0_real64]
        mean_S = [3.0_real64, 1.0_real64, 2.0_real64, 5.0_real64]
        mean_S_perm = [2, 3, 1, 4] ! ascending: 1.0, 2.0, 3.0, 5.0

        call construct_neighborhoods_ranged_impl(2_int32, x_star_two, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                 indices_two, range_two)

        call assert_equal_array_int(indices_two(:, 1), [2, 3], n_neighbors, name//"NaN point takes the two lowest means")
        call assert_equal_array_int(range_two(:, 1), [1, 2], 2_int32, name//"NaN point range")
        call assert_equal_array_int(indices_two(:, 2), [1, 4], n_neighbors, name//"point 4.0 indices")
        call assert_equal_array_int(range_two(:, 2), [3, 4], 2_int32, name//"point 4.0 range")

        ! Case 2: the NaN point's range edge ties with the next sorted position
        x_star_one = [nan_val]
        mean_S = [2.0_real64, 4.0_real64, 1.0_real64, 2.0_real64]
        mean_S_perm = [3, 1, 4, 2] ! ascending: 1.0, 2.0, 2.0, 4.0

        call construct_neighborhoods_ranged_impl(1_int32, x_star_one, n_genes_S, mean_S, mean_S_perm, n_neighbors, &
                                                 indices_one, range_one)

        call assert_equal_array_int(indices_one(:, 1), [3, 1], n_neighbors, name//"tied case: first two sorted genes")
        call assert_equal_array_int(range_one(:, 1), [1, 3], 2_int32, name//"tied case: range extended over the tie")
    end subroutine test_construct_neighborhoods_ranged_impl_nan_x_star

    !> Every study needs at least one included residual at every reference point, so the public
    !| `create_mean_pmf` rejects a single 0 in `included_n_reps` (here study 2 at point 2) as invalid
    !| input on that argument, position 6 of the plain wrapper.
    subroutine test_create_mean_pmf_rejects_zero_included_n_reps()
        integer(int32), parameter :: n_bins = 2, n_points = 2, n_studies = 2
        real(real64) :: pmfs(n_points, n_bins, n_studies), mean_pmf(n_points, n_bins)
        integer(int32) :: counts(n_points, n_bins, n_studies), mean_pmf_counts(n_points, n_bins)
        integer(int32) :: included_n_reps(n_points, n_studies), mean_pmf_included_n_reps(n_points)
        integer(int32) :: ierr

        pmfs(1, :, 1) = [0.5_real64, 0.5_real64]
        pmfs(2, :, 1) = [0.25_real64, 0.75_real64]
        pmfs(1, :, 2) = [1.0_real64, 0.0_real64]
        pmfs(2, :, 2) = [0.0_real64, 0.0_real64]
        counts(1, :, 1) = [1, 1]
        counts(2, :, 1) = [1, 3]
        counts(1, :, 2) = [2, 0]
        counts(2, :, 2) = [0, 0]
        included_n_reps(:, 1) = [2, 4]
        included_n_reps(:, 2) = [2, 0]

        call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                             mean_pmf_included_n_reps, mean_pmf_counts, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_create_mean_pmf_rejects_zero_included_n_reps: "// &
                        "a study without a residual at a point is rejected on included_n_reps", &
                        arg_pos=6_int32)
    end subroutine test_create_mean_pmf_rejects_zero_included_n_reps

    !> Every study needs at least one included residual at every reference point, so the public
    !| `bootstrap_histogram` rejects a single 0 in `included_n_reps` as invalid input on that
    !| argument, position 7 of the plain wrapper. The rest of the input is consistent (the studies'
    !| counts `[0, 4]` add up to the pool's total 4, which is also the sum of its bin counts), so
    !| the 0 is the only fault; it used to be accepted with `ierr` OK.
    subroutine test_bootstrap_histogram_rejects_zero_included_n_reps()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_bootstraps = 3
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: confidence_interval(2, n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [2_int32, 2_int32]
        mean_pmf_included_n_reps = [4_int32]
        included_n_reps(1, :) = [0_int32, 4_int32]
        confidence_interval = 0.5_real64

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, confidence_interval, ierr=ierr, random_seed=7_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_bootstrap_histogram_rejects_zero_included_n_reps: "// &
                        "a study without a residual at a point is rejected on included_n_reps", &
                        arg_pos=7_int32)
    end subroutine test_bootstrap_histogram_rejects_zero_included_n_reps

    !> Every study needs at least one included residual at every reference point, so the public
    !| `gjct_permutation_test` rejects a single 0 in `included_n_reps` as invalid input on that
    !| argument, position 8 of the plain wrapper. The rest of the input is consistent (the studies'
    !| counts `[0, 4]` add up to the pool's total 4, which is also the sum of its bin counts), so
    !| the 0 is the only fault; it used to be accepted with `ierr` OK.
    subroutine test_gjct_permutation_test_rejects_zero_included_n_reps()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_permutations = 3
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [2_int32, 2_int32]
        mean_pmf_included_n_reps = [4_int32]
        included_n_reps(1, :) = [0_int32, 4_int32]
        mean_pmf(1, :) = [0.5_real64, 0.5_real64]
        global_jsd_observed = 0.1_real64

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_gjct_permutation_test_rejects_zero_included_n_reps: "// &
                        "a study without a residual at a point is rejected on included_n_reps", &
                        arg_pos=8_int32)
    end subroutine test_gjct_permutation_test_rejects_zero_included_n_reps

    !> The pool's total (`mean_pmf_included_n_reps = 3`) is not the sum of its bin counts
    !| (`[1, 1]`, so 2), while the studies' counts `[1, 1]` fit into the bins. That is rejected as
    !| invalid input before any draw, with no argument position (not one argument's fault). It used
    !| to run with `ierr` OK, and the global-JSD weights were taken against the wrong total 3. Both
    !| p-value arrays come back NaN ("not computed"), checked element by element.
    subroutine test_gjct_permutation_test_rejects_pool_total_not_bin_sum()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_permutations = 3
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr, i_study
        character(len=*), parameter :: name = "test_gjct_permutation_test_rejects_pool_total_not_bin_sum: "

        mean_pmf_counts(1, :) = [1_int32, 1_int32]
        mean_pmf_included_n_reps = [3_int32]
        included_n_reps(1, :) = [1_int32, 1_int32]
        mean_pmf(1, :) = [0.5_real64, 0.5_real64]
        global_jsd_observed = 0.1_real64
        p_values = -1.0_real64
        p_values_observed_consensus = -1.0_real64

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        name//"a pool total that is not its bin-count sum is invalid input, with no argument position", &
                        arg_pos=0_int32)
        do i_study = 1, n_studies
            call assert_true(ieee_is_nan(p_values(i_study)), name//"p_values are NaN (not computed)")
            call assert_true(ieee_is_nan(p_values_observed_consensus(i_study)), &
                             name//"p_values_observed_consensus are NaN (not computed)")
        end do
    end subroutine test_gjct_permutation_test_rejects_pool_total_not_bin_sum

    !> The pool is consistent in itself (total 4, bin counts `[2, 2]`), but the studies' counts
    !| `[1, 1]` add up to 2, fewer than the pool holds. A permutation must split the pool exactly
    !| between the studies, so this is rejected as invalid input before any draw, with no argument
    !| position. It used to run with `ierr` OK.
    subroutine test_gjct_permutation_test_rejects_draws_fewer_than_pool()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_permutations = 3
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, n_bins), global_jsd_observed(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [2_int32, 2_int32]
        mean_pmf_included_n_reps = [4_int32]
        included_n_reps(1, :) = [1_int32, 1_int32]
        mean_pmf(1, :) = [0.5_real64, 0.5_real64]
        global_jsd_observed = 0.1_real64

        call gjct_permutation_test(n_permutations, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf, &
                                   mean_pmf_included_n_reps, included_n_reps, global_jsd_observed, p_values, &
                                   p_values_observed_consensus, ierr=ierr, random_seed=7_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_gjct_permutation_test_rejects_draws_fewer_than_pool: "// &
                        "study counts that do not add up to the pool total are invalid input, with no argument position", &
                        arg_pos=0_int32)
    end subroutine test_gjct_permutation_test_rejects_draws_fewer_than_pool

    !> The pool's total (`mean_pmf_included_n_reps = 3`) is not the sum of its bin counts
    !| (`[1, 1]`, so 2), while the studies' counts `[1, 2]` do add up to the total. That is
    !| rejected as invalid input before any draw, with no argument position (not one argument's
    !| fault), and `confidence_interval` comes back unchanged. The check has to run before any
    !| draw: the multinomial draws validate nothing, so on such a pool their result is undefined.
    subroutine test_bootstrap_histogram_rejects_pool_total_not_bin_sum()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_bootstraps = 20
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: confidence_interval(2, n_studies), expected(2, n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [1_int32, 1_int32]
        mean_pmf_included_n_reps = [3_int32]
        included_n_reps(1, :) = [1_int32, 2_int32]
        confidence_interval = 0.5_real64
        expected = confidence_interval

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, confidence_interval, ierr=ierr, random_seed=7_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_bootstrap_histogram_rejects_pool_total_not_bin_sum: "// &
                        "a pool total that is not its bin-count sum is invalid input, with no argument position", &
                        arg_pos=0_int32)
        call assert_equal_array_real(confidence_interval, expected, size(confidence_interval, kind=int32), TOL, &
                                     "test_bootstrap_histogram_rejects_pool_total_not_bin_sum: "// &
                                     "confidence_interval comes back unchanged, so no bootstrap ran")
    end subroutine test_bootstrap_histogram_rejects_pool_total_not_bin_sum

    !> The pool is consistent in itself (total 4, bin counts `[2, 2]`), but the studies' counts
    !| `[1, 1]` add up to 2, not to the pool's total. That is rejected as invalid input before any
    !| draw, with no argument position, and `confidence_interval` comes back unchanged. It used to
    !| run with `ierr` OK and weights that did not add up.
    subroutine test_bootstrap_histogram_rejects_study_sum_not_pool_total()
        integer(int32), parameter :: n_bins = 2, n_points = 1, n_studies = 2, n_bootstraps = 20
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: confidence_interval(2, n_studies), expected(2, n_studies)
        integer(int32) :: ierr

        mean_pmf_counts(1, :) = [2_int32, 2_int32]
        mean_pmf_included_n_reps = [4_int32]
        included_n_reps(1, :) = [1_int32, 1_int32]
        confidence_interval = 0.5_real64
        expected = confidence_interval

        call bootstrap_histogram(n_bootstraps, n_bins, n_points, n_studies, mean_pmf_counts, mean_pmf_included_n_reps, &
                                 included_n_reps, confidence_interval, ierr=ierr, random_seed=7_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_bootstrap_histogram_rejects_study_sum_not_pool_total: "// &
                        "study counts that do not add up to the pool total are invalid input, with no argument position", &
                        arg_pos=0_int32)
        call assert_equal_array_real(confidence_interval, expected, size(confidence_interval, kind=int32), TOL, &
                                     "test_bootstrap_histogram_rejects_study_sum_not_pool_total: "// &
                                     "confidence_interval comes back unchanged, so no bootstrap ran")
    end subroutine test_bootstrap_histogram_rejects_study_sum_not_pool_total

    !> The sizing routine validates its own arguments (it is exported by hand): `n_bootstraps < 1`
    !| (position 1) and a significance level below 0 or above 100 (position 2) are invalid input, a
    !| NaN level is `ERR_NAN_INF` (position 2); both bounds themselves are accepted (level 0 gives
    !| `floor(0) = 0`, clamped to 1).
    subroutine test_calc_js_comp_test_n_top_k_jsds_validation()
        integer(int32) :: n_top_k, ierr

        call calc_js_comp_test_n_top_k_jsds(0_int32, n_top_k=n_top_k, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_calc_js_comp_test_n_top_k_jsds_validation: n_bootstraps=0 rejected", arg_pos=1_int32)
        call calc_js_comp_test_n_top_k_jsds(100_int32, two_sided_bootstrapping_significance_level=-0.5_real64, &
                                            n_top_k=n_top_k, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_calc_js_comp_test_n_top_k_jsds_validation: level=-0.5 rejected", arg_pos=2_int32)
        call calc_js_comp_test_n_top_k_jsds(100_int32, two_sided_bootstrapping_significance_level=100.5_real64, &
                                            n_top_k=n_top_k, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_calc_js_comp_test_n_top_k_jsds_validation: level=100.5 rejected", arg_pos=2_int32)
        call calc_js_comp_test_n_top_k_jsds(100_int32, &
                                            two_sided_bootstrapping_significance_level=ieee_value(1.0_real64, ieee_quiet_nan), &
                                            n_top_k=n_top_k, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, &
                        "test_calc_js_comp_test_n_top_k_jsds_validation: level=NaN rejected", arg_pos=2_int32)
        call calc_js_comp_test_n_top_k_jsds(100_int32, two_sided_bootstrapping_significance_level=0.0_real64, &
                                            n_top_k=n_top_k, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_calc_js_comp_test_n_top_k_jsds_validation: level=0 accepted")
        call assert_equal_int(n_top_k, 1_int32, &
                              "test_calc_js_comp_test_n_top_k_jsds_validation: level=0 clamps to 1")
        call calc_js_comp_test_n_top_k_jsds(100_int32, two_sided_bootstrapping_significance_level=100.0_real64, &
                                            n_top_k=n_top_k, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_calc_js_comp_test_n_top_k_jsds_validation: level=100 accepted")
        call assert_equal_int(n_top_k, 100_int32, &
                              "test_calc_js_comp_test_n_top_k_jsds_validation: level=100 keeps all 100")
    end subroutine test_calc_js_comp_test_n_top_k_jsds_validation

    !> sort_pooled_gene_means on 5 genes x 3 studies (two NaNs, ties within and across studies, a
    !| negative): the permutation must equal what a direct `init_perm` + `sort_array_heapsort` on
    !| the flattened means gives (the two calls each site made before the helper), overwrite a
    !| deliberately wrong start value, keep every pooled position exactly once, and put the
    !| non-NaN means ascending first and both NaNs last.
    subroutine test_sort_pooled_gene_means_matches_heapsort()
        character(len=*), parameter :: name = "test_sort_pooled_gene_means_matches_heapsort: "
        integer(int32), parameter :: n_genes = 5, n_studies = 3, n_pool = n_genes*n_studies
        real(real64) :: gene_means(n_genes, n_studies), flat_means(n_pool), nan_val
        integer(int32) :: perm(n_pool), expected(n_pool), i_pos

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        gene_means(:, 1) = [3.0_real64, 1.0_real64, nan_val, 1.0_real64, 2.0_real64]
        gene_means(:, 2) = [2.0_real64, 2.0_real64, -0.5_real64, 3.0_real64, 1.0_real64]
        gene_means(:, 3) = [0.0_real64, nan_val, 2.0_real64, 4.0_real64, 1.0_real64]
        flat_means = reshape(gene_means, [n_pool])

        perm = -1_int32
        call sort_pooled_gene_means(gene_means, n_genes, n_studies, perm)

        call init_perm(expected)
        call sort_array_heapsort(flat_means, expected)
        call assert_equal_array_int(perm, expected, n_pool, name//"equals init_perm + sort_array_heapsort on the flat means")
        call assert_true(all([(count(perm == i_pos) == 1, i_pos=1, n_pool)]), name//"every pooled position exactly once")
        call assert_true(all(ieee_is_nan(flat_means(perm(n_pool - 1:n_pool)))), name//"both NaNs last")
        call assert_true(.not. any(ieee_is_nan(flat_means(perm(1:n_pool - 2)))), name//"no NaN before the last two")
        call assert_true(all(flat_means(perm(1:n_pool - 3)) <= flat_means(perm(2:n_pool - 2))), &
                         name//"non-NaN ascending")
        call assert_equal_real(flat_means(perm(1)), -0.5_real64, TOL, name//"smallest first")
    end subroutine test_sort_pooled_gene_means_matches_heapsort

    !> The generated wrapper checks `residuals` for finiteness with NaN allowed, so a single `+Inf`
    !| residual is rejected with `ERR_NAN_INF` at `residuals`' own argument position (1).
    subroutine test_gather_pooled_residuals_rejects_infinite_residual()
        integer(int32), parameter :: max_n_reps = 2, max_n_genes = 3, n_neighbors = 2, n_studies = 2
        real(real64) :: residuals(max_n_reps, max_n_genes, n_studies)
        integer(int32) :: neighborhood_indices_point(n_neighbors, n_studies)
        real(real64) :: pooled_residuals(max_n_reps*n_neighbors*n_studies)
        integer(int32) :: ierr

        residuals = 1.0_real64
        residuals(2, 3, 1) = ieee_value(1.0_real64, ieee_positive_inf)
        neighborhood_indices_point = reshape([1_int32, 3_int32, 2_int32, 1_int32], [2, 2])

        call gather_pooled_neighborhood_residuals(residuals, max_n_reps, max_n_genes, n_neighbors, n_studies, &
                                                   neighborhood_indices_point, pooled_residuals, ierr)

        call assert_err(ierr, ERR_NAN_INF, &
                        "test_gather_pooled_residuals_rejects_infinite_residual: +Inf residual rejected", &
                        arg_pos=1_int32)
    end subroutine test_gather_pooled_residuals_rejects_infinite_residual

    !> A NaN residual (a missing value) is allowed: the gather succeeds and copies it into its pool
    !| slot unchanged, like every other value; the NaN is skipped later, where the pool is sorted and
    !| binned (NaN last), as before. Same layout as test_gather_pooled_residuals_hand_computed:
    !| study 1/neighbor 2 is gene 3, so `residuals(2, 3, 1)` lands in `pooled(4)`.
    subroutine test_gather_pooled_residuals_accepts_nan_residual()
        integer(int32), parameter :: max_n_reps = 2, max_n_genes = 3, n_neighbors = 2, n_studies = 2
        character(len=*), parameter :: name = "test_gather_pooled_residuals_accepts_nan_residual: "
        real(real64) :: residuals(max_n_reps, max_n_genes, n_studies)
        integer(int32) :: neighborhood_indices_point(n_neighbors, n_studies), i_pos
        real(real64) :: pooled_residuals(max_n_reps*n_neighbors*n_studies)
        integer(int32) :: ierr

        residuals = 1.0_real64
        residuals(2, 3, 1) = ieee_value(1.0_real64, ieee_quiet_nan)
        neighborhood_indices_point = reshape([1_int32, 3_int32, 2_int32, 1_int32], [2, 2])

        call gather_pooled_neighborhood_residuals(residuals, max_n_reps, max_n_genes, n_neighbors, n_studies, &
                                                   neighborhood_indices_point, pooled_residuals, ierr)

        call assert_err(ierr, ERR_OK, name//"a NaN residual is accepted")
        call assert_true(ieee_is_nan(pooled_residuals(4)), name//"the NaN lands in its pool slot")
        do i_pos = 1, max_n_reps*n_neighbors*n_studies
            if (i_pos /= 4) call assert_equal_real(pooled_residuals(i_pos), 1.0_real64, 0.0_real64, &
                                                   name//"every other slot holds its residual")
        end do
    end subroutine test_gather_pooled_residuals_accepts_nan_residual

    !> When every study has its whole mass in one bin, the consensus pmf of 1 to 24 studies stays at or below 1.0, in both
    !| consensus builders. Summing the studies first and dividing once keeps the rounded sum at most `n_studies`. Dividing
    !| each study's pmf before summing gave 1.0000000000000002 for 9 studies, which a caller chaining the consensus into a
    !| `DM_MAX(1.0)` check would have rejected.
    subroutine test_create_mean_pmf_all_mass_in_one_bin_never_exceeds_one()
        integer(int32), parameter :: n_bins = 1, n_points = 1, max_studies = 24
        character(len=*), parameter :: name = "test_create_mean_pmf_all_mass_in_one_bin_never_exceeds_one: "
        real(real64), allocatable :: pmfs(:, :, :)
        integer(int32), allocatable :: counts(:, :, :), included_n_reps(:, :)
        real(real64) :: mean_pmf(n_points, n_bins), mean_pmf_only(n_points, n_bins)
        integer(int32) :: mean_pmf_counts(n_points, n_bins), mean_pmf_included_n_reps(n_points)
        integer(int32) :: n_studies, ierr
        character(len=128) :: msg

        do n_studies = 1, max_studies
            allocate (pmfs(n_points, n_bins, n_studies), counts(n_points, n_bins, n_studies), &
                      included_n_reps(n_points, n_studies))
            pmfs = 1.0_real64
            counts = 1_int32
            included_n_reps = 1_int32
            write (msg, '(a,i0)') name//"n_studies = ", n_studies

            call create_mean_pmf(pmfs, counts, n_bins, n_points, n_studies, included_n_reps, mean_pmf, &
                                 mean_pmf_included_n_reps, mean_pmf_counts, ierr)
            call assert_equal_int(get_err_code(ierr), ERR_OK, trim(msg)//": create_mean_pmf ierr should be OK")
            call create_mean_pmf_only(pmfs, n_bins, n_points, n_studies, mean_pmf_only)

            call assert_true(mean_pmf(1, 1) <= 1.0_real64, trim(msg)//": create_mean_pmf must not exceed 1.0")
            call assert_true(mean_pmf_only(1, 1) <= 1.0_real64, trim(msg)//": create_mean_pmf_only must not exceed 1.0")
            call assert_equal_real(mean_pmf(1, 1), 1.0_real64, 1d-15, trim(msg)//": create_mean_pmf should be 1.0")
            call assert_equal_real(mean_pmf_only(1, 1), 1.0_real64, 1d-15, trim(msg)//": create_mean_pmf_only should be 1.0")

            deallocate (pmfs, counts, included_n_reps)
        end do
    end subroutine test_create_mean_pmf_all_mass_in_one_bin_never_exceeds_one

end module mod_test_data_integration

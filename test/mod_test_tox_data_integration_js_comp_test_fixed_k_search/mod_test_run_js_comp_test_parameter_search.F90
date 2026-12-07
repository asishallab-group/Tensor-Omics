!> The `run_js_comp_test_parameter_search` cases of the `tox_data_integration_js_comp_test_fixed_k_search` suite.
module mod_test_run_js_comp_test_parameter_search
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test_search_impl, only: check_neighborhood_overlaps, check_mean_pmf_min_counts, &
                                                             check_plateau_condition, &
                                                             check_effect_size_plateau_condition
    use tox_data_integration_js_comp_test_fixed_k_search, only: run_js_comp_test_parameter_search, &
                                                                calc_js_comp_test_candidate_bounds
    use tox_data_integration_js_comp_test_impl, only: METHOD_JOIN_MIN, METHOD_JOIN_MAX, METHOD_JOIN_MEDIAN, &
                                                      MODE_PLATEAU_CI_OVERLAP, MODE_PLATEAU_EFFECT_SIZE, &
                                                      MODE_PLATEAU_BOTH, MODE_BIN_COUNT_OCCUPANCY, &
                                                      MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                      MODE_BIN_COUNT_STONE_POOLED, MAX_CANDIDATE_PAIRS
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates, &
                                                                     MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                                                     MODE_NEIGHBORHOOD_SIZE_SMALL, MAX_POINTS
    use tox_data_integration_jsd_impl, only: MODE_DIVERGENCE_SYMMETRIC, MODE_DIVERGENCE_PAIRWISE_K2
    use tox_errors
    use mod_test_js_comp_test_fixed_k_search_fixtures, only: assert_bits_equal, &
                                                             assert_ci_overlap_trace_vs_previous_column, &
                                                             assert_fixed_k_searches_equal, &
                                                             assert_fixed_k_searches_identical, &
                                                             assert_point_matches_stone, assert_search_padding_zero, &
                                                             assert_selected_ci_matches_trace, &
                                                             assert_selected_is_smallest_median_width, &
                                                             build_adaptive_search_fixture, &
                                                             build_adaptive_stone_fixture, &
                                                             build_lone_candidate_fixture, fixed_k_search_outputs, &
                                                             run_fixed_k_constant_fixture, run_fixed_k_search, &
                                                             run_fixed_k_search_with_bounds, stone_outputs, &
                                                             stone_reference_point, TOL, validate_fixed_k_bounds, &
                                                             GRID_2000_POINTS_FACTOR, GRID_2000_MIN_POINTS, &
                                                             GRID_FLOOR_300, GRID_300_POINTS_FACTOR, &
                                                             GRID_300_MIN_POINTS
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_run_js_comp_test_parameter_search

contains

    !> Get array of all available tests.
    function get_all_tests_run_js_comp_test_parameter_search() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(49))
        all_tests(1) = test_case("test_neighborhood_overlaps_all_pass", test_neighborhood_overlaps_all_pass)
        all_tests(2) = test_case("test_neighborhood_overlaps_exactly_at_threshold_passes", &
                                  test_neighborhood_overlaps_exactly_at_threshold_passes)
        all_tests(3) = test_case("test_neighborhood_overlaps_below_threshold_fails", &
                                  test_neighborhood_overlaps_below_threshold_fails)
        all_tests(4) = test_case("test_mean_pmf_min_counts_all_pass", test_mean_pmf_min_counts_all_pass)
        all_tests(5) = test_case("test_mean_pmf_min_counts_exactly_at_threshold_passes", &
                                  test_mean_pmf_min_counts_exactly_at_threshold_passes)
        all_tests(6) = test_case("test_mean_pmf_min_counts_below_threshold_fails", &
                                  test_mean_pmf_min_counts_below_threshold_fails)
        all_tests(7) = test_case("test_check_plateau_condition_join_min_requires_all", &
                                  test_check_plateau_condition_join_min_requires_all)
        all_tests(8) = test_case("test_check_plateau_condition_join_max_requires_any", &
                                  test_check_plateau_condition_join_max_requires_any)
        all_tests(9) = test_case("test_check_plateau_condition_join_median_requires_majority", &
                                  test_check_plateau_condition_join_median_requires_majority)
        all_tests(10) = test_case("test_check_plateau_condition_worse_than_previous_short_circuits", &
                                  test_check_plateau_condition_worse_than_previous_short_circuits)
        all_tests(11) = test_case("test_param_search_no_plateau_falls_back_to_finest", &
                                  test_param_search_no_plateau_falls_back_to_finest)
        all_tests(12) = test_case("test_param_search_single_candidate_bypasses_plateau", &
                                  test_param_search_single_candidate_bypasses_plateau)
        all_tests(13) = test_case("test_param_search_finds_plateau_mid_grid", &
                                  test_param_search_finds_plateau_mid_grid)
        all_tests(14) = test_case("test_effect_size_plateau_first_candidate_no_delta", &
                                  test_effect_size_plateau_first_candidate_no_delta)
        all_tests(15) = test_case("test_effect_size_plateau_single_transition_insufficient", &
                                  test_effect_size_plateau_single_transition_insufficient)
        all_tests(16) = test_case("test_effect_size_plateau_two_consecutive_transitions", &
                                  test_effect_size_plateau_two_consecutive_transitions)
        all_tests(17) = test_case("test_effect_size_plateau_resets_on_non_qualifying", &
                                  test_effect_size_plateau_resets_on_non_qualifying)
        all_tests(18) = test_case("test_effect_size_plateau_median_max_hand_computed", &
                                  test_effect_size_plateau_median_max_hand_computed)
        all_tests(19) = test_case("test_param_search_effect_size_mode_plateau", &
                                  test_param_search_effect_size_mode_plateau)
        all_tests(20) = test_case("test_param_search_both_mode_uses_earlier_trigger", &
                                  test_param_search_both_mode_uses_earlier_trigger)
        all_tests(21) = test_case("test_param_search_no_plateau_uses_smallest_uncertainty", &
                                  test_param_search_no_plateau_uses_smallest_uncertainty)
        all_tests(22) = test_case("test_param_search_no_plateau_effect_size_smallest_uncertainty", &
                                  test_param_search_no_plateau_effect_size_smallest_uncertainty)
        all_tests(23) = test_case("test_param_search_no_plateau_both_uses_smallest_uncertainty", &
                                  test_param_search_no_plateau_both_uses_smallest_uncertainty)
        all_tests(24) = test_case("test_mean_pmf_min_counts_per_point_bins_differ_all_pass", &
                                  test_mean_pmf_min_counts_per_point_bins_differ_all_pass)
        all_tests(25) = test_case("test_mean_pmf_min_counts_per_point_bins_differ_one_point_fails", &
                                  test_mean_pmf_min_counts_per_point_bins_differ_one_point_fails)
        all_tests(26) = test_case("test_param_search_occupancy_failure_rejects_candidate", &
                                  test_param_search_occupancy_failure_rejects_candidate)
        all_tests(27) = test_case("test_param_search_different_neighborhoods_different_m_j", &
                                  test_param_search_different_neighborhoods_different_m_j)
        all_tests(28) = test_case("test_param_search_final_n_bins_matches_selected_trace_column", &
                                  test_param_search_final_n_bins_matches_selected_trace_column)
        all_tests(29) = test_case("test_param_search_bin_count_mode_default_is_stone_equal", &
                                  test_param_search_bin_count_mode_default_is_stone_equal)
        all_tests(30) = test_case("test_param_search_stone_matches_standalone", &
                                  test_param_search_stone_matches_standalone)
        all_tests(31) = test_case("test_param_search_stone_ignores_gamma", test_param_search_stone_ignores_gamma)
        all_tests(32) = test_case("test_param_search_rejects_undersized_max_n_points_candidate", &
                                  test_param_search_rejects_undersized_max_n_points_candidate)
        all_tests(33) = test_case("test_param_search_rejects_undersized_max_n_neighbors_candidate", &
                                  test_param_search_rejects_undersized_max_n_neighbors_candidate)
        all_tests(34) = test_case("test_param_search_bounds_match_candidate_bounds", &
                                  test_param_search_bounds_match_candidate_bounds)
        all_tests(35) = test_case("test_param_search_empty_study_not_admissible", &
                                  test_param_search_empty_study_not_admissible)
        all_tests(36) = test_case("test_neighborhood_overlaps_counts_inclusive_positions", &
                                  test_neighborhood_overlaps_counts_inclusive_positions)
        all_tests(37) = test_case("test_param_search_lone_inadmissible_candidate_not_established", &
                                  test_param_search_lone_inadmissible_candidate_not_established)
        all_tests(38) = test_case("test_param_search_lone_admissible_candidate_established", &
                                  test_param_search_lone_admissible_candidate_established)
        all_tests(39) = test_case("test_check_plateau_condition_ci_overlap_fractional_values", &
                                  test_check_plateau_condition_ci_overlap_fractional_values)
        all_tests(40) = test_case("test_neighborhood_overlaps_reversed_first_span_counts_as_empty", &
                                  test_neighborhood_overlaps_reversed_first_span_counts_as_empty)
        all_tests(41) = test_case("test_param_search_pads_unused_per_point_slots_with_zero", &
                                  test_param_search_pads_unused_per_point_slots_with_zero)
        all_tests(42) = test_case("test_param_search_plateau_mode_default_is_effect_size", &
                                  test_param_search_plateau_mode_default_is_effect_size)
        all_tests(43) = test_case("test_param_search_neighborhood_size_mode", &
                                  test_param_search_neighborhood_size_mode)
        all_tests(44) = test_case("test_effect_size_abs_tolerance_tiny_jsd", test_effect_size_abs_tolerance_tiny_jsd)
        all_tests(45) = test_case("test_effect_size_abs_tolerance_boundary_and_large_jsd", &
                                  test_effect_size_abs_tolerance_boundary_and_large_jsd)
        all_tests(46) = test_case("test_param_search_delta_abs_tolerance", test_param_search_delta_abs_tolerance)
        all_tests(47) = test_case("test_param_search_divergence_mode_default_is_pairwise", &
                                  test_param_search_divergence_mode_default_is_pairwise)
        all_tests(48) = test_case("test_effect_size_abs_tolerance_default_is_one_ten_thousandth", &
                                  test_effect_size_abs_tolerance_default_is_one_ten_thousandth)
        all_tests(49) = test_case("test_param_search_two_genes_low_grid_floor", &
                                  test_param_search_two_genes_low_grid_floor)
    end function get_all_tests_run_js_comp_test_parameter_search

    !> Three reference points whose neighborhood ranges fully overlap (identical spans): the
    !| fractional overlap between any consecutive pair is exactly 1.0, so the gate must pass even
    !| at the strictest possible threshold.
    subroutine test_neighborhood_overlaps_all_pass()
        integer(int32), parameter :: n_points = 3
        integer(int32) :: neighborhood_range(2, n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        neighborhood_range(:, 1) = [1, 10]
        neighborhood_range(:, 2) = [1, 10]
        neighborhood_range(:, 3) = [1, 10]

        call check_neighborhood_overlaps(neighborhood_range, n_points, 1.0_real64, all_pass)

        call assert_true(all_pass, "test_neighborhood_overlaps_all_pass: identical ranges should always pass")
    end subroutine test_neighborhood_overlaps_all_pass

    !> Two points with the inclusive position ranges `[1,10]` and `[6,10]`: they share the 5
    !| positions 6..10 of the first range's 10, so the overlap is exactly `5/10 = 0.5`. Setting
    !| `min_neighbor_overlap` to that exact fraction must still pass, since the gate is `overlap
    !| >= min_neighbor_overlap`, not a strict `>`.
    subroutine test_neighborhood_overlaps_exactly_at_threshold_passes()
        integer(int32), parameter :: n_points = 2
        integer(int32) :: neighborhood_range(2, n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        neighborhood_range(:, 1) = [1, 10]
        neighborhood_range(:, 2) = [6, 10]

        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.5_real64, all_pass)

        call assert_true(all_pass, "test_neighborhood_overlaps_exactly_at_threshold_passes: "// &
                         "overlap exactly at threshold must pass")
    end subroutine test_neighborhood_overlaps_exactly_at_threshold_passes

    !> The same `5/10` overlap as above, but with `min_neighbor_overlap=0.51 > 0.5`: the gate must
    !| fail.
    subroutine test_neighborhood_overlaps_below_threshold_fails()
        integer(int32), parameter :: n_points = 2
        integer(int32) :: neighborhood_range(2, n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        neighborhood_range(:, 1) = [1, 10]
        neighborhood_range(:, 2) = [6, 10]

        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.51_real64, all_pass)

        call assert_false(all_pass, "test_neighborhood_overlaps_below_threshold_fails: "// &
                          "overlap below threshold must fail")
    end subroutine test_neighborhood_overlaps_below_threshold_fails

    !> Every bin comfortably exceeds the minimum count. `n_bins_per_point` is uniformly `n_bins`
    !| here, so the per-point guard is a no-op and this exercises the same behavior the old
    !| uniform-`n_bins` signature did.
    subroutine test_mean_pmf_min_counts_all_pass()
        integer(int32), parameter :: n_bins = 2, n_points = 2
        integer(int32) :: mean_pmf_counts(n_points, n_bins)
        integer(int32) :: n_bins_per_point(n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        mean_pmf_counts = reshape([10, 10, 10, 10], [n_points, n_bins])
        n_bins_per_point = n_bins

        call check_mean_pmf_min_counts(mean_pmf_counts, n_bins, n_bins_per_point, n_points, 5_int32, all_pass)

        call assert_true(all_pass, "test_mean_pmf_min_counts_all_pass: all bins above minimum should pass")
    end subroutine test_mean_pmf_min_counts_all_pass

    !> Every bin equals the minimum count exactly: the gate is `count >= min`, not a strict `>`,
    !| so this must still pass. `n_bins_per_point` is uniformly `n_bins`.
    subroutine test_mean_pmf_min_counts_exactly_at_threshold_passes()
        integer(int32), parameter :: n_bins = 2, n_points = 2
        integer(int32) :: mean_pmf_counts(n_points, n_bins)
        integer(int32) :: n_bins_per_point(n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        mean_pmf_counts = reshape([3, 3, 3, 3], [n_points, n_bins])
        n_bins_per_point = n_bins

        call check_mean_pmf_min_counts(mean_pmf_counts, n_bins, n_bins_per_point, n_points, 3_int32, all_pass)

        call assert_true(all_pass, "test_mean_pmf_min_counts_exactly_at_threshold_passes: "// &
                         "count exactly at minimum must pass")
    end subroutine test_mean_pmf_min_counts_exactly_at_threshold_passes

    !> One bin (of four) is one below the minimum: the gate must fail. `n_bins_per_point` is
    !| uniformly `n_bins`.
    subroutine test_mean_pmf_min_counts_below_threshold_fails()
        integer(int32), parameter :: n_bins = 2, n_points = 2
        integer(int32) :: mean_pmf_counts(n_points, n_bins)
        integer(int32) :: n_bins_per_point(n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        mean_pmf_counts = reshape([3, 3, 3, 2], [n_points, n_bins])
        n_bins_per_point = n_bins

        call check_mean_pmf_min_counts(mean_pmf_counts, n_bins, n_bins_per_point, n_points, 3_int32, all_pass)

        call assert_false(all_pass, "test_mean_pmf_min_counts_below_threshold_fails: "// &
                          "one bin below minimum must fail the whole gate")
    end subroutine test_mean_pmf_min_counts_below_threshold_fails

    !> METHOD_JOIN_MIN succeeds only once every study's confidence-interval overlap exceeds the
    !| threshold. With 3 studies, 2-of-3 passing must fail, and 3-of-3 passing must succeed.
    !| `best_exceeded_ci_overlap_count` starts at 0 so the short-circuit never fires here.
    subroutine test_check_plateau_condition_join_min_requires_all()
        integer(int32), parameter :: n_studies = 3
        real(real64) :: confidence_interval(2, n_studies), best_ci(2, n_studies)
        integer(int32) :: best_candidate_index, best_exceeded_count, ierr
        logical(c_bool) :: plateau_found
        real(real64) :: ci_overlap(n_studies)

        ! Study 1,2: candidate fully inside the wide best interval -> overlap 1.0 (passes).
        ! Study 3: candidate far outside the best interval -> overlap 0.0 (fails).
        confidence_interval(:, 1) = [0.4_real64, 0.6_real64]
        confidence_interval(:, 2) = [0.4_real64, 0.6_real64]
        confidence_interval(:, 3) = [-2.0_real64, -1.0_real64]
        best_ci(:, 1) = [0.0_real64, 1.0_real64]
        best_ci(:, 2) = [0.0_real64, 1.0_real64]
        best_ci(:, 3) = [0.0_real64, 1.0_real64]
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MIN, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [1.0_real64, 1.0_real64, 0.0_real64], 3_int32, TOL, &
                                     "test_check_plateau_condition_join_min_requires_all: 2-of-3 ci_overlap")

        call assert_false(plateau_found, &
                          "test_check_plateau_condition_join_min_requires_all: 2-of-3 studies must not plateau")

        ! Now all three studies pass. best_ci must be reset: the first call's else-branch already
        ! overwrote it with the first call's own confidence_interval.
        confidence_interval(:, 3) = [0.4_real64, 0.6_real64]
        best_ci(:, 1) = [0.0_real64, 1.0_real64]
        best_ci(:, 2) = [0.0_real64, 1.0_real64]
        best_ci(:, 3) = [0.0_real64, 1.0_real64]
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MIN, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [1.0_real64, 1.0_real64, 1.0_real64], 3_int32, TOL, &
                                     "test_check_plateau_condition_join_min_requires_all: 3-of-3 ci_overlap")

        call assert_true(plateau_found, &
                         "test_check_plateau_condition_join_min_requires_all: 3-of-3 studies must plateau")
    end subroutine test_check_plateau_condition_join_min_requires_all

    !> METHOD_JOIN_MAX succeeds once any one study's overlap exceeds the threshold. With 0-of-3
    !| passing it must fail, and with exactly 1-of-3 passing it must succeed.
    subroutine test_check_plateau_condition_join_max_requires_any()
        integer(int32), parameter :: n_studies = 3
        real(real64) :: confidence_interval(2, n_studies), best_ci(2, n_studies)
        integer(int32) :: best_candidate_index, best_exceeded_count, ierr
        logical(c_bool) :: plateau_found
        real(real64) :: ci_overlap(n_studies)

        confidence_interval(:, 1) = [-2.0_real64, -1.0_real64]
        confidence_interval(:, 2) = [-2.0_real64, -1.0_real64]
        confidence_interval(:, 3) = [-2.0_real64, -1.0_real64]
        best_ci(:, 1) = [0.0_real64, 1.0_real64]
        best_ci(:, 2) = [0.0_real64, 1.0_real64]
        best_ci(:, 3) = [0.0_real64, 1.0_real64]
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MAX, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [0.0_real64, 0.0_real64, 0.0_real64], 3_int32, TOL, &
                                     "test_check_plateau_condition_join_max_requires_any: 0-of-3 ci_overlap")

        call assert_false(plateau_found, &
                          "test_check_plateau_condition_join_max_requires_any: 0-of-3 studies must not plateau")

        confidence_interval(:, 1) = [0.4_real64, 0.6_real64]
        best_ci(:, 1) = [0.0_real64, 1.0_real64]
        best_ci(:, 2) = [0.0_real64, 1.0_real64]
        best_ci(:, 3) = [0.0_real64, 1.0_real64]
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MAX, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [1.0_real64, 0.0_real64, 0.0_real64], 3_int32, TOL, &
                                     "test_check_plateau_condition_join_max_requires_any: 1-of-3 ci_overlap")

        call assert_true(plateau_found, &
                         "test_check_plateau_condition_join_max_requires_any: 1-of-3 studies must plateau")
    end subroutine test_check_plateau_condition_join_max_requires_any

    !> METHOD_JOIN_MEDIAN succeeds once a majority pass: with 3 studies the threshold is
    !| `(3-1)/2 + 1 = 2`. 1-of-3 must fail, 2-of-3 must succeed.
    subroutine test_check_plateau_condition_join_median_requires_majority()
        integer(int32), parameter :: n_studies = 3
        real(real64) :: confidence_interval(2, n_studies), best_ci(2, n_studies)
        integer(int32) :: best_candidate_index, best_exceeded_count, ierr
        logical(c_bool) :: plateau_found
        real(real64) :: ci_overlap(n_studies)

        confidence_interval(:, 1) = [0.4_real64, 0.6_real64]
        confidence_interval(:, 2) = [-2.0_real64, -1.0_real64]
        confidence_interval(:, 3) = [-2.0_real64, -1.0_real64]
        best_ci(:, 1) = [0.0_real64, 1.0_real64]
        best_ci(:, 2) = [0.0_real64, 1.0_real64]
        best_ci(:, 3) = [0.0_real64, 1.0_real64]
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MEDIAN, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [1.0_real64, 0.0_real64, 0.0_real64], 3_int32, TOL, &
                                     "test_check_plateau_condition_join_median_requires_majority: 1-of-3 ci_overlap")

        call assert_false(plateau_found, &
                          "test_check_plateau_condition_join_median_requires_majority: 1-of-3 must not plateau")

        confidence_interval(:, 2) = [0.4_real64, 0.6_real64]
        best_ci(:, 1) = [0.0_real64, 1.0_real64]
        best_ci(:, 2) = [0.0_real64, 1.0_real64]
        best_ci(:, 3) = [0.0_real64, 1.0_real64]
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MEDIAN, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [1.0_real64, 1.0_real64, 0.0_real64], 3_int32, TOL, &
                                     "test_check_plateau_condition_join_median_requires_majority: 2-of-3 ci_overlap")

        call assert_true(plateau_found, &
                         "test_check_plateau_condition_join_median_requires_majority: 2-of-3 must plateau")
    end subroutine test_check_plateau_condition_join_median_requires_majority

    !> When the new candidate exceeds fewer studies' overlap threshold than the previous best did
    !| (`best_exceeded_ci_overlap_count=2` initially, the new candidate passes 0 studies),
    !| `plateau_found` must be `.true.` immediately -- regardless of `join_method` -- and none of
    !| the `best_*` state may be overwritten, so the caller keeps the previous best candidate.
    subroutine test_check_plateau_condition_worse_than_previous_short_circuits()
        integer(int32), parameter :: n_studies = 2
        real(real64) :: confidence_interval(2, n_studies), best_ci(2, n_studies), expected_best_ci(2, n_studies)
        integer(int32) :: best_candidate_index, best_exceeded_count, ierr
        logical(c_bool) :: plateau_found
        real(real64) :: ci_overlap(n_studies)

        ! New candidate: both studies clearly fail the overlap check against best_ci below.
        confidence_interval(:, 1) = [-5.0_real64, -4.0_real64]
        confidence_interval(:, 2) = [-5.0_real64, -4.0_real64]
        best_ci(:, 1) = [0.1_real64, 0.2_real64]
        best_ci(:, 2) = [0.3_real64, 0.4_real64]
        expected_best_ci = best_ci
        best_candidate_index = 5_int32
        best_exceeded_count = 2_int32
        ci_overlap = -7.0_real64 ! must be overwritten even though the worse-than-best shortcut fires

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 9_int32, METHOD_JOIN_MIN, 0.5_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_check_plateau_condition_worse_than_previous_short_circuits: worse candidate ci_overlap")

        call assert_true(plateau_found, &
                         "test_check_plateau_condition_worse_than_previous_short_circuits: "// &
                         "a worse candidate must plateau immediately")
        call assert_equal_int(best_candidate_index, 5_int32, &
                              "test_check_plateau_condition_worse_than_previous_short_circuits: "// &
                              "best_candidate_index must not be overwritten")
        call assert_equal_int(best_exceeded_count, 2_int32, &
                              "test_check_plateau_condition_worse_than_previous_short_circuits: "// &
                              "best_exceeded_ci_overlap_count must not be overwritten")
        call assert_equal_array_real(best_ci, expected_best_ci, size(best_ci, kind=int32), TOL, &
                                     "test_check_plateau_condition_worse_than_previous_short_circuits: "// &
                                     "best_candidate_pair_confidence_interval must not be overwritten")
    end subroutine test_check_plateau_condition_worse_than_previous_short_circuits

    !> Forces `run_js_comp_test_parameter_search`'s second admissibility gate
    !| (`min_residuals_per_bin`) impossibly high, so no candidate in the grid can ever pass it and
    !| `check_plateau_condition` is never even called: `plateau_found` stays `.false.` for the whole
    !| search. With `max_n_genes_all_studies=2000`, `grid_points_factor=GRID_2000_POINTS_FACTOR`
    !| (6.7) and `grid_min_points=GRID_2000_MIN_POINTS` (240) the GAMMA-decay grid has two
    !| candidates, (300, 26) and (240, 33) (derivation at GRID_2000_POINTS_FACTOR; the default grid
    !| would have the single candidate (200, 40)) -- derived purely from the grid options and
    !| `max_n_genes_all_studies`, independent of the synthetic gene/residual data below. Since no
    !| candidate ever plateaus, the search must fall back to the FIRST (finest resolution) candidate,
    !| `(n_points, n_neighbors) = (300, 26)`, and reset
    !| `best_candidate_pair_confidence_interval` to `-1.0` throughout.
    subroutine test_param_search_no_plateau_falls_back_to_finest()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                residuals(:, i_gene, i_study) = [-0.5_real64, 0.0_real64, 0.5_real64]
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                grid_points_factor=GRID_2000_POINTS_FACTOR, &
                                                grid_min_points=GRID_2000_MIN_POINTS, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_falls_back_to_finest: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=1000000_int32, plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               grid_points_factor=GRID_2000_POINTS_FACTOR, &
                                               grid_min_points=GRID_2000_MIN_POINTS, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_falls_back_to_finest: ierr should be OK")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_falls_back_to_finest: plateau_established is false")
        call assert_equal_int(n_points, 300_int32, &
                              "test_param_search_no_plateau_falls_back_to_finest: "// &
                              "falls back to the finest-resolution n_points")
        call assert_equal_int(n_neighbors, 26_int32, &
                              "test_param_search_no_plateau_falls_back_to_finest: "// &
                              "falls back to the finest-resolution n_neighbors")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 1), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_no_plateau_falls_back_to_finest: "// &
                                     "study 1 CI reset to -1.0")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 2), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_no_plateau_falls_back_to_finest: "// &
                                     "study 2 CI reset to -1.0")
        ! Issue #187, Step 2.7: generate_js_comp_test_candidates no longer computes any bin
        ! estimate, so this fallback (candidate 1 never snapshotted, since the plateau machinery
        ! never got past gate 2) now broadcasts actual_m_min (default 3) instead of the retired
        ! n_bins_candidates(1) global-pool estimate.
        call assert_equal_int(n_bins_per_point(1), 3_int32, &
                              "test_param_search_no_plateau_falls_back_to_finest: "// &
                              "n_bins_per_point falls back to m_min (default 3)")
    end subroutine test_param_search_no_plateau_falls_back_to_finest

    !> With `max_n_genes_all_studies=100` and `grid_min_points=GRID_FLOOR_300` (the floor this test
    !| was written for; the default floor 200 would give the single candidate (200, 2)), the
    !| GAMMA-decay grid is exactly ONE candidate (`ceil(4*sqrt(100))=40` clamps up to 300, which is
    !| also `n_points_low`, so a single GAMMA step drops below it and the coarsest candidate already
    !| is the floor): `(n_points, n_neighbors) = (300, floor(100/(0.25*300))=1)`. Both
    !| admissibility gates are relaxed to their most permissive settings
    !| (`min_neighbor_overlap=0.0`, `min_residuals_per_bin=0`) so the sole candidate exercises the
    !| full pipeline -- both gates pass, `bootstrap_histogram` and `check_plateau_condition` really
    !| do run -- yet the search must still return that one candidate regardless of whatever
    !| `plateau_found` comes out as, because an admissible lone candidate (`n_candidates < 2`)
    !| bypasses the plateau machinery entirely (case 1). A lone candidate that fails a gate instead
    !| takes case 3, the same fallback `test_param_search_no_plateau_falls_back_to_finest` reaches,
    !| see `test_param_search_lone_inadmissible_candidate_not_established`.
    subroutine test_param_search_single_candidate_bypasses_plateau()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 100, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                residuals(:, i_gene, i_study) = [-0.5_real64, 0.0_real64, 0.5_real64]
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                grid_min_points=GRID_FLOOR_300, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_single_candidate_bypasses_plateau: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 5_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               grid_min_points=GRID_FLOOR_300, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_single_candidate_bypasses_plateau: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_single_candidate_bypasses_plateau: plateau_established is true")
        call assert_equal_int(n_points, 300_int32, &
                              "test_param_search_single_candidate_bypasses_plateau: "// &
                              "the sole candidate's n_points")
        call assert_equal_int(n_neighbors, 1_int32, &
                              "test_param_search_single_candidate_bypasses_plateau: "// &
                              "the sole candidate's n_neighbors")
        call assert_true(best_candidate_pair_confidence_interval(1, 1) >= 0.0_real64 .and. &
                         best_candidate_pair_confidence_interval(2, 1) <= 1.0_real64, &
                         "test_param_search_single_candidate_bypasses_plateau: "// &
                         "relaxed gates let bootstrap actually run, giving a real (not -1.0) CI")

        call assert_equal_array_real(trace_ci_overlap(:, 1), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_single_candidate_bypasses_plateau: "// &
                                     "the first admissible candidate's trace_ci_overlap is the -1.0 sentinel")
    end subroutine test_param_search_single_candidate_bypasses_plateau

    !> Exercises the search's actual "success" path: stopping at a genuine mid-grid plateau, rather
    !| than either the no-plateau fallback (`test_param_search_no_plateau_falls_back_to_finest`) or
    !| the single-candidate bypass (`test_param_search_single_candidate_bypasses_plateau`) above.
    !|
    !| With `max_n_genes_all_studies=10000`, the default GAMMA-decay grid (large neighborhoods,
    !| `grid_points_factor=4`, `grid_min_points=200`) produces exactly FIVE candidates:
    !| `n_points_high = clamp(ceil(4*sqrt(10000)), 200, 1500) = 400`,
    !| `n_points_low = max(200, ceil(0.2*400)) = 200`.
    !| - 400 -> (400, `floor(10000/(0.25*400))=100`); 320 -> (320, `floor(10000/80)=125`);
    !|   256 -> (256, `floor(10000/64)=156`); 204.8 -> (`nint=205`, `floor(10000/51.2)=195`);
    !|   `163.84 < 200` -> loop exits.
    !| - The coarsest decayed candidate (205) is not the floor, so the floor is added:
    !|   (200, `floor(10000/(0.25*200))=200`).
    !| So the grid is `[(400,100), (320,125), (256,156), (205,195), (200,200)]`.
    !|
    !| Every gene's residual and gene mean is the SAME constant across every study (0.0 and 5.0
    !| respectively). This deterministically produces a plateau at the SECOND candidate, regardless
    !| of `join_method` or `random_seed`:
    !| - Constant gene means make every reference point's neighborhood range collapse to the tie-
    !|   extended full gene range for every candidate, so consecutive neighborhoods always overlap
    !|   by exactly 1.0 -- the first admissibility gate always passes.
    !| - Constant residuals mean every neighborhood's histogram places all mass in the SAME single
    !|   bin (`build_residual_histograms_impl` bins purely on the residual value, independent of
    !|   `n_neighbors`), so every study's pmf and the consensus (mean) pmf are identical delta
    !|   distributions -> the observed JSD is exactly 0.0 for every candidate, and every bootstrap
    !|   resample draws from that same single-bin pool, so no resampled value can ever exceed the
    !|   seeded 0.0 in either direction -> the bootstrapped CI is exactly `[0.0, 0.0]`, for every
    !|   candidate, deterministically (not dependent on random_seed).
    !| - `check_plateau_condition`'s `compute_fractional_overlap` scores a candidate whose CI
    !|   sits inside the running best as "no worse"; comparing `[0.0, 0.0]` against a first "best" of
    !|   `[-1.0, -1.0]` (candidate 1) gives overlap 0.0 (no overlap at all -- fails every join
    !|   method), but comparing `[0.0, 0.0]` against a running best that is ITSELF `[0.0, 0.0]`
    !|   (candidate 2, once candidate 1 became the new "best") gives overlap 1.0 for every study,
    !|   which exceeds the default `succeeding_ci_overlap=0.9` for every study at once -- so
    !|   METHOD_JOIN_MIN/MAX/MEDIAN would all detect the plateau there. The search must therefore
    !|   stop at candidate 2 = `(n_points, n_neighbors) = (320, 125)`, never reaching candidates 3-5,
    !|   and must NOT fall back to candidate 1 or reset the CI to the `-1.0` sentinel.
    !|
    !| Gate thresholds are relaxed to the same permissive settings
    !| `test_param_search_single_candidate_bypasses_plateau` uses to let the gates genuinely pass
    !| (`min_residuals_per_bin=0`, `min_neighbor_overlap=0.0`) -- not the impossible values
    !| `test_param_search_no_plateau_falls_back_to_finest` uses to deliberately force every
    !| candidate to fail a gate.
    subroutine test_param_search_finds_plateau_mid_grid()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 10000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = 5.0_real64
                residuals(:, i_gene, i_study) = 0.0_real64
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_finds_plateau_mid_grid: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_finds_plateau_mid_grid: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_finds_plateau_mid_grid: plateau_established is true")

        ! Both candidates the search actually reached (1 and 2) passed both admissibility gates,
        ! so n_admissible_evaluated == 2 -- candidates 3-5 have no trace entry at all, not a
        ! zero-filled one, since the search stopped before reaching them.
        call assert_equal_int(n_admissible_evaluated, 2_int32, &
                              "test_param_search_finds_plateau_mid_grid: two admissible candidates evaluated")
        call assert_equal_int(trace_n_points(1), 400_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_points(1)")
        call assert_equal_int(trace_n_neighbors(1), 100_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_neighbors(1)")
        call assert_equal_int(trace_n_points(2), 320_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_points(2)")
        call assert_equal_int(trace_n_neighbors(2), 125_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_neighbors(2)")
        call assert_equal_array_real(trace_global_js_divergence(:, 1), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_global_js_divergence(:,1) is 0.0")
        call assert_equal_array_real(trace_global_js_divergence(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_global_js_divergence(:,2) is 0.0")
        call assert_equal_array_real(trace_ci_lower(:, 1), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_lower(:,1) is 0.0")
        call assert_equal_array_real(trace_ci_upper(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_upper(:,2) is 0.0")
        call assert_equal_array_real(trace_ci_width(:, 1), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_width(:,1) is 0.0")
        call assert_equal_array_real(trace_ci_width(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_width(:,2) is 0.0")
        call assert_equal_array_real(trace_ci_width_relative(:, 1), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_width_relative(:,1) is 0.0")
        call assert_equal_array_real(trace_ci_width_relative(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_width_relative(:,2) is 0.0")

        ! Slot 1 has no previous best: the -1.0 sentinel. Slot 2's zero-width interval [0, 0] lies
        ! inside the best so far (slot 1's [0, 0]), so it overlaps fully: 1.0.
        call assert_equal_array_real(trace_ci_overlap(:, 1), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_overlap(:,1) is the -1.0 sentinel")
        call assert_equal_array_real(trace_ci_overlap(:, 2), [1.0_real64, 1.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_ci_overlap(:,2) is 1.0")

        ! Slot 1 is the first admissible candidate -- no predecessor to diff against, so the
        ! effect-size trace is the -1.0 sentinel throughout, never a real (mis-)computed value.
        call assert_equal_array_real(trace_delta(:, 1), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_delta(:,1) is the -1.0 sentinel")
        call assert_equal_real(trace_delta_median(1), -1.0_real64, TOL, &
                              "test_param_search_finds_plateau_mid_grid: trace_delta_median(1) is the -1.0 sentinel")
        call assert_equal_real(trace_delta_max(1), -1.0_real64, TOL, &
                              "test_param_search_finds_plateau_mid_grid: trace_delta_max(1) is the -1.0 sentinel")

        ! Slot 2 is a real transition (candidate 1 -> candidate 2), both JSD == 0.0, so delta == 0.0
        ! for both studies -- a genuine computed value, not the sentinel.
        call assert_equal_array_real(trace_delta(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: trace_delta(:,2) is 0.0")
        call assert_equal_real(trace_delta_median(2), 0.0_real64, TOL, &
                              "test_param_search_finds_plateau_mid_grid: trace_delta_median(2) is 0.0")
        call assert_equal_real(trace_delta_max(2), 0.0_real64, TOL, &
                              "test_param_search_finds_plateau_mid_grid: trace_delta_max(2) is 0.0")

        ! The grid's SECOND candidate, (320, 125) -- not the first (finest, 400/100) and not the
        ! no-plateau fallback's candidate either -- proving the search stopped early at a genuine
        ! plateau rather than running to completion or falling back.
        call assert_equal_int(n_points, 320_int32, &
                              "test_param_search_finds_plateau_mid_grid: "// &
                              "should stop at the second candidate's n_points")
        call assert_equal_int(n_neighbors, 125_int32, &
                              "test_param_search_finds_plateau_mid_grid: "// &
                              "should stop at the second candidate's n_neighbors")

        ! A real, bootstrapped [0.0, 0.0] CI -- not the -1.0 sentinel the no-plateau fallback resets
        ! to -- for both studies.
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 1), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: "// &
                                     "study 1 CI should be exactly [0.0, 0.0]")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_finds_plateau_mid_grid: "// &
                                     "study 2 CI should be exactly [0.0, 0.0]")
    end subroutine test_param_search_finds_plateau_mid_grid

    !> `has_previous = .false.` (the very first admissible candidate): no transition exists, so
    !| `delta`/`delta_median`/`delta_max` must all be the `-1.0` sentinel, `n_consecutive_ok` must
    !| stay/reset at 0, and `plateau_found` must be `.false.` -- even though `n_consecutive_ok` is
    !| deliberately seeded non-zero on entry, to prove `has_previous = .false.` resets it rather
    !| than merely leaving it untouched.
    subroutine test_effect_size_plateau_first_candidate_no_delta()
        integer(int32), parameter :: n_studies = 2
        real(real64) :: global_js_divergence(n_studies), prev_global_js_divergence(n_studies), delta(n_studies)
        real(real64) :: delta_median, delta_max
        integer(int32) :: n_consecutive_ok, ierr
        logical(c_bool) :: plateau_found
        integer(int32) :: tmp_perm(n_studies)

        global_js_divergence = [0.1_real64, 0.2_real64]
        prev_global_js_divergence = [0.0_real64, 0.0_real64]
        n_consecutive_ok = 5_int32

        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.false., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)

        call assert_equal_array_real(delta, [-1.0_real64, -1.0_real64], n_studies, TOL, &
                                     "test_effect_size_plateau_first_candidate_no_delta: "// &
                                     "delta is the -1.0 sentinel")
        call assert_equal_real(delta_median, -1.0_real64, TOL, &
                              "test_effect_size_plateau_first_candidate_no_delta: "// &
                              "delta_median is the -1.0 sentinel")
        call assert_equal_real(delta_max, -1.0_real64, TOL, &
                              "test_effect_size_plateau_first_candidate_no_delta: "// &
                              "delta_max is the -1.0 sentinel")
        call assert_equal_int(n_consecutive_ok, 0_int32, &
                              "test_effect_size_plateau_first_candidate_no_delta: "// &
                              "n_consecutive_ok is reset to 0, not left at its seeded 5")
        call assert_false(plateau_found, &
                          "test_effect_size_plateau_first_candidate_no_delta: "// &
                          "no plateau on the very first admissible candidate")
    end subroutine test_effect_size_plateau_first_candidate_no_delta

    !> One qualifying transition (both studies' relative JSD change under threshold) is not enough
    !| on its own: `delta_min_consecutive_transitions=2` requires two IN A ROW, so `plateau_found`
    !| must be `.false.` and `n_consecutive_ok` must be exactly 1 after this single call.
    subroutine test_effect_size_plateau_single_transition_insufficient()
        integer(int32), parameter :: n_studies = 2
        real(real64) :: global_js_divergence(n_studies), prev_global_js_divergence(n_studies), delta(n_studies)
        real(real64) :: delta_median, delta_max
        integer(int32) :: n_consecutive_ok, ierr
        logical(c_bool) :: plateau_found
        integer(int32) :: tmp_perm(n_studies)

        ! Both studies: relative change = |0.101-0.100|/0.100 = 0.01, well under both thresholds.
        prev_global_js_divergence = [0.100_real64, 0.100_real64]
        global_js_divergence = [0.101_real64, 0.101_real64]
        n_consecutive_ok = 0_int32

        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)

        call assert_equal_int(n_consecutive_ok, 1_int32, &
                              "test_effect_size_plateau_single_transition_insufficient: "// &
                              "one qualifying transition recorded")
        call assert_false(plateau_found, &
                          "test_effect_size_plateau_single_transition_insufficient: "// &
                          "one transition alone must not plateau")
    end subroutine test_effect_size_plateau_single_transition_insufficient

    !> Two consecutive qualifying transitions -- exactly `delta_min_consecutive_transitions` -- must
    !| declare a plateau on the second call.
    subroutine test_effect_size_plateau_two_consecutive_transitions()
        integer(int32), parameter :: n_studies = 2
        real(real64) :: global_js_divergence(n_studies), prev_global_js_divergence(n_studies), delta(n_studies)
        real(real64) :: delta_median, delta_max
        integer(int32) :: n_consecutive_ok, ierr
        logical(c_bool) :: plateau_found
        integer(int32) :: tmp_perm(n_studies)

        prev_global_js_divergence = [0.100_real64, 0.100_real64]
        global_js_divergence = [0.101_real64, 0.101_real64]
        n_consecutive_ok = 0_int32

        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)
        call assert_false(plateau_found, &
                          "test_effect_size_plateau_two_consecutive_transitions: "// &
                          "first of two must not yet plateau")

        prev_global_js_divergence = global_js_divergence
        global_js_divergence = [0.102_real64, 0.102_real64]

        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)

        call assert_equal_int(n_consecutive_ok, 2_int32, &
                              "test_effect_size_plateau_two_consecutive_transitions: "// &
                              "two consecutive qualifying transitions recorded")
        call assert_true(plateau_found, &
                         "test_effect_size_plateau_two_consecutive_transitions: "// &
                         "two consecutive qualifying transitions must plateau")
    end subroutine test_effect_size_plateau_two_consecutive_transitions

    !> A qualifying transition followed by a NON-qualifying one must reset the counter to 0, so a
    !| third qualifying transition right after is only the first of a new streak, not the second.
    subroutine test_effect_size_plateau_resets_on_non_qualifying()
        integer(int32), parameter :: n_studies = 2
        real(real64) :: global_js_divergence(n_studies), prev_global_js_divergence(n_studies), delta(n_studies)
        real(real64) :: delta_median, delta_max
        integer(int32) :: n_consecutive_ok, ierr
        logical(c_bool) :: plateau_found
        integer(int32) :: tmp_perm(n_studies)

        ! Transition 1: qualifies (relative change 0.01).
        prev_global_js_divergence = [0.100_real64, 0.100_real64]
        global_js_divergence = [0.101_real64, 0.101_real64]
        n_consecutive_ok = 0_int32
        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)
        call assert_equal_int(n_consecutive_ok, 1_int32, &
                              "test_effect_size_plateau_resets_on_non_qualifying: "// &
                              "transition 1 qualifies")

        ! Transition 2: a large jump -- relative change 1.0, well past both thresholds -> resets.
        prev_global_js_divergence = global_js_divergence
        global_js_divergence = [0.202_real64, 0.202_real64]
        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)
        call assert_equal_int(n_consecutive_ok, 0_int32, &
                              "test_effect_size_plateau_resets_on_non_qualifying: "// &
                              "transition 2 does not qualify -> counter reset")
        call assert_false(plateau_found, &
                          "test_effect_size_plateau_resets_on_non_qualifying: "// &
                          "must not plateau right after a reset")

        ! Transition 3: qualifies again, but this is only the FIRST of a new streak.
        prev_global_js_divergence = global_js_divergence
        global_js_divergence = [0.203_real64, 0.203_real64]
        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)
        call assert_equal_int(n_consecutive_ok, 1_int32, &
                              "test_effect_size_plateau_resets_on_non_qualifying: "// &
                              "transition 3 is only the first of a NEW streak")
        call assert_false(plateau_found, &
                          "test_effect_size_plateau_resets_on_non_qualifying: "// &
                          "one transition of a new streak must not plateau")
    end subroutine test_effect_size_plateau_resets_on_non_qualifying

    !> Three studies with hand-computable, distinct relative changes:
    !| `prev=[0.10,0.20,0.40]`, `current=[0.11,0.24,0.60]` ->
    !| `delta = [0.01/0.10, 0.04/0.20, 0.20/0.40] = [0.1, 0.2, 0.5]`.
    !| Median of `[0.1,0.2,0.5]` is `0.2`, max is `0.5` -- both hand-computed, independent of
    !| `calc_quantile_impl`'s own internals.
    subroutine test_effect_size_plateau_median_max_hand_computed()
        integer(int32), parameter :: n_studies = 3
        real(real64) :: global_js_divergence(n_studies), prev_global_js_divergence(n_studies), delta(n_studies)
        real(real64) :: delta_median, delta_max
        integer(int32) :: n_consecutive_ok, ierr
        logical(c_bool) :: plateau_found
        integer(int32) :: tmp_perm(n_studies)

        prev_global_js_divergence = [0.10_real64, 0.20_real64, 0.40_real64]
        global_js_divergence = [0.11_real64, 0.24_real64, 0.60_real64]
        n_consecutive_ok = 0_int32

        call check_effect_size_plateau_condition(global_js_divergence, prev_global_js_divergence, n_studies, &
                                                 logical(.true., kind=c_bool), 0.05_real64, 0.10_real64, 1.0e-10_real64, &
                                                 2_int32, n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)

        call assert_equal_array_real(delta, [0.1_real64, 0.2_real64, 0.5_real64], n_studies, TOL, &
                                     "test_effect_size_plateau_median_max_hand_computed: "// &
                                     "per-study delta hand-computed")
        call assert_equal_real(delta_median, 0.2_real64, TOL, &
                              "test_effect_size_plateau_median_max_hand_computed: "// &
                              "delta_median hand-computed")
        call assert_equal_real(delta_max, 0.5_real64, TOL, &
                              "test_effect_size_plateau_median_max_hand_computed: "// &
                              "delta_max hand-computed")
        ! Both well above the default thresholds (0.05/0.10) -> does not qualify as a transition.
        call assert_equal_int(n_consecutive_ok, 0_int32, &
                              "test_effect_size_plateau_median_max_hand_computed: "// &
                              "large delta does not qualify as a plateau transition")
    end subroutine test_effect_size_plateau_median_max_hand_computed

    !> Same degenerate data as `test_param_search_finds_plateau_mid_grid` (constant gene means and
    !| residuals -> JSD exactly 0.0 and CI exactly [0.0, 0.0] for every candidate in the 4-candidate
    !| grid `[(400,100), (320,125), (256,156), (205,195), (200,200)]`), but with `plateau_mode=MODE_PLATEAU_EFFECT_SIZE`.
    !| Under `plateau_mode=MODE_PLATEAU_CI_OVERLAP` (passed there explicitly), that test's search stops at the SECOND
    !| candidate. Under effect size alone, `delta_min_consecutive_transitions=2` (the default) needs
    !| TWO consecutive qualifying transitions before it plateaus: the first (candidate 1 -> 2) is
    !| only the first, so the search must continue past candidate 2 -- proving CI overlap is
    !| genuinely ignored under this mode, not just usually also satisfied -- and stop only once the
    !| second consecutive qualifying transition (candidate 2 -> 3) completes, at the THIRD candidate,
    !| `(256, 156)`.
    subroutine test_param_search_effect_size_mode_plateau()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 10000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = 5.0_real64
                residuals(:, i_gene, i_study) = 0.0_real64
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_effect_size_mode_plateau: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_effect_size_mode_plateau: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_effect_size_mode_plateau: plateau_established is true")
        call assert_equal_int(n_admissible_evaluated, 3_int32, &
                              "test_param_search_effect_size_mode_plateau: "// &
                              "needs two consecutive qualifying transitions -> three candidates evaluated")
        call assert_equal_int(n_points, 256_int32, &
                              "test_param_search_effect_size_mode_plateau: "// &
                              "stops at the THIRD candidate's n_points, later than CI-overlap mode's second")
        call assert_equal_int(n_neighbors, 156_int32, &
                              "test_param_search_effect_size_mode_plateau: "// &
                              "stops at the third candidate's n_neighbors")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 1), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_effect_size_mode_plateau: "// &
                                     "study 1 CI is the triggering candidate's own [0.0, 0.0], from the override")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 2), [0.0_real64, 0.0_real64], 2_int32, TOL, &
                                     "test_param_search_effect_size_mode_plateau: "// &
                                     "study 2 CI is the triggering candidate's own [0.0, 0.0], from the override")
    end subroutine test_param_search_effect_size_mode_plateau

    !> Same degenerate data and grid as the two tests above. Under `plateau_mode=MODE_PLATEAU_BOTH`,
    !| the search must stop at whichever criterion plateaus FIRST -- here that is CI overlap at the
    !| SECOND candidate (exactly `test_param_search_finds_plateau_mid_grid`'s result), not effect
    !| size's third-candidate result from `test_param_search_effect_size_mode_plateau` above. This is
    !| the one case that actually exercises the `select case` `MODE_PLATEAU_BOTH` branch: with only
    !| one criterion ever selected in the other two tests, BOTH is the only mode where the two
    !| criteria's plateau points genuinely differ and the earlier one must win.
    subroutine test_param_search_both_mode_uses_earlier_trigger()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 10000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = 5.0_real64
                residuals(:, i_gene, i_study) = 0.0_real64
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_BOTH, &
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_both_mode_uses_earlier_trigger: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_both_mode_uses_earlier_trigger: plateau_established is true")
        call assert_equal_int(n_admissible_evaluated, 2_int32, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "CI overlap's earlier plateau wins -> only two candidates evaluated")
        call assert_equal_int(n_points, 320_int32, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "stops at the second candidate's n_points, same as CI-overlap-only mode")
        call assert_equal_int(n_neighbors, 125_int32, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "stops at the second candidate's n_neighbors")
    end subroutine test_param_search_both_mode_uses_earlier_trigger

    !> The no-plateau fallback (`plateau_established = .false.` and the admissible candidate with the
    !| smallest median confidence-interval width) under `plateau_mode=MODE_PLATEAU_CI_OVERLAP`, which
    !| the tests above never reach: they plateau or bypass the plateau machinery.
    !| Fixture: `max_n_genes_all_studies=20000`, two studies, three replicates, gene means `1..G`,
    !| residuals from a linear-congruential sequence (`x_{n+1} = (1103515245*n + 12345) mod 2^31`,
    !| scaled to `[-2, 2]`). The default grid is (566, 141), (453, 176), (362, 220), (290, 276),
    !| (232, 345), (200, 400) (`n_points_high = ceiling(4*sqrt(20000)) = 566`, GAMMA decay 452.8,
    !| 362.2, 289.8, 231.9, then 185.5 < 200 and the floor 200 added; `n_neighbors =
    !| floor(20000/(0.25*h))`).
    !| Study 2's residuals are multiplied by SCALED_BLOCK_FACTOR (6) in every second block of
    !| SCALED_BLOCK_GENES (300) genes, so the studies really differ and the per-point JSD depends
    !| on how a neighborhood mixes the blocks: the observed JSD drifts from candidate to candidate
    !| by more than its narrow bootstrap interval. On the plain LCG data the per-study bootstrap
    !| intervals `[J, J + bias]` shrink and nest from one candidate to the next, so CI overlap
    !| plateaus there (found by running it); with the scaled blocks no overlap reaches 0.9 for
    !| both studies, and all six candidates are evaluated.
    !| The factor was 3 until 2026-11-04. With 3 the largest per-transition minimum overlap over
    !| the two studies was 0.889 (candidate 5 to 6), only 0.011 below the threshold 0.9, so a
    !| small numerical change could have made the search plateau and the test fail for no real
    !| reason. With 6 the traced minima are 0.736, 0.697, 0.534, 0.011 and 0.000 (found by running
    !| the search with factors 3 to 6), so the largest is 0.164 below the threshold; the test
    !| asserts that this margin stays at least MIN_OVERLAP_MARGIN (0.1), replayed from the traces.
    !| The selected candidate must be the one with the smallest median traced CI width (replayed
    !| here from the traces): (200, 400), the last one, since the intervals shrink with the
    !| coarser grid (median widths 0.0044 against 0.0057 for the runner-up). Its CI must be its
    !| own traced CI.
    !| Pinned to the occupancy bin-count search, the symmetric divergence and
    !| `delta_abs_tolerance = 0` (the defaults when this fixture was built) to stay close to it;
    !| the interval below is RE-CAPTURED (run through the implementation, not hand-derived: its
    !| bounds are order statistics of the bootstrap JSDs), the selection is replayed from the traces.
    subroutine test_param_search_no_plateau_uses_smallest_uncertainty()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 20000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32), parameter :: SCALED_BLOCK_GENES = 300_int32
            !! Length of the gene blocks whose study-2 residuals alternate between scaled and not
        real(real64), parameter :: SCALED_BLOCK_FACTOR = 6.0_real64
            !! Factor of study 2's residuals in every second block
        real(real64), parameter :: OVERLAP_THRESHOLD = 0.9_real64
            !! The default `succeeding_ci_overlap` the search applies
        real(real64), parameter :: MIN_OVERLAP_MARGIN = 0.1_real64
            !! Least distance the largest per-transition minimum overlap keeps below OVERLAP_THRESHOLD
        integer(int32) :: i_gene, i_study, i_rep, k, i_transition
        real(real64) :: largest_min_overlap

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                do i_rep = 1, max_n_reps_all_studies
                    k = i_rep + max_n_reps_all_studies*(i_gene - 1) + &
                        (i_study - 1)*max_n_reps_all_studies*max_n_genes_all_studies
                    residuals(i_rep, i_gene, i_study) = 4.0_real64* &
                        (mod(1103515245.0_real64*real(k, real64) + 12345.0_real64, 2147483648.0_real64) &
                         /2147483648.0_real64 - 0.5_real64)
                end do
            end do
        end do

        ! Study 2's residuals SCALED_BLOCK_FACTOR times larger in every second block of
        ! SCALED_BLOCK_GENES genes (see the doc comment).
        do i_gene = 1, max_n_genes_all_studies
            if (mod((i_gene - 1)/SCALED_BLOCK_GENES, 2_int32) == 1_int32) &
                residuals(:, i_gene, 2) = SCALED_BLOCK_FACTOR*residuals(:, i_gene, 2)
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               random_seed=1_int32, &
                                               bin_count_mode=MODE_BIN_COUNT_OCCUPANCY, &
                                               divergence_mode=MODE_DIVERGENCE_SYMMETRIC, delta_abs_tolerance=0.0_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: ierr should be OK")
        call assert_equal_int(n_admissible_evaluated, 6_int32, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "all six candidates were admissible and evaluated")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                          "no candidate ever plateaus under this fixture")
        call assert_equal_int(n_points, 200_int32, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_points")
        call assert_equal_int(n_neighbors, 400_int32, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_neighbors")
        call assert_true(all(best_candidate_pair_confidence_interval /= -1.0_real64), &
                         "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                         "a real confidence interval is returned, not the -1.0 sentinel")
        ! The CI to a relative 1e-2: its bounds are order statistics of the bootstrap JSDs, and under
        ! ifx's default fast floating-point model a residual on a bin edge can land in the other bin,
        ! which moved a bound by 0.4%. Which candidate is selected is checked exactly above, and that
        ! the CI is that candidate's own bootstrap CI is checked exactly below.
        ! The pinned bounds are regression values, captured from the code's own output (gfortran),
        ! not derived independently: a change in them signals that something changed, not that the
        ! new or the old value is wrong.
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 1), &
                                        [1.1404567238247240e-01_real64, 1.1739126333224699e-01_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_uses_smallest_uncertainty: study 1 CI")
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 2), &
                                        [4.0739786527379751e-02_real64, 4.6168603987081377e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_uses_smallest_uncertainty: study 2 CI")

        ! The margin to the plateau: no transition comes close to every study passing the threshold.
        largest_min_overlap = -1.0_real64
        do i_transition = 2, n_admissible_evaluated
            largest_min_overlap = max(largest_min_overlap, minval(trace_ci_overlap(:, i_transition)))
        end do
        call assert_true(largest_min_overlap <= OVERLAP_THRESHOLD - MIN_OVERLAP_MARGIN, &
                         "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                         "the largest per-transition minimum overlap stays clearly below the threshold")

        call assert_selected_is_smallest_median_width(trace_ci_width, trace_n_points, trace_n_neighbors, n_studies, &
                                                      n_admissible_evaluated, n_points, n_neighbors, "test_param_search_no_plateau_uses_smallest_uncertainty: ")
        call assert_selected_ci_matches_trace(best_candidate_pair_confidence_interval, n_points, n_neighbors, &
                                              trace_n_points, trace_n_neighbors, trace_ci_lower, trace_ci_upper, &
                                              n_studies, n_admissible_evaluated, &
                                              "test_param_search_no_plateau_uses_smallest_uncertainty: ")
        call assert_ci_overlap_trace_vs_previous_column(trace_ci_lower, trace_ci_upper, trace_ci_overlap, n_studies, &
                                                        n_admissible_evaluated, &
                                                        "test_param_search_no_plateau_uses_smallest_uncertainty: ")

    end subroutine test_param_search_no_plateau_uses_smallest_uncertainty

    !> The no-plateau fallback under `plateau_mode=MODE_PLATEAU_EFFECT_SIZE` on the plain LCG fixture
    !| (no scaled blocks): the studies hardly differ, the observed JSD changes by more than 5%/10%
    !| between candidates, so the effect size never plateaus and all six candidates are evaluated.
    !| Fixture: `max_n_genes_all_studies=20000`, two studies, three replicates, gene means `1..G`,
    !| residuals from a linear-congruential sequence (`x_{n+1} = (1103515245*n + 12345) mod 2^31`,
    !| scaled to `[-2, 2]`). The default grid is (566, 141), (453, 176), (362, 220), (290, 276),
    !| (232, 345), (200, 400) (`n_points_high = ceiling(4*sqrt(20000)) = 566`, GAMMA decay 452.8,
    !| 362.2, 289.8, 231.9, then 185.5 < 200 and the floor 200 added; `n_neighbors =
    !| floor(20000/(0.25*h))`).
    !| The selected candidate must be the one with the smallest median traced CI width (replayed
    !| here): (200, 400). Its CI must be its own traced CI.
    !| Pinned to the occupancy bin-count search, the symmetric divergence and
    !| `delta_abs_tolerance = 0` (the defaults when this fixture was built) to stay close to it;
    !| the selection and interval below are nevertheless RE-CAPTURED (run through the
    !| implementation, not hand-derived), because the pooled bootstrap they were first recorded
    !| with is gone and the default grid changed.
    subroutine test_param_search_no_plateau_effect_size_smallest_uncertainty()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 20000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study, i_rep, k

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                do i_rep = 1, max_n_reps_all_studies
                    k = i_rep + max_n_reps_all_studies*(i_gene - 1) + &
                        (i_study - 1)*max_n_reps_all_studies*max_n_genes_all_studies
                    residuals(i_rep, i_gene, i_study) = 4.0_real64* &
                        (mod(1103515245.0_real64*real(k, real64) + 12345.0_real64, 2147483648.0_real64) &
                         /2147483648.0_real64 - 0.5_real64)
                end do
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                               random_seed=1_int32, &
                                               bin_count_mode=MODE_BIN_COUNT_OCCUPANCY, &
                                               divergence_mode=MODE_DIVERGENCE_SYMMETRIC, delta_abs_tolerance=0.0_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: ierr should be OK")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                          "no candidate ever plateaus under effect-size mode on this fixture")
        call assert_equal_int(n_points, 200_int32, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_points")
        call assert_equal_int(n_neighbors, 400_int32, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_neighbors")
        call assert_equal_int(n_admissible_evaluated, 6_int32, "test_param_search_no_plateau_effect_size_smallest_uncertainty: all six candidates evaluated")
        call assert_true(all(best_candidate_pair_confidence_interval /= -1.0_real64), &
                         "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                         "a real confidence interval is returned, not the -1.0 sentinel")
        ! The CI to a relative 1e-2: its bounds are order statistics of the bootstrap JSDs, and under
        ! ifx's default fast floating-point model a residual on a bin edge can land in the other bin,
        ! which moved a bound by 0.4%. Which candidate is selected is checked exactly above, and that
        ! the CI is that candidate's own bootstrap CI is checked exactly below.
        ! The pinned bounds are regression values, captured from the code's own output (gfortran),
        ! not derived independently: a change in them signals that something changed, not that the
        ! new or the old value is wrong.
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 1), &
                                        [3.4260799566692790e-04_real64, 9.9783227086857430e-03_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_effect_size_smallest_uncertainty: study 1 CI")
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 2), &
                                        [3.4264408075780086e-04_real64, 1.0035674179409808e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_effect_size_smallest_uncertainty: study 2 CI")

        call assert_selected_is_smallest_median_width(trace_ci_width, trace_n_points, trace_n_neighbors, n_studies, &
                                                      n_admissible_evaluated, n_points, n_neighbors, "test_param_search_no_plateau_effect_size_smallest_uncertainty: ")
        call assert_selected_ci_matches_trace(best_candidate_pair_confidence_interval, n_points, n_neighbors, &
                                              trace_n_points, trace_n_neighbors, trace_ci_lower, trace_ci_upper, &
                                              n_studies, n_admissible_evaluated, &
                                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: ")
    end subroutine test_param_search_no_plateau_effect_size_smallest_uncertainty

    !> The no-plateau fallback under `plateau_mode=MODE_PLATEAU_BOTH`, on the scaled-block fixture of
    !| test_param_search_no_plateau_uses_smallest_uncertainty, where CI overlap never plateaus. The
    !| effect-size thresholds are 1e-300 here, so that only a zero change could qualify and the
    !| effect size does not plateau either (with the default thresholds it would on this fixture).
    !| Same selection and CI as the CI-overlap test (SCALED_BLOCK_FACTOR 6 there and here; see
    !| there why it is no longer 3).
    !| Pinned to the occupancy bin-count search, the symmetric divergence and
    !| `delta_abs_tolerance = 0` (the defaults when this fixture was built) to stay close to it;
    !| the interval below is RE-CAPTURED (run through the implementation, not hand-derived), the
    !| selection is replayed from the traces.
    subroutine test_param_search_no_plateau_both_uses_smallest_uncertainty()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 20000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32), parameter :: SCALED_BLOCK_GENES = 300_int32
            !! Length of the gene blocks whose study-2 residuals alternate between scaled and not
        real(real64), parameter :: SCALED_BLOCK_FACTOR = 6.0_real64
            !! Factor of study 2's residuals in every second block
        integer(int32) :: i_gene, i_study, i_rep, k

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                do i_rep = 1, max_n_reps_all_studies
                    k = i_rep + max_n_reps_all_studies*(i_gene - 1) + &
                        (i_study - 1)*max_n_reps_all_studies*max_n_genes_all_studies
                    residuals(i_rep, i_gene, i_study) = 4.0_real64* &
                        (mod(1103515245.0_real64*real(k, real64) + 12345.0_real64, 2147483648.0_real64) &
                         /2147483648.0_real64 - 0.5_real64)
                end do
            end do
        end do

        ! Study 2's residuals SCALED_BLOCK_FACTOR times larger in every second block of
        ! SCALED_BLOCK_GENES genes (see the doc comment).
        do i_gene = 1, max_n_genes_all_studies
            if (mod((i_gene - 1)/SCALED_BLOCK_GENES, 2_int32) == 1_int32) &
                residuals(:, i_gene, 2) = SCALED_BLOCK_FACTOR*residuals(:, i_gene, 2)
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_BOTH, delta_median_threshold=1.0e-300_real64, &
                                               delta_max_threshold=1.0e-300_real64, &
                                               random_seed=1_int32, &
                                               bin_count_mode=MODE_BIN_COUNT_OCCUPANCY, &
                                               divergence_mode=MODE_DIVERGENCE_SYMMETRIC, delta_abs_tolerance=0.0_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: ierr should be OK")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                          "neither criterion ever plateaus under this fixture")
        call assert_equal_int(n_points, 200_int32, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_points, same as the CI-overlap mode's fallback")
        call assert_equal_int(n_neighbors, 400_int32, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_neighbors")
        call assert_equal_int(n_admissible_evaluated, 6_int32, "test_param_search_no_plateau_both_uses_smallest_uncertainty: all six candidates evaluated")
        call assert_true(all(best_candidate_pair_confidence_interval /= -1.0_real64), &
                         "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                         "a real confidence interval is returned, not the -1.0 sentinel")
        ! The CI to a relative 1e-2: its bounds are order statistics of the bootstrap JSDs, and under
        ! ifx's default fast floating-point model a residual on a bin edge can land in the other bin,
        ! which moved a bound by 0.4%. Which candidate is selected is checked exactly above, and that
        ! the CI is that candidate's own bootstrap CI is checked exactly below.
        ! The pinned bounds are regression values, captured from the code's own output (gfortran),
        ! not derived independently: a change in them signals that something changed, not that the
        ! new or the old value is wrong.
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 1), &
                                        [1.1404567238247240e-01_real64, 1.1739126333224699e-01_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_both_uses_smallest_uncertainty: study 1 CI")
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 2), &
                                        [4.0739786527379751e-02_real64, 4.6168603987081377e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_both_uses_smallest_uncertainty: study 2 CI")

        call assert_selected_is_smallest_median_width(trace_ci_width, trace_n_points, trace_n_neighbors, n_studies, &
                                                      n_admissible_evaluated, n_points, n_neighbors, "test_param_search_no_plateau_both_uses_smallest_uncertainty: ")
        call assert_selected_ci_matches_trace(best_candidate_pair_confidence_interval, n_points, n_neighbors, &
                                              trace_n_points, trace_n_neighbors, trace_ci_lower, trace_ci_upper, &
                                              n_studies, n_admissible_evaluated, &
                                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: ")
    end subroutine test_param_search_no_plateau_both_uses_smallest_uncertainty

    !> Issue #187: two points with DIFFERENT `n_bins_per_point`, where each point's own
    !| valid-range columns satisfy `min_count`, but the padded columns beyond each point's own
    !| count are deliberately set BELOW `min_count`. If the `i_bin <= n_bins_per_point(i_point)`
    !| guard were removed or broken, this exact fixture would fail on the padded columns -- so a
    !| gate that still passes here proves the guard is load-bearing, not incidental.
    !| Point 1 has 3 valid bins (all count=10) plus 1 padded column (count=0, deliberately below
    !| min_count=5); point 2 has only 1 valid bin (count=10) plus 3 padded columns (count=0).
    subroutine test_mean_pmf_min_counts_per_point_bins_differ_all_pass()
        integer(int32), parameter :: n_bins = 4, n_points = 2
        integer(int32) :: mean_pmf_counts(n_points, n_bins)
        integer(int32) :: n_bins_per_point(n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        n_bins_per_point = [3, 1]
        ! Point 1: valid bins 1:3 = 10 (>= min_count), padded bin 4 = 0 (< min_count, must be skipped)
        mean_pmf_counts(1, :) = [10, 10, 10, 0]
        ! Point 2: valid bin 1 = 10 (>= min_count), padded bins 2:4 = 0 (< min_count, must be skipped)
        mean_pmf_counts(2, :) = [10, 0, 0, 0]

        call check_mean_pmf_min_counts(mean_pmf_counts, n_bins, n_bins_per_point, n_points, 5_int32, all_pass)

        call assert_true(all_pass, "test_mean_pmf_min_counts_per_point_bins_differ_all_pass: "// &
                         "each point's own valid-range bins pass; padded columns below min_count "// &
                         "must be ignored by the i_bin <= n_bins_per_point(i_point) guard")
    end subroutine test_mean_pmf_min_counts_per_point_bins_differ_all_pass

    !> Issue #187: same per-point-bins-differ setup as above, but point 2's own valid-range bin
    !| genuinely fails to reach `min_count` this time. Confirms all-or-nothing is preserved across
    !| points, just correctly scoped per point now -- a genuine failure inside a point's own valid
    !| range still fails the whole gate, even though point 1 is fine.
    subroutine test_mean_pmf_min_counts_per_point_bins_differ_one_point_fails()
        integer(int32), parameter :: n_bins = 4, n_points = 2
        integer(int32) :: mean_pmf_counts(n_points, n_bins)
        integer(int32) :: n_bins_per_point(n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        n_bins_per_point = [3, 1]
        ! Point 1: valid bins 1:3 = 10 (>= min_count), padded bin 4 = 0 (must be skipped)
        mean_pmf_counts(1, :) = [10, 10, 10, 0]
        ! Point 2: valid bin 1 = 2 (< min_count = 5, a genuine failure), padded bins 2:4 = 0
        mean_pmf_counts(2, :) = [2, 0, 0, 0]

        call check_mean_pmf_min_counts(mean_pmf_counts, n_bins, n_bins_per_point, n_points, 5_int32, all_pass)

        call assert_false(all_pass, "test_mean_pmf_min_counts_per_point_bins_differ_one_point_fails: "// &
                          "point 2's own valid-range bin genuinely below min_count must fail the "// &
                          "whole gate, even though point 1's own valid range is fine")
    end subroutine test_mean_pmf_min_counts_per_point_bins_differ_one_point_fails

    !> Issue #187's occupancy FAILURE policy, end to end through the parameter search: a genuinely
    !| degenerate neighborhood (not merely an artificially huge `min_residuals_per_bin`, contrast
    !| `test_param_search_no_plateau_falls_back_to_finest` above, which forces failure that way)
    !| must make gate 2 (`check_mean_pmf_min_counts`) reject the candidate, so it is never
    !| counted as admissible.
    !|
    !| Same grid as `test_param_search_no_plateau_falls_back_to_finest`
    !| (`max_n_genes_all_studies=2000` with the GRID_2000_* options, finest candidate `(300, 26)`), and `min_neighbor_overlap=0.0`
    !| so gate 1 always passes trivially (tie-extended full-range neighborhoods from constant gene
    !| means, exactly as that test's own comment explains). Unlike that test, `min_residuals_per_bin`
    !| is left at its DEFAULT (10) here -- the rejection instead comes from making every residual in
    !| the whole dataset exactly `0.0_real64`. A pooled neighborhood's residuals are then ALL identical,
    !| so at any bin count `M >= 2` every bin except the one containing `0.0` has occupancy exactly
    !| `0 < 10`, and `M=1` is never tried (the default `m_min=3`) -- so
    !| `determine_bin_count_occupancy_impl` cannot find any admissible `M` for ANY point, in ANY
    !| candidate: `occupancy_failed=.true.` throughout, `selected_n_bins=m_min=3`, and the resulting
    !| 3-bin mean pmf (also all mass in one bin) then fails gate 2's own `min_residuals_per_bin` check
    !| the same way, for every candidate in the grid -- not just the first one tested. This is a
    !| stronger, more literal reading of "genuine occupancy FAILURE" than an oversized threshold: the
    !| data itself cannot support ANY histogram resolution above 1 bin.
    !|
    !| `n_admissible_evaluated` must therefore be exactly `0` (no `trace_*` columns at all, per Issue
    !| #178's own "a candidate that failed either gate has no trace_* entry at all" convention), and
    !| the routine falls back to the finest-resolution candidate `(300, 26)` with the confidence
    !| interval reset to `-1.0` and `plateau_established=.false.` -- case 3 of the final
    !| candidate-selection block, exactly like `test_param_search_no_plateau_falls_back_to_finest`,
    !| but reached here via genuine data sparsity rather than an artificial threshold. Values below
    !| are script-verified against the actual implementation (not hand-derived beyond the reasoning
    !| above), via a temporary debug print removed before landing this test.
    subroutine test_param_search_occupancy_failure_rejects_candidate()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                residuals(:, i_gene, i_study) = 0.0_real64
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                grid_points_factor=GRID_2000_POINTS_FACTOR, &
                                                grid_min_points=GRID_2000_MIN_POINTS, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_occupancy_failure_rejects_candidate: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 5_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, &
                                               plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_neighbor_overlap=0.0_real64, plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               grid_points_factor=GRID_2000_POINTS_FACTOR, &
                                               grid_min_points=GRID_2000_MIN_POINTS, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_occupancy_failure_rejects_candidate: ierr should be OK")
        call assert_equal_int(n_admissible_evaluated, 0_int32, &
                              "test_param_search_occupancy_failure_rejects_candidate: "// &
                              "every candidate's genuine occupancy failure makes gate 2 reject it, "// &
                              "so none is ever counted admissible")
        call assert_false(plateau_established, &
                          "test_param_search_occupancy_failure_rejects_candidate: "// &
                          "no candidate was ever admissible, so no plateau could be established")
        call assert_equal_int(n_points, 300_int32, &
                              "test_param_search_occupancy_failure_rejects_candidate: "// &
                              "falls back to the finest-resolution n_points")
        call assert_equal_int(n_neighbors, 26_int32, &
                              "test_param_search_occupancy_failure_rejects_candidate: "// &
                              "falls back to the finest-resolution n_neighbors")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 1), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_occupancy_failure_rejects_candidate: "// &
                                     "study 1 CI reset to -1.0, since gate 2 rejected every candidate")
        call assert_equal_array_real(best_candidate_pair_confidence_interval(:, 2), [-1.0_real64, -1.0_real64], 2_int32, TOL, &
                                     "test_param_search_occupancy_failure_rejects_candidate: "// &
                                     "study 2 CI reset to -1.0")
    end subroutine test_param_search_occupancy_failure_rejects_candidate

    !> Issue #187's central claim -- "different neighborhoods may use different numbers of bins" --
    !| verified through `trace_selected_n_bins`, not just through `determine_bin_count_occupancy`
    !| directly (already covered by the `test_determine_bin_count_occupancy_*` suite below): a
    !| SINGLE candidate whose 300 reference points split into two clearly different residual
    !| dispersion regimes must end up with a genuinely non-constant `trace_selected_n_bins` column.
    !|
    !| `max_n_genes_all_studies=100` with `grid_min_points=GRID_FLOOR_300` collapses the grid to
    !| exactly one candidate, `(300, 1)` --
    !| exactly `test_param_search_single_candidate_bypasses_plateau`'s own grid collapse, so with
    !| `n_neighbors=1` every reference point's pooled neighborhood is just ONE gene's residuals,
    !| repeated across `max_n_reps_all_studies=3` replicates and `n_studies=2` studies: exactly 6
    !| pooled residuals per point, regardless of which gene. Genes 1-50 ("clustered") all get the
    !| SAME residual, `0.0_real64`, on every replicate of every study. Genes 51-100 ("spread") get 6
    !| DISTINCT values laid out across `(rep, study)` -- `{-2.5, -1.5, -0.5, 0.5, 1.5, 2.5}`.
    !|
    !| `m_min=1` (overriding the default 3) and `min_residuals_per_bin=1` (overriding the default 10)
    !| are both necessary for this fixture: a clustered point's 6 identical values can never fill more
    !| than 1 bin without leaving another one empty, so at the default `m_min=3` it would be a genuine
    !| occupancy FAILURE (`test_param_search_occupancy_failure_rejects_candidate` above already covers
    !| that path) rather than a valid, admissible, small `M_j` -- `m_min=1` lets a clustered point
    !| legitimately select `M_j=1` instead. Hand-traced through
    !| [[tox_data_integration_js_comp_test_binning_impl(module):determine_bin_count_occupancy_impl(interface)]]'s
    !| own geometric search (`gamma_occupancy` default 1.25); Step 3 makes both points' own
    !| `shared_residual_range_low`/`_high` their own 5th/95th-percentile-derived range, not the old
    !| dataset-wide `[-3, 3]`:
    !| - Clustered (all six residuals `0.0`): every percentile of a constant array is that same
    !|   constant, so `R_low = R_high = 0.0` -- the same zero-range degenerate fallback
    !|   (`bin_width=1.0`, single occupied bin) `histogram_bin_counts` already used before Step 3,
    !|   just reached by a different route (a derived, not caller-supplied, zero span). `M=1`: all
    !|   six land in the one bin, `min_occ=6>=1` -> valid. `M=2` next (`ceil(1.25*1)=2`): the
    !|   fallback `bin_width=1.0` does not depend on `M`, so both bins still resolve to the same
    !|   single occupied index -> `min_occ=0<1` -> invalid immediately. Stage 2 refines the (2,1)
    !|   interval, which is empty (nothing strictly between 1 and 2) -> `best_m=1`, unchanged from
    !|   before Step 3.
    !| - Spread (`{-2.5,-1.5,-0.5,0.5,1.5,2.5}`): `rank(0.05,6)=0.05*5+1=1.25` -> interpolate
    !|   value(1)=-2.5, value(2)=-1.5 at fraction 0.25 -> `R_low=-2.25`; `rank(0.95,6)=5.75` ->
    !|   interpolate value(5)=1.5, value(6)=2.5 at fraction 0.75 -> `R_high=2.25` (span `4.5`,
    !|   narrower than the old `[-3,3]`, so the two extreme values now clamp). Retracing the
    !|   geometric ladder against this narrower span: `M=1` (bin_width 4.5, one bin) -> `min_occ=6`;
    !|   `M=2` (bin_width 2.25) -> `[3,3]`, `min_occ=3`; `M=3` (bin_width 1.5) -> `[2,2,2]`,
    !|   `min_occ=2`; `M=4` (`ceil(1.25*3)=3.75->4`, bin_width 1.125) -> `[2,1,1,2]`, `min_occ=1` --
    !|   all four valid so far. `M=5` (`ceil(1.25*4)=5`, bin_width 0.9, boundaries
    !|   `[-2.25,-1.35),[-1.35,-0.45),[-0.45,0.45),[0.45,1.35),[1.35,2.25]`) -> the clamped/original
    !|   values `{-2.25,-1.5,-0.5,0.5,1.5,2.25}` fall `[2,1,0,1,2]` -- the MIDDLE bin
    !|   `[-0.45,0.45)` is empty (no residual value lands near zero), `min_occ=0<1` -> invalid.
    !|   Stage 2 refines the interval strictly between `m_valid=4` and `m_invalid=5`, which is
    !|   empty (no integer strictly between 4 and 5) -> `best_m=4`, a materially different result
    !|   from the pre-Step-3 `best_m=6` (the old wider `[-3,3]` span never created that empty
    !|   middle bin at any `M` up to 6).
    !| So `trace_selected_n_bins(:, 1)` must contain BOTH `1` (every point whose nearest gene is
    !| clustered) and `4` (every point whose nearest gene is spread) -- never a single constant value
    !| across all 300 rows. `min_neighbor_overlap=0.0` keeps gate 1 trivial (as in the single-candidate
    !| test above), and since every point's own selected `M_j` is, by construction, the LARGEST `M`
    !| its own pooled residuals actually support, gate 2 also passes for every point, so the single
    !| candidate is genuinely admissible (`n_admissible_evaluated=1`) -- script-verified against the
    !| actual implementation, matching this hand trace exactly.
    !| The occupancy bin-count search (the default before Stone-equal) is passed explicitly, because the
    !| bin counts above are hand-traced through it.
    subroutine test_param_search_different_neighborhoods_different_m_j()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 100, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, i_gene, i_study
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
            end do
        end do
        do i_gene = 1, 50
            residuals(:, i_gene, :) = 0.0_real64
        end do
        do i_gene = 51, max_n_genes_all_studies
            residuals(1, i_gene, 1) = -2.5_real64
            residuals(2, i_gene, 1) = -1.5_real64
            residuals(3, i_gene, 1) = -0.5_real64
            residuals(1, i_gene, 2) = 0.5_real64
            residuals(2, i_gene, 2) = 1.5_real64
            residuals(3, i_gene, 2) = 2.5_real64
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                grid_min_points=GRID_FLOOR_300, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_different_neighborhoods_different_m_j: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 5_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, &
                                               plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=1_int32, min_neighbor_overlap=0.0_real64, &
                                               m_min=1_int32, plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               grid_min_points=GRID_FLOOR_300, random_seed=1_int32, &
                                               bin_count_mode=MODE_BIN_COUNT_OCCUPANCY)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_different_neighborhoods_different_m_j: ierr should be OK")
        call assert_equal_int(n_admissible_evaluated, 1_int32, &
                              "test_param_search_different_neighborhoods_different_m_j: "// &
                              "the sole (collapsed-grid) candidate is admissible")
        call assert_equal_int(trace_n_points(1), 300_int32, &
                              "test_param_search_different_neighborhoods_different_m_j: trace_n_points(1)")
        call assert_true(logical(minval(trace_selected_n_bins(1:trace_n_points(1), 1)) /= &
                                 maxval(trace_selected_n_bins(1:trace_n_points(1), 1)), kind=c_bool), &
                         "test_param_search_different_neighborhoods_different_m_j: "// &
                         "trace_selected_n_bins(1:trace_n_points(1), 1) is NOT constant across its rows")
        call assert_equal_int(minval(trace_selected_n_bins(1:trace_n_points(1), 1)), 1_int32, &
                              "test_param_search_different_neighborhoods_different_m_j: "// &
                              "the clustered points' own M_j (hand-traced above)")
        call assert_equal_int(maxval(trace_selected_n_bins(1:trace_n_points(1), 1)), 4_int32, &
                              "test_param_search_different_neighborhoods_different_m_j: "// &
                              "the spread points' own M_j (hand-traced above)")
    end subroutine test_param_search_different_neighborhoods_different_m_j

    !> Issue #187's final-selection wiring: the routine's returned `n_bins_per_point` must equal the
    !| `trace_selected_n_bins` COLUMN of whichever candidate was ACTUALLY selected -- not the column
    !| of the first admissible candidate, and not a stale snapshot left over from an earlier
    !| candidate. `test_param_search_finds_plateau_mid_grid` and the no-plateau fallback tests above
    !| already confirm the SELECTED `(n_points, n_neighbors)` is correct; this test additionally
    !| confirms the per-point BIN COUNTS returned alongside it are correct too, in a fixture where the
    !| search genuinely evaluates more than one admissible candidate before stopping (so the snapshot
    !| this checks against is not trivially the only one ever written).
    !|
    !| Same LCG-residual fixture as `test_param_search_no_plateau_uses_smallest_uncertainty`
    !| (`max_n_genes_all_studies=20000`, deterministic pseudo-random residuals, `random_seed=1`), but
    !| with `min_residuals_per_bin=30` instead of that test's `0` -- `0` makes every point's occupancy
    !| search trivially run all the way to `m_max` (every `min_occ>=0` unconditionally), which would
    !| make `trace_selected_n_bins` constant everywhere and this test unable to distinguish "returned
    !| the right column" from "returned any column" (they would all read the same value). `30` is
    !| large enough, relative to this fixture's per-candidate pooled residual counts, to make the
    !| occupancy search actually bind: bin counts vary WITHIN a candidate's own column (real per-point
    !| dispersion differences in the pseudo-random residuals) -- script-verified via a temporary debug
    !| print (swept several thresholds; higher ones, e.g. `70` and above, turned out to make EVERY
    !| point in a column pick the identical bin count under Step 3's own local per-point range --
    !| every point's own pooled residual set is the same size for a fixed candidate regardless of
    !| which genes it pools, and this fixture's residuals are close enough to identically distributed
    !| that the occupancy search converges on one answer everywhere at a high threshold; `30` sits low
    !| enough to still show real point-to-point spread). Pinned to the occupancy bin-count search
    !| (whose `min_residuals_per_bin` this fixture tunes), the symmetric divergence and
    !| `delta_abs_tolerance = 0` (the defaults it was built with). RE-CAPTURED (run through the
    !| implementation, not hand-derived) for the default grid of
    !| test_param_search_no_plateau_uses_smallest_uncertainty and the per-study bootstrap:
    !| `n_admissible_evaluated=2`, `plateau_established=.true.` (CI overlap of candidate 2 with
    !| candidate 1 above 0.9 for both studies), selecting the SECOND admissible candidate
    !| `(453, 176)` -- not the first, so the running best-candidate bin-count snapshot is genuinely
    !| overwritten as the loop progresses. That column's own bin counts range over `{28, ..., 31}`
    !| (not constant), while column 1's range over `{23, 24}` -- so a wiring bug that returned
    !| column 1's snapshot instead would be caught by the final elementwise comparison below.
    subroutine test_param_search_final_n_bins_matches_selected_trace_column()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 20000, max_n_reps_all_studies = 3
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_global_js_divergence(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_width_relative(n_studies, MAX_CANDIDATE_PAIRS), &
            trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
        real(real64) :: trace_delta(n_studies, MAX_CANDIDATE_PAIRS), trace_delta_median(MAX_CANDIDATE_PAIRS), &
            trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32) :: i_gene, i_study, i_rep, k, t, selected_column

        do i_study = 1, n_studies
            do i_gene = 1, max_n_genes_all_studies
                gene_means(i_gene, i_study) = real(i_gene, real64)
                do i_rep = 1, max_n_reps_all_studies
                    k = i_rep + max_n_reps_all_studies*(i_gene - 1) + &
                        (i_study - 1)*max_n_reps_all_studies*max_n_genes_all_studies
                    residuals(i_rep, i_gene, i_study) = 4.0_real64* &
                        (mod(1103515245.0_real64*real(k, real64) + 12345.0_real64, 2147483648.0_real64) &
                         /2147483648.0_real64 - 0.5_real64)
                end do
            end do
        end do

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "candidate bounds ierr should be OK")
        allocate (n_bins_per_point(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        allocate (shared_residual_range_low(max_n_points_candidate), shared_residual_range_high(max_n_points_candidate))
        allocate (trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                 trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, &
                                               plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, &
                                               trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, &
                                               min_residuals_per_bin=30_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               random_seed=1_int32, &
                                               bin_count_mode=MODE_BIN_COUNT_OCCUPANCY, &
                                               divergence_mode=MODE_DIVERGENCE_SYMMETRIC, delta_abs_tolerance=0.0_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: ierr should be OK")
        call assert_equal_int(n_admissible_evaluated, 2_int32, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "two candidates evaluated before the plateau -- not the first")
        call assert_true(plateau_established, &
                         "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                         "a genuine CI-overlap plateau is found under this stricter min_residuals_per_bin")
        call assert_equal_int(n_points, 453_int32, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "selects the SECOND admissible candidate's n_points, not the first")
        call assert_equal_int(n_neighbors, 176_int32, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "selects the second admissible candidate's n_neighbors")

        ! Find the trace column matching the actually-selected (n_points, n_neighbors) pair, rather
        ! than assuming it is column n_admissible_evaluated -- self-verifying regardless of which
        ! column the routine actually stopped at.
        selected_column = -1_int32
        do t = 1, n_admissible_evaluated
            if (trace_n_points(t) == n_points .and. trace_n_neighbors(t) == n_neighbors) then
                selected_column = t
                exit
            end if
        end do
        call assert_equal_int(selected_column, 2_int32, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "the selected candidate is trace column 2 (script-verified)")
        call assert_true(logical(minval(trace_selected_n_bins(1:n_points, selected_column)) /= &
                                 maxval(trace_selected_n_bins(1:n_points, selected_column)), kind=c_bool), &
                         "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                         "the selected column's own bin counts are not constant either (28 to 31)")
        call assert_true(all(n_bins_per_point(1:n_points) == trace_selected_n_bins(1:n_points, selected_column)), &
                         "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                         "returned n_bins_per_point equals the ACTUALLY-selected candidate's trace column, "// &
                         "not a stale earlier snapshot")
    end subroutine test_param_search_final_n_bins_matches_selected_trace_column

    !> run_js_comp_test_parameter_search with `bin_count_mode` omitted and with
    !| MODE_BIN_COUNT_STONE_EQUAL passed explicitly gives identical outputs, exactly (Stone fixture,
    !| floor 3: both candidates are traced, as simulated with the Python bindings).
    subroutine test_param_search_bin_count_mode_default_is_stone_equal()
        character(len=*), parameter :: name = "test_param_search_bin_count_mode_default_is_stone_equal: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        type(fixed_k_search_outputs) :: a, b
        integer(int32) :: ierr_a, ierr_b

        call build_adaptive_stone_fixture(gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, a, ierr_a, min_residuals_per_bin=3_int32)
        call run_fixed_k_search(gene_means, residuals, b, ierr_b, min_residuals_per_bin=3_int32, &
                                bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"explicit: ierr")
        call assert_equal_int(a%n_admissible, 2_int32, name//"both candidates traced")
        call assert_fixed_k_searches_equal(name, a, b)
    end subroutine test_param_search_bin_count_mode_default_is_stone_equal

    !> run_js_comp_test_parameter_search in every Stone mode (Stone fixture, floors 0 and 3): for
    !| every traced candidate, its neighborhoods rebuilt from the traced `(n_points, n_neighbors)`
    !| with pool_means and construct_neighborhoods_ranged, every point's traced bin count, flag,
    !| range and diagnostics equal determine_bin_count_stone on that point's pool (gathered with
    !| gather_pooled_neighborhood_residuals, each study's block labelled as its study). Both
    !| candidates are traced at both floors, and floor 3 changes some traced pick of candidate 1
    !| against floor 0 in every mode (simulated with the Python bindings: the bin counts of
    !| candidate 1 sum to 1819/1798/1250 at floor 0 and 1735/1703/1234 at floor 3 for equal,
    !| size-weighted and pooled). Candidate 1's Stone picks also differ from the occupancy
    !| search's.
    !| The occupancy run passes MODE_BIN_COUNT_OCCUPANCY explicitly, since it is no longer the default.
    subroutine test_param_search_stone_matches_standalone()
        character(len=*), parameter :: name = "test_param_search_stone_matches_standalone: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        integer(int32), parameter :: floors(2) = [0_int32, 3_int32]
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        real(real64), allocatable :: x_star(:)
        integer(int32), allocatable :: idx(:, :, :), ranges(:, :), bins_floor0(:)
        type(fixed_k_search_outputs) :: out, occupancy
        type(stone_outputs) :: ref
        integer(int32) :: ierr, i_mode, i_floor, t, i_study, i_point, n_pts, k, n_pool
        character(len=48) :: case_text

        call build_adaptive_stone_fixture(gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, occupancy, ierr, min_residuals_per_bin=0_int32, &
                                bin_count_mode=MODE_BIN_COUNT_OCCUPANCY)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"occupancy run: ierr")
        do i_mode = 1, 3
            do i_floor = 1, 2
                write (case_text, '(a,i0,a,i0,a)') "mode ", modes(i_mode), ", floor ", floors(i_floor), ": "
                call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=floors(i_floor), &
                                        bin_count_mode=modes(i_mode))
                call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"ierr")
                call assert_equal_int(out%n_admissible, 2_int32, name//trim(case_text)//"both candidates traced")
                do t = 1, out%n_admissible
                    n_pts = out%trace_n_points(t)
                    k = out%trace_n_neighbors(t)
                    allocate (x_star(n_pts), idx(k, n_pts, 3), ranges(2, n_pts))
                    call pool_means(reshape(gene_means, [900]), 900_int32, n_pts, n_pool, x_star, ierr)
                    call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"pool_means ierr")
                    do i_study = 1, 3
                        call construct_neighborhoods_ranged(n_pts, x_star, 300_int32, gene_means(:, i_study), k, &
                                                            idx(:, :, i_study), ranges, ierr)
                        call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"construct ierr")
                    end do
                    do i_point = 1, n_pts
                        call stone_reference_point(residuals, idx(:, i_point, :), [k, k, k], modes(i_mode), ref, &
                                                   min_residuals_per_bin=floors(i_floor))
                        call assert_point_matches_stone(name//trim(case_text), ref, out%trace_n_bins(i_point, t), &
                                                        out%trace_occ_failed(i_point, t), out%trace_range_low(i_point, t), &
                                                        out%trace_range_high(i_point, t), out%trace_n_pooled(i_point, t), &
                                                        out%trace_min_occ(i_point, t), out%trace_mean_occ(i_point, t), &
                                                        out%trace_max_occ(i_point, t), out%trace_sturges(i_point, t), &
                                                        out%trace_fd(i_point, t))
                    end do
                    deallocate (x_star, idx, ranges)
                end do
                n_pts = out%trace_n_points(1)
                if (floors(i_floor) == 0_int32) then
                    bins_floor0 = out%trace_n_bins(1:n_pts, 1)
                    call assert_true(logical(any(bins_floor0 /= occupancy%trace_n_bins(1:n_pts, 1)), kind=c_bool), &
                                     name//trim(case_text)//"a Stone pick differs from the occupancy search")
                else
                    call assert_true(logical(any(out%trace_n_bins(1:n_pts, 1) /= bins_floor0), kind=c_bool), &
                                     name//trim(case_text)//"the floor changed a pick")
                end if
            end do
        end do
    end subroutine test_param_search_stone_matches_standalone

    !> In a Stone mode run_js_comp_test_parameter_search ignores `gamma_occupancy`: gamma 1.05 and
    !| 4.0 (pooled mode, floor 3, Stone fixture) give the same selection, bin counts, confidence
    !| interval and traces.
    subroutine test_param_search_stone_ignores_gamma()
        character(len=*), parameter :: name = "test_param_search_stone_ignores_gamma: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        type(fixed_k_search_outputs) :: a, b
        integer(int32) :: ierr_a, ierr_b

        call build_adaptive_stone_fixture(gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, a, ierr_a, min_residuals_per_bin=3_int32, &
                                gamma_occupancy=1.05_real64, bin_count_mode=MODE_BIN_COUNT_STONE_POOLED)
        call run_fixed_k_search(gene_means, residuals, b, ierr_b, min_residuals_per_bin=3_int32, &
                                gamma_occupancy=4.0_real64, bin_count_mode=MODE_BIN_COUNT_STONE_POOLED)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"gamma 1.05: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"gamma 4.0: ierr")
        call assert_equal_int(a%n_admissible, 2_int32, name//"both candidates traced")
        call assert_fixed_k_searches_equal(name, a, b)
    end subroutine test_param_search_stone_ignores_gamma

    !> A `max_n_points_candidate` one below the bound (199 for the default grid's first `n_points`
    !| of 200, `max_n_neighbors_candidate` correct) is rejected by the implementation's joint
    !| capacity check: ERR_INVALID_INPUT at the points capacity (argument 8) through the wrapper,
    !| `n_admissible_evaluated = 0`, instead of the 200th reference point being written past the
    !| arrays it sizes. The exact bounds run the search to completion. The check uses the call's
    !| grid options: the capacity (200, 6) that fits the default grid is rejected for the grid of
    !| GRID_300_POINTS_FACTOR/GRID_300_MIN_POINTS, whose first `n_points` is 300 (its bounds are
    !| (300, `floor(300/(0.25*240)) = 5`)), and that grid's own bounds are accepted.
    subroutine test_param_search_rejects_undersized_max_n_points_candidate()
        character(len=*), parameter :: name = "test_param_search_rejects_undersized_max_n_points_candidate: "
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, ierr, n_admissible
        integer(int32) :: grid_points_bound, grid_neighbors_bound

        call calc_js_comp_test_candidate_bounds(300_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), max_n_points_candidate, max_n_neighbors_candidate], &
                                    [ERR_OK, 200_int32, 6_int32], 3_int32, name//"bounds of the 300-gene default grid")

        call run_fixed_k_search_with_bounds(max_n_points_candidate - 1_int32, max_n_neighbors_candidate, ierr, n_admissible)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"rejected by the implementation, at the points capacity", 8_int32)
        call assert_equal_int(n_admissible, 0_int32, name//"rejected: n_admissible_evaluated is 0")

        call run_fixed_k_search_with_bounds(max_n_points_candidate, max_n_neighbors_candidate, ierr, n_admissible)
        call assert_err(ierr, ERR_OK, name//"the exact bounds are accepted")

        call run_fixed_k_search_with_bounds(max_n_points_candidate, max_n_neighbors_candidate, ierr, n_admissible, &
                                            grid_points_factor=GRID_300_POINTS_FACTOR, grid_min_points=GRID_300_MIN_POINTS)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"the default grid's bounds are too small for a larger grid", 8_int32)
        call assert_equal_int(n_admissible, 0_int32, name//"larger grid: n_admissible_evaluated is 0")

        call calc_js_comp_test_candidate_bounds(300_int32, grid_points_bound, grid_neighbors_bound, &
                                                grid_points_factor=GRID_300_POINTS_FACTOR, &
                                                grid_min_points=GRID_300_MIN_POINTS, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), grid_points_bound, grid_neighbors_bound], &
                                    [ERR_OK, 300_int32, 5_int32], 3_int32, name//"bounds of the larger grid")
        call run_fixed_k_search_with_bounds(grid_points_bound, grid_neighbors_bound, ierr, n_admissible, &
                                            grid_points_factor=GRID_300_POINTS_FACTOR, grid_min_points=GRID_300_MIN_POINTS)
        call assert_err(ierr, ERR_OK, name//"the larger grid's own bounds are accepted")
    end subroutine test_param_search_rejects_undersized_max_n_points_candidate

    !> A `max_n_neighbors_candidate` one below the bound (5 for the default grid's largest
    !| `n_neighbors` of 6, `max_n_points_candidate` correct) is rejected by the implementation's
    !| joint capacity check (ERR_INVALID_INPUT at the neighbors capacity, argument 9, through the wrapper,
    !| `n_admissible_evaluated = 0`), instead of the 6th neighbor being written past the arrays it
    !| sizes.
    subroutine test_param_search_rejects_undersized_max_n_neighbors_candidate()
        character(len=*), parameter :: name = "test_param_search_rejects_undersized_max_n_neighbors_candidate: "
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, ierr, n_admissible

        call calc_js_comp_test_candidate_bounds(300_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), max_n_points_candidate, max_n_neighbors_candidate], &
                                    [ERR_OK, 200_int32, 6_int32], 3_int32, name//"bounds of the 300-gene default grid")

        call run_fixed_k_search_with_bounds(max_n_points_candidate, max_n_neighbors_candidate - 1_int32, ierr, n_admissible)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"rejected by the implementation, at the neighbors capacity", 9_int32)
        call assert_equal_int(n_admissible, 0_int32, name//"rejected: n_admissible_evaluated is 0")
    end subroutine test_param_search_rejects_undersized_max_n_neighbors_candidate

    !> The two lower bounds run_js_comp_test_parameter_search checks stay in sync with
    !| calc_js_comp_test_candidate_bounds, for every gene count 1..3000 and then every 997th up to
    !| 200,406, for the default grid options and for GRID_2000_POINTS_FACTOR/GRID_2000_MIN_POINTS.
    !| For each count and option set: the producer's bounds cover the real grid in both
    !| `neighborhood_size_mode`s (`max_n_points_candidate` equals its first `n_points` exactly,
    !| `max_n_neighbors_candidate` is at least its largest `n_neighbors`), and one below either
    !| bound is rejected by the search's capacity check (ERR_INVALID_INPUT at argument 8 for the points
    !| capacity and 9 for the neighbors capacity,
    !| `n_admissible_evaluated = 0`), or by the wrapper's DM_MIN(1) at its own position when the
    !| bound is 1. Those rejections return before any work, so the sweep stays cheap; that the exact
    !| bounds pass the check needs a search run, so it is checked at a few gene counts only
    !| (EXACT_GENE_COUNTS).
    subroutine test_param_search_bounds_match_candidate_bounds()
        character(len=*), parameter :: name = "test_param_search_bounds_match_candidate_bounds: "
        integer(int32), parameter :: N_OPTION_SETS = 2
        integer(int32), parameter :: EXACT_GENE_COUNTS(4) = [1_int32, 300_int32, 2000_int32, 5626_int32]
        real(real64), parameter :: points_factors(N_OPTION_SETS) = [4.0_real64, GRID_2000_POINTS_FACTOR]
        integer(int32), parameter :: min_points(N_OPTION_SETS) = [200_int32, GRID_2000_MIN_POINTS]
        integer(int32), parameter :: modes(2) = [MODE_NEIGHBORHOOD_SIZE_LARGE, MODE_NEIGHBORHOOD_SIZE_SMALL]
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS)
        integer(int32) :: n_genes, max_points, max_neighbors, n_candidates, ierr, n_mismatches, i_mode, i_set
        integer(int32) :: n_admissible, i_exact
        character(len=16) :: genes_text

        n_mismatches = 0_int32
        n_genes = 1_int32
        do while (n_genes <= 200406_int32)
            write (genes_text, '(i0)') n_genes
            do i_set = 1, N_OPTION_SETS
                call calc_js_comp_test_candidate_bounds(n_genes, max_points, max_neighbors, points_factors(i_set), &
                                                        min_points(i_set), ierr=ierr)
                call assert_err(ierr, ERR_OK, name//"bounds ierr, G="//trim(genes_text))
                ! Every neighborhood_size_mode's grid lies within the same bounds.
                do i_mode = 1, size(modes, kind=int32)
                    call generate_js_comp_test_candidates(n_genes, candidates, n_candidates, modes(i_mode), &
                                                               points_factors(i_set), min_points(i_set))
                    if (maxval(candidates(1, 1:n_candidates)) /= max_points .or. &
                        maxval(candidates(2, 1:n_candidates)) > max_neighbors) n_mismatches = n_mismatches + 1_int32
                end do

                call validate_fixed_k_bounds(n_genes, max_points - 1_int32, max_neighbors, points_factors(i_set), &
                                             min_points(i_set), ierr, n_admissible)
                call assert_err(ierr, ERR_INVALID_INPUT, name//"points bound - 1 fails, G="//trim(genes_text), 8_int32)
                call assert_equal_int(n_admissible, 0_int32, name//"points bound - 1: nothing evaluated, G="//trim(genes_text))
                call validate_fixed_k_bounds(n_genes, max_points, max_neighbors - 1_int32, points_factors(i_set), &
                                             min_points(i_set), ierr, n_admissible)
                if (max_neighbors > 1_int32) then
                    call assert_err(ierr, ERR_INVALID_INPUT, name//"neighbors bound - 1 fails, G="//trim(genes_text), 9_int32)
                    call assert_equal_int(n_admissible, 0_int32, &
                                          name//"neighbors bound - 1: nothing evaluated, G="//trim(genes_text))
                else
                    call assert_err(ierr, ERR_INVALID_INPUT, name//"neighbors bound 0 fails DM_MIN, G="//trim(genes_text), &
                                    9_int32)
                end if
            end do

            if (n_genes < 3000_int32) then
                n_genes = n_genes + 1_int32
            else
                n_genes = n_genes + 997_int32
            end if
        end do
        call assert_equal_int(n_mismatches, 0_int32, name//"producer bounds cover the generated grid")

        do i_exact = 1, size(EXACT_GENE_COUNTS, kind=int32)
            n_genes = EXACT_GENE_COUNTS(i_exact)
            write (genes_text, '(i0)') n_genes
            do i_set = 1, N_OPTION_SETS
                call calc_js_comp_test_candidate_bounds(n_genes, max_points, max_neighbors, points_factors(i_set), &
                                                        min_points(i_set), ierr=ierr)
                call validate_fixed_k_bounds(n_genes, max_points, max_neighbors, points_factors(i_set), &
                                             min_points(i_set), ierr, n_admissible)
                call assert_err(ierr, ERR_OK, name//"exact bounds pass, G="//trim(genes_text))
            end do
        end do
    end subroutine test_param_search_bounds_match_candidate_bounds

    !> The fixed-k search on 300 genes, 2 studies, 3 replicates (run_fixed_k_search's grid
    !| (300, 4), (240, 5), see GRID_300_POINTS_FACTOR), `min_residuals_per_bin = 0` so the second gate cannot reject
    !| anything, overlap 0 and the effect-size plateau with unreachable thresholds
    !| (run_fixed_k_search). Study 1 has means 1..300 and residuals `[-0.5, 0, 0.5]`.
    !| - Control, study 2 a copy of study 1: both candidates are admissible.
    !| - Study 2 all NaN, or study 2 with valid means but NaN residuals: study 2 includes no
    !|   residual anywhere, so no candidate is admissible. The search takes its no-admissible
    !|   fallback: the first candidate (300, 4), `m_min = 3` bins and a zero range at every point,
    !|   the confidence interval `-1`, `plateau_established` false, ierr OK.
    subroutine test_param_search_empty_study_not_admissible()
        character(len=*), parameter :: name = "test_param_search_empty_study_not_admissible: "
        real(real64) :: gene_means(300, 2), residuals(3, 300, 2)
        type(fixed_k_search_outputs) :: out
        integer(int32) :: ierr, i_gene, i_case
        character(len=24) :: case_text

        do i_gene = 1, 300
            gene_means(i_gene, 1) = real(i_gene, real64)
            residuals(:, i_gene, 1) = [-0.5_real64, 0.0_real64, 0.5_real64]
        end do

        gene_means(:, 2) = gene_means(:, 1)
        residuals(:, :, 2) = residuals(:, :, 1)
        call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)
        call assert_err(ierr, ERR_OK, name//"control: ierr")
        call assert_equal_int(out%n_admissible, 2_int32, name//"control: both candidates admissible")

        do i_case = 1, 2
            if (i_case == 1) then
                case_text = "all-NaN study"
                gene_means(:, 2) = ieee_value(1.0_real64, ieee_quiet_nan)
            else
                case_text = "NaN residuals only"
                gene_means(:, 2) = gene_means(:, 1)
            end if
            residuals(:, :, 2) = ieee_value(1.0_real64, ieee_quiet_nan)
            call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)
            call assert_err(ierr, ERR_OK, name//trim(case_text)//": ierr")
            call assert_equal_int(out%n_admissible, 0_int32, name//trim(case_text)//": no candidate admissible")
            call assert_false(out%plateau, name//trim(case_text)//": plateau_established")
            call assert_equal_array_int([out%n_points, out%n_neighbors], [300_int32, 4_int32], 2_int32, &
                                        name//trim(case_text)//": first candidate returned")
            call assert_true(all(out%n_bins(1:300) == 3_int32), name//trim(case_text)//": m_min bins at every point")
            call assert_true(all(out%range_low(1:300) == 0.0_real64) .and. all(out%range_high(1:300) == 0.0_real64), &
                             name//trim(case_text)//": zero range at every point")
            call assert_true(all(out%ci == -1.0_real64), name//trim(case_text)//": confidence interval -1")
        end do
    end subroutine test_param_search_empty_study_not_admissible

    !> Neighborhood ranges are inclusive runs of positions, so the overlap counts shared positions:
    !| `[5,6]` and `[6,7]` share position 6, one of the first range's 2 positions (0.5), and
    !| `[1,100]` and `[91,190]` share positions 91..100, 10 of 100 (exactly 0.1, the default
    !| threshold). Both must pass at those exact thresholds. Measuring the ranges as continuous
    !| intervals instead (length `max - min`) would give 0 and 9/99 and wrongly reject both. Just
    !| above the exact value (0.11 > 0.1) the gate must still fail. The remaining cases: the
    !| disjoint `[1,5]`/`[7,10]` and the adjacent `[1,5]`/`[6,10]` share no position (overlap 0,
    !| so they fail at 0.1 and the disjoint pair passes at 0); a single-position first run
    !| `[5,5]` is fully covered by `[5,6]` (overlap 1, passes at 1.0) and not at all by `[6,7]`
    !| (overlap 0, fails at 0.1).
    subroutine test_neighborhood_overlaps_counts_inclusive_positions()
        character(len=*), parameter :: name = "test_neighborhood_overlaps_counts_inclusive_positions: "
        integer(int32), parameter :: n_points = 2
        integer(int32) :: neighborhood_range(2, n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        neighborhood_range(:, 1) = [5, 6]
        neighborhood_range(:, 2) = [6, 7]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.5_real64, all_pass)
        call assert_true(all_pass, name//"[5,6]/[6,7] share 1 of 2 positions, must pass at 0.5")

        neighborhood_range(:, 1) = [1, 100]
        neighborhood_range(:, 2) = [91, 190]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.1_real64, all_pass)
        call assert_true(all_pass, name//"[1,100]/[91,190] share 10 of 100 positions, must pass at 0.1")

        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.11_real64, all_pass)
        call assert_false(all_pass, name//"[1,100]/[91,190] share only 10 of 100 positions, must fail at 0.11")

        neighborhood_range(:, 1) = [1, 5]
        neighborhood_range(:, 2) = [7, 10]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.1_real64, all_pass)
        call assert_false(all_pass, name//"[1,5]/[7,10] are disjoint, must fail at 0.1")
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.0_real64, all_pass)
        call assert_true(all_pass, name//"[1,5]/[7,10] overlap 0, must pass at 0")

        neighborhood_range(:, 1) = [1, 5]
        neighborhood_range(:, 2) = [6, 10]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.1_real64, all_pass)
        call assert_false(all_pass, name//"[1,5]/[6,10] are adjacent but share no position, must fail at 0.1")

        neighborhood_range(:, 1) = [5, 5]
        neighborhood_range(:, 2) = [5, 6]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 1.0_real64, all_pass)
        call assert_true(all_pass, name//"[5,5] lies inside [5,6], must pass at 1.0")

        neighborhood_range(:, 1) = [5, 5]
        neighborhood_range(:, 2) = [6, 7]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.1_real64, all_pass)
        call assert_false(all_pass, name//"[5,5] shares no position with [6,7], must fail at 0.1")
    end subroutine test_neighborhood_overlaps_counts_inclusive_positions

    !> A grid with a single candidate that fails the second gate (`min_residuals_per_bin` far above
    !| the 6 pooled residuals per point) is not a plateau: nothing admissible backs it, so the
    !| search takes its no-admissible fallback. It returns that candidate (300, 1) with `m_min = 3`
    !| bins and a zero range at every point, the confidence interval `-1`, and
    !| `plateau_established` false, ierr OK.
    subroutine test_param_search_lone_inadmissible_candidate_not_established()
        character(len=*), parameter :: name = "test_param_search_lone_inadmissible_candidate_not_established: "
        real(real64) :: gene_means(100, 2), residuals(3, 100, 2)
        type(fixed_k_search_outputs) :: out
        integer(int32) :: ierr

        call build_lone_candidate_fixture(name, gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=1000000_int32, &
                                grid_min_points=GRID_FLOOR_300)

        call assert_err(ierr, ERR_OK, name//"ierr")
        call assert_equal_int(out%n_admissible, 0_int32, name//"the lone candidate is not admissible")
        call assert_false(out%plateau, name//"plateau_established")
        call assert_equal_array_int([out%n_points, out%n_neighbors], [300_int32, 1_int32], 2_int32, &
                                    name//"the lone candidate is returned")
        call assert_true(all(out%n_bins(1:300) == 3_int32), name//"m_min bins at every point")
        call assert_true(all(out%range_low(1:300) == 0.0_real64) .and. all(out%range_high(1:300) == 0.0_real64), &
                         name//"zero range at every point")
        call assert_true(all(out%ci == -1.0_real64), name//"confidence interval -1")
    end subroutine test_param_search_lone_inadmissible_candidate_not_established

    !> Control for the test above: the same single-candidate grid with both gates relaxed
    !| (`min_residuals_per_bin = 0`, overlap 0 in run_fixed_k_search), so the lone candidate is
    !| admissible. The search runs with the effect-size plateau and unreachable thresholds, so no
    !| plateau is detected; a lone admissible candidate still counts as established, because there
    !| is nothing to compare it with. It is returned with its traced bin counts and a real
    !| confidence interval.
    subroutine test_param_search_lone_admissible_candidate_established()
        character(len=*), parameter :: name = "test_param_search_lone_admissible_candidate_established: "
        real(real64) :: gene_means(100, 2), residuals(3, 100, 2)
        type(fixed_k_search_outputs) :: out
        integer(int32) :: ierr

        call build_lone_candidate_fixture(name, gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                grid_min_points=GRID_FLOOR_300)

        call assert_err(ierr, ERR_OK, name//"ierr")
        call assert_equal_int(out%n_admissible, 1_int32, name//"the lone candidate is admissible")
        call assert_true(out%plateau, name//"plateau_established")
        call assert_equal_array_int([out%n_points, out%n_neighbors], [300_int32, 1_int32], 2_int32, &
                                    name//"the lone candidate is returned")
        call assert_equal_array_int(out%n_bins(1:300), out%trace_n_bins(1:300, 1), 300_int32, name//"bins from the trace")
        call assert_true(all(out%ci >= 0.0_real64), name//"a real confidence interval, not -1")
    end subroutine test_param_search_lone_admissible_candidate_established

    !> The per-study overlaps are fractions of the candidate's own interval width, not just 0 or 1:
    !| against the best interval `[0, 1]`, `[0.4, 0.6]` lies inside (1.0), `[-0.5, 0.5]` shares half
    !| of its width (0.5), `[-2, -1]` shares nothing (0.0), and `[0, 2]` is twice as wide as the best
    !| interval so only half of the candidate is covered (0.5, the candidate's width is the
    !| denominator). `ci_overlap` is pre-filled with a sentinel to show every entry is written.
    subroutine test_check_plateau_condition_ci_overlap_fractional_values()
        integer(int32), parameter :: n_studies = 4
        real(real64) :: confidence_interval(2, n_studies), best_ci(2, n_studies), ci_overlap(n_studies)
        integer(int32) :: best_candidate_index, best_exceeded_count, ierr
        logical(c_bool) :: plateau_found

        confidence_interval(:, 1) = [0.4_real64, 0.6_real64]
        confidence_interval(:, 2) = [-0.5_real64, 0.5_real64]
        confidence_interval(:, 3) = [-2.0_real64, -1.0_real64]
        confidence_interval(:, 4) = [0.0_real64, 2.0_real64]
        best_ci = spread([0.0_real64, 1.0_real64], 2, n_studies)
        best_candidate_index = 0_int32
        best_exceeded_count = 0_int32
        ci_overlap = -7.0_real64

        call check_plateau_condition(confidence_interval, best_ci, n_studies, best_candidate_index, &
                                     best_exceeded_count, 1_int32, METHOD_JOIN_MIN, 0.9_real64, ci_overlap, plateau_found)

        call assert_equal_array_real(ci_overlap, [1.0_real64, 0.5_real64, 0.0_real64, 0.5_real64], n_studies, TOL, &
                                     "test_check_plateau_condition_ci_overlap_fractional_values: ci_overlap")
    end subroutine test_check_plateau_condition_ci_overlap_fractional_values

    !> A reversed first span (`max < min`) holds no position, so it shares none with the next span
    !| and its overlap is 0. `[5,4]` then `[4,9]` must therefore pass at threshold 0 and `[5,2]`
    !| then `[2,9]` must fail at 0.1. Before the fix, `[5,4]` divided 0 shared positions by
    !| `4 - 5 + 1 = 0` positions, the 0/0 gave NaN, and NaN failed even the threshold 0.
    subroutine test_neighborhood_overlaps_reversed_first_span_counts_as_empty()
        character(len=*), parameter :: name = "test_neighborhood_overlaps_reversed_first_span_counts_as_empty: "
        integer(int32), parameter :: n_points = 2
        integer(int32) :: neighborhood_range(2, n_points)
        logical(c_bool) :: all_pass
        integer(int32) :: ierr

        neighborhood_range(:, 1) = [5, 4]
        neighborhood_range(:, 2) = [4, 9]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.0_real64, all_pass)
        call assert_true(all_pass, name//"reversed [5,4] has overlap 0, must pass at 0")

        neighborhood_range(:, 1) = [5, 2]
        neighborhood_range(:, 2) = [2, 9]
        call check_neighborhood_overlaps(neighborhood_range, n_points, 0.1_real64, all_pass)
        call assert_false(all_pass, name//"reversed [5,2] has overlap 0, must fail at 0.1")
    end subroutine test_neighborhood_overlaps_reversed_first_span_counts_as_empty

    !> Padding of the fixed-k search: test_param_search_finds_plateau_mid_grid's fixture (default grid
    !| `[(400,100), (320,125), (256,156), (205,195), (200,200)]`), but with 7 spare rows
    !| (`max_n_points_candidate = 407`) and `MODE_PLATEAU_EFFECT_SIZE` needing 16 consecutive
    !| transitions, so no plateau is found: all five candidates are evaluated (columns of 400, 320,
    !| 256, 205 and 200 points) and the smallest-uncertainty fallback returns one of them. Every output is pre-filled with -7 (`.true.`);
    !| every unused slot must come back as 0 (`.false.`).
    subroutine test_param_search_pads_unused_per_point_slots_with_zero()
        character(len=*), parameter :: name = "test_param_search_pads_unused_per_point_slots_with_zero: "
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 10000, max_n_reps_all_studies = 3
        real(real64), allocatable :: gene_means(:, :), residuals(:, :, :)
        integer(int32) :: n_points, n_neighbors, ierr, n_admissible_evaluated
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate
        integer(int32), allocatable :: n_bins_per_point(:), trace_selected_n_bins(:, :), trace_n_pooled_residuals(:, :)
        real(real64), allocatable :: shared_residual_range_low(:), shared_residual_range_high(:)
        real(real64), allocatable :: trace_shared_residual_range_low(:, :), trace_shared_residual_range_high(:, :)
        integer(int32), allocatable :: trace_min_bin_occupancy(:, :), trace_max_bin_occupancy(:, :)
        integer(int32), allocatable :: trace_sturges_bins(:, :), trace_fd_bins(:, :)
        real(real64), allocatable :: trace_mean_bin_occupancy(:, :)
        logical(c_bool), allocatable :: trace_occupancy_failed(:, :)
        real(real64) :: best_candidate_pair_confidence_interval(2, n_studies)
        logical(c_bool) :: plateau_established
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        real(real64), dimension(n_studies, MAX_CANDIDATE_PAIRS) :: trace_global_js_divergence, trace_ci_lower, &
            trace_ci_upper, trace_ci_width, trace_ci_width_relative, trace_ci_overlap, trace_delta
        real(real64) :: trace_delta_median(MAX_CANDIDATE_PAIRS), trace_delta_max(MAX_CANDIDATE_PAIRS)

        allocate (gene_means(max_n_genes_all_studies, n_studies), &
                  residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies))
        gene_means = 5.0_real64
        residuals = 0.0_real64

        call calc_js_comp_test_candidate_bounds(max_n_genes_all_studies, max_n_points_candidate, max_n_neighbors_candidate, &
                                                ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"candidate bounds ierr")
        max_n_points_candidate = max_n_points_candidate + 7_int32
        allocate (n_bins_per_point(max_n_points_candidate), shared_residual_range_low(max_n_points_candidate), &
                  shared_residual_range_high(max_n_points_candidate))
        allocate (trace_selected_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_occupancy_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_n_pooled_residuals(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_min_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_mean_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_max_bin_occupancy(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_sturges_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_fd_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_shared_residual_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  trace_shared_residual_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))
        n_bins_per_point = -7_int32
        shared_residual_range_low = -7.0_real64
        shared_residual_range_high = -7.0_real64
        trace_selected_n_bins = -7_int32
        trace_occupancy_failed = .true.
        trace_n_pooled_residuals = -7_int32
        trace_min_bin_occupancy = -7_int32
        trace_mean_bin_occupancy = -7.0_real64
        trace_max_bin_occupancy = -7_int32
        trace_sturges_bins = -7_int32
        trace_fd_bins = -7_int32
        trace_shared_residual_range_low = -7.0_real64
        trace_shared_residual_range_high = -7.0_real64

        call run_js_comp_test_parameter_search(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, gene_means, &
                                               residuals, 10_int32, METHOD_JOIN_MIN, &
                                               max_n_points_candidate, max_n_neighbors_candidate, n_points, n_neighbors, &
                                               n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                                               best_candidate_pair_confidence_interval, plateau_established, &
                                               n_admissible_evaluated, &
                                               trace_n_points, trace_n_neighbors, trace_global_js_divergence, trace_ci_lower, &
                                               trace_ci_upper, trace_ci_width, trace_ci_width_relative, &
                                               trace_ci_overlap, trace_delta, trace_delta_median, trace_delta_max, &
                                               trace_selected_n_bins, trace_occupancy_failed, trace_n_pooled_residuals, &
                                               trace_min_bin_occupancy, trace_mean_bin_occupancy, trace_max_bin_occupancy, &
                                               trace_sturges_bins, trace_fd_bins, &
                                               trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                               ierr=ierr, min_residuals_per_bin=0_int32, min_neighbor_overlap=0.0_real64, &
                                               plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                               delta_min_consecutive_transitions=16_int32, &
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(plateau_established, name//"no plateau")
        call assert_equal_int(n_admissible_evaluated, 5_int32, name//"all five candidates evaluated")
        call assert_equal_array_int(trace_n_points(1:5), [400_int32, 320_int32, 256_int32, 205_int32, 200_int32], 5_int32, &
                                    name//"trace_n_points")
        call assert_search_padding_zero(n_points, n_admissible_evaluated, trace_n_points, n_bins_per_point, &
                                        shared_residual_range_low, shared_residual_range_high, trace_selected_n_bins, &
                                        trace_occupancy_failed, trace_n_pooled_residuals, trace_min_bin_occupancy, &
                                        trace_mean_bin_occupancy, trace_max_bin_occupancy, trace_sturges_bins, &
                                        trace_fd_bins, trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                        name)
    end subroutine test_param_search_pads_unused_per_point_slots_with_zero

    !> run_js_comp_test_parameter_search without `plateau_mode` returns exactly what it returns with
    !| MODE_PLATEAU_EFFECT_SIZE passed explicitly, every output compared exactly, and stops later
    !| than with MODE_PLATEAU_CI_OVERLAP: at candidate 3 = (256, 156) after three admissible
    !| candidates instead of candidate 2 = (320, 125) after two (see the section comment above).
    subroutine test_param_search_plateau_mode_default_is_effect_size()
        character(len=*), parameter :: name = "test_param_search_plateau_mode_default_is_effect_size: "
        type(fixed_k_search_outputs) :: omitted, effect_size, ci_overlap
        integer(int32) :: ierr_omitted, ierr_effect_size, ierr_ci_overlap

        call run_fixed_k_constant_fixture(omitted, ierr_omitted)
        call run_fixed_k_constant_fixture(effect_size, ierr_effect_size, plateau_mode=MODE_PLATEAU_EFFECT_SIZE)
        call run_fixed_k_constant_fixture(ci_overlap, ierr_ci_overlap, plateau_mode=MODE_PLATEAU_CI_OVERLAP)
        call assert_equal_int(get_err_code(ierr_omitted), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_effect_size), ERR_OK, name//"effect size: ierr")
        call assert_equal_int(get_err_code(ierr_ci_overlap), ERR_OK, name//"CI overlap: ierr")

        call assert_fixed_k_searches_identical(name//"omitted vs effect size: ", effect_size, omitted)

        call assert_true(omitted%plateau, name//"omitted: plateau established")
        call assert_equal_array_int([omitted%n_points, omitted%n_neighbors, omitted%n_admissible], &
                                    [256_int32, 156_int32, 3_int32], 3_int32, name//"omitted: stops at candidate 3")
        call assert_true(ci_overlap%plateau, name//"CI overlap: plateau established")
        call assert_equal_array_int([ci_overlap%n_points, ci_overlap%n_neighbors, ci_overlap%n_admissible], &
                                    [320_int32, 125_int32, 2_int32], 3_int32, name//"CI overlap: stops at candidate 2")
    end subroutine test_param_search_plateau_mode_default_is_effect_size

    !> run_js_comp_test_parameter_search uses the mode: on the constant fixture of
    !| test_param_search_plateau_mode_default_is_effect_size (G = 10000, every candidate admissible
    !| with JSD 0 and interval [0, 0], so the default effect-size plateau stops at candidate 3).
    !| Default mode (default plateau too): the grid is (400, 100), (320, 125), (256, 156), ...,
    !| `trace_n_neighbors` = [100, 125, 156] -- only large neighborhoods -- and the stop at
    !| (256, 156). Explicit MODE_NEIGHBORHOOD_SIZE_LARGE gives identical outputs. Small mode,
    !| `floor(10000/(0.5*h))` for h = 400, 320, 256: `trace_n_neighbors` = [50, floor(62.5) = 62,
    !| floor(78.125) = 78] and the stop at (256, 78).
    subroutine test_param_search_neighborhood_size_mode()
        character(len=*), parameter :: name = "test_param_search_neighborhood_size_mode: "
        type(fixed_k_search_outputs) :: omitted, large, small
        integer(int32) :: ierr_omitted, ierr_large, ierr_small

        call run_fixed_k_constant_fixture(omitted, ierr_omitted)
        call run_fixed_k_constant_fixture(large, ierr_large, neighborhood_size_mode=MODE_NEIGHBORHOOD_SIZE_LARGE)
        call run_fixed_k_constant_fixture(small, ierr_small, neighborhood_size_mode=MODE_NEIGHBORHOOD_SIZE_SMALL)
        call assert_err(ierr_omitted, ERR_OK, name//"omitted: ierr")
        call assert_err(ierr_large, ERR_OK, name//"large: ierr")
        call assert_err(ierr_small, ERR_OK, name//"small: ierr")

        call assert_equal_int(omitted%n_admissible, 3_int32, name//"default: three admissible candidates")
        call assert_equal_array_int(omitted%trace_n_neighbors(1:3), [100_int32, 125_int32, 156_int32], 3_int32, &
                                    name//"default: only large neighborhoods traced")
        call assert_equal_array_int(omitted%trace_n_points(1:3), [400_int32, 320_int32, 256_int32], 3_int32, &
                                    name//"default: trace_n_points")
        call assert_true(omitted%plateau, name//"default: effect-size plateau")
        call assert_equal_array_int([omitted%n_points, omitted%n_neighbors], [256_int32, 156_int32], 2_int32, &
                                    name//"default: stops at candidate 3")
        call assert_fixed_k_searches_identical(name//"omitted vs large: ", large, omitted)

        call assert_equal_int(small%n_admissible, 3_int32, name//"small: three admissible candidates")
        call assert_equal_array_int(small%trace_n_neighbors(1:3), [50_int32, 62_int32, 78_int32], 3_int32, &
                                    name//"small: only small neighborhoods traced")
        call assert_equal_array_int([small%n_points, small%n_neighbors], [256_int32, 78_int32], 2_int32, &
                                    name//"small: stops at candidate 3")
    end subroutine test_param_search_neighborhood_size_mode

    ! ---------------------------------------------------------------------------------------------
    ! `delta_abs_tolerance`: a study whose absolute JSD change |J_t - J_{t-1}| is at most the
    ! tolerance gets delta 0; above it delta = change / max(J_{t-1}, delta_epsilon) as before.
    ! Default thresholds 0.05 (median) and 0.10 (max), delta_epsilon 1e-10.
    ! ---------------------------------------------------------------------------------------------

    !> A tiny JSD: 0.0010 -> 0.0012 in both studies, change 0.0002 (in binary 1.9999999999999987e-4,
    !| not above 0.0002). Tolerance 0.0002: delta [0, 0], median and max 0 below the thresholds,
    !| the transition qualifies (`n_consecutive_ok` 0 -> 1). Tolerance 0 (explicit, and omitted =
    !| the default): delta = 0.0002/0.0010 = 0.2 in both, median and max 0.2 above 0.05/0.10, the
    !| transition does not qualify (`n_consecutive_ok` 1 -> 0).
    subroutine test_effect_size_abs_tolerance_tiny_jsd()
        character(len=*), parameter :: name = "test_effect_size_abs_tolerance_tiny_jsd: "
        real(real64), parameter :: prev(2) = [0.0010_real64, 0.0010_real64], current(2) = [0.0012_real64, 0.0012_real64]
        real(real64) :: delta(2), delta_median, delta_max, delta_omitted(2), median_omitted, max_omitted
        integer(int32) :: n_consecutive_ok, n_ok_omitted, tmp_perm(2)
        logical(c_bool) :: plateau_found, plateau_omitted

        n_consecutive_ok = 0_int32
        call check_effect_size_plateau_condition(current, prev, 2_int32, .true._c_bool, 0.05_real64, 0.10_real64, &
                                                 1.0e-10_real64, 2_int32, n_consecutive_ok, delta, delta_median, delta_max, &
                                                 plateau_found, tmp_perm, delta_abs_tolerance=0.0002_real64)
        call assert_equal_array_real(delta, [0.0_real64, 0.0_real64], 2_int32, 0.0_real64, name//"tolerance 0.0002: delta 0")
        call assert_equal_array_real([delta_median, delta_max], [0.0_real64, 0.0_real64], 2_int32, 0.0_real64, &
                                     name//"tolerance 0.0002: median and max 0")
        call assert_equal_int(n_consecutive_ok, 1_int32, name//"tolerance 0.0002: the transition qualifies")
        call assert_false(plateau_found, name//"tolerance 0.0002: one transition is not yet a plateau")

        call check_effect_size_plateau_condition(current, prev, 2_int32, .true._c_bool, 0.05_real64, 0.10_real64, &
                                                 1.0e-10_real64, 2_int32, n_consecutive_ok, delta, delta_median, delta_max, &
                                                 plateau_found, tmp_perm, delta_abs_tolerance=0.0_real64)
        call assert_equal_array_real(delta, [0.2_real64, 0.2_real64], 2_int32, TOL, name//"tolerance 0: delta 0.2")
        call assert_equal_array_real([delta_median, delta_max], [0.2_real64, 0.2_real64], 2_int32, TOL, &
                                     name//"tolerance 0: median and max 0.2")
        call assert_equal_int(n_consecutive_ok, 0_int32, name//"tolerance 0: the transition does not qualify")

        n_ok_omitted = 1_int32
        call check_effect_size_plateau_condition(current, prev, 2_int32, .true._c_bool, 0.05_real64, 0.10_real64, &
                                                 1.0e-10_real64, 2_int32, n_ok_omitted, delta_omitted, median_omitted, &
                                                 max_omitted, plateau_omitted, tmp_perm)
        call assert_equal_array_real(delta_omitted, delta, 2_int32, 0.0_real64, name//"omitted = tolerance 0: delta")
        call assert_equal_array_real([median_omitted, max_omitted], [delta_median, delta_max], 2_int32, 0.0_real64, &
                                     name//"omitted = tolerance 0: median and max")
        call assert_equal_int(n_ok_omitted, 0_int32, name//"omitted = tolerance 0: no qualifying transition")
    end subroutine test_effect_size_abs_tolerance_tiny_jsd

    !> The boundary counts as no change, a large JSD above the tolerance is unaffected, per study.
    !| Exactly representable values: study 1 0.5 -> 0.625 (change 0.125 == tolerance 0.125: delta
    !| 0, not 0.125/0.5 = 0.25), study 2 0.5 -> 0.75 (change 0.25 > 0.125: delta 0.25/0.5 = 0.5, as
    !| without tolerance). Median of [0, 0.5] = 0.25, max 0.5: does not qualify.
    subroutine test_effect_size_abs_tolerance_boundary_and_large_jsd()
        character(len=*), parameter :: name = "test_effect_size_abs_tolerance_boundary_and_large_jsd: "
        real(real64) :: delta(2), delta_median, delta_max
        integer(int32) :: n_consecutive_ok, tmp_perm(2)
        logical(c_bool) :: plateau_found

        n_consecutive_ok = 1_int32
        call check_effect_size_plateau_condition([0.625_real64, 0.75_real64], [0.5_real64, 0.5_real64], 2_int32, &
                                                 .true._c_bool, 0.05_real64, 0.10_real64, 1.0e-10_real64, 2_int32, &
                                                 n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm, delta_abs_tolerance=0.125_real64)
        call assert_equal_array_real(delta, [0.0_real64, 0.5_real64], 2_int32, 0.0_real64, &
                                     name//"change == tolerance gives 0; a change above it keeps its relative value")
        call assert_equal_real(delta_median, 0.25_real64, 0.0_real64, name//"median of [0, 0.5]")
        call assert_equal_real(delta_max, 0.5_real64, 0.0_real64, name//"max")
        call assert_equal_int(n_consecutive_ok, 0_int32, name//"does not qualify")
        call assert_false(plateau_found, name//"no plateau")

        ! The same transition without tolerance: study 1 is 0.25 again.
        call check_effect_size_plateau_condition([0.625_real64, 0.75_real64], [0.5_real64, 0.5_real64], 2_int32, &
                                                 .true._c_bool, 0.05_real64, 0.10_real64, 1.0e-10_real64, 2_int32, &
                                                 n_consecutive_ok, delta, delta_median, delta_max, plateau_found, tmp_perm)
        call assert_equal_array_real(delta, [0.25_real64, 0.5_real64], 2_int32, 0.0_real64, name//"without tolerance")
    end subroutine test_effect_size_abs_tolerance_boundary_and_large_jsd

    !> The fixed-k search passes `delta_abs_tolerance` through (Stone fixture via run_fixed_k_search:
    !| grid (300, 4), (240, 5), both admissible, effect-size thresholds 1e-300 so that only a zero
    !| delta qualifies, one qualifying transition enough). Omitted equals the documented default
    !| 0.0001 passed explicitly, in every output. Tolerance 0 (explicit) also equals omitted here,
    !| because every JSD change of this fixture is above 0.0001 (this fixture does not separate the
    !| default from 0; test_effect_size_abs_tolerance_default_is_one_ten_thousandth does): the two
    !| candidates' JSDs differ, so delta > 0, no plateau, two admissible candidates. Tolerance 1
    !| (above any JSD change, the JSD lies in [0, 1]): delta 0 at the first transition, so the
    !| search stops at the earliest possible candidate, candidate 2 = (240, 5).
    subroutine test_param_search_delta_abs_tolerance()
        character(len=*), parameter :: name = "test_param_search_delta_abs_tolerance: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        real(real64), parameter :: DEFAULT_DELTA_ABS_TOLERANCE = 1.0e-4_real64
            !! The documented default of `delta_abs_tolerance`
        type(fixed_k_search_outputs) :: omitted, zero, huge_tolerance, explicit_default
        integer(int32) :: ierr_omitted, ierr_zero, ierr_huge, ierr_default

        call build_adaptive_stone_fixture(gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, omitted, ierr_omitted, min_residuals_per_bin=3_int32, &
                                delta_min_consecutive_transitions=1_int32)
        call run_fixed_k_search(gene_means, residuals, zero, ierr_zero, min_residuals_per_bin=3_int32, &
                                delta_min_consecutive_transitions=1_int32, delta_abs_tolerance=0.0_real64)
        call run_fixed_k_search(gene_means, residuals, huge_tolerance, ierr_huge, min_residuals_per_bin=3_int32, &
                                delta_min_consecutive_transitions=1_int32, delta_abs_tolerance=1.0_real64)
        call run_fixed_k_search(gene_means, residuals, explicit_default, ierr_default, min_residuals_per_bin=3_int32, &
                                delta_min_consecutive_transitions=1_int32, delta_abs_tolerance=DEFAULT_DELTA_ABS_TOLERANCE)
        call assert_err(ierr_default, ERR_OK, name//"explicit default: ierr")
        call assert_fixed_k_searches_identical(name//"omitted vs explicit 0.0001: ", explicit_default, omitted)
        call assert_err(ierr_omitted, ERR_OK, name//"omitted: ierr")
        call assert_err(ierr_zero, ERR_OK, name//"tolerance 0: ierr")
        call assert_err(ierr_huge, ERR_OK, name//"tolerance 1: ierr")

        call assert_fixed_k_searches_identical(name//"omitted vs tolerance 0: ", omitted, zero)
        call assert_equal_int(zero%n_admissible, 2_int32, name//"tolerance 0: both candidates traced")
        call assert_true(all(zero%trace_delta(:, 2) > 0.0_real64), name//"tolerance 0: the JSDs change")
        call assert_false(zero%plateau, name//"tolerance 0: no plateau")

        call assert_equal_int(huge_tolerance%n_admissible, 2_int32, name//"tolerance 1: two candidates traced")
        call assert_equal_array_real(huge_tolerance%trace_delta(:, 2), [0.0_real64, 0.0_real64, 0.0_real64], 3_int32, &
                                     0.0_real64, name//"tolerance 1: every change counts as none")
        call assert_true(huge_tolerance%plateau, name//"tolerance 1: plateau")
        call assert_equal_array_int([huge_tolerance%n_points, huge_tolerance%n_neighbors], [240_int32, 5_int32], 2_int32, &
                                    name//"tolerance 1: stops at candidate 2")
        call assert_equal_array_real(huge_tolerance%trace_jsd(:, 1:2), zero%trace_jsd(:, 1:2), 6_int32, 0.0_real64, &
                                     name//"the tolerance changes no observed JSD")
    end subroutine test_param_search_delta_abs_tolerance

    !> The fixed-k search's `divergence_mode` defaults to the pairwise divergence: on a two-study
    !| fixture (300 genes, means `g + (s - 1)/2`, LCG residuals; run_fixed_k_search's grid (300, 4),
    !| (240, 5)) omitted equals `MODE_DIVERGENCE_PAIRWISE_K2` passed explicitly in every output,
    !| both studies share each traced JSD, and `MODE_DIVERGENCE_SYMMETRIC` traces other JSDs (so the
    !| comparison can fail).
    subroutine test_param_search_divergence_mode_default_is_pairwise()
        character(len=*), parameter :: name = "test_param_search_divergence_mode_default_is_pairwise: "
        real(real64) :: gene_means(300, 2), residuals(3, 300, 2)
        type(fixed_k_search_outputs) :: omitted, pairwise, symmetric
        integer(int32) :: ierr_omitted, ierr_pairwise, ierr_symmetric

        call build_adaptive_search_fixture(300_int32, 2_int32, 3_int32, .true._c_bool, 300_int32, gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, omitted, ierr_omitted, min_residuals_per_bin=0_int32)
        call run_fixed_k_search(gene_means, residuals, pairwise, ierr_pairwise, min_residuals_per_bin=0_int32, &
                                divergence_mode=MODE_DIVERGENCE_PAIRWISE_K2)
        call run_fixed_k_search(gene_means, residuals, symmetric, ierr_symmetric, min_residuals_per_bin=0_int32, &
                                divergence_mode=MODE_DIVERGENCE_SYMMETRIC)
        call assert_err(ierr_omitted, ERR_OK, name//"omitted: ierr")
        call assert_err(ierr_pairwise, ERR_OK, name//"pairwise: ierr")
        call assert_err(ierr_symmetric, ERR_OK, name//"symmetric: ierr")
        call assert_fixed_k_searches_identical(name//"omitted vs explicit pairwise: ", pairwise, omitted)
        call assert_true(pairwise%n_admissible >= 1_int32, name//"some candidate traced")
        call assert_bits_equal([pairwise%trace_jsd(1, 1:pairwise%n_admissible)], &
                               [pairwise%trace_jsd(2, 1:pairwise%n_admissible)], &
                               pairwise%n_admissible, name//"pairwise: both studies share the traced JSD")
        call assert_true(abs(symmetric%trace_jsd(1, 1) - pairwise%trace_jsd(1, 1)) > 0.0_real64, &
                         name//"symmetric traces another JSD")
    end subroutine test_param_search_divergence_mode_default_is_pairwise

    !> check_effect_size_plateau_condition's `delta_abs_tolerance` defaults to 0.0001, pinned from
    !| both sides. Previous JSDs `[0.5, 0.5, 0.5]`, current `[0.500099, 0.500101, 0.6]`: study 1
    !| changes by 0.000099, study 2 by 0.000101, study 3 by 0.1. A change at most the tolerance
    !| counts as none (delta 0), a larger one keeps its relative change `change/0.5`. So with the
    !| default, study 1 gets 0 and study 2 keeps `0.000101/0.5 = 0.000202`; this outcome holds
    !| exactly for a tolerance in `[0.000099, 0.000101)`, so any default outside that bracket fails:
    !| - 0.00005 (below the bracket) keeps study 1 too: deltas `[0.000198, 0.000202, 0.2]`;
    !| - 0.0002 (above it) zeroes study 2 too: deltas `[0, 0, 0.2]`.
    !| Omitted equals 0.0001 passed explicitly exactly (delta, median, maximum), and differs from
    !| both 0.00005 and 0.0002.
    subroutine test_effect_size_abs_tolerance_default_is_one_ten_thousandth()
        character(len=*), parameter :: name = "test_effect_size_abs_tolerance_default_is_one_ten_thousandth: "
        integer(int32), parameter :: n_studies = 3_int32
        real(real64), parameter :: DEFAULT_DELTA_ABS_TOLERANCE = 1.0e-4_real64
            !! The documented default of `delta_abs_tolerance`
        real(real64), parameter :: TOLERANCE_BELOW = 5.0e-5_real64, TOLERANCE_ABOVE = 2.0e-4_real64
            !! Tolerances on either side of the bracket `[0.000099, 0.000101)`
        real(real64), parameter :: previous(n_studies) = [0.5_real64, 0.5_real64, 0.5_real64]
        real(real64), parameter :: current(n_studies) = [0.500099_real64, 0.500101_real64, 0.6_real64]
        real(real64) :: delta_omitted(n_studies), delta_default(n_studies), delta_below(n_studies)
        real(real64) :: delta_above(n_studies), med(4), mx(4)

        call effect_size_deltas(delta_omitted, med(1), mx(1))
        call effect_size_deltas(delta_default, med(2), mx(2), DEFAULT_DELTA_ABS_TOLERANCE)
        call effect_size_deltas(delta_below, med(3), mx(3), TOLERANCE_BELOW)
        call effect_size_deltas(delta_above, med(4), mx(4), TOLERANCE_ABOVE)

        call assert_equal_array_real(delta_omitted, delta_default, n_studies, 0.0_real64, &
                                     name//"omitted equals 0.0001: delta")
        call assert_equal_array_real(med(1:1), med(2:2), 1_int32, 0.0_real64, name//"omitted equals 0.0001: median")
        call assert_equal_array_real(mx(1:1), mx(2:2), 1_int32, 0.0_real64, name//"omitted equals 0.0001: maximum")
        call assert_equal_array_real(delta_omitted, [0.0_real64, 2.02e-4_real64, 0.2_real64], n_studies, 1.0e-12_real64, &
                                     name//"default: 0.000099 counts as none, 0.000101 is kept")
        call assert_equal_real(delta_omitted(1), 0.0_real64, 0.0_real64, name//"default: study 1 exactly 0")
        call assert_equal_array_real(delta_below, [1.98e-4_real64, 2.02e-4_real64, 0.2_real64], n_studies, &
                                     1.0e-12_real64, name//"tolerance 0.00005: study 1 kept too")
        call assert_equal_array_real(delta_above, [0.0_real64, 0.0_real64, 0.2_real64], n_studies, 1.0e-12_real64, &
                                     name//"tolerance 0.0002: study 2 zeroed too")
        call assert_true(delta_omitted(1) /= delta_below(1), name//"the default differs from 0.00005")
        call assert_true(delta_omitted(2) /= delta_above(2), name//"the default differs from 0.0002")

    contains

        !> The deltas, median and maximum of one check on the transition above, `delta_abs_tolerance`
        !| forwarded as given (absent: the default).
        subroutine effect_size_deltas(delta, delta_median, delta_max, delta_abs_tolerance)
            real(real64), intent(out) :: delta(n_studies)
                !! Per-study relative change
            real(real64), intent(out) :: delta_median
                !! Median of `delta`
            real(real64), intent(out) :: delta_max
                !! Maximum of `delta`
            real(real64), intent(in), optional :: delta_abs_tolerance
                !! Forwarded to the check
            integer(int32) :: n_consecutive_ok, tmp_perm(n_studies)
            logical(c_bool) :: plateau_found

            n_consecutive_ok = 0_int32
            call check_effect_size_plateau_condition(current, previous, n_studies, .true._c_bool, 0.05_real64, &
                                                     0.10_real64, 1.0e-10_real64, 2_int32, n_consecutive_ok, delta, &
                                                     delta_median, delta_max, plateau_found, tmp_perm, delta_abs_tolerance=delta_abs_tolerance)
        end subroutine effect_size_deltas
    end subroutine test_effect_size_abs_tolerance_default_is_one_ten_thousandth

    !> The capped grid of test_fixed_k_grid_caps_n_neighbors_at_gene_count runs through the fixed-k
    !| search without reaching past the genes there are: G = 2 genes, 2 studies, 3 replicates,
    !| `grid_min_points = 2` and the default factor, whose grid is (6, 1), (5, 1), (4, 2), (3, 2),
    !| (2, 2). Every candidate's neighborhoods are built in Pass A, the last one with 2 neighbors (3
    !| before the cap, gene index 3 out of 2). The search returns without error and every traced and
    !| selected `n_neighbors` is at most 2; its candidate bounds are (6, 2). Out-of-bounds reads are
    !| only caught by a build with runtime checks (`--diagnostics`, `-fcheck=all`).
    subroutine test_param_search_two_genes_low_grid_floor()
        character(len=*), parameter :: name = "test_param_search_two_genes_low_grid_floor: "
        real(real64), parameter :: gene_means(2, 2) = reshape([1.0_real64, 3.0_real64, 1.2_real64, 3.1_real64], [2, 2])
        real(real64), parameter :: residuals(3, 2, 2) = reshape([-0.5_real64, 0.1_real64, 0.4_real64, &
                                                                 -0.3_real64, 0.2_real64, 0.1_real64, &
                                                                 -0.6_real64, 0.25_real64, 0.35_real64, &
                                                                 -0.2_real64, -0.1_real64, 0.3_real64], [3, 2, 2])
        type(fixed_k_search_outputs) :: out
        integer(int32) :: ierr

        call run_fixed_k_search(gene_means, residuals, out, ierr, grid_points_factor=4.0_real64, grid_min_points=2_int32)
        call assert_err(ierr, ERR_OK, name//"ierr")
        call assert_equal_int(size(out%n_bins, kind=int32), 6_int32, name//"sized by the bound 6 points")
        call assert_true(out%n_neighbors >= 1_int32 .and. out%n_neighbors <= 2_int32, name//"selected n_neighbors <= G")
        if (out%n_admissible >= 1_int32) &
            call assert_true(maxval(out%trace_n_neighbors(1:out%n_admissible)) <= 2_int32, &
                             name//"every traced n_neighbors <= G")
    end subroutine test_param_search_two_genes_low_grid_floor

end module mod_test_run_js_comp_test_parameter_search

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
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates
    use tox_data_integration_js_comp_test_impl, only: METHOD_JOIN_MIN, METHOD_JOIN_MAX, METHOD_JOIN_MEDIAN, &
                                                      MODE_PLATEAU_EFFECT_SIZE, MODE_PLATEAU_BOTH, &
                                                      MODE_BIN_COUNT_OCCUPANCY, MODE_BIN_COUNT_STONE_EQUAL, &
                                                      MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, MODE_BIN_COUNT_STONE_POOLED, &
                                                      MAX_CANDIDATE_PAIRS
    use tox_errors
    use mod_test_js_comp_test_fixed_k_search_fixtures, only: assert_ci_overlap_trace_vs_previous_column, &
                                                             assert_fixed_k_searches_equal, &
                                                             assert_point_matches_stone, assert_search_padding_zero, &
                                                             assert_selected_ci_matches_trace, &
                                                             build_adaptive_stone_fixture, &
                                                             build_lone_candidate_fixture, fixed_k_search_outputs, &
                                                             run_fixed_k_search, run_fixed_k_search_with_bounds, &
                                                             stone_outputs, stone_reference_point, TOL, &
                                                             validate_fixed_k_bounds
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_run_js_comp_test_parameter_search

contains

    !> Get array of all available tests.
    function get_all_tests_run_js_comp_test_parameter_search() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(41))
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
        all_tests(29) = test_case("test_param_search_bin_count_mode_default_is_occupancy", &
                                  test_param_search_bin_count_mode_default_is_occupancy)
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
    !| search. With `max_n_genes_all_studies=2000` the GAMMA-decay grid produces two candidates that
    !| both share `n_points=300` (`ceil(4*sqrt(2000))=179`, clamped up to `MIN_POINTS=300`, and a
    !| single GAMMA step already drops below `n_points_low=300`) with `n_neighbors=26` and `13`
    !| (`floor(2000/(0.25*300))=26`, `max(1,floor(2000/(0.5*300)))=13`) -- both values derived purely
    !| from the GAMMA-decay constants and `max_n_genes_all_studies`, independent of the synthetic
    !| gene/residual data below. Since no candidate ever plateaus, the search must fall back to the
    !| FIRST (finest resolution) candidate, `(n_points, n_neighbors) = (300, 26)`, and reset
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
                                                ierr)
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
                                               min_residuals_per_bin=1000000_int32, random_seed=1_int32)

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

    !> With `max_n_genes_all_studies=100`, the GAMMA-decay grid collapses to exactly ONE candidate
    !| (`floor(100/(0.25*300))=1` and `max(1,floor(100/(0.5*300)))=max(1,0)=1` are the same value, so
    !| the second `KX_FACTORS` entry does not add a distinct candidate, and a single GAMMA step
    !| already drops `n_points_high` below `n_points_low=300`): `(n_points, n_neighbors) = (300, 1)`. Both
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
                                                ierr)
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
                                               random_seed=1_int32)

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
    !| With `max_n_genes_all_studies=10000`, the GAMMA-decay grid produces exactly FOUR candidates:
    !| `n_points_high = clamp(ceil(4*sqrt(10000)), 300, 1500) = 400`,
    !| `n_points_low = max(300, ceil(0.2*400)) = 300`.
    !| - i=1: `n_points=400`, neighbors `floor(10000/(0.25*400))=100` and
    !|   `max(1,floor(10000/(0.5*400)))=50` -> candidates (400,100), (400,50). `n_points_high *= 0.8
    !|   -> 320`.
    !| - i=2: `320 >= 300`, so `n_points=320`, neighbors `floor(10000/(0.25*320))=125` and
    !|   `max(1,floor(10000/(0.5*320)))=62` -> candidates (320,125), (320,62). `n_points_high *= 0.8
    !|   -> 256`.
    !| - i=3: `256 < 300` -> loop exits.
    !| So the grid is `[(400,100), (400,50), (320,125), (320,62)]`.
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
    !| - `check_plateau_condition_impl`'s `compute_fractional_overlap` scores a candidate whose CI
    !|   sits inside the running best as "no worse"; comparing `[0.0, 0.0]` against a first "best" of
    !|   `[-1.0, -1.0]` (candidate 1) gives overlap 0.0 (no overlap at all -- fails every join
    !|   method), but comparing `[0.0, 0.0]` against a running best that is ITSELF `[0.0, 0.0]`
    !|   (candidate 2, once candidate 1 became the new "best") gives overlap 1.0 for every study,
    !|   which exceeds the default `succeeding_ci_overlap=0.9` for every study at once -- so
    !|   METHOD_JOIN_MIN/MAX/MEDIAN would all detect the plateau there. The search must therefore
    !|   stop at candidate 2 = `(n_points, n_neighbors) = (400, 50)`, never reaching candidates 3/4,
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
                                                ierr)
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
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_finds_plateau_mid_grid: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_finds_plateau_mid_grid: plateau_established is true")

        ! Both candidates the search actually reached (1 and 2) passed both admissibility gates,
        ! so n_admissible_evaluated == 2 -- candidates 3/4 have no trace entry at all, not a
        ! zero-filled one, since the search stopped before reaching them.
        call assert_equal_int(n_admissible_evaluated, 2_int32, &
                              "test_param_search_finds_plateau_mid_grid: two admissible candidates evaluated")
        call assert_equal_int(trace_n_points(1), 400_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_points(1)")
        call assert_equal_int(trace_n_neighbors(1), 100_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_neighbors(1)")
        call assert_equal_int(trace_n_points(2), 400_int32, &
                              "test_param_search_finds_plateau_mid_grid: trace_n_points(2)")
        call assert_equal_int(trace_n_neighbors(2), 50_int32, &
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

        ! The grid's SECOND candidate, (400, 50) -- not the first (finest, 400/100) and not the
        ! no-plateau fallback's candidate either -- proving the search stopped early at a genuine
        ! plateau rather than running to completion or falling back.
        call assert_equal_int(n_points, 400_int32, &
                              "test_param_search_finds_plateau_mid_grid: "// &
                              "should stop at the second candidate's n_points")
        call assert_equal_int(n_neighbors, 50_int32, &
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
    !| grid `[(400,100), (400,50), (320,125), (320,62)]`), but with `plateau_mode=MODE_PLATEAU_EFFECT_SIZE`.
    !| Under the default `plateau_mode` (CI overlap), that test's search stops at the SECOND
    !| candidate. Under effect size alone, `delta_min_consecutive_transitions=2` (the default) needs
    !| TWO consecutive qualifying transitions before it plateaus: the first (candidate 1 -> 2) is
    !| only the first, so the search must continue past candidate 2 -- proving CI overlap is
    !| genuinely ignored under this mode, not just usually also satisfied -- and stop only once the
    !| second consecutive qualifying transition (candidate 2 -> 3) completes, at the THIRD candidate,
    !| `(320, 125)`.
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
                                                ierr)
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
                                               plateau_mode=MODE_PLATEAU_EFFECT_SIZE, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_effect_size_mode_plateau: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_effect_size_mode_plateau: plateau_established is true")
        call assert_equal_int(n_admissible_evaluated, 3_int32, &
                              "test_param_search_effect_size_mode_plateau: "// &
                              "needs two consecutive qualifying transitions -> three candidates evaluated")
        call assert_equal_int(n_points, 320_int32, &
                              "test_param_search_effect_size_mode_plateau: "// &
                              "stops at the THIRD candidate's n_points, later than CI-overlap mode's second")
        call assert_equal_int(n_neighbors, 125_int32, &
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
                                                ierr)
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
                                               plateau_mode=MODE_PLATEAU_BOTH, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_both_mode_uses_earlier_trigger: ierr should be OK")
        call assert_true(plateau_established, &
                         "test_param_search_both_mode_uses_earlier_trigger: plateau_established is true")
        call assert_equal_int(n_admissible_evaluated, 2_int32, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "CI overlap's earlier plateau wins -> only two candidates evaluated")
        call assert_equal_int(n_points, 400_int32, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "stops at the second candidate's n_points, same as CI-overlap-only mode")
        call assert_equal_int(n_neighbors, 50_int32, &
                              "test_param_search_both_mode_uses_earlier_trigger: "// &
                              "stops at the second candidate's n_neighbors")
    end subroutine test_param_search_both_mode_uses_earlier_trigger

    !> Exercises the new Issue #178 no-plateau fallback (`plateau_established = .false.` +
    !| smallest-bootstrap-uncertainty candidate selection), which only the tests above never
    !| reach: they all either plateau or bypass the plateau machinery entirely via a
    !| single/zero-admissible-candidate grid. This one needs real, non-degenerate data -- the
    !| all-constant fixture the other tests use gives an exactly-[0,0] CI for every candidate,
    !| which trivially plateaus (perfect overlap) rather than ever exercising this fallback.
    !|
    !| `max_n_genes_all_studies=20000` gives a 6-candidate grid (`[(566,141),(566,70),(453,176),
    !| (453,88),(362,220),(362,110)]`). Both studies' residuals are independent draws from the
    !| same simple linear-congruential pseudo-random sequence (`x_{n+1} = (1103515245*n + 12345)
    !| mod 2^31`, scaled to `[-2, 2]`) -- no systematic per-study difference, so the observed JSD
    !| stays small and the bootstrapped CIs genuinely vary in width from one candidate to the next
    !| without any one of them ever nesting inside the running best closely enough to satisfy
    !| `succeeding_ci_overlap`'s default 90% threshold. This was found empirically (per the
    !| project's own plan for this change, which flagged the exact fixture as needing
    !| construction/iteration, not something derivable on paper) -- confirmed via direct
    !| experimentation that every candidate here is genuinely evaluated, no plateau is ever found
    !| under any of the three `join_method`s, and candidate 5 = `(362, 220)` has a distinctly
    !| smaller confidence-interval width than every other candidate, in both studies. The routine
    !| must therefore return candidate 5's own `(n_points, n_neighbors)` and its real, bootstrapped
    !| confidence interval (not `-1.0`), with `plateau_established = .false.` The exact
    !| confidence-interval values below come directly from running this fixture through the actual
    !| implementation (not hand-derived), since they depend on the real bootstrap resampling --
    !| reproducible bit-for-bit given the fixed `random_seed` and deterministic input data.
    !| Re-verified after Issue #187's per-point occupancy search replaced the old global-pool
    !| Sturges/Freedman-Diaconis bin-count broadcast this routine used to use: with
    !| `min_residuals_per_bin=0` here, every neighborhood's occupancy search is trivially satisfied
    !| at every candidate bin count up to `m_max` (default 120), so it always selects the ceiling
    !| `m_max=120` bins per point -- a real, different bin count from before, which is why the
    !| bootstrapped confidence-interval values below (script-verified via a temporary debug print,
    !| not hand-derived) differ from this test's pre-#187 values, even though the candidate
    !| selection itself (still candidate 5) does not. Re-verified again after Step 3 (per-neighborhood
    !| residual range): `m_max=120` bins is still selected everywhere, unchanged, but each point's
    !| histogram range is now its own percentile-derived `[R_low, R_high]` instead of the old
    !| dataset-wide symmetric range, which shifts the actual bin boundaries -- and therefore the
    !| bootstrapped CI values below -- even though candidate selection (still candidate 5) and every
    !| other structural assertion in this test are unaffected.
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
                                                ierr)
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
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: ierr should be OK")
        call assert_equal_int(n_admissible_evaluated, 6_int32, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "all six candidates were admissible and evaluated")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                          "no candidate ever plateaus under this fixture")
        call assert_equal_int(n_points, 362_int32, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_points")
        call assert_equal_int(n_neighbors, 220_int32, &
                              "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_neighbors")
        call assert_true(all(best_candidate_pair_confidence_interval /= -1.0_real64), &
                         "test_param_search_no_plateau_uses_smallest_uncertainty: "// &
                         "a real confidence interval is returned, not the -1.0 sentinel")
        ! The CI to a relative 1e-2: its bounds are order statistics of the bootstrap JSDs, and under
        ! ifx's default fast floating-point model a residual on a bin edge can land in the other bin,
        ! which moved a bound by 0.4%. Which candidate is selected is checked exactly above, and that
        ! the CI is that candidate's own bootstrap CI is checked exactly below.
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 1), &
                                        [9.3534521490265630e-04_real64, 1.8753358853084691e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_uses_smallest_uncertainty: study 1 CI")
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 2), &
                                        [9.3509303187972945e-04_real64, 1.8663009912309732e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_uses_smallest_uncertainty: study 2 CI")

        call assert_selected_ci_matches_trace(best_candidate_pair_confidence_interval, n_points, n_neighbors, &
                                              trace_n_points, trace_n_neighbors, trace_ci_lower, trace_ci_upper, &
                                              n_studies, n_admissible_evaluated, &
                                              "test_param_search_no_plateau_uses_smallest_uncertainty: ")
        call assert_ci_overlap_trace_vs_previous_column(trace_ci_lower, trace_ci_upper, trace_ci_overlap, n_studies, &
                                                        n_admissible_evaluated, &
                                                        "test_param_search_no_plateau_uses_smallest_uncertainty: ")

    end subroutine test_param_search_no_plateau_uses_smallest_uncertainty

    !> Same LCG-residual fixture as `test_param_search_no_plateau_uses_smallest_uncertainty`
    !| (guaranteed no CI-overlap plateau across all 6 candidates), but with
    !| `plateau_mode=MODE_PLATEAU_EFFECT_SIZE` -- confirming Issue #178's own fallback ("retain the
    !| previously defined fallback of selecting the admissible parameter setting with the smallest
    !| bootstrap uncertainty") now applies to effect-size mode too, not just CI-overlap. Since
    !| effect size also never plateaus on this fixture, the routine must land on the exact same
    !| smallest-uncertainty candidate (candidate 5, `(362, 220)`) and the exact same bootstrapped CI
    !| values as `test_param_search_no_plateau_uses_smallest_uncertainty` -- the ranking computation
    !| doesn't depend on which plateau criterion selected the no-plateau branch, only the gate that
    !| used to restrict its use to CI-overlap, which is now gone.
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
                                                ierr)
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
                                               plateau_mode=MODE_PLATEAU_EFFECT_SIZE, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: ierr should be OK")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                          "no candidate ever plateaus under effect-size mode on this fixture")
        call assert_equal_int(n_points, 362_int32, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_points, same as CI-overlap mode's own fallback")
        call assert_equal_int(n_neighbors, 220_int32, &
                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_neighbors")
        call assert_true(all(best_candidate_pair_confidence_interval /= -1.0_real64), &
                         "test_param_search_no_plateau_effect_size_smallest_uncertainty: "// &
                         "a real confidence interval is returned, not the -1.0 sentinel")
        ! The CI to a relative 1e-2: its bounds are order statistics of the bootstrap JSDs, and under
        ! ifx's default fast floating-point model a residual on a bin edge can land in the other bin,
        ! which moved a bound by 0.4%. Which candidate is selected is checked exactly above, and that
        ! the CI is that candidate's own bootstrap CI is checked exactly below.
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 1), &
                                        [9.3534521490265630e-04_real64, 1.8753358853084691e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_effect_size_smallest_uncertainty: study 1 CI")
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 2), &
                                        [9.3509303187972945e-04_real64, 1.8663009912309732e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_effect_size_smallest_uncertainty: study 2 CI")

        call assert_selected_ci_matches_trace(best_candidate_pair_confidence_interval, n_points, n_neighbors, &
                                              trace_n_points, trace_n_neighbors, trace_ci_lower, trace_ci_upper, &
                                              n_studies, n_admissible_evaluated, &
                                              "test_param_search_no_plateau_effect_size_smallest_uncertainty: ")
    end subroutine test_param_search_no_plateau_effect_size_smallest_uncertainty

    !> Same fixture again, `plateau_mode=MODE_PLATEAU_BOTH`. Since CI overlap never plateaus here
    !| (confirmed by `test_param_search_no_plateau_uses_smallest_uncertainty`) and effect size never
    !| plateaus here either (confirmed by
    !| `test_param_search_no_plateau_effect_size_smallest_uncertainty`), BOTH mode's
    !| `ci_plateau_found .or. effect_size_plateau_found` is false for every candidate too -- so this
    !| must land on Issue #178's own smallest-uncertainty fallback exactly like the other two modes
    !| now do, not the old finest-resolution/-1.0 sentinel: the fallback no longer depends on
    !| `plateau_mode` at all, only on whether at least one candidate was ever admissible.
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
                                                ierr)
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
                                               plateau_mode=MODE_PLATEAU_BOTH, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: ierr should be OK")
        call assert_false(plateau_established, &
                          "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                          "neither criterion ever plateaus under this fixture")
        call assert_equal_int(n_points, 362_int32, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_points, same as the other 2 modes' own fallback")
        call assert_equal_int(n_neighbors, 220_int32, &
                              "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                              "smallest-uncertainty candidate's n_neighbors")
        call assert_true(all(best_candidate_pair_confidence_interval /= -1.0_real64), &
                         "test_param_search_no_plateau_both_uses_smallest_uncertainty: "// &
                         "a real confidence interval is returned, not the -1.0 sentinel")
        ! The CI to a relative 1e-2: its bounds are order statistics of the bootstrap JSDs, and under
        ! ifx's default fast floating-point model a residual on a bin edge can land in the other bin,
        ! which moved a bound by 0.4%. Which candidate is selected is checked exactly above, and that
        ! the CI is that candidate's own bootstrap CI is checked exactly below.
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 1), &
                                        [9.3534521490265630e-04_real64, 1.8753358853084691e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_both_uses_smallest_uncertainty: study 1 CI")
        call assert_allclose_array_real(best_candidate_pair_confidence_interval(:, 2), &
                                        [9.3509303187972945e-04_real64, 1.8663009912309732e-02_real64], 2_int32, &
                                        1.0e-2_real64, 0.0_real64, &
                                        "test_param_search_no_plateau_both_uses_smallest_uncertainty: study 2 CI")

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
    !| must make gate 2 (`check_mean_pmf_min_counts_impl`) reject the candidate, so it is never
    !| counted as admissible.
    !|
    !| Same grid as `test_param_search_no_plateau_falls_back_to_finest`
    !| (`max_n_genes_all_studies=2000`, finest candidate `(300, 26)`), and `min_neighbor_overlap=0.0`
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
                                                ierr)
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
                                               min_neighbor_overlap=0.0_real64, random_seed=1_int32)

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
    !| `max_n_genes_all_studies=100` collapses the grid to exactly one candidate, `(300, 1)` --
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
                                                ierr)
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
                                               m_min=1_int32, random_seed=1_int32)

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
    !| enough to still show real point-to-point spread): `n_admissible_evaluated=2` (this fixture now
    !| plateaus one candidate earlier than it did before Step 3 -- a genuine consequence of the new
    !| per-point range changing the observed JSD/CI, not a test bug), `plateau_established=.true.`,
    !| selecting the SECOND admissible candidate `(566, 70)` -- not the first, so the running
    !| best-candidate bin-count snapshot (`tmp_best_n_bins_per_point`/`tmp_best_shared_residual_range_low`/
    !| `_high`, and `trace_selected_n_bins` column bookkeeping) is genuinely overwritten as the loop
    !| progresses, not written once and left alone. That column's own bin counts range over `{10, 12}`
    !| (not constant), while column 1's own range over `{23, 24}` -- both non-constant, but with
    !| clearly different values -- so a wiring bug that returned column 1's snapshot instead would
    !| still be caught by the final elementwise comparison below (exact per-point equality against
    !| column 2, not merely "non-constant"), not silently masked by both columns looking similar.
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
                                                ierr)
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
                                               random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: ierr should be OK")
        call assert_equal_int(n_admissible_evaluated, 2_int32, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "two candidates evaluated before the plateau -- not the first")
        call assert_true(plateau_established, &
                         "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                         "a genuine CI-overlap plateau is found under this stricter min_residuals_per_bin")
        call assert_equal_int(n_points, 566_int32, &
                              "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                              "selects the SECOND admissible candidate's n_points, not the first")
        call assert_equal_int(n_neighbors, 70_int32, &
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
                         "the selected column's own bin counts are not constant either (10 and 12)")
        call assert_true(all(n_bins_per_point(1:n_points) == trace_selected_n_bins(1:n_points, selected_column)), &
                         "test_param_search_final_n_bins_matches_selected_trace_column: "// &
                         "returned n_bins_per_point equals the ACTUALLY-selected candidate's trace column, "// &
                         "not a stale earlier snapshot")
    end subroutine test_param_search_final_n_bins_matches_selected_trace_column

    !> run_js_comp_test_parameter_search with `bin_count_mode` omitted and with
    !| MODE_BIN_COUNT_OCCUPANCY passed explicitly gives identical outputs, exactly (Stone fixture,
    !| floor 3: both candidates are traced, as simulated with the Python bindings).
    subroutine test_param_search_bin_count_mode_default_is_occupancy()
        character(len=*), parameter :: name = "test_param_search_bin_count_mode_default_is_occupancy: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        type(fixed_k_search_outputs) :: a, b
        integer(int32) :: ierr_a, ierr_b

        call build_adaptive_stone_fixture(gene_means, residuals)
        call run_fixed_k_search(gene_means, residuals, a, ierr_a, min_residuals_per_bin=3_int32)
        call run_fixed_k_search(gene_means, residuals, b, ierr_b, min_residuals_per_bin=3_int32, &
                                bin_count_mode=MODE_BIN_COUNT_OCCUPANCY)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"explicit: ierr")
        call assert_equal_int(a%n_admissible, 2_int32, name//"both candidates traced")
        call assert_fixed_k_searches_equal(name, a, b)
    end subroutine test_param_search_bin_count_mode_default_is_occupancy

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
        call run_fixed_k_search(gene_means, residuals, occupancy, ierr, min_residuals_per_bin=0_int32)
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

    !> A `max_n_points_candidate` one below the bound (299 for the grid's first `n_points` of 300,
    !| `max_n_neighbors_candidate` correct) is rejected with ERR_INVALID_INPUT at argument 8 by the
    !| wrapper's validation, instead of the 300th reference point being written past the arrays it
    !| sizes. The exact bounds run the search to completion.
    subroutine test_param_search_rejects_undersized_max_n_points_candidate()
        character(len=*), parameter :: name = "test_param_search_rejects_undersized_max_n_points_candidate: "
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, ierr

        call calc_js_comp_test_candidate_bounds(300_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr)
        call assert_equal_array_int([get_err_code(ierr), max_n_points_candidate, max_n_neighbors_candidate], &
                                    [ERR_OK, 300_int32, 4_int32], 3_int32, name//"bounds of the 300-gene grid")

        call run_fixed_k_search_with_bounds(max_n_points_candidate - 1_int32, max_n_neighbors_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"rejected at argument 8", 8_int32)

        call run_fixed_k_search_with_bounds(max_n_points_candidate, max_n_neighbors_candidate, ierr)
        call assert_err(ierr, ERR_OK, name//"the exact bounds are accepted")
    end subroutine test_param_search_rejects_undersized_max_n_points_candidate

    !> A `max_n_neighbors_candidate` one below the bound (3 for the grid's largest `n_neighbors` of
    !| 4, `max_n_points_candidate` correct) is rejected with ERR_INVALID_INPUT at argument 9 by the
    !| wrapper's validation, instead of the 4th neighbor being written past the arrays it sizes.
    subroutine test_param_search_rejects_undersized_max_n_neighbors_candidate()
        character(len=*), parameter :: name = "test_param_search_rejects_undersized_max_n_neighbors_candidate: "
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, ierr

        call calc_js_comp_test_candidate_bounds(300_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr)
        call assert_equal_array_int([get_err_code(ierr), max_n_points_candidate, max_n_neighbors_candidate], &
                                    [ERR_OK, 300_int32, 4_int32], 3_int32, name//"bounds of the 300-gene grid")

        call run_fixed_k_search_with_bounds(max_n_points_candidate, max_n_neighbors_candidate - 1_int32, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"rejected at argument 9", 9_int32)
    end subroutine test_param_search_rejects_undersized_max_n_neighbors_candidate

    !> The two lower bounds of run_js_comp_test_parameter_search stay in sync with
    !| calc_js_comp_test_candidate_bounds, for every gene count 1..3000 and then every 997th up to
    !| 200,406. For each count: the producer's bounds pass validation (the call fails only at the
    !| later argument 39), one below either bound fails at its own position (8 or 9), and the
    !| producer's bounds cover the real grid: `max_n_points_candidate` equals its first `n_points`
    !| exactly, and `max_n_neighbors_candidate` is at least its largest `n_neighbors`. No search
    !| runs, so the sweep stays cheap.
    subroutine test_param_search_bounds_match_candidate_bounds()
        character(len=*), parameter :: name = "test_param_search_bounds_match_candidate_bounds: "
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS)
        integer(int32) :: n_genes, max_points, max_neighbors, n_candidates, ierr, n_mismatches
        character(len=16) :: genes_text

        n_mismatches = 0_int32
        n_genes = 1_int32
        do while (n_genes <= 200406_int32)
            write (genes_text, '(i0)') n_genes
            call calc_js_comp_test_candidate_bounds(n_genes, max_points, max_neighbors, ierr)
            call assert_err(ierr, ERR_OK, name//"bounds ierr, G="//trim(genes_text))
            call generate_js_comp_test_candidates(n_genes, candidates, n_candidates)
            if (maxval(candidates(1, 1:n_candidates)) /= max_points .or. &
                maxval(candidates(2, 1:n_candidates)) > max_neighbors) n_mismatches = n_mismatches + 1_int32

            call validate_fixed_k_bounds(n_genes, max_points, max_neighbors, ierr)
            call assert_err(ierr, ERR_INVALID_INPUT, name//"exact bounds pass, G="//trim(genes_text), 39_int32)
            call validate_fixed_k_bounds(n_genes, max_points - 1_int32, max_neighbors, ierr)
            call assert_err(ierr, ERR_INVALID_INPUT, name//"points bound - 1 fails, G="//trim(genes_text), 8_int32)
            call validate_fixed_k_bounds(n_genes, max_points, max_neighbors - 1_int32, ierr)
            call assert_err(ierr, ERR_INVALID_INPUT, name//"neighbors bound - 1 fails, G="//trim(genes_text), 9_int32)

            if (n_genes < 3000_int32) then
                n_genes = n_genes + 1_int32
            else
                n_genes = n_genes + 997_int32
            end if
        end do
        call assert_equal_int(n_mismatches, 0_int32, name//"producer bounds cover the generated grid")
    end subroutine test_param_search_bounds_match_candidate_bounds

    !> The fixed-k search on 300 genes, 2 studies, 3 replicates (grid (300, 4) and (300, 2), see
    !| the bounds tests above), `min_residuals_per_bin = 0` so the second gate cannot reject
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
        call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=1000000_int32)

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
        call run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)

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

    !> Padding of the fixed-k search: test_param_search_finds_plateau_mid_grid's fixture (grid
    !| `[(400,100), (400,50), (320,125), (320,62)]`), but with 7 spare rows (`max_n_points_candidate =
    !| 407`) and `MODE_PLATEAU_EFFECT_SIZE` needing 16 consecutive transitions, so no plateau is found:
    !| all four candidates are evaluated (columns of 400 and 320 points) and the smallest-uncertainty
    !| fallback returns a 400- or 320-point candidate. Every output is pre-filled with -7 (`.true.`);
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
                                                ierr)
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
                                               delta_min_consecutive_transitions=16_int32, random_seed=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(plateau_established, name//"no plateau")
        call assert_equal_int(n_admissible_evaluated, 4_int32, name//"all four candidates evaluated")
        call assert_equal_array_int(trace_n_points(1:4), [400_int32, 400_int32, 320_int32, 320_int32], 4_int32, &
                                    name//"trace_n_points")
        call assert_search_padding_zero(n_points, n_admissible_evaluated, trace_n_points, n_bins_per_point, &
                                        shared_residual_range_low, shared_residual_range_high, trace_selected_n_bins, &
                                        trace_occupancy_failed, trace_n_pooled_residuals, trace_min_bin_occupancy, &
                                        trace_mean_bin_occupancy, trace_max_bin_occupancy, trace_sturges_bins, &
                                        trace_fd_bins, trace_shared_residual_range_low, trace_shared_residual_range_high, &
                                        name)
    end subroutine test_param_search_pads_unused_per_point_slots_with_zero

end module mod_test_run_js_comp_test_parameter_search

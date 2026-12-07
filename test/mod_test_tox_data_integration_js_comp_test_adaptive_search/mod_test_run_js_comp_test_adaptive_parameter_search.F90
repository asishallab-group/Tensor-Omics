!> The `run_js_comp_test_adaptive_parameter_search` cases of the `tox_data_integration_js_comp_test_adaptive_search` suite.
module mod_test_run_js_comp_test_adaptive_parameter_search
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_positive_inf, &
                                             ieee_negative_inf
    use tox_data_integration
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates
    use tox_data_integration_js_comp_test_adaptive_search_impl, only: generate_adaptive_js_comp_test_candidates
    use tox_data_integration_preprocessing, only: construct_adaptive_neighborhoods
    use tox_data_integration_js_comp_test_impl, only: MODE_PLATEAU_CI_OVERLAP, MODE_PLATEAU_EFFECT_SIZE, &
                                                      MODE_PLATEAU_BOTH, MODE_BIN_COUNT_STONE_EQUAL, &
                                                      MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, MODE_BIN_COUNT_STONE_POOLED, &
                                                      MAX_CANDIDATE_PAIRS
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates, &
                                                                     MODE_NEIGHBORHOOD_SIZE_LARGE
    use tox_data_integration_preprocessing_impl, only: ADAPTIVE_MIN_VALID_RESIDUALS
    use tox_data_integration_jsd_impl, only: MODE_DIVERGENCE_SYMMETRIC, MODE_DIVERGENCE_PAIRWISE_K2
    use tox_errors
    use mod_test_js_comp_test_adaptive_search_fixtures, only: adaptive_residual_column, adaptive_search_outputs, &
                                                              assert_adaptive_nothing_admissible, &
                                                              assert_adaptive_points, &
                                                              assert_adaptive_points_match_stone, &
                                                              assert_adaptive_searches_identical, &
                                                              assert_adaptive_selection, assert_bits_equal, &
                                                              assert_search_padding_zero, assert_traced_bins_equal, &
                                                              build_adaptive_search_fixture, &
                                                              build_adaptive_stone_fixture, &
                                                              check_adaptive_no_plateau_fallback, &
                                                              check_adaptive_round_trip, replay_fractional_overlap, &
                                                              run_adaptive_construction, run_adaptive_search, &
                                                              selected_trace_column, TOL
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_run_js_comp_test_adaptive_parameter_search

contains

    !> Get array of all available tests.
    function get_all_tests_run_js_comp_test_adaptive_parameter_search() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(66))
        all_tests(1) = test_case("test_adaptive_candidates_small_n_does_not_collapse", &
                                  test_adaptive_candidates_small_n_does_not_collapse)
        all_tests(2) = test_case("test_adaptive_candidates_strictly_decreasing_and_formulas", &
                                  test_adaptive_candidates_strictly_decreasing_and_formulas)
        all_tests(3) = test_case("test_adaptive_candidates_study_floor_binds", &
                                  test_adaptive_candidates_study_floor_binds)
        all_tests(4) = test_case("test_adaptive_candidates_tiny_n_single_candidate", &
                                  test_adaptive_candidates_tiny_n_single_candidate)
        all_tests(5) = test_case("test_adaptive_candidates_capped_at_16", test_adaptive_candidates_capped_at_16)
        all_tests(6) = test_case("test_adaptive_k_start_phase_ignores_tau", test_adaptive_k_start_phase_ignores_tau)
        all_tests(7) = test_case("test_adaptive_tau_stop_discards_round", test_adaptive_tau_stop_discards_round)
        all_tests(8) = test_case("test_adaptive_tau_ratchets_against_previous_round", &
                                  test_adaptive_tau_ratchets_against_previous_round)
        all_tests(9) = test_case("test_adaptive_partial_last_round_near_k_max", &
                                  test_adaptive_partial_last_round_near_k_max)
        all_tests(10) = test_case("test_adaptive_cap_truncated_round_committed_then_stops", &
                                  test_adaptive_cap_truncated_round_committed_then_stops)
        all_tests(11) = test_case("test_adaptive_cap_truncated_round_rejected_by_tau", &
                                  test_adaptive_cap_truncated_round_rejected_by_tau)
        all_tests(12) = test_case("test_adaptive_cap_empty_round_stops", test_adaptive_cap_empty_round_stops)
        all_tests(13) = test_case("test_adaptive_exhausted_after_partial_round", &
                                  test_adaptive_exhausted_after_partial_round)
        all_tests(14) = test_case("test_adaptive_k_max_takes_precedence_over_exhausted", &
                                  test_adaptive_k_max_takes_precedence_over_exhausted)
        all_tests(15) = test_case("test_adaptive_zero_dispersion_skips_adaptive_phase", &
                                  test_adaptive_zero_dispersion_skips_adaptive_phase)
        all_tests(16) = test_case("test_adaptive_too_few_residuals_after_k_start", &
                                  test_adaptive_too_few_residuals_after_k_start)
        all_tests(17) = test_case("test_adaptive_too_few_residuals_precedes_zero_dispersion", &
                                  test_adaptive_too_few_residuals_precedes_zero_dispersion)
        all_tests(18) = test_case("test_adaptive_no_valid_residual_gives_nan_dispersion", &
                                  test_adaptive_no_valid_residual_gives_nan_dispersion)
        all_tests(19) = test_case("test_adaptive_all_nan_staged_round_commits", &
                                  test_adaptive_all_nan_staged_round_commits)
        all_tests(20) = test_case("test_adaptive_ties_go_to_lower_mean_and_position", &
                                  test_adaptive_ties_go_to_lower_mean_and_position)
        all_tests(21) = test_case("test_adaptive_zero_mad_still_progresses", test_adaptive_zero_mad_still_progresses)
        all_tests(22) = test_case("test_adaptive_seed_beyond_largest_mean", test_adaptive_seed_beyond_largest_mean)
        all_tests(23) = test_case("test_adaptive_mad_distance_factor_zero_and_four", &
                                  test_adaptive_mad_distance_factor_zero_and_four)
        all_tests(24) = test_case("test_adaptive_multi_study_decode_nan_padded_study", &
                                  test_adaptive_multi_study_decode_nan_padded_study)
        all_tests(25) = test_case("test_adaptive_too_few_means", test_adaptive_too_few_means)
        all_tests(26) = test_case("test_adaptive_all_means_nan", test_adaptive_all_means_nan)
        all_tests(27) = test_case("test_adaptive_empty_study_neighborhood_min_one", &
                                  test_adaptive_empty_study_neighborhood_min_one)
        all_tests(28) = test_case("test_adaptive_empty_study_neighborhood_min_two", &
                                  test_adaptive_empty_study_neighborhood_min_two)
        all_tests(29) = test_case("test_adaptive_max_n_neighbors_later_point_and_study", &
                                  test_adaptive_max_n_neighbors_later_point_and_study)
        all_tests(30) = test_case("test_adaptive_status_too_few_residuals_beats_empty_study", &
                                  test_adaptive_status_too_few_residuals_beats_empty_study)
        all_tests(31) = test_case("test_adaptive_nan_residuals_excluded_from_s_and_cap", &
                                  test_adaptive_nan_residuals_excluded_from_s_and_cap)
        all_tests(32) = test_case("test_adaptive_wrapper_validation", test_adaptive_wrapper_validation)
        all_tests(33) = test_case("test_adaptive_min_valid_residuals_positive", &
                                  test_adaptive_min_valid_residuals_positive)
        all_tests(34) = test_case("test_adaptive_seed_tie_run_takes_first_position", &
                                  test_adaptive_seed_tie_run_takes_first_position)
        all_tests(35) = test_case("test_adaptive_seed_beyond_tie_run_takes_first", &
                                  test_adaptive_seed_beyond_tie_run_takes_first)
        all_tests(36) = test_case("test_adaptive_search_ci_plateau_mid_sequence", &
                                  test_adaptive_search_ci_plateau_mid_sequence)
        all_tests(37) = test_case("test_adaptive_search_effect_size_plateau", &
                                  test_adaptive_search_effect_size_plateau)
        all_tests(38) = test_case("test_adaptive_search_both_mode_uses_earlier_trigger", &
                                  test_adaptive_search_both_mode_uses_earlier_trigger)
        all_tests(39) = test_case("test_adaptive_search_no_plateau_ci_smallest_uncertainty", &
                                  test_adaptive_search_no_plateau_ci_smallest_uncertainty)
        all_tests(40) = test_case("test_adaptive_search_no_plateau_effect_smallest_uncertainty", &
                                  test_adaptive_search_no_plateau_effect_smallest_uncertainty)
        all_tests(41) = test_case("test_adaptive_search_no_plateau_both_smallest_uncertainty", &
                                  test_adaptive_search_no_plateau_both_smallest_uncertainty)
        all_tests(42) = test_case("test_adaptive_search_nothing_admissible_falls_back_to_first", &
                                  test_adaptive_search_nothing_admissible_falls_back_to_first)
        all_tests(43) = test_case("test_adaptive_search_single_candidate_bypasses_plateau", &
                                  test_adaptive_search_single_candidate_bypasses_plateau)
        all_tests(44) = test_case("test_adaptive_search_single_rejected_candidate_m_min", &
                                  test_adaptive_search_single_rejected_candidate_m_min)
        all_tests(45) = test_case("test_adaptive_search_status_too_few_means", &
                                  test_adaptive_search_status_too_few_means)
        all_tests(46) = test_case("test_adaptive_search_status_too_few_residuals", &
                                  test_adaptive_search_status_too_few_residuals)
        all_tests(47) = test_case("test_adaptive_search_status_empty_study", test_adaptive_search_status_empty_study)
        all_tests(48) = test_case("test_adaptive_search_status_capacity_exceeded", &
                                  test_adaptive_search_status_capacity_exceeded)
        all_tests(49) = test_case("test_adaptive_search_status_overlap_failed", &
                                  test_adaptive_search_status_overlap_failed)
        all_tests(50) = test_case("test_adaptive_search_status_min_count_failed", &
                                  test_adaptive_search_status_min_count_failed)
        all_tests(51) = test_case("test_adaptive_search_final_bins_match_selected_trace", &
                                  test_adaptive_search_final_bins_match_selected_trace)
        all_tests(52) = test_case("test_adaptive_search_round_trip_reproduces_trace", &
                                  test_adaptive_search_round_trip_reproduces_trace)
        all_tests(53) = test_case("test_adaptive_search_n_points_ascend_homoscedastic", &
                                  test_adaptive_search_n_points_ascend_homoscedastic)
        all_tests(54) = test_case("test_adaptive_search_wrapper_validation", test_adaptive_search_wrapper_validation)
        all_tests(55) = test_case("test_adaptive_search_round_trip_non_default_options", &
                                  test_adaptive_search_round_trip_non_default_options)
        all_tests(56) = test_case("test_adaptive_search_nothing_admissible_clamped_to_capacity", &
                                  test_adaptive_search_nothing_admissible_clamped_to_capacity)
        all_tests(57) = test_case("test_adaptive_search_single_rejected_clamped_to_capacity", &
                                  test_adaptive_search_single_rejected_clamped_to_capacity)
        all_tests(58) = test_case("test_adaptive_search_ci_plateau_keeps_earlier_best", &
                                  test_adaptive_search_ci_plateau_keeps_earlier_best)
        all_tests(59) = test_case("test_adaptive_search_bin_count_mode_default_is_stone_equal", &
                                  test_adaptive_search_bin_count_mode_default_is_stone_equal)
        all_tests(60) = test_case("test_adaptive_search_stone_matches_standalone", &
                                  test_adaptive_search_stone_matches_standalone)
        all_tests(61) = test_case("test_adaptive_search_stone_ignores_gamma", &
                                  test_adaptive_search_stone_ignores_gamma)
        all_tests(62) = test_case("test_adaptive_search_nan_residuals_study_not_admissible", &
                                  test_adaptive_search_nan_residuals_study_not_admissible)
        all_tests(63) = test_case("test_adaptive_search_pads_unused_per_point_slots_with_zero", &
                                  test_adaptive_search_pads_unused_per_point_slots_with_zero)
        all_tests(64) = test_case("test_adaptive_search_plateau_mode_default_is_effect_size", &
                                  test_adaptive_search_plateau_mode_default_is_effect_size)
        all_tests(65) = test_case("test_adaptive_search_delta_abs_tolerance", &
                                  test_adaptive_search_delta_abs_tolerance)
        all_tests(66) = test_case("test_adaptive_search_divergence_mode_default_is_pairwise", &
                                  test_adaptive_search_divergence_mode_default_is_pairwise)
    end function get_all_tests_run_js_comp_test_adaptive_parameter_search

    !> Issue #217 (D1), the small-N collapse criterion. `G=2000`, `S=2`: `N=4000`,
    !| `floor_k=max(10, 2*2)=10`, `k_start_1=max(10, ceil(0.02*4000))=80`. Hand-derived, exact
    !| rational arithmetic: `floor(80*0.8**t)` for t=0.. is 80, 64, 51 (51.2), 40 (40.96), 32
    !| (32.768), 26 (26.2144), 20 (20.97), 16 (16.78), 13 (13.42), 10 (10.74), then 8 (8.59) < 10
    !| stops -> 10 candidates. `k_step=max(1,ceil(k/4))`: 20,16,13,10,8,7,5,4,4,3. `k_max=4k`:
    !| 320,256,204,160,128,104,80,64,52,40.
    !| Contrast (asserted below): the default fixed-k grid at `max_n_genes_all_studies=2000` has
    !| `n_points_high=clamp(ceil(4*sqrt(2000))=179, 200, 1500)=200`, `n_points_low=max(200, 40)=200`,
    !| and `200*0.8=160 < 200` ends the grid after its first `n_points`, which already is the floor:
    !| the single pair (200, `floor(2000/(0.25*200)) = 40`), ONE distinct `n_points` value -- the
    !| collapse this sequence must not have.
    subroutine test_adaptive_candidates_small_n_does_not_collapse()
        integer(int32) :: candidates(3, MAX_CANDIDATE_PAIRS), n_candidates, ierr
        integer(int32) :: fixed_candidates(2, MAX_CANDIDATE_PAIRS), n_fixed_candidates
        integer(int32), parameter :: expected(3, 10) = reshape([ &
                                     80, 20, 320, 64, 16, 256, 51, 13, 204, 40, 10, 160, 32, 8, 128, &
                                     26, 7, 104, 20, 5, 80, 16, 4, 64, 13, 4, 52, 10, 3, 40], [3, 10])

        call generate_adaptive_js_comp_test_candidates(2000_int32, 2_int32, candidates, n_candidates)

        call assert_true(n_candidates >= 8_int32, &
                         "test_adaptive_candidates_small_n_does_not_collapse: at least 8 candidates")
        call assert_equal_int(n_candidates, 10_int32, &
                              "test_adaptive_candidates_small_n_does_not_collapse: exactly 10 candidates")
        call assert_equal_array_int(candidates(:, 1:10), expected, 30_int32, &
                                    "test_adaptive_candidates_small_n_does_not_collapse: full sequence", n_rows=3_int32)

        call generate_js_comp_test_candidates(2000_int32, fixed_candidates, n_fixed_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              4.0_real64, 200_int32)
        call assert_equal_int(n_fixed_candidates, 1_int32, &
                              "test_adaptive_candidates_small_n_does_not_collapse: fixed-k gives 1 pair")
        call assert_equal_array_int(fixed_candidates(:, 1), [200_int32, 40_int32], 2_int32, &
                                    "test_adaptive_candidates_small_n_does_not_collapse: "// &
                                    "the fixed-k pair is (200, 40), a single n_points")
    end subroutine test_adaptive_candidates_small_n_does_not_collapse

    !> Issue #217 (D2), on a Kidney-sized case `G=26097`, `S=6`: `N=156582`,
    !| `floor_k=max(10, 12)=12`, `k_start_1=ceil(0.02*156582)=ceil(3131.64)=3132`. Property check
    !| over every candidate: `k_start` strictly decreasing and never below `floor_k`,
    !| `k_step = max(1, ceil(k_start/4))`, `k_max = 4*k_start` (all integer arithmetic here, so
    !| independent of the routine's real64 formulation). Hand-derived end points: 16 candidates
    !| (capped; uncapped the sequence would run to 25), first 3132, last `floor(3132*0.8**15)=110`.
    subroutine test_adaptive_candidates_strictly_decreasing_and_formulas()
        integer(int32) :: candidates(3, MAX_CANDIDATE_PAIRS), n_candidates, ierr, i_candidate, k_start

        call generate_adaptive_js_comp_test_candidates(26097_int32, 6_int32, candidates, n_candidates)

        call assert_equal_int(n_candidates, MAX_CANDIDATE_PAIRS, &
                              "test_adaptive_candidates_strictly_decreasing_and_formulas: 16 candidates")
        call assert_equal_int(candidates(1, 1), 3132_int32, &
                              "test_adaptive_candidates_strictly_decreasing_and_formulas: first k_start 3132")
        call assert_equal_int(candidates(1, n_candidates), 110_int32, &
                              "test_adaptive_candidates_strictly_decreasing_and_formulas: last k_start 110")
        do i_candidate = 1, n_candidates
            k_start = candidates(1, i_candidate)
            call assert_true(k_start >= 12_int32, &
                             "test_adaptive_candidates_strictly_decreasing_and_formulas: k_start >= floor_k")
            if (i_candidate > 1) call assert_true(k_start < candidates(1, i_candidate - 1), &
                                                  "test_adaptive_candidates_strictly_decreasing_and_formulas: "// &
                                                  "k_start strictly decreasing")
            call assert_equal_int(candidates(2, i_candidate), max(1_int32, (k_start + 3_int32)/4_int32), &
                                  "test_adaptive_candidates_strictly_decreasing_and_formulas: k_step formula")
            call assert_equal_int(candidates(3, i_candidate), 4_int32*k_start, &
                                  "test_adaptive_candidates_strictly_decreasing_and_formulas: k_max formula")
        end do
    end subroutine test_adaptive_candidates_strictly_decreasing_and_formulas

    !> Issue #217 (D3a), the `2*n_studies` floor binding. `G=200`, `S=8`: `N=1600`,
    !| `floor_k=max(10, 16)=16`, `k_start_1=max(16, ceil(32))=32`. Hand-derived: 32, 25 (25.6),
    !| 20 (20.48), 16 (16.38), then 13 (13.1) < 16 stops -> 4 candidates ending exactly at the
    !| floor. With the absolute floor of 10 alone the sequence would have continued to 13 and 10.
    subroutine test_adaptive_candidates_study_floor_binds()
        integer(int32) :: candidates(3, MAX_CANDIDATE_PAIRS), n_candidates, ierr
        integer(int32), parameter :: expected(3, 4) = reshape([32, 8, 128, 25, 7, 100, 20, 5, 80, 16, 4, 64], [3, 4])

        call generate_adaptive_js_comp_test_candidates(200_int32, 8_int32, candidates, n_candidates)

        call assert_equal_int(n_candidates, 4_int32, "test_adaptive_candidates_study_floor_binds: 4 candidates")
        call assert_equal_array_int(candidates(:, 1:4), expected, 12_int32, &
                                    "test_adaptive_candidates_study_floor_binds: full sequence", n_rows=3_int32)
    end subroutine test_adaptive_candidates_study_floor_binds

    !> Issue #217 (D3b), tiny data. `G=3`, `S=1`: `N=3`, `floor_k=10`,
    !| `k_start_1=max(10, ceil(0.06))=10 > N`. Documented behavior: still exactly one candidate
    !| `[10, ceil(2.5)=3, 40]` (the next value `floor(8.0)=8` is below the floor); the adaptive
    !| construction, not the generator, reports that 3 means cannot seed `k_start=10`.
    subroutine test_adaptive_candidates_tiny_n_single_candidate()
        integer(int32) :: candidates(3, MAX_CANDIDATE_PAIRS), n_candidates, ierr

        call generate_adaptive_js_comp_test_candidates(3_int32, 1_int32, candidates, n_candidates)

        call assert_equal_int(n_candidates, 1_int32, "test_adaptive_candidates_tiny_n_single_candidate: 1 candidate")
        call assert_equal_array_int(candidates(:, 1), [10_int32, 3_int32, 40_int32], 3_int32, &
                                    "test_adaptive_candidates_tiny_n_single_candidate: [10, 3, 40]")
    end subroutine test_adaptive_candidates_tiny_n_single_candidate

    !> Issue #217 (D4), the MAX_CANDIDATE_PAIRS cap. `G=20000`, `S=3`: `N=60000`, `floor_k=10`,
    !| `k_start_1=ceil(1200)=1200`. Hand-derived (exact rationals), uncapped the sequence has 22
    !| values >= 10 (down to 12); capped it stops after the 16th:
    !| 1200, 960, 768, 614, 491, 393, 314, 251, 201, 161, 128, 103, 82, 65, 52, 42.
    subroutine test_adaptive_candidates_capped_at_16()
        integer(int32) :: candidates(3, MAX_CANDIDATE_PAIRS), n_candidates, ierr, k_start_row(16)
        integer(int32), parameter :: expected_k_start(16) = [1200, 960, 768, 614, 491, 393, 314, 251, &
                                                             201, 161, 128, 103, 82, 65, 52, 42]

        call generate_adaptive_js_comp_test_candidates(20000_int32, 3_int32, candidates, n_candidates)

        call assert_equal_int(n_candidates, MAX_CANDIDATE_PAIRS, "test_adaptive_candidates_capped_at_16: capped at 16")
        k_start_row = candidates(1, 1:16)
        call assert_equal_array_int(k_start_row, expected_k_start, 16_int32, &
                                    "test_adaptive_candidates_capped_at_16: k_start sequence")
    end subroutine test_adaptive_candidates_capped_at_16

    !> Issue #217 (C7): the k_start phase never consults tau. Means [0, 1, 2, 3, 4], magnitudes
    !| [1, 5, 1, 5, 5], k_start=3, k_step=1, k_max=5, tau=0. Point 1 takes p1..p3 unconditionally
    !| although their magnitudes differ (S = 70/30 = 7/3); the first round (p4, magnitude 5) would
    !| raise S to 120/40 = 3 -> TAU, range [1,3]. Point 2: MAD 1, target 3 -> seed p4 (x*=3); its
    !| k_start phase takes p3 (tie with p5, to the lower mean) then p5 -> [3,5], S = 110/30 = 11/3;
    !| the round p2 (magnitude 5) gives 160/40 = 4 -> TAU.
    subroutine test_adaptive_k_start_phase_ignores_tau()
        integer(int32), parameter :: n_genes = 5
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1), magnitudes(n_genes)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        magnitudes = [1.0_real64, 5.0_real64, 1.0_real64, 5.0_real64, 5.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(magnitudes(i_gene), 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 3_int32, 1_int32, 5_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=0.0_real64)
        call assert_equal_int(status, ERR_OK, "test_adaptive_k_start_phase_ignores_tau: status")
        call assert_adaptive_points("test_adaptive_k_start_phase_ignores_tau", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 3.0_real64], &
                                    reshape([1, 3, 3, 5], [2, 2]), reshape([3, 3], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_TAU], &
                                    [7.0_real64/3.0_real64, 11.0_real64/3.0_real64], [1.0_real64, 1.0_real64])
    end subroutine test_adaptive_k_start_phase_ignores_tau

    !> Issue #217 (C8): a round over tau is discarded whole. Means [0..5], magnitudes
    !| [1, 1, 1, 1, 4, 1], k_start=1, k_step=2, k_max=5, tau=0.5. Point 1: round 1 (p2, p3) keeps
    !| S = 1; round 2 stages p4 (1) and p5 (4): S = 80/50 = 1.6, +60% -> TAU, and p4 is dropped
    !| with p5 -> [1,3]. Point 2: MAD 1, target 3 -> seed p4 (magnitude 1); round p3 (tie, lower)
    !| then p5: S = 60/30 = 2, +100% -> TAU -> [4,4], MAD 0. Point 3: target 3 -> seed p5 (x*=4,
    !| S=4); round p4, p6 -> S=2, committed; round p3, p2 -> S = 80/50 = 1.6, committed, 5 entries
    !| = k_max -> [2,6].
    subroutine test_adaptive_tau_stop_discards_round()
        integer(int32), parameter :: n_genes = 6
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1), magnitudes(n_genes)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64]
        magnitudes = [1.0_real64, 1.0_real64, 1.0_real64, 1.0_real64, 4.0_real64, 1.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(magnitudes(i_gene), 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 2_int32, 5_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=0.5_real64)
        call assert_adaptive_points("test_adaptive_tau_stop_discards_round", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 3.0_real64, 4.0_real64], &
                                    reshape([1, 3, 4, 4, 2, 6], [2, 3]), reshape([3, 1, 5], [1, 3]), &
                                    [STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX], &
                                    [1.0_real64, 1.0_real64, 1.6_real64], [1.0_real64, 0.0_real64, 1.0_real64])
    end subroutine test_adaptive_tau_stop_discards_round

    !> Issue #217 (C9): each round is judged against the previous round, not the k_start pool.
    !| Means [0..5], magnitudes [1, 1.5, 2, 3, 10, 10], k_start=1, k_step=1, k_max=6, tau=0.25.
    !| Point 1: S 1 -> 25/20 = 1.25 (+25%, exactly tau: committed, the test is strict `>`) -> 45/30
    !| = 1.5 (+20%) -> 75/40 = 1.875 (+25%) -> 175/50 = 3.5 (+87%) -> TAU, range [1,4] with S 1.875,
    !| +87.5% over the k_start pool: only the ratchet let it grow. Point 2: MAD of [0..3] = 1,
    !| target 4 -> seed p5 (x*=4); it grows left through every entry to k_max -> [1,6], S = 275/60.
    subroutine test_adaptive_tau_ratchets_against_previous_round()
        integer(int32), parameter :: n_genes = 6
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1), magnitudes(n_genes)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64]
        magnitudes = [1.0_real64, 1.5_real64, 2.0_real64, 3.0_real64, 10.0_real64, 10.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(magnitudes(i_gene), 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 6_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=0.25_real64)
        call assert_adaptive_points("test_adaptive_tau_ratchets_against_previous_round", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 4.0_real64], &
                                    reshape([1, 4, 1, 6], [2, 2]), reshape([4, 6], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX], &
                                    [1.875_real64, 275.0_real64/60.0_real64], [1.0_real64, 1.5_real64])
    end subroutine test_adaptive_tau_ratchets_against_previous_round

    !> Issue #217 (C10): the round that meets k_max is cut to `k_max - count` and still evaluated.
    !| Means [0..6], magnitude 1, k_start=1, k_step=3, k_max=5. Point 1: round 1 stages 3 (4
    !| entries), round 2 only min(3, 5-4) = 1 -> [1,5], K_MAX. Point 2: MAD of [0..4] = 1, target
    !| 5 -> seed p6; p5 (tie, lower), p7, p4, then the 1-entry round p3 -> [3,7], K_MAX.
    subroutine test_adaptive_partial_last_round_near_k_max()
        integer(int32), parameter :: n_genes = 7
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 3_int32, 5_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_partial_last_round_near_k_max", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 5.0_real64], &
                                    reshape([1, 5, 3, 7], [2, 2]), reshape([5, 5], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_K_MAX], [1.0_real64, 1.0_real64], &
                                    [1.0_real64, 1.0_real64])
    end subroutine test_adaptive_partial_last_round_near_k_max

    !> Issue #217 (C11a), RESIDUAL_CAP after a committed round. Means [0..3], magnitude 1 (10
    !| non-NaN residuals each), k_start=1, k_step=3, k_max=4, cap 25, tau 10. Point 1: the round
    !| stages p2 (20 <= 25) but not p3 (30 > 25), so it is cut at a whole entry; it is evaluated
    !| (S stays 1), committed, and growth stops with RESIDUAL_CAP -> [1,2]. Points 2, 3 likewise:
    !| seeds p3, p4 (target = last mean + 0.5) -> [2,3], [3,4].
    subroutine test_adaptive_cap_truncated_round_committed_then_stops()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 3_int32, 4_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=10.0_real64, &
                                       cap=25_int32)
        call assert_adaptive_points("test_adaptive_cap_truncated_round_committed_then_stops", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, [0.0_real64, 2.0_real64, 3.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4], [2, 3]), reshape([2, 2, 2], [1, 3]), &
                                    [(STAT_ADAPTIVE_STOP_RESIDUAL_CAP, i_gene=1, 3)], &
                                    [1.0_real64, 1.0_real64, 1.0_real64], [0.5_real64, 0.5_real64, 0.5_real64])
    end subroutine test_adaptive_cap_truncated_round_committed_then_stops

    !> Issue #217 (C11a): a round cut by the cap is still judged against tau. Means [0..3],
    !| magnitudes [1, 4, 1, 1], k_step=3, k_max=4, cap 25, tau 0.5.
    !| - x*=0: round cut to p2 (p3 would make 30): S = 50/20 = 2.5, +150% -> TAU, [1,1], MAD 0.
    !| - target 0 -> seed p2 (x*=1, S=4): round p1 (tie with p3, lower), p3 cut: S = 2.5, -37.5%,
    !|   committed, RESIDUAL_CAP -> [1,2].
    !| - target 1.5 -> seed p3 (x*=2): round p2 (tie, lower), p4 cut: S = 2.5, +150% -> TAU [3,3].
    !| - target 2 -> seed p4 (x*=3): round p3, p2 cut: S = 1, committed, RESIDUAL_CAP -> [3,4].
    subroutine test_adaptive_cap_truncated_round_rejected_by_tau()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1), magnitudes(n_genes)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        magnitudes = [1.0_real64, 4.0_real64, 1.0_real64, 1.0_real64]
        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(magnitudes(i_gene), 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 3_int32, 4_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=0.5_real64, &
                                       cap=25_int32)
        call assert_adaptive_points("test_adaptive_cap_truncated_round_rejected_by_tau", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 1.0_real64, 2.0_real64, 3.0_real64], &
                                    reshape([1, 1, 1, 2, 3, 3, 3, 4], [2, 4]), reshape([1, 2, 1, 2], [1, 4]), &
                                    [STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_RESIDUAL_CAP, STAT_ADAPTIVE_STOP_TAU, &
                                     STAT_ADAPTIVE_STOP_RESIDUAL_CAP], &
                                    [1.0_real64, 2.5_real64, 1.0_real64, 1.0_real64], &
                                    [0.0_real64, 0.5_real64, 0.0_real64, 0.5_real64])
    end subroutine test_adaptive_cap_truncated_round_rejected_by_tau

    !> Issue #217 (C11b): a round that cannot stage one entry under the cap stops at once, and the
    !| k_start phase itself is not capped. Means [0, 1, 2], magnitude 1:
    !| - k_start=1, cap 15: every first staged entry would make 20 > 15 -> [1,1], [2,2], [3,3], all
    !|   RESIDUAL_CAP, MAD 0 (targets fall on the next position).
    !| - k_start=2, cap 5: the k_start phase pools 20 residuals regardless -> [1,2], then target
    !|   1.5 -> seed p3 -> [2,3], both RESIDUAL_CAP.
    subroutine test_adaptive_cap_empty_round_stops()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, cap=15_int32)
        call assert_adaptive_points("test_adaptive_cap_empty_round_stops: k_start 1", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 1.0_real64, 2.0_real64], &
                                    reshape([1, 1, 2, 2, 3, 3], [2, 3]), reshape([1, 1, 1], [1, 3]), &
                                    [(STAT_ADAPTIVE_STOP_RESIDUAL_CAP, i_gene=1, 3)], &
                                    [1.0_real64, 1.0_real64, 1.0_real64], [0.0_real64, 0.0_real64, 0.0_real64])

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, cap=5_int32)
        call assert_adaptive_points("test_adaptive_cap_empty_round_stops: k_start phase uncapped", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, [0.0_real64, 2.0_real64], &
                                    reshape([1, 2, 2, 3], [2, 2]), reshape([2, 2], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_RESIDUAL_CAP, STAT_ADAPTIVE_STOP_RESIDUAL_CAP], &
                                    [1.0_real64, 1.0_real64], [0.5_real64, 0.5_real64])
    end subroutine test_adaptive_cap_empty_round_stops

    !> Issue #217 (C12): exhaustion, including a round cut short by the pool's end. Means [0..3],
    !| magnitude 1, k_start=1, k_step=2, k_max=10: round 1 stages p2, p3; round 2 finds only p4 and
    !| is committed with it; the next round has no frontier left -> one point [1,4], EXHAUSTED.
    subroutine test_adaptive_exhausted_after_partial_round()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 2_int32, 10_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_exhausted_after_partial_round", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64], reshape([1, 4], [2, 1]), &
                                    reshape([4], [1, 1]), [STAT_ADAPTIVE_STOP_EXHAUSTED], [1.0_real64], [1.0_real64])
    end subroutine test_adaptive_exhausted_after_partial_round

    !> Issue #217: when k_max is reached with the pool exhausted at the same time, K_MAX is
    !| reported. Means [0, 1, 2], k_start=1, k_step=2, k_max=3: one round takes p2, p3 -> [1,3].
    subroutine test_adaptive_k_max_takes_precedence_over_exhausted()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 2_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_k_max_takes_precedence_over_exhausted", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, [0.0_real64], &
                                    reshape([1, 3], [2, 1]), reshape([3], [1, 1]), [STAT_ADAPTIVE_STOP_K_MAX], &
                                    [1.0_real64], [1.0_real64])
    end subroutine test_adaptive_k_max_takes_precedence_over_exhausted

    !> Issue #217 (C13): S_old = 0 after the k_start phase skips the adaptive phase. Means [0..3],
    !| magnitudes [0, 0, 1, 1], k_start=2, k_step=1, k_max=4, tau default 0.1.
    !| - x*=0: [1,2], all 20 residuals 0 -> ZERO_DISPERSION, S 0 (p3 would otherwise be tested).
    !| - target 1.5 -> seed p3 (x*=2): k_start takes p2 (tie with p4, lower) -> S = 10/20 = 0.5;
    !|   round p4 -> 20/30, +33% -> TAU, [2,3].
    !| - target 2.5 -> seed p4 (x*=3): p3 (S 1), then rounds p2 (20/30), p1 (20/40 = 0.5), both
    !|   lowering S -> [1,4], K_MAX.
    subroutine test_adaptive_zero_dispersion_skips_adaptive_phase()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1), magnitudes(n_genes)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        magnitudes = [0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64]
        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(magnitudes(i_gene), 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 4_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, ERR_OK, "test_adaptive_zero_dispersion_skips_adaptive_phase: status")
        call assert_adaptive_points("test_adaptive_zero_dispersion_skips_adaptive_phase", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 2.0_real64, 3.0_real64], &
                                    reshape([1, 2, 2, 3, 1, 4], [2, 3]), reshape([2, 2, 4], [1, 3]), &
                                    [STAT_ADAPTIVE_STOP_ZERO_DISPERSION, STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX], &
                                    [0.0_real64, 0.5_real64, 0.5_real64], [0.5_real64, 0.5_real64, 1.0_real64])
    end subroutine test_adaptive_zero_dispersion_skips_adaptive_phase

    !> Issue #217 (C13c): fewer than 10 non-NaN residuals after the k_start phase. Means [0..3],
    !| k_start=2, k_step=1, k_max=2; non-NaN residuals per entry 5, 5, 4, 4 with magnitudes 1, 1,
    !| 2, 1. [1,2] pools exactly 10 (the threshold is summed over entries) -> proceeds, K_MAX.
    !| Target 1.5 -> seed p3: [2,3] pools 9 -> TOO_FEW_RESIDUALS, S = (5 + 8)/9 = 13/9. Target 2.5
    !| -> seed p4: [3,4] pools 8 -> TOO_FEW_RESIDUALS, S = 12/8 = 1.5. The construction completes;
    !| the status is TOO_FEW_RESIDUALS.
    subroutine test_adaptive_too_few_residuals_after_k_start()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64, 3.0_real64]
        residuals(:, 1, 1) = adaptive_residual_column(1.0_real64, 5_int32)
        residuals(:, 2, 1) = adaptive_residual_column(1.0_real64, 5_int32)
        residuals(:, 3, 1) = adaptive_residual_column(2.0_real64, 4_int32)
        residuals(:, 4, 1) = adaptive_residual_column(1.0_real64, 4_int32)

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS, &
                              "test_adaptive_too_few_residuals_after_k_start: status")
        call assert_adaptive_points("test_adaptive_too_few_residuals_after_k_start", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 2.0_real64, 3.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4], [2, 3]), reshape([2, 2, 2], [1, 3]), &
                                    [STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS, &
                                     STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS], &
                                    [1.0_real64, 13.0_real64/9.0_real64, 1.5_real64], [0.5_real64, 0.5_real64, 0.5_real64])
    end subroutine test_adaptive_too_few_residuals_after_k_start

    !> Issue #217: too few residuals is checked before zero dispersion. Means [0, 1, 2], k_start=1,
    !| k_max=2, tau 10; p1 has 9 residuals, all 0 -> TOO_FEW_RESIDUALS (not ZERO_DISPERSION), S 0.
    subroutine test_adaptive_too_few_residuals_precedes_zero_dispersion()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64]
        residuals(:, 1, 1) = adaptive_residual_column(0.0_real64, 9_int32)
        residuals(:, 2, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        residuals(:, 3, 1) = adaptive_residual_column(1.0_real64, 10_int32)

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=10.0_real64)
        call assert_true(n_points >= 1_int32, "test_adaptive_too_few_residuals_precedes_zero_dispersion: a point")
        call assert_equal_int(stops(1), STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS, &
                              "test_adaptive_too_few_residuals_precedes_zero_dispersion: stop reason")
        call assert_equal_real(dispersion(1), 0.0_real64, TOL, &
                               "test_adaptive_too_few_residuals_precedes_zero_dispersion: dispersion")
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS, &
                              "test_adaptive_too_few_residuals_precedes_zero_dispersion: status")
    end subroutine test_adaptive_too_few_residuals_precedes_zero_dispersion

    !> Issue #217: a neighborhood without a single non-NaN residual reports NaN dispersion. Means
    !| [0, 1], k_start=k_max=1; p1's residuals are all NaN -> [1,1], TOO_FEW_RESIDUALS, NaN; p2 has
    !| 10 -> [2,2], K_MAX (k_max already reached), S 1.
    subroutine test_adaptive_no_valid_residual_gives_nan_dispersion()
        integer(int32), parameter :: n_genes = 2
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status

        gene_means(:, 1) = [0.0_real64, 1.0_real64]
        residuals(:, 1, 1) = adaptive_residual_column(1.0_real64, 0_int32)
        residuals(:, 2, 1) = adaptive_residual_column(1.0_real64, 10_int32)

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 1_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(n_points, 2_int32, "test_adaptive_no_valid_residual_gives_nan_dispersion: n_points")
        call assert_equal_array_int(stops(1:2), [STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS, STAT_ADAPTIVE_STOP_K_MAX], 2_int32, &
                                    "test_adaptive_no_valid_residual_gives_nan_dispersion: stop reasons")
        call assert_true(ieee_is_nan(dispersion(1)), &
                         "test_adaptive_no_valid_residual_gives_nan_dispersion: NaN without a residual")
        call assert_equal_real(dispersion(2), 1.0_real64, TOL, &
                               "test_adaptive_no_valid_residual_gives_nan_dispersion: second dispersion")
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS, &
                              "test_adaptive_no_valid_residual_gives_nan_dispersion: status")
    end subroutine test_adaptive_no_valid_residual_gives_nan_dispersion

    !> Issue #217 (C15): a staged round with no non-NaN residual leaves S unchanged and commits, even
    !| at tau 0. Means [0, 1, 2]; p1 magnitude 1, p2 all NaN, p3 magnitude 2; k_start=1, k_step=1,
    !| k_max=3. x*=0: round p2 -> S 1 (+0%), committed; round p3 -> 30/20 = 1.5 -> TAU, [1,2].
    !| Target 1.5 -> seed p3 (x*=2, S 2): round p2 -> committed; round p1 -> 1.5, lower -> K_MAX
    !| [1,3].
    subroutine test_adaptive_all_nan_staged_round_commits()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64]
        residuals(:, 1, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        residuals(:, 2, 1) = adaptive_residual_column(1.0_real64, 0_int32)
        residuals(:, 3, 1) = adaptive_residual_column(2.0_real64, 10_int32)

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=0.0_real64)
        call assert_adaptive_points("test_adaptive_all_nan_staged_round_commits", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 2.0_real64], &
                                    reshape([1, 2, 1, 3], [2, 2]), reshape([2, 3], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_TAU, STAT_ADAPTIVE_STOP_K_MAX], [1.0_real64, 1.5_real64], &
                                    [0.5_real64, 1.0_real64])
    end subroutine test_adaptive_all_nan_staged_round_commits

    !> Issue #217 (C16): ties go to the lower mean, in growth and in seed placement.
    !| - Growth, means [0, 1, 3, 5, 7], k_start=k_max=2: x*=3 has p2 (1) and p4 (5) both at d 2
    !|   -> p2, range [2,3]; x*=5 likewise takes p3 -> [3,4]; x*=7 -> [4,5].
    !| - Seed, means [0, 2, 2.5, 3.5, 10]: point 1 [1,2], MAD 1, target 3 lies between p3 (2.5)
    !|   and p4 (3.5), both 0.5 away -> seed p3 (x*=2.5); then [2,3] (MAD 0.25, target 2.75 ->
    !|   p4), [3,4] (MAD 0.5, target 4 -> p5), [4,5].
    subroutine test_adaptive_ties_go_to_lower_mean_and_position()
        integer(int32), parameter :: n_genes = 5
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 3.0_real64, 5.0_real64, 7.0_real64]
        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_ties_go_to_lower_mean_and_position: growth", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 3.0_real64, 5.0_real64, 7.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4, 4, 5], [2, 4]), reshape([2, 2, 2, 2], [1, 4]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 4)], [(1.0_real64, i_gene=1, 4)], &
                                    [0.5_real64, 1.0_real64, 1.0_real64, 1.0_real64])

        gene_means(:, 1) = [0.0_real64, 2.0_real64, 2.5_real64, 3.5_real64, 10.0_real64]
        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_ties_go_to_lower_mean_and_position: seed", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 2.5_real64, 3.5_real64, 10.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4, 4, 5], [2, 4]), reshape([2, 2, 2, 2], [1, 4]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 4)], [(1.0_real64, i_gene=1, 4)], &
                                    [1.0_real64, 0.25_real64, 0.5_real64, 3.25_real64])
    end subroutine test_adaptive_ties_go_to_lower_mean_and_position

    !> Issue #217 (C17): a zero MAD still advances the seed. Means [1, 1, 1, 2], k_start=k_max=2:
    !| [1,2] has MAD 0, target 1 = p3's mean -> seed p3 (never back inside [1,2]); x*=1 at p3 takes
    !| p2 (d 0) -> [2,3], MAD 0, target 1 -> the first position after p3 is p4 -> [3,4].
    subroutine test_adaptive_zero_mad_still_progresses()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [1.0_real64, 1.0_real64, 1.0_real64, 2.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_zero_mad_still_progresses", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [1.0_real64, 1.0_real64, 2.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4], [2, 3]), reshape([2, 2, 2], [1, 3]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 3)], &
                                    [1.0_real64, 1.0_real64, 1.0_real64], [0.0_real64, 0.0_real64, 0.5_real64])
    end subroutine test_adaptive_zero_mad_still_progresses

    !> Issue #217 (C18): a target beyond the largest mean seeds the largest mean. Means [0, 10, 11],
    !| k_start=k_max=2: [1,2] has MAD 5, target 15 > 11 -> seed p3 (x*=11) -> [2,3], the end.
    subroutine test_adaptive_seed_beyond_largest_mean()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 10.0_real64, 11.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_seed_beyond_largest_mean", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 11.0_real64], &
                                    reshape([1, 2, 2, 3], [2, 2]), reshape([2, 2], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_K_MAX], [1.0_real64, 1.0_real64], &
                                    [5.0_real64, 0.5_real64])
    end subroutine test_adaptive_seed_beyond_largest_mean

    !> Issue #217 (C19): `mad_distance_factor`. Means [0..7], k_start=k_max=2, every MAD 0.5.
    !| - Factor 0: the target is the last mean itself, so every seed is the next position: seeds
    !|   p1, p3, p4, ..., p8, 7 points, ranges [1,2], [2,3], ..., [7,8] (x*=2 takes p2 by the tie).
    !| - Factor 4: targets last + 2 hit a mean exactly: seeds p1, p4, p6, p8 -> 4 points
    !|   [1,2], [3,4], [5,6], [7,8]; the nearer upper candidate wins here (d 0 against 1).
    subroutine test_adaptive_mad_distance_factor_zero_and_four()
        integer(int32), parameter :: n_genes = 8
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        do i_gene = 1, n_genes
            gene_means(i_gene, 1) = real(i_gene - 1, real64)
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, factor=0.0_real64)
        call assert_adaptive_points("test_adaptive_mad_distance_factor_zero_and_four: factor 0", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64, 7.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8], [2, 7]), &
                                    reshape([2, 2, 2, 2, 2, 2, 2], [1, 7]), [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 7)], &
                                    [(1.0_real64, i_gene=1, 7)], [(0.5_real64, i_gene=1, 7)])

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, factor=4.0_real64)
        call assert_adaptive_points("test_adaptive_mad_distance_factor_zero_and_four: factor 4", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 3.0_real64, 5.0_real64, 7.0_real64], &
                                    reshape([1, 2, 3, 4, 5, 6, 7, 8], [2, 4]), reshape([2, 2, 2, 2], [1, 4]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 4)], [(1.0_real64, i_gene=1, 4)], &
                                    [(0.5_real64, i_gene=1, 4)])
    end subroutine test_adaptive_mad_distance_factor_zero_and_four

    !> Issue #217 (C20): two studies, the second NaN-padded to G=3 and with 8 of 10 replicates.
    !| Study 1 means [0, 2, 4] (magnitude 1, 10 residuals); study 2 means [1, 3, NaN] (magnitude
    !| 1.5, 8 residuals; its padded gene all NaN). Flat entries 1..6 = s1g1..s1g3, s2g1..s2g3; the
    !| sorted pool is 0 (s1), 1 (s2), 2 (s1), 3 (s2), 4 (s1), with the NaN entry excluded
    !| (N_pool = 5). k_start=2, k_step=1, k_max=3, tau 10.
    !| - x*=0: p2, then the round p3 -> [1,3] = s1, s2, s1 -> counts [2, 1]; S = (10 + 12 + 10)/28
    !|   = 8/7; MAD of [0, 1, 2] = 1, target 3 -> seed p4.
    !| - x*=3: p3 (tie with p5, lower), round p5 -> [3,5] = s1, s2, s1 -> [2, 1], S 8/7; p5 is the
    !|   last non-NaN mean, so the construction ends.
    !| Counts add up to the range length (3), and max_n_neighbors is 2.
    subroutine test_adaptive_multi_study_decode_nan_padded_study()
        integer(int32), parameter :: n_genes = 3, n_studies = 2
        real(real64) :: gene_means(n_genes, n_studies), residuals(10, n_genes, n_studies)
        real(real64) :: x_star(n_genes*n_studies), dispersion(n_genes*n_studies), mads(n_genes*n_studies)
        integer(int32) :: ranges(2, n_genes*n_studies), n_per_point(n_studies, n_genes*n_studies)
        integer(int32) :: stops(n_genes*n_studies), n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 2.0_real64, 4.0_real64]
        gene_means(:, 2) = [1.0_real64, 3.0_real64, ieee_value(0.0_real64, ieee_quiet_nan)]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
            residuals(:, i_gene, 2) = adaptive_residual_column(1.5_real64, 8_int32)
        end do
        residuals(:, 3, 2) = adaptive_residual_column(1.5_real64, 0_int32)

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=10.0_real64)
        call assert_equal_int(status, ERR_OK, "test_adaptive_multi_study_decode_nan_padded_study: status")
        call assert_equal_int(max_nn, 2_int32, "test_adaptive_multi_study_decode_nan_padded_study: max_n_neighbors")
        call assert_adaptive_points("test_adaptive_multi_study_decode_nan_padded_study", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 3.0_real64], &
                                    reshape([1, 3, 3, 5], [2, 2]), reshape([2, 1, 2, 1], [2, 2]), &
                                    [STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_K_MAX], &
                                    [8.0_real64/7.0_real64, 8.0_real64/7.0_real64], [1.0_real64, 1.0_real64])
        call assert_equal_int(sum(n_per_point(:, 1)), ranges(2, 1) - ranges(1, 1) + 1_int32, &
                              "test_adaptive_multi_study_decode_nan_padded_study: counts partition the range")
    end subroutine test_adaptive_multi_study_decode_nan_padded_study

    !> Issue #217 (C21): 3 non-NaN pooled means cannot seed k_start = 4 -> TOO_FEW_MEANS, no
    !| reference point, max_n_neighbors 0.
    subroutine test_adaptive_too_few_means()
        integer(int32), parameter :: n_genes = 4
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64, ieee_value(0.0_real64, ieee_quiet_nan)]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 4_int32, 1_int32, 4_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS, "test_adaptive_too_few_means: status")
        call assert_equal_int(n_points, 0_int32, "test_adaptive_too_few_means: n_points")
        call assert_equal_int(max_nn, 0_int32, "test_adaptive_too_few_means: max_n_neighbors")
    end subroutine test_adaptive_too_few_means

    !> Issue #217 (C22): all pooled means NaN (N_pool = 0 < k_start = 1) -> TOO_FEW_MEANS.
    subroutine test_adaptive_all_means_nan()
        integer(int32), parameter :: n_genes = 2
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means = ieee_value(0.0_real64, ieee_quiet_nan)
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 1_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS, "test_adaptive_all_means_nan: status")
        call assert_equal_int(n_points, 0_int32, "test_adaptive_all_means_nan: n_points")
        call assert_equal_int(max_nn, 0_int32, "test_adaptive_all_means_nan: max_n_neighbors")
    end subroutine test_adaptive_all_means_nan

    !> Issue #217 (C23a): a neighborhood without any entry of one study, at the default
    !| min_study_neighbors 1. Study 1 means [0, 1, 2], study 2 [10, 11, 12], k_start=k_max=2:
    !| [1,2] (target 1.5 -> p3), [2,3] (both study 1; target 2.5 -> p4 = 10), [4,5] (p5 at d 1
    !| beats p3 at d 8), [5,6]. Counts [2,0], [2,0], [0,2], [0,2] -> EMPTY_STUDY_NEIGHBORHOOD, and
    !| the construction still completes.
    subroutine test_adaptive_empty_study_neighborhood_min_one()
        integer(int32), parameter :: n_genes = 3, n_studies = 2
        real(real64) :: gene_means(n_genes, n_studies), residuals(10, n_genes, n_studies)
        real(real64) :: x_star(n_genes*n_studies), dispersion(n_genes*n_studies), mads(n_genes*n_studies)
        integer(int32) :: ranges(2, n_genes*n_studies), n_per_point(n_studies, n_genes*n_studies)
        integer(int32) :: stops(n_genes*n_studies), n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64]
        gene_means(:, 2) = [10.0_real64, 11.0_real64, 12.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
            residuals(:, i_gene, 2) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD, &
                              "test_adaptive_empty_study_neighborhood_min_one: status")
        call assert_adaptive_points("test_adaptive_empty_study_neighborhood_min_one", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 2.0_real64, 10.0_real64, 12.0_real64], &
                                    reshape([1, 2, 2, 3, 4, 5, 5, 6], [2, 4]), reshape([2, 0, 2, 0, 0, 2, 0, 2], [2, 4]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 4)], [(1.0_real64, i_gene=1, 4)], &
                                    [(0.5_real64, i_gene=1, 4)])
    end subroutine test_adaptive_empty_study_neighborhood_min_one

    !> Issue #217 (C23b): `min_study_neighbors`. Interleaved studies, means [0, 2, 4] and [1, 3, 5],
    !| k_start=k_max=3: [1,3] (0, 1, 2 -> counts [2,1]), MAD 1, target 3 -> p4; [3,5] (3, then 2
    !| by the tie, then 4 -> [2,1]); target 5 -> p6; [4,6] -> [1,2]. Every study has at least 1
    !| entry everywhere (status OK at min 1) but only 1 in each neighborhood's minority study
    !| (EMPTY_STUDY_NEIGHBORHOOD at min 2); the neighborhoods themselves do not change.
    subroutine test_adaptive_empty_study_neighborhood_min_two()
        integer(int32), parameter :: n_genes = 3, n_studies = 2
        real(real64) :: gene_means(n_genes, n_studies), residuals(10, n_genes, n_studies)
        real(real64) :: x_star(n_genes*n_studies), dispersion(n_genes*n_studies), mads(n_genes*n_studies)
        integer(int32) :: ranges(2, n_genes*n_studies), n_per_point(n_studies, n_genes*n_studies)
        integer(int32) :: stops(n_genes*n_studies), n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 2.0_real64, 4.0_real64]
        gene_means(:, 2) = [1.0_real64, 3.0_real64, 5.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
            residuals(:, i_gene, 2) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 3_int32, 1_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, min_study=1_int32)
        call assert_equal_int(status, ERR_OK, "test_adaptive_empty_study_neighborhood_min_two: min 1 OK")
        call assert_adaptive_points("test_adaptive_empty_study_neighborhood_min_two: min 1", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, [0.0_real64, 3.0_real64, 5.0_real64], &
                                    reshape([1, 3, 3, 5, 4, 6], [2, 3]), reshape([2, 1, 2, 1, 1, 2], [2, 3]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 3)], [(1.0_real64, i_gene=1, 3)], &
                                    [(1.0_real64, i_gene=1, 3)])

        call run_adaptive_construction(gene_means, residuals, 3_int32, 1_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, min_study=2_int32)
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD, &
                              "test_adaptive_empty_study_neighborhood_min_two: min 2 fails")
        call assert_adaptive_points("test_adaptive_empty_study_neighborhood_min_two: min 2", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, [0.0_real64, 3.0_real64, 5.0_real64], &
                                    reshape([1, 3, 3, 5, 4, 6], [2, 3]), reshape([2, 1, 2, 1, 1, 2], [2, 3]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 3)], [(1.0_real64, i_gene=1, 3)], &
                                    [(1.0_real64, i_gene=1, 3)])
    end subroutine test_adaptive_empty_study_neighborhood_min_two

    !> Issue #217 (C24): max_n_neighbors is the maximum over every point and study, here found only
    !| at point 2, study 2. Study 1 means [39, 22, 37, 8], study 2 [26, 18, 33, 17]; sorted
    !| 8a 17b 18b 22a 26b 33b 37a 39a. k_start=3, k_step=1, k_max=4, tau 10.
    !| - x*=8: 17, 18, round 22 -> [1,4], counts [2,2]; MAD of [8,17,18,22] = 2.5 (median 17.5,
    !|   deviations 0.5, 0.5, 4.5, 9.5), target 24.5 -> seed p5.
    !| - x*=26: 22 (d 4), 33 (d 7 < 8), round 18 (d 8 < 11) -> [3,6] = 18b 22a 26b 33b -> [1,3];
    !|   MAD of [18,22,26,33] = 4 (median 24, deviations 2, 2, 6, 9), target 37 -> seed p7.
    !| - x*=37: 39, 33, round 26 -> [5,8] = 26b 33b 37a 39a -> [2,2]; the end.
    subroutine test_adaptive_max_n_neighbors_later_point_and_study()
        integer(int32), parameter :: n_genes = 4, n_studies = 2
        real(real64) :: gene_means(n_genes, n_studies), residuals(10, n_genes, n_studies)
        real(real64) :: x_star(n_genes*n_studies), dispersion(n_genes*n_studies), mads(n_genes*n_studies)
        integer(int32) :: ranges(2, n_genes*n_studies), n_per_point(n_studies, n_genes*n_studies)
        integer(int32) :: stops(n_genes*n_studies), n_points, max_nn, status, i_gene

        gene_means(:, 1) = [39.0_real64, 22.0_real64, 37.0_real64, 8.0_real64]
        gene_means(:, 2) = [26.0_real64, 18.0_real64, 33.0_real64, 17.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
            residuals(:, i_gene, 2) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 3_int32, 1_int32, 4_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=10.0_real64)
        call assert_equal_int(status, ERR_OK, "test_adaptive_max_n_neighbors_later_point_and_study: status")
        call assert_equal_int(max_nn, 3_int32, "test_adaptive_max_n_neighbors_later_point_and_study: max_n_neighbors")
        call assert_adaptive_points("test_adaptive_max_n_neighbors_later_point_and_study", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [8.0_real64, 26.0_real64, 37.0_real64], &
                                    reshape([1, 4, 3, 6, 5, 8], [2, 3]), reshape([2, 2, 1, 3, 2, 2], [2, 3]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 3)], [(1.0_real64, i_gene=1, 3)], &
                                    [2.5_real64, 4.0_real64, 3.0_real64])
    end subroutine test_adaptive_max_n_neighbors_later_point_and_study

    !> Issue #217: the construction status has a fixed priority, TOO_FEW_RESIDUALS over
    !| EMPTY_STUDY_NEIGHBORHOOD, even when the empty study occurs at an earlier point. Study 1
    !| means [0, 1, 5] (10 residuals each), study 2 [10, 11, 12] (4 residuals each), k_start=k_max=2:
    !| [1,2] and [2,3] have no study-2 entry (EMPTY at points 1 and 2); [4,5] and [5,6] pool 8 < 10
    !| residuals (TOO_FEW_RESIDUALS at points 3 and 4) -> status TOO_FEW_RESIDUALS.
    subroutine test_adaptive_status_too_few_residuals_beats_empty_study()
        integer(int32), parameter :: n_genes = 3, n_studies = 2
        real(real64) :: gene_means(n_genes, n_studies), residuals(10, n_genes, n_studies)
        real(real64) :: x_star(n_genes*n_studies), dispersion(n_genes*n_studies), mads(n_genes*n_studies)
        integer(int32) :: ranges(2, n_genes*n_studies), n_per_point(n_studies, n_genes*n_studies)
        integer(int32) :: stops(n_genes*n_studies), n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 5.0_real64]
        gene_means(:, 2) = [10.0_real64, 11.0_real64, 12.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
            residuals(:, i_gene, 2) = adaptive_residual_column(1.0_real64, 4_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS, &
                              "test_adaptive_status_too_few_residuals_beats_empty_study: status")
        call assert_adaptive_points("test_adaptive_status_too_few_residuals_beats_empty_study", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 5.0_real64, 10.0_real64, 12.0_real64], &
                                    reshape([1, 2, 2, 3, 4, 5, 5, 6], [2, 4]), reshape([2, 0, 2, 0, 0, 2, 0, 2], [2, 4]), &
                                    [STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_K_MAX, STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS, &
                                     STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS], [(1.0_real64, i_gene=1, 4)], &
                                    [0.5_real64, 2.0_real64, 0.5_real64, 0.5_real64])
    end subroutine test_adaptive_status_too_few_residuals_beats_empty_study

    !> Issue #217 (C26): NaN residuals count neither toward S nor toward the cap. Means [0, 1, 2];
    !| p1 and p3 have 10 residuals of magnitude 1, p2 only 5 (magnitude 2) and 5 NaN. k_start=1,
    !| k_step=2, k_max=3, cap 15, tau 10. x*=0: p2 brings the pool to 15 <= 15 (it would be 20 if
    !| its NaN slots counted, and the round would be empty); p3 would make 25 -> cut, committed,
    !| RESIDUAL_CAP, [1,2], S = (10 + 10)/15 = 4/3 (it would be 1 with the NaN slots in the
    !| denominator). Target 1.5 -> seed p3: p2 (15), p1 cut -> [2,3], S 4/3.
    subroutine test_adaptive_nan_residuals_excluded_from_s_and_cap()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 2.0_real64]
        residuals(:, 1, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        residuals(:, 2, 1) = adaptive_residual_column(2.0_real64, 5_int32)
        residuals(:, 3, 1) = adaptive_residual_column(1.0_real64, 10_int32)

        call run_adaptive_construction(gene_means, residuals, 1_int32, 2_int32, 3_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, tau=10.0_real64, &
                                       cap=15_int32)
        call assert_adaptive_points("test_adaptive_nan_residuals_excluded_from_s_and_cap", n_points, x_star, &
                                    ranges, n_per_point, stops, dispersion, mads, [0.0_real64, 2.0_real64], &
                                    reshape([1, 2, 2, 3], [2, 2]), reshape([2, 2], [1, 2]), &
                                    [STAT_ADAPTIVE_STOP_RESIDUAL_CAP, STAT_ADAPTIVE_STOP_RESIDUAL_CAP], &
                                    [4.0_real64/3.0_real64, 4.0_real64/3.0_real64], [0.5_real64, 0.5_real64])
    end subroutine test_adaptive_nan_residuals_excluded_from_s_and_cap

    !> Issue #217 (C25): the generated wrapper's validation, one rejected argument per call, each
    !| blamed by its position: k_start 0 (6), k_step 0 (7), k_max < k_start (8), tau < 0 (18),
    !| mad_distance_factor < 0 (19), max_pooled_residuals < 0 (20), min_study_neighbors 0 (21),
    !| an infinite mean (4) and an infinite residual (5); NaN means and residuals are accepted.
    subroutine test_adaptive_wrapper_validation()
        integer(int32), parameter :: n_genes = 3
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1), bad_means(n_genes, 1)
        real(real64) :: bad_residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, ierr, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, ieee_value(0.0_real64, ieee_quiet_nan)]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 9_int32)
        end do
        bad_means = gene_means
        bad_means(1, 1) = ieee_value(0.0_real64, ieee_positive_inf)
        bad_residuals = residuals
        bad_residuals(1, 1, 1) = ieee_value(0.0_real64, ieee_negative_inf)

        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_adaptive_wrapper_validation: NaN accepted")

        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 0_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: k_start 0", arg_pos=6_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 1_int32, 0_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: k_step 0", arg_pos=7_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 2_int32, 1_int32, &
                                              1_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: k_max < k_start", arg_pos=8_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, tau=-0.1_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: tau < 0", arg_pos=18_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, mad_distance_factor=-1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: factor < 0", arg_pos=19_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, max_pooled_residuals=-1_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: cap < 0", arg_pos=20_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, min_study_neighbors=0_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_adaptive_wrapper_validation: min_study 0", arg_pos=21_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, bad_means, residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_adaptive_wrapper_validation: infinite mean", arg_pos=4_int32)
        call construct_adaptive_neighborhoods(1_int32, n_genes, 10_int32, gene_means, bad_residuals, 1_int32, 1_int32, &
                                              2_int32, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_adaptive_wrapper_validation: infinite residual", arg_pos=5_int32)
    end subroutine test_adaptive_wrapper_validation

    !> Issue #217: the precondition that makes an undefined dispersion unreachable in the adaptive
    !| phase (the dropped plan test C14). That phase only runs with at least
    !| ADAPTIVE_MIN_VALID_RESIDUALS non-NaN residuals, so S_old has a positive denominator as long
    !| as the constant is at least 1; a retuning to 0 fails here instead of letting a 0/0 through.
    subroutine test_adaptive_min_valid_residuals_positive()
        call assert_true(ADAPTIVE_MIN_VALID_RESIDUALS >= 1_int32, &
                         "test_adaptive_min_valid_residuals_positive: ADAPTIVE_MIN_VALID_RESIDUALS >= 1")
        call assert_equal_int(ADAPTIVE_MIN_VALID_RESIDUALS, 10_int32, &
                              "test_adaptive_min_valid_residuals_positive: Aaron's literal 10")
    end subroutine test_adaptive_min_valid_residuals_positive

    !> Issue #217, regression (found by the random cross-check against the Python reference): when
    !| the lower candidate wins the seed choice and several positions share its mean, the seed is
    !| the first of them, the lowest position at that distance. Means [0, 1, 1.25, 3, 3, 3, 10],
    !| k_start=k_max=2, factor 4.5: [1,2] has MAD 0.5, target 1 + 2.25 = 3.25; the first mean >=
    !| 3.25 after p2 is p7 (10, d 6.75), the lower candidate 3 (d 0.25) wins, and its run is p4..p6
    !| -> seed p4, so point 2 is [4,5] (p5 at d 0 beats p3 at d 1.75). Taking the run's last
    !| position p6 instead would give [5,6]. Then MAD 0, target 3 -> p6 -> [5,6]; target 3 -> p7
    !| -> [6,7], MAD of [3, 10] = 3.5.
    subroutine test_adaptive_seed_tie_run_takes_first_position()
        integer(int32), parameter :: n_genes = 7
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 1.0_real64, 1.25_real64, 3.0_real64, 3.0_real64, 3.0_real64, 10.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status, factor=4.5_real64)
        call assert_adaptive_points("test_adaptive_seed_tie_run_takes_first_position", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 3.0_real64, 3.0_real64, 10.0_real64], &
                                    reshape([1, 2, 4, 5, 5, 6, 6, 7], [2, 4]), reshape([2, 2, 2, 2], [1, 4]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 4)], [(1.0_real64, i_gene=1, 4)], &
                                    [0.5_real64, 0.0_real64, 0.0_real64, 3.5_real64])
    end subroutine test_adaptive_seed_tie_run_takes_first_position

    !> Issue #217, regression (compliance review): a target beyond the largest mean seeds the first
    !| position of the largest mean's run, like every other seed branch. Means [0, 4, 5, 5, 5],
    !| k_start=k_max=2: [1,2] has MAD 2, target 4 + 2 = 6 > 5; the run of 5 after p2 is p3..p5 ->
    !| seed p3 (x*=5), which takes p4 (d 0) over p2 (d 1) -> [3,4]; MAD 0, target 5 -> the first
    !| position after p4 is p5 -> [4,5]. Seeding the run's last position p5 instead would give
    !| [1,2], [4,5] and leave p3 in no neighborhood.
    subroutine test_adaptive_seed_beyond_tie_run_takes_first()
        integer(int32), parameter :: n_genes = 5
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [0.0_real64, 4.0_real64, 5.0_real64, 5.0_real64, 5.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 2_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_adaptive_points("test_adaptive_seed_beyond_tie_run_takes_first", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, [0.0_real64, 5.0_real64, 5.0_real64], &
                                    reshape([1, 2, 3, 4, 4, 5], [2, 3]), reshape([2, 2, 2], [1, 3]), &
                                    [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 3)], [(1.0_real64, i_gene=1, 3)], &
                                    [2.0_real64, 0.0_real64, 0.0_real64])
    end subroutine test_adaptive_seed_beyond_tie_run_takes_first

    !> E1: fixture A, CI-overlap mode (run_adaptive_search's default), gates relaxed (`min_residuals_per_bin = 0`). As in
    !| test_param_search_finds_plateau_mid_grid: candidate 1's [0,0] interval against the initial
    !| [-1,-1] best overlaps nothing and becomes the best; candidate 2's [0,0] then overlaps it by
    !| 1.0 >= 0.9 in both studies, so the search stops at candidate 2 = (16, 4, 64) with 91 points,
    !| never trying candidates 3 and 4.
    subroutine test_adaptive_search_ci_plateau_mid_sequence()
        character(len=*), parameter :: name = "test_adaptive_search_ci_plateau_mid_sequence: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"plateau established")
        call assert_adaptive_selection(out, [16_int32, 4_int32, 64_int32], 91_int32, [71_int32, 91_int32], &
                                       [ERR_OK, ERR_OK], name)
        call assert_equal_int(out%n_admissible, 2_int32, name//"two admissible candidates")
        call assert_equal_array_int(out%trace_k_start(1:2), [20_int32, 16_int32], 2_int32, name//"trace_k_start")
        call assert_equal_array_int(out%trace_k_step(1:2), [5_int32, 4_int32], 2_int32, name//"trace_k_step")
        call assert_equal_array_int(out%trace_k_max(1:2), [80_int32, 64_int32], 2_int32, name//"trace_k_max")
        call assert_equal_array_int(out%trace_n_points(1:2), [71_int32, 91_int32], 2_int32, name//"trace_n_points")
        call assert_equal_array_real(out%trace_jsd(:, 1:2), reshape([0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], &
                                                                    [2, 2]), 4_int32, 0.0_real64, name//"trace JSD 0")
        call assert_equal_array_real(out%trace_delta(:, 1), [-1.0_real64, -1.0_real64], 2_int32, 0.0_real64, &
                                     name//"no delta at the first admissible candidate")
        call assert_equal_array_real(out%trace_delta(:, 2), [0.0_real64, 0.0_real64], 2_int32, 0.0_real64, &
                                     name//"delta 0 at the second")
        call assert_equal_array_real(out%ci, reshape([0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], [2, 2]), &
                                     4_int32, 0.0_real64, name//"selected CI is [0,0], not the -1 sentinel")
    end subroutine test_adaptive_search_ci_plateau_mid_sequence

    !> E2: fixture A, `MODE_PLATEAU_EFFECT_SIZE`: every transition has delta 0 < 0.05/0.10, so the
    !| second consecutive qualifying transition (candidate 2 -> 3) plateaus at candidate 3 =
    !| (12, 3, 48) with 125 points, and the override returns that candidate and its [0,0] interval.
    subroutine test_adaptive_search_effect_size_plateau()
        character(len=*), parameter :: name = "test_adaptive_search_effect_size_plateau: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_EFFECT_SIZE)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"plateau established")
        call assert_adaptive_selection(out, [12_int32, 3_int32, 48_int32], 125_int32, [71_int32, 91_int32, 125_int32], &
                                       [ERR_OK, ERR_OK, &
                                        ERR_OK], name)
        call assert_equal_int(out%n_admissible, 3_int32, name//"three admissible candidates")
        call assert_equal_array_real(out%ci, reshape([0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], [2, 2]), &
                                     4_int32, 0.0_real64, name//"selected CI is the triggering candidate's [0,0]")
    end subroutine test_adaptive_search_effect_size_plateau

    !> E3: fixture A, `MODE_PLATEAU_BOTH`: CI overlap plateaus at candidate 2, before effect size
    !| (candidate 3, see E2), so the earlier trigger governs, exactly as in the fixed-k search.
    subroutine test_adaptive_search_both_mode_uses_earlier_trigger()
        character(len=*), parameter :: name = "test_adaptive_search_both_mode_uses_earlier_trigger: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_BOTH)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"plateau established")
        call assert_adaptive_selection(out, [16_int32, 4_int32, 64_int32], 91_int32, [71_int32, 91_int32], &
                                       [ERR_OK, ERR_OK], name)
    end subroutine test_adaptive_search_both_mode_uses_earlier_trigger

    !> E4a: no-plateau smallest-uncertainty fallback under `MODE_PLATEAU_CI_OVERLAP`.
    subroutine test_adaptive_search_no_plateau_ci_smallest_uncertainty()
        call check_adaptive_no_plateau_fallback(MODE_PLATEAU_CI_OVERLAP, &
                                                "test_adaptive_search_no_plateau_ci_smallest_uncertainty: ")
    end subroutine test_adaptive_search_no_plateau_ci_smallest_uncertainty

    !> E4b: no-plateau smallest-uncertainty fallback under `MODE_PLATEAU_EFFECT_SIZE`.
    subroutine test_adaptive_search_no_plateau_effect_smallest_uncertainty()
        call check_adaptive_no_plateau_fallback(MODE_PLATEAU_EFFECT_SIZE, &
                                                "test_adaptive_search_no_plateau_effect_smallest_uncertainty: ")
    end subroutine test_adaptive_search_no_plateau_effect_smallest_uncertainty

    !> E4c: no-plateau smallest-uncertainty fallback under `MODE_PLATEAU_BOTH`.
    subroutine test_adaptive_search_no_plateau_both_smallest_uncertainty()
        call check_adaptive_no_plateau_fallback(MODE_PLATEAU_BOTH, &
                                                "test_adaptive_search_no_plateau_both_smallest_uncertainty: ")
    end subroutine test_adaptive_search_no_plateau_both_smallest_uncertainty

    !> E5: fixture A with `min_neighbor_overlap = 0.5`: every candidate's consecutive overlap is
    !| at most 0.4 (see the section comment), so every one fails the first gate and the result is
    !| candidate 1 with 71 points.
    subroutine test_adaptive_search_nothing_admissible_falls_back_to_first()
        character(len=*), parameter :: name = "test_adaptive_search_nothing_admissible_falls_back_to_first: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 min_neighbor_overlap=0.5_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_adaptive_nothing_admissible(out, [71_int32, 91_int32, 125_int32, 166_int32], &
                                                STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED, name)
    end subroutine test_adaptive_search_nothing_admissible_falls_back_to_first

    !> E6: G = 10, S = 1, R = 1, means 1..10, residuals 0: N = 10 gives the single candidate
    !| (10, 3, 40) (k_start_1 = max(10, ceiling(0.2)) = 10, then floor(8) < 10). Its one
    !| neighborhood takes all 10 entries (10 residuals, zero dispersion) and passes both relaxed
    !| gates. A single candidate bypasses the plateau machinery: plateau established, its knobs,
    !| 1 point, the [0,0] interval.
    subroutine test_adaptive_search_single_candidate_bypasses_plateau()
        character(len=*), parameter :: name = "test_adaptive_search_single_candidate_bypasses_plateau: "
        real(real64) :: gene_means(10, 1), residuals(1, 10, 1)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, candidates(3, MAX_CANDIDATE_PAIRS), n_candidates

        call generate_adaptive_js_comp_test_candidates(10_int32, 1_int32, candidates, n_candidates)
        call assert_equal_int(n_candidates, 1_int32, name//"the sequence has exactly one candidate")

        call build_adaptive_search_fixture(10_int32, 1_int32, 1_int32, .false._c_bool, 10_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"single admissible candidate counts as established")
        call assert_equal_array_int([out%k_start, out%k_step, out%k_max, out%n_points], [10_int32, 3_int32, 40_int32, 1_int32], &
                                    4_int32, name//"knobs and point count")
        call assert_equal_int(out%n_tried, 1_int32, name//"one candidate tried")
        call assert_equal_int(out%cand_status(1), ERR_OK, name//"evaluated")
        call assert_equal_int(out%n_admissible, 1_int32, name//"one admissible")
        call assert_equal_int(out%n_bins(1), out%trace_n_bins(1, 1), name//"bins from the trace")
        call assert_equal_array_real(out%ci(:, 1), [0.0_real64, 0.0_real64], 2_int32, 0.0_real64, name//"CI [0,0]")
    end subroutine test_adaptive_search_single_candidate_bypasses_plateau

    !> E6b: the E6 data with the default `min_residuals_per_bin = 10`. All 10 residuals are 0, so the
    !| point's range is degenerate and every residual lands in bin 1: even `m_min = 3` bins leave
    !| bins 2 and 3 empty and the consensus-pmf gate fails. The single rejected candidate is
    !| therefore not a plateau: the search takes its no-admissible fallback, which returns that
    !| same candidate with `m_min` bins, a zero range, the -1 interval and `plateau_established`
    !| false.
    subroutine test_adaptive_search_single_rejected_candidate_m_min()
        character(len=*), parameter :: name = "test_adaptive_search_single_rejected_candidate_m_min: "
        real(real64) :: gene_means(10, 1), residuals(1, 10, 1)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, candidates(3, MAX_CANDIDATE_PAIRS), n_candidates

        call generate_adaptive_js_comp_test_candidates(10_int32, 1_int32, candidates, n_candidates)
        call assert_equal_int(n_candidates, 1_int32, name//"the sequence has exactly one candidate")

        call build_adaptive_search_fixture(10_int32, 1_int32, 1_int32, .false._c_bool, 10_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(out%plateau, name//"a single rejected candidate is not established")
        call assert_equal_array_int([out%k_start, out%k_step, out%k_max, out%n_points], [10_int32, 3_int32, 40_int32, 1_int32], &
                                    4_int32, name//"knobs and point count")
        call assert_equal_int(out%cand_status(1), STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED, name//"min-count failed")
        call assert_equal_int(out%n_admissible, 0_int32, name//"nothing admissible")
        call assert_equal_int(out%n_bins(1), 3_int32, name//"m_min bins")
        call assert_equal_array_real([out%range_low(1), out%range_high(1)], [0.0_real64, 0.0_real64], 2_int32, 0.0_real64, &
                                     name//"zero range")
        call assert_equal_array_real(out%ci(:, 1), [-1.0_real64, -1.0_real64], 2_int32, 0.0_real64, name//"CI -1")
    end subroutine test_adaptive_search_single_rejected_candidate_m_min

    !> E7a1: only genes 1..7 of each study have a mean (14 pooled means), residuals 0. Candidates 1
    !| and 2 (k_start 20, 16 > 14) fail with too few means and 0 points. Candidate 3 (k = 12) builds
    !| [1,12] and, from the target 6.5 + 1.5 = 8 (position 15, beyond the pool, so the largest mean,
    !| position 14), [3,14]: 2 points. Candidate 4 (k = 10) builds [1,10] and, from the target
    !| 5.5 + 1.25 = 6.75 (position 12), [5,14]: 2 points. Both are admissible, so CI overlap
    !| plateaus at candidate 4, as in E1.
    subroutine test_adaptive_search_status_too_few_means()
        character(len=*), parameter :: name = "test_adaptive_search_status_too_few_means: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 7_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"plateau established")
        call assert_adaptive_selection(out, [10_int32, 3_int32, 40_int32], 2_int32, [0_int32, 0_int32, 2_int32, 2_int32], &
                                       [STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED, STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED, &
                                        ERR_OK, ERR_OK], name)
        call assert_equal_array_int(out%trace_k_start(1:2), [12_int32, 10_int32], 2_int32, &
                                    name//"only the admissible candidates are traced")
    end subroutine test_adaptive_search_status_too_few_means

    !> E7a2: fixture A with every residual NaN. Each neighborhood's k_start entries hold 0 < 10 valid
    !| residuals, so it stops there and every construction reports too few residuals; the
    !| neighborhoods are the zero-dispersion ones of fixture A (71/91/125/166 points), and nothing is
    !| admissible.
    subroutine test_adaptive_search_status_too_few_residuals()
        character(len=*), parameter :: name = "test_adaptive_search_status_too_few_residuals: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        residuals = ieee_value(0.0_real64, ieee_quiet_nan)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_adaptive_nothing_admissible(out, [71_int32, 91_int32, 125_int32, 166_int32], &
                                                STAT_ADAPTIVE_CANDIDATE_CONSTRUCTION_FAILED, name)
    end subroutine test_adaptive_search_status_too_few_residuals

    !> E7a3: fixture A with `min_study_neighbors = 7`: each study has k/2 entries per neighborhood,
    !| 10 / 8 / 6 / 5, so candidates 3 and 4 report an empty study neighborhood. Effect size with 3
    !| required transitions never plateaus on the single transition available, so all four are
    !| tried; the smallest-uncertainty fallback picks candidate 1 (both intervals are [0,0], and
    !| only a strictly smaller width replaces the first).
    subroutine test_adaptive_search_status_empty_study()
        character(len=*), parameter :: name = "test_adaptive_search_status_empty_study: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_EFFECT_SIZE, delta_min_consecutive_transitions=3_int32, &
                                 min_study_neighbors=7_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(out%plateau, name//"no plateau")
        call assert_adaptive_selection(out, [20_int32, 5_int32, 80_int32], 71_int32, &
                                       [71_int32, 91_int32, 125_int32, 166_int32], &
                                       [ERR_OK, ERR_OK, &
                                        STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY, STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY], name)
        call assert_equal_array_real(out%ci, reshape([0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], [2, 2]), &
                                     4_int32, 0.0_real64, name//"a real [0,0] interval")
    end subroutine test_adaptive_search_status_empty_study

    !> E7b: fixture A with `max_n_points_candidate = 100`: candidates 3 and 4 emerge with 125 and
    !| 166 > 100 points and are rejected with the capacity status (their point counts still logged);
    !| otherwise as the empty-study test above.
    subroutine test_adaptive_search_status_capacity_exceeded()
        character(len=*), parameter :: name = "test_adaptive_search_status_capacity_exceeded: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, capacity=100_int32, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_EFFECT_SIZE, delta_min_consecutive_transitions=3_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(out%plateau, name//"no plateau")
        call assert_adaptive_selection(out, [20_int32, 5_int32, 80_int32], 71_int32, &
                                       [71_int32, 91_int32, 125_int32, 166_int32], &
                                       [ERR_OK, ERR_OK, &
                                        STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED, STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED], name)
    end subroutine test_adaptive_search_status_capacity_exceeded

    !> E7c: fixture A with `min_neighbor_overlap = 0.35`: the overlaps 0.300, 0.3125, 0.333 of
    !| candidates 1-3 fail, candidate 4's 0.400 passes (the section comment derives them), so the
    !| single admissible candidate 4 is the smallest-uncertainty fallback.
    subroutine test_adaptive_search_status_overlap_failed()
        character(len=*), parameter :: name = "test_adaptive_search_status_overlap_failed: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 min_neighbor_overlap=0.35_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(out%plateau, name//"no plateau from one admissible candidate")
        call assert_adaptive_selection(out, [10_int32, 3_int32, 40_int32], 166_int32, &
                                       [71_int32, 91_int32, 125_int32, 166_int32], &
                                       [STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED, STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED, &
                                        STAT_ADAPTIVE_CANDIDATE_OVERLAP_FAILED, ERR_OK], name)
        call assert_equal_int(out%n_admissible, 1_int32, name//"one admissible")
    end subroutine test_adaptive_search_status_overlap_failed

    !> E7d: fixture A with the default `min_residuals_per_bin = 10`: every residual is 0, so every
    !| point's range is degenerate, all mass lands in bin 1, and even `m_min = 3` bins leave bins 2
    !| and 3 of the consensus pmf empty; every candidate fails the second gate.
    subroutine test_adaptive_search_status_min_count_failed()
        character(len=*), parameter :: name = "test_adaptive_search_status_min_count_failed: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_adaptive_nothing_admissible(out, [71_int32, 91_int32, 125_int32, 166_int32], &
                                                STAT_ADAPTIVE_CANDIDATE_MIN_COUNT_FAILED, name)
    end subroutine test_adaptive_search_status_min_count_failed

    !> E8: fixture B, effect size with loose thresholds (10): the first two transitions qualify,
    !| so the search plateaus at candidate 3 through the effect-size override. The returned
    !| per-point bins and ranges must be exactly candidate 3's trace column, which the override's
    !| own snapshot provides; the bins must also genuinely vary (non-trivial occupancy search).
    subroutine test_adaptive_search_final_bins_match_selected_trace()
        character(len=*), parameter :: name = "test_adaptive_search_final_bins_match_selected_trace: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, t, n_pts

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=10.0_real64, delta_max_threshold=10.0_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"plateau established")
        call assert_adaptive_selection(out, [12_int32, 3_int32, 48_int32], 29_int32, [17_int32, 21_int32, 29_int32], &
                                       [ERR_OK, ERR_OK, &
                                        ERR_OK], name)
        t = selected_trace_column(out)
        call assert_equal_int(t, 3_int32, name//"selected trace column")
        n_pts = out%n_points
        call assert_equal_array_int(out%n_bins(1:n_pts), out%trace_n_bins(1:n_pts, t), n_pts, name//"bins")
        call assert_equal_array_real(out%range_low(1:n_pts), out%trace_range_low(1:n_pts, t), n_pts, 0.0_real64, &
                                     name//"R_low")
        call assert_equal_array_real(out%range_high(1:n_pts), out%trace_range_high(1:n_pts, t), n_pts, 0.0_real64, &
                                     name//"R_high")
        call assert_true(minval(out%n_bins(1:n_pts)) >= 3 .and. maxval(out%n_bins(1:n_pts)) < 120, &
                         name//"bins chosen by the occupancy search, neither m_min fallback nor m_max")
    end subroutine test_adaptive_search_final_bins_match_selected_trace

    !> E9, round trip with every construction and occupancy option at its default.
    subroutine test_adaptive_search_round_trip_reproduces_trace()
        integer(int32) :: trace_n_points(4), trace_n_bins_1(17)

        call check_adaptive_round_trip("test_adaptive_search_round_trip_reproduces_trace: ", trace_n_points, trace_n_bins_1)
    end subroutine test_adaptive_search_round_trip_reproduces_trace

    !> E10: fixture B (homoscedastic, every candidate evaluated as in E9): the traced point counts
    !| are the independently computed 17 / 21 / 29 / 35, strictly ascending as k_start shrinks.
    subroutine test_adaptive_search_n_points_ascend_homoscedastic()
        character(len=*), parameter :: name = "test_adaptive_search_n_points_ascend_homoscedastic: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_equal_int(out%n_admissible, 4_int32, name//"all four traced")
        call assert_equal_array_int(out%trace_n_points(1:4), [17_int32, 21_int32, 29_int32, 35_int32], 4_int32, &
                                    name//"point counts")
        call assert_true(all(out%trace_n_points(2:4) > out%trace_n_points(1:3)), name//"strictly ascending")
    end subroutine test_adaptive_search_n_points_ascend_homoscedastic

    !> The generated wrapper rejects a capacity below 1 (position 8) before running.
    subroutine test_adaptive_search_wrapper_validation()
        character(len=*), parameter :: name = "test_adaptive_search_wrapper_validation: "
        real(real64) :: gene_means(10, 1), residuals(1, 10, 1)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(10_int32, 1_int32, 1_int32, .false._c_bool, 10_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, capacity=0_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"capacity 0", arg_pos=8_int32)
    end subroutine test_adaptive_search_wrapper_validation

    !> E9b, round trip with every construction and occupancy option set away from its default,
    !| passed identically to the search, the construction and the final run. `tau = 0.02` and the
    !| residual cap 60 stop growth before k_max, `mad_distance_factor = 0.5` moves the seeds, and
    !| `min_study_neighbors = 2` still holds; `m_min = 2`, `m_max = 40`, `gamma_occupancy = 1.5`,
    !| `min_residuals_per_bin = 5` and the quantiles 0.02/0.98 change the binning. The variant is
    !| only meaningful if the options actually changed something, so the point counts must differ
    !| from the defaults' 17/21/29/35 and candidate 1's bins from the default run's.
    subroutine test_adaptive_search_round_trip_non_default_options()
        character(len=*), parameter :: name = "test_adaptive_search_round_trip_non_default_options: "
        integer(int32) :: default_n_points(4), default_bins(17), trace_n_points(4), trace_n_bins_1(17)

        call check_adaptive_round_trip(name//"(defaults) ", default_n_points, default_bins)
        call check_adaptive_round_trip(name, trace_n_points, trace_n_bins_1, tau=0.02_real64, &
                                       mad_distance_factor=0.5_real64, max_pooled_residuals=60_int32, &
                                       min_study_neighbors=2_int32, m_min=2_int32, m_max=40_int32, &
                                       gamma_occupancy=1.5_real64, min_residuals_per_bin=5_int32, &
                                       lower_residual_range_quantile=0.02_real64, upper_residual_range_quantile=0.98_real64)
        call assert_true(any(trace_n_points /= default_n_points), name//"the construction options changed the neighborhoods")
        call assert_true(any(trace_n_bins_1 /= default_bins), name//"the occupancy options changed the binning")
    end subroutine test_adaptive_search_round_trip_non_default_options

    !> Clamp path, nothing admissible: fixture A with `max_n_points_candidate = 50`. Every candidate
    !| emerges with more points (71/91/125/166) and is rejected for capacity, so the result is
    !| candidate 1 with its logged 71 points, of which only the first 50 fit the outputs: those
    !| carry `m_min` bins and a zero range.
    subroutine test_adaptive_search_nothing_admissible_clamped_to_capacity()
        character(len=*), parameter :: name = "test_adaptive_search_nothing_admissible_clamped_to_capacity: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, capacity=50_int32, min_residuals_per_bin=0_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%n_points > out%capacity, name//"the selected point count exceeds the capacity")
        call assert_adaptive_nothing_admissible(out, [71_int32, 91_int32, 125_int32, 166_int32], &
                                                STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED, name)
    end subroutine test_adaptive_search_nothing_admissible_clamped_to_capacity

    !> Clamp path, single rejected candidate: G = 100, S = 2 (N = 200) gives the single candidate
    !| (10, 3, 40) (k_start_1 = max(10, ceiling(4)) = 10, then 8 < 10). With zero residuals every
    !| neighborhood holds exactly 10 entries and advances by the stride 6 of fixture A's k = 10, so
    !| 10 + 6*(n - 1) >= 200 gives 33 points. With `max_n_points_candidate = 20` it is rejected for
    !| capacity, so nothing admissible backs it and the search takes its no-admissible fallback:
    !| that candidate with its logged point count, the first 20 entries at `m_min` bins and a zero
    !| range, the -1 interval and `plateau_established` false.
    subroutine test_adaptive_search_single_rejected_clamped_to_capacity()
        character(len=*), parameter :: name = "test_adaptive_search_single_rejected_clamped_to_capacity: "
        real(real64) :: gene_means(100, 2), residuals(3, 100, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, i

        call build_adaptive_search_fixture(100_int32, 2_int32, 3_int32, .false._c_bool, 100_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, capacity=20_int32, min_residuals_per_bin=0_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(out%plateau, name//"a single rejected candidate is not established")
        call assert_equal_int(out%n_admissible, 0_int32, name//"nothing admissible")
        call assert_equal_array_int([out%k_start, out%k_step, out%k_max, out%n_points], &
                                    [10_int32, 3_int32, 40_int32, 33_int32], 4_int32, name//"knobs and logged point count")
        call assert_equal_int(out%n_tried, 1_int32, name//"one candidate")
        call assert_equal_int(out%cand_status(1), STAT_ADAPTIVE_CANDIDATE_CAPACITY_EXCEEDED, name//"capacity exceeded")
        call assert_equal_array_int(out%n_bins, [(3_int32, i=1, 20)], 20_int32, name//"m_min bins on 1:20")
        call assert_equal_array_real(out%range_low, [(0.0_real64, i=1, 20)], 20_int32, 0.0_real64, name//"R_low 0")
        call assert_equal_array_real(out%range_high, [(0.0_real64, i=1, 20)], 20_int32, 0.0_real64, name//"R_high 0")
        call assert_equal_array_real(out%ci(:, 1), [-1.0_real64, -1.0_real64], 2_int32, 0.0_real64, name//"CI -1")
    end subroutine test_adaptive_search_single_rejected_clamped_to_capacity

    !> CI-overlap plateau whose best candidate is EARLIER than the one the loop stops at: fixture B,
    !| CI-overlap mode with METHOD_JOIN_MIN and 0.9, the symmetric divergence, seed 7 (a pinned seed,
    !| found by running seeds 1, 2, ... with the per-study bootstrap: the search stops at candidate 3
    !| while candidate 2 is the best). The symmetric divergence is passed explicitly: with two
    !| studies the default pairwise divergence gives both studies the same interval, so the number
    !| of studies passing the overlap is 0 or 2 and a best with exactly one passing study, which
    !| this case needs, cannot occur. The expected best is replayed here from
    !| the traced intervals with the documented rule: a candidate whose number of studies with
    !| overlap >= 0.9 against the running best is smaller than the best's own stops the search and
    !| keeps the best; otherwise it becomes the best, and all studies passing stops the search.
    !| The selected knobs and point count must be the replayed best's, taken from the candidate
    !| log, not the stopping candidate's.
    subroutine test_adaptive_search_ci_plateau_keeps_earlier_best()
        character(len=*), parameter :: name = "test_adaptive_search_ci_plateau_keeps_earlier_best: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2), best_ci(2, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, t, i_study, n_exceeded, best_count, best_t, stop_t
        real(real64) :: ci_row(2)

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, random_seed=7_int32, &
                                 divergence_mode=MODE_DIVERGENCE_SYMMETRIC)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(out%plateau, name//"plateau established")
        call assert_equal_array_int(out%cand_status(1:out%n_tried), [(ERR_OK, t=1, out%n_tried)], &
                                    out%n_tried, name//"every tried candidate evaluated, so trace column = candidate index")

        best_ci = -1.0_real64
        best_count = 0_int32
        best_t = 0_int32
        stop_t = 0_int32
        do t = 1, out%n_admissible
            n_exceeded = 0_int32
            do i_study = 1, 2
                if (replay_fractional_overlap(out%trace_ci_lower(i_study, t), out%trace_ci_upper(i_study, t), &
                                              best_ci(1, i_study), best_ci(2, i_study)) >= 0.9_real64) &
                    n_exceeded = n_exceeded + 1_int32
            end do
            if (n_exceeded < best_count) then
                stop_t = t
                exit
            end if
            best_t = t
            best_count = n_exceeded
            best_ci(1, :) = out%trace_ci_lower(:, t)
            best_ci(2, :) = out%trace_ci_upper(:, t)
            if (n_exceeded == 2_int32) then
                stop_t = t
                exit
            end if
        end do
        call assert_equal_int(stop_t, out%n_tried, name//"the replay stops where the search stopped")
        call assert_true(best_t < stop_t, name//"the best is an earlier candidate than the stopping one")
        call assert_equal_array_int([out%k_start, out%k_step, out%k_max], &
                                    [out%trace_k_start(best_t), out%trace_k_step(best_t), out%trace_k_max(best_t)], &
                                    3_int32, name//"knobs of the earlier best")
        call assert_equal_int(out%n_points, out%cand_n_points(best_t), name//"point count of the earlier best")
        call assert_true(out%n_points /= out%cand_n_points(stop_t), name//"not the stopping candidate's point count")
        call assert_equal_array_int(out%n_bins(1:out%n_points), out%trace_n_bins(1:out%n_points, best_t), out%n_points, &
                                    name//"bins of the earlier best")
        ci_row = out%ci(1, :)
        call assert_equal_array_real(ci_row, out%trace_ci_lower(:, best_t), 2_int32, 0.0_real64, name//"CI lower")
        ci_row = out%ci(2, :)
        call assert_equal_array_real(ci_row, out%trace_ci_upper(:, best_t), 2_int32, 0.0_real64, name//"CI upper")
    end subroutine test_adaptive_search_ci_plateau_keeps_earlier_best

    !> run_js_comp_test_adaptive_parameter_search with `bin_count_mode` omitted and with
    !| MODE_BIN_COUNT_STONE_EQUAL passed explicitly gives identical outputs, exactly (fixture B,
    !| effect size with loose thresholds, as test_adaptive_search_final_bins_match_selected_trace).
    subroutine test_adaptive_search_bin_count_mode_default_is_stone_equal()
        character(len=*), parameter :: name = "test_adaptive_search_bin_count_mode_default_is_stone_equal: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: a, b
        integer(int32) :: ierr_a, ierr_b

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, a, ierr_a, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=10.0_real64, delta_max_threshold=10.0_real64)
        call run_adaptive_search(gene_means, residuals, b, ierr_b, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=10.0_real64, delta_max_threshold=10.0_real64, &
                                 bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"explicit: ierr")
        call assert_equal_array_int([b%k_start, b%k_step, b%k_max, b%n_points, b%n_admissible, b%n_tried], &
                                    [a%k_start, a%k_step, a%k_max, a%n_points, a%n_admissible, a%n_tried], 6_int32, &
                                    name//"selection and counters")
        call assert_true(logical(a%plateau .eqv. b%plateau, kind=c_bool), name//"plateau_established")
        call assert_equal_array_int(b%n_bins, a%n_bins, a%n_points, name//"n_bins_per_point")
        call assert_equal_array_real(b%range_low, a%range_low, a%n_points, 0.0_real64, name//"R_low")
        call assert_equal_array_real(b%ci, a%ci, 4_int32, 0.0_real64, name//"best confidence interval")
        call assert_equal_array_real(b%trace_jsd(:, 1:a%n_admissible), a%trace_jsd(:, 1:a%n_admissible), &
                                     2_int32*a%n_admissible, 0.0_real64, name//"trace_global_js_divergence")
        call assert_traced_bins_equal(name, a, b)
        ! only the first n_candidates_tried entries are defined (DM_RESULT_SIZE_IS); the rest is
        ! whatever the caller's buffer held, which differs between two calls under -O3
        call assert_equal_array_int(b%cand_status(1:a%n_tried), a%cand_status(1:a%n_tried), a%n_tried, &
                                    name//"candidate_status")
    end subroutine test_adaptive_search_bin_count_mode_default_is_stone_equal

    !> run_js_comp_test_adaptive_parameter_search in every Stone mode (adaptive Stone fixture,
    !| effect size with tiny thresholds so every candidate gets a trace column): for every traced
    !| candidate, rebuilt with construct_adaptive_neighborhoods from its knobs, every point's traced
    !| bin count, flag, range and diagnostics equal determine_bin_count_stone on that point's pool,
    !| for the floors 0 and 40. The floor binds: 40 changes some traced pick of candidate 1 against
    !| 0 in every mode (simulated with the Python bindings; floors 10 to 30 do not bind there).
    subroutine test_adaptive_search_stone_matches_standalone()
        character(len=*), parameter :: name = "test_adaptive_search_stone_matches_standalone: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        integer(int32), parameter :: floors(2) = [0_int32, 40_int32]
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        real(real64) :: x_star(900), dispersion(900), mads(900)
        integer(int32) :: ranges(2, 900), n_per_point(3, 900), stops(900), max_nn, status
        integer(int32), allocatable :: bins_floor0(:)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, i_mode, i_floor, t, n_pts, n_points
        character(len=48) :: case_text

        call build_adaptive_stone_fixture(gene_means, residuals)
        do i_mode = 1, 3
            do i_floor = 1, 2
                call run_adaptive_search(gene_means, residuals, out, ierr, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                         delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                         min_residuals_per_bin=floors(i_floor), bin_count_mode=modes(i_mode))
                write (case_text, '(a,i0,a,i0,a)') "mode ", modes(i_mode), ", floor ", floors(i_floor), ": "
                call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"ierr")
                call assert_true(logical(out%n_admissible >= 1_int32, kind=c_bool), &
                                 name//trim(case_text)//"some candidate traced")
                do t = 1, out%n_admissible
                    call construct_adaptive_neighborhoods(3_int32, 300_int32, 4_int32, gene_means, residuals, &
                                                          out%trace_k_start(t), out%trace_k_step(t), out%trace_k_max(t), &
                                                          n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                                          max_nn, status, ierr=ierr)
                    call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"construct ierr")
                    n_pts = out%trace_n_points(t)
                    call assert_equal_int(n_points, n_pts, name//trim(case_text)//"point count")
                    call assert_adaptive_points_match_stone(name//trim(case_text), gene_means, residuals, ranges, n_pts, &
                                                            modes(i_mode), floors(i_floor), out%trace_n_bins(:, t), &
                                                            out%trace_occ_failed(:, t), out%trace_range_low(:, t), &
                                                            out%trace_range_high(:, t), out%trace_n_pooled(:, t), &
                                                            out%trace_min_occ(:, t), out%trace_mean_occ(:, t), &
                                                            out%trace_max_occ(:, t), out%trace_sturges(:, t), &
                                                            out%trace_fd(:, t))
                end do
                if (floors(i_floor) == 0_int32) then
                    bins_floor0 = out%trace_n_bins(1:out%trace_n_points(1), 1)
                else
                    call assert_equal_int(out%trace_n_points(1), size(bins_floor0, kind=int32), &
                                          name//trim(case_text)//"candidate 1 point count")
                    call assert_true(logical(any(out%trace_n_bins(1:out%trace_n_points(1), 1) /= bins_floor0), &
                                             kind=c_bool), name//trim(case_text)//"the floor changed a pick")
                end if
            end do
        end do
    end subroutine test_adaptive_search_stone_matches_standalone

    !> In a Stone mode run_js_comp_test_adaptive_parameter_search ignores `gamma_occupancy`: gamma
    !| 1.05 and 4.0 (equal weights, floor 20, adaptive Stone fixture) give the same selection, the
    !| same bin counts and the same traces.
    subroutine test_adaptive_search_stone_ignores_gamma()
        character(len=*), parameter :: name = "test_adaptive_search_stone_ignores_gamma: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        type(adaptive_search_outputs) :: a, b
        integer(int32) :: ierr_a, ierr_b

        call build_adaptive_stone_fixture(gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, a, ierr_a, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 min_residuals_per_bin=20_int32, gamma_occupancy=1.05_real64, &
                                 bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call run_adaptive_search(gene_means, residuals, b, ierr_b, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 min_residuals_per_bin=20_int32, gamma_occupancy=4.0_real64, &
                                 bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"gamma 1.05: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"gamma 4.0: ierr")
        call assert_equal_array_int([b%k_start, b%k_step, b%k_max, b%n_points, b%n_admissible], &
                                    [a%k_start, a%k_step, a%k_max, a%n_points, a%n_admissible], 5_int32, &
                                    name//"selection and counters")
        call assert_equal_array_int(b%n_bins, a%n_bins, a%n_points, name//"n_bins_per_point")
        call assert_equal_array_real(b%trace_jsd(:, 1:a%n_admissible), a%trace_jsd(:, 1:a%n_admissible), &
                                     3_int32*a%n_admissible, 0.0_real64, name//"trace_global_js_divergence")
        call assert_traced_bins_equal(name, a, b)
    end subroutine test_adaptive_search_stone_ignores_gamma

    !> The adaptive search on fixture A (`min_residuals_per_bin = 0`, so the consensus-count gate
    !| cannot reject anything) with some of study 2's residuals NaN and every gene mean valid.
    !| Study 1's residuals stay 0, so every neighborhood still pools at least 3k/2 >= 15 valid
    !| residuals, keeps zero dispersion and is exactly fixture A's (71/91/125/166 points, k/2
    !| entries of each study, construction status ok, overlaps 0.3-0.4 above the default 0.1).
    !| - Every study 2 residual NaN: study 2 includes no residual anywhere, so every candidate is
    !|   logged as an empty study and the search takes its no-admissible fallback (candidate 1's
    !|   knobs, `m_min` bins, zero ranges, CI -1, `plateau_established` false).
    !| - Only study 2's genes 1..8 NaN (pooled positions 1..16): every candidate's first
    !|   neighborhood is [1, k], holding study 2's genes 1..k/2. For k = 20 that includes the valid
    !|   genes 9 and 10, so candidate 1 stays admissible; for k = 16, 12, 10 study 2 has no residual
    !|   at the first point, so candidates 2-4 are empty-study ones. One admissible candidate and
    !|   no plateau: the smallest-uncertainty fallback returns candidate 1 with its [0,0] interval.
    !| - Every study 2 residual NaN with the default `min_residuals_per_bin = 10`: fixture A then also
    !|   fails the minimum count at every candidate (test_adaptive_search_status_min_count_failed),
    !|   but the empty-residual check runs first, so every candidate is still logged as an empty
    !|   study, not as a minimum-count failure.
    !| Before the check every candidate was evaluated in the first two cases, and the third logged
    !| minimum-count failures.
    subroutine test_adaptive_search_nan_residuals_study_not_admissible()
        character(len=*), parameter :: name = "test_adaptive_search_nan_residuals_study_not_admissible: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        residuals(:, :, 2) = ieee_value(0.0_real64, ieee_quiet_nan)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"all NaN: ierr")
        call assert_adaptive_nothing_admissible(out, [71_int32, 91_int32, 125_int32, 166_int32], &
                                                STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY, name//"all NaN: ")

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        residuals(:, 1:8, 2) = ieee_value(0.0_real64, ieee_quiet_nan)
        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"genes 1..8 NaN: ierr")
        call assert_false(out%plateau, name//"genes 1..8 NaN: no plateau")
        call assert_equal_int(out%n_admissible, 1_int32, name//"genes 1..8 NaN: only candidate 1 admissible")
        call assert_adaptive_selection(out, [20_int32, 5_int32, 80_int32], 71_int32, &
                                       [71_int32, 91_int32, 125_int32, 166_int32], &
                                       [ERR_OK, STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY, &
                                        STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY, STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY], &
                                       name//"genes 1..8 NaN: ")
        call assert_equal_array_real(out%ci, reshape([0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], [2, 2]), &
                                     4_int32, 0.0_real64, name//"genes 1..8 NaN: candidate 1's real [0,0] interval")

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        residuals(:, :, 2) = ieee_value(0.0_real64, ieee_quiet_nan)
        call run_adaptive_search(gene_means, residuals, out, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"all NaN, default min count: ierr")
        call assert_adaptive_nothing_admissible(out, [71_int32, 91_int32, 125_int32, 166_int32], &
                                                STAT_ADAPTIVE_CANDIDATE_EMPTY_STUDY, &
                                                name//"all NaN, default min count: empty study before min count: ")
    end subroutine test_adaptive_search_nan_residuals_study_not_admissible

    !> Padding of the adaptive search, on fixture A (candidates of 71, 91, 125 and 166 points;
    !| run_adaptive_search pre-fills every output with -7, `.true.` for the flags):
    !| - `MODE_PLATEAU_EFFECT_SIZE` needing 16 consecutive transitions: no plateau, every
    !|   admissible candidate gets a column of its own length, and the smallest-uncertainty
    !|   fallback returns one of them (result case 2);
    !| - `min_neighbor_overlap = 0.5`: nothing admissible, candidate 1's 71 points (case 3).
    !| Every unused per-point slot must come back as 0 (`.false.`).
    subroutine test_adaptive_search_pads_unused_per_point_slots_with_zero()
        character(len=*), parameter :: name = "test_adaptive_search_pads_unused_per_point_slots_with_zero: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)

        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_EFFECT_SIZE, delta_min_consecutive_transitions=16_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"no plateau: ierr")
        call assert_false(out%plateau, name//"no plateau")
        call assert_true(out%n_admissible >= 2_int32, name//"no plateau: several admissible candidates")
        call assert_true(out%trace_n_points(1) /= out%trace_n_points(2), name//"no plateau: columns of different lengths")
        call assert_search_padding_zero(out%n_points, out%n_admissible, out%trace_n_points, out%n_bins, out%range_low, &
                                        out%range_high, out%trace_n_bins, out%trace_occ_failed, out%trace_n_pooled, &
                                        out%trace_min_occ, out%trace_mean_occ, out%trace_max_occ, out%trace_sturges, &
                                        out%trace_fd, out%trace_range_low, out%trace_range_high, name//"no plateau: ")

        call run_adaptive_search(gene_means, residuals, out, ierr, min_residuals_per_bin=0_int32, &
                                 min_neighbor_overlap=0.5_real64)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"nothing admissible: ierr")
        call assert_equal_int(out%n_admissible, 0_int32, name//"nothing admissible")
        call assert_equal_int(out%n_points, 71_int32, name//"nothing admissible: candidate 1's points")
        call assert_search_padding_zero(out%n_points, out%n_admissible, out%trace_n_points, out%n_bins, out%range_low, &
                                        out%range_high, out%trace_n_bins, out%trace_occ_failed, out%trace_n_pooled, &
                                        out%trace_min_occ, out%trace_mean_occ, out%trace_max_occ, out%trace_sturges, &
                                        out%trace_fd, out%trace_range_low, out%trace_range_high, &
                                        name//"nothing admissible: ")
    end subroutine test_adaptive_search_pads_unused_per_point_slots_with_zero

    !> run_js_comp_test_adaptive_parameter_search without `plateau_mode` returns exactly what it
    !| returns with MODE_PLATEAU_EFFECT_SIZE passed explicitly, every output compared exactly, and
    !| differs from MODE_PLATEAU_CI_OVERLAP on fixture A (gates relaxed): candidate 3 = (12, 3, 48)
    !| with 125 points, as E2, instead of candidate 2 = (16, 4, 64) with 91 points, as E1.
    subroutine test_adaptive_search_plateau_mode_default_is_effect_size()
        character(len=*), parameter :: name = "test_adaptive_search_plateau_mode_default_is_effect_size: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: omitted, effect_size, ci_overlap
        integer(int32) :: ierr_omitted, ierr_effect_size, ierr_ci_overlap

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .false._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, omitted, ierr_omitted, min_residuals_per_bin=0_int32, &
                                 omit_plateau_mode=.true._c_bool)
        call run_adaptive_search(gene_means, residuals, effect_size, ierr_effect_size, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_EFFECT_SIZE)
        call run_adaptive_search(gene_means, residuals, ci_overlap, ierr_ci_overlap, min_residuals_per_bin=0_int32, &
                                 plateau_mode=MODE_PLATEAU_CI_OVERLAP)
        call assert_equal_int(get_err_code(ierr_omitted), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_effect_size), ERR_OK, name//"effect size: ierr")
        call assert_equal_int(get_err_code(ierr_ci_overlap), ERR_OK, name//"CI overlap: ierr")

        call assert_adaptive_searches_identical(name//"omitted vs effect size: ", effect_size, omitted)

        call assert_true(omitted%plateau, name//"omitted: plateau established")
        call assert_equal_array_int([omitted%k_start, omitted%k_step, omitted%k_max, omitted%n_points], &
                                    [12_int32, 3_int32, 48_int32, 125_int32], 4_int32, name//"omitted: candidate 3")
        call assert_true(ci_overlap%plateau, name//"CI overlap: plateau established")
        call assert_equal_array_int([ci_overlap%k_start, ci_overlap%k_step, ci_overlap%k_max, ci_overlap%n_points], &
                                    [16_int32, 4_int32, 64_int32, 91_int32], 4_int32, name//"CI overlap: candidate 2")
    end subroutine test_adaptive_search_plateau_mode_default_is_effect_size

    !> The adaptive search passes `delta_abs_tolerance` through (fixture B as in E4b: all four
    !| candidates (20, 16, 12, 10) admissible, effect-size thresholds 1e-300, seed 39). Omitted
    !| equals the documented default 0.0001 passed explicitly, in every output. Tolerance 0
    !| (explicit) also equals omitted here, because every JSD change of this fixture is above
    !| 0.0001: no plateau, four admissible candidates.
    !| Tolerance 1: every delta 0, so the two consecutive transitions the default needs are
    !| complete at the earliest possible candidate, the third, `k_start` 12.
    subroutine test_adaptive_search_delta_abs_tolerance()
        character(len=*), parameter :: name = "test_adaptive_search_delta_abs_tolerance: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        real(real64), parameter :: DEFAULT_DELTA_ABS_TOLERANCE = 1.0e-4_real64
            !! The documented default of `delta_abs_tolerance`
        type(adaptive_search_outputs) :: omitted, zero, huge_tolerance, explicit_default
        integer(int32) :: ierr_omitted, ierr_zero, ierr_huge, ierr_default

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, omitted, ierr_omitted, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 random_seed=39_int32)
        call run_adaptive_search(gene_means, residuals, zero, ierr_zero, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 random_seed=39_int32, delta_abs_tolerance=0.0_real64)
        call run_adaptive_search(gene_means, residuals, huge_tolerance, ierr_huge, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 random_seed=39_int32, delta_abs_tolerance=1.0_real64)
        call run_adaptive_search(gene_means, residuals, explicit_default, ierr_default, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 random_seed=39_int32, delta_abs_tolerance=DEFAULT_DELTA_ABS_TOLERANCE)
        call assert_err(ierr_default, ERR_OK, name//"explicit default: ierr")
        call assert_adaptive_searches_identical(name//"omitted vs explicit 0.0001: ", explicit_default, omitted)
        call assert_err(ierr_omitted, ERR_OK, name//"omitted: ierr")
        call assert_err(ierr_zero, ERR_OK, name//"tolerance 0: ierr")
        call assert_err(ierr_huge, ERR_OK, name//"tolerance 1: ierr")

        call assert_adaptive_searches_identical(name//"omitted vs tolerance 0: ", omitted, zero)
        call assert_false(zero%plateau, name//"tolerance 0: no plateau")
        call assert_equal_int(zero%n_admissible, 4_int32, name//"tolerance 0: four admissible candidates")

        call assert_true(huge_tolerance%plateau, name//"tolerance 1: plateau")
        call assert_equal_int(huge_tolerance%n_admissible, 3_int32, name//"tolerance 1: stops at the third")
        call assert_equal_int(huge_tolerance%k_start, 12_int32, name//"tolerance 1: k_start of candidate 3")
        call assert_equal_array_real(huge_tolerance%trace_delta(:, 2:3), [0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], &
                                     4_int32, 0.0_real64, name//"tolerance 1: every change counts as none")
        call assert_equal_array_real(huge_tolerance%trace_jsd(:, 1:3), zero%trace_jsd(:, 1:3), 6_int32, 0.0_real64, &
                                     name//"the tolerance changes no observed JSD")
    end subroutine test_adaptive_search_delta_abs_tolerance

    !> run_js_comp_test_adaptive_parameter_search's `divergence_mode` defaults to the pairwise
    !| divergence: on fixture B with two studies (500 genes, 3 replicates, the fixture of
    !| test_adaptive_search_ci_plateau_keeps_earlier_best) omitted equals
    !| `MODE_DIVERGENCE_PAIRWISE_K2` passed explicitly in every output, both studies share each
    !| traced JSD, and `MODE_DIVERGENCE_SYMMETRIC` traces other JSDs (so the comparison can fail).
    subroutine test_adaptive_search_divergence_mode_default_is_pairwise()
        character(len=*), parameter :: name = "test_adaptive_search_divergence_mode_default_is_pairwise: "
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: omitted, pairwise, symmetric
        integer(int32) :: ierr_omitted, ierr_pairwise, ierr_symmetric

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, omitted, ierr_omitted)
        call run_adaptive_search(gene_means, residuals, pairwise, ierr_pairwise, divergence_mode=MODE_DIVERGENCE_PAIRWISE_K2)
        call run_adaptive_search(gene_means, residuals, symmetric, ierr_symmetric, divergence_mode=MODE_DIVERGENCE_SYMMETRIC)
        call assert_err(ierr_omitted, ERR_OK, name//"omitted: ierr")
        call assert_err(ierr_pairwise, ERR_OK, name//"pairwise: ierr")
        call assert_err(ierr_symmetric, ERR_OK, name//"symmetric: ierr")
        call assert_adaptive_searches_identical(name//"omitted vs explicit pairwise: ", pairwise, omitted)
        call assert_true(pairwise%n_admissible >= 1_int32, name//"some candidate traced")
        call assert_bits_equal([pairwise%trace_jsd(1, 1:pairwise%n_admissible)], &
                               [pairwise%trace_jsd(2, 1:pairwise%n_admissible)], &
                               pairwise%n_admissible, name//"pairwise: both studies share the traced JSD")
        call assert_true(symmetric%n_admissible >= 1_int32, name//"symmetric: some candidate traced")
        call assert_true(abs(symmetric%trace_jsd(1, 1) - pairwise%trace_jsd(1, 1)) > 0.0_real64, &
                         name//"symmetric traces another JSD")
    end subroutine test_adaptive_search_divergence_mode_default_is_pairwise

end module mod_test_run_js_comp_test_adaptive_parameter_search

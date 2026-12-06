!> The `determine_bin_count_occupancy` cases of the `tox_data_integration_js_comp_test_binning` suite.
module mod_test_determine_bin_count_occupancy
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_occupancy, determine_bin_count_occupancy_expert, &
                                                 run_js_comp_test
    use tox_data_integration_js_comp_test_impl, only: MODE_BIN_COUNT_OCCUPANCY, MODE_BIN_COUNT_STONE_EQUAL, MAX_N_BINS
    use tox_errors
    use mod_test_js_comp_test_binning_fixtures, only: exhaustive_occupancy_sorted, logistic_fixture, &
                                                      run_golden_with_mode, run_stone, stone_outputs, TOL
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_determine_bin_count_occupancy

contains

    !> Get array of all available tests.
    function get_all_tests_determine_bin_count_occupancy() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(23))
        all_tests(1) = test_case("test_determine_bin_count_occupancy_finds_valid_below_m_max", &
                                  test_occupancy_finds_valid_below_m_max)
        all_tests(2) = test_case("test_determine_bin_count_occupancy_reaches_m_max_validly", &
                                  test_occupancy_reaches_m_max_validly)
        all_tests(3) = test_case("test_determine_bin_count_occupancy_m_min_itself_invalid_failure", &
                                  test_occupancy_m_min_itself_invalid_failure)
        all_tests(4) = test_case("test_determine_bin_count_occupancy_refinement_picks_above_m_valid", &
                                  test_occupancy_refinement_picks_above_m_valid)
        all_tests(5) = test_case("test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid", &
                                  test_occupancy_refinement_finds_nothing_above_m_valid)
        all_tests(6) = test_case("test_determine_bin_count_occupancy_all_residuals_nan", &
                                  test_occupancy_all_residuals_nan)
        all_tests(7) = test_case("test_determine_bin_count_occupancy_geometric_step_guarantees_progress", &
                                  test_occupancy_geometric_step_guarantees_progress)
        all_tests(8) = test_case("test_determine_bin_count_occupancy_diagnostics_hand_computed", &
                                  test_occupancy_diagnostics_hand_computed)
        all_tests(9) = test_case("test_determine_bin_count_occupancy_defaults_match_issue_suggestions", &
                                  test_occupancy_defaults_match_issue_suggestions)
        all_tests(10) = test_case("test_run_js_comp_test_occupancy_failed_point_still_contributes", &
                                  test_run_js_comp_test_occupancy_failed_point_still_contributes)
        all_tests(11) = test_case("test_occupancy_min_residuals_per_bin_zero_accepted", &
                                  test_occupancy_min_residuals_per_bin_zero_accepted)
        all_tests(12) = test_case("test_occupancy_range_asymmetric_skewed_residuals", &
                                  test_occupancy_range_asymmetric_skewed_residuals)
        all_tests(13) = test_case("test_occupancy_range_hand_computed_percentile", &
                                  test_occupancy_range_hand_computed_percentile)
        all_tests(14) = test_case("test_occupancy_exhaustive_matches_production_on_all_fixtures", &
                                  test_occupancy_exhaustive_matches_production_on_all_fixtures)
        all_tests(15) = test_case("test_occupancy_exhaustive_diverges_on_adversarial_fixture", &
                                  test_occupancy_exhaustive_diverges_on_adversarial_fixture)
        all_tests(16) = test_case("test_occupancy_exhaustive_hand_computed_own_correctness", &
                                  test_occupancy_exhaustive_hand_computed_own_correctness)
        all_tests(17) = test_case("test_stone_diagnostics_match_occupancy_routine", &
                                  test_stone_diagnostics_match_occupancy_routine)
        all_tests(18) = test_case("test_run_js_comp_test_bin_count_mode_default_is_occupancy", &
                                  test_run_js_comp_test_bin_count_mode_default_is_occupancy)
        all_tests(19) = test_case("test_occupancy_rejects_reversed_residual_range_quantiles", &
                                  test_occupancy_rejects_reversed_residual_range_quantiles)
        all_tests(20) = test_case("test_occupancy_accepts_equal_residual_range_quantiles", &
                                  test_occupancy_accepts_equal_residual_range_quantiles)
        all_tests(21) = test_case("test_occupancy_upper_quantile_only", test_occupancy_upper_quantile_only)
        all_tests(22) = test_case("test_occupancy_expert_rejects_reversed_residual_range_quantiles", &
                                  test_occupancy_expert_rejects_reversed_residual_range_quantiles)
        all_tests(23) = test_case("test_occupancy_known_limitation_lower_only_above_default_upper", &
                                  test_occupancy_known_limitation_lower_only_above_default_upper)
    end function get_all_tests_determine_bin_count_occupancy

    !> Residuals are every integer in [-60, 59] (120 values). Unlike the pre-Step-3 dataset-wide
    !| symmetric range, `shared_residual_range_low`/`_high` are now this neighborhood's own
    !| 5th/95th-percentile bounds: with `calc_quantile_rank(q, n) = q*(n-1)+1` and the sorted
    !| values `value(k) = k - 61` for rank `k = 1..120`,
    !|   rank(0.05, 120) = 0.05*119 + 1 = 6.95 -> interpolate value(6)=-55, value(7)=-54 at
    !|     fraction 0.95 -> R_low = -55 + 0.95*1 = -54.05
    !|   rank(0.95, 120) = 0.95*119 + 1 = 114.05 -> interpolate value(114)=53, value(115)=54 at
    !|     fraction 0.05 -> R_high = 53 + 0.05*1 = 53.05
    !| so the range [-54.05, 53.05] (span 107.1) already trims off the most extreme ~5% on each
    !| side -- narrower than the full [-60, 59] data span -- which is why the two edge bins below
    !| end up more populated than an interior one (clamping pushes the trimmed tails into them).
    !| Tracing the default geometric ladder (m_min=3, gamma_occupancy=1.25: 3 -> 4 -> 5 -> 7 -> 9 ->
    !| 12 -> ...) against min_residuals_per_bin=10:
    !|   M          3    4    5    7    9   12
    !|   min_occ   36   27   21   15   12    9
    !| M=9 is the last admissible rung (min_occ=12); M=12 fails (min_occ=9). Stage 2 then refines
    !| 10 and 11: M=10 has min_occ=10 (exactly at the threshold, passes), M=11 has min_occ=9
    !| (fails) -- so best_m becomes 10, the larger of the two survivors -- this fixture is reused,
    !| with the SAME hand-computed range, by test_occupancy_diagnostics_hand_computed below.
    subroutine test_occupancy_finds_valid_below_m_max()
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_finds_valid_below_m_max: ierr should be OK")
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_finds_valid_below_m_max: occupancy should not fail")
        call assert_equal_real(shared_residual_range_low, -54.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_finds_valid_below_m_max: "// &
                               "shared_residual_range_low == 5th percentile of [-60,59]")
        call assert_equal_real(shared_residual_range_high, 53.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_finds_valid_below_m_max: "// &
                               "shared_residual_range_high == 95th percentile of [-60,59]")
        call assert_equal_int(selected_n_bins, 10_int32, &
                              "test_determine_bin_count_occupancy_finds_valid_below_m_max: "// &
                              "should select M=10, strictly between m_min=3 and m_max=120")
        call assert_equal_int(n_pooled_residuals, 120_int32, &
                              "test_determine_bin_count_occupancy_finds_valid_below_m_max: n_pooled_residuals should be 120")
        call assert_equal_int(min_bin_occupancy, 10_int32, &
                              "test_determine_bin_count_occupancy_finds_valid_below_m_max: min_bin_occupancy at M=10")
        call assert_equal_int(max_bin_occupancy, 17_int32, &
                              "test_determine_bin_count_occupancy_finds_valid_below_m_max: max_bin_occupancy at M=10")
        call assert_equal_real(mean_bin_occupancy, 12.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_finds_valid_below_m_max: mean_bin_occupancy == 120/10")
    end subroutine test_occupancy_finds_valid_below_m_max

    !> Residuals are every integer in [-1200, 1199] (2400 values). `shared_residual_range_low`/
    !| `_high` are the 5th/95th percentiles of this same data: `rank(0.05,2400)=0.05*2399+1=120.95`
    !| -> interpolate value(120)=-1081, value(121)=-1080 at fraction 0.95 -> R_low = -1081 +
    !| 0.95*1 = -1080.05; `rank(0.95,2400)=0.95*2399+1=2280.05` -> interpolate value(2280)=1079,
    !| value(2281)=1080 at fraction 0.05 -> R_high = 1079 + 0.05*1 = 1079.05. This range
    !| ([-1080.05, 1079.05], span 2159.1) is narrower than the full data span, so the two edge bins
    !| absorb the trimmed ~5%-per-side tails and are far more populated than an interior one --
    !| still comfortably above the default min_residuals_per_bin=10 at every M up to and including
    !| the default m_max=120, so occupancy holds all the way through the default geometric ladder's
    !| last rung. `selected_n_bins == m_max` is reachable ONLY via the early-return branch: stage 2
    !| only ever tests strictly less than m_invalid, and m_invalid can be at most m_max, so a value
    !| of exactly m_max could never come out of stage 2's refinement loop even if it ran -- this
    !| assertion is therefore only satisfiable by the early-return `if (trial_m == actual_m_max)`
    !| branch actually firing.
    subroutine test_occupancy_reaches_m_max_validly()
        integer(int32), parameter :: n_residuals = 2400
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 1201, real64) ! -1200, -1199, ..., 1199
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_reaches_m_max_validly: ierr should be OK")
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_reaches_m_max_validly: occupancy should not fail")
        call assert_equal_real(shared_residual_range_low, -1080.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_reaches_m_max_validly: "// &
                               "shared_residual_range_low == 5th percentile of [-1200,1199]")
        call assert_equal_real(shared_residual_range_high, 1079.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_reaches_m_max_validly: "// &
                               "shared_residual_range_high == 95th percentile of [-1200,1199]")
        call assert_equal_int(selected_n_bins, 120_int32, &
                              "test_determine_bin_count_occupancy_reaches_m_max_validly: "// &
                              "should reach m_max=120, only possible via the early-return branch")
        call assert_equal_int(n_pooled_residuals, 2400_int32, &
                              "test_determine_bin_count_occupancy_reaches_m_max_validly: n_pooled_residuals should be 2400")
        call assert_equal_int(min_bin_occupancy, 18_int32, &
                              "test_determine_bin_count_occupancy_reaches_m_max_validly: min_bin_occupancy at M=120")
        call assert_equal_int(max_bin_occupancy, 138_int32, &
                              "test_determine_bin_count_occupancy_reaches_m_max_validly: "// &
                              "max_bin_occupancy at M=120 (the two trimmed-tail edge bins)")
        call assert_equal_real(mean_bin_occupancy, 20.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_reaches_m_max_validly: mean_bin_occupancy == 2400/120")
    end subroutine test_occupancy_reaches_m_max_validly

    !> Only 5 pooled residuals total, so with the default min_residuals_per_bin=10 no bin at any
    !| M can ever reach 10 (there are not even 10 residuals to spread across bins) -- occupancy
    !| fails already at the default m_min=3 itself, the FAILURE case from Issue #187's own
    !| pseudocode ("even the minimum resolution is unsupported"). `shared_residual_range_low`/
    !| `_high` are this fixture's own 5th/95th percentiles: sorted `[-9,-5,0,5,9]`,
    !| `rank(0.05,5)=0.05*4+1=1.2` -> interpolate value(1)=-9, value(2)=-5 at fraction 0.2 -> R_low
    !| = -9 + 0.2*4 = -8.2; `rank(0.95,5)=0.95*4+1=4.8` -> interpolate value(4)=5, value(5)=9 at
    !| fraction 0.8 -> R_high = 5 + 0.8*4 = 8.2. This still FAILS regardless of range, since the
    !| occupancy criterion is bounded by the residual *count*, not by where the bin boundaries
    !| happen to fall.
    subroutine test_occupancy_m_min_itself_invalid_failure()
        integer(int32), parameter :: n_residuals = 5
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        residuals = [-9.0_real64, -5.0_real64, 0.0_real64, 5.0_real64, 9.0_real64]

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: ierr should be OK")
        call assert_true(occupancy_failed, &
                         "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                         "5 residuals can never fill any bin to 10")
        call assert_equal_real(shared_residual_range_low, -8.2_real64, TOL, &
                               "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                               "shared_residual_range_low == 5th percentile of [-9,-5,0,5,9]")
        call assert_equal_real(shared_residual_range_high, 8.2_real64, TOL, &
                               "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                               "shared_residual_range_high == 95th percentile of [-9,-5,0,5,9]")
        call assert_equal_int(selected_n_bins, 3_int32, &
                              "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                              "selected_n_bins should still be set to m_min=3 on FAILURE")
        call assert_equal_int(n_pooled_residuals, 5_int32, &
                              "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: n_pooled_residuals should be 5")
        call assert_equal_int(min_bin_occupancy, 0_int32, &
                              "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                              "min_bin_occupancy should be 0 on FAILURE")
        call assert_equal_int(max_bin_occupancy, 0_int32, &
                              "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                              "max_bin_occupancy should be 0 on FAILURE")
        call assert_equal_real(mean_bin_occupancy, 0.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_m_min_itself_invalid_failure: "// &
                               "mean_bin_occupancy should be 0 on FAILURE")
    end subroutine test_occupancy_m_min_itself_invalid_failure

    !> Residuals are every integer in [-130, 129] EXCEPT the 16 integers [51, 67) (244 residuals
    !| total: 260 - 16 -- the previous version of this fixture declared `n_residuals = 243`, one
    !| short of the true count and an out-of-bounds write into `residuals(244)`; fixed here as part
    !| of this test's own Step-3 rewrite, not a Step-3 behavior change).
    !|
    !| `shared_residual_range_low`/`_high` are this fixture's own 5th/95th percentiles, not the old
    !| dataset-wide `+-130`: sorted, `rank(0.05,244)=0.05*243+1=13.15` -> interpolate the 13th/14th
    !| smallest values at fraction 0.15 -> R_low = -117.85; `rank(0.95,244)=0.95*243+1=231.85` ->
    !| interpolate the 231st/232nd smallest values at fraction 0.85 -> R_high = 116.85 (span
    !| 234.7). Tracing the default geometric ladder (m_min=3, gamma_occupancy=1.25:
    !| 3 -> 4 -> 5 -> 7 -> 9 -> 12 -> 15 -> 19 -> 24 -> 30) against min_residuals_per_bin=1 (an
    !| explicit override, so "admissible" just means "no bin is completely empty"):
    !|   M         12   15   19   24   30
    !|   min_occ   11    3    1    1    0
    !| M=24 is the last admissible rung (min_occ=1); M=30 fails (min_occ=0, the [51,67) gap finally
    !| empties a bin at this resolution). Stage 2 then exhaustively tests 25..29 -- all FAIL
    !| (min_occ=0 at every one) -- so best_m stays at m_valid=24, strictly greater than the smaller
    !| admissible rungs below it. At M=24 the bin counts range from 1 (min) to 22 (max), summing to
    !| 244 as required.
    subroutine test_occupancy_refinement_picks_above_m_valid()
        integer(int32), parameter :: n_residuals = 244
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i, idx
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        idx = 0
        do i = -130, 129
            if (i < 51 .or. i >= 67) then
                idx = idx + 1
                residuals(idx) = real(i, real64)
            end if
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: ierr should be OK")
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: occupancy should not fail")
        call assert_equal_real(shared_residual_range_low, -117.85_real64, TOL, &
                               "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: "// &
                               "shared_residual_range_low == 5th percentile of the gap fixture")
        call assert_equal_real(shared_residual_range_high, 116.85_real64, TOL, &
                               "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: "// &
                               "shared_residual_range_high == 95th percentile of the gap fixture")
        call assert_equal_int(n_pooled_residuals, 244_int32, &
                              "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: n_pooled_residuals")
        call assert_equal_int(selected_n_bins, 24_int32, &
                              "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: "// &
                              "best_m should be 24 (last admissible geometric rung; M=25..29 all fail)")
        call assert_equal_int(min_bin_occupancy, 1_int32, &
                              "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: min_bin_occupancy at M=24")
        call assert_equal_int(max_bin_occupancy, 22_int32, &
                              "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: max_bin_occupancy at M=24")
        call assert_equal_real(mean_bin_occupancy, 244.0_real64/24.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_refinement_picks_above_m_valid: mean_bin_occupancy")
    end subroutine test_occupancy_refinement_picks_above_m_valid

    !> Residuals are every integer in [-48, 47] (96 values). `shared_residual_range_low`/`_high`
    !| are this fixture's own 5th/95th percentiles: `rank(0.05,96)=0.05*95+1=5.75` -> interpolate
    !| value(5)=-44, value(6)=-43 at fraction 0.75 -> R_low = -44 + 0.75 = -43.25;
    !| `rank(0.95,96)=0.95*95+1=91.25` -> interpolate value(91)=42, value(92)=43 at fraction 0.25
    !| -> R_high = 42 + 0.25 = 42.25 (span 85.5). With the default min_residuals_per_bin=10, stage
    !| 2 now actually finds an improvement over m_valid on this range (M=8 passes at min_occ=10,
    !| beating m_valid=7) -- the opposite of what this test is named for, so
    !| min_residuals_per_bin=9_int32 is passed explicitly instead, close to the default but chosen
    !| so stage 2 genuinely finds nothing better here. Tracing the default geometric ladder against
    !| min_residuals_per_bin=9:
    !|   M          3   4    5    7    9   12
    !|   min_occ   28  21   17   12    9    7
    !| M=9 is the last admissible rung (m_valid=9, min_occ=9, exactly at the threshold); M=12 fails
    !| (min_occ=7, m_invalid=12). Stage 2 then exhaustively tests 10 and 11 (min_occ 8 and 7
    !| respectively, both < 9), so neither beats m_valid -- best_m stays 9, demonstrating stage 2
    !| running and finding nothing better.
    subroutine test_occupancy_refinement_finds_nothing_above_m_valid()
        integer(int32), parameter :: n_residuals = 96
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 49, real64) ! -48, -47, ..., 47
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=9_int32, &
                                           ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: ierr should be OK")
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                          "occupancy should not fail")
        call assert_equal_real(shared_residual_range_low, -43.25_real64, TOL, &
                               "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                               "shared_residual_range_low == 5th percentile of [-48,47]")
        call assert_equal_real(shared_residual_range_high, 42.25_real64, TOL, &
                               "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                               "shared_residual_range_high == 95th percentile of [-48,47]")
        call assert_equal_int(selected_n_bins, 9_int32, &
                              "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                              "best_m should stay at m_valid=9 -- neither M=10 nor M=11 beats it")
        call assert_equal_int(n_pooled_residuals, 96_int32, &
                              "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                              "n_pooled_residuals should be 96")
        call assert_equal_int(min_bin_occupancy, 9_int32, &
                              "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                              "min_bin_occupancy at M=9")
        call assert_equal_int(max_bin_occupancy, 15_int32, &
                              "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                              "max_bin_occupancy at M=9")
        call assert_equal_real(mean_bin_occupancy, 96.0_real64/9.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_refinement_finds_nothing_above_m_valid: "// &
                               "mean_bin_occupancy == 96/9")
    end subroutine test_occupancy_refinement_finds_nothing_above_m_valid

    !> Every pooled residual is NaN: n_pooled_residuals must come out 0, matching
    !| estimate_bin_count_impl's own all-NaN branch (sturges_bins=fd_bins=1), and occupancy must
    !| be reported as FAILURE with all three occupancy diagnostics AND the two range bounds
    !| zeroed, per the early-return branch that never gets as far as computing a percentile or
    !| testing any candidate M.
    subroutine test_occupancy_all_residuals_nan()
        integer(int32), parameter :: n_residuals = 4
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr
        real(real64) :: mean_bin_occupancy, nan_val, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        residuals = nan_val

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: ierr should be OK")
        call assert_true(occupancy_failed, &
                         "test_determine_bin_count_occupancy_all_residuals_nan: all-NaN pool must FAIL")
        call assert_equal_int(selected_n_bins, 3_int32, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: selected_n_bins should be m_min=3")
        call assert_equal_real(shared_residual_range_low, 0.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_all_residuals_nan: "// &
                               "shared_residual_range_low should be 0 (all-NaN degenerate fallback)")
        call assert_equal_real(shared_residual_range_high, 0.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_all_residuals_nan: "// &
                               "shared_residual_range_high should be 0 (all-NaN degenerate fallback)")
        call assert_equal_int(n_pooled_residuals, 0_int32, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: n_pooled_residuals should be 0")
        call assert_equal_int(min_bin_occupancy, 0_int32, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: min_bin_occupancy should be 0")
        call assert_equal_int(max_bin_occupancy, 0_int32, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: max_bin_occupancy should be 0")
        call assert_equal_real(mean_bin_occupancy, 0.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_all_residuals_nan: mean_bin_occupancy should be 0")
        call assert_equal_int(sturges_bins, 1_int32, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: sturges_bins should fall back to 1")
        call assert_equal_int(fd_bins, 1_int32, &
                              "test_determine_bin_count_occupancy_all_residuals_nan: fd_bins should fall back to 1")
    end subroutine test_occupancy_all_residuals_nan

    !> gamma_occupancy=1.01 (close to 1) forces roughly 117 tiny geometric steps from m_min=3 up to
    !| m_max=120 instead of the default gamma=1.25's ~16 -- reusing
    !| test_occupancy_reaches_m_max_validly's own dense fixture (every integer in [-1200, 1199],
    !| own R_low/R_high = -1080.05/1079.05 -- see that test's docstring for the derivation --
    !| comfortably occupied at every M up to 120) so the ONLY thing that changes is how many times
    !| `next_m = max(trial_m + 1, next_m)`'s
    !| progress guarantee actually fires. Mathematically, for any gamma_occupancy > 1.0 (enforced
    !| by DM_MIN(above(1.0_real64))) and integer trial_m >= 1, `ceiling(gamma_occupancy*trial_m)`
    !| is already guaranteed > trial_m in exact arithmetic, so this specific gamma value cannot
    !| itself demonstrate the guard changing the answer -- but it exercises the exact same
    !| `next_m = max(trial_m + 1, next_m)` line roughly 117 consecutive times (for most trial_m in
    !| this run, ceiling(1.01*trial_m) equals exactly trial_m+1, so the guard IS the value that
    !| gets used at almost every step), which is precisely the kind of sustained exercise that
    !| would surface a regression (e.g. a future rewrite that replaced `ceiling` with `int`
    !| truncation would silently stall at trial_m=99, since int(1.01*99)=int(99.99)=99): a
    !| non-terminating or wrong-answer result here is the visible symptom such a regression would
    !| produce, even though this specific test cannot itself force the mathematically-impossible
    !| "rounds back down" case for a validated gamma_occupancy > 1.
    subroutine test_occupancy_geometric_step_guarantees_progress()
        integer(int32), parameter :: n_residuals = 2400
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 1201, real64) ! -1200, -1199, ..., 1199
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, gamma_occupancy=1.01_real64, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_geometric_step_guarantees_progress: ierr should be OK")
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_geometric_step_guarantees_progress: "// &
                          "occupancy should not fail")
        call assert_equal_int(selected_n_bins, 120_int32, &
                              "test_determine_bin_count_occupancy_geometric_step_guarantees_progress: "// &
                              "the search must still terminate and reach m_max=120, not stall below it")
        call assert_equal_int(min_bin_occupancy, 18_int32, &
                              "test_determine_bin_count_occupancy_geometric_step_guarantees_progress: min_bin_occupancy")
        call assert_equal_int(max_bin_occupancy, 138_int32, &
                              "test_determine_bin_count_occupancy_geometric_step_guarantees_progress: max_bin_occupancy")
    end subroutine test_occupancy_geometric_step_guarantees_progress

    !> Reuses test_occupancy_finds_valid_below_m_max's exact residual fixture (every integer in
    !| [-60, 59], own R_low/R_high = -54.05/53.05 -- see that test's docstring for the derivation),
    !| but with max_n_reps_all_studies=8, n_neighbors=1 so estimate_bin_count_impl's own
    !| diagnostics are non-trivial (n_reps_neighborhood=8). `estimate_bin_count_impl`'s own quartile
    !| arithmetic is unchanged by Step 3 -- it still runs directly on the raw pooled residuals, not
    !| on R_low/R_high -- so its own inputs are exactly as before: sorted ascending, the 120
    !| residuals are `value(i) = i - 61` for rank `i = 1..120`. With
    !| `calc_quantile_rank(q, n) = q*(n-1)+1`:
    !|   rank(0.25, 120) = 0.25*119 + 1 = 30.75 -> interpolate value(30)=-31, value(31)=-30 at
    !|     fraction 0.75 -> quartile_25 = -31 + 0.75*1 = -30.25
    !|   rank(0.75, 120) = 0.75*119 + 1 = 90.25 -> interpolate value(90)=29, value(91)=30 at
    !|     fraction 0.25 -> quartile_75 = 29 + 0.25*1 = 29.25
    !| IQR = 29.25 - (-30.25) = 59.5. half_bin_width = 59.5 / 8**(1/3) = 59.5/2.0 = 29.75. What DOES
    !| change under Step 3 is what `estimate_bin_count_impl` is fed for its own one-sided
    !| `shared_residual_range` argument: half the new asymmetric span, `(53.05 - (-54.05))/2 =
    !| 53.55` (Step 3's own `half_span` local in `determine_bin_count_occupancy_impl`), not the old
    !| dataset-wide `60.0`. fd_raw = nint(53.55/29.75) = nint(1.8...) = 2 -> fd_bins = 2 (same
    !| result as before Step 3, since 53.55 and 60.0 both round to fd_raw=2 against this
    !| half_bin_width -- a coincidence of this particular fixture, not a general guarantee).
    !| sturges_raw = 1 + nint(log(8)/LOG_2) = 1 + nint(3.0) = 4 -> sturges_bins = 4 (untouched by
    !| Step 3 entirely -- Sturges never used shared_residual_range).
    !| These four diagnostics (sturges_bins, fd_bins, n_pooled_residuals, and the occupancy
    !| triple at whatever M the search itself selects) are independently derived here: the
    !| search's own selected_n_bins is asserted too (M=10, matching the sibling test above), but
    !| every diagnostic assertion below stands on its own arithmetic, not on that search result.
    subroutine test_occupancy_diagnostics_hand_computed()
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 8_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: ierr should be OK")
        call assert_equal_int(n_pooled_residuals, 120_int32, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: n_pooled_residuals")
        call assert_equal_real(shared_residual_range_low, -54.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_diagnostics_hand_computed: shared_residual_range_low")
        call assert_equal_real(shared_residual_range_high, 53.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_diagnostics_hand_computed: shared_residual_range_high")
        call assert_equal_int(sturges_bins, 4_int32, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: sturges_bins")
        call assert_equal_int(fd_bins, 2_int32, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: fd_bins")
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_diagnostics_hand_computed: occupancy should not fail")
        call assert_equal_int(selected_n_bins, 10_int32, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: search should still pick M=10")
        call assert_equal_int(min_bin_occupancy, 10_int32, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: min_bin_occupancy at M=10")
        call assert_equal_int(max_bin_occupancy, 17_int32, &
                              "test_determine_bin_count_occupancy_diagnostics_hand_computed: max_bin_occupancy at M=10")
        call assert_equal_real(mean_bin_occupancy, 12.0_real64, TOL, &
                               "test_determine_bin_count_occupancy_diagnostics_hand_computed: mean_bin_occupancy == 120/10")
    end subroutine test_occupancy_diagnostics_hand_computed

    !> Four sub-cases, each isolating exactly one optional argument's resolved default by
    !| comparing a call with it absent against a call overriding only that one argument (every
    !| other optional either absent in both calls, or pinned to the SAME override in both, so the
    !| observed difference can only be attributed to the one argument actually being varied). Two
    !| of the four (B, C) needed genuinely new fixtures/parameters for Step 3: with a per-neighborhood
    !| percentile-derived range instead of a caller-supplied dataset-wide one, their old pre-Step-3
    !| fixtures no longer isolate the same default -- see each sub-case's own note below.
    !|
    !| (A) min_residuals_per_bin default=10: 20 residuals (every integer in [-10,9]), own
    !|     R_low/R_high = -9.05/8.05 (`rank(0.05,20)=0.05*19+1=1.95` -> interpolate value(1)=-10,
    !|     value(2)=-9 at fraction 0.95 -> R_low = -10+0.95 = -9.05; `rank(0.95,20)=0.95*19+1=19.05`
    !|     -> interpolate value(19)=8, value(20)=9 at fraction 0.05 -> R_high = 8+0.05 = 8.05), give
    !|     min_occ=6 at the default m_min=3 (bins [7,6,7]) -- 6 < 10 (default) FAILS, but 6 >= 5
    !|     (explicit override) PASSES.
    !| (B) m_min default=3: pre-Step-3 this fixture clustered 5 residuals in the extreme upper end
    !|     of a caller-supplied [-10,10] range to leave the lower bins of small M empty. Under
    !|     Step 3 the range is no longer caller-supplied -- it is derived FROM the clustered data
    !|     itself, so it never spans further than the data does, and the old fixture no longer
    !|     produces an empty bin at any M. Replaced with a fixture that keeps this property under a
    !|     percentile-derived range: 4 residuals tightly clustered near 0 (0.0, 0.1, 0.2, 0.3) plus
    !|     one extreme outlier (100.0) -- the outlier still stretches R_high far beyond the cluster
    !|     even though R_high is itself only the 95th percentile, not the outlier's own value.
    !|     Sorted, `rank(0.05,5)=1.2` -> R_low = 0.0 + 0.2*(0.1-0.0) = 0.02; `rank(0.95,5)=4.8` ->
    !|     R_high = 0.3 + 0.8*(100.0-0.3) = 80.06. At the default m_min=3 (bin_width =
    !|     80.04/3 ~= 26.68): the cluster's 4 points all land in bin 1, the outlier (clamped to
    !|     80.06) lands in bin 3, and bin 2 is completely empty -- FAILURE, with
    !|     min_residuals_per_bin=1 explicit (so "admissible" just means "no empty bin"). Starting
    !|     from an explicit m_min=1 instead: M=1 trivially passes (all 5 in one bin), M=2 also
    !|     passes (bin_width=40.02: the 4 clustered points and the clamped outlier split 4/1, no
    !|     empty bin), but M=3 fails the same way as above -- so the search stops advancing at
    !|     M=2, landing on selected_n_bins=2 (not 1: unlike the old fixture, M=2 is also genuinely
    !|     admissible here).
    !| (C) gamma_occupancy default=1.25: reuses test_occupancy_refinement_picks_above_m_valid's own
    !|     244-residual gap fixture (min_residuals_per_bin=1 explicit in both calls, to isolate
    !|     gamma alone; own R_low/R_high = -117.85/116.85, see that test's docstring). The default
    !|     ladder (3,4,5,7,9,12,15,19,24) gives selected_n_bins=24 (verified there). Pre-Step-3 this
    !|     sub-case contrasted gamma_occupancy=3.0's wider ladder (3,9,27) against the default --
    !|     but under the new percentile-derived range, that 3.0 override lands on the SAME answer
    !|     (24) as the default, no longer demonstrating a difference. An explicit
    !|     gamma_occupancy=1.5_real64 instead walks 3,5,8,12,18 (m_valid=12, m_invalid=18) and its
    !|     refinement window {13,...,17} finds selected_n_bins=17 -- a materially different answer,
    !|     confirming the default is genuinely 1.25, not 1.5.
    !| (D) m_max default=120: reuses test_occupancy_reaches_m_max_validly's own 2400-residual dense
    !|     fixture (own R_low/R_high = -1080.05/1079.05, see that test's docstring), comfortably
    !|     occupied (>= 10 per bin) at every M up to 120. Absent, the search reaches the default
    !|     m_max=120 (early return); with an explicit m_max=50 (still comfortably occupied), the
    !|     ladder instead clamps to and returns 50.
    subroutine test_occupancy_defaults_match_issue_suggestions()
        real(real64) :: residuals_a(20), residuals_b(5), residuals_c(244), residuals_d(2400)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i, idx
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        ! (A) min_residuals_per_bin default=10
        do i = 1, 20
            residuals_a(i) = real(i - 11, real64) ! -10, -9, ..., 9
        end do
        call determine_bin_count_occupancy(residuals_a, 20_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)
        call assert_true(occupancy_failed, &
                         "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                         "(A) default min_residuals_per_bin=10 should FAIL this fixture (min_occ=6 < 10)")
        call assert_equal_real(shared_residual_range_low, -9.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                               "(A) shared_residual_range_low == 5th percentile of [-10,9]")
        call assert_equal_real(shared_residual_range_high, 8.05_real64, TOL, &
                               "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                               "(A) shared_residual_range_high == 95th percentile of [-10,9]")
        call determine_bin_count_occupancy(residuals_a, 20_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=5_int32, &
                                           ierr=ierr)
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                          "(A) explicit min_residuals_per_bin=5 should PASS the same fixture (min_occ=6 >= 5)")

        ! (B) m_min default=3 -- cluster + one extreme outlier, see docstring above for why this
        ! fixture replaces the pre-Step-3 one
        residuals_b = [0.0_real64, 0.1_real64, 0.2_real64, 0.3_real64, 100.0_real64]
        call determine_bin_count_occupancy(residuals_b, 5_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           ierr=ierr)
        call assert_true(occupancy_failed, &
                         "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                         "(B) default m_min=3 should FAIL (M=3 has an empty middle bin)")
        call assert_equal_real(shared_residual_range_low, 0.02_real64, TOL, &
                               "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                               "(B) shared_residual_range_low == 5th percentile of the cluster+outlier fixture")
        call assert_equal_real(shared_residual_range_high, 80.06_real64, TOL, &
                               "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                               "(B) shared_residual_range_high == 95th percentile of the cluster+outlier fixture")
        call determine_bin_count_occupancy(residuals_b, 5_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           m_min=1_int32, ierr=ierr)
        call assert_false(occupancy_failed, &
                          "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                          "(B) explicit m_min=1 should PASS, growing as far as M=2")
        call assert_equal_int(selected_n_bins, 2_int32, &
                              "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                              "(B) selected_n_bins should be 2 with m_min=1 (M=1 and M=2 both admissible, M=3 fails)")

        ! (C) gamma_occupancy default=1.25
        idx = 0
        do i = -130, 129
            if (i < 51 .or. i >= 67) then
                idx = idx + 1
                residuals_c(idx) = real(i, real64)
            end if
        end do
        call determine_bin_count_occupancy(residuals_c, 244_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           ierr=ierr)
        call assert_equal_int(selected_n_bins, 24_int32, &
                              "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                              "(C) default gamma_occupancy=1.25 should select M=24")
        call determine_bin_count_occupancy(residuals_c, 244_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           gamma_occupancy=1.5_real64, ierr=ierr)
        call assert_equal_int(selected_n_bins, 17_int32, &
                              "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                              "(C) explicit gamma_occupancy=1.5 should instead select M=17")

        ! (D) m_max default=120
        do i = 1, 2400
            residuals_d(i) = real(i - 1201, real64) ! -1200, -1199, ..., 1199
        end do
        call determine_bin_count_occupancy(residuals_d, 2400_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr)
        call assert_equal_int(selected_n_bins, 120_int32, &
                              "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                              "(D) default m_max=120 should be reached")
        call determine_bin_count_occupancy(residuals_d, 2400_int32, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, m_max=50_int32, ierr=ierr)
        call assert_equal_int(selected_n_bins, 50_int32, &
                              "test_determine_bin_count_occupancy_defaults_match_issue_suggestions: "// &
                              "(D) explicit m_max=50 should instead be reached")
    end subroutine test_occupancy_defaults_match_issue_suggestions

    !> Issue #187's own documented asymmetry between `run_js_comp_test` and
    !| `run_js_comp_test_parameter_search`: THIS routine has no admissibility gate, so a reference
    !| point whose occupancy search fails even at `m_min` still gets a real histogram built and
    !| still contributes to `global_js_divergence` -- it is never rejected or skipped, unlike what
    !| `run_js_comp_test_parameter_search`'s own `check_mean_pmf_min_counts` gate would do to an
    !| entire candidate containing such a point.
    !|
    !| Two reference points, one neighbor per study, 2 studies: point 1 (`x_star=1.0`, gene 1) is
    !| the SAME fixture as the hand-traceable test above (residuals `[-1,1]`/`[-3,3]`,
    !| `min_residuals_per_bin=1` override) -- own `shared_residual_range_low`/`_high` = -2.7/2.7,
    !| own occupancy search FAILS at the default `m_min=3` (bin 2 empty), giving
    !| `n_bins_per_point(1)=3`, `occupancy_failed(1)=.true.`, and (as that test's own docstring
    !| derives) both studies land on the IDENTICAL pmf `[0.5, 0, 0.5]`, so point 1's own JSD is
    !| exactly `0.0` for both studies -- see that test's docstring for the full derivation, not
    !| repeated here. Point 2 (`x_star=5.0`, gene 2) is deliberately data-starved: study 1's two
    !| replicates are both `-3.9`; study 2's are `-3.9`/`3.9` (one of each). Pooled and sorted:
    !| `[-3.9,-3.9,-3.9,3.9]` (`N=4`). `rank(0.05,4)=1.15` -> `R_low=-3.9` (interpolating between
    !| two `-3.9` values); `rank(0.95,4)=3.85` -> `R_high=-3.9+0.85*(3.9-(-3.9))=2.73`. At the
    !| default `m_min=3` over `[-3.9, 2.73]` (bin width `2.21`), the middle bin
    !| (`[-1.69, 0.52)`) is never populated by any of these three-out-of-four-residuals-at--3.9
    !| values, so occupancy fails already at `m_min=3` and `n_bins_per_point(2) = m_min = 3` by
    !| construction (`FAILURE` per Issue #187's own policy) -- coincidentally the same `m=3` this
    !| point's occupancy search would have failed at under the old caller-supplied symmetric range
    !| too, though the range bounds themselves differ.
    !|
    !| At `n_bins_per_point(2)=3`, study 1's own pmf at point 2 is `[1, 0, 0]` (both replicates in
    !| bin 1, `-3.9` sitting exactly at `R_low`), study 2's is `[0.5, 0, 0.5]` (one replicate each
    !| in bins 1 and 3, `3.9` clamped to `R_high=2.73`); their consensus mean pmf is
    !| `[0.75, 0, 0.25]` -- numerically IDENTICAL to what the pre-Step-3 fixture had, since both the
    !| old symmetric and new asymmetric ranges happen to place these particular residuals in the
    !| same relative bins. Working `compute_divergence_per_reference_point_impl`'s own formula out
    !| by hand for each study against that consensus (bin 2 skipped throughout, since `S_mean=0`
    !| there for both) therefore reproduces the exact same pre-Step-3 constants:
    !|
    !| - Study 1: bin 1 contributes `1*ln(1/0.875) + 0.75*ln(0.75/0.875)` (`S_mean=0.875`), bin 3
    !|   contributes `0.25*ln(0.25/0.125)` (`S_mean=0.125`); halved and rescaled by `/LOG_2` gives
    !|   `POINT2_JSD_STUDY1 ~= 0.13792538097002990`.
    !| - Study 2: bin 1 contributes `0.5*ln(0.5/0.625) + 0.75*ln(0.75/0.625)` (`S_mean=0.625`), bin 3
    !|   contributes `0.5*ln(0.5/0.375) + 0.25*ln(0.25/0.375)` (`S_mean=0.375`); halved and rescaled
    !|   gives `POINT2_JSD_STUDY2 ~= 0.048794940695398498`.
    !|
    !| Both values are real, positive, and clearly distinct from each other, from zero, and from
    !| point 1's own (now exactly `0.0`) JSD -- proof this occupancy-failed point is not silently
    !| zeroed, skipped, or coincidentally aliased onto point 1's own value, but genuinely computed
    !| from its own (degenerate) data.
    !|
    !| Both points have `included_n_reps=2` for every study and no NaN anywhere, so
    !| `compute_weighted_global_divergence_impl`'s weights come out equal (`0.5` each: `(2+4)/12`
    !| for either point, `total_sample_count=12`). `global_js_divergence` is therefore exactly
    !| `0.5*0.0 + 0.5*point_2_jsd_study_i` per study -- clearly different from `0.0` alone, which is
    !| what would happen if point 2's occupancy-failed contribution were instead silently rejected
    !| or zero-weighted.
    subroutine test_run_js_comp_test_occupancy_failed_point_still_contributes()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 2, n_neighbors = 1
        real(real64), parameter :: POINT1_JSD = 0.0_real64 ! see hand-traceable test's own docstring
        real(real64), parameter :: POINT2_JSD_STUDY1 = 0.13792538097002990_real64 ! hand-derived, see doc block above
        real(real64), parameter :: POINT2_JSD_STUDY2 = 0.048794940695398498_real64 ! hand-derived, see doc block above
        real(real64), parameter :: EXPECTED_GLOBAL_JSD_STUDY1 = 0.5_real64*POINT1_JSD + 0.5_real64*POINT2_JSD_STUDY1
        real(real64), parameter :: EXPECTED_GLOBAL_JSD_STUDY2 = 0.5_real64*POINT1_JSD + 0.5_real64*POINT2_JSD_STUDY2
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        real(real64) :: residuals(max_n_reps_all_studies, max_n_genes_all_studies, n_studies)
        real(real64) :: x_star(n_points)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points, n_studies)
        integer(int32) :: neighborhood_range(2, n_points, n_studies)
        integer(int32) :: n_bins_per_point(n_points), max_n_bins_per_point
        real(real64) :: shared_residual_range_low(n_points), shared_residual_range_high(n_points)
        logical(c_bool) :: occupancy_failed(n_points)
        integer(int32) :: n_pooled_residuals(n_points), min_bin_occupancy(n_points), max_bin_occupancy(n_points)
        real(real64) :: mean_bin_occupancy(n_points)
        integer(int32) :: sturges_bins(n_points), fd_bins(n_points)
        real(real64) :: pmfs(n_points, MAX_N_BINS, n_studies)
        integer(int32) :: counts(n_points, MAX_N_BINS, n_studies)
        integer(int32) :: included_n_reps(n_points, n_studies)
        real(real64) :: mean_pmf(n_points, MAX_N_BINS)
        integer(int32) :: mean_pmf_counts(n_points, MAX_N_BINS)
        integer(int32) :: mean_pmf_included_n_reps(n_points)
        real(real64) :: js_divergences(n_points, n_studies), weights(n_points, n_studies)
        real(real64) :: global_js_divergence(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        integer(int32) :: ierr

        gene_means(:, 1) = [1.0_real64, 5.0_real64]
        gene_means(:, 2) = [1.0_real64, 5.0_real64]

        ! Gene 1 (point 1's neighbor): well-supported, same fixture as the hand-traceable test.
        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 1, 2) = [-3.0_real64, 3.0_real64]
        ! Gene 2 (point 2's neighbor): deliberately data-starved -- 3 of the 4 pooled residuals sit
        ! at -3.9, so the pooled pool's middle bin is permanently empty regardless of bin count.
        residuals(:, 2, 1) = [-3.9_real64, -3.9_real64]
        residuals(:, 2, 2) = [-3.9_real64, 3.9_real64]

        x_star = [1.0_real64, 5.0_real64]

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, &
                              ierr=ierr, n_permutations=0_int32, random_seed=1_int32, min_residuals_per_bin=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_run_js_comp_test_occupancy_failed_point_still_contributes: ierr should be OK")

        call assert_true(occupancy_failed(1), &
                         "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                         "point 1 now fails occupancy too under the new narrower derived range "// &
                         "(see the hand-traceable test's own docstring)")
        call assert_equal_int(n_bins_per_point(1), 3_int32, &
                              "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                              "point 1's own bin count")

        call assert_true(occupancy_failed(2), &
                         "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                         "point 2's occupancy search fails even at m_min")
        call assert_equal_int(n_bins_per_point(2), 3_int32, &
                              "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                              "point 2's n_bins_per_point == m_min (default 3), per Issue #187's own FAILURE policy")

        call assert_equal_int(max_n_bins_per_point, 3_int32, &
                              "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                              "max_n_bins_per_point: both points now select 3 bins")

        ! The occupancy-failed point still gets a REAL, non-skipped, non-zeroed contribution: its
        ! own weight is positive (both replicates counted, nothing excluded) and its JSD is a real,
        ! hand-derived, distinct-per-study value, not some sentinel or a value coincidentally
        ! aliased onto point 1's own JSD.
        call assert_true(weights(2, 1) > 0.0_real64, &
                         "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                         "point 2 has a positive, non-skipped weight in study 1")
        call assert_true(weights(2, 2) > 0.0_real64, &
                         "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                         "point 2 has a positive, non-skipped weight in study 2")
        call assert_equal_real(js_divergences(2, 1), POINT2_JSD_STUDY1, 1d-9, &
                               "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                               "point 2's own JSD, study 1, is the real, hand-computed value, not a sentinel")
        call assert_equal_real(js_divergences(2, 2), POINT2_JSD_STUDY2, 1d-9, &
                               "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                               "point 2's own JSD, study 2, is the real, hand-computed value, not a sentinel")

        ! The global JSD genuinely reflects point 2's contribution: it clearly differs from point
        ! 1's own JSD alone, which is what would happen if the occupancy-failed point had instead
        ! been silently rejected or zero-weighted.
        call assert_true(abs(global_js_divergence(1) - POINT1_JSD) > 0.01_real64, &
                         "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                         "global JSD, study 1, is measurably changed by point 2's real contribution")
        call assert_true(abs(global_js_divergence(2) - POINT1_JSD) > 0.01_real64, &
                         "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                         "global JSD, study 2, is measurably changed by point 2's real contribution")
        call assert_equal_real(global_js_divergence(1), EXPECTED_GLOBAL_JSD_STUDY1, 1d-9, &
                               "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                               "global JSD, study 1, closed form")
        call assert_equal_real(global_js_divergence(2), EXPECTED_GLOBAL_JSD_STUDY2, 1d-9, &
                               "test_run_js_comp_test_occupancy_failed_point_still_contributes: "// &
                               "global JSD, study 2, closed form")
    end subroutine test_run_js_comp_test_occupancy_failed_point_still_contributes

    !> Compliance-review fix (Issue #187 cleanup): `min_residuals_per_bin`'s `DM_MIN` used to
    !| disagree between this routine (`1`) and `run_js_comp_test_parameter_search` (`0`), even
    !| though both forward the same argument into the same occupancy search -- a caller passing
    !| `0` here was rejected while the same value was accepted (and deliberately relied upon by
    !| several of `run_js_comp_test_parameter_search`'s own tests, e.g.
    !| `test_param_search_single_candidate_bypasses_plateau`) by the sibling entry point. Fixed by
    !| loosening this routine's bound to `0` too, matching the already-correct sibling.
    !|
    !| Reuses `test_occupancy_m_min_itself_invalid_failure`'s exact 5-residual fixture
    !| (`[-9,-5,0,5,9]`, its own R_low/R_high = -8.2/8.2 -- see that test's docstring for the
    !| derivation), which FAILS at the default `min_residuals_per_bin=10` (no bin can ever reach 10
    !| with only 5 residuals) -- but with `min_residuals_per_bin=0_int32` passed explicitly, every
    !| candidate bin count is trivially admissible (`min_occ >= 0` always holds), so the search
    !| never finds an inadmissible candidate. `m_max=3_int32` (equal to the default `m_min`) bounds
    !| the search to its very first candidate via the early-return branch: at `M=3` over
    !| `[-8.2, 8.2]` (bin width 16.4/3 ~= 5.467), the 5 residuals land
    !| `[-9,-5]->bin1 (clamped), [0]->bin2, [5,9]->bin3 (clamped)`, i.e. counts `[2,1,2]` --
    !| numerically the same bin counts as the pre-Step-3 fixture had, since this particular data is
    !| symmetric enough that trimming its own tails to +-8.2 still splits the same way as the old
    !| +-10 range did.
    subroutine test_occupancy_min_residuals_per_bin_zero_accepted()
        integer(int32), parameter :: n_residuals = 5
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        residuals = [-9.0_real64, -5.0_real64, 0.0_real64, 5.0_real64, 9.0_real64]

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, ierr=ierr, &
                                           min_residuals_per_bin=0_int32, m_max=3_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_occupancy_min_residuals_per_bin_zero_accepted: "// &
                              "min_residuals_per_bin=0 must be accepted, not rejected by DM_MIN")
        call assert_false(occupancy_failed, &
                          "test_occupancy_min_residuals_per_bin_zero_accepted: "// &
                          "min_residuals_per_bin=0 trivially satisfies the occupancy criterion everywhere")
        call assert_equal_real(shared_residual_range_low, -8.2_real64, TOL, &
                               "test_occupancy_min_residuals_per_bin_zero_accepted: "// &
                               "shared_residual_range_low == 5th percentile of [-9,-5,0,5,9]")
        call assert_equal_real(shared_residual_range_high, 8.2_real64, TOL, &
                               "test_occupancy_min_residuals_per_bin_zero_accepted: "// &
                               "shared_residual_range_high == 95th percentile of [-9,-5,0,5,9]")
        call assert_equal_int(selected_n_bins, 3_int32, &
                              "test_occupancy_min_residuals_per_bin_zero_accepted: "// &
                              "early return at m_max=3 (bounded to keep the search's first candidate deterministic)")
        call assert_equal_int(n_pooled_residuals, 5_int32, &
                              "test_occupancy_min_residuals_per_bin_zero_accepted: n_pooled_residuals should be 5")
        call assert_equal_int(min_bin_occupancy, 1_int32, &
                              "test_occupancy_min_residuals_per_bin_zero_accepted: min bin count at M=3 is 1 (bin 2)")
        call assert_equal_int(max_bin_occupancy, 2_int32, &
                              "test_occupancy_min_residuals_per_bin_zero_accepted: max bin count at M=3 is 2 (bins 1 and 3)")
        call assert_equal_real(mean_bin_occupancy, 5.0_real64/3.0_real64, TOL, &
                               "test_occupancy_min_residuals_per_bin_zero_accepted: mean_bin_occupancy == 5/3")
    end subroutine test_occupancy_min_residuals_per_bin_zero_accepted

    !> Step 3 (per-neighborhood residual range): confirms shared_residual_range_low/_high are
    !| genuinely asymmetric -- NOT mirror images of each other -- for a residual distribution whose
    !| core is symmetric around zero but whose tail is not. 12 residuals: -5,-4,-3,-2,-1,0,1,2,3,4,5
    !| (symmetric) plus one extreme positive outlier, 50.0. Sorted, with
    !| `calc_quantile_rank(q,n) = q*(n-1)+1`:
    !|   rank(0.05, 12) = 0.05*11 + 1 = 1.55 -> interpolate value(1)=-5, value(2)=-4 at fraction
    !|     0.55 -> R_low = -5 + 0.55*1 = -4.45
    !|   rank(0.95, 12) = 0.95*11 + 1 = 11.45 -> interpolate value(11)=5, value(12)=50 at fraction
    !|     0.45 -> R_high = 5 + 0.45*45 = 25.25
    !| |R_low| = 4.45 and R_high = 25.25 differ by more than 20 -- clearly not mirror images of one
    !| another -- even though the 11 non-outlier residuals are themselves perfectly symmetric,
    !| demonstrating that a single extreme value on one side is enough to pull that side's bound far
    !| out while leaving the other essentially where a symmetric range would have put it. This is
    !| exactly the design Step 3 replaces the old single symmetric shared_residual_range with.
    subroutine test_occupancy_range_asymmetric_skewed_residuals()
        integer(int32), parameter :: n_residuals = 12
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        residuals = [-5.0_real64, -4.0_real64, -3.0_real64, -2.0_real64, -1.0_real64, 0.0_real64, &
                    1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 50.0_real64]

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_occupancy_range_asymmetric_skewed_residuals: ierr should be OK")
        call assert_equal_real(shared_residual_range_low, -4.45_real64, TOL, &
                               "test_occupancy_range_asymmetric_skewed_residuals: "// &
                               "shared_residual_range_low == 5th percentile of the skewed fixture")
        call assert_equal_real(shared_residual_range_high, 25.25_real64, TOL, &
                               "test_occupancy_range_asymmetric_skewed_residuals: "// &
                               "shared_residual_range_high == 95th percentile of the skewed fixture")
        call assert_true(abs(shared_residual_range_low) - shared_residual_range_high < -1.0_real64, &
                         "test_occupancy_range_asymmetric_skewed_residuals: "// &
                         "|shared_residual_range_low| and shared_residual_range_high must NOT be mirror images "// &
                         "(the old symmetric [-R,R] design would have made them equal)")
    end subroutine test_occupancy_range_asymmetric_skewed_residuals

    !> Step 3 (per-neighborhood residual range): a direct hand-computed check of
    !| shared_residual_range_low/_high against calc_quantile_impl's own nearest-rank/interpolation
    !| formula, independent of whatever bin count the occupancy search separately selects (that
    !| search's own output is not asserted here at all -- see the other test_occupancy_range_* and
    !| test_occupancy_* tests for that). 8 residuals, every integer 1..8 (chosen so both quantile
    !| ranks land on a clean fractional index):
    !|   rank(0.05, 8) = 0.05*7 + 1 = 1.35 -> interpolate value(1)=1, value(2)=2 at fraction 0.35
    !|     -> R_low = 1 + 0.35*1 = 1.35
    !|   rank(0.95, 8) = 0.95*7 + 1 = 7.65 -> interpolate value(7)=7, value(8)=8 at fraction 0.65
    !|     -> R_high = 7 + 0.65*1 = 7.65
    subroutine test_occupancy_range_hand_computed_percentile()
        integer(int32), parameter :: n_residuals = 8
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        residuals = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64, 7.0_real64, 8.0_real64]

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, min_residuals_per_bin=1_int32, &
                                           ierr=ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_occupancy_range_hand_computed_percentile: ierr should be OK")
        call assert_equal_real(shared_residual_range_low, 1.35_real64, TOL, &
                               "test_occupancy_range_hand_computed_percentile: "// &
                               "shared_residual_range_low == calc_quantile_impl(0.05) nearest-rank interpolation")
        call assert_equal_real(shared_residual_range_high, 7.65_real64, TOL, &
                               "test_occupancy_range_hand_computed_percentile: "// &
                               "shared_residual_range_high == calc_quantile_impl(0.95) nearest-rank interpolation")
    end subroutine test_occupancy_range_hand_computed_percentile

    !> Step 3's last missing piece: `determine_bin_count_occupancy_exhaustive` is a brute-force
    !| reference implementation of the same per-point bin-count search, testing every candidate `M`
    !| in `[m_min, m_max]` independently instead of stopping at the production routine's first
    !| occupancy failure. On "ordinary" data the two should agree: reuses 11 of the 12 existing
    !| `test_occupancy_*` fixtures' own residual data and non-default optional arguments verbatim
    !| (`test_occupancy_diagnostics_hand_computed` is skipped -- its residuals and range are
    !| numerically identical to `test_occupancy_finds_valid_below_m_max`'s own fixture, since
    !| `max_n_reps_all_studies`/`n_neighbors` never enter the occupancy search itself, only
    !| `estimate_bin_count_impl`'s diagnostic Sturges/FD calculation, so it would just repeat that
    !| same comparison). For each fixture: call `determine_bin_count_occupancy` first (as the
    !| original test already does) to get its own `R_low`/`R_high`/`n_pooled_residuals`, then feed
    !| those captured values directly into `determine_bin_count_occupancy_exhaustive` with the same
    !| `m_min`/`m_max`/`min_residuals_per_bin` (the exhaustive routine has no `gamma_occupancy`, so
    !| that one optional never carries over), and assert `selected_n_bins`/`occupancy_failed` agree.
    !| Independently re-verified via a Python port of both algorithms before writing the assertions
    !| below (not merely assumed from the production routine's own tests), since the production
    !| routine's own Stage 2 refinement window only ever tests integers strictly between `m_valid`
    !| and the first-found `m_invalid` -- it never looks past `m_invalid` at all, so agreement here
    !| is a genuine property of these fixtures, not a logical certainty.
    subroutine test_occupancy_exhaustive_matches_production_on_all_fixtures()
        real(real64) :: r_a(120), r_b(2400), r_c(5), r_d(244), r_e(96), r_f(4), r_g(20), r_h(12), r_i(8)
        integer(int32) :: i, idx
        integer(int32) :: prod_n_bins, exh_n_bins, n_pooled, ierr1, ierr2
        integer(int32) :: min_occ, max_occ, sturges_bins, fd_bins
        real(real64) :: r_low, r_high, mean_occ
        logical(c_bool) :: prod_failed, exh_failed

        do i = 1, 120
            r_a(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do
        do i = 1, 2400
            r_b(i) = real(i - 1201, real64) ! -1200, -1199, ..., 1199
        end do
        r_c = [-9.0_real64, -5.0_real64, 0.0_real64, 5.0_real64, 9.0_real64]
        idx = 0
        do i = -130, 129
            if (i < 51 .or. i >= 67) then
                idx = idx + 1
                r_d(idx) = real(i, real64)
            end if
        end do
        do i = 1, 96
            r_e(i) = real(i - 49, real64) ! -48, -47, ..., 47
        end do
        r_f = ieee_value(1.0_real64, ieee_quiet_nan)
        do i = 1, 20
            r_g(i) = real(i - 11, real64) ! -10, -9, ..., 9
        end do
        r_h = [-5.0_real64, -4.0_real64, -3.0_real64, -2.0_real64, -1.0_real64, 0.0_real64, &
              1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 50.0_real64]
        r_i = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64, 7.0_real64, 8.0_real64]

        ! 1. test_occupancy_finds_valid_below_m_max's own fixture, default args.
        call determine_bin_count_occupancy(r_a, 120_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1)
        call exhaustive_occupancy_sorted(r_a, 120_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 1 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 1 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 1 selected_n_bins agrees")

        ! 2. test_occupancy_reaches_m_max_validly's own fixture, default args.
        call determine_bin_count_occupancy(r_b, 2400_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1)
        call exhaustive_occupancy_sorted(r_b, 2400_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 2 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 2 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 2 selected_n_bins agrees")

        ! 3. test_occupancy_m_min_itself_invalid_failure's own fixture, default args.
        call determine_bin_count_occupancy(r_c, 5_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1)
        call exhaustive_occupancy_sorted(r_c, 5_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 3 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 3 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 3 selected_n_bins agrees")

        ! 4. test_occupancy_min_residuals_per_bin_zero_accepted's own fixture (same as 3),
        !    min_residuals_per_bin=0, m_max=3.
        call determine_bin_count_occupancy(r_c, 5_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           min_residuals_per_bin=0_int32, m_max=3_int32)
        call exhaustive_occupancy_sorted(r_c, 5_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       min_residuals_per_bin=0_int32, m_max=3_int32)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 4 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 4 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 4 selected_n_bins agrees")

        ! 5. test_occupancy_refinement_picks_above_m_valid's own fixture, min_residuals_per_bin=1.
        call determine_bin_count_occupancy(r_d, 244_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           min_residuals_per_bin=1_int32)
        call exhaustive_occupancy_sorted(r_d, 244_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 5 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 5 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 5 selected_n_bins agrees")

        ! 6. test_occupancy_refinement_finds_nothing_above_m_valid's own fixture, min_residuals_per_bin=9.
        call determine_bin_count_occupancy(r_e, 96_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           min_residuals_per_bin=9_int32)
        call exhaustive_occupancy_sorted(r_e, 96_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       min_residuals_per_bin=9_int32)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 6 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 6 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 6 selected_n_bins agrees")

        ! 7. test_occupancy_all_residuals_nan's own fixture, default args -- both routines must
        !    agree on the degenerate n_pooled_residuals=0 FAILURE path.
        call determine_bin_count_occupancy(r_f, 4_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1)
        call exhaustive_occupancy_sorted(r_f, 4_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 7 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 7 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 7 selected_n_bins agrees")

        ! 8. test_occupancy_geometric_step_guarantees_progress reuses fixture 2's own residuals with
        !    gamma_occupancy=1.01 -- gamma has no counterpart on the exhaustive routine (it tests
        !    every M regardless of any growth factor), so only m_min/m_max/min_residuals_per_bin
        !    (all default here) carry over.
        call determine_bin_count_occupancy(r_b, 2400_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           gamma_occupancy=1.01_real64)
        call exhaustive_occupancy_sorted(r_b, 2400_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 8 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 8 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 8 selected_n_bins agrees")

        ! (test_occupancy_diagnostics_hand_computed skipped -- see doc block above for why.)

        ! 9. test_occupancy_defaults_match_issue_suggestions's own sub-case (A) fixture, with the
        !    explicit min_residuals_per_bin=5 override (its second, passing call).
        call determine_bin_count_occupancy(r_g, 20_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           min_residuals_per_bin=5_int32)
        call exhaustive_occupancy_sorted(r_g, 20_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       min_residuals_per_bin=5_int32)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 9 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 9 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 9 selected_n_bins agrees")

        ! 10. test_occupancy_range_asymmetric_skewed_residuals's own fixture, min_residuals_per_bin=1.
        call determine_bin_count_occupancy(r_h, 12_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           min_residuals_per_bin=1_int32)
        call exhaustive_occupancy_sorted(r_h, 12_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 10 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 10 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 10 selected_n_bins agrees")

        ! 11. test_occupancy_range_hand_computed_percentile's own fixture, min_residuals_per_bin=1.
        call determine_bin_count_occupancy(r_i, 8_int32, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, ierr=ierr1, &
                                           min_residuals_per_bin=1_int32)
        call exhaustive_occupancy_sorted(r_i, 8_int32, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr1), ERR_OK, "test_occupancy_exhaustive_matches_production: 11 prod ierr")
        call assert_true(prod_failed .eqv. exh_failed, "test_occupancy_exhaustive_matches_production: 11 occupancy_failed agrees")
        call assert_equal_int(exh_n_bins, prod_n_bins, "test_occupancy_exhaustive_matches_production: 11 selected_n_bins agrees")
    end subroutine test_occupancy_exhaustive_matches_production_on_all_fixtures

    !> The actual point of this routine's existence, demonstrated rather than just claimed: a
    !| hand-verified adversarial fixture where the production routine's geometric-search-then-
    !| refinement algorithm provably misses a larger admissible `M` its own ladder never reaches.
    !| Residuals `{0,5,10,16,22,28,29,40,46,52,56,60}` (12 values), range pinned to the data's exact
    !| min/max via `lower_residual_range_quantile=0.0`/`upper_residual_range_quantile=1.0` (so
    !| `R_low=0`, `R_high=60` exactly, not an interpolated percentile), `m_min=3`, `m_max=6`,
    !| `min_residuals_per_bin=2`.
    !|
    !| Direct enumeration (bin_width = 60/M): `M=3` -> counts `[4,3,5]`, `min_occ=3>=2` admissible.
    !| `M=4` (the production ladder's next rung, `ceil(1.25*3)=3.75->4`) -> counts `[3,4,1,4]`,
    !| `min_occ=1<2` -- FIRST FAILURE, so the production routine stops here: `m_valid=3`,
    !| `m_invalid=4`, the refinement interval strictly between them is empty, `selected_n_bins=3`.
    !| It never tries `M=5` or `M=6` at all. But `M=5` -> counts `[3,2,2,2,3]`, `min_occ=2>=2` --
    !| independently admissible, and LARGER than what production returned. (`M=6` -> counts
    !| `[2,2,3,0,2,3]`, `min_occ=0`, correctly inadmissible, so `5` is genuinely the exhaustive
    !| maximum, not just "a" larger admissible value found by luck.) The exhaustive search, which
    !| never stops early, correctly finds `5`.
    subroutine test_occupancy_exhaustive_diverges_on_adversarial_fixture()
        integer(int32), parameter :: n_residuals = 12
        real(real64) :: residuals(n_residuals)
        integer(int32) :: prod_n_bins, exh_n_bins, n_pooled, ierr1, ierr2
        integer(int32) :: min_occ, max_occ, sturges_bins, fd_bins
        real(real64) :: r_low, r_high, mean_occ
        logical(c_bool) :: prod_failed, exh_failed

        residuals = [0.0_real64, 5.0_real64, 10.0_real64, 16.0_real64, 22.0_real64, 28.0_real64, &
                    29.0_real64, 40.0_real64, 46.0_real64, 52.0_real64, 56.0_real64, 60.0_real64]

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, prod_n_bins, prod_failed, &
                                           r_low, r_high, n_pooled, min_occ, mean_occ, max_occ, sturges_bins, fd_bins, &
                                           ierr=ierr1, m_min=3_int32, m_max=6_int32, min_residuals_per_bin=2_int32, &
                                           lower_residual_range_quantile=0.0_real64, upper_residual_range_quantile=1.0_real64)

        call assert_equal_int(get_err_code(ierr1), ERR_OK, &
                              "test_occupancy_exhaustive_diverges_on_adversarial_fixture: prod ierr")
        call assert_equal_real(r_low, 0.0_real64, TOL, &
                               "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                               "R_low pinned to the data's exact min")
        call assert_equal_real(r_high, 60.0_real64, TOL, &
                               "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                               "R_high pinned to the data's exact max")
        call assert_equal_int(n_pooled, 12_int32, &
                              "test_occupancy_exhaustive_diverges_on_adversarial_fixture: n_pooled_residuals")
        call assert_false(prod_failed, &
                          "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                          "production finds SOME admissible M (just not the largest)")
        call assert_equal_int(prod_n_bins, 3_int32, &
                              "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                              "production stops at M=3, blind to M=5's own admissibility")

        call exhaustive_occupancy_sorted(residuals, n_residuals, n_pooled, r_low, r_high, exh_n_bins, &
                                                       exh_failed, min_occ, mean_occ, max_occ, &
                                                       m_min=3_int32, m_max=6_int32, min_residuals_per_bin=2_int32)

        call assert_false(exh_failed, &
                          "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                          "exhaustive search finds M=5 admissible")
        call assert_equal_int(exh_n_bins, 5_int32, &
                              "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                              "exhaustive correctly finds the true maximum, M=5")
        call assert_equal_int(min_occ, 2_int32, &
                              "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                              "min_bin_occupancy at M=5")
        call assert_equal_int(max_occ, 3_int32, &
                              "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                              "max_bin_occupancy at M=5")

        call assert_not_equal_int(exh_n_bins, prod_n_bins, &
                                  "test_occupancy_exhaustive_diverges_on_adversarial_fixture: "// &
                                  "this IS the intentional divergence this routine exists to catch, not a bug")
    end subroutine test_occupancy_exhaustive_diverges_on_adversarial_fixture

    !> A fresh, non-reused fixture exercising `determine_bin_count_occupancy_exhaustive` directly,
    !| with no dependence on `determine_bin_count_occupancy` at all: `R_low`/`R_high`/
    !| `n_pooled_residuals` are literal, hand-picked values, not derived from any prior call.
    !| 10 residuals `0.5, 1.5, ..., 9.5`, `R_low=0`, `R_high=10` (bin_width = 10/M), `m_min=2`,
    !| `m_max=5`, `min_residuals_per_bin=3`.
    !|
    !| Direct enumeration: `M=2` -> counts `[5,5]`, `min_occ=5` -- admissible, but this is the
    !| SMALLEST candidate tested, not the answer. `M=3` -> counts `[3,4,3]`, `min_occ=3>=3` --
    !| admissible. `M=4` -> counts `[2,3,2,3]`, `min_occ=2<3` -- inadmissible. `M=5` -> counts
    !| `[2,2,2,2,2]`, `min_occ=2<3` -- inadmissible, and this is the LARGEST candidate tested, not
    !| the answer either. The true answer is `M=3`: the largest bin count that is actually
    !| admissible, distinct from both "smallest passing" and "largest tested regardless of
    !| admissibility" -- specifically catches a candidate/scratch-array mixup bug class (e.g.
    !| accidentally reducing over the wrong loop variable, or reusing a stale `candidate_bin_counts`
    !| from a different `trial_m`), independent of whether `do concurrent` or a plain `do` was
    !| chosen for the search itself.
    subroutine test_occupancy_exhaustive_hand_computed_own_correctness()
        integer(int32), parameter :: n_residuals = 10
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, min_bin_occupancy, max_bin_occupancy, ierr
        real(real64) :: mean_bin_occupancy
        logical(c_bool) :: occupancy_failed

        residuals = [0.5_real64, 1.5_real64, 2.5_real64, 3.5_real64, 4.5_real64, 5.5_real64, &
                    6.5_real64, 7.5_real64, 8.5_real64, 9.5_real64]

        call exhaustive_occupancy_sorted(residuals, n_residuals, n_residuals, 0.0_real64, 10.0_real64, &
                                                       selected_n_bins, occupancy_failed, min_bin_occupancy, &
                                                       mean_bin_occupancy, max_bin_occupancy, &
                                                       m_min=2_int32, m_max=5_int32, min_residuals_per_bin=3_int32)

        call assert_false(occupancy_failed, &
                          "test_occupancy_exhaustive_hand_computed_own_correctness: M=2 and M=3 are both admissible")
        call assert_equal_int(selected_n_bins, 3_int32, &
                              "test_occupancy_exhaustive_hand_computed_own_correctness: "// &
                              "true answer M=3 -- neither smallest-passing (2) nor largest-tested (5)")
        call assert_equal_int(min_bin_occupancy, 3_int32, &
                              "test_occupancy_exhaustive_hand_computed_own_correctness: min_bin_occupancy at M=3")
        call assert_equal_int(max_bin_occupancy, 4_int32, &
                              "test_occupancy_exhaustive_hand_computed_own_correctness: max_bin_occupancy at M=3")
        call assert_equal_real(mean_bin_occupancy, 10.0_real64/3.0_real64, TOL, &
                               "test_occupancy_exhaustive_hand_computed_own_correctness: mean_bin_occupancy == 10/3")
    end subroutine test_occupancy_exhaustive_hand_computed_own_correctness

    !> The range and the Sturges/FD diagnostics are those of the occupancy routine on the same
    !| residuals; `m_max < m_min` is raised to `m_min` (m_min = 10, m_max = 5 -> 10, mean 1000/10).
    subroutine test_stone_diagnostics_match_occupancy_routine()
        character(len=*), parameter :: name = "test_stone_diagnostics_match_occupancy_routine: "
        real(real64) :: values(1000), occ_mean, occ_low, occ_high
        integer(int32) :: labels(1000), occ_n_bins, occ_n_pooled, occ_min, occ_max, occ_sturges, occ_fd, ierr
        logical(c_bool) :: occ_failed
        type(stone_outputs) :: out

        call logistic_fixture(values, labels)
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 10_int32, &
                       0.05_real64, 0.95_real64, out)
        call determine_bin_count_occupancy(values, 1000_int32, 1_int32, 1_int32, occ_n_bins, occ_failed, occ_low, &
                                           occ_high, occ_n_pooled, occ_min, occ_mean, occ_max, occ_sturges, occ_fd, &
                                           ierr=ierr)
        call assert_equal_real(out%range_low, occ_low, 0.0_real64, name//"R_low == occupancy routine")
        call assert_equal_real(out%range_high, occ_high, 0.0_real64, name//"R_high == occupancy routine")
        call assert_equal_int(out%n_pooled, occ_n_pooled, name//"n_pooled == occupancy routine")
        call assert_equal_int(out%sturges, occ_sturges, name//"Sturges == occupancy routine")
        call assert_equal_int(out%fd, occ_fd, name//"FD == occupancy routine")

        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 10_int32, 5_int32, 0_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_false(out%failed, name//"m_max < m_min: not failed")
        call assert_equal_int(out%n_bins, 10_int32, name//"m_max raised to m_min: only m=10 tested")
        call assert_equal_real(out%mean_occ, 100.0_real64, TOL, name//"mean occupancy 1000/10")
    end subroutine test_stone_diagnostics_match_occupancy_routine

    !> run_js_comp_test with `bin_count_mode` omitted and with MODE_BIN_COUNT_OCCUPANCY passed
    !| explicitly gives identical outputs, exactly (golden fixture, floor 3, 300 permutations,
    !| seed 7) -- and those are the golden capture's bin counts 6/5/3.
    subroutine test_run_js_comp_test_bin_count_mode_default_is_occupancy()
        character(len=*), parameter :: name = "test_run_js_comp_test_bin_count_mode_default_is_occupancy: "
        integer(int32) :: idx_a(4, 3, 3), idx_b(4, 3, 3), bins_a(3), bins_b(3), pooled_a(3), pooled_b(3)
        integer(int32) :: min_a(3), min_b(3), max_a(3), max_b(3), st_a(3), st_b(3), fd_a(3), fd_b(3)
        integer(int32) :: counts_a(3, MAX_N_BINS, 3), counts_b(3, MAX_N_BINS, 3), ierr_a, ierr_b
        logical(c_bool) :: failed_a(3), failed_b(3)
        real(real64) :: low_a(3), low_b(3), high_a(3), high_b(3), mean_a(3), mean_b(3)
        real(real64) :: pmfs_a(3, MAX_N_BINS, 3), pmfs_b(3, MAX_N_BINS, 3), js_a(3, 3), js_b(3, 3), w_a(3, 3), w_b(3, 3)
        real(real64) :: g_a(3), g_b(3), p_a(3), p_b(3), po_a(3), po_b(3)

        call run_golden_with_mode(idx_a, bins_a, failed_a, low_a, high_a, pooled_a, min_a, mean_a, max_a, st_a, fd_a, &
                                  pmfs_a, counts_a, js_a, w_a, g_a, p_a, po_a, ierr_a, 3_int32, 300_int32)
        call run_golden_with_mode(idx_b, bins_b, failed_b, low_b, high_b, pooled_b, min_b, mean_b, max_b, st_b, fd_b, &
                                  pmfs_b, counts_b, js_b, w_b, g_b, p_b, po_b, ierr_b, 3_int32, 300_int32, &
                                  bin_count_mode=MODE_BIN_COUNT_OCCUPANCY)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"explicit: ierr")
        call assert_equal_array_int(bins_a, [6, 5, 3], 3_int32, name//"omitted: the golden bin counts")
        call assert_equal_array_int(bins_b, bins_a, 3_int32, name//"n_bins_per_point")
        call assert_equal_array_logical(failed_b, failed_a, 3_int32, name//"occupancy_failed")
        call assert_equal_array_real(low_b, low_a, 3_int32, 0.0_real64, name//"R_low")
        call assert_equal_array_real(high_b, high_a, 3_int32, 0.0_real64, name//"R_high")
        call assert_equal_array_int(pooled_b, pooled_a, 3_int32, name//"n_pooled_residuals")
        call assert_equal_array_int(min_b, min_a, 3_int32, name//"min occupancy")
        call assert_equal_array_real(mean_b, mean_a, 3_int32, 0.0_real64, name//"mean occupancy")
        call assert_equal_array_int(max_b, max_a, 3_int32, name//"max occupancy")
        call assert_equal_array_int(st_b, st_a, 3_int32, name//"Sturges")
        call assert_equal_array_int(fd_b, fd_a, 3_int32, name//"Freedman-Diaconis")
        ! Rows past the widest bin count are never written, so only rows 1:6 are compared.
        block
            integer(int32) :: counts_slab_a(3, 6, 3), counts_slab_b(3, 6, 3)
            real(real64) :: pmfs_slab_a(3, 6, 3), pmfs_slab_b(3, 6, 3)

            counts_slab_a = counts_a(:, 1:6, :)
            counts_slab_b = counts_b(:, 1:6, :)
            pmfs_slab_a = pmfs_a(:, 1:6, :)
            pmfs_slab_b = pmfs_b(:, 1:6, :)
            call assert_equal_array_int(counts_slab_b, counts_slab_a, 6_int32*9_int32, name//"counts")
            call assert_equal_array_real(pmfs_slab_b, pmfs_slab_a, 6_int32*9_int32, 0.0_real64, name//"pmfs")
        end block
        call assert_equal_array_real(js_b, js_a, 9_int32, 0.0_real64, name//"js_divergences")
        call assert_equal_array_real(w_b, w_a, 9_int32, 0.0_real64, name//"weights")
        call assert_equal_array_real(g_b, g_a, 3_int32, 0.0_real64, name//"global_js_divergence")
        call assert_equal_array_real(p_b, p_a, 3_int32, 0.0_real64, name//"p_values")
        call assert_equal_array_real(po_b, po_a, 3_int32, 0.0_real64, name//"p_values_observed_consensus")
    end subroutine test_run_js_comp_test_bin_count_mode_default_is_occupancy

    !> determine_bin_count_occupancy rejects a reversed residual-range quantile pair (lower 0.95,
    !| upper 0.05) at the upper quantile's position (20 in the plain wrapper), on
    !| test_occupancy_finds_valid_below_m_max's fixture (-60..59).
    subroutine test_occupancy_rejects_reversed_residual_range_quantiles()
        character(len=*), parameter :: name = "test_occupancy_rejects_reversed_residual_range_quantiles: "
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, &
                                           lower_residual_range_quantile=0.95_real64, &
                                           upper_residual_range_quantile=0.05_real64, ierr=ierr)

        call assert_err(ierr, ERR_INVALID_INPUT, name//"upper quantile below lower quantile is rejected", 20_int32)
    end subroutine test_occupancy_rejects_reversed_residual_range_quantiles

    !> Equal residual-range quantiles (0.5/0.5) still pass validation: the bound on the upper
    !| quantile is inclusive (at least the lower quantile). This documents that the degenerate,
    !| zero-width case (R_low == R_high, every residual clamped into bin 1) is still accepted; only a
    !| strictly reversed pair is rejected.
    subroutine test_occupancy_accepts_equal_residual_range_quantiles()
        character(len=*), parameter :: name = "test_occupancy_accepts_equal_residual_range_quantiles: "
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, &
                                           lower_residual_range_quantile=0.5_real64, &
                                           upper_residual_range_quantile=0.5_real64, ierr=ierr)

        call assert_err(ierr, ERR_OK, name//"equal quantiles pass validation")
        call assert_equal_real(shared_residual_range_low, shared_residual_range_high, TOL, &
                               name//"equal quantiles give a zero-width range")
    end subroutine test_occupancy_accepts_equal_residual_range_quantiles

    !> A Fortran caller who passes only upper_residual_range_quantile (lower omitted) runs normally:
    !| the wrapper hands the absent lower quantile on as the validator's absent `min`, and the
    !| implementation falls back to the default lower quantile 0.05. On -60..59:
    !| rank(0.9, 120) = 0.9*119 + 1 = 108.1 -> value(108)=47, value(109)=48 at fraction 0.1 ->
    !| R_high = 47.1; R_low stays the default 5th percentile, -54.05 (see
    !| test_occupancy_finds_valid_below_m_max).
    subroutine test_occupancy_upper_quantile_only()
        character(len=*), parameter :: name = "test_occupancy_upper_quantile_only: "
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, &
                                           upper_residual_range_quantile=0.9_real64, ierr=ierr)

        call assert_err(ierr, ERR_OK, name//"upper quantile alone passes validation")
        call assert_equal_real(shared_residual_range_low, -54.05_real64, TOL, &
                               name//"R_low is the default 5th percentile")
        call assert_equal_real(shared_residual_range_high, 47.1_real64, TOL, &
                               name//"R_high is the 90th percentile")
    end subroutine test_occupancy_upper_quantile_only

    !> The expert tier validates the quantile order too: determine_bin_count_occupancy_expert rejects
    !| a reversed pair (lower 0.95, upper 0.05) at the upper quantile's position (22 in the expert
    !| wrapper, which also takes pooled_residuals_perm and tmp_bin_counts).
    subroutine test_occupancy_expert_rejects_reversed_residual_range_quantiles()
        character(len=*), parameter :: name = "test_occupancy_expert_rejects_reversed_residual_range_quantiles: "
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: residuals_perm(n_residuals), tmp_bin_counts(MAX_N_BINS)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59, already ascending
            residuals_perm(i) = i
        end do

        call determine_bin_count_occupancy_expert(residuals, residuals_perm, n_residuals, 1_int32, 1_int32, &
                                                  selected_n_bins, occupancy_failed, shared_residual_range_low, &
                                                  shared_residual_range_high, n_pooled_residuals, min_bin_occupancy, &
                                                  mean_bin_occupancy, max_bin_occupancy, sturges_bins, fd_bins, &
                                                  tmp_bin_counts, lower_residual_range_quantile=0.95_real64, &
                                                  upper_residual_range_quantile=0.05_real64, ierr=ierr)

        call assert_err(ierr, ERR_INVALID_INPUT, name//"upper quantile below lower quantile is rejected", 22_int32)
    end subroutine test_occupancy_expert_rejects_reversed_residual_range_quantiles

    !> Documents a KNOWN LIMITATION, not desired behaviour: the quantile-order check lives on
    !| upper_residual_range_quantile and names lower_residual_range_quantile as its bound, so it
    !| only runs when both are passed. A Fortran caller who omits `upper` and passes `lower = 0.97`
    !| (above the default upper 0.95) is still accepted with ierr OK, and gets R_low above R_high
    !| (the collapsed-histogram case the check exists to stop). Python and R always pass both
    !| quantiles, so only Fortran callers can reach this. If the generator ever substitutes an
    !| absent optional's default into a bound, this test should flip to expecting
    !| ERR_INVALID_INPUT.
    subroutine test_occupancy_known_limitation_lower_only_above_default_upper()
        character(len=*), parameter :: name = "test_occupancy_known_limitation_lower_only_above_default_upper: "
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: occupancy_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
        end do

        call determine_bin_count_occupancy(residuals, n_residuals, 1_int32, 1_int32, selected_n_bins, &
                                           occupancy_failed, shared_residual_range_low, shared_residual_range_high, &
                                           n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                                           max_bin_occupancy, sturges_bins, fd_bins, &
                                           lower_residual_range_quantile=0.97_real64, ierr=ierr)

        call assert_err(ierr, ERR_OK, name//"lower above the default upper is (still) accepted when upper is omitted")
        call assert_true(shared_residual_range_low > shared_residual_range_high, &
                         name//"and the range is reversed (R_low > R_high)")
    end subroutine test_occupancy_known_limitation_lower_only_above_default_upper

end module mod_test_determine_bin_count_occupancy

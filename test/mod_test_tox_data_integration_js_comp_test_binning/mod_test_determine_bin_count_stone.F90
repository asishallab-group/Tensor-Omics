!> The `determine_bin_count_stone` cases of the `tox_data_integration_js_comp_test_binning` suite.
module mod_test_determine_bin_count_stone
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_stone, determine_bin_count_stone_expert
    use tox_data_integration_js_comp_test_impl, only: group_sorted_perm_by_study, MODE_BIN_COUNT_OCCUPANCY, &
                                                      MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                      MODE_BIN_COUNT_STONE_POOLED, MAX_N_BINS
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use f42_stats_impl, only: sorted_bin_counts, histogram_bin_counts
    use tox_errors
    use mod_test_js_comp_test_binning_fixtures, only: assert_block_ordered_like, assert_point_matches_stone, &
                                                      brute_force_stone_argmin, build_run_js_comp_test_golden_fixture, &
                                                      lcg_values, logistic_fixture, loo_stone_score, &
                                                      run_golden_with_mode, run_stone, stone_outputs, &
                                                      stone_reference_point, theorem2_score, TOL
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_determine_bin_count_stone

contains

    !> Get array of all available tests.
    function get_all_tests_determine_bin_count_stone() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(21))
        all_tests(1) = test_case("test_stone_theorem2_hand_computed_per_mode", &
                                  test_stone_theorem2_hand_computed_per_mode)
        all_tests(2) = test_case("test_stone_matches_brute_force_leave_one_out", &
                                  test_stone_matches_brute_force_leave_one_out)
        all_tests(3) = test_case("test_stone_scores_inside_residuals_not_clamped", &
                                  test_stone_scores_inside_residuals_not_clamped)
        all_tests(4) = test_case("test_stone_tie_goes_to_smaller_m", test_stone_tie_goes_to_smaller_m)
        all_tests(5) = test_case("test_stone_floor_binds", test_stone_floor_binds)
        all_tests(6) = test_case("test_stone_no_admissible_m_fails", test_stone_no_admissible_m_fails)
        all_tests(7) = test_case("test_stone_all_residuals_nan_fails", test_stone_all_residuals_nan_fails)
        all_tests(8) = test_case("test_stone_zero_range_fails", test_stone_zero_range_fails)
        all_tests(9) = test_case("test_stone_skips_study_with_fewer_than_two_inside", &
                                  test_stone_skips_study_with_fewer_than_two_inside)
        all_tests(10) = test_case("test_stone_all_studies_below_two_inside_fails", &
                                  test_stone_all_studies_below_two_inside_fails)
        all_tests(11) = test_case("test_stone_pooled_total_below_two_fails", test_stone_pooled_total_below_two_fails)
        all_tests(12) = test_case("test_stone_shuffled_labels_match_contiguous", &
                                  test_stone_shuffled_labels_match_contiguous)
        all_tests(13) = test_case("test_stone_rejects_non_stone_mode", test_stone_rejects_non_stone_mode)
        all_tests(14) = test_case("test_stone_expert_matches_plain", test_stone_expert_matches_plain)
        all_tests(15) = test_case("test_stone_m_max_at_max_n_bins", test_stone_m_max_at_max_n_bins)
        all_tests(16) = test_case("test_group_sorted_perm_matches_sort_per_block", &
                                  test_group_sorted_perm_matches_sort_per_block)
        all_tests(17) = test_case("test_run_js_comp_test_bin_count_mode_default_is_stone_equal", &
                                  test_run_js_comp_test_bin_count_mode_default_is_stone_equal)
        all_tests(18) = test_case("test_run_js_comp_test_stone_matches_standalone", &
                                  test_run_js_comp_test_stone_matches_standalone)
        all_tests(19) = test_case("test_run_js_comp_test_stone_ignores_gamma", &
                                  test_run_js_comp_test_stone_ignores_gamma)
        all_tests(20) = test_case("test_stone_matches_brute_force_with_outside_values", &
                                  test_stone_matches_brute_force_with_outside_values)
        all_tests(21) = test_case("test_stone_rejects_reversed_residual_range_quantiles", &
                                  test_stone_rejects_reversed_residual_range_quantiles)
    end function get_all_tests_determine_bin_count_stone

    !> Theorem 2 by hand. Study 1 = {0, 3, 3}, study 2 = {11, 12}; with the quantiles 0 and 1 the
    !| range is [0, 12] (R = 12, every value inside), m in [1, 6], no floor. In the evaluated form
    !| `J = m*(2n^2 - (n+1)Q)/(R(n-1)n^2)`, Q = sum of squared counts:
    !|   study 1 (n=3): m<=3 all in bin 1, Q=9 -> J1 = -m/12; m>=4 counts (1,2), Q=5 -> J1 = -m/108
    !|   study 2 (n=2): always one bin, Q=4 -> J2 = -m/12
    !|   equal  = J1 + J2:     m=1..6: -1/6, -1/3, -1/2, -10/27, -25/54, -5/9  -> argmin m=6
    !|   size   = 3J1 + 2J2:   m=1..6: -5/12, -5/6, -5/4, -7/9, -35/36, -7/6   -> argmin m=3
    !|   pooled (n=5): Q = 25, 13, 13, 9, 9, 9 -> J = -1/12, -7/150, -7/100, -1/75, -1/60, -1/50
    !|                                                                          -> argmin m=1
    !| The three modes pick three different bin counts. The pooled clamped histogram at the chosen
    !| m gives the diagnostics: m=6 bins (1,2,0,0,0,2) -> min 0, max 2; m=3 (3,0,2) -> 0, 3;
    !| m=1 (5) -> 5, 5. The brute-force leave-one-out helper reproduces the hand values.
    subroutine test_stone_theorem2_hand_computed_per_mode()
        character(len=*), parameter :: name = "test_stone_theorem2_hand_computed_per_mode: "
        real(real64) :: values(5), all_inside(5)
        integer(int32) :: labels(5)
        type(stone_outputs) :: out
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        logical(c_bool) :: failed
        real(real64) :: range_low, range_high, mean_occ

        values = [0.0_real64, 3.0_real64, 3.0_real64, 12.0_real64, 11.0_real64]
        labels = [1_int32, 1_int32, 1_int32, 2_int32, 2_int32]
        all_inside = values

        call assert_equal_real(loo_stone_score(values(1:3), 0.0_real64, 12.0_real64, 2_int32), -1.0_real64/6.0_real64, &
                               TOL, name//"leave-one-out J1(2) == -2/12")
        call assert_equal_real(loo_stone_score(values(1:3), 0.0_real64, 12.0_real64, 6_int32), -1.0_real64/18.0_real64, &
                               TOL, name//"leave-one-out J1(6) == -6/108")
        call assert_equal_real(loo_stone_score(values(4:5), 0.0_real64, 12.0_real64, 6_int32), -0.5_real64, &
                               TOL, name//"leave-one-out J2(6) == -6/12")
        call assert_equal_real(loo_stone_score(all_inside, 0.0_real64, 12.0_real64, 1_int32), -1.0_real64/12.0_real64, &
                               TOL, name//"leave-one-out pooled J(1) == -1/12")
        call assert_equal_real(loo_stone_score(all_inside, 0.0_real64, 12.0_real64, 4_int32), -1.0_real64/75.0_real64, &
                               TOL, name//"leave-one-out pooled J(4) == -1/75")

        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_EQUAL, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"equal: ierr OK")
        call assert_false(out%failed, name//"equal: not failed")
        call assert_equal_int(out%n_bins, 6_int32, name//"equal picks m=6")
        call assert_equal_int(out%min_occ, 0_int32, name//"equal: min occupancy at m=6")
        call assert_equal_int(out%max_occ, 2_int32, name//"equal: max occupancy at m=6")
        call assert_equal_real(out%mean_occ, 5.0_real64/6.0_real64, TOL, name//"equal: mean occupancy 5/6")
        call assert_equal_real(out%range_low, 0.0_real64, TOL, name//"R_low = min")
        call assert_equal_real(out%range_high, 12.0_real64, TOL, name//"R_high = max")
        call assert_equal_int(out%n_pooled, 5_int32, name//"n_pooled")

        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, 1_int32, 6_int32, 0_int32, &
                       0.0_real64, 1.0_real64, out)
        call assert_false(out%failed, name//"size-weighted: not failed")
        call assert_equal_int(out%n_bins, 3_int32, name//"size-weighted picks m=3")
        call assert_equal_int(out%min_occ, 0_int32, name//"size-weighted: min occupancy at m=3")
        call assert_equal_int(out%max_occ, 3_int32, name//"size-weighted: max occupancy at m=3")

        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_POOLED, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_false(out%failed, name//"pooled: not failed")
        call assert_equal_int(out%n_bins, 1_int32, name//"pooled picks m=1")
        call assert_equal_int(out%min_occ, 5_int32, name//"pooled: min occupancy at m=1")
        call assert_equal_int(out%max_occ, 5_int32, name//"pooled: max occupancy at m=1")

        ! bin_count_mode omitted: the default is the equal-weight mode.
        call determine_bin_count_stone(values, 5_int32, labels, 2_int32, 1_int32, 1_int32, n_bins, failed, range_low, &
                                       range_high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, m_min=1_int32, &
                                       m_max=6_int32, min_residuals_per_bin=0_int32, &
                                       lower_residual_range_quantile=0.0_real64, &
                                       upper_residual_range_quantile=1.0_real64, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"default mode: ierr OK")
        call assert_equal_int(n_bins, 6_int32, name//"default mode == equal weights (m=6)")
    end subroutine test_stone_theorem2_hand_computed_per_mode

    !> On pseudo-random data (3 studies of 7, 12 and 20 values, quantiles 0 and 1 so every value is
    !| inside, no floor, m in [1, 15]), every mode picks the argmin of the brute-force leave-one-out
    !| score, for 4 seeds.
    subroutine test_stone_matches_brute_force_leave_one_out()
        character(len=*), parameter :: name = "test_stone_matches_brute_force_leave_one_out: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        real(real64) :: values(39)
        integer(int32) :: labels(39), i_seed, i_mode, expected
        type(stone_outputs) :: out
        character(len=16) :: case_text

        labels(1:7) = 1_int32
        labels(8:19) = 2_int32
        labels(20:39) = 3_int32
        do i_seed = 1, 4
            call lcg_values(int(1000*i_seed, int64), -3.0_real64, 7.0_real64, values)
            do i_mode = 1, 3
                write (case_text, '(a,i0,a,i0)') "seed ", i_seed, " mode ", modes(i_mode)
                call run_stone(values, labels, 3_int32, modes(i_mode), 1_int32, 15_int32, 0_int32, 0.0_real64, &
                               1.0_real64, out)
                call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK, "//trim(case_text))
                call assert_false(out%failed, name//"not failed, "//trim(case_text))
                expected = brute_force_stone_argmin(values, labels, 3_int32, modes(i_mode), out%range_low, &
                                                    out%range_high, 1_int32, 15_int32)
                call assert_equal_int(out%n_bins, expected, name//"argmin == brute force, "//trim(case_text))
            end do
        end do
    end subroutine test_stone_matches_brute_force_leave_one_out

    !> Regression guard: Stone is scored on the residuals inside [R_low, R_high] only. On the
    !| logistic fixture (default 5 %/95 % range, m in [3, 120], no floor), Theorem 2 on the clamped
    !| histograms (`histogram_bin_counts`, n = 1000) keeps falling and picks m_max = 120, while
    !| the inside-only scoring picks m = 8. The routine must pick 8.
    subroutine test_stone_scores_inside_residuals_not_clamped()
        character(len=*), parameter :: name = "test_stone_scores_inside_residuals_not_clamped: "
        real(real64) :: values(1000), score, best_clamped_score, best_inside_score
        integer(int32) :: labels(1000), perm(1000), hist(120), counts(120), m, min_occ, n_below, n_inside
        integer(int32) :: best_clamped_m, best_inside_m
        type(stone_outputs) :: out

        call logistic_fixture(values, labels)
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 0_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK")
        call assert_false(out%failed, name//"not failed")
        call assert_equal_int(out%n_bins, 8_int32, name//"inside-only scoring picks m=8")

        call init_perm(perm)
        call sort_array_heapsort(values, perm)
        best_clamped_m = -1_int32
        best_inside_m = -1_int32
        best_clamped_score = huge(1.0_real64)
        best_inside_score = huge(1.0_real64)
        do m = 3, 120
            call histogram_bin_counts(values, perm, 1000_int32, 1000_int32, out%range_low, out%range_high, m, &
                                      hist(1:m), min_occ)
            score = theorem2_score(hist(1:m), 1000_int32, out%range_high - out%range_low)
            if (score < best_clamped_score) then
                best_clamped_score = score
                best_clamped_m = m
            end if
            call sorted_bin_counts(values, 1000_int32, perm, 1000_int32, out%range_low, out%range_high, m, &
                                   counts(1:m), n_below, n_inside)
            score = theorem2_score(counts(1:m), n_inside, out%range_high - out%range_low)
            if (score < best_inside_score) then
                best_inside_score = score
                best_inside_m = m
            end if
        end do
        call assert_equal_int(best_clamped_m, 120_int32, name//"scoring the clamped histogram would pick m_max")
        call assert_equal_int(best_inside_m, out%n_bins, name//"the routine matches inside-only Theorem 2")
        call assert_equal_int(n_inside, 900_int32, name//"900 of 1000 values inside the 5-95 % range")
    end subroutine test_stone_scores_inside_residuals_not_clamped

    !> Ties go to the smaller bin count. One study {0, 1, 1, 8, 8, 8, 8, 10, 12}, quantiles 0 and
    !| 1 (R = 12), no floor, n = 9:
    !|   m = 3: counts (3, 0, 6), Q = 45, 2n^2 - (n+1)Q = 162 - 450 = -288, J = 3*(-288)/(12*8*81) = -1/9
    !|   m = 8: counts (3, 0, 0, 0, 0, 4, 1, 1), Q = 27, 162 - 270 = -108, J = 8*(-108)/(12*8*81) = -1/9
    !| and every other m in [1, 8] scores higher (Python, exact fractions). Both products m*D are
    !| -864, so the two scores are bit-equal. The search picks 3; with m_min = 4 it picks 8.
    subroutine test_stone_tie_goes_to_smaller_m()
        character(len=*), parameter :: name = "test_stone_tie_goes_to_smaller_m: "
        real(real64) :: values(9)
        integer(int32) :: labels(9)
        type(stone_outputs) :: out

        values = [0.0_real64, 1.0_real64, 1.0_real64, 8.0_real64, 8.0_real64, 8.0_real64, 8.0_real64, 10.0_real64, &
                  12.0_real64]
        labels = 1_int32
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 1_int32, 8_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_equal_int(out%n_bins, 3_int32, name//"tie between m=3 and m=8 -> 3")
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_POOLED, 1_int32, 8_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_equal_int(out%n_bins, 3_int32, name//"pooled (same single study): tie -> 3")
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 4_int32, 8_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_equal_int(out%n_bins, 8_int32, name//"without m=3, the other tied minimum m=8 wins")
    end subroutine test_stone_tie_goes_to_smaller_m

    !> The `min_residuals_per_bin` floor on the pooled clamped histogram binds. Logistic fixture,
    !| default range and bin counts. The free argmin is m = 8, whose clamped histogram has min 87
    !| and max 176. Floor 0 and floor 87 (exactly at the minimum: admissible) keep m = 8; floor 90
    !| rules m = 8 out and the best admissible bin count is m = 7 (min 109, max 206). The
    !| reported occupancy equals `histogram_bin_counts` at the chosen m.
    subroutine test_stone_floor_binds()
        character(len=*), parameter :: name = "test_stone_floor_binds: "
        real(real64) :: values(1000)
        integer(int32) :: labels(1000), perm(1000), hist(120), min_occ
        type(stone_outputs) :: out

        call logistic_fixture(values, labels)
        call init_perm(perm)
        call sort_array_heapsort(values, perm)

        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 0_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_equal_int(out%n_bins, 8_int32, name//"floor 0 reproduces the free argmin m=8")
        call assert_equal_int(out%min_occ, 87_int32, name//"min occupancy at m=8")
        call assert_equal_int(out%max_occ, 176_int32, name//"max occupancy at m=8")
        call assert_equal_real(out%mean_occ, 125.0_real64, TOL, name//"mean occupancy 1000/8")
        call histogram_bin_counts(values, perm, 1000_int32, 1000_int32, out%range_low, out%range_high, 8_int32, &
                                  hist(1:8), min_occ)
        call assert_equal_int(out%min_occ, minval(hist(1:8)), name//"min occupancy == histogram_bin_counts at m=8")
        call assert_equal_int(out%max_occ, maxval(hist(1:8)), name//"max occupancy == histogram_bin_counts at m=8")

        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 87_int32, &
                       0.05_real64, 0.95_real64, out)
        call assert_equal_int(out%n_bins, 8_int32, name//"floor 87 == min occupancy: m=8 still admissible")

        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 90_int32, &
                       0.05_real64, 0.95_real64, out)
        call assert_false(out%failed, name//"floor 90: not failed")
        call assert_equal_int(out%n_bins, 7_int32, name//"floor 90 rules out m=8, best admissible m=7")
        call histogram_bin_counts(values, perm, 1000_int32, 1000_int32, out%range_low, out%range_high, 7_int32, &
                                  hist(1:7), min_occ)
        call assert_equal_int(out%min_occ, minval(hist(1:7)), name//"min occupancy == histogram_bin_counts at m=7")
        call assert_equal_int(out%max_occ, maxval(hist(1:7)), name//"max occupancy == histogram_bin_counts at m=7")
        call assert_equal_int(out%min_occ, 109_int32, name//"min occupancy at m=7")
        call assert_equal_int(out%max_occ, 206_int32, name//"max occupancy at m=7")
    end subroutine test_stone_floor_binds

    !> No bin count passes the floor (1001 > every bin of 1000 residuals): the search fails, with
    !| m_min and zero occupancy, while the range and n_pooled are still reported.
    subroutine test_stone_no_admissible_m_fails()
        character(len=*), parameter :: name = "test_stone_no_admissible_m_fails: "
        real(real64) :: values(1000)
        integer(int32) :: labels(1000)
        type(stone_outputs) :: out

        call logistic_fixture(values, labels)
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 1001_int32, &
                       0.05_real64, 0.95_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK")
        call assert_true(out%failed, name//"failed")
        call assert_equal_int(out%n_bins, 3_int32, name//"selected = m_min")
        call assert_equal_int(out%min_occ, 0_int32, name//"min occupancy 0")
        call assert_equal_int(out%max_occ, 0_int32, name//"max occupancy 0")
        call assert_equal_real(out%mean_occ, 0.0_real64, TOL, name//"mean occupancy 0")
        call assert_equal_int(out%n_pooled, 1000_int32, name//"n_pooled still reported")
        call assert_true(logical(out%range_high > out%range_low, kind=c_bool), name//"range still reported")
    end subroutine test_stone_no_admissible_m_fails

    !> Every residual NaN: failed, m_min, range 0/0, n_pooled 0, Sturges/FD fall back to 1.
    subroutine test_stone_all_residuals_nan_fails()
        character(len=*), parameter :: name = "test_stone_all_residuals_nan_fails: "
        real(real64) :: values(4)
        integer(int32) :: labels(4)
        type(stone_outputs) :: out

        values = ieee_value(1.0_real64, ieee_quiet_nan)
        labels = [1_int32, 2_int32, 1_int32, 2_int32]
        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 10_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK")
        call assert_true(out%failed, name//"failed")
        call assert_equal_int(out%n_bins, 3_int32, name//"selected = m_min")
        call assert_equal_int(out%n_pooled, 0_int32, name//"n_pooled 0")
        call assert_equal_real(out%range_low, 0.0_real64, TOL, name//"R_low 0")
        call assert_equal_real(out%range_high, 0.0_real64, TOL, name//"R_high 0")
        call assert_equal_int(out%min_occ, 0_int32, name//"min occupancy 0")
        call assert_equal_int(out%max_occ, 0_int32, name//"max occupancy 0")
        call assert_equal_int(out%sturges, 1_int32, name//"Sturges falls back to 1")
        call assert_equal_int(out%fd, 1_int32, name//"FD falls back to 1")
    end subroutine test_stone_all_residuals_nan_fails

    !> Every residual equal: the range has width 0, so the search fails in every mode.
    subroutine test_stone_zero_range_fails()
        character(len=*), parameter :: name = "test_stone_zero_range_fails: "
        real(real64) :: values(4)
        integer(int32) :: labels(4)
        type(stone_outputs) :: out

        values = 5.0_real64
        labels = [1_int32, 1_int32, 2_int32, 2_int32]
        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, 120_int32, 0_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_true(out%failed, name//"equal: failed")
        call assert_equal_int(out%n_bins, 3_int32, name//"equal: selected = m_min")
        call assert_equal_real(out%range_low, 5.0_real64, TOL, name//"R_low 5")
        call assert_equal_real(out%range_high, 5.0_real64, TOL, name//"R_high 5")
        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_POOLED, 3_int32, 120_int32, 0_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_true(out%failed, name//"pooled: failed")
    end subroutine test_stone_zero_range_fails

    !> A study with fewer than 2 inside residuals is left out of the per-study sums. The hand
    !| fixture of test_stone_theorem2_hand_computed_per_mode gains a study 3 with the single
    !| residual 6, a NaN in study 1, and an empty study 4. The range stays [0, 12] and the per-study
    !| scores are unchanged, so equal still picks 6 and size-weighted 3 (not failed, no division
    !| by n-1 = 0); pooled (now n = 6) picks 1 (Python reference).
    subroutine test_stone_skips_study_with_fewer_than_two_inside()
        character(len=*), parameter :: name = "test_stone_skips_study_with_fewer_than_two_inside: "
        real(real64) :: values(7)
        integer(int32) :: labels(7)
        type(stone_outputs) :: out

        values = [0.0_real64, 3.0_real64, 3.0_real64, 12.0_real64, 11.0_real64, 6.0_real64, &
                  ieee_value(1.0_real64, ieee_quiet_nan)]
        labels = [1_int32, 1_int32, 1_int32, 2_int32, 2_int32, 3_int32, 1_int32]
        call run_stone(values, labels, 4_int32, MODE_BIN_COUNT_STONE_EQUAL, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK")
        call assert_false(out%failed, name//"equal: not failed")
        call assert_equal_int(out%n_bins, 6_int32, name//"equal: study 3 skipped, still m=6")
        call assert_equal_int(out%n_pooled, 6_int32, name//"n_pooled excludes the NaN")
        call run_stone(values, labels, 4_int32, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, 1_int32, 6_int32, 0_int32, &
                       0.0_real64, 1.0_real64, out)
        call assert_false(out%failed, name//"size-weighted: not failed")
        call assert_equal_int(out%n_bins, 3_int32, name//"size-weighted: study 3 skipped, still m=3")
        call run_stone(values, labels, 4_int32, MODE_BIN_COUNT_STONE_POOLED, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_false(out%failed, name//"pooled: not failed")
        call assert_equal_int(out%n_bins, 1_int32, name//"pooled picks m=1")
    end subroutine test_stone_skips_study_with_fewer_than_two_inside

    !> Three studies of one residual each ({0}, {5}, {12}, quantiles 0 and 1): no study has 2
    !| inside residuals, so both per-study modes fail (m_min). Pooled has 3 and succeeds: J(1) =
    !| -1/12 is its smallest score over m in [1, 6] (Python, exact).
    subroutine test_stone_all_studies_below_two_inside_fails()
        character(len=*), parameter :: name = "test_stone_all_studies_below_two_inside_fails: "
        real(real64) :: values(3)
        integer(int32) :: labels(3)
        type(stone_outputs) :: out

        values = [0.0_real64, 5.0_real64, 12.0_real64]
        labels = [1_int32, 2_int32, 3_int32]
        call run_stone(values, labels, 3_int32, MODE_BIN_COUNT_STONE_EQUAL, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_true(out%failed, name//"equal: failed")
        call assert_equal_int(out%n_bins, 1_int32, name//"equal: selected = m_min")
        call assert_equal_int(out%min_occ, 0_int32, name//"equal: min occupancy 0")
        call run_stone(values, labels, 3_int32, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, 1_int32, 6_int32, 0_int32, &
                       0.0_real64, 1.0_real64, out)
        call assert_true(out%failed, name//"size-weighted: failed")
        call run_stone(values, labels, 3_int32, MODE_BIN_COUNT_STONE_POOLED, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_false(out%failed, name//"pooled: not failed")
        call assert_equal_int(out%n_bins, 1_int32, name//"pooled picks m=1")
    end subroutine test_stone_all_studies_below_two_inside_fails

    !> {0, 1, 2} with the default quantiles: R_low = 0.1, R_high = 1.9 (positive width), but only
    !| the value 1 lies inside. Pooled mode needs 2 inside residuals in total and fails.
    subroutine test_stone_pooled_total_below_two_fails()
        character(len=*), parameter :: name = "test_stone_pooled_total_below_two_fails: "
        real(real64) :: values(3)
        integer(int32) :: labels(3)
        type(stone_outputs) :: out

        values = [0.0_real64, 1.0_real64, 2.0_real64]
        labels = 1_int32
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_POOLED, 3_int32, 120_int32, 0_int32, 0.05_real64, &
                       0.95_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK")
        call assert_true(out%failed, name//"pooled: failed")
        call assert_equal_int(out%n_bins, 3_int32, name//"selected = m_min")
        call assert_equal_real(out%range_low, 0.1_real64, TOL, name//"R_low 0.1")
        call assert_equal_real(out%range_high, 1.9_real64, TOL, name//"R_high 1.9")
        call assert_equal_int(out%n_pooled, 3_int32, name//"n_pooled 3")
    end subroutine test_stone_pooled_total_below_two_fails

    !> The routine groups the residuals by study itself, so the order of the residuals does not
    !| matter: 3 studies (40, 25 and 60 pseudo-random values, one NaN each), default range, floor
    !| 5, m in [3, 40]. Contiguous labels and the same (value, label) pairs reordered by `i ->
    !| mod(37*i, 125) + 1` give identical outputs in every mode.
    subroutine test_stone_shuffled_labels_match_contiguous()
        character(len=*), parameter :: name = "test_stone_shuffled_labels_match_contiguous: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        real(real64) :: values(125), shuffled_values(125)
        integer(int32) :: labels(125), shuffled_labels(125), i, i_mode
        type(stone_outputs) :: contiguous, shuffled
        character(len=8) :: mode_text

        call lcg_values(4242_int64, -3.0_real64, 5.0_real64, values)
        labels(1:40) = 1_int32
        labels(41:65) = 2_int32
        labels(66:125) = 3_int32
        values([7, 50, 100]) = ieee_value(1.0_real64, ieee_quiet_nan)
        do i = 1, 125
            shuffled_values(mod(37*i, 125) + 1) = values(i)
            shuffled_labels(mod(37*i, 125) + 1) = labels(i)
        end do

        do i_mode = 1, 3
            write (mode_text, '(i0)') modes(i_mode)
            call run_stone(values, labels, 3_int32, modes(i_mode), 3_int32, 40_int32, 5_int32, 0.05_real64, &
                           0.95_real64, contiguous)
            call run_stone(shuffled_values, shuffled_labels, 3_int32, modes(i_mode), 3_int32, 40_int32, 5_int32, &
                           0.05_real64, 0.95_real64, shuffled)
            call assert_false(contiguous%failed, name//"contiguous not failed, mode "//trim(mode_text))
            call assert_equal_int(shuffled%n_bins, contiguous%n_bins, name//"n_bins, mode "//trim(mode_text))
            call assert_true(logical(shuffled%failed .eqv. contiguous%failed, kind=c_bool), &
                             name//"failed flag, mode "//trim(mode_text))
            call assert_equal_int(shuffled%min_occ, contiguous%min_occ, name//"min occupancy, mode "//trim(mode_text))
            call assert_equal_int(shuffled%max_occ, contiguous%max_occ, name//"max occupancy, mode "//trim(mode_text))
            call assert_equal_int(shuffled%n_pooled, contiguous%n_pooled, name//"n_pooled, mode "//trim(mode_text))
            call assert_equal_real(shuffled%range_low, contiguous%range_low, 0.0_real64, &
                                   name//"R_low, mode "//trim(mode_text))
            call assert_equal_real(shuffled%range_high, contiguous%range_high, 0.0_real64, &
                                   name//"R_high, mode "//trim(mode_text))
        end do
    end subroutine test_stone_shuffled_labels_match_contiguous

    !> `bin_count_mode` accepts the three Stone values only: the occupancy value and an unknown
    !| value are rejected as invalid input at the mode's position (17).
    subroutine test_stone_rejects_non_stone_mode()
        character(len=*), parameter :: name = "test_stone_rejects_non_stone_mode: "
        real(real64) :: values(5)
        integer(int32) :: labels(5)
        type(stone_outputs) :: out

        values = [0.0_real64, 3.0_real64, 3.0_real64, 12.0_real64, 11.0_real64]
        labels = [1_int32, 1_int32, 1_int32, 2_int32, 2_int32]
        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_OCCUPANCY, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, out)
        call assert_err(out%ierr, ERR_INVALID_INPUT, name//"occupancy mode rejected", 17_int32)
        call run_stone(values, labels, 2_int32, 99_int32, 1_int32, 6_int32, 0_int32, 0.0_real64, 1.0_real64, out)
        call assert_err(out%ierr, ERR_INVALID_INPUT, name//"unknown mode rejected", 17_int32)
    end subroutine test_stone_rejects_non_stone_mode

    !> The expert entry point, given the ascending permutation the plain one builds, returns the
    !| same result on the hand fixture of test_stone_theorem2_hand_computed_per_mode (equal weights
    !| pick m = 6), and leaves the per-study grouping in its work arrays: block sizes (3, 2), study
    !| 1's indices {1, 2, 3} first (index 1, the value 0, leading), then study 2's indices ordered
    !| by value (5 = 11 before 4 = 12).
    subroutine test_stone_expert_matches_plain()
        character(len=*), parameter :: name = "test_stone_expert_matches_plain: "
        real(real64) :: values(5), range_low, range_high, mean_occ
        integer(int32) :: labels(5), perm(5), work_bins(MAX_N_BINS), work_perm(5), work_sizes(2)
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        logical(c_bool) :: failed
        type(stone_outputs) :: plain

        values = [0.0_real64, 3.0_real64, 3.0_real64, 12.0_real64, 11.0_real64]
        labels = [1_int32, 1_int32, 1_int32, 2_int32, 2_int32]
        call run_stone(values, labels, 2_int32, MODE_BIN_COUNT_STONE_EQUAL, 1_int32, 6_int32, 0_int32, 0.0_real64, &
                       1.0_real64, plain)
        call init_perm(perm)
        call sort_array_heapsort(values, perm)
        call determine_bin_count_stone_expert(pooled_residuals=values, pooled_residuals_perm=perm, n_residuals=5_int32, &
                                              residual_to_study=labels, n_studies=2_int32, &
                                              max_n_reps_all_studies=1_int32, n_neighbors=1_int32, &
                                              selected_n_bins=n_bins, stone_failed=failed, &
                                              shared_residual_range_low=range_low, &
                                              shared_residual_range_high=range_high, n_pooled_residuals=n_pooled, &
                                              min_bin_occupancy=min_occ, mean_bin_occupancy=mean_occ, &
                                              max_bin_occupancy=max_occ, sturges_bins=sturges, fd_bins=fd, &
                                              tmp_bin_counts=work_bins, tmp_residual_to_study_perm=work_perm, &
                                              tmp_study_block_sizes=work_sizes, &
                                              bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL, m_min=1_int32, m_max=6_int32, &
                                              min_residuals_per_bin=0_int32, lower_residual_range_quantile=0.0_real64, &
                                              upper_residual_range_quantile=1.0_real64, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr OK")
        call assert_equal_int(n_bins, plain%n_bins, name//"expert n_bins == plain")
        call assert_equal_int(n_bins, 6_int32, name//"equal weights pick m=6")
        call assert_true(logical(failed .eqv. plain%failed, kind=c_bool), name//"expert failed flag == plain")
        call assert_equal_int(min_occ, plain%min_occ, name//"expert min occupancy == plain")
        call assert_equal_int(max_occ, plain%max_occ, name//"expert max occupancy == plain")
        call assert_equal_real(range_low, plain%range_low, 0.0_real64, name//"expert R_low == plain")
        call assert_equal_real(range_high, plain%range_high, 0.0_real64, name//"expert R_high == plain")
        call assert_equal_array_int(work_sizes, [3_int32, 2_int32], 2_int32, name//"per-study block sizes")
        call assert_equal_int(work_perm(1), 1_int32, name//"study 1 block starts with its smallest value")
        call assert_equal_int(work_perm(2) + work_perm(3), 5_int32, name//"study 1 block holds indices 2 and 3 next")
        call assert_equal_array_int(work_perm(4:5), [5_int32, 4_int32], 2_int32, name//"study 2 block ordered by value")
    end subroutine test_stone_expert_matches_plain

    !> The full bin-count range up to MAX_N_BINS = 256 on the logistic fixture (no floor): over
    !| [3, 256] the pick is still m = 8 (Python reference), and with m_min = m_max = 256 the only
    !| candidate is chosen, its occupancy equal to `histogram_bin_counts` at 256 bins.
    subroutine test_stone_m_max_at_max_n_bins()
        character(len=*), parameter :: name = "test_stone_m_max_at_max_n_bins: "
        real(real64) :: values(1000)
        integer(int32) :: labels(1000), perm(1000), hist(MAX_N_BINS), min_occ
        type(stone_outputs) :: out

        call logistic_fixture(values, labels)
        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_EQUAL, 3_int32, MAX_N_BINS, 0_int32, &
                       0.05_real64, 0.95_real64, out)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK")
        call assert_equal_int(out%n_bins, 8_int32, name//"m in [3, 256]: still m=8")

        call run_stone(values, labels, 1_int32, MODE_BIN_COUNT_STONE_POOLED, MAX_N_BINS, MAX_N_BINS, 0_int32, &
                       0.05_real64, 0.95_real64, out)
        call assert_false(out%failed, name//"m=256 only: not failed")
        call assert_equal_int(out%n_bins, MAX_N_BINS, name//"m=256 only: chosen")
        call init_perm(perm)
        call sort_array_heapsort(values, perm)
        call histogram_bin_counts(values, perm, 1000_int32, 1000_int32, out%range_low, out%range_high, MAX_N_BINS, &
                                  hist, min_occ)
        call assert_equal_int(out%min_occ, minval(hist), name//"min occupancy == histogram_bin_counts at 256")
        call assert_equal_int(out%max_occ, maxval(hist), name//"max occupancy == histogram_bin_counts at 256")
    end subroutine test_stone_m_max_at_max_n_bins

    !> group_sorted_perm_by_study, walking the pooled ascending permutation once, gives every
    !| study's block in the same value order as a heapsort of that block alone, NaN last, and leaves
    !| each cursor on its block's last position. 14 values with ties (0.5 three times), NaNs in a
    !| normal block, a block of NaN only (padding) and an empty study:
    !|   by block ends `[5, 5, 9, 14]`: study 1 = indices 1..5, study 2 empty, study 3 = 6..9
    !|     (all NaN), study 4 = 10..14;
    !|   by labels `[4,1,3,1,4,3,4,1,3,4,1,3,4,1]` (study 2 has no residual): each study's indices
    !|     in index order, heapsorted, form the reference block.
    subroutine test_group_sorted_perm_matches_sort_per_block()
        character(len=*), parameter :: name = "test_group_sorted_perm_matches_sort_per_block: "
        integer(int32), parameter :: n = 14, n_studies = 4
        real(real64) :: values(n), nan_val
        integer(int32) :: perm(n), grouped(n), ref(n), cursors(n_studies), ends(n_studies), labels(n)
        integer(int32) :: i_study, first, last, i, n_members
        integer(int32), allocatable :: members(:)

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        values = [0.5_real64, -1.0_real64, nan_val, 0.5_real64, 2.0_real64, nan_val, nan_val, nan_val, nan_val, &
                  3.0_real64, 0.5_real64, -2.5_real64, nan_val, 1.0_real64]
        call init_perm(perm)
        call sort_array_heapsort(values, perm)

        ! Contiguous blocks, located by their ends.
        ends = [5_int32, 5_int32, 9_int32, 14_int32]
        cursors = [0_int32, 5_int32, 5_int32, 9_int32]
        call group_sorted_perm_by_study(perm, n, n_studies, cursors, grouped, study_block_ends=ends)
        call assert_equal_array_int(cursors, ends, n_studies, name//"blocks: cursors end on the block ends")
        call init_perm(ref)
        first = 1_int32
        do i_study = 1, n_studies
            last = ends(i_study)
            if (last >= first) call sort_array_heapsort(values, ref(first:last))
            call assert_block_ordered_like(name//"blocks: ", values, grouped, ref, first, last, &
                                           [(i, i=first, last)])
            first = last + 1_int32
        end do

        ! Labels in arbitrary order; study 2 has none.
        labels = [4, 1, 3, 1, 4, 3, 4, 1, 3, 4, 1, 3, 4, 1]
        last = 0_int32
        do i_study = 1, n_studies
            cursors(i_study) = last
            n_members = count(labels == i_study)
            members = pack([(i, i=1, n)], labels == i_study)
            ref(last + 1:last + n_members) = members
            if (n_members > 0) call sort_array_heapsort(values, ref(last + 1:last + n_members))
            last = last + n_members
        end do
        call group_sorted_perm_by_study(perm, n, n_studies, cursors, grouped, residual_to_study=labels)
        first = 1_int32
        do i_study = 1, n_studies
            members = pack([(i, i=1, n)], labels == i_study)
            last = first + size(members, kind=int32) - 1_int32
            call assert_equal_int(cursors(i_study), last, name//"labels: cursor ends on the block end")
            call assert_block_ordered_like(name//"labels: ", values, grouped, ref, first, last, members)
            first = last + 1_int32
        end do
    end subroutine test_group_sorted_perm_matches_sort_per_block

    !> run_js_comp_test with `bin_count_mode` omitted and with MODE_BIN_COUNT_STONE_EQUAL passed
    !| explicitly gives identical outputs, exactly (golden fixture, floor 3) -- and not the
    !| occupancy search's golden bin counts 6/5/3, so a default that fell back to occupancy fails.
    subroutine test_run_js_comp_test_bin_count_mode_default_is_stone_equal()
        character(len=*), parameter :: name = "test_run_js_comp_test_bin_count_mode_default_is_stone_equal: "
        integer(int32) :: idx_a(4, 3, 3), idx_b(4, 3, 3), bins_a(3), bins_b(3), pooled_a(3), pooled_b(3)
        integer(int32) :: min_a(3), min_b(3), max_a(3), max_b(3), st_a(3), st_b(3), fd_a(3), fd_b(3)
        integer(int32) :: counts_a(3, MAX_N_BINS, 3), counts_b(3, MAX_N_BINS, 3), ierr_a, ierr_b
        logical(c_bool) :: failed_a(3), failed_b(3)
        real(real64) :: low_a(3), low_b(3), high_a(3), high_b(3), mean_a(3), mean_b(3)
        real(real64) :: pmfs_a(3, MAX_N_BINS, 3), pmfs_b(3, MAX_N_BINS, 3), js_a(3, 3), js_b(3, 3), w_a(3, 3), w_b(3, 3)
        real(real64) :: g_a(3), g_b(3)

        call run_golden_with_mode(idx_a, bins_a, failed_a, low_a, high_a, pooled_a, min_a, mean_a, max_a, st_a, fd_a, &
                                  pmfs_a, counts_a, js_a, w_a, g_a, ierr_a, 3_int32)
        call run_golden_with_mode(idx_b, bins_b, failed_b, low_b, high_b, pooled_b, min_b, mean_b, max_b, st_b, fd_b, &
                                  pmfs_b, counts_b, js_b, w_b, g_b, ierr_b, 3_int32, &
                                  bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"explicit: ierr")
        call assert_true(logical(any(bins_a /= [6, 5, 3]), kind=c_bool), &
                         name//"omitted: not the occupancy search's golden bin counts")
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
        call assert_equal_array_int([counts_b(:, 1:6, :)], [counts_a(:, 1:6, :)], 6_int32*9_int32, name//"counts")
        call assert_equal_array_real([pmfs_b(:, 1:6, :)], [pmfs_a(:, 1:6, :)], 6_int32*9_int32, 0.0_real64, name//"pmfs")
        call assert_equal_array_real(js_b, js_a, 9_int32, 0.0_real64, name//"js_divergences")
        call assert_equal_array_real(w_b, w_a, 9_int32, 0.0_real64, name//"weights")
        call assert_equal_array_real(g_b, g_a, 3_int32, 0.0_real64, name//"global_js_divergence")
    end subroutine test_run_js_comp_test_bin_count_mode_default_is_stone_equal

    !> run_js_comp_test in every Stone mode: each point's bin count, failure flag, range and
    !| occupancy diagnostics equal determine_bin_count_stone on that point's pool, for the floors
    !| 0, 3, 5 and 50 (golden fixture, m in [2, 12]). The floor binds through the entry point: with
    !| floor 0 the modes pick 5/4/2 (equal) and 4/4/2 (size-weighted, pooled), with floor 5 all pick
    !| 3/3/2 (simulated with the Python bindings), and with floor 50 no bin count is admissible, so
    !| every point fails with m_min = 2. None of the Stone picks is the occupancy search's 6/5/3.
    subroutine test_run_js_comp_test_stone_matches_standalone()
        character(len=*), parameter :: name = "test_run_js_comp_test_stone_matches_standalone: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        integer(int32), parameter :: floors(4) = [0_int32, 3_int32, 5_int32, 50_int32]
        integer(int32) :: idx(4, 3, 3), bins(3), pooled(3), min_occ(3), max_occ(3), st(3), fd(3), &
            counts(3, MAX_N_BINS, 3)
        integer(int32) :: ierr, i_mode, i_floor, i_point, bins_floor0(3)
        logical(c_bool) :: failed(3)
        real(real64) :: low(3), high(3), mean_occ(3), pmfs(3, MAX_N_BINS, 3), js(3, 3), w(3, 3), g(3)
        real(real64) :: gene_means(10, 3), residuals(4, 10, 3), x_star(3)
        integer(int32) :: gene_means_perms(10, 3)
        type(stone_outputs) :: ref
        character(len=32) :: case_text

        call build_run_js_comp_test_golden_fixture(gene_means, gene_means_perms, residuals, x_star)
        do i_mode = 1, 3
            do i_floor = 1, 4
                write (case_text, '(a,i0,a,i0,a)') "mode ", modes(i_mode), ", floor ", floors(i_floor), ": "
                call run_golden_with_mode(idx, bins, failed, low, high, pooled, min_occ, mean_occ, max_occ, st, fd, &
                                          pmfs, counts, js, w, g, ierr, floors(i_floor), &
                                          bin_count_mode=modes(i_mode))
                call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"ierr")
                do i_point = 1, 3
                    call stone_reference_point(residuals, idx(:, i_point, :), [4_int32, 4_int32, 4_int32], &
                                               modes(i_mode), ref, m_min=2_int32, m_max=12_int32, &
                                               min_residuals_per_bin=floors(i_floor))
                    call assert_point_matches_stone(name//trim(case_text), ref, bins(i_point), failed(i_point), &
                                                    low(i_point), high(i_point), pooled(i_point), min_occ(i_point), &
                                                    mean_occ(i_point), max_occ(i_point), st(i_point), fd(i_point))
                end do
                if (floors(i_floor) == 0_int32) bins_floor0 = bins
                if (floors(i_floor) == 5_int32) then
                    call assert_equal_array_int(bins, [3, 3, 2], 3_int32, name//trim(case_text)//"floor-bound picks")
                    call assert_true(logical(any(bins /= bins_floor0), kind=c_bool), &
                                     name//trim(case_text)//"the floor changed the pick")
                end if
                if (floors(i_floor) == 50_int32) then
                    call assert_true(logical(all(failed), kind=c_bool), name//trim(case_text)//"every point fails")
                    call assert_equal_array_int(bins, [2, 2, 2], 3_int32, name//trim(case_text)//"fallback m_min")
                end if
            end do
            call assert_true(logical(any(bins_floor0 /= [6, 5, 3]), kind=c_bool), &
                             name//"a Stone pick differs from the occupancy search")
        end do
        call run_golden_with_mode(idx, bins, failed, low, high, pooled, min_occ, mean_occ, max_occ, st, fd, &
                                  pmfs, counts, js, w, g, ierr, 0_int32, &
                                  bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_array_int(bins, [5, 4, 2], 3_int32, name//"equal weights, floor 0: 5/4/2")
    end subroutine test_run_js_comp_test_stone_matches_standalone

    !> In a Stone mode `gamma_occupancy` has no effect: run_js_comp_test with gamma 1.05 and 4.0
    !| (floor 5, size-weighted) gives identical outputs.
    subroutine test_run_js_comp_test_stone_ignores_gamma()
        character(len=*), parameter :: name = "test_run_js_comp_test_stone_ignores_gamma: "
        integer(int32) :: idx_a(4, 3, 3), idx_b(4, 3, 3), bins_a(3), bins_b(3), pooled_a(3), pooled_b(3)
        integer(int32) :: min_a(3), min_b(3), max_a(3), max_b(3), st_a(3), st_b(3), fd_a(3), fd_b(3)
        integer(int32) :: counts_a(3, MAX_N_BINS, 3), counts_b(3, MAX_N_BINS, 3), ierr_a, ierr_b
        logical(c_bool) :: failed_a(3), failed_b(3)
        real(real64) :: low_a(3), low_b(3), high_a(3), high_b(3), mean_a(3), mean_b(3)
        real(real64) :: pmfs_a(3, MAX_N_BINS, 3), pmfs_b(3, MAX_N_BINS, 3), js_a(3, 3), js_b(3, 3), w_a(3, 3), w_b(3, 3)
        real(real64) :: g_a(3), g_b(3)

        call run_golden_with_mode(idx_a, bins_a, failed_a, low_a, high_a, pooled_a, min_a, mean_a, max_a, st_a, fd_a, &
                                  pmfs_a, counts_a, js_a, w_a, g_a, ierr_a, 5_int32, &
                                  gamma_occupancy=1.05_real64, bin_count_mode=MODE_BIN_COUNT_STONE_SIZE_WEIGHTED)
        call run_golden_with_mode(idx_b, bins_b, failed_b, low_b, high_b, pooled_b, min_b, mean_b, max_b, st_b, fd_b, &
                                  pmfs_b, counts_b, js_b, w_b, g_b, ierr_b, 5_int32, &
                                  gamma_occupancy=4.0_real64, bin_count_mode=MODE_BIN_COUNT_STONE_SIZE_WEIGHTED)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"gamma 1.05: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"gamma 4.0: ierr")
        call assert_equal_array_int(bins_b, bins_a, 3_int32, name//"n_bins_per_point")
        call assert_equal_array_logical(failed_b, failed_a, 3_int32, name//"occupancy_failed")
        call assert_equal_array_int(min_b, min_a, 3_int32, name//"min occupancy")
        call assert_equal_array_int(max_b, max_a, 3_int32, name//"max occupancy")
        ! Rows past the widest bin count are never written, so only those up to it are compared.
        call assert_equal_int(maxval(bins_a), 3_int32, name//"widest bin count")
        block
            integer(int32) :: counts_slab_a(3, 3, 3), counts_slab_b(3, 3, 3)

            counts_slab_a = counts_a(:, 1:3, :)
            counts_slab_b = counts_b(:, 1:3, :)
            call assert_equal_array_int(counts_slab_b, counts_slab_a, 3_int32*9_int32, name//"counts")
        end block
        call assert_equal_array_real(g_b, g_a, 3_int32, 0.0_real64, name//"global_js_divergence")
    end subroutine test_run_js_comp_test_stone_ignores_gamma

    !> As test_stone_matches_brute_force_leave_one_out, but with the default 5 %/95 % range, so
    !| values of every study lie outside it: 3 studies of 15, 22 and 30 values, no floor, m in
    !| [1, 15], 4 seeds. The brute-force reference gets only the values inside
    !| `[R_low, R_high]` (each study's own inside values for the per-study modes, all inside
    !| values for the pooled mode), so it checks the inside-only scoring and, in the size-weighted
    !| mode, the inside-count weights, independently of the routine.
    subroutine test_stone_matches_brute_force_with_outside_values()
        character(len=*), parameter :: name = "test_stone_matches_brute_force_with_outside_values: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        real(real64) :: values(67)
        integer(int32) :: labels(67), i_seed, i_mode, i_study, expected
        logical(c_bool) :: inside(67)
        type(stone_outputs) :: out
        character(len=16) :: case_text

        labels(1:15) = 1_int32
        labels(16:37) = 2_int32
        labels(38:67) = 3_int32
        do i_seed = 1, 4
            call lcg_values(int(7000 + 1000*i_seed, int64), -3.0_real64, 7.0_real64, values)
            do i_mode = 1, 3
                write (case_text, '(a,i0,a,i0)') "seed ", i_seed, " mode ", modes(i_mode)
                call run_stone(values, labels, 3_int32, modes(i_mode), 1_int32, 15_int32, 0_int32, 0.05_real64, &
                               0.95_real64, out)
                call assert_equal_int(get_err_code(out%ierr), ERR_OK, name//"ierr OK, "//trim(case_text))
                call assert_false(out%failed, name//"not failed, "//trim(case_text))
                inside = values >= out%range_low .and. values <= out%range_high
                do i_study = 1, 3
                    call assert_true(logical(any(.not. inside .and. labels == i_study), kind=c_bool), &
                                     name//"a value of every study lies outside the range, "//trim(case_text))
                end do
                expected = brute_force_stone_argmin(pack(values, inside), pack(labels, inside), 3_int32, modes(i_mode), &
                                                    out%range_low, out%range_high, 1_int32, 15_int32)
                call assert_equal_int(out%n_bins, expected, name//"argmin == brute force, "//trim(case_text))
            end do
        end do
    end subroutine test_stone_matches_brute_force_with_outside_values

    !> determine_bin_count_stone rejects a reversed residual-range quantile pair (lower 0.95, upper
    !| 0.05) at the upper quantile's position (22 in the plain wrapper). Two studies, residuals
    !| -60..59 split evenly between them.
    subroutine test_stone_rejects_reversed_residual_range_quantiles()
        character(len=*), parameter :: name = "test_stone_rejects_reversed_residual_range_quantiles: "
        integer(int32), parameter :: n_residuals = 120
        real(real64) :: residuals(n_residuals)
        integer(int32) :: residual_to_study(n_residuals)
        integer(int32) :: selected_n_bins, n_pooled_residuals, min_bin_occupancy, max_bin_occupancy
        integer(int32) :: sturges_bins, fd_bins, ierr, i
        real(real64) :: mean_bin_occupancy, shared_residual_range_low, shared_residual_range_high
        logical(c_bool) :: stone_failed

        do i = 1, n_residuals
            residuals(i) = real(i - 61, real64) ! -60, -59, ..., 59
            residual_to_study(i) = 1_int32 + mod(i, 2_int32)
        end do

        call determine_bin_count_stone(residuals, n_residuals, residual_to_study, 2_int32, 1_int32, 1_int32, &
                                       selected_n_bins, stone_failed, shared_residual_range_low, &
                                       shared_residual_range_high, n_pooled_residuals, min_bin_occupancy, &
                                       mean_bin_occupancy, max_bin_occupancy, sturges_bins, fd_bins, &
                                       lower_residual_range_quantile=0.95_real64, &
                                       upper_residual_range_quantile=0.05_real64, ierr=ierr)

        call assert_err(ierr, ERR_INVALID_INPUT, name//"upper quantile below lower quantile is rejected", 22_int32)
    end subroutine test_stone_rejects_reversed_residual_range_quantiles

end module mod_test_determine_bin_count_stone

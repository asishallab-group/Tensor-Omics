!> The `run_js_comp_test` cases of the `tox_data_integration_js_comp_test_run` suite.
module mod_test_run_js_comp_test
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_occupancy, run_js_comp_test
    use tox_data_integration_preprocessing, only: gather_pooled_neighborhood_residuals
    use tox_data_integration_js_comp_test_impl, only: determine_point_bin_count, build_point_study_histogram, &
                                                      MODE_BIN_COUNT_STONE_EQUAL, MAX_N_BINS, prepare_gene_means_perms
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_errors
    use mod_test_js_comp_test_run_fixtures, only: adaptive_run_outputs, assert_equal_array_real_nan_exact, &
                                                  assert_fixed_k_runs_bit_identical, assert_point_matches_stone, &
                                                  assert_run_js_comp_test_rejects_empty_study, &
                                                  build_run_js_comp_test_golden_fixture, fixed_k_run_outputs, &
                                                  run_adaptive_construction, run_adaptive_final, run_fixed_k_final, &
                                                  stone_outputs, stone_reference_point, TOL
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_run_js_comp_test

contains

    !> Get array of all available tests.
    function get_all_tests_run_js_comp_test() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(20))
        all_tests(1) = test_case("test_run_js_comp_test_two_studies_hand_traceable", &
                                  test_run_js_comp_test_two_studies_hand_traceable)
        all_tests(2) = test_case("test_run_js_comp_test_three_studies_outlier_has_small_p_value", &
                                  test_run_js_comp_test_three_studies_outlier_has_small_p_value)
        all_tests(3) = test_case("test_run_js_comp_test_accepts_min_residuals_per_bin_zero", &
                                  test_run_js_comp_test_accepts_min_residuals_per_bin_zero)
        all_tests(4) = test_case("test_run_js_comp_test_golden_regression", test_run_js_comp_test_golden_regression)
        all_tests(5) = test_case("test_point_bin_count_uniform_matches_multi_study_gather", &
                                  test_point_bin_count_uniform_matches_multi_study_gather)
        all_tests(6) = test_case("test_point_bin_count_ragged_matches_hand_built_pool", &
                                  test_point_bin_count_ragged_matches_hand_built_pool)
        all_tests(7) = test_case("test_point_bin_count_rounded_mean_diagnostic_count", &
                                  test_point_bin_count_rounded_mean_diagnostic_count)
        all_tests(8) = test_case("test_point_study_histogram_matches_multi_point_builder", &
                                  test_point_study_histogram_matches_multi_point_builder)
        all_tests(9) = test_case("test_point_study_histogram_excludes_nan_residuals", &
                                  test_point_study_histogram_excludes_nan_residuals)
        all_tests(10) = test_case("test_run_js_comp_test_too_many_neighbors_sets_ierr", &
                                  test_run_js_comp_test_too_many_neighbors_sets_ierr)
        all_tests(11) = test_case("test_run_js_comp_test_rejects_reversed_residual_range_quantiles", &
                                  test_run_js_comp_test_rejects_reversed_residual_range_quantiles)
        all_tests(12) = test_case("test_run_js_comp_test_empty_study_sets_ierr", &
                                  test_run_js_comp_test_empty_study_sets_ierr)
        all_tests(13) = test_case("test_run_js_comp_test_nan_residuals_only_study_sets_ierr", &
                                  test_run_js_comp_test_nan_residuals_only_study_sets_ierr)
        all_tests(14) = test_case("test_run_js_comp_test_single_empty_point_sets_ierr", &
                                  test_run_js_comp_test_single_empty_point_sets_ierr)
        all_tests(15) = test_case("test_final_runs_accept_partly_different_gene_sets", &
                                  test_final_runs_accept_partly_different_gene_sets)
        all_tests(16) = test_case("test_run_js_comp_test_rejects_nan_x_star", &
                                  test_run_js_comp_test_rejects_nan_x_star)
        all_tests(17) = test_case("test_run_js_comp_test_zero_permutations_gives_nan_p_values", &
                                  test_run_js_comp_test_zero_permutations_gives_nan_p_values)
        all_tests(18) = test_case("test_prepare_gene_means_perms_matches_heapsort", &
                                  test_prepare_gene_means_perms_matches_heapsort)
        all_tests(19) = test_case("test_run_js_comp_test_plain_matches_expert_bit_identical", &
                                  test_run_js_comp_test_plain_matches_expert_bit_identical)
        all_tests(20) = test_case("test_run_js_comp_test_expert_uses_caller_tie_order", &
                                  test_run_js_comp_test_expert_uses_caller_tie_order)
    end function get_all_tests_run_js_comp_test

    !> End-to-end 2-study case run through `run_js_comp_test` with `n_permutations=0`: GSL's
    !| `create_rng` still runs (so `ierr` is genuinely exercised), but the permutation loop itself
    !| never executes, so `gjct_permutation_test_impl` leaves the JSDs untouched and returns NaN
    !| p-values (not computed), and `run_js_comp_test_impl`'s final re-derivation step reproduces
    !| exactly the same values it already had -- making the whole pipeline deterministic and
    !| hand-traceable.
    !|
    !| One reference point, one neighbor per study (`x_star=1.0` sits exactly on gene 1's mean, so
    !| both studies trivially pick gene 1 -- see test_construct_neighborhoods_ranged_basic's own
    !| binary-search trace for why an exact match gives insertion index 1). Study 1's two replicate
    !| residuals are `[-1, 1]`, study 2's are `[-3, 3]`, pooled into `[-1, 1, -3, 3]`, sorted
    !| `[-3, -1, 1, 3]` (`N_j=4`).
    !|
    !| Step 3 (per-neighborhood residual range): `shared_residual_range_low`/`_high` are now this
    !| point's own 5th/95th percentile of its own pooled residuals, not a caller-supplied scalar.
    !| `rank(0.05,4)=0.05*3+1=1.15` -> interpolate value(1)=-3, value(2)=-1 at fraction 0.15 ->
    !| R_low = -3 + 0.15*2 = -2.7; `rank(0.95,4)=0.95*3+1=3.85` -> interpolate value(3)=1,
    !| value(4)=3 at fraction 0.85 -> R_high = 1 + 0.85*2 = 2.7 (span 5.4, narrower than the old
    !| hand-picked `R=4.0`).
    !|
    !| Issue #187's occupancy search picks the bin count: `min_residuals_per_bin=1` is passed
    !| explicitly (its default, 10, could never be satisfied by only 4 pooled residuals). Starting
    !| from the default `m_min=3`, bin width is `5.4/3=1.8`, boundaries `[-2.7,-0.9),[-0.9,0.9),
    !| [0.9,2.7]`: `-3`(clamped to `-2.7`) and `-1` both land in bin 1, `1` and `3`(clamped to
    !| `2.7`) both land in bin 3, leaving bin 2 completely EMPTY -- `min_occ=0 < 1`, inadmissible
    !| already at `m_min`. This is the FAILURE case from Issue #187's own pseudocode: even the
    !| minimum resolution is unsupported, so `occupancy_failed(1) = .true.` and
    !| `n_bins_per_point(1)` stays at `m_min = 3` (the routine's own documented behavior: a point
    !| that fails occupancy still gets a real histogram built at `m_min`, and still contributes to
    !| `global_js_divergence` -- see this routine's own doc block).
    !|
    !| At `M=3`, `R_low=-2.7`, `R_high=2.7` (bin width 1.8): study 1's `[-1, 1]` -> bin 1 (`-1`),
    !| bin 3 (`1`) -> counts `[1, 0, 1]`. Study 2's `[-3, 3]`, both clamped to `[-2.7, 2.7]` ->
    !| bin 1 (`-2.7`), bin 3 (`2.7`) -> counts `[1, 0, 1]` -- IDENTICAL to study 1's, an accidental
    !| consequence of this fixture's own symmetric residuals under the new narrower, still-symmetric
    !| derived range (a coincidence of this particular data, not a general property of the
    !| asymmetric-range design). Both studies' pmf is therefore `[0.5, 0, 0.5]`, the mean pmf is the
    !| same `[0.5, 0, 0.5]`, and since each study's own pmf exactly equals the consensus,
    !| `global_js_divergence` is exactly `0.0` for both -- no closed-form derivation needed, unlike
    !| the pre-Step-3 antisymmetric-bin-permutation case this fixture used to exercise.
    subroutine test_run_js_comp_test_two_studies_hand_traceable()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 1, n_neighbors = 1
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
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

        gene_means(:, 1) = [1.0_real64, 5.0_real64]
        gene_means(:, 2) = [1.0_real64, 5.0_real64]

        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 2, 1) = nan_val
        residuals(:, 1, 2) = [-3.0_real64, 3.0_real64]
        residuals(:, 2, 2) = nan_val

        x_star = [1.0_real64]

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, &
                              ierr=ierr, n_permutations=0_int32, random_seed=1_int32, min_residuals_per_bin=1_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, "test_run_js_comp_test_two_studies_hand_traceable: ierr should be OK")

        call assert_equal_array_int(neighborhood_indices(:, 1, 1), [1], n_neighbors, &
                                    "test_run_js_comp_test_two_studies_hand_traceable: study 1 neighbor is gene 1")
        call assert_equal_array_int(neighborhood_indices(:, 1, 2), [1], n_neighbors, &
                                    "test_run_js_comp_test_two_studies_hand_traceable: study 2 neighbor is gene 1")

        call assert_equal_real(shared_residual_range_low(1), -2.7_real64, TOL, &
                               "test_run_js_comp_test_two_studies_hand_traceable: "// &
                               "shared_residual_range_low == 5th percentile of pooled [-3,-1,1,3]")
        call assert_equal_real(shared_residual_range_high(1), 2.7_real64, TOL, &
                               "test_run_js_comp_test_two_studies_hand_traceable: "// &
                               "shared_residual_range_high == 95th percentile of pooled [-3,-1,1,3]")
        call assert_equal_int(n_bins_per_point(1), 3_int32, &
                              "test_run_js_comp_test_two_studies_hand_traceable: "// &
                              "occupancy search FAILS at m_min=3 (bin 2 empty), so n_bins_per_point stays m_min")
        call assert_equal_int(max_n_bins_per_point, 3_int32, &
                              "test_run_js_comp_test_two_studies_hand_traceable: max_n_bins_per_point is 3")
        call assert_true(occupancy_failed(1), &
                         "test_run_js_comp_test_two_studies_hand_traceable: "// &
                         "occupancy genuinely fails at the default m_min under the new narrower derived range")

        call assert_equal_array_int(counts(1, 1:3, 1), [1, 0, 1], 3_int32, &
                                    "test_run_js_comp_test_two_studies_hand_traceable: study 1 counts")
        call assert_equal_array_int(counts(1, 1:3, 2), [1, 0, 1], 3_int32, &
                                    "test_run_js_comp_test_two_studies_hand_traceable: study 2 counts")
        call assert_equal_int(included_n_reps(1, 1), 2_int32, &
                              "test_run_js_comp_test_two_studies_hand_traceable: study 1 included_n_reps")
        call assert_equal_int(included_n_reps(1, 2), 2_int32, &
                              "test_run_js_comp_test_two_studies_hand_traceable: study 2 included_n_reps")

        call assert_equal_array_real(mean_pmf(1, 1:3), [0.5_real64, 0.0_real64, 0.5_real64], 3_int32, TOL, &
                                     "test_run_js_comp_test_two_studies_hand_traceable: "// &
                                     "mean_pmf equals both studies' own identical pmf")
        call assert_equal_array_int(mean_pmf_counts(1, 1:3), [2, 0, 2], 3_int32, &
                                    "test_run_js_comp_test_two_studies_hand_traceable: mean_pmf_counts")
        call assert_equal_int(mean_pmf_included_n_reps(1), 4_int32, &
                              "test_run_js_comp_test_two_studies_hand_traceable: mean_pmf_included_n_reps")

        call assert_equal_real(global_js_divergence(1), 0.0_real64, TOL, &
                               "test_run_js_comp_test_two_studies_hand_traceable: "// &
                               "study 1's pmf equals the consensus exactly -> JSD == 0")
        call assert_equal_real(global_js_divergence(2), 0.0_real64, TOL, &
                               "test_run_js_comp_test_two_studies_hand_traceable: "// &
                               "study 2's pmf equals the consensus exactly -> JSD == 0")
        call assert_equal_real(weights(1, 1), 1.0_real64, TOL, &
                               "test_run_js_comp_test_two_studies_hand_traceable: single reference point weight is 1.0")
        call assert_equal_real(weights(1, 2), 1.0_real64, TOL, &
                               "test_run_js_comp_test_two_studies_hand_traceable: single reference point weight is 1.0")

        call assert_true(all(ieee_is_nan(p_values)), &
                         "test_run_js_comp_test_two_studies_hand_traceable: n_permutations=0 -> p_values are NaN (not computed)")
        call assert_true(all(ieee_is_nan(p_values_observed_consensus)), &
                         "test_run_js_comp_test_two_studies_hand_traceable: "// &
                         "n_permutations=0 -> p_values_observed_consensus are NaN (not computed)")
    end subroutine test_run_js_comp_test_two_studies_hand_traceable

    !> Three studies, same single-point/single-neighbor topology as the hand-traceable case above.
    !| Studies 1 and 2 are identical to each other (residuals `[-1,-1,1,1]`, pmf `[0, 0.5, 0.5, 0]`);
    !| study 3 is a deliberately constructed outlier whose every replicate lands in the SAME bin
    !| (`[-3.9,-3.9,-3.9,-3.9]`, pmf `[1, 0, 0, 0]`). `m_min=4` is passed explicitly so Issue #187's
    !| occupancy search reproduces the same forced `n_bins=4` this test hand-traced before Issue
    !| #187, but Step 3's own per-neighborhood range changes WHICH bin ends up empty: pooled
    !| residuals sorted are `[-3.9,-3.9,-3.9,-3.9,-1,-1,-1,-1,1,1,1,1]` (`N=12`), giving
    !| `rank(0.05,12)=1.55` -> `R_low=-3.9` (interpolating between two `-3.9` values) and
    !| `rank(0.95,12)=11.45` -> `R_high=1.0` (interpolating between two `1` values) -- an
    !| asymmetric range, unlike the old caller-supplied symmetric `[-4,4]`. At `M=4` over
    !| `[-3.9, 1.0]` (bin width `1.225`), the SECOND bin (`[-2.675,-1.45)`) is the one that ends up
    !| empty, not the fourth: the `-3.9`s land in bin 1, both studies' `-1`s land in bin 3, and both
    !| studies' `1`s land in bin 4 (clamped/capped to the last bin). Occupancy still fails even at
    !| `m=4` (an empty bin can never reach any positive `min_residuals_per_bin`) regardless of that
    !| threshold's value: `occupancy_failed(1) = .true.` and `n_bins_per_point(1) = m_min = 4` by
    !| construction, exactly the asymmetry `run_js_comp_test_impl`'s own doc block describes -- this
    !| occupancy-failed point still gets a real histogram and still contributes to
    !| `global_js_divergence`/the permutation test below, entirely unaffected by the occupancy
    !| search's own verdict. The consensus mean pmf, averaging all three, is `[1/3, 0, 1/3, 1/3]`
    !| with `mean_pmf_counts=[4, 0, 4, 4]`. Study 3's own pmf puts everything in a bin that holds
    !| only 4 of the pooled pool's 12 replicates, so drawing (without
    !| replacement, `random_multiv_hypergeom`) another 4-for-4 landing entirely in that one bin
    !| purely by chance is exceedingly rare -- its empirical p-value must come out small, while
    !| studies 1/2's own draws, being close to what the consensus itself is built from, should not
    !| be nearly as extreme. A fixed random_seed makes the outcome fully deterministic, so this is
    !| not a flaky probabilistic assertion.
    subroutine test_run_js_comp_test_three_studies_outlier_has_small_p_value()
        integer(int32), parameter :: n_studies = 3, max_n_genes_all_studies = 2, max_n_reps_all_studies = 4
        integer(int32), parameter :: n_points = 1, n_neighbors = 1, n_permutations = 500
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
        integer(int32) :: ierr, i_study
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

        do i_study = 1, n_studies
            gene_means(:, i_study) = [1.0_real64, 5.0_real64]
            residuals(:, 2, i_study) = nan_val
        end do
        residuals(:, 1, 1) = [-1.0_real64, -1.0_real64, 1.0_real64, 1.0_real64]
        residuals(:, 1, 2) = [-1.0_real64, -1.0_real64, 1.0_real64, 1.0_real64]
        residuals(:, 1, 3) = [-3.9_real64, -3.9_real64, -3.9_real64, -3.9_real64]

        x_star = [1.0_real64]

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, &
                              ierr=ierr, n_permutations=n_permutations, random_seed=42_int32, m_min=4_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_run_js_comp_test_three_studies_outlier_has_small_p_value: ierr should be OK")

        call assert_equal_real(shared_residual_range_low(1), -3.9_real64, TOL, &
                               "test_run_js_comp_test_three_studies_outlier_has_small_p_value: shared_residual_range_low")
        call assert_equal_real(shared_residual_range_high(1), 1.0_real64, TOL, &
                               "test_run_js_comp_test_three_studies_outlier_has_small_p_value: shared_residual_range_high")
        call assert_equal_int(n_bins_per_point(1), 4_int32, &
                              "test_run_js_comp_test_three_studies_outlier_has_small_p_value: n_bins_per_point == m_min")
        call assert_true(occupancy_failed(1), &
                         "test_run_js_comp_test_three_studies_outlier_has_small_p_value: "// &
                         "the pooled pool's 2nd bin is always empty, so occupancy fails even at m_min")

        call assert_equal_array_int(mean_pmf_counts(1, 1:4), [4, 0, 4, 4], 4_int32, &
                                    "test_run_js_comp_test_three_studies_outlier_has_small_p_value: mean_pmf_counts")

        call assert_true(p_values(3) <= 0.05_real64, &
                         "test_run_js_comp_test_three_studies_outlier_has_small_p_value: "// &
                         "the outlier study's p-value should be small")
        call assert_true(p_values(3) < p_values(1), &
                         "test_run_js_comp_test_three_studies_outlier_has_small_p_value: "// &
                         "the outlier's p-value should be smaller than study 1's")
        call assert_true(p_values(3) < p_values(2), &
                         "test_run_js_comp_test_three_studies_outlier_has_small_p_value: "// &
                         "the outlier's p-value should be smaller than study 2's")
    end subroutine test_run_js_comp_test_three_studies_outlier_has_small_p_value

    !> Compliance-review fix (Issue #187 cleanup): `min_residuals_per_bin`'s `DM_MIN` used to
    !| disagree between this routine (`1`) and `run_js_comp_test_parameter_search` (`0`) even
    !| though both forward the same argument into the same
    !| [[tox_data_integration_js_comp_test_binning_impl(module):determine_bin_count_occupancy_impl(interface)]]
    !| occupancy search -- a caller passing `0` was rejected here while accepted (and relied upon)
    !| by the sibling entry point's own tests. Fixed by loosening this routine's bound to `0` too.
    !|
    !| Identical fixture to `test_run_js_comp_test_two_studies_hand_traceable` above (same
    !| `gene_means`/`residuals`/`x_star`, pooled residuals `[-1, 1, -3, 3]`, own
    !| `shared_residual_range_low`/`_high` = -2.7/2.7 -- see that test's docstring for the
    !| derivation), except `min_residuals_per_bin=0_int32` (proving the loosened bound is genuinely
    !| accepted, not just documentation) and an explicit `m_max=4_int32` to bound the occupancy
    !| search's early-return branch deterministically -- with `min_residuals_per_bin=0`, occupancy
    !| is trivially satisfied at every candidate `M` (`min_occ >= 0` always holds), so without a
    !| bounded `m_max` the search would run all the way to the default `m_max=120` instead of
    !| stopping at `M=4`. Unlike the hand-traceable test above (which FAILS at the default `m_min=3`
    !| and never reaches `M=4` at all), forcing `M=4` here reproduces the SAME per-bin split that
    !| test's own pre-Step-3 fixture had (`[0,1,1,0]`/`[1,0,0,1]`): at `M=4` the still-symmetric
    !| `[-2.7, 2.7]` range splits this data into the same relative quarters the old `[-4, 4]` range
    !| did, so every downstream numeric result (`counts`, `mean_pmf`, `global_js_divergence`) is
    !| unchanged from before Step 3 -- only `occupancy_failed`'s reason for being `.false.` differs
    !| (trivially satisfied here vs. genuinely satisfied in a from-scratch search).
    subroutine test_run_js_comp_test_accepts_min_residuals_per_bin_zero()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 1, n_neighbors = 1
        real(real64), parameter :: LOG2_3 = 1.5849625007211562_real64 ! log2(3) = ln(3)/ln(2)
        real(real64), parameter :: EXPECTED_JSD = 1.5_real64 - 0.75_real64*LOG2_3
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
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

        gene_means(:, 1) = [1.0_real64, 5.0_real64]
        gene_means(:, 2) = [1.0_real64, 5.0_real64]

        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 2, 1) = nan_val
        residuals(:, 1, 2) = [-3.0_real64, 3.0_real64]
        residuals(:, 2, 2) = nan_val

        x_star = [1.0_real64]

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, &
                              ierr=ierr, n_permutations=0_int32, random_seed=1_int32, min_residuals_per_bin=0_int32, &
                              m_max=4_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: "// &
                              "min_residuals_per_bin=0 must be accepted, not rejected by DM_MIN")
        call assert_equal_real(shared_residual_range_low(1), -2.7_real64, TOL, &
                               "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: shared_residual_range_low")
        call assert_equal_real(shared_residual_range_high(1), 2.7_real64, TOL, &
                               "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: shared_residual_range_high")

        call assert_equal_int(n_bins_per_point(1), 4_int32, &
                              "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: "// &
                              "occupancy search reaches m_max=4 (trivially satisfied throughout)")
        call assert_equal_int(max_n_bins_per_point, 4_int32, &
                              "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: max_n_bins_per_point is 4")
        call assert_false(occupancy_failed(1), &
                          "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: "// &
                          "min_residuals_per_bin=0 trivially satisfies the occupancy criterion")

        call assert_equal_array_int(counts(1, 1:4, 1), [0, 1, 1, 0], 4_int32, &
                                    "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: study 1 counts")
        call assert_equal_array_int(counts(1, 1:4, 2), [1, 0, 0, 1], 4_int32, &
                                    "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: study 2 counts")

        call assert_equal_array_real(mean_pmf(1, 1:4), [0.25_real64, 0.25_real64, 0.25_real64, 0.25_real64], 4_int32, TOL, &
                                     "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: mean_pmf should be uniform")

        call assert_equal_real(global_js_divergence(1), EXPECTED_JSD, 1d-9, &
                               "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: study 1 global JSD, closed form")
        call assert_equal_real(global_js_divergence(2), EXPECTED_JSD, 1d-9, &
                               "test_run_js_comp_test_accepts_min_residuals_per_bin_zero: study 2 global JSD, closed form")
    end subroutine test_run_js_comp_test_accepts_min_residuals_per_bin_zero

    !> Characterization (golden) test for run_js_comp_test, written against the pre-refactor code
    !| before its Pass B/C loops moved onto the per-point helpers (determine_point_bin_count,
    !| build_point_study_histogram): every expected value below was captured from that code's own
    !| output, printed at full precision (es25.17); integers are compared exactly, reals to a relative
    !| 1e-13 (an optimised build may contract into FMA and move the last bit). This is
    !| deliberately not a hand-derived test -- it exists purely to prove the refactor is
    !| bit-for-bit behavior-preserving. Exception: `p_values` were re-captured after two fixes to
    !| the permutation test -- the random_multiv_hypergeom last-population depletion fix, and
    !| recomputing the equal-weight consensus from the permuted pmfs in every permutation instead
    !| of comparing against the observed consensus (the old values characterised both bugs); all
    !| other values are still the pre-refactor capture. `p_values_observed_consensus` keeps the
    !| observed-consensus null on the same draws, so it must equal the `p_values` captured after the
    !| depletion fix but before the consensus fix. Fixture: build_run_js_comp_test_golden_fixture (3 studies,
    !| uneven replicate counts, NaN means and residuals), 3 reference points, 4 neighbors,
    !| `m_min=2`, `m_max=12`, `min_residuals_per_bin=3` (so the points pick different bin counts,
    !| 6/5/3, exercising the zero padding up to `max_n_bins_per_point`),
    !| 300 permutations with `random_seed=7`.
    subroutine test_run_js_comp_test_golden_regression()
        integer(int32), parameter :: n_studies = 3, max_n_genes_all_studies = 10, max_n_reps_all_studies = 4
        integer(int32), parameter :: n_points = 3, n_neighbors = 4
        real(real64) :: gene_means(max_n_genes_all_studies, n_studies)
        integer(int32) :: gene_means_perms(max_n_genes_all_studies, n_studies)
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
        integer(int32) :: row6(6)
        character(len=*), parameter :: name = "test_run_js_comp_test_golden_regression: "
        ! Reals are compared to 1e-13 relative: an optimised build (`-O3 -march=native`, CI's
        ! --max-performance) may contract a*b+c into one FMA and move the last bit. Every integer
        ! output (bins, counts, indices) stays exact.
        real(real64), parameter :: GOLDEN_RTOL = 1.0e-13_real64

        call build_run_js_comp_test_golden_fixture(gene_means, gene_means_perms, residuals, x_star)

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, &
                              ierr=ierr, n_permutations=300_int32, random_seed=7_int32, m_min=2_int32, &
                              m_max=12_int32, min_residuals_per_bin=3_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_equal_int(max_n_bins_per_point, 6_int32, name//"max_n_bins_per_point")
        call assert_equal_array_int(n_bins_per_point, [6, 5, 3], n_points, name//"n_bins_per_point")
        call assert_equal_array_int(n_pooled_residuals, [35, 36, 35], n_points, name//"n_pooled_residuals")
        call assert_equal_array_int(min_bin_occupancy, [3, 3, 6], n_points, name//"min_bin_occupancy")
        call assert_equal_array_int(max_bin_occupancy, [10, 12, 21], n_points, name//"max_bin_occupancy")
        call assert_equal_array_int(sturges_bins, [5, 5, 5], n_points, name//"sturges_bins")
        call assert_equal_array_int(fd_bins, [4, 5, 4], n_points, name//"fd_bins")
        call assert_equal_array_int(mean_pmf_included_n_reps, [35, 36, 35], n_points, name//"mean_pmf_included_n_reps")
        call assert_equal_array_int(included_n_reps, [15, 16, 16, 12, 12, 11, 8, 8, 8], n_points*n_studies, &
                                    name//"included_n_reps", n_rows=n_points)
        call assert_equal_array_int(neighborhood_indices, [6, 7, 10, 1, 5, 9, 2, 3, 2, 9, 5, 3, 1, 5, 4, 9, 5, 1, &
                                    4, 9, 2, 9, 4, 7, 5, 4, 2, 3, 2, 4, 5, 3, 7, 1, 6, 3], &
                                    n_neighbors*n_points*n_studies, name//"neighborhood_indices", n_rows=n_neighbors)
        call assert_equal_array_int(neighborhood_range, [2, 5, 6, 9, 6, 9, 1, 4, 1, 4, 3, 6, 1, 4, 1, 4, 4, 7], &
                                    2*n_points*n_studies, name//"neighborhood_range", n_rows=2_int32)
        call assert_false(any(occupancy_failed), name//"no point fails occupancy")
        call assert_allclose_array_real(mean_bin_occupancy, [5.83333333333333304e+00_real64, 7.20000000000000018e+00_real64, &
                1.16666666666666661e+01_real64], n_points, GOLDEN_RTOL, 0.0_real64, name//"mean_bin_occupancy")
        call assert_allclose_array_real(shared_residual_range_low, [-2.14699999999999980e+00_real64, -2.13749999999999973e+00_real64, &
                -9.49999999999999956e-01_real64], n_points, GOLDEN_RTOL, 0.0_real64, name//"shared_residual_range_low")
        call assert_allclose_array_real(shared_residual_range_high, [1.94799999999999907e+00_real64, 2.28500000000000014e+00_real64, &
                2.66599999999999859e+00_real64], n_points, GOLDEN_RTOL, 0.0_real64, name//"shared_residual_range_high")
        call assert_allclose_array_real(js_divergences, [7.15954711919930820e-02_real64, 5.69340969660712404e-02_real64, &
                1.53345794194357406e-02_real64, 1.59340812730354997e-01_real64, &
                7.83994812628129034e-02_real64, 1.55068230944686806e-02_real64, &
                2.10317408393713295e-01_real64, 2.15286223168920043e-01_real64, &
                9.71785165582409738e-02_real64], n_points*n_studies, GOLDEN_RTOL, 0.0_real64, &
                                     name//"js_divergences", n_rows=n_points)
        call assert_allclose_array_real(weights, [3.26797385620915037e-01_real64, 3.39869281045751648e-01_real64, &
                3.33333333333333315e-01_real64, 3.33333333333333315e-01_real64, &
                3.40425531914893609e-01_real64, 3.26241134751773076e-01_real64, &
                3.30769230769230760e-01_real64, 3.38461538461538480e-01_real64, &
                3.30769230769230760e-01_real64], n_points*n_studies, GOLDEN_RTOL, 0.0_real64, &
                                     name//"weights", n_rows=n_points)
        call assert_allclose_array_real(global_js_divergence, [4.78588898838338689e-02_real64, 8.48617529169309465e-02_real64, &
                1.74576296864357827e-01_real64], n_studies, GOLDEN_RTOL, 0.0_real64, name//"global_js_divergence")
        ! p_values re-captured after the random_multiv_hypergeom last-bin depletion fix and the
        ! per-permutation consensus fix (100/301, 32/301, 1/301)
        call assert_allclose_array_real(p_values, [3.32225913621262470e-01_real64, 1.06312292358803989e-01_real64, &
                3.32225913621262466e-03_real64], n_studies, GOLDEN_RTOL, 0.0_real64, name//"p_values")
        ! p_values_observed_consensus compares the same permutations against the observed
        ! consensus, as p_values did before the per-permutation consensus fix, so it must
        ! reproduce that capture exactly (49/301, 26/301, 8/301)
        call assert_allclose_array_real(p_values_observed_consensus, [1.62790697674418616e-01_real64, &
                8.63787375415282360e-02_real64, 2.65780730897009973e-02_real64], n_studies, GOLDEN_RTOL, 0.0_real64, &
                name//"p_values_observed_consensus")
        ! counts per (point, study), rows 1:max_n_bins_per_point -- rows beyond the point's own
        ! n_bins_per_point are the zero padding build_residual_histograms_impl guarantees
        row6 = counts(1, 1:6, 1)
        call assert_equal_array_int(row6, [0, 3, 5, 2, 3, 2], 6_int32, name//"counts(1,1)")
        row6 = counts(2, 1:6, 1)
        call assert_equal_array_int(row6, [0, 4, 5, 4, 3, 0], 6_int32, name//"counts(2,1)")
        row6 = counts(3, 1:6, 1)
        call assert_equal_array_int(row6, [8, 5, 3, 0, 0, 0], 6_int32, name//"counts(3,1)")
        row6 = counts(1, 1:6, 2)
        call assert_equal_array_int(row6, [3, 0, 3, 1, 1, 4], 6_int32, name//"counts(1,2)")
        row6 = counts(2, 1:6, 2)
        call assert_equal_array_int(row6, [3, 2, 2, 2, 3, 0], 6_int32, name//"counts(2,2)")
        row6 = counts(3, 1:6, 2)
        call assert_equal_array_int(row6, [6, 2, 3, 0, 0, 0], 6_int32, name//"counts(3,2)")
        row6 = counts(1, 1:6, 3)
        call assert_equal_array_int(row6, [0, 2, 2, 4, 0, 0], 6_int32, name//"counts(1,3)")
        row6 = counts(2, 1:6, 3)
        call assert_equal_array_int(row6, [0, 3, 5, 0, 0, 0], 6_int32, name//"counts(2,3)")
        row6 = counts(3, 1:6, 3)
        call assert_equal_array_int(row6, [7, 1, 0, 0, 0, 0], 6_int32, name//"counts(3,3)")
        row6 = mean_pmf_counts(1, 1:6)
        call assert_equal_array_int(row6, [3, 5, 10, 7, 4, 6], 6_int32, name//"mean_pmf_counts(1)")
        row6 = mean_pmf_counts(2, 1:6)
        call assert_equal_array_int(row6, [3, 9, 12, 6, 6, 0], 6_int32, name//"mean_pmf_counts(2)")
        row6 = mean_pmf_counts(3, 1:6)
        call assert_equal_array_int(row6, [21, 8, 6, 0, 0, 0], 6_int32, name//"mean_pmf_counts(3)")
    end subroutine test_run_js_comp_test_golden_regression

    !> determine_point_bin_count with the same neighbor count for every study must give exactly
    !| what the pre-refactor Pass B did: one multi-study gather_pooled_neighborhood_residuals call,
    !| then the plain determine_bin_count_occupancy wrapper (which seeds and heapsorts the
    !| permutation itself, exactly as the helper does). Fixture: the golden fixture's third
    !| reference point, whose per-study neighbor genes (captured from Pass A) are study 1
    !| `[2,9,5,3]`, study 2 `[2,9,4,7]`, study 3 `[7,1,6,3]`, with the golden test's occupancy
    !| options. Every output and the pooled buffer itself must match exactly. The same point as
    !| the middle one of three in a points-first index array (`i_index_point = 2`, the other
    !| points holding the out-of-range gene 999) must give the same pool and bin count.
    subroutine test_point_bin_count_uniform_matches_multi_study_gather()
        integer(int32), parameter :: n_studies = 3, n_genes = 10, n_reps = 4, k = 4, n_pool = n_reps*k*n_studies
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies), x_star(3)
        integer(int32) :: gene_means_perms(n_genes, n_studies)
        integer(int32) :: point_indices(k, n_studies), point_n_neighbors(n_studies), three_point_indices(k, 3, n_studies)
        real(real64) :: tmp_pooled(n_pool), reference_pool(n_pool)
        integer(int32) :: tmp_perm(n_pool), tmp_bin_counts(MAX_N_BINS), tmp_group_perm(n_pool)
        integer(int32) :: tmp_ends(n_studies), tmp_sizes(n_studies)
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        integer(int32) :: ref_n_bins, ref_n_pooled, ref_min_occ, ref_max_occ, ref_sturges, ref_fd, ref_ierr
        real(real64) :: low, high, mean_occ, ref_low, ref_high, ref_mean_occ
        logical(c_bool) :: failed, ref_failed
        character(len=*), parameter :: name = "test_point_bin_count_uniform_matches_multi_study_gather: "

        call build_run_js_comp_test_golden_fixture(gene_means, gene_means_perms, residuals, x_star)
        point_indices = reshape([2, 9, 5, 3, 2, 9, 4, 7, 7, 1, 6, 3], [k, n_studies])
        point_n_neighbors = k

        call determine_point_bin_count(residuals, n_reps, n_genes, n_studies, k, 1_int32, point_indices, 1_int32, &
                                       point_n_neighbors, &
                                       n_bins, failed, low, high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, &
                                       tmp_pooled, tmp_perm, tmp_bin_counts, tmp_group_perm, tmp_ends, &
                                       tmp_sizes, m_min=2_int32, m_max=12_int32, &
                                       min_residuals_per_bin=3_int32)

        call gather_pooled_neighborhood_residuals(residuals, n_reps, n_genes, k, n_studies, point_indices, &
                                                   reference_pool, ref_ierr)
        call assert_equal_int(get_err_code(ref_ierr), ERR_OK, name//"reference gather ierr")
        call determine_bin_count_occupancy(reference_pool, n_pool, n_reps, k, ref_n_bins, ref_failed, ref_low, ref_high, &
                                           ref_n_pooled, ref_min_occ, ref_mean_occ, ref_max_occ, ref_sturges, ref_fd, &
                                           m_min=2_int32, m_max=12_int32, min_residuals_per_bin=3_int32, ierr=ref_ierr)
        call assert_equal_int(get_err_code(ref_ierr), ERR_OK, name//"reference occupancy ierr")

        call assert_equal_array_real_nan_exact(tmp_pooled, reference_pool, n_pool, name//"pooled layout")
        call assert_equal_int(n_bins, ref_n_bins, name//"selected_n_bins")
        call assert_true(failed .eqv. ref_failed, name//"occupancy_failed")
        call assert_equal_real(low, ref_low, 0.0_real64, name//"shared_residual_range_low")
        call assert_equal_real(high, ref_high, 0.0_real64, name//"shared_residual_range_high")
        call assert_equal_int(n_pooled, ref_n_pooled, name//"n_pooled_residuals")
        call assert_equal_int(min_occ, ref_min_occ, name//"min_bin_occupancy")
        call assert_equal_real(mean_occ, ref_mean_occ, 0.0_real64, name//"mean_bin_occupancy")
        call assert_equal_int(max_occ, ref_max_occ, name//"max_bin_occupancy")
        call assert_equal_int(sturges, ref_sturges, name//"sturges_bins")
        call assert_equal_int(fd, ref_fd, name//"fd_bins")

        three_point_indices = 999_int32
        three_point_indices(:, 2, :) = point_indices
        call determine_point_bin_count(residuals, n_reps, n_genes, n_studies, k, 3_int32, three_point_indices, 2_int32, &
                                       point_n_neighbors, &
                                       n_bins, failed, low, high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, &
                                       tmp_pooled, tmp_perm, tmp_bin_counts, tmp_group_perm, tmp_ends, &
                                       tmp_sizes, m_min=2_int32, m_max=12_int32, &
                                       min_residuals_per_bin=3_int32)
        call assert_equal_array_real_nan_exact(tmp_pooled, reference_pool, n_pool, name//"middle of three points: pool")
        call assert_equal_int(n_bins, ref_n_bins, name//"middle of three points: selected_n_bins")
    end subroutine test_point_bin_count_uniform_matches_multi_study_gather

    !> Ragged per-study neighbor counts `(2, 1, 3)`, 2 replicates, 4 genes. The per-study gene lists
    !| are study 1 `[3, 1]`, study 2 `[2]`, study 3 `[4, 2, 1]`; every unused slot of
    !| `neighborhood_indices` holds the out-of-range gene `999`, so reading one would raise
    !| ERR_INVALID_INPUT. Built by hand, the pool is study 1's gene 3 `[-0.5, 0.6]` and gene 1
    !| `[0.1, -0.2]`, then study 2's gene 2 `[-1.3, NaN]`, then study 3's genes 4 `[NaN, 2.8]`,
    !| 2 `[2.3, -2.4]` and 1 `[-2.1, 2.2]`: 12 slots, 10 of them non-NaN. The helper must write
    !| exactly that into `tmp_pooled_residuals(1:12)`, and its outputs must match the plain
    !| determine_bin_count_occupancy wrapper run on the hand-built pool, with the diagnostic
    !| neighbor count `(2+1+3 + 3/2)/3 = 7/3 = 2`.
    !| In MODE_BIN_COUNT_STONE_EQUAL the same ragged, NaN-holding pool must give exactly what
    !| determine_bin_count_stone gives on it, with study blocks of 4, 2 and 6 slots.
    subroutine test_point_bin_count_ragged_matches_hand_built_pool()
        integer(int32), parameter :: n_studies = 3, n_genes = 4, n_reps = 2, max_k = 3
        real(real64) :: residuals(n_reps, n_genes, n_studies), hand_pool(12)
        integer(int32) :: point_indices(max_k, n_studies), point_n_neighbors(n_studies)
        real(real64) :: tmp_pooled(n_reps*max_k*n_studies)
        integer(int32) :: tmp_perm(n_reps*max_k*n_studies), tmp_bin_counts(MAX_N_BINS), &
            tmp_group_perm(n_reps*max_k*n_studies)
        integer(int32) :: tmp_ends(n_studies), tmp_sizes(n_studies)
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        integer(int32) :: ref_n_bins, ref_n_pooled, ref_min_occ, ref_max_occ, ref_sturges, ref_fd, ref_ierr
        real(real64) :: low, high, mean_occ, ref_low, ref_high, ref_mean_occ, nan_val
        logical(c_bool) :: failed, ref_failed
        type(stone_outputs) :: stone_ref
        character(len=*), parameter :: name = "test_point_bin_count_ragged_matches_hand_built_pool: "

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        residuals(:, 1, 1) = [0.1_real64, -0.2_real64]
        residuals(:, 2, 1) = [0.3_real64, 0.4_real64]
        residuals(:, 3, 1) = [-0.5_real64, 0.6_real64]
        residuals(:, 4, 1) = [0.7_real64, -0.8_real64]
        residuals(:, 1, 2) = [1.1_real64, 1.2_real64]
        residuals(:, 2, 2) = [-1.3_real64, nan_val]
        residuals(:, 3, 2) = [1.5_real64, 1.6_real64]
        residuals(:, 4, 2) = [1.7_real64, 1.8_real64]
        residuals(:, 1, 3) = [-2.1_real64, 2.2_real64]
        residuals(:, 2, 3) = [2.3_real64, -2.4_real64]
        residuals(:, 3, 3) = [2.5_real64, 2.6_real64]
        residuals(:, 4, 3) = [nan_val, 2.8_real64]

        point_indices = reshape([3, 1, 999, 2, 999, 999, 4, 2, 1], [max_k, n_studies])
        point_n_neighbors = [2, 1, 3]
        hand_pool = [-0.5_real64, 0.6_real64, 0.1_real64, -0.2_real64, -1.3_real64, nan_val, &
                     nan_val, 2.8_real64, 2.3_real64, -2.4_real64, -2.1_real64, 2.2_real64]

        call determine_point_bin_count(residuals, n_reps, n_genes, n_studies, max_k, 1_int32, point_indices, 1_int32, &
                                       point_n_neighbors, &
                                       n_bins, failed, low, high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, &
                                       tmp_pooled, tmp_perm, tmp_bin_counts, tmp_group_perm, tmp_ends, &
                                       tmp_sizes, m_min=2_int32, m_max=8_int32, &
                                       min_residuals_per_bin=1_int32)
        call assert_equal_array_real_nan_exact(tmp_pooled(1:12), hand_pool, 12_int32, name//"pooled layout")
        call assert_equal_int(n_pooled, 10_int32, name//"n_pooled_residuals: 12 slots minus 2 NaN")

        call determine_bin_count_occupancy(hand_pool, 12_int32, n_reps, 2_int32, ref_n_bins, ref_failed, ref_low, ref_high, &
                                           ref_n_pooled, ref_min_occ, ref_mean_occ, ref_max_occ, ref_sturges, ref_fd, &
                                           m_min=2_int32, m_max=8_int32, min_residuals_per_bin=1_int32, ierr=ref_ierr)
        call assert_equal_int(get_err_code(ref_ierr), ERR_OK, name//"reference occupancy ierr")

        call assert_equal_int(n_bins, ref_n_bins, name//"selected_n_bins")
        call assert_true(failed .eqv. ref_failed, name//"occupancy_failed")
        call assert_equal_real(low, ref_low, 0.0_real64, name//"shared_residual_range_low")
        call assert_equal_real(high, ref_high, 0.0_real64, name//"shared_residual_range_high")
        call assert_equal_int(n_pooled, ref_n_pooled, name//"n_pooled_residuals vs reference")
        call assert_equal_int(min_occ, ref_min_occ, name//"min_bin_occupancy")
        call assert_equal_real(mean_occ, ref_mean_occ, 0.0_real64, name//"mean_bin_occupancy")
        call assert_equal_int(max_occ, ref_max_occ, name//"max_bin_occupancy")
        call assert_equal_int(sturges, ref_sturges, name//"sturges_bins")
        call assert_equal_int(fd, ref_fd, name//"fd_bins")

        ! The same ragged pool (with its NaN slots) in a Stone mode: the result must equal
        ! determine_bin_count_stone on the pool rebuilt study by study, labelled by block --
        ! failure included, should this small fixture not support any bin count.
        call determine_point_bin_count(residuals, n_reps, n_genes, n_studies, max_k, 1_int32, point_indices, 1_int32, &
                                       point_n_neighbors, &
                                       n_bins, failed, low, high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, &
                                       tmp_pooled, tmp_perm, tmp_bin_counts, tmp_group_perm, tmp_ends, &
                                       tmp_sizes, m_min=2_int32, m_max=8_int32, &
                                       min_residuals_per_bin=1_int32, bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_array_int(tmp_ends, [4_int32, 6_int32, 12_int32], n_studies, name//"Stone: block ends")
        call stone_reference_point(residuals, point_indices, point_n_neighbors, MODE_BIN_COUNT_STONE_EQUAL, stone_ref, &
                                   m_min=2_int32, m_max=8_int32, min_residuals_per_bin=1_int32)
        call assert_point_matches_stone(name//"Stone: ", stone_ref, n_bins, failed, low, high, n_pooled, min_occ, &
                                        mean_occ, max_occ, sturges, fd)
    end subroutine test_point_bin_count_ragged_matches_hand_built_pool

    !> The Sturges diagnostic uses the rounded mean per-study neighbor count
    !| `(sum(point_n_neighbors) + n_studies/2)/n_studies`, not a truncated or a rounded-up one.
    !| 4 replicates, 3 studies, all residuals finite, Sturges = `1 + nint(log2(4*n))`:
    !|   counts (2,1,2): sum 5, rounded mean `(5+1)/3 = 2` (truncation would give 1)
    !|     -> `4*2 = 8`, `log2 8 = 3`, Sturges = 4 (truncation: `log2 4 = 2`, Sturges 3)
    !|   counts (2,1,1): sum 4, rounded mean `(4+1)/3 = 1` (rounding up would give 2)
    !|     -> `4*1 = 4`, `log2 4 = 2`, Sturges = 3 (rounding up: Sturges 4)
    subroutine test_point_bin_count_rounded_mean_diagnostic_count()
        integer(int32), parameter :: n_studies = 3, n_genes = 2, n_reps = 4, max_k = 2
        real(real64) :: residuals(n_reps, n_genes, n_studies)
        integer(int32) :: point_indices(max_k, n_studies)
        real(real64) :: tmp_pooled(n_reps*max_k*n_studies)
        integer(int32) :: tmp_perm(n_reps*max_k*n_studies), tmp_bin_counts(MAX_N_BINS), &
            tmp_group_perm(n_reps*max_k*n_studies)
        integer(int32) :: tmp_ends(n_studies), tmp_sizes(n_studies)
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr, i_rep, i_gene, i_study
        real(real64) :: low, high, mean_occ
        logical(c_bool) :: failed
        character(len=*), parameter :: name = "test_point_bin_count_rounded_mean_diagnostic_count: "

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                do i_rep = 1, n_reps
                    residuals(i_rep, i_gene, i_study) = real(i_rep + 4*i_gene + 10*i_study, real64)/10.0_real64
                end do
            end do
        end do
        point_indices = reshape([1, 2, 1, 2, 2, 1], [max_k, n_studies])

        call determine_point_bin_count(residuals, n_reps, n_genes, n_studies, max_k, 1_int32, point_indices, 1_int32, &
                                       [2, 1, 2], &
                                       n_bins, failed, low, high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, &
                                       tmp_pooled, tmp_perm, tmp_bin_counts, tmp_group_perm, tmp_ends, &
                                       tmp_sizes, min_residuals_per_bin=1_int32)
        call assert_equal_int(n_pooled, 20_int32, name//"(2,1,2) n_pooled_residuals = 4*5")
        call assert_equal_int(sturges, 4_int32, name//"(2,1,2) Sturges from rounded mean 2")

        call determine_point_bin_count(residuals, n_reps, n_genes, n_studies, max_k, 1_int32, point_indices, 1_int32, &
                                       [2, 1, 1], &
                                       n_bins, failed, low, high, n_pooled, min_occ, mean_occ, max_occ, sturges, fd, &
                                       tmp_pooled, tmp_perm, tmp_bin_counts, tmp_group_perm, tmp_ends, &
                                       tmp_sizes, min_residuals_per_bin=1_int32)
        call assert_equal_int(n_pooled, 16_int32, name//"(2,1,1) n_pooled_residuals = 4*4")
        call assert_equal_int(sturges, 3_int32, name//"(2,1,1) Sturges from rounded mean 1")
    end subroutine test_point_bin_count_rounded_mean_diagnostic_count

    !> build_point_study_histogram must write exactly the matching row of one multi-point
    !| build_residual_histograms call, including the zero padding up to `max_n_bins = 6`, and
    !| leave the other row untouched (prefilled with -7 / -7.0 until its own call). One
    !| study, 3 replicates, 5 genes, 2 reference points with 2 neighbors each.
    !|   Point 1: genes `[2, 4]`, range `[-1, 1]`, 4 bins of width 0.5. Values -0.9, 0.1, 0.6,
    !|     0.95, -0.2 (plus one NaN) land in bins 1, 3, 4, 4, 2 -> counts `[1, 1, 1, 2, 0, 0]`, 5
    !|     included.
    !|   Point 2: genes `[1, 5]`, range `[-2, 3]`, 6 bins of width 5/6. Values 0.0, 2.9, -1.5,
    !|     5.0 (clamped to 3 -> last bin), -3.0 (clamped to -2 -> bin 1), 1.0 land in bins 3, 6, 1,
    !|     6, 1, 4 -> counts `[2, 0, 1, 1, 0, 2]`, 6 included.
    !| (Both hand-binned, and re-checked with a small Python script using the same formula.)
    subroutine test_point_study_histogram_matches_multi_point_builder()
        integer(int32), parameter :: n_reps = 3, n_genes = 5, k = 2, n_points = 2, max_n_bins = 6
        real(real64) :: residuals_study(n_reps, n_genes), gathered(n_reps, k, n_points)
        integer(int32) :: neighbor_indices(k, n_points), n_bins_per_point(n_points)
        real(real64) :: range_low(n_points), range_high(n_points)
        integer(int32) :: multi_counts(n_points, max_n_bins), multi_included(n_points)
        real(real64) :: multi_pmf(n_points, max_n_bins)
        integer(int32) :: counts(n_points, max_n_bins), included, ierr, i_point, i_neighbor
        real(real64) :: pmf(n_points, max_n_bins), tmp_neighbor_residuals(n_reps, k), nan_val
        integer(int32) :: expected_counts(max_n_bins, n_points), expected_included(n_points)
        integer(int32) :: row_counts(max_n_bins), row_multi_counts(max_n_bins)
        real(real64) :: row_pmf(max_n_bins), row_multi_pmf(max_n_bins)
        character(len=*), parameter :: name = "test_point_study_histogram_matches_multi_point_builder: "

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        residuals_study(:, 1) = [0.0_real64, 2.9_real64, -1.5_real64]
        residuals_study(:, 2) = [-0.9_real64, 0.1_real64, 0.6_real64]
        residuals_study(:, 3) = [7.0_real64, 7.0_real64, 7.0_real64]
        residuals_study(:, 4) = [0.95_real64, -0.2_real64, nan_val]
        residuals_study(:, 5) = [5.0_real64, -3.0_real64, 1.0_real64]
        neighbor_indices = reshape([2, 4, 1, 5], [k, n_points])
        n_bins_per_point = [4, 6]
        range_low = [-1.0_real64, -2.0_real64]
        range_high = [1.0_real64, 3.0_real64]
        expected_counts = reshape([1, 1, 1, 2, 0, 0, 2, 0, 1, 1, 0, 2], [max_n_bins, n_points])
        expected_included = [5, 6]

        do i_point = 1, n_points
            do i_neighbor = 1, k
                gathered(:, i_neighbor, i_point) = residuals_study(:, neighbor_indices(i_neighbor, i_point))
            end do
        end do
        call build_residual_histograms(gathered, n_reps, k, n_points, range_low, range_high, max_n_bins, &
                                       n_bins_per_point, multi_counts, multi_pmf, multi_included, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"multi-point builder ierr")

        counts = -7_int32
        pmf = -7.0_real64
        do i_point = 1, n_points
            call build_point_study_histogram(residuals_study, n_reps, n_genes, k, neighbor_indices(:, i_point), &
                                             range_low(i_point), range_high(i_point), n_bins_per_point(i_point), &
                                             n_points, max_n_bins, i_point, counts, pmf, included, tmp_neighbor_residuals)
            row_counts = counts(i_point, :)
            call assert_equal_array_int(row_counts, expected_counts(:, i_point), max_n_bins, &
                                        name//"counts equal the hand-binned values")
            call assert_equal_int(included, expected_included(i_point), name//"included_n_reps by hand")
            row_multi_counts = multi_counts(i_point, :)
            call assert_equal_array_int(row_counts, row_multi_counts, max_n_bins, &
                                        name//"counts equal the multi-point builder's row")
            row_pmf = pmf(i_point, :)
            row_multi_pmf = multi_pmf(i_point, :)
            call assert_equal_array_real(row_pmf, row_multi_pmf, max_n_bins, 0.0_real64, &
                                         name//"pmf equals the multi-point builder's row")
            call assert_equal_int(included, multi_included(i_point), name//"included_n_reps vs multi-point")
            if (i_point == 1) then
                call assert_true(all(counts(2, :) == -7_int32) .and. all(pmf(2, :) == -7.0_real64), &
                                 name//"the other row is untouched")
            end if
        end do
    end subroutine test_point_study_histogram_matches_multi_point_builder

    !> NaN residuals are neither binned nor counted in `included_n_reps`. Range `[-1, 1]`, 2 bins
    !| of width 1, `max_n_bins = 3`, 3 replicates. Neighbors: gene 1 `[NaN, 0.3, NaN]`, gene 2
    !| all NaN, gene 3 `[-0.4, 0.8, 0.1]`. Only -0.4 (bin 1), 0.3, 0.8 and 0.1 (bin 2) count, so
    !| counts `[1, 3, 0]`, `included_n_reps = 4`, pmf `[0.25, 0.75, 0]`. With gene 2 as the only
    !| neighbor nothing is included at all: counts and pmf are all zero.
    subroutine test_point_study_histogram_excludes_nan_residuals()
        integer(int32), parameter :: n_reps = 3, n_genes = 3, max_n_bins = 3
        real(real64) :: residuals_study(n_reps, n_genes), nan_val
        real(real64) :: tmp3(n_reps, 3), tmp1(n_reps, 1), pmf(1, max_n_bins)
        integer(int32) :: counts(1, max_n_bins), included
        character(len=*), parameter :: name = "test_point_study_histogram_excludes_nan_residuals: "

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        residuals_study(:, 1) = [nan_val, 0.3_real64, nan_val]
        residuals_study(:, 2) = [nan_val, nan_val, nan_val]
        residuals_study(:, 3) = [-0.4_real64, 0.8_real64, 0.1_real64]

        call build_point_study_histogram(residuals_study, n_reps, n_genes, 3_int32, [1, 2, 3], -1.0_real64, 1.0_real64, &
                                         2_int32, 1_int32, max_n_bins, 1_int32, counts, pmf, included, tmp3)
        call assert_equal_int(included, 4_int32, name//"included_n_reps counts only the 4 finite residuals")
        call assert_equal_array_int(counts(1, :), [1, 3, 0], max_n_bins, name//"counts")
        call assert_equal_array_real(pmf(1, :), [0.25_real64, 0.75_real64, 0.0_real64], max_n_bins, TOL, name//"pmf")

        call build_point_study_histogram(residuals_study, n_reps, n_genes, 1_int32, [2], -1.0_real64, 1.0_real64, &
                                         2_int32, 1_int32, max_n_bins, 1_int32, counts, pmf, included, tmp1)
        call assert_equal_int(included, 0_int32, name//"all-NaN neighborhood: included_n_reps")
        call assert_equal_array_int(counts(1, :), [0, 0, 0], max_n_bins, name//"all-NaN neighborhood: counts")
        call assert_equal_array_real(pmf(1, :), [0.0_real64, 0.0_real64, 0.0_real64], max_n_bins, 0.0_real64, &
                                     name//"all-NaN neighborhood: pmf")
    end subroutine test_point_study_histogram_excludes_nan_residuals

    !> `n_neighbors = 3` but only 2 genes (`max_n_genes_all_studies = 2`): the generated wrapper
    !| run_js_comp_test's range validation (`n_neighbors <= max_n_genes_all_studies`) must reject
    !| it as ERR_INVALID_INPUT at argument position 5 (`n_neighbors`), before the implementation
    !| runs at all. Without that bound, Pass A (construct_neighborhoods_ranged_impl) would fill the
    !| third neighbor slot with the out-of-range gene index 3. The outputs are pre-filled with the
    !| sentinel -7 and must come back untouched; since the wrapper returns before the
    !| implementation runs, these asserts only confirm that nothing is written on rejection.
    subroutine test_run_js_comp_test_too_many_neighbors_sets_ierr()
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 1, n_neighbors = 3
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

        gene_means = reshape([1.0_real64, 2.0_real64, 1.0_real64, 2.0_real64], [2, 2])
        residuals = 0.5_real64
        x_star = [1.5_real64]

        counts = -7_int32
        pmfs = -7.0_real64
        included_n_reps = -7_int32
        mean_pmf = -7.0_real64
        mean_pmf_counts = -7_int32
        mean_pmf_included_n_reps = -7_int32
        js_divergences = -7.0_real64
        weights = -7.0_real64
        global_js_divergence = -7.0_real64
        p_values = -7.0_real64
        p_values_observed_consensus = -7.0_real64

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, ierr=ierr, n_permutations=10_int32)

        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_run_js_comp_test_too_many_neighbors_sets_ierr: wrapper range validation rejects "// &
                        "n_neighbors > max_n_genes_all_studies", arg_pos=5_int32)
        call assert_true(all(counts == -7_int32), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: counts untouched (no Pass C)")
        call assert_true(all(pmfs == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: pmfs untouched (no Pass C)")
        call assert_true(all(included_n_reps == -7_int32), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: included_n_reps untouched (no Pass C)")
        call assert_true(all(mean_pmf == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: mean_pmf untouched")
        call assert_true(all(mean_pmf_counts == -7_int32), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: mean_pmf_counts untouched")
        call assert_true(all(mean_pmf_included_n_reps == -7_int32), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: mean_pmf_included_n_reps untouched")
        call assert_true(all(js_divergences == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: js_divergences untouched")
        call assert_true(all(weights == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: weights untouched")
        call assert_true(all(global_js_divergence == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: global_js_divergence untouched")
        call assert_true(all(p_values == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: p_values untouched")
        call assert_true(all(p_values_observed_consensus == -7.0_real64), &
                         "test_run_js_comp_test_too_many_neighbors_sets_ierr: p_values_observed_consensus untouched")
    end subroutine test_run_js_comp_test_too_many_neighbors_sets_ierr

    !> A reversed residual-range quantile pair (lower 0.95 above upper 0.05) is rejected by
    !| run_js_comp_test at the upper quantile's position (40 in the plain wrapper). Before the
    !| check existed, R_low ended up above R_high, every residual was clamped into bin 1, every
    !| JSD became 0 and ierr stayed OK. Reuses test_run_js_comp_test_two_studies_hand_traceable's
    !| fixture.
    subroutine test_run_js_comp_test_rejects_reversed_residual_range_quantiles()
        character(len=*), parameter :: name = "test_run_js_comp_test_rejects_reversed_residual_range_quantiles: "
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 1, n_neighbors = 1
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
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

        gene_means(:, 1) = [1.0_real64, 5.0_real64]
        gene_means(:, 2) = [1.0_real64, 5.0_real64]

        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 2, 1) = nan_val
        residuals(:, 1, 2) = [-3.0_real64, 3.0_real64]
        residuals(:, 2, 2) = nan_val

        x_star = [1.0_real64]

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, &
                              ierr=ierr, n_permutations=0_int32, random_seed=1_int32, min_residuals_per_bin=1_int32, &
                              lower_residual_range_quantile=0.95_real64, upper_residual_range_quantile=0.05_real64)

        call assert_err(ierr, ERR_INVALID_INPUT, name//"upper quantile below lower quantile is rejected", 40_int32)
    end subroutine test_run_js_comp_test_rejects_reversed_residual_range_quantiles

    !> run_js_comp_test with study 2 entirely missing (every gene mean and residual NaN): study 2
    !| includes no residual at either reference point, so the consensus pmf is undefined and the call
    !| fails with ERR_INVALID_INPUT, argument position 0 (a runtime error, no single argument to
    !| blame). Before the check it returned OK with JSDs measured against a consensus summing to 1/2.
    subroutine test_run_js_comp_test_empty_study_sets_ierr()
        real(real64) :: study_2_means(4), study_2_residuals(2, 4)

        study_2_means = ieee_value(1.0_real64, ieee_quiet_nan)
        study_2_residuals = ieee_value(1.0_real64, ieee_quiet_nan)
        call assert_run_js_comp_test_rejects_empty_study("test_run_js_comp_test_empty_study_sets_ierr: ", &
                                                         study_2_means, study_2_residuals, &
                                                         reshape([4, 4, 0, 0], [2, 2]))
    end subroutine test_run_js_comp_test_empty_study_sets_ierr

    !> run_js_comp_test with study 2's gene means valid (1..4, so its neighborhoods are real genes)
    !| but every residual NaN: the same empty-study case reached through the residuals alone, which
    !| a check on the gene means could not see. Same expectation as the all-NaN study.
    subroutine test_run_js_comp_test_nan_residuals_only_study_sets_ierr()
        real(real64) :: study_2_residuals(2, 4)

        study_2_residuals = ieee_value(1.0_real64, ieee_quiet_nan)
        call assert_run_js_comp_test_rejects_empty_study("test_run_js_comp_test_nan_residuals_only_study_sets_ierr: ", &
                                                         [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64], &
                                                         study_2_residuals, reshape([4, 4, 0, 0], [2, 2]))
    end subroutine test_run_js_comp_test_nan_residuals_only_study_sets_ierr

    !> run_js_comp_test where only one (point, study) pair is empty: study 2 has valid means 1..4,
    !| NaN residuals for genes 1 and 2 (the neighbors of the first reference point, 1.5) and valid
    !| residuals `[-1, 1]`, `[-2, 2]` for genes 3 and 4 (the neighbors of the second, 3.5). So
    !| `included_n_reps` is 4 everywhere except (point 1, study 2), and that single empty pair is
    !| enough for ERR_INVALID_INPUT, argument position 0.
    subroutine test_run_js_comp_test_single_empty_point_sets_ierr()
        real(real64) :: study_2_residuals(2, 4)

        study_2_residuals(:, 1:2) = ieee_value(1.0_real64, ieee_quiet_nan)
        study_2_residuals(:, 3) = [-1.0_real64, 1.0_real64]
        study_2_residuals(:, 4) = [-2.0_real64, 2.0_real64]
        call assert_run_js_comp_test_rejects_empty_study("test_run_js_comp_test_single_empty_point_sets_ierr: ", &
                                                         [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64], &
                                                         study_2_residuals, reshape([4, 4, 0, 4], [2, 2]))
    end subroutine test_run_js_comp_test_single_empty_point_sets_ierr

    !> Control: two studies with partly different gene sets, the case `max_n_genes_all_studies`
    !| exists for. G = 12, R = 3. Study 1 has means g and lacks gene 4; study 2 has means g + 0.4
    !| and lacks gene 9. A missing gene is NaN in both `gene_means` and `residuals`; the others
    !| have residuals (0.5 + 0.1g) sin(1.7r + 0.9g + 1.3s), all non-NaN.
    !| - Fixed-k, 3 neighbors at x* = [3.7, 6.2, 9.3] (no distance ties). Each missing gene would be
    !|   a study's nearest gene at some point: study 1's gene 4 (distance 0.3) at 3.7, study 2's
    !|   gene 9 (mean 9.4, distance 0.1) at 9.3. Each study takes its 3 nearest genes that have a
    !|   mean instead: study 1 {3, 5, 2} at 3.7, study 2 {8, 10, 7} at 9.3, so no neighborhood
    !|   holds a missing gene.
    !| - Adaptive: construct_adaptive_neighborhoods with k_start 6, k_step 2, k_max 10 on the 22
    !|   pooled means. Its status is ok, so every neighborhood has at least one gene of each study
    !|   (default `min_study_neighbors = 1`), and every gene there has valid residuals.
    !| Both final runs therefore return ierr OK, every (point, study) includes residuals, and every
    !| JSD is finite and in [0, 1]: the empty-study checks do not fire on legitimately missing genes.
    subroutine test_final_runs_accept_partly_different_gene_sets()
        integer(int32), parameter :: n_studies = 2, n_genes = 12, n_reps = 3, n_points = 3, n_neighbors = 3
        integer(int32), parameter :: pool = n_genes*n_studies
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies), x_star(n_points)
        integer(int32) :: neighborhood_indices(n_neighbors, n_points, n_studies), neighborhood_range(2, n_points, n_studies)
        integer(int32) :: n_bins_per_point(n_points), max_n_bins_per_point, n_pooled_residuals(n_points)
        integer(int32) :: min_bin_occupancy(n_points), max_bin_occupancy(n_points), sturges_bins(n_points)
        integer(int32) :: fd_bins(n_points), counts(n_points, MAX_N_BINS, n_studies), &
            included_n_reps(n_points, n_studies)
        integer(int32) :: mean_pmf_counts(n_points, MAX_N_BINS), mean_pmf_included_n_reps(n_points)
        real(real64) :: shared_residual_range_low(n_points), shared_residual_range_high(n_points)
        real(real64) :: mean_bin_occupancy(n_points), pmfs(n_points, MAX_N_BINS, n_studies), &
            mean_pmf(n_points, MAX_N_BINS)
        real(real64) :: js_divergences(n_points, n_studies), weights(n_points, n_studies)
        real(real64) :: global_js_divergence(n_studies), p_values(n_studies)
        real(real64) :: p_values_observed_consensus(n_studies)
        logical(c_bool) :: occupancy_failed(n_points)
        real(real64) :: adaptive_x_star(pool), dispersion(pool), mads(pool)
        integer(int32) :: ranges(2, pool), n_per_point(n_studies, pool), stops(pool)
        integer(int32) :: n_adaptive_points, max_nn, status
        type(adaptive_run_outputs) :: out
        integer(int32) :: ierr, i_gene, i_study, i_rep
        character(len=*), parameter :: name = "test_final_runs_accept_partly_different_gene_sets: "

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                gene_means(i_gene, i_study) = real(i_gene, real64) + 0.4_real64*real(i_study - 1, real64)
                do i_rep = 1, n_reps
                    residuals(i_rep, i_gene, i_study) = (0.5_real64 + 0.1_real64*real(i_gene, real64))* &
                                                        sin(1.7_real64*real(i_rep, real64) + 0.9_real64*real(i_gene, real64) &
                                                            + 1.3_real64*real(i_study, real64))
                end do
            end do
        end do
        gene_means(4, 1) = ieee_value(0.0_real64, ieee_quiet_nan)
        residuals(:, 4, 1) = ieee_value(0.0_real64, ieee_quiet_nan)
        gene_means(9, 2) = ieee_value(0.0_real64, ieee_quiet_nan)
        residuals(:, 9, 2) = ieee_value(0.0_real64, ieee_quiet_nan)

        ! Fixed-k final run.
        x_star = [3.7_real64, 6.2_real64, 9.3_real64]
        call run_js_comp_test(n_studies, n_genes, n_reps, n_points, n_neighbors, gene_means, residuals, &
                              x_star, neighborhood_indices, neighborhood_range, n_bins_per_point, &
                              shared_residual_range_low, shared_residual_range_high, max_n_bins_per_point, &
                              occupancy_failed, n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                              max_bin_occupancy, sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, &
                              mean_pmf_counts, mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, &
                              p_values, p_values_observed_consensus, ierr=ierr, n_permutations=20_int32, &
                              random_seed=3_int32, m_min=2_int32, m_max=6_int32, min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"fixed-k ierr")
        call assert_false(any(neighborhood_indices(:, :, 1) == 4_int32), name//"fixed-k: study 1 never uses its missing gene 4")
        call assert_false(any(neighborhood_indices(:, :, 2) == 9_int32), name//"fixed-k: study 2 never uses its missing gene 9")
        call assert_true(any(neighborhood_indices(:, 1, 1) == 2_int32) .and. any(neighborhood_indices(:, 1, 1) == 3_int32) &
                         .and. any(neighborhood_indices(:, 1, 1) == 5_int32), &
                         name//"fixed-k: study 1 takes {2, 3, 5} at 3.7 in place of its missing nearest gene 4")
        call assert_true(any(neighborhood_indices(:, 3, 2) == 7_int32) .and. any(neighborhood_indices(:, 3, 2) == 8_int32) &
                         .and. any(neighborhood_indices(:, 3, 2) == 10_int32), &
                         name//"fixed-k: study 2 takes {7, 8, 10} at 9.3 in place of its missing nearest gene 9")
        call assert_true(all(included_n_reps == n_neighbors*n_reps), name//"fixed-k: every (point, study) includes 9 residuals")
        call assert_true(all(.not. ieee_is_nan(js_divergences)) .and. all(js_divergences >= 0.0_real64) .and. &
                         all(js_divergences <= 1.0_real64), name//"fixed-k: JSDs finite, in [0, 1]")
        call assert_true(all(.not. ieee_is_nan(global_js_divergence)) .and. all(global_js_divergence >= 0.0_real64) .and. &
                         all(global_js_divergence <= 1.0_real64), name//"fixed-k: global JSDs finite, in [0, 1]")

        ! Adaptive construction, then the adaptive final run on its ranges.
        call run_adaptive_construction(gene_means, residuals, 6_int32, 2_int32, 10_int32, n_adaptive_points, &
                                       adaptive_x_star, ranges, n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, ERR_OK, name//"adaptive construction status ok")
        call assert_true(n_adaptive_points >= 2_int32, name//"several adaptive reference points")
        call assert_true(all(n_per_point(:, 1:n_adaptive_points) >= 1_int32), &
                         name//"the construction gives every study a gene at every point")

        call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_adaptive_points), out, ierr, n_permutations=20_int32, &
                                random_seed=3_int32, m_min=2_int32, m_max=6_int32, min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"adaptive ierr")
        call assert_equal_array_int(out%n_per_point, n_per_point(:, 1:n_adaptive_points), n_studies*n_adaptive_points, &
                                    name//"adaptive: decoded counts equal the construction's", n_rows=n_studies)
        call assert_true(all(out%included > 0_int32), name//"adaptive: every (point, study) includes residuals")
        call assert_true(all(.not. ieee_is_nan(out%js)) .and. all(out%js >= 0.0_real64) .and. all(out%js <= 1.0_real64), &
                         name//"adaptive: JSDs finite, in [0, 1]")
        call assert_true(all(.not. ieee_is_nan(out%global_jsd)) .and. all(out%global_jsd >= 0.0_real64) .and. &
                         all(out%global_jsd <= 1.0_real64), name//"adaptive: global JSDs finite, in [0, 1]")
    end subroutine test_final_runs_accept_partly_different_gene_sets

    !> A NaN reference point is rejected by run_js_comp_test with ERR_NAN_INF at `x_star`'s
    !| position (8). Before the check the NaN point silently took the first `n_neighbors` genes in
    !| sorted order, the lowest means, and the call returned OK. Two studies with the same 4 genes
    !| (means 1..4, residuals `[-1, 1]`, `[-2, 2]`, ...), as in
    !| assert_run_js_comp_test_rejects_empty_study, with `x_star = [1.5, NaN]`.
    subroutine test_run_js_comp_test_rejects_nan_x_star()
        character(len=*), parameter :: name = "test_run_js_comp_test_rejects_nan_x_star: "
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 4, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 2, n_neighbors = 2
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

        gene_means(:, 1) = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        gene_means(:, 2) = gene_means(:, 1)
        residuals(:, :, 1) = reshape([-1.0_real64, 1.0_real64, -2.0_real64, 2.0_real64, &
                                      -1.0_real64, 1.0_real64, -2.0_real64, 2.0_real64], [2, 4])
        residuals(:, :, 2) = residuals(:, :, 1)
        x_star = [1.5_real64, ieee_value(1.0_real64, ieee_quiet_nan)]

        call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                              gene_means, residuals, x_star, neighborhood_indices, &
                              neighborhood_range, n_bins_per_point, shared_residual_range_low, shared_residual_range_high, &
                              max_n_bins_per_point, occupancy_failed, &
                              n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                              sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                              mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                              p_values_observed_consensus, ierr=ierr, n_permutations=0_int32, random_seed=1_int32, &
                              min_residuals_per_bin=1_int32)

        call assert_err(ierr, ERR_NAN_INF, name//"a NaN reference point is rejected", arg_pos=8_int32)
    end subroutine test_run_js_comp_test_rejects_nan_x_star

    !> The same through `run_js_comp_test` (the fixture of
    !| `test_run_js_comp_test_two_studies_hand_traceable`): `n_permutations=0` gives NaN
    !| `p_values` and `p_values_observed_consensus`, while the JSDs and `ierr` are unaffected;
    !| the control with `n_permutations=2` on the same input gives finite p-values in (0, 1].
    subroutine test_run_js_comp_test_zero_permutations_gives_nan_p_values()
        character(len=*), parameter :: name = "test_run_js_comp_test_zero_permutations_gives_nan_p_values: "
        integer(int32), parameter :: n_studies = 2, max_n_genes_all_studies = 2, max_n_reps_all_studies = 2
        integer(int32), parameter :: n_points = 1, n_neighbors = 1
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
        integer(int32) :: ierr, i_run
        integer(int32), parameter :: n_permutations_runs(2) = [0_int32, 2_int32]
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        gene_means(:, 1) = [1.0_real64, 5.0_real64]
        gene_means(:, 2) = [1.0_real64, 5.0_real64]
        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 2, 1) = nan_val
        residuals(:, 1, 2) = [-3.0_real64, 3.0_real64]
        residuals(:, 2, 2) = nan_val
        x_star = [1.0_real64]

        do i_run = 1, 2
            p_values = -1.0_real64
            p_values_observed_consensus = -1.0_real64
            call run_js_comp_test(n_studies, max_n_genes_all_studies, max_n_reps_all_studies, n_points, n_neighbors, &
                                  gene_means, residuals, x_star, neighborhood_indices, &
                                  neighborhood_range, n_bins_per_point, shared_residual_range_low, &
                                  shared_residual_range_high, max_n_bins_per_point, occupancy_failed, &
                                  n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, max_bin_occupancy, &
                                  sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, mean_pmf_counts, &
                                  mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, p_values, &
                                  p_values_observed_consensus, ierr=ierr, n_permutations=n_permutations_runs(i_run), &
                                  random_seed=1_int32, min_residuals_per_bin=1_int32)
            call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr should be OK")
            call assert_true(all(.not. ieee_is_nan(global_js_divergence)), name//"global_js_divergence is finite")
            if (n_permutations_runs(i_run) == 0_int32) then
                call assert_true(all(ieee_is_nan(p_values)), name//"n_permutations=0: p_values are NaN (not computed)")
                call assert_true(all(ieee_is_nan(p_values_observed_consensus)), &
                                 name//"n_permutations=0: p_values_observed_consensus are NaN (not computed)")
            else
                call assert_true(all(.not. ieee_is_nan(p_values) .and. p_values > 0.0_real64 .and. p_values <= 1.0_real64), &
                                 name//"control, n_permutations=2: p_values are finite in (0, 1]")
                call assert_true(all(.not. ieee_is_nan(p_values_observed_consensus) &
                                     .and. p_values_observed_consensus > 0.0_real64 &
                                     .and. p_values_observed_consensus <= 1.0_real64), &
                                 name//"control, n_permutations=2: p_values_observed_consensus are finite in (0, 1]")
            end if
        end do
    end subroutine test_run_js_comp_test_zero_permutations_gives_nan_p_values

    ! ---------------------------------------------------------------------------------------------
    ! The plain run_js_comp_test builds `gene_means_perms` in its prologue prepare_gene_means_perms;
    ! run_js_comp_test_expert takes the caller's own.
    ! ---------------------------------------------------------------------------------------------

    !> prepare_gene_means_perms on 7 genes x 3 studies: study 1 with two tied pairs and one NaN,
    !| study 2 all tied, study 3 with two NaNs and a negative. Every column must equal what a
    !| direct `init_perm` + `sort_array_heapsort` gives on that column (the call the fixed-k
    !| parameter search makes); `handled` must come back `.false.` and `ierr` ok, both overwritten
    !| from deliberately wrong values.
    subroutine test_prepare_gene_means_perms_matches_heapsort()
        character(len=*), parameter :: name = "test_prepare_gene_means_perms_matches_heapsort: "
        integer(int32), parameter :: n_genes = 7, n_studies = 3
        real(real64) :: gene_means(n_genes, n_studies), nan_val
        integer(int32) :: perms(n_genes, n_studies), expected(n_genes), ierr, i_study
        logical :: handled
        character(len=16) :: column_text

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)
        gene_means(:, 1) = [3.0_real64, 1.0_real64, 2.0_real64, 1.0_real64, nan_val, 2.0_real64, 0.5_real64]
        gene_means(:, 2) = 2.0_real64
        gene_means(:, 3) = [nan_val, -1.5_real64, 4.0_real64, nan_val, 0.0_real64, 4.0_real64, 2.5_real64]

        handled = .true.
        ierr = ERR_INVALID_INPUT
        perms = -1_int32
        call prepare_gene_means_perms(gene_means, n_genes, n_studies, perms, handled, ierr)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_true(.not. handled, name//"handled is .false.")
        do i_study = 1, n_studies
            write (column_text, '(a,i0,a)') "study ", i_study, ": "
            call init_perm(expected)
            call sort_array_heapsort(gene_means(:, i_study), expected)
            call assert_equal_array_int(perms(:, i_study), expected, n_genes, &
                                        name//trim(column_text)//"equals init_perm + sort_array_heapsort")
        end do
        ! and the order is the documented one: NaN last, the rest ascending
        call assert_true(ieee_is_nan(gene_means(perms(n_genes, 1), 1)), name//"study 1: NaN last")
        call assert_true(all(gene_means(perms(1:n_genes - 2, 1), 1) <= gene_means(perms(2:n_genes - 1, 1), 1)), &
                         name//"study 1: non-NaN ascending")
        call assert_true(all(ieee_is_nan(gene_means(perms(n_genes - 1:n_genes, 3), 3))), name//"study 3: NaNs last")
    end subroutine test_prepare_gene_means_perms_matches_heapsort

    !> The plain run_js_comp_test (prologue-built permutations) and run_js_comp_test_expert handed
    !| `init_perm` + `sort_array_heapsort` permutations give bit-identical outputs, every one of
    !| them: the golden fixture with the golden regression's options (3 points, 4 neighbors,
    !| `m_min=2`, `m_max=12`, `min_residuals_per_bin=3`, 300 permutations, seed 7). The heapsort
    !| permutations also equal the fixture's hand-sorted ones (the fixture has no ties), so the
    !| golden regression still runs on the order it was captured with.
    subroutine test_run_js_comp_test_plain_matches_expert_bit_identical()
        character(len=*), parameter :: name = "test_run_js_comp_test_plain_matches_expert_bit_identical: "
        real(real64) :: gene_means(10, 3), residuals(4, 10, 3), x_star(3)
        integer(int32) :: hand_perms(10, 3), heapsort_perms(10, 3), ierr_plain, ierr_expert, i_study
        type(fixed_k_run_outputs) :: plain, expert

        call build_run_js_comp_test_golden_fixture(gene_means, hand_perms, residuals, x_star)
        do i_study = 1, 3
            call init_perm(heapsort_perms(:, i_study))
            call sort_array_heapsort(gene_means(:, i_study), heapsort_perms(:, i_study))
        end do
        call assert_equal_array_int(heapsort_perms, hand_perms, 30_int32, name//"heapsort == hand-sorted fixture order", &
                                    n_rows=10_int32)

        call run_fixed_k_final(gene_means, residuals, x_star, 4_int32, plain, ierr_plain, n_permutations=300_int32, &
                               random_seed=7_int32, m_min=2_int32, m_max=12_int32, min_residuals_per_bin=3_int32)
        call run_fixed_k_final(gene_means, residuals, x_star, 4_int32, expert, ierr_expert, &
                               gene_means_perms=heapsort_perms, n_permutations=300_int32, random_seed=7_int32, &
                               m_min=2_int32, m_max=12_int32, min_residuals_per_bin=3_int32)
        call assert_equal_int(get_err_code(ierr_plain), ERR_OK, name//"plain ierr")
        call assert_equal_int(get_err_code(ierr_expert), ERR_OK, name//"expert ierr")
        call assert_fixed_k_runs_bit_identical(plain, expert, name)
        ! guards against comparing two untouched sentinel fills
        call assert_equal_array_int(plain%n_bins, [6, 5, 3], 3_int32, name//"golden bin counts 6/5/3")
    end subroutine test_run_js_comp_test_plain_matches_expert_bit_identical

    !> run_js_comp_test_expert accepts a caller order that heapsort need not produce, and uses it.
    !| Study 1's genes 1 and 2 tie at mean 1.0 (gene 3 at 5.0); study 2 has distinct means 1/5/9.
    !| With one neighbor and `x_star = 0.5`, below every mean, a study's neighborhood is the first
    !| gene in its sort order, so study 1's tie order decides it: `[1, 2, 3]` must give gene 1,
    !| `[2, 1, 3]` gene 2, both with ierr ok. The two genes carry different residuals
    !| (`[-1, 1]` vs `[-3, 3]`), so the two runs' pooled upper range bounds differ too. The plain
    !| run_js_comp_test must give exactly what the expert tier gives with heapsort's own order.
    subroutine test_run_js_comp_test_expert_uses_caller_tie_order()
        character(len=*), parameter :: name = "test_run_js_comp_test_expert_uses_caller_tie_order: "
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2), x_star(1)
        integer(int32) :: order_a(3, 2), order_b(3, 2), heapsort_perms(3, 2), ierr_a, ierr_b, ierr_plain, ierr_heap
        integer(int32) :: i_study
        type(fixed_k_run_outputs) :: run_a, run_b, plain, heap

        gene_means(:, 1) = [1.0_real64, 1.0_real64, 5.0_real64]
        gene_means(:, 2) = [1.0_real64, 5.0_real64, 9.0_real64]
        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 2, 1) = [-3.0_real64, 3.0_real64]
        residuals(:, 3, 1) = [0.5_real64, -0.5_real64]
        residuals(:, 1, 2) = [-2.0_real64, 2.0_real64]
        residuals(:, 2, 2) = [0.25_real64, -0.25_real64]
        residuals(:, 3, 2) = [0.75_real64, -0.75_real64]
        x_star = [0.5_real64]
        order_a = reshape([1, 2, 3, 1, 2, 3], [3, 2])
        order_b = reshape([2, 1, 3, 1, 2, 3], [3, 2])

        call run_fixed_k_final(gene_means, residuals, x_star, 1_int32, run_a, ierr_a, gene_means_perms=order_a, &
                               n_permutations=0_int32, min_residuals_per_bin=1_int32)
        call run_fixed_k_final(gene_means, residuals, x_star, 1_int32, run_b, ierr_b, gene_means_perms=order_b, &
                               n_permutations=0_int32, min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"order [1, 2, 3]: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"order [2, 1, 3]: ierr")
        call assert_equal_int(run_a%indices(1, 1, 1), 1_int32, name//"order [1, 2, 3]: study 1 takes gene 1")
        call assert_equal_int(run_b%indices(1, 1, 1), 2_int32, name//"order [2, 1, 3]: study 1 takes gene 2")
        call assert_equal_int(run_a%indices(1, 1, 2), 1_int32, name//"order [1, 2, 3]: study 2 takes gene 1")
        call assert_equal_int(run_b%indices(1, 1, 2), 1_int32, name//"order [2, 1, 3]: study 2 takes gene 1")
        call assert_true(run_a%range_high(1) /= run_b%range_high(1), name//"the two orders give different range bounds")

        do i_study = 1, 2
            call init_perm(heapsort_perms(:, i_study))
            call sort_array_heapsort(gene_means(:, i_study), heapsort_perms(:, i_study))
        end do
        call run_fixed_k_final(gene_means, residuals, x_star, 1_int32, plain, ierr_plain, n_permutations=0_int32, &
                               min_residuals_per_bin=1_int32)
        call run_fixed_k_final(gene_means, residuals, x_star, 1_int32, heap, ierr_heap, &
                               gene_means_perms=heapsort_perms, n_permutations=0_int32, min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr_plain), ERR_OK, name//"plain: ierr")
        call assert_equal_int(get_err_code(ierr_heap), ERR_OK, name//"expert with heapsort order: ierr")
        call assert_fixed_k_runs_bit_identical(plain, heap, name//"plain vs expert with heapsort order: ")
    end subroutine test_run_js_comp_test_expert_uses_caller_tie_order

end module mod_test_run_js_comp_test

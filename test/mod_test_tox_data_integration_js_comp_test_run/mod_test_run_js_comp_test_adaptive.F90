!> The `run_js_comp_test_adaptive` cases of the `tox_data_integration_js_comp_test_run` suite.
module mod_test_run_js_comp_test_adaptive
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: run_js_comp_test
    use tox_data_integration_js_comp_test_impl, only: MODE_BIN_COUNT_OCCUPANCY, MODE_BIN_COUNT_STONE_EQUAL, &
                                                      MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, MODE_BIN_COUNT_STONE_POOLED, &
                                                      MAX_N_BINS
    use tox_data_integration_jsd_impl, only: MODE_DIVERGENCE_SYMMETRIC, MODE_DIVERGENCE_PAIRWISE_K2
    use tox_errors
    use mod_test_js_comp_test_run_fixtures, only: adaptive_run_outputs, assert_adaptive_points_match_stone, &
                                                  assert_bits_equal, assert_run_adaptive_rejects_empty_study, &
                                                  build_adaptive_final_fixture, build_adaptive_stone_fixture, &
                                                  construct_adaptive_stone_fixture, run_adaptive_construction, &
                                                  run_adaptive_final, TOL
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_run_js_comp_test_adaptive

contains

    !> Get array of all available tests.
    function get_all_tests_run_js_comp_test_adaptive() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_run_adaptive_matches_fixed_k_exactly", &
                                  test_run_adaptive_matches_fixed_k_exactly)
        all_tests(2) = test_case("test_run_adaptive_ragged_hand_traceable", test_run_adaptive_ragged_hand_traceable)
        all_tests(3) = test_case("test_run_adaptive_reversed_range_sets_ierr", &
                                  test_run_adaptive_reversed_range_sets_ierr)
        all_tests(4) = test_case("test_run_adaptive_range_beyond_valid_pool_sets_ierr", &
                                  test_run_adaptive_range_beyond_valid_pool_sets_ierr)
        all_tests(5) = test_case("test_run_adaptive_empty_study_sets_ierr", test_run_adaptive_empty_study_sets_ierr)
        all_tests(6) = test_case("test_run_adaptive_end_to_end_after_construction", &
                                  test_run_adaptive_end_to_end_after_construction)
        all_tests(7) = test_case("test_run_adaptive_wrapper_validation", test_run_adaptive_wrapper_validation)
        all_tests(8) = test_case("test_adaptive_final_bin_count_mode_default_is_stone_equal", &
                                  test_adaptive_final_bin_count_mode_default_is_stone_equal)
        all_tests(9) = test_case("test_adaptive_final_stone_matches_standalone", &
                                  test_adaptive_final_stone_matches_standalone)
        all_tests(10) = test_case("test_adaptive_final_stone_ignores_gamma", test_adaptive_final_stone_ignores_gamma)
        all_tests(11) = test_case("test_run_adaptive_nan_residuals_only_study_sets_ierr", &
                                  test_run_adaptive_nan_residuals_only_study_sets_ierr)
        all_tests(12) = test_case("test_run_adaptive_single_empty_point_sets_ierr", &
                                  test_run_adaptive_single_empty_point_sets_ierr)
        all_tests(13) = test_case("test_run_adaptive_divergence_mode_default_is_pairwise", &
                                  test_run_adaptive_divergence_mode_default_is_pairwise)
    end function get_all_tests_run_js_comp_test_adaptive

    !> Issue #217 (D2), equivalence: pooled ranges that decode to exactly the gene sets a fixed-k
    !| run picks give every shared output bit-identical to run_js_comp_test with the same seed.
    !| Two studies with IDENTICAL means 1..8 (G = 8, 4 replicates, study 2's fourth replicate and
    !| one study 1 residual NaN), so every mean appears twice in the pool and the heapsort may
    !| order each tied pair either way: positions 2g-1 and 2g always hold gene g of both studies.
    !| Fixed-k with n_neighbors = 3 at x* = [1.9, 4.2, 6.9] picks genes {1,2,3}, {3,4,5},
    !| {6,7,8} in each study (distances 0.1/0.9/1.1, 0.2/0.8/1.2, 0.1/0.9/1.1, no ties), which
    !| are the pooled ranges [1,6], [5,10], [11,16]. The genes reach the pools in a different
    !| order (nearest first against ascending mean), which cannot matter: the pool is sorted
    !| before the occupancy search, and histogram counts are order-free. The occupancy knobs make
    !| the points pick different bin counts, so the zero padding up to max_n_bins_per_point is
    !| compared too. Beyond max_n_bins_per_point, both runs must write exactly 0 into pmfs,
    !| counts, mean_pmf and mean_pmf_counts (all pre-filled with -7).
    subroutine test_run_adaptive_matches_fixed_k_exactly()
        integer(int32), parameter :: n_studies = 2, n_genes = 8, n_reps = 4, n_points = 3, n_neighbors = 3
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies), x_star(n_points)
        integer(int32) :: ranges(2, n_points)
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
        real(real64) :: global_js_divergence(n_studies)
        logical(c_bool) :: occupancy_failed(n_points)
        type(adaptive_run_outputs) :: out
        integer(int32) :: ierr, i_gene, i_study, i_rep, i_point, n_bins
        character(len=*), parameter :: name = "test_run_adaptive_matches_fixed_k_exactly: "

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                gene_means(i_gene, i_study) = real(i_gene, real64)
                do i_rep = 1, n_reps
                    residuals(i_rep, i_gene, i_study) = (1.0_real64 + 0.2_real64*real(i_gene, real64))* &
                                                        sin(1.3_real64*real(i_rep, real64) + 0.7_real64*real(i_gene, real64) + &
                                                            2.1_real64*real(i_study, real64))
                end do
            end do
        end do
        residuals(4, :, 2) = ieee_value(0.0_real64, ieee_quiet_nan)
        residuals(2, 5, 1) = ieee_value(0.0_real64, ieee_quiet_nan)
        x_star = [1.9_real64, 4.2_real64, 6.9_real64]
        ranges = reshape([1, 6, 5, 10, 11, 16], [2, n_points])
        ! non-zero sentinels, so the padding checks below prove the routine writes the zeros
        ! (run_adaptive_final pre-fills its outputs with -7 the same way)
        pmfs = -7.0_real64
        counts = -7_int32
        mean_pmf = -7.0_real64
        mean_pmf_counts = -7_int32

        call run_js_comp_test(n_studies, n_genes, n_reps, n_points, n_neighbors, gene_means, residuals, &
                              x_star, neighborhood_indices, neighborhood_range, n_bins_per_point, &
                              shared_residual_range_low, shared_residual_range_high, max_n_bins_per_point, &
                              occupancy_failed, n_pooled_residuals, min_bin_occupancy, mean_bin_occupancy, &
                              max_bin_occupancy, sturges_bins, fd_bins, pmfs, counts, included_n_reps, mean_pmf, &
                              mean_pmf_counts, mean_pmf_included_n_reps, js_divergences, weights, global_js_divergence, ierr=ierr, m_min=2_int32, &
                              m_max=12_int32, min_residuals_per_bin=2_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"fixed-k ierr")
        ! the fixed-k gene sets really are {1,2,3}, {3,4,5}, {6,7,8} in both studies
        do i_study = 1, n_studies
            do i_point = 1, n_points
                call assert_equal_int(maxval(neighborhood_indices(:, i_point, i_study)) - &
                                      minval(neighborhood_indices(:, i_point, i_study)), 2_int32, name//"fixed-k set span")
            end do
            call assert_equal_array_int(minval(neighborhood_indices(:, :, i_study), dim=1), [1, 3, 6], n_points, &
                                        name//"fixed-k set start")
        end do

        call run_adaptive_final(gene_means, residuals, ranges, out, ierr, m_min=2_int32, m_max=12_int32, min_residuals_per_bin=2_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"adaptive ierr")
        call assert_equal_array_int(out%n_per_point, [(3, i_gene=1, n_studies*n_points)], n_studies*n_points, &
                                    name//"three genes per study and point", n_rows=n_studies)
        ! the fixture does exercise the zero padding: the points do not all share one bin count
        call assert_true(minval(n_bins_per_point) < max_n_bins_per_point, name//"bin counts differ between points")

        n_bins = max_n_bins_per_point
        call assert_equal_int(out%max_n_bins, n_bins, name//"max_n_bins_per_point")
        call assert_equal_array_int(out%n_bins, n_bins_per_point, n_points, name//"n_bins_per_point")
        call assert_equal_array_int(out%n_pooled, n_pooled_residuals, n_points, name//"n_pooled_residuals")
        call assert_equal_array_int(out%min_occ, min_bin_occupancy, n_points, name//"min_bin_occupancy")
        call assert_equal_array_int(out%max_occ, max_bin_occupancy, n_points, name//"max_bin_occupancy")
        call assert_equal_array_int(out%sturges, sturges_bins, n_points, name//"sturges_bins")
        call assert_equal_array_int(out%fd, fd_bins, n_points, name//"fd_bins")
        call assert_true(all(out%occ_failed .eqv. occupancy_failed), name//"occupancy_failed")
        call assert_equal_array_real(out%range_low, shared_residual_range_low, n_points, 0.0_real64, &
                                     name//"shared_residual_range_low")
        call assert_equal_array_real(out%range_high, shared_residual_range_high, n_points, 0.0_real64, &
                                     name//"shared_residual_range_high")
        call assert_equal_array_real(out%mean_occ, mean_bin_occupancy, n_points, 0.0_real64, name//"mean_bin_occupancy")
        block
            integer(int32) :: adaptive_slab(n_points, n_bins, n_studies), fixed_k_slab(n_points, n_bins, n_studies)

            adaptive_slab = out%counts(:, 1:n_bins, :)
            fixed_k_slab = counts(:, 1:n_bins, :)
            call assert_equal_array_int(adaptive_slab, fixed_k_slab, n_bins*n_points*n_studies, &
                                        name//"counts", n_rows=n_bins)
        end block
        block
            real(real64) :: adaptive_slab(n_points, n_bins, n_studies), fixed_k_slab(n_points, n_bins, n_studies)

            adaptive_slab = out%pmfs(:, 1:n_bins, :)
            fixed_k_slab = pmfs(:, 1:n_bins, :)
            call assert_equal_array_real(adaptive_slab, fixed_k_slab, n_bins*n_points*n_studies, &
                                         0.0_real64, name//"pmfs", n_rows=n_bins)
        end block
        call assert_equal_array_int(out%included, included_n_reps, n_points*n_studies, name//"included_n_reps", &
                                    n_rows=n_points)
        call assert_equal_array_int(out%mean_pmf_counts(:, 1:n_bins), mean_pmf_counts(:, 1:n_bins), n_bins*n_points, &
                                    name//"mean_pmf_counts", n_rows=n_bins)
        call assert_equal_array_real(out%mean_pmf(:, 1:n_bins), mean_pmf(:, 1:n_bins), n_bins*n_points, 0.0_real64, &
                                     name//"mean_pmf", n_rows=n_bins)
        call assert_equal_array_int(out%mean_included, mean_pmf_included_n_reps, n_points, name//"mean_pmf_included_n_reps")
        call assert_equal_array_real(out%js, js_divergences, n_points*n_studies, 0.0_real64, name//"js_divergences", &
                                     n_rows=n_points)
        call assert_equal_array_real(out%weights, weights, n_points*n_studies, 0.0_real64, name//"weights", &
                                     n_rows=n_points)
        call assert_equal_array_real(out%global_jsd, global_js_divergence, n_studies, 0.0_real64, &
                                     name//"global_js_divergence")

        ! bins max_n_bins_per_point+1:MAX_N_BINS of both runs' bin-sized outputs are exactly zero,
        ! which finish_js_comp_test's consensus over all MAX_N_BINS bins relies on
        call assert_true(n_bins < MAX_N_BINS, name//"the fixture leaves padding bins")
        call assert_true(all(counts(:, n_bins + 1:, :) == 0_int32), name//"fixed-k counts padding is zero")
        call assert_true(all(pmfs(:, n_bins + 1:, :) == 0.0_real64), name//"fixed-k pmfs padding is zero")
        call assert_true(all(mean_pmf_counts(:, n_bins + 1:) == 0_int32), name//"fixed-k mean_pmf_counts padding is zero")
        call assert_true(all(mean_pmf(:, n_bins + 1:) == 0.0_real64), name//"fixed-k mean_pmf padding is zero")
        call assert_true(all(out%counts(:, n_bins + 1:, :) == 0_int32), name//"adaptive counts padding is zero")
        call assert_true(all(out%pmfs(:, n_bins + 1:, :) == 0.0_real64), name//"adaptive pmfs padding is zero")
        call assert_true(all(out%mean_pmf_counts(:, n_bins + 1:) == 0_int32), &
                         name//"adaptive mean_pmf_counts padding is zero")
        call assert_true(all(out%mean_pmf(:, n_bins + 1:) == 0.0_real64), name//"adaptive mean_pmf padding is zero")
    end subroutine test_run_adaptive_matches_fixed_k_exactly

    !> Issue #217 (D3), a ragged point traced by hand on build_adaptive_final_fixture: the pooled
    !| range [1,3] is flats 1, 4, 2 -> study 1 genes {1, 2} (2 genes), study 2 gene {1} (1 gene).
    !| - Pool: s1g1 [-1, 1], s1g2 [0.5, NaN], s2g1 [-2, 2] -> n_pooled_residuals = R*sum(k) -
    !|   NaNs = 2*3 - 1 = 5, sorted [-2, -1, 0.5, 1, 2].
    !| - Range: 5th percentile at rank 0.05*4+1 = 1.2 -> -2 + 0.2 = -1.8; 95th at rank 4.8 ->
    !|   1 + 0.8 = 1.8.
    !| - Occupancy (m_min 2, m_max 4, min 1 per bin, gamma 1.25 -> trials 2, 3, 4): M=2 (width
    !|   1.8) counts [2, 3]; M=3 (width 1.2) [2, 1, 2]; M=4 (width 0.9) [2, 0, 1, 2] fails.
    !|   Selected 3, min 1, max 2, mean 5/3.
    !| - Diagnostics with the rounded mean per-study count (3 + 1)/2 = 2, i.e. R*2 = 4 residuals:
    !|   Sturges 1 + nint(log2 4) = 3; FD: IQR = 1 - (-1) = 2, half width 2/4^(1/3) = 1.26,
    !|   half span 1.8 -> nint(1.43) = 1. (The plain sum 3 would give Sturges 1 + nint(log2 6) = 4.)
    !| - Study 1 residuals [-1, 1, 0.5] -> bins 1, 3, 2 -> counts [1, 1, 1], P1 = [1/3, 1/3, 1/3];
    !|   study 2 [-2, 2] clamp to the ends -> [1, 0, 1], P2 = [1/2, 0, 1/2]; consensus M =
    !|   [5/12, 1/6, 5/12], counts [2, 1, 2], 5 residuals.
    !| - JSD(P, M) = (sum_i P_i ln(P_i/m_i) + sum_i M_i ln(M_i/m_i))/(2 ln 2), m = (P + M)/2:
    !|   study 1, m = [3/8, 1/4, 3/8]: (2/3) ln(8/9) + (1/3) ln(4/3) + (5/6) ln(10/9) + (1/6) ln(2/3);
    !|   study 2, m = [11/24, 1/12, 11/24]: ln(12/11) + (5/6) ln(10/11) + (1/6) ln 2.
    !| - One point: weight 1 each, global JSD = the point's JSD.
    !| The occupancy bin-count search and the symmetric divergence (the defaults before Stone-equal and
    !| pairwise K = 2 became the defaults) are passed explicitly, because the expected values above were
    !| derived for them.
    subroutine test_run_adaptive_ragged_hand_traceable()
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2), expected_js(2)
        integer(int32) :: ierr, i_bin
        type(adaptive_run_outputs) :: out
        character(len=*), parameter :: name = "test_run_adaptive_ragged_hand_traceable: "

        call build_adaptive_final_fixture(gene_means, residuals)
        call run_adaptive_final(gene_means, residuals, reshape([1, 3], [2, 1]), out, ierr, m_min=2_int32, m_max=4_int32, &
                                min_residuals_per_bin=1_int32, bin_count_mode=MODE_BIN_COUNT_OCCUPANCY, divergence_mode=MODE_DIVERGENCE_SYMMETRIC)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")

        expected_js(1) = ((2.0_real64/3.0_real64)*log(8.0_real64/9.0_real64) + (1.0_real64/3.0_real64)*log(4.0_real64/3.0_real64) &
                          + (5.0_real64/6.0_real64)*log(10.0_real64/9.0_real64) &
                          + (1.0_real64/6.0_real64)*log(2.0_real64/3.0_real64))/(2.0_real64*log(2.0_real64))
        expected_js(2) = (log(12.0_real64/11.0_real64) + (5.0_real64/6.0_real64)*log(10.0_real64/11.0_real64) &
                          + (1.0_real64/6.0_real64)*log(2.0_real64))/(2.0_real64*log(2.0_real64))

        call assert_equal_array_int(out%n_per_point(:, 1), [2, 1], 2_int32, name//"ragged counts [2, 1]")
        call assert_equal_int(out%n_pooled(1), 5_int32, name//"n_pooled_residuals = 2*3 - 1 NaN")
        call assert_equal_real(out%range_low(1), -1.8_real64, TOL, name//"R_low")
        call assert_equal_real(out%range_high(1), 1.8_real64, TOL, name//"R_high")
        call assert_equal_int(out%n_bins(1), 3_int32, name//"n_bins")
        call assert_equal_int(out%max_n_bins, 3_int32, name//"max_n_bins_per_point")
        call assert_false(out%occ_failed(1), name//"occupancy succeeds")
        call assert_equal_int(out%min_occ(1), 1_int32, name//"min_bin_occupancy")
        call assert_equal_int(out%max_occ(1), 2_int32, name//"max_bin_occupancy")
        call assert_equal_real(out%mean_occ(1), 5.0_real64/3.0_real64, TOL, name//"mean_bin_occupancy")
        call assert_equal_int(out%sturges(1), 3_int32, name//"sturges_bins with the rounded mean count 2")
        call assert_equal_int(out%fd(1), 1_int32, name//"fd_bins")
        call assert_equal_array_int(out%counts(1, 1:3, 1), [1, 1, 1], 3_int32, name//"study 1 counts")
        call assert_equal_array_int(out%counts(1, 1:3, 2), [1, 0, 1], 3_int32, name//"study 2 counts")
        call assert_equal_array_int(out%included(1, :), [3, 2], 2_int32, name//"included_n_reps")
        call assert_equal_array_real(out%pmfs(1, 1:3, 1), [(1.0_real64/3.0_real64, i_bin=1, 3)], 3_int32, TOL, &
                                     name//"study 1 pmf")
        call assert_equal_array_real(out%pmfs(1, 1:3, 2), [0.5_real64, 0.0_real64, 0.5_real64], 3_int32, TOL, &
                                     name//"study 2 pmf")
        call assert_equal_array_real(out%mean_pmf(1, 1:3), [5.0_real64/12.0_real64, 1.0_real64/6.0_real64, &
                                     5.0_real64/12.0_real64], 3_int32, TOL, name//"consensus pmf")
        call assert_equal_array_int(out%mean_pmf_counts(1, 1:3), [2, 1, 2], 3_int32, name//"consensus counts")
        call assert_equal_int(out%mean_included(1), 5_int32, name//"consensus included_n_reps")
        call assert_equal_array_real(out%js(1, :), expected_js, 2_int32, TOL, name//"js_divergences")
        call assert_equal_array_real(out%global_jsd, expected_js, 2_int32, TOL, name//"global_js_divergence")
        call assert_equal_array_real(out%weights(1, :), [1.0_real64, 1.0_real64], 2_int32, TOL, name//"weights")
    end subroutine test_run_adaptive_ragged_hand_traceable

    !> Issue #217 (D4): a reversed range is a runtime error. build_adaptive_final_fixture with the
    !| ranges [1,3] (valid) and [3,2]: the second point stops the checks with ERR_INVALID_INPUT,
    !| naming the 7th argument, the ranges (a runtime error, not a wrapper validation), and the
    !| routine returns before Pass B: the bin counts and p-values keep their sentinels.
    subroutine test_run_adaptive_reversed_range_sets_ierr()
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2)
        integer(int32) :: ierr
        type(adaptive_run_outputs) :: out
        character(len=*), parameter :: name = "test_run_adaptive_reversed_range_sets_ierr: "

        call build_adaptive_final_fixture(gene_means, residuals)
        call run_adaptive_final(gene_means, residuals, reshape([1, 3, 3, 2], [2, 2]), out, ierr, &
                                min_residuals_per_bin=1_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"first > last", arg_pos=7_int32)
        call assert_equal_array_int(out%n_bins, [-7, -7], 2_int32, name//"Pass B never ran")
    end subroutine test_run_adaptive_reversed_range_sets_ierr

    !> Issue #217 (D4b): a range reaching past the non-NaN pooled means is a runtime error.
    !| build_adaptive_final_fixture has 5 non-NaN means of G*S = 6 entries, so [4,6] passes the
    !| wrapper's bound (6 <= G*S) but its position 6 is study 2's NaN-padded gene:
    !| ERR_INVALID_INPUT at the 7th argument (the ranges), and no Pass B.
    subroutine test_run_adaptive_range_beyond_valid_pool_sets_ierr()
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2)
        integer(int32) :: ierr
        type(adaptive_run_outputs) :: out
        character(len=*), parameter :: name = "test_run_adaptive_range_beyond_valid_pool_sets_ierr: "

        call build_adaptive_final_fixture(gene_means, residuals)
        call run_adaptive_final(gene_means, residuals, reshape([1, 3, 4, 6], [2, 2]), out, ierr, &
                                min_residuals_per_bin=1_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"last beyond the non-NaN means", arg_pos=7_int32)
        call assert_equal_array_int(out%n_bins, [-7, -7], 2_int32, name//"Pass B never ran")

        ! the same point ending at the last non-NaN position 5 is accepted
        call run_adaptive_final(gene_means, residuals, reshape([1, 3, 4, 5], [2, 2]), out, ierr, &
                                min_residuals_per_bin=1_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"[4,5] accepted")
        call assert_equal_array_int(out%n_per_point(:, 2), [1, 1], 2_int32, name//"[4,5] = s2g2, s1g3")
    end subroutine test_run_adaptive_range_beyond_valid_pool_sets_ierr

    !> Issue #217 (D5): a (point, study) pair without a gene is a runtime error, since the
    !| consensus pmf averages over every study. build_adaptive_final_fixture with [1,3] and [5,5]:
    !| position 5 is flat 3, study 1's gene 3 alone, so study 2 has none -> ERR_INVALID_INPUT
    !| at the 7th argument (the ranges), no Pass B; the checks have already decoded both points.
    subroutine test_run_adaptive_empty_study_sets_ierr()
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2)
        integer(int32) :: ierr
        type(adaptive_run_outputs) :: out
        character(len=*), parameter :: name = "test_run_adaptive_empty_study_sets_ierr: "

        call build_adaptive_final_fixture(gene_means, residuals)
        call run_adaptive_final(gene_means, residuals, reshape([1, 3, 5, 5], [2, 2]), out, ierr, &
                                min_residuals_per_bin=1_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"study 2 has no gene", arg_pos=7_int32)
        call assert_equal_array_int(out%n_per_point, [2, 1, 1, 0], 4_int32, name//"decoded counts", n_rows=2_int32)
        call assert_equal_array_int(out%n_bins, [-7, -7], 2_int32, name//"Pass B never ran")
    end subroutine test_run_adaptive_empty_study_sets_ierr

    !> Issue #217 (D6), end to end: construct_adaptive_neighborhoods, then
    !| run_js_comp_test_adaptive on its trimmed ranges. Three studies of 12 genes with 5
    !| replicates: means g + 0.3*(s - 1) + 0.05*sin(g*s), so the studies interleave in the pool;
    !| study 3's genes 11 and 12 are NaN padding, study 2 has 4 replicates, and one more residual
    !| is NaN; residuals (0.5 + 0.1*g)*sin(1.7r + 0.9g + 1.3s) grow with the mean. Growth with
    !| k_start 6, k_step 3, k_max 12. Consistency properties rather than values:
    !| - the construction status is ok and the per-study counts equal the construction's own,
    !|   each summing to the range length;
    !| - a point's pooled residual count equals its consensus count and the sum over the studies'
    !|   binned counts, and each (point, study) histogram sums to its included count;
    !| - JSDs lie in [0, 1], each study's weights sum to 1, p-values lie in (0, 1];
    !| - a second call with the same seed is bit-identical.
    subroutine test_run_adaptive_end_to_end_after_construction()
        integer(int32), parameter :: n_studies = 3, n_genes = 12, n_reps = 5, pool = n_genes*n_studies
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies)
        real(real64) :: x_star(pool), dispersion(pool), mads(pool)
        integer(int32) :: ranges(2, pool), n_per_point(n_studies, pool), stops(pool)
        integer(int32) :: n_points, max_nn, status, ierr, i_gene, i_study, i_rep, i_point, n_bins
        type(adaptive_run_outputs) :: out, again
        character(len=*), parameter :: name = "test_run_adaptive_end_to_end_after_construction: "

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                gene_means(i_gene, i_study) = real(i_gene, real64) + 0.3_real64*real(i_study - 1, real64) + &
                                              0.05_real64*sin(real(i_gene*i_study, real64))
                do i_rep = 1, n_reps
                    residuals(i_rep, i_gene, i_study) = (0.5_real64 + 0.1_real64*real(i_gene, real64))* &
                                                        sin(1.7_real64*real(i_rep, real64) + 0.9_real64*real(i_gene, real64) &
                                                            + 1.3_real64*real(i_study, real64))
                end do
            end do
        end do
        gene_means(11:12, 3) = ieee_value(0.0_real64, ieee_quiet_nan)
        residuals(:, 11:12, 3) = ieee_value(0.0_real64, ieee_quiet_nan)
        residuals(5, :, 2) = ieee_value(0.0_real64, ieee_quiet_nan)
        residuals(3, 4, 1) = ieee_value(0.0_real64, ieee_quiet_nan)

        call run_adaptive_construction(gene_means, residuals, 6_int32, 3_int32, 12_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, ERR_OK, name//"construction status")
        call assert_true(n_points >= 2_int32, name//"several reference points")

        call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_points), out, ierr, m_min=2_int32, m_max=10_int32, min_residuals_per_bin=2_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_equal_array_int(out%n_per_point, n_per_point(:, 1:n_points), n_studies*n_points, &
                                    name//"counts equal the construction's", n_rows=n_studies)
        n_bins = out%max_n_bins
        call assert_equal_int(n_bins, maxval(out%n_bins), name//"max_n_bins_per_point")
        do i_point = 1, n_points
            call assert_equal_int(sum(out%n_per_point(:, i_point)), ranges(2, i_point) - ranges(1, i_point) + 1_int32, &
                                  name//"counts partition the range")
            call assert_equal_int(out%n_pooled(i_point), out%mean_included(i_point), name//"pooled = consensus count")
            call assert_equal_int(out%n_pooled(i_point), sum(out%included(i_point, :)), name//"pooled = sum of studies")
            do i_study = 1, n_studies
                call assert_equal_int(sum(out%counts(i_point, 1:n_bins, i_study)), out%included(i_point, i_study), &
                                      name//"histogram sums to its included count")
            end do
        end do
        call assert_true(all(out%js >= 0.0_real64 .and. out%js <= 1.0_real64), name//"JSDs in [0, 1]")
        call assert_true(all(out%global_jsd >= 0.0_real64 .and. out%global_jsd <= 1.0_real64), name//"global JSD in [0, 1]")
        do i_study = 1, n_studies
            call assert_equal_real(sum(out%weights(:, i_study)), 1.0_real64, TOL, name//"weights sum to 1")
        end do

        call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_points), again, ierr, m_min=2_int32, m_max=10_int32, min_residuals_per_bin=2_int32)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"repeat ierr")
        call assert_equal_array_int(again%n_bins, out%n_bins, n_points, name//"repeat n_bins_per_point")
        block
            integer(int32) :: again_slab(n_points, n_bins, n_studies), first_slab(n_points, n_bins, n_studies)

            again_slab = again%counts(:, 1:n_bins, :)
            first_slab = out%counts(:, 1:n_bins, :)
            call assert_equal_array_int(again_slab, first_slab, n_bins*n_points*n_studies, &
                                        name//"repeat counts", n_rows=n_bins)
        end block
        call assert_equal_array_real(again%range_low, out%range_low, n_points, 0.0_real64, name//"repeat R_low")
        call assert_equal_array_real(again%range_high, out%range_high, n_points, 0.0_real64, name//"repeat R_high")
        call assert_equal_array_real(again%js, out%js, n_points*n_studies, 0.0_real64, name//"repeat js", n_rows=n_points)
        call assert_equal_array_real(again%weights, out%weights, n_points*n_studies, 0.0_real64, name//"repeat weights", &
                                     n_rows=n_points)
        call assert_equal_array_real(again%global_jsd, out%global_jsd, n_studies, 0.0_real64, name//"repeat global JSD")
    end subroutine test_run_adaptive_end_to_end_after_construction

    !> Issue #217 (D7): the generated wrapper's validation, each blamed by its position: a range
    !| entry 0 or G*S + 1 = 7 (pooled_neighborhood_range, 7), and n_points 0 (4). The upper bound
    !| G*S itself passes the wrapper (test_run_adaptive_range_beyond_valid_pool_sets_ierr).
    subroutine test_run_adaptive_wrapper_validation()
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2)
        integer(int32) :: ierr
        type(adaptive_run_outputs) :: out
        character(len=*), parameter :: name = "test_run_adaptive_wrapper_validation: "

        call build_adaptive_final_fixture(gene_means, residuals)
        call run_adaptive_final(gene_means, residuals, reshape([0, 3], [2, 1]), out, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"range entry 0", arg_pos=7_int32)
        call run_adaptive_final(gene_means, residuals, reshape([1, 7], [2, 1]), out, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"range entry G*S + 1", arg_pos=7_int32)
        call run_adaptive_final(gene_means, residuals, reshape([1, 3], [2, 1]), out, ierr, n_points=0_int32)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"n_points 0", arg_pos=4_int32)
    end subroutine test_run_adaptive_wrapper_validation

    !> run_js_comp_test_adaptive with `bin_count_mode` omitted and with MODE_BIN_COUNT_STONE_EQUAL
    !| passed explicitly gives identical outputs, exactly (adaptive Stone fixture, floor 10).
    subroutine test_adaptive_final_bin_count_mode_default_is_stone_equal()
        character(len=*), parameter :: name = "test_adaptive_final_bin_count_mode_default_is_stone_equal: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        integer(int32), allocatable :: ranges(:, :), n_per_point(:, :)
        type(adaptive_run_outputs) :: a, b
        integer(int32) :: n_points, ierr_a, ierr_b, n

        call build_adaptive_stone_fixture(gene_means, residuals)
        call construct_adaptive_stone_fixture(gene_means, residuals, ranges, n_per_point, n_points)
        call run_adaptive_final(gene_means, residuals, ranges, a, ierr_a, min_residuals_per_bin=10_int32)
        call run_adaptive_final(gene_means, residuals, ranges, b, ierr_b, min_residuals_per_bin=10_int32, bin_count_mode=MODE_BIN_COUNT_STONE_EQUAL)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"omitted: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"explicit: ierr")
        n = n_points
        call assert_equal_array_int(b%n_bins, a%n_bins, n, name//"n_bins_per_point")
        call assert_equal_array_logical(b%occ_failed, a%occ_failed, n, name//"occupancy_failed")
        call assert_equal_array_real(b%range_low, a%range_low, n, 0.0_real64, name//"R_low")
        call assert_equal_array_real(b%range_high, a%range_high, n, 0.0_real64, name//"R_high")
        call assert_equal_array_int(b%n_pooled, a%n_pooled, n, name//"n_pooled_residuals")
        call assert_equal_array_int(b%min_occ, a%min_occ, n, name//"min occupancy")
        call assert_equal_array_real(b%mean_occ, a%mean_occ, n, 0.0_real64, name//"mean occupancy")
        call assert_equal_array_int(b%max_occ, a%max_occ, n, name//"max occupancy")
        call assert_equal_array_int(b%sturges, a%sturges, n, name//"Sturges")
        call assert_equal_array_int(b%fd, a%fd, n, name//"Freedman-Diaconis")
        call assert_equal_array_int(b%counts, a%counts, size(a%counts, kind=int32), name//"counts")
        call assert_equal_array_real(b%js, a%js, size(a%js, kind=int32), 0.0_real64, name//"js_divergences")
        call assert_equal_array_real(b%global_jsd, a%global_jsd, 3_int32, 0.0_real64, name//"global_js_divergence")
    end subroutine test_adaptive_final_bin_count_mode_default_is_stone_equal

    !> run_js_comp_test_adaptive in every Stone mode, with per-study gene counts that differ
    !| between studies: every point's bin count, flag, range and diagnostics equal
    !| determine_bin_count_stone on that point's pool, labelled by the per-study blocks, for the
    !| floors 0, 20 and 40. The floor binds: 20 changes some point's pick against 0 in every mode,
    !| and 40 makes some points fail (m_min = 3), as simulated with the Python bindings.
    subroutine test_adaptive_final_stone_matches_standalone()
        character(len=*), parameter :: name = "test_adaptive_final_stone_matches_standalone: "
        integer(int32), parameter :: modes(3) = [MODE_BIN_COUNT_STONE_EQUAL, MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, &
                                                  MODE_BIN_COUNT_STONE_POOLED]
        integer(int32), parameter :: floors(3) = [0_int32, 20_int32, 40_int32]
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        integer(int32), allocatable :: ranges(:, :), n_per_point(:, :), bins_floor0(:)
        type(adaptive_run_outputs) :: run
        integer(int32) :: n_points, ierr, i_mode, i_floor
        character(len=32) :: case_text

        call build_adaptive_stone_fixture(gene_means, residuals)
        call construct_adaptive_stone_fixture(gene_means, residuals, ranges, n_per_point, n_points)
        call assert_true(logical(any(n_per_point(1, :) /= n_per_point(2, :)) .or. any(n_per_point(2, :) /= n_per_point(3, :)), &
                                 kind=c_bool), name//"the per-study gene counts differ")
        do i_mode = 1, 3
            do i_floor = 1, 3
                write (case_text, '(a,i0,a,i0,a)') "mode ", modes(i_mode), ", floor ", floors(i_floor), ": "
                call run_adaptive_final(gene_means, residuals, ranges, run, ierr, min_residuals_per_bin=floors(i_floor), bin_count_mode=modes(i_mode))
                call assert_equal_int(get_err_code(ierr), ERR_OK, name//trim(case_text)//"ierr")
                call assert_equal_array_int(run%n_per_point, n_per_point, 3_int32*n_points, &
                                            name//trim(case_text)//"decoded counts")
                call assert_adaptive_points_match_stone(name//trim(case_text), gene_means, residuals, ranges, n_points, &
                                                        modes(i_mode), floors(i_floor), run%n_bins, run%occ_failed, &
                                                        run%range_low, run%range_high, run%n_pooled, run%min_occ, &
                                                        run%mean_occ, run%max_occ, run%sturges, run%fd)
                if (floors(i_floor) == 0_int32) bins_floor0 = run%n_bins
                if (floors(i_floor) == 20_int32) call assert_true(logical(any(run%n_bins /= bins_floor0), kind=c_bool), &
                                                                  name//trim(case_text)//"the floor changed a pick")
                if (floors(i_floor) == 40_int32) call assert_true(logical(any(run%occ_failed), kind=c_bool), &
                                                                  name//trim(case_text)//"some point fails")
            end do
        end do
    end subroutine test_adaptive_final_stone_matches_standalone

    !> In a Stone mode run_js_comp_test_adaptive ignores `gamma_occupancy`: gamma 1.05 and 4.0
    !| (pooled mode, floor 20, 50 permutations) give identical outputs.
    subroutine test_adaptive_final_stone_ignores_gamma()
        character(len=*), parameter :: name = "test_adaptive_final_stone_ignores_gamma: "
        real(real64) :: gene_means(300, 3), residuals(4, 300, 3)
        integer(int32), allocatable :: ranges(:, :), n_per_point(:, :)
        type(adaptive_run_outputs) :: a, b
        integer(int32) :: n_points, ierr_a, ierr_b

        call build_adaptive_stone_fixture(gene_means, residuals)
        call construct_adaptive_stone_fixture(gene_means, residuals, ranges, n_per_point, n_points)
        call run_adaptive_final(gene_means, residuals, ranges, a, ierr_a, min_residuals_per_bin=20_int32, gamma_occupancy=1.05_real64, &
                                bin_count_mode=MODE_BIN_COUNT_STONE_POOLED)
        call run_adaptive_final(gene_means, residuals, ranges, b, ierr_b, min_residuals_per_bin=20_int32, gamma_occupancy=4.0_real64, &
                                bin_count_mode=MODE_BIN_COUNT_STONE_POOLED)
        call assert_equal_int(get_err_code(ierr_a), ERR_OK, name//"gamma 1.05: ierr")
        call assert_equal_int(get_err_code(ierr_b), ERR_OK, name//"gamma 4.0: ierr")
        call assert_equal_array_int(b%n_bins, a%n_bins, n_points, name//"n_bins_per_point")
        call assert_equal_array_logical(b%occ_failed, a%occ_failed, n_points, name//"occupancy_failed")
        call assert_equal_array_int(b%counts, a%counts, size(a%counts, kind=int32), name//"counts")
        call assert_equal_array_real(b%global_jsd, a%global_jsd, 3_int32, 0.0_real64, name//"global_js_divergence")
    end subroutine test_adaptive_final_stone_ignores_gamma

    !> run_js_comp_test_adaptive with study 2's gene means valid (so both ranges decode to at least
    !| one study 2 gene and the gene-count check passes) but every residual of study 2 NaN: study 2
    !| includes no residual at either point, so the consensus pmf is undefined and the call fails
    !| with ERR_INVALID_INPUT, argument position 0. Before the check it returned OK.
    subroutine test_run_adaptive_nan_residuals_only_study_sets_ierr()
        real(real64) :: study_2_residuals(2, 3)

        study_2_residuals = ieee_value(1.0_real64, ieee_quiet_nan)
        call assert_run_adaptive_rejects_empty_study("test_run_adaptive_nan_residuals_only_study_sets_ierr: ", &
                                                     study_2_residuals, reshape([3, 2, 0, 0], [2, 2]))
    end subroutine test_run_adaptive_nan_residuals_only_study_sets_ierr

    !> run_js_comp_test_adaptive where only one (point, study) pair is empty: study 2's gene 1 (its
    !| only gene at point 1) has NaN residuals, its gene 2 (its only gene at point 2) keeps
    !| `[-1.5, 1.5]`. So `included_n_reps` is [3, 2] for study 1 and [0, 2] for study 2, and that
    !| single empty pair is enough for ERR_INVALID_INPUT, argument position 0.
    subroutine test_run_adaptive_single_empty_point_sets_ierr()
        real(real64) :: study_2_residuals(2, 3)

        study_2_residuals = ieee_value(1.0_real64, ieee_quiet_nan)
        study_2_residuals(:, 2) = [-1.5_real64, 1.5_real64]
        call assert_run_adaptive_rejects_empty_study("test_run_adaptive_single_empty_point_sets_ierr: ", &
                                                     study_2_residuals, reshape([3, 2, 0, 2], [2, 2]))
    end subroutine test_run_adaptive_single_empty_point_sets_ierr

    !> run_js_comp_test_adaptive's `divergence_mode` defaults to the pairwise divergence: two
    !| studies (12 genes, 5 replicates, means `g + 0.3*(s - 1) + 0.05*sin(g*s)`, deterministic sine
    !| residuals), neighborhoods from construct_adaptive_neighborhoods (`k_start = 6`, `k_step = 3`,
    !| `k_max = 12`). Omitted equals `MODE_DIVERGENCE_PAIRWISE_K2` passed explicitly in every output
    !| (bit for bit), both studies share the JSD per point, the weights and the global value, and
    !| `MODE_DIVERGENCE_SYMMETRIC` gives other values (so the comparison can fail).
    subroutine test_run_adaptive_divergence_mode_default_is_pairwise()
        character(len=*), parameter :: name = "test_run_adaptive_divergence_mode_default_is_pairwise: "
        integer(int32), parameter :: n_studies = 2, n_genes = 12, n_reps = 5, pool = n_genes*n_studies
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies)
        real(real64) :: x_star(pool), dispersion(pool), mads(pool)
        integer(int32) :: ranges(2, pool), n_per_point(n_studies, pool), stops(pool)
        integer(int32) :: n_points, max_nn, status, ierr_omitted, ierr_pairwise, ierr_symmetric, i_gene, i_study, i_rep
        type(adaptive_run_outputs) :: omitted, pairwise, symmetric

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                gene_means(i_gene, i_study) = real(i_gene, real64) + 0.3_real64*real(i_study - 1, real64) + &
                                              0.05_real64*sin(real(i_gene*i_study, real64))
                do i_rep = 1, n_reps
                    residuals(i_rep, i_gene, i_study) = (0.5_real64 + 0.1_real64*real(i_gene, real64))* &
                                                        sin(1.7_real64*real(i_rep, real64) + 0.9_real64*real(i_gene, real64) &
                                                            + 1.3_real64*real(i_study, real64))
                end do
            end do
        end do
        call run_adaptive_construction(gene_means, residuals, 6_int32, 3_int32, 12_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, ERR_OK, name//"construction status")
        call assert_true(n_points >= 2_int32, name//"several reference points")

        call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_points), omitted, ierr_omitted, m_min=2_int32, &
                                m_max=10_int32, min_residuals_per_bin=2_int32)
        call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_points), pairwise, ierr_pairwise, m_min=2_int32, &
                                m_max=10_int32, min_residuals_per_bin=2_int32, divergence_mode=MODE_DIVERGENCE_PAIRWISE_K2)
        call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_points), symmetric, ierr_symmetric, m_min=2_int32, &
                                m_max=10_int32, min_residuals_per_bin=2_int32, divergence_mode=MODE_DIVERGENCE_SYMMETRIC)
        call assert_err(ierr_omitted, ERR_OK, name//"omitted: ierr")
        call assert_err(ierr_pairwise, ERR_OK, name//"pairwise: ierr")
        call assert_err(ierr_symmetric, ERR_OK, name//"symmetric: ierr")

        call assert_equal_int(omitted%max_n_bins, pairwise%max_n_bins, name//"omitted vs pairwise: max_n_bins")
        call assert_equal_array_int(omitted%n_bins, pairwise%n_bins, n_points, name//"omitted vs pairwise: n_bins")
        call assert_equal_array_int(omitted%included, pairwise%included, n_points*n_studies, &
                                    name//"omitted vs pairwise: included counts")
        call assert_equal_array_int(omitted%counts, pairwise%counts, n_points*MAX_N_BINS*n_studies, &
                                    name//"omitted vs pairwise: counts")
        call assert_bits_equal(omitted%pmfs, pairwise%pmfs, n_points*MAX_N_BINS*n_studies, name//"omitted vs pairwise: pmfs")
        call assert_bits_equal(omitted%js, pairwise%js, n_points*n_studies, name//"omitted vs pairwise: js")
        call assert_bits_equal(omitted%weights, pairwise%weights, n_points*n_studies, name//"omitted vs pairwise: weights")
        call assert_bits_equal(omitted%global_jsd, pairwise%global_jsd, n_studies, name//"omitted vs pairwise: global JSD")

        call assert_bits_equal(pairwise%js(:, 2), pairwise%js(:, 1), n_points, name//"pairwise: both studies share js")
        call assert_bits_equal(pairwise%weights(:, 2), pairwise%weights(:, 1), n_points, &
                               name//"pairwise: both studies share the weights")
        call assert_bits_equal(pairwise%global_jsd(2:2), pairwise%global_jsd(1:1), 1_int32, &
                               name//"pairwise: both studies share the global JSD")
        call assert_true(symmetric%global_jsd(1) /= symmetric%global_jsd(2), name//"symmetric: the studies differ")
        call assert_true(symmetric%global_jsd(1) /= pairwise%global_jsd(1), name//"symmetric gives another value")
    end subroutine test_run_adaptive_divergence_mode_default_is_pairwise

end module mod_test_run_js_comp_test_adaptive

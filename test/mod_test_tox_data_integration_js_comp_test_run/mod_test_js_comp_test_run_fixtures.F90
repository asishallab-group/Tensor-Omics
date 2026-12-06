!> What the children of the `tox_data_integration_js_comp_test_run` suite share: helper
!| routines, the output holders of the searches and runs, and the tolerance. Copied from the
!| former single-file suite, so a helper that two suites need is kept in both fixtures modules.
module mod_test_js_comp_test_run_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_stone, run_js_comp_test, run_js_comp_test_expert, &
                                                 run_js_comp_test_adaptive
    use tox_data_integration_preprocessing, only: construct_adaptive_neighborhoods, &
                                                  gather_pooled_neighborhood_residuals
    use tox_data_integration_js_comp_test_impl, only: MAX_N_BINS
    use tox_data_integration_preprocessing_impl, only: materialize_pooled_neighborhood
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_errors
    implicit none
    private
    public :: adaptive_run_outputs, assert_adaptive_points_match_stone, assert_bits_equal, &
        assert_equal_array_real_nan_exact, assert_fixed_k_runs_bit_identical, assert_point_matches_stone, &
        assert_run_adaptive_rejects_empty_study, assert_run_js_comp_test_rejects_empty_study, &
        build_adaptive_final_fixture, build_adaptive_stone_fixture, build_run_js_comp_test_golden_fixture, &
        construct_adaptive_stone_fixture, fixed_k_run_outputs, run_adaptive_construction, run_adaptive_final, &
        run_fixed_k_final, stone_outputs, stone_reference_point, TOL

    real(real64), parameter :: TOL = 1d-12

    !> Test helper type: every output of run_js_comp_test_adaptive, sized by run_adaptive_final.
    type :: adaptive_run_outputs
        integer(int32), allocatable :: n_per_point(:, :), n_bins(:), n_pooled(:), min_occ(:), max_occ(:)
        integer(int32), allocatable :: sturges(:), fd(:), counts(:, :, :), included(:, :), mean_pmf_counts(:, :)
        integer(int32), allocatable :: mean_included(:)
        integer(int32) :: max_n_bins
        logical(c_bool), allocatable :: occ_failed(:)
        real(real64), allocatable :: range_low(:), range_high(:), mean_occ(:), pmfs(:, :, :), mean_pmf(:, :)
        real(real64), allocatable :: js(:, :), weights(:, :), global_jsd(:), p_values(:)
        real(real64), allocatable :: p_values_observed_consensus(:)
    end type adaptive_run_outputs

    !> Test helper type: every output of determine_bin_count_stone, filled by run_stone.
    type :: stone_outputs
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        logical(c_bool) :: failed
        real(real64) :: range_low, range_high, mean_occ
    end type stone_outputs

    !> Test helper type: every output of run_js_comp_test / run_js_comp_test_expert, sized by run_fixed_k_final.
    type :: fixed_k_run_outputs
        integer(int32), allocatable :: indices(:, :, :), ranges(:, :, :), n_bins(:), n_pooled(:), min_occ(:)
        integer(int32), allocatable :: max_occ(:), sturges(:), fd(:), counts(:, :, :), included(:, :)
        integer(int32), allocatable :: mean_pmf_counts(:, :), mean_included(:)
        integer(int32) :: max_n_bins
        logical(c_bool), allocatable :: occ_failed(:)
        real(real64), allocatable :: range_low(:), range_high(:), mean_occ(:), pmfs(:, :, :), mean_pmf(:, :)
        real(real64), allocatable :: js(:, :), weights(:, :), global_jsd(:), p_values(:)
        real(real64), allocatable :: p_values_observed_consensus(:)
    end type fixed_k_run_outputs

contains

    !> Shared fixture for the run_js_comp_test golden regression (and the determine_point_bin_count
    !| uniform-layout test): 3 studies x 10 genes x 4 replicate slots with uneven real replicate
    !| counts (study 1 has 4, study 2 has 3, study 3 has 2 -- the rest NaN), one gene per study 2/3
    !| with a NaN mean and all-NaN residuals, and two scattered NaN residuals. Literal 2-decimal
    !| values (generated once, offline, from a seeded normal draw) rather than a formula, so the
    !| fixture itself cannot drift with a libm change. `gene_means_perms` is the hand-sorted
    !| ascending, NaN-last permutation of each study's means.
    subroutine build_run_js_comp_test_golden_fixture(gene_means, gene_means_perms, residuals, x_star)
        real(real64), intent(out) :: gene_means(10, 3)
        integer(int32), intent(out) :: gene_means_perms(10, 3)
        real(real64), intent(out) :: residuals(4, 10, 3)
        real(real64), intent(out) :: x_star(3)
        real(real64) :: nan_val

        nan_val = ieee_value(1.0_real64, ieee_quiet_nan)

        gene_means(:, 1) = [1.59_real64, 4.24_real64, 1.74_real64, 0.10_real64, 2.82_real64, 0.66_real64, &
                            0.56_real64, 9.52_real64, 3.49_real64, 0.50_real64]
        gene_means(:, 2) = [1.95_real64, 5.10_real64, 9.29_real64, 4.56_real64, 2.09_real64, 8.59_real64, &
                            7.01_real64, 7.75_real64, 4.70_real64, nan_val]
        gene_means(:, 3) = [4.73_real64, 3.27_real64, 4.54_real64, 2.59_real64, 1.91_real64, 6.39_real64, &
                            5.93_real64, 7.12_real64, nan_val, 7.93_real64]
        gene_means_perms(:, 1) = [4, 10, 7, 6, 1, 3, 5, 9, 2, 8]
        gene_means_perms(:, 2) = [1, 5, 4, 9, 2, 7, 8, 6, 3, 10]
        gene_means_perms(:, 3) = [5, 4, 2, 3, 1, 7, 6, 8, 10, 9]

        residuals(:, 1, 1) = [-1.06_real64, 1.33_real64, 0.60_real64, -0.13_real64]
        residuals(:, 2, 1) = [-1.02_real64, 1.59_real64, -0.01_real64, 2.05_real64]
        residuals(:, 3, 1) = [0.35_real64, 2.96_real64, 0.79_real64, -0.77_real64]
        residuals(:, 4, 1) = [0.31_real64, 0.42_real64, 0.81_real64, 0.18_real64]
        residuals(:, 5, 1) = [0.66_real64, -0.68_real64, -0.33_real64, -0.51_real64]
        residuals(:, 6, 1) = [1.46_real64, -0.92_real64, -0.88_real64, -0.34_real64]
        residuals(:, 7, 1) = [0.46_real64, nan_val, -0.38_real64, -0.55_real64]
        residuals(:, 8, 1) = [-1.07_real64, -0.15_real64, 0.32_real64, 0.28_real64]
        residuals(:, 9, 1) = [-0.01_real64, 0.73_real64, 0.62_real64, 0.03_real64]
        residuals(:, 10, 1) = [0.51_real64, 0.92_real64, 0.65_real64, -0.15_real64]

        residuals(:, 1, 2) = [0.44_real64, -0.33_real64, -2.28_real64, nan_val]
        residuals(:, 2, 2) = [nan_val, 0.24_real64, 0.33_real64, nan_val]
        residuals(:, 3, 2) = [-1.38_real64, 1.82_real64, 0.51_real64, nan_val]
        residuals(:, 4, 2) = [1.35_real64, 2.54_real64, -0.49_real64, nan_val]
        residuals(:, 5, 2) = [-2.09_real64, 0.65_real64, 2.20_real64, nan_val]
        residuals(:, 6, 2) = [0.87_real64, -0.95_real64, 1.48_real64, nan_val]
        residuals(:, 7, 2) = [3.34_real64, -0.19_real64, -0.68_real64, nan_val]
        residuals(:, 8, 2) = [-0.21_real64, -0.96_real64, 0.18_real64, nan_val]
        residuals(:, 9, 2) = [-2.46_real64, -0.68_real64, 1.84_real64, nan_val]
        residuals(:, 10, 2) = [nan_val, nan_val, nan_val, nan_val]

        residuals(:, 1, 3) = [-0.76_real64, 0.23_real64, nan_val, nan_val]
        residuals(:, 2, 3) = [-0.45_real64, -0.02_real64, nan_val, nan_val]
        residuals(:, 3, 3) = [-0.04_real64, -0.92_real64, nan_val, nan_val]
        residuals(:, 4, 3) = [-0.08_real64, -0.19_real64, nan_val, nan_val]
        residuals(:, 5, 3) = [0.15_real64, -1.06_real64, nan_val, nan_val]
        residuals(:, 6, 3) = [-0.24_real64, -0.17_real64, nan_val, nan_val]
        residuals(:, 7, 3) = [-0.29_real64, 0.77_real64, nan_val, nan_val]
        residuals(:, 8, 3) = [-0.56_real64, -0.81_real64, nan_val, nan_val]
        residuals(:, 9, 3) = [nan_val, nan_val, nan_val, nan_val]
        residuals(:, 10, 3) = [0.95_real64, 0.74_real64, nan_val, nan_val]

        x_star = [1.0_real64, 3.0_real64, 5.5_real64]
    end subroutine build_run_js_comp_test_golden_fixture

    !> Exact comparison of two real arrays that may hold NaN: the NaN positions must coincide and
    !| every other element must be exactly equal. assert_equal_array_real alone cannot check this,
    !| because `abs(NaN - x) > tol` is false for any `x`.
    subroutine assert_equal_array_real_nan_exact(a, b, n, msg)
        integer(int32), intent(in) :: n
            !! Number of elements in `a` and `b`
        real(real64), intent(in) :: a(n)
            !! Actual array, possibly containing NaN
        real(real64), intent(in) :: b(n)
            !! Expected array, possibly containing NaN
        character(*), intent(in) :: msg
            !! Assertion message prefix

        call assert_equal_array_logical(logical(ieee_is_nan(a), c_bool), logical(ieee_is_nan(b), c_bool), n, &
                                        msg//" (NaN positions)")
        call assert_true(all(ieee_is_nan(a) .or. a == b), msg//" (non-NaN values)")
    end subroutine assert_equal_array_real_nan_exact

    !> Test helper: call the generated construct_adaptive_neighborhoods wrapper, sizes taken from
    !| the arrays, and require a zero `ierr`. Absent optionals stay absent.
    subroutine run_adaptive_construction(gene_means, residuals, k_start, k_step, k_max, n_points, x_star, ranges, &
                                         n_per_point, stops, dispersion, mads, max_nn, status, tau, factor, cap, &
                                         min_study)
        real(real64), intent(in) :: gene_means(:, :)
            !! Mean expression of every gene in every study, NaN for a missing gene
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals of every replicate of every gene in every study, NaN for a missing value
        integer(int32), intent(in) :: k_start
            !! Pooled entries every neighborhood takes unconditionally
        integer(int32), intent(in) :: k_step
            !! Pooled entries staged per adaptive growth round
        integer(int32), intent(in) :: k_max
            !! Largest number of pooled entries in one neighborhood
        integer(int32), intent(out) :: n_points
            !! Number of reference points (neighborhoods) built
        integer(int32), intent(out) :: max_nn
            !! Largest number of entries one study has in one neighborhood
        integer(int32), intent(out) :: status
            !! Overall construction outcome (`STAT_ADAPTIVE_CONSTRUCTION_*` code of tox_errors, or ERR_OK)
        real(real64), intent(out) :: x_star(:)
            !! Reference point of each neighborhood: the pooled mean at its seed position
        real(real64), intent(out) :: dispersion(:)
            !! Mean absolute non-NaN residual of each final neighborhood
        real(real64), intent(out) :: mads(:)
            !! Raw median absolute deviation of each final neighborhood's pooled means
        integer(int32), intent(out) :: ranges(:, :)
            !! For each neighborhood, its first and last position in the pooled ascending order
        integer(int32), intent(out) :: n_per_point(:, :)
            !! For each neighborhood, how many of its pooled entries belong to each study
        integer(int32), intent(out) :: stops(:)
            !! Why each neighborhood stopped growing (`STAT_ADAPTIVE_STOP_*` code of tox_errors)
        real(real64), intent(in), optional :: tau
            !! Largest relative dispersion increase an adaptive round may cause and still be committed
        real(real64), intent(in), optional :: factor
            !! Multiple of a neighborhood's MAD that the next reference point's target lies beyond it
        integer(int32), intent(in), optional :: cap
            !! Cap on the non-NaN residuals adaptive rounds may grow a neighborhood's pool to
        integer(int32), intent(in), optional :: min_study
            !! Fewest entries of each study every neighborhood must have for the status to stay ok
        integer(int32) :: ierr

        call construct_adaptive_neighborhoods(size(gene_means, 2, kind=int32), size(gene_means, 1, kind=int32), &
                                              size(residuals, 1, kind=int32), gene_means, residuals, k_start, k_step, &
                                              k_max, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                              max_nn, status, tau=tau, mad_distance_factor=factor, &
                                              max_pooled_residuals=cap, min_study_neighbors=min_study, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "run_adaptive_construction: ierr should be OK")
    end subroutine run_adaptive_construction

    !> Test helper: call the generated run_js_comp_test_adaptive wrapper, sizes taken from the
    !| arrays. Every output is pre-filled with the sentinel -7 first, so a test can see which
    !| outputs an early error return left untouched.
    subroutine run_adaptive_final(gene_means, residuals, ranges, out, ierr, n_permutations, random_seed, m_min, &
                                  m_max, min_residuals_per_bin, n_points, gamma_occupancy, &
                                  lower_residual_range_quantile, upper_residual_range_quantile, bin_count_mode)
        real(real64), intent(in) :: gene_means(:, :)
            !! Mean expression of every gene in every study, NaN for a missing gene
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals of every replicate of every gene in every study, NaN for a missing value
        integer(int32), intent(in) :: ranges(:, :)
            !! Per-neighborhood pooled-position ranges, as returned by construct_adaptive_neighborhoods
        type(adaptive_run_outputs), intent(out) :: out
            !! Every output of run_js_comp_test_adaptive, pre-filled with the sentinel -7
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure
        integer(int32), intent(in), optional :: n_permutations
            !! Number of permutations, forwarded to run_js_comp_test_adaptive
        integer(int32), intent(in), optional :: random_seed
            !! Seed for the GSL random number generator
        integer(int32), intent(in), optional :: m_min
            !! Smallest candidate bin count the occupancy search tests
        integer(int32), intent(in), optional :: m_max
            !! Largest candidate bin count the occupancy search tests
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Minimum number of pooled residuals every bin must reach for a candidate bin count to
            !! be admissible in the occupancy search
        integer(int32), intent(in), optional :: n_points
            !! Overrides the reference-point count passed on, for the wrapper validation test
        real(real64), intent(in), optional :: gamma_occupancy
            !! Geometric growth factor of the occupancy search, forwarded to run_js_comp_test_adaptive
        real(real64), intent(in), optional :: lower_residual_range_quantile
            !! Quantile of each point's lower residual-range bound, forwarded to run_js_comp_test_adaptive
        real(real64), intent(in), optional :: upper_residual_range_quantile
            !! Quantile of each point's upper residual-range bound, forwarded to run_js_comp_test_adaptive
        integer(int32), intent(in), optional :: bin_count_mode
            !! Bin-count search, forwarded to run_js_comp_test_adaptive
        integer(int32) :: n_studies, n_genes, n_reps, n_pts, n_passed

        n_genes = size(gene_means, 1, kind=int32)
        n_studies = size(gene_means, 2, kind=int32)
        n_reps = size(residuals, 1, kind=int32)
        n_pts = size(ranges, 2, kind=int32)
        n_passed = n_pts
        if (present(n_points)) n_passed = n_points

        allocate (out%n_per_point(n_studies, n_pts), out%n_bins(n_pts), out%n_pooled(n_pts), out%min_occ(n_pts), &
                  out%max_occ(n_pts), out%sturges(n_pts), out%fd(n_pts), out%counts(n_pts, MAX_N_BINS, n_studies), &
                  out%included(n_pts, n_studies), out%mean_pmf_counts(n_pts, MAX_N_BINS), out%mean_included(n_pts), &
                  out%occ_failed(n_pts), out%range_low(n_pts), out%range_high(n_pts), out%mean_occ(n_pts), &
                  out%pmfs(n_pts, MAX_N_BINS, n_studies), out%mean_pmf(n_pts, MAX_N_BINS), out%js(n_pts, n_studies), &
                  out%weights(n_pts, n_studies), out%global_jsd(n_studies), out%p_values(n_studies), &
                  out%p_values_observed_consensus(n_studies))
        out%n_per_point = -7_int32
        out%n_bins = -7_int32
        out%n_pooled = -7_int32
        out%min_occ = -7_int32
        out%max_occ = -7_int32
        out%sturges = -7_int32
        out%fd = -7_int32
        out%counts = -7_int32
        out%included = -7_int32
        out%mean_pmf_counts = -7_int32
        out%mean_included = -7_int32
        out%max_n_bins = -7_int32
        out%occ_failed = .false._c_bool
        out%range_low = -7.0_real64
        out%range_high = -7.0_real64
        out%mean_occ = -7.0_real64
        out%pmfs = -7.0_real64
        out%mean_pmf = -7.0_real64
        out%js = -7.0_real64
        out%weights = -7.0_real64
        out%global_jsd = -7.0_real64
        out%p_values = -7.0_real64
        out%p_values_observed_consensus = -7.0_real64

        call run_js_comp_test_adaptive(n_studies, n_genes, n_reps, n_passed, gene_means, residuals, ranges, &
                                       out%n_per_point, out%n_bins, out%range_low, out%range_high, out%max_n_bins, &
                                       out%occ_failed, out%n_pooled, out%min_occ, out%mean_occ, out%max_occ, &
                                       out%sturges, out%fd, out%pmfs, out%counts, out%included, out%mean_pmf, &
                                       out%mean_pmf_counts, out%mean_included, out%js, out%weights, out%global_jsd, &
                                       out%p_values, out%p_values_observed_consensus, &
                                       n_permutations=n_permutations, random_seed=random_seed, &
                                       min_residuals_per_bin=min_residuals_per_bin, m_min=m_min, m_max=m_max, &
                                       gamma_occupancy=gamma_occupancy, &
                                       lower_residual_range_quantile=lower_residual_range_quantile, &
                                       upper_residual_range_quantile=upper_residual_range_quantile, &
                                       bin_count_mode=bin_count_mode, ierr=ierr)
    end subroutine run_adaptive_final

    !> Test helper: the fixture shared by the error tests. G = 3, two studies, 2 replicates: study
    !| 1 means [0, 2, 4], study 2 means [1, 3, NaN] (its third gene is padding). Flat entries
    !| s1g1..s1g3 = 1..3, s2g1..s2g3 = 4..6, so the sorted pool is 0 (flat 1), 1 (4), 2 (2),
    !| 3 (5), 4 (3), then the NaN entry 6: five non-NaN positions. Residuals: s1g1 [-1, 1],
    !| s1g2 [0.5, NaN], s1g3 [-0.5, 0.5], s2g1 [-2, 2], s2g2 [-1.5, 1.5], s2g3 NaN.
    subroutine build_adaptive_final_fixture(gene_means, residuals)
        real(real64), intent(out) :: gene_means(3, 2)
            !! Fixture mean expression: 3 genes, 2 studies (see doc block above)
        real(real64), intent(out) :: residuals(2, 3, 2)
            !! Fixture residuals: 2 replicates, 3 genes, 2 studies (see doc block above)
        real(real64) :: nan_val

        nan_val = ieee_value(0.0_real64, ieee_quiet_nan)
        gene_means(:, 1) = [0.0_real64, 2.0_real64, 4.0_real64]
        gene_means(:, 2) = [1.0_real64, 3.0_real64, nan_val]
        residuals(:, 1, 1) = [-1.0_real64, 1.0_real64]
        residuals(:, 2, 1) = [0.5_real64, nan_val]
        residuals(:, 3, 1) = [-0.5_real64, 0.5_real64]
        residuals(:, 1, 2) = [-2.0_real64, 2.0_real64]
        residuals(:, 2, 2) = [-1.5_real64, 1.5_real64]
        residuals(:, 3, 2) = nan_val
    end subroutine build_adaptive_final_fixture

    !> Test helper: the reference result of one reference point in a Stone mode. Pools the point's
    !| residuals study after study with gather_pooled_neighborhood_residuals (`n_per_study(s)`
    !| genes of study `s`, from column `s` of `point_indices`), labels each residual with the study
    !| whose block it lies in, and runs the plain determine_bin_count_stone wrapper with the
    !| rounded mean per-study neighbor count, as the pipeline does.
    subroutine stone_reference_point(residuals, point_indices, n_per_study, mode, out, m_min, m_max, &
                                     min_residuals_per_bin)
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals of every replicate of every gene in every study
        integer(int32), intent(in) :: point_indices(:, :)
            !! The point's gene indices per study, `(max_k, n_studies)`
        integer(int32), intent(in) :: n_per_study(:)
            !! The point's gene count per study
        integer(int32), intent(in) :: mode
            !! A Stone value of `bin_count_mode`
        type(stone_outputs), intent(out) :: out
            !! Every output of determine_bin_count_stone
        integer(int32), intent(in), optional :: m_min
            !! Forwarded to determine_bin_count_stone
        integer(int32), intent(in), optional :: m_max
            !! Forwarded to determine_bin_count_stone
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Forwarded to determine_bin_count_stone
        real(real64), allocatable :: pool(:)
        integer(int32), allocatable :: labels(:)
        integer(int32) :: n_reps, n_genes, n_studies, n_pool, offset, i_study, block_len, gather_ierr, diag_k

        n_reps = size(residuals, 1, kind=int32)
        n_genes = size(residuals, 2, kind=int32)
        n_studies = size(residuals, 3, kind=int32)
        n_pool = n_reps*sum(n_per_study)
        allocate (pool(n_pool), labels(n_pool))
        offset = 0_int32
        do i_study = 1, n_studies
            block_len = n_reps*n_per_study(i_study)
            block
                integer(int32) :: study_indices(n_per_study(i_study), 1)

                study_indices(:, 1) = point_indices(1:n_per_study(i_study), i_study)
                call gather_pooled_neighborhood_residuals(residuals(:, :, i_study:i_study), n_reps, n_genes, &
                                                           n_per_study(i_study), 1_int32, study_indices, &
                                                           pool(offset + 1:offset + block_len), gather_ierr)
            end block
            call assert_equal_int(get_err_code(gather_ierr), ERR_OK, "stone_reference_point: gather ierr")
            labels(offset + 1:offset + block_len) = i_study
            offset = offset + block_len
        end do
        diag_k = (sum(n_per_study) + n_studies/2_int32)/n_studies
        call determine_bin_count_stone(pool, n_pool, labels, n_studies, n_reps, diag_k, out%n_bins, out%failed, &
                                       out%range_low, out%range_high, out%n_pooled, out%min_occ, out%mean_occ, &
                                       out%max_occ, out%sturges, out%fd, bin_count_mode=mode, m_min=m_min, m_max=m_max, &
                                       min_residuals_per_bin=min_residuals_per_bin, ierr=out%ierr)
        call assert_equal_int(get_err_code(out%ierr), ERR_OK, "stone_reference_point: determine_bin_count_stone ierr")
    end subroutine stone_reference_point

    !> Test helper: one point's pipeline outputs must equal the reference exactly (tolerance 0).
    subroutine assert_point_matches_stone(name, ref, n_bins, failed, range_low, range_high, n_pooled, min_occ, &
                                          mean_occ, max_occ, sturges, fd)
        character(len=*), intent(in) :: name
            !! Message prefix
        type(stone_outputs), intent(in) :: ref
            !! determine_bin_count_stone's result on the point's pool
        integer(int32), intent(in) :: n_bins
            !! The pipeline's bin count
        logical(c_bool), intent(in) :: failed
            !! The pipeline's occupancy_failed flag
        real(real64), intent(in) :: range_low
            !! The pipeline's R_low
        real(real64), intent(in) :: range_high
            !! The pipeline's R_high
        integer(int32), intent(in) :: n_pooled
            !! The pipeline's pooled residual count
        integer(int32), intent(in) :: min_occ
            !! The pipeline's minimum occupancy
        real(real64), intent(in) :: mean_occ
            !! The pipeline's mean occupancy
        integer(int32), intent(in) :: max_occ
            !! The pipeline's maximum occupancy
        integer(int32), intent(in) :: sturges
            !! The pipeline's Sturges diagnostic
        integer(int32), intent(in) :: fd
            !! The pipeline's Freedman-Diaconis diagnostic

        call assert_equal_int(n_bins, ref%n_bins, name//"n_bins")
        call assert_true(logical(failed .eqv. ref%failed, kind=c_bool), name//"occupancy_failed")
        call assert_equal_real(range_low, ref%range_low, 0.0_real64, name//"R_low")
        call assert_equal_real(range_high, ref%range_high, 0.0_real64, name//"R_high")
        call assert_equal_int(n_pooled, ref%n_pooled, name//"n_pooled_residuals")
        call assert_equal_int(min_occ, ref%min_occ, name//"min occupancy")
        call assert_equal_real(mean_occ, ref%mean_occ, 0.0_real64, name//"mean occupancy")
        call assert_equal_int(max_occ, ref%max_occ, name//"max occupancy")
        call assert_equal_int(sturges, ref%sturges, name//"Sturges")
        call assert_equal_int(fd, ref%fd, name//"Freedman-Diaconis")
    end subroutine assert_point_matches_stone

    !> Test helper: the adaptive Stone fixture. Means as fixture B of the adaptive search tests
    !| (gene `g` of study `s` at `g + (s-1)/n_studies`, all distinct), residuals heavy-tailed: the
    !| same linear congruential value `v` turned into `u = (v + 0.5)/(2^31 + 1)` and then
    !| `log(u/(1-u))`, so Stone's rule has a shape to resolve (with uniform residuals it always
    !| picks m_min). With 300 genes, 3 studies and 4 replicates, the knobs (10, 3, 40) give 31
    !| points whose per-study gene counts differ (e.g. 14/13/13).
    subroutine build_adaptive_stone_fixture(gene_means, residuals)
        real(real64), intent(out) :: gene_means(300, 3)
            !! Fixture mean expression
        real(real64), intent(out) :: residuals(4, 300, 3)
            !! Fixture residuals
        integer(int32) :: i_gene, i_study, i_rep, k
        real(real64) :: u

        do i_study = 1, 3
            do i_gene = 1, 300
                gene_means(i_gene, i_study) = real(i_gene, real64) + real(i_study - 1, real64)/3.0_real64
                do i_rep = 1, 4
                    k = i_rep + 4*(i_gene - 1) + (i_study - 1)*4*300
                    u = (mod(1103515245.0_real64*real(k, real64) + 12345.0_real64, 2147483648.0_real64) + 0.5_real64) &
                        /2147483649.0_real64
                    residuals(i_rep, i_gene, i_study) = log(u/(1.0_real64 - u))
                end do
            end do
        end do
    end subroutine build_adaptive_stone_fixture

    !> Test helper: every point of an adaptive result against the Stone reference. `ranges` are the
    !| points' pooled ranges; each is decoded to per-study gene lists with the pooled sort of
    !| `gene_means` (distinct means, so any sort gives the construction's order).
    subroutine assert_adaptive_points_match_stone(name, gene_means, residuals, ranges, n_points, mode, floor, n_bins, &
                                                  failed, range_low, range_high, n_pooled, min_occ, mean_occ, max_occ, &
                                                  sturges, fd, m_min, m_max)
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64), intent(in) :: gene_means(:, :)
            !! Mean expression of every gene in every study
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals
        integer(int32), intent(in) :: ranges(:, :)
            !! Pooled ranges of the points
        integer(int32), intent(in) :: n_points
            !! Number of points to check
        integer(int32), intent(in) :: mode
            !! The Stone mode the pipeline ran with
        integer(int32), intent(in) :: floor
            !! The min_residuals_per_bin the pipeline ran with
        integer(int32), intent(in) :: n_bins(:)
            !! Per-point bin counts
        logical(c_bool), intent(in) :: failed(:)
            !! Per-point occupancy_failed flags
        real(real64), intent(in) :: range_low(:)
            !! Per-point R_low
        real(real64), intent(in) :: range_high(:)
            !! Per-point R_high
        integer(int32), intent(in) :: n_pooled(:)
            !! Per-point pooled counts
        integer(int32), intent(in) :: min_occ(:)
            !! Per-point minimum occupancy
        real(real64), intent(in) :: mean_occ(:)
            !! Per-point mean occupancy
        integer(int32), intent(in) :: max_occ(:)
            !! Per-point maximum occupancy
        integer(int32), intent(in) :: sturges(:)
            !! Per-point Sturges diagnostic
        integer(int32), intent(in) :: fd(:)
            !! Per-point Freedman-Diaconis diagnostic
        integer(int32), intent(in), optional :: m_min
            !! The m_min the pipeline ran with
        integer(int32), intent(in), optional :: m_max
            !! The m_max the pipeline ran with
        integer(int32), allocatable :: perm_all(:), indices(:, :), n_per_study(:)
        real(real64), allocatable :: flat_means(:)
        integer(int32) :: n_genes, n_studies, i_point
        type(stone_outputs) :: ref
        character(len=16) :: point_text

        n_genes = size(gene_means, 1, kind=int32)
        n_studies = size(gene_means, 2, kind=int32)
        allocate (perm_all(n_genes*n_studies), indices(n_genes, n_studies), n_per_study(n_studies))
        flat_means = reshape(gene_means, [n_genes*n_studies])
        call init_perm(perm_all)
        call sort_array_heapsort(flat_means, perm_all)
        do i_point = 1, n_points
            write (point_text, '(a,i0,a)') "point ", i_point, ": "
            call materialize_pooled_neighborhood(perm_all, n_genes, n_studies, ranges(1, i_point), ranges(2, i_point), &
                                                 n_genes, indices, n_per_study)
            call stone_reference_point(residuals, indices, n_per_study, mode, ref, m_min=m_min, m_max=m_max, &
                                       min_residuals_per_bin=floor)
            call assert_point_matches_stone(name//trim(point_text), ref, n_bins(i_point), failed(i_point), &
                                            range_low(i_point), range_high(i_point), n_pooled(i_point), min_occ(i_point), &
                                            mean_occ(i_point), max_occ(i_point), sturges(i_point), fd(i_point))
        end do
    end subroutine assert_adaptive_points_match_stone

    !> Test helper: the adaptive Stone fixture's construction with knobs (10, 3, 40), trimmed ranges.
    subroutine construct_adaptive_stone_fixture(gene_means, residuals, ranges, n_per_point, n_points)
        real(real64), intent(in) :: gene_means(300, 3)
            !! Fixture mean expression
        real(real64), intent(in) :: residuals(4, 300, 3)
            !! Fixture residuals
        integer(int32), allocatable, intent(out) :: ranges(:, :)
            !! Pooled ranges of the points
        integer(int32), allocatable, intent(out) :: n_per_point(:, :)
            !! Per-study gene counts of the points
        integer(int32), intent(out) :: n_points
            !! Number of points
        real(real64) :: x_star(900), dispersion(900), mads(900)
        integer(int32) :: all_ranges(2, 900), all_n_per_point(3, 900), stops(900), max_nn, status, ierr

        call construct_adaptive_neighborhoods(3_int32, 300_int32, 4_int32, gene_means, residuals, 10_int32, 3_int32, &
                                              40_int32, n_points, x_star, all_ranges, all_n_per_point, stops, dispersion, &
                                              mads, max_nn, status, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, "construct_adaptive_stone_fixture: ierr")
        call assert_equal_int(status, ERR_OK, "construct_adaptive_stone_fixture: status")
        ranges = all_ranges(:, 1:n_points)
        n_per_point = all_n_per_point(:, 1:n_points)
    end subroutine construct_adaptive_stone_fixture

    !> Test helper: run_js_comp_test on 4 genes, 2 replicates, 2 studies, 2 reference points
    !| (`x_star = [1.5, 3.5]`), 2 neighbors, `min_residuals_per_bin = 1`, 10 permutations. Study 1
    !| has means 1..4 and residuals `[-1, 1]`, `[-2, 2]`, `[-1, 1]`, `[-2, 2]`; study 2 is the
    !| caller's. Asserts ERR_INVALID_INPUT without an argument position, that Pass C ran
    !| (`included_n_reps` equals the caller's expectation), and that every output written after
    !| Pass C, pre-filled with the sentinel -7, is untouched.
    subroutine assert_run_js_comp_test_rejects_empty_study(name, study_2_means, study_2_residuals, &
                                                           expected_included_n_reps)
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64), intent(in) :: study_2_means(4)
            !! Gene means of study 2
        real(real64), intent(in) :: study_2_residuals(2, 4)
            !! Residuals of study 2
        integer(int32), intent(in) :: expected_included_n_reps(2, 2)
            !! Expected `included_n_reps` (point, study) after Pass C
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
        gene_means(:, 2) = study_2_means
        residuals(:, :, 1) = reshape([-1.0_real64, 1.0_real64, -2.0_real64, 2.0_real64, &
                                      -1.0_real64, 1.0_real64, -2.0_real64, 2.0_real64], [2, 4])
        residuals(:, :, 2) = study_2_residuals
        x_star = [1.5_real64, 3.5_real64]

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
                              p_values_observed_consensus, ierr=ierr, n_permutations=10_int32, &
                              min_residuals_per_bin=1_int32)

        call assert_err(ierr, ERR_INVALID_INPUT, name//"a study without an included residual is rejected", &
                        arg_pos=0_int32)
        call assert_equal_array_int(included_n_reps, expected_included_n_reps, 4_int32, n_rows=2_int32, msg=&
                                    name//"Pass C ran: included_n_reps per (point, study)")
        call assert_true(all(mean_pmf == -7.0_real64), name//"mean_pmf untouched")
        call assert_true(all(mean_pmf_counts == -7_int32), name//"mean_pmf_counts untouched")
        call assert_true(all(mean_pmf_included_n_reps == -7_int32), name//"mean_pmf_included_n_reps untouched")
        call assert_true(all(js_divergences == -7.0_real64), name//"js_divergences untouched")
        call assert_true(all(weights == -7.0_real64), name//"weights untouched")
        call assert_true(all(global_js_divergence == -7.0_real64), name//"global_js_divergence untouched")
        call assert_true(all(p_values == -7.0_real64), name//"p_values untouched")
        call assert_true(all(p_values_observed_consensus == -7.0_real64), name//"p_values_observed_consensus untouched")
    end subroutine assert_run_js_comp_test_rejects_empty_study

    !> Test helper: run_js_comp_test_adaptive on build_adaptive_final_fixture with study 2's
    !| residuals replaced by the caller's, ranges [1,3] (study 1 genes {1, 2}, study 2 gene {1})
    !| and [4,5] (study 2 gene 2, study 1 gene 3), `min_residuals_per_bin = 1`. Asserts
    !| ERR_INVALID_INPUT without an argument position, that Pass B and Pass C ran (the decoded
    !| counts are [2, 1] and [1, 1], the bin counts are set, `included_n_reps` equals the caller's
    !| expectation), and that every output written after Pass C, pre-filled with the sentinel -7,
    !| is untouched.
    subroutine assert_run_adaptive_rejects_empty_study(name, study_2_residuals, expected_included_n_reps)
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64), intent(in) :: study_2_residuals(2, 3)
            !! Residuals of study 2
        integer(int32), intent(in) :: expected_included_n_reps(2, 2)
            !! Expected `included_n_reps` (point, study) after Pass C
        real(real64) :: gene_means(3, 2), residuals(2, 3, 2)
        integer(int32) :: ierr
        type(adaptive_run_outputs) :: out

        call build_adaptive_final_fixture(gene_means, residuals)
        residuals(:, :, 2) = study_2_residuals
        call run_adaptive_final(gene_means, residuals, reshape([1, 3, 4, 5], [2, 2]), out, ierr, &
                                n_permutations=10_int32, min_residuals_per_bin=1_int32)

        call assert_err(ierr, ERR_INVALID_INPUT, name//"a study without an included residual is rejected", &
                        arg_pos=0_int32)
        call assert_equal_array_int(out%n_per_point, [2, 1, 1, 1], 4_int32, name//"decoded counts, every study has a gene", &
                                    n_rows=2_int32)
        call assert_true(all(out%n_bins /= -7_int32), name//"Pass B ran")
        call assert_equal_array_int(out%included, expected_included_n_reps, 4_int32, n_rows=2_int32, msg=&
                                    name//"Pass C ran: included_n_reps per (point, study)")
        call assert_true(all(out%mean_pmf == -7.0_real64), name//"mean_pmf untouched")
        call assert_true(all(out%mean_pmf_counts == -7_int32), name//"mean_pmf_counts untouched")
        call assert_true(all(out%mean_included == -7_int32), name//"mean_pmf_included_n_reps untouched")
        call assert_true(all(out%js == -7.0_real64), name//"js_divergences untouched")
        call assert_true(all(out%weights == -7.0_real64), name//"weights untouched")
        call assert_true(all(out%global_jsd == -7.0_real64), name//"global_js_divergence untouched")
        call assert_true(all(out%p_values == -7.0_real64), name//"p_values untouched")
        call assert_true(all(out%p_values_observed_consensus == -7.0_real64), name//"p_values_observed_consensus untouched")
    end subroutine assert_run_adaptive_rejects_empty_study

    !> Test helper: run the fixed-k final run, sizes taken from the arrays. Without
    !| `gene_means_perms` it calls the plain run_js_comp_test, which sorts each study's gene means
    !| itself; with it, run_js_comp_test_expert on that order, with locally allocated work arrays.
    !| Every output is pre-filled with the sentinel -7 first.
    subroutine run_fixed_k_final(gene_means, residuals, x_star, n_neighbors, out, ierr, gene_means_perms, &
                                 n_permutations, random_seed, m_min, m_max, min_residuals_per_bin)
        real(real64), intent(in) :: gene_means(:, :)
            !! Mean expression of every gene in every study, NaN for a missing gene
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals of every replicate of every gene in every study
        real(real64), intent(in) :: x_star(:)
            !! Mean-expression reference points
        integer(int32), intent(in) :: n_neighbors
            !! Number of neighbors per neighborhood
        type(fixed_k_run_outputs), intent(out) :: out
            !! Every output of the run, pre-filled with the sentinel -7
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure
        integer(int32), intent(in), optional :: gene_means_perms(:, :)
            !! Per-study sort order for run_js_comp_test_expert; absent: the plain run_js_comp_test
        integer(int32), intent(in), optional :: n_permutations
            !! Number of permutations, forwarded
        integer(int32), intent(in), optional :: random_seed
            !! Seed for the GSL random number generator, forwarded
        integer(int32), intent(in), optional :: m_min
            !! Smallest candidate bin count, forwarded
        integer(int32), intent(in), optional :: m_max
            !! Largest candidate bin count, forwarded
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Occupancy floor per bin, forwarded
        integer(int32) :: n_studies, n_genes, n_reps, n_pts, n_pool
        real(real64), allocatable :: tmp_gathered(:, :, :), tmp_perm_mean_pmf(:, :), tmp_pooled(:), tmp_perm_pmfs(:, :, :)
        real(real64), allocatable :: tmp_perm_js(:, :), tmp_perm_weights(:, :), tmp_perm_global(:)
        integer(int32), allocatable :: tmp_point_pool(:), tmp_point_draw(:), tmp_pooled_perm(:), tmp_bin_counts(:)
        integer(int32), allocatable :: tmp_to_study_perm(:), tmp_block_ends(:), tmp_block_sizes(:), tmp_point_n(:)
        integer(int32), allocatable :: tmp_perm_mean_pmf_counts(:, :), tmp_perm_counts(:, :)

        n_genes = size(gene_means, 1, kind=int32)
        n_studies = size(gene_means, 2, kind=int32)
        n_reps = size(residuals, 1, kind=int32)
        n_pts = size(x_star, kind=int32)

        allocate (out%indices(n_neighbors, n_pts, n_studies), out%ranges(2, n_pts, n_studies), out%n_bins(n_pts), &
                  out%n_pooled(n_pts), out%min_occ(n_pts), out%max_occ(n_pts), out%sturges(n_pts), out%fd(n_pts), &
                  out%counts(n_pts, MAX_N_BINS, n_studies), out%included(n_pts, n_studies), &
                  out%mean_pmf_counts(n_pts, MAX_N_BINS), out%mean_included(n_pts), out%occ_failed(n_pts), &
                  out%range_low(n_pts), out%range_high(n_pts), out%mean_occ(n_pts), &
                  out%pmfs(n_pts, MAX_N_BINS, n_studies), out%mean_pmf(n_pts, MAX_N_BINS), out%js(n_pts, n_studies), &
                  out%weights(n_pts, n_studies), out%global_jsd(n_studies), out%p_values(n_studies), &
                  out%p_values_observed_consensus(n_studies))
        out%indices = -7_int32
        out%ranges = -7_int32
        out%n_bins = -7_int32
        out%n_pooled = -7_int32
        out%min_occ = -7_int32
        out%max_occ = -7_int32
        out%sturges = -7_int32
        out%fd = -7_int32
        out%counts = -7_int32
        out%included = -7_int32
        out%mean_pmf_counts = -7_int32
        out%mean_included = -7_int32
        out%max_n_bins = -7_int32
        out%occ_failed = .false._c_bool
        out%range_low = -7.0_real64
        out%range_high = -7.0_real64
        out%mean_occ = -7.0_real64
        out%pmfs = -7.0_real64
        out%mean_pmf = -7.0_real64
        out%js = -7.0_real64
        out%weights = -7.0_real64
        out%global_jsd = -7.0_real64
        out%p_values = -7.0_real64
        out%p_values_observed_consensus = -7.0_real64

        if (.not. present(gene_means_perms)) then
            call run_js_comp_test(n_studies, n_genes, n_reps, n_pts, n_neighbors, gene_means, residuals, x_star, &
                                  out%indices, out%ranges, out%n_bins, out%range_low, out%range_high, out%max_n_bins, &
                                  out%occ_failed, out%n_pooled, out%min_occ, out%mean_occ, out%max_occ, out%sturges, &
                                  out%fd, out%pmfs, out%counts, out%included, out%mean_pmf, out%mean_pmf_counts, &
                                  out%mean_included, out%js, out%weights, out%global_jsd, out%p_values, &
                                  out%p_values_observed_consensus, n_permutations=n_permutations, &
                                  random_seed=random_seed, min_residuals_per_bin=min_residuals_per_bin, m_min=m_min, &
                                  m_max=m_max, ierr=ierr)
            return
        end if

        n_pool = n_reps*n_neighbors*n_studies
        allocate (tmp_gathered(n_reps, n_neighbors, n_pts), tmp_perm_mean_pmf(n_pts, MAX_N_BINS), &
                  tmp_point_pool(MAX_N_BINS), tmp_point_draw(MAX_N_BINS), tmp_pooled(n_pool), tmp_pooled_perm(n_pool), &
                  tmp_bin_counts(MAX_N_BINS), tmp_to_study_perm(n_pool), tmp_block_ends(n_studies), &
                  tmp_block_sizes(n_studies), tmp_point_n(n_studies), tmp_perm_mean_pmf_counts(n_pts, MAX_N_BINS), &
                  tmp_perm_counts(n_pts, MAX_N_BINS), tmp_perm_pmfs(n_pts, MAX_N_BINS, n_studies), &
                  tmp_perm_js(n_pts, n_studies), tmp_perm_weights(n_pts, n_studies), tmp_perm_global(n_studies))
        call run_js_comp_test_expert(n_studies, n_genes, n_reps, n_pts, n_neighbors, gene_means, gene_means_perms, &
                                     residuals, x_star, out%indices, out%ranges, out%n_bins, out%range_low, &
                                     out%range_high, out%max_n_bins, out%occ_failed, out%n_pooled, out%min_occ, &
                                     out%mean_occ, out%max_occ, out%sturges, out%fd, out%pmfs, out%counts, out%included, &
                                     out%mean_pmf, out%mean_pmf_counts, out%mean_included, out%js, out%weights, &
                                     out%global_jsd, out%p_values, out%p_values_observed_consensus, tmp_gathered, &
                                     tmp_perm_mean_pmf, tmp_point_pool, tmp_point_draw, tmp_pooled, tmp_pooled_perm, &
                                     tmp_bin_counts, tmp_to_study_perm, tmp_block_ends, tmp_block_sizes, tmp_point_n, &
                                     tmp_perm_mean_pmf_counts, tmp_perm_counts, tmp_perm_pmfs, tmp_perm_js, &
                                     tmp_perm_weights, tmp_perm_global, n_permutations=n_permutations, &
                                     random_seed=random_seed, min_residuals_per_bin=min_residuals_per_bin, m_min=m_min, &
                                     m_max=m_max, ierr=ierr)
    end subroutine run_fixed_k_final

    !> Test helper: every output of two fixed-k final runs is bit-for-bit the same -- integers and
    !| logicals equal, reals equal as bit patterns (so NaN payloads and signed zeros count too).
    subroutine assert_fixed_k_runs_bit_identical(a, b, msg)
        type(fixed_k_run_outputs), intent(in) :: a
            !! The first run
        type(fixed_k_run_outputs), intent(in) :: b
            !! The second run
        character(*), intent(in) :: msg
            !! Assertion message prefix

        call assert_equal_array_int(a%indices, b%indices, size(a%indices, kind=int32), msg//"neighborhood_indices")
        call assert_equal_array_int(a%ranges, b%ranges, size(a%ranges, kind=int32), msg//"neighborhood_range")
        call assert_equal_array_int(a%n_bins, b%n_bins, size(a%n_bins, kind=int32), msg//"n_bins_per_point")
        call assert_equal_int(a%max_n_bins, b%max_n_bins, msg//"max_n_bins_per_point")
        call assert_equal_array_logical(a%occ_failed, b%occ_failed, size(a%occ_failed, kind=int32), &
                                        msg//"occupancy_failed")
        call assert_equal_array_int(a%n_pooled, b%n_pooled, size(a%n_pooled, kind=int32), msg//"n_pooled_residuals")
        call assert_equal_array_int(a%min_occ, b%min_occ, size(a%min_occ, kind=int32), msg//"min_bin_occupancy")
        call assert_equal_array_int(a%max_occ, b%max_occ, size(a%max_occ, kind=int32), msg//"max_bin_occupancy")
        call assert_equal_array_int(a%sturges, b%sturges, size(a%sturges, kind=int32), msg//"sturges_bins")
        call assert_equal_array_int(a%fd, b%fd, size(a%fd, kind=int32), msg//"fd_bins")
        call assert_equal_array_int(a%counts, b%counts, size(a%counts, kind=int32), msg//"counts")
        call assert_equal_array_int(a%included, b%included, size(a%included, kind=int32), msg//"included_n_reps")
        call assert_equal_array_int(a%mean_pmf_counts, b%mean_pmf_counts, size(a%mean_pmf_counts, kind=int32), &
                                    msg//"mean_pmf_counts")
        call assert_equal_array_int(a%mean_included, b%mean_included, size(a%mean_included, kind=int32), &
                                    msg//"mean_pmf_included_n_reps")
        call assert_bits_equal(a%range_low, b%range_low, size(a%range_low, kind=int32), msg//"shared_residual_range_low")
        call assert_bits_equal(a%range_high, b%range_high, size(a%range_high, kind=int32), &
                               msg//"shared_residual_range_high")
        call assert_bits_equal(a%mean_occ, b%mean_occ, size(a%mean_occ, kind=int32), msg//"mean_bin_occupancy")
        call assert_bits_equal(a%pmfs, b%pmfs, size(a%pmfs, kind=int32), msg//"pmfs")
        call assert_bits_equal(a%mean_pmf, b%mean_pmf, size(a%mean_pmf, kind=int32), msg//"mean_pmf")
        call assert_bits_equal(a%js, b%js, size(a%js, kind=int32), msg//"js_divergences")
        call assert_bits_equal(a%weights, b%weights, size(a%weights, kind=int32), msg//"weights")
        call assert_bits_equal(a%global_jsd, b%global_jsd, size(a%global_jsd, kind=int32), msg//"global_js_divergence")
        call assert_bits_equal(a%p_values, b%p_values, size(a%p_values, kind=int32), msg//"p_values")
        call assert_bits_equal(a%p_values_observed_consensus, b%p_values_observed_consensus, &
                               size(a%p_values_observed_consensus, kind=int32), msg//"p_values_observed_consensus")
    end subroutine assert_fixed_k_runs_bit_identical

    !> Test helper: two real arrays of `n` elements hold the same bit patterns, element by element.
    subroutine assert_bits_equal(a, b, n, msg)
        integer(int32), intent(in) :: n
            !! Number of elements in `a` and `b`
        real(real64), intent(in) :: a(n)
            !! Actual values
        real(real64), intent(in) :: b(n)
            !! Expected values
        character(*), intent(in) :: msg
            !! Assertion message

        call assert_true(all(transfer(a, 0_int64, n) == transfer(b, 0_int64, n)), msg//" (bit patterns)")
    end subroutine assert_bits_equal

end module mod_test_js_comp_test_run_fixtures

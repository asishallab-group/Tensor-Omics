!> What the children of the `tox_data_integration_js_comp_test_adaptive_search` suite share: helper
!| routines, the output holders of the searches and runs, and the tolerance. Copied from the
!| former single-file suite, so a helper that two suites need is kept in both fixtures modules.
module mod_test_js_comp_test_adaptive_search_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_stone, run_js_comp_test_adaptive
    use tox_data_integration_js_comp_test_adaptive_search, only: run_js_comp_test_adaptive_parameter_search, &
                                                                 calc_adaptive_js_comp_test_bounds
    use tox_data_integration_preprocessing, only: construct_adaptive_neighborhoods, &
                                                  gather_pooled_neighborhood_residuals
    use tox_data_integration_js_comp_test_impl, only: METHOD_JOIN_MIN, MODE_PLATEAU_CI_OVERLAP, &
                                                      MODE_PLATEAU_EFFECT_SIZE, MAX_N_BINS, MAX_CANDIDATE_PAIRS
    use tox_data_integration_preprocessing_impl, only: materialize_pooled_neighborhood
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_errors
    implicit none
    private
    public :: adaptive_residual_column, adaptive_run_outputs, adaptive_search_outputs, &
        assert_adaptive_nothing_admissible, assert_adaptive_points, assert_adaptive_points_match_stone, &
        assert_adaptive_searches_identical, assert_adaptive_selection, assert_bits_equal, &
        assert_ci_overlap_trace_vs_previous_column, assert_point_matches_stone, assert_search_padding_zero, &
        assert_traced_bins_equal, build_adaptive_search_fixture, build_adaptive_stone_fixture, &
        check_adaptive_no_plateau_fallback, check_adaptive_round_trip, replay_fractional_overlap, &
        run_adaptive_construction, run_adaptive_final, run_adaptive_search, selected_trace_column, stone_outputs, &
        stone_reference_point, TOL

    real(real64), parameter :: TOL = 1d-12

    !> Test helper type: every output of run_js_comp_test_adaptive, sized by run_adaptive_final.
    type :: adaptive_run_outputs
        integer(int32), allocatable :: n_per_point(:, :), n_bins(:), n_pooled(:), min_occ(:), max_occ(:)
        integer(int32), allocatable :: sturges(:), fd(:), counts(:, :, :), included(:, :), mean_pmf_counts(:, :)
        integer(int32), allocatable :: mean_included(:)
        integer(int32) :: max_n_bins
        logical(c_bool), allocatable :: occ_failed(:)
        real(real64), allocatable :: range_low(:), range_high(:), mean_occ(:), pmfs(:, :, :), mean_pmf(:, :)
        real(real64), allocatable :: js(:, :), weights(:, :), global_jsd(:)
    end type adaptive_run_outputs

    !> Test helper type: every output of run_js_comp_test_adaptive_parameter_search, sized by run_adaptive_search.
    type :: adaptive_search_outputs
        integer(int32) :: capacity, k_start, k_step, k_max, n_points, n_admissible, n_tried
        integer(int32) :: trace_k_start(MAX_CANDIDATE_PAIRS), trace_k_step(MAX_CANDIDATE_PAIRS), &
            trace_k_max(MAX_CANDIDATE_PAIRS), trace_n_points(MAX_CANDIDATE_PAIRS)
        integer(int32) :: cand_k_start(MAX_CANDIDATE_PAIRS), cand_n_points(MAX_CANDIDATE_PAIRS), &
            cand_status(MAX_CANDIDATE_PAIRS)
        logical(c_bool) :: plateau
        real(real64) :: trace_delta_median(MAX_CANDIDATE_PAIRS), trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32), allocatable :: n_bins(:), trace_n_bins(:, :), trace_n_pooled(:, :), trace_min_occ(:, :)
        integer(int32), allocatable :: trace_max_occ(:, :), trace_sturges(:, :), trace_fd(:, :)
        logical(c_bool), allocatable :: trace_occ_failed(:, :)
        real(real64), allocatable :: range_low(:), range_high(:), ci(:, :), trace_jsd(:, :), trace_ci_lower(:, :)
        real(real64), allocatable :: trace_ci_upper(:, :), trace_ci_width(:, :), trace_ci_width_rel(:, :)
        real(real64), allocatable :: trace_ci_overlap(:, :)
        real(real64), allocatable :: trace_delta(:, :), trace_mean_occ(:, :), trace_range_low(:, :), trace_range_high(:, :)
    end type adaptive_search_outputs

    !> Test helper type: every output of determine_bin_count_stone, filled by run_stone.
    type :: stone_outputs
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        logical(c_bool) :: failed
        real(real64) :: range_low, range_high, mean_occ
    end type stone_outputs

contains

    !> Test helper: checks a search's `trace_ci_overlap` against the traced confidence intervals.
    !| Column 1 (the first admissible candidate, no previous best) must be the `-1.0` sentinel.
    !| Every later column must be, per study, the fraction of that candidate's interval
    !| `[lower, upper]` covered by the interval of the candidate before it,
    !| `max(0, min(upper, previous_upper) - max(lower, previous_lower)) / (upper - lower)`
    !| (1.0 for a zero-width interval inside the previous one, else 0.0). The previous column
    !| is the running best only while no candidate was worse than its predecessor, which holds for
    !| the callers' no-plateau runs, where every candidate becomes the new best in turn.
    subroutine assert_ci_overlap_trace_vs_previous_column(trace_ci_lower, trace_ci_upper, trace_ci_overlap, n_studies, &
                                                          n_admissible, name)
        integer(int32), intent(in) :: n_studies
            !! Number of studies (rows of every trace array)
        integer(int32), intent(in) :: n_admissible
            !! Number of admissible candidates (leading columns to check)
        real(real64), intent(in) :: trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS)
            !! Traced interval lower bounds
        real(real64), intent(in) :: trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
            !! Traced interval upper bounds
        real(real64), intent(in) :: trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS)
            !! Traced overlaps under test
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64) :: expected(n_studies)
        integer(int32) :: i_candidate, i_study

        call assert_equal_array_real(trace_ci_overlap(:, 1), [(-1.0_real64, i_study=1, n_studies)], n_studies, TOL, &
                                     name//"trace_ci_overlap column 1 is the -1.0 sentinel")
        do i_candidate = 2, n_admissible
            do i_study = 1, n_studies
                if (trace_ci_upper(i_study, i_candidate) > trace_ci_lower(i_study, i_candidate)) then
                    expected(i_study) = max(0.0_real64, min(trace_ci_upper(i_study, i_candidate), &
                                                            trace_ci_upper(i_study, i_candidate - 1)) &
                                            - max(trace_ci_lower(i_study, i_candidate), &
                                                  trace_ci_lower(i_study, i_candidate - 1))) &
                                        /(trace_ci_upper(i_study, i_candidate) - trace_ci_lower(i_study, i_candidate))
                else if (trace_ci_lower(i_study, i_candidate - 1) <= trace_ci_upper(i_study, i_candidate) .and. &
                         trace_ci_upper(i_study, i_candidate - 1) >= trace_ci_upper(i_study, i_candidate)) then
                    expected(i_study) = 1.0_real64
                else
                    expected(i_study) = 0.0_real64
                end if
            end do
            call assert_equal_array_real(trace_ci_overlap(:, i_candidate), expected, n_studies, TOL, &
                                         name//"trace_ci_overlap equals the overlap with the previous candidate's interval")
        end do
    end subroutine assert_ci_overlap_trace_vs_previous_column

    !> Test helper: one pooled entry's 10 residuals, `n_valid` of them alternating `+magnitude`,
    !| `-magnitude`, the rest NaN.
    pure function adaptive_residual_column(magnitude, n_valid) result(column)
        real(real64), intent(in) :: magnitude
        integer(int32), intent(in) :: n_valid
        real(real64) :: column(10)
        integer(int32) :: i_rep

        do i_rep = 1, 10
            if (i_rep > n_valid) then
                column(i_rep) = ieee_value(0.0_real64, ieee_quiet_nan)
            else if (mod(i_rep, 2_int32) == 1_int32) then
                column(i_rep) = magnitude
            else
                column(i_rep) = -magnitude
            end if
        end do
    end function adaptive_residual_column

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

    !> Test helper: compare the first `n_points` reference points of a construction.
    subroutine assert_adaptive_points(label, n_points, x_star, ranges, n_per_point, stops, dispersion, mads, &
                                      exp_x_star, exp_ranges, exp_n_per_point, exp_stops, exp_dispersion, exp_mads)
        character(*), intent(in) :: label
            !! Prefix for every assertion message this helper makes
        integer(int32), intent(in) :: n_points
            !! Number of leading reference points to compare
        real(real64), intent(in) :: x_star(:)
            !! Actual reference points, from the construction under test
        real(real64), intent(in) :: dispersion(:)
            !! Actual per-neighborhood dispersion, from the construction under test
        real(real64), intent(in) :: mads(:)
            !! Actual per-neighborhood MAD, from the construction under test
        integer(int32), intent(in) :: ranges(:, :)
            !! Actual per-neighborhood pooled-position ranges, from the construction under test
        integer(int32), intent(in) :: n_per_point(:, :)
            !! Actual per-neighborhood, per-study entry counts, from the construction under test
        integer(int32), intent(in) :: stops(:)
            !! Actual per-neighborhood stop reasons, from the construction under test
        real(real64), intent(in) :: exp_x_star(:)
            !! Expected reference points
        real(real64), intent(in) :: exp_dispersion(:)
            !! Expected per-neighborhood dispersion
        real(real64), intent(in) :: exp_mads(:)
            !! Expected per-neighborhood MAD
        integer(int32), intent(in) :: exp_ranges(:, :)
            !! Expected per-neighborhood pooled-position ranges
        integer(int32), intent(in) :: exp_n_per_point(:, :)
            !! Expected per-neighborhood, per-study entry counts
        integer(int32), intent(in) :: exp_stops(:)
            !! Expected per-neighborhood stop reasons
        integer(int32) :: n_exp, n_studies

        n_exp = size(exp_x_star, kind=int32)
        n_studies = size(exp_n_per_point, 1, kind=int32)
        call assert_equal_int(n_points, n_exp, label//": n_points")
        if (n_points /= n_exp) return
        call assert_equal_array_real(x_star(1:n_exp), exp_x_star, n_exp, TOL, label//": x_star")
        call assert_equal_array_int(ranges(:, 1:n_exp), exp_ranges, 2_int32*n_exp, label//": ranges", n_rows=2_int32)
        call assert_equal_array_int(n_per_point(:, 1:n_exp), exp_n_per_point, n_studies*n_exp, &
                                    label//": n_neighbors_per_point", n_rows=n_studies)
        call assert_equal_array_int(stops(1:n_exp), exp_stops, n_exp, label//": stop_reason")
        call assert_equal_array_real(dispersion(1:n_exp), exp_dispersion, n_exp, TOL, label//": dispersion")
        call assert_equal_array_real(mads(1:n_exp), exp_mads, n_exp, TOL, label//": mad")
    end subroutine assert_adaptive_points

    !> Test helper: call the generated run_js_comp_test_adaptive wrapper, sizes taken from the
    !| arrays. Every output is pre-filled with the sentinel -7 first, so a test can see which
    !| outputs an early error return left untouched.
    subroutine run_adaptive_final(gene_means, residuals, ranges, out, ierr, m_min, &
                                  m_max, min_residuals_per_bin, n_points, gamma_occupancy, &
                                  lower_residual_range_quantile, upper_residual_range_quantile, bin_count_mode, &
                                  divergence_mode)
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
        integer(int32), intent(in), optional :: divergence_mode
            !! Divergence mode, forwarded to run_js_comp_test_adaptive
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
                  out%weights(n_pts, n_studies), out%global_jsd(n_studies))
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

        call run_js_comp_test_adaptive(n_studies, n_genes, n_reps, n_passed, gene_means, residuals, ranges, &
                                       out%n_per_point, out%n_bins, out%range_low, out%range_high, out%max_n_bins, &
                                       out%occ_failed, out%n_pooled, out%min_occ, out%mean_occ, out%max_occ, &
                                       out%sturges, out%fd, out%pmfs, out%counts, out%included, out%mean_pmf, &
                                       out%mean_pmf_counts, out%mean_included, out%js, out%weights, out%global_jsd, &
                                       min_residuals_per_bin=min_residuals_per_bin, m_min=m_min, m_max=m_max, &
                                       gamma_occupancy=gamma_occupancy, &
                                       lower_residual_range_quantile=lower_residual_range_quantile, &
                                       upper_residual_range_quantile=upper_residual_range_quantile, &
                                       bin_count_mode=bin_count_mode, divergence_mode=divergence_mode, ierr=ierr)
    end subroutine run_adaptive_final

    !> Test helper: fixture A (`use_lcg = .false.`, all residuals 0) or fixture B (`use_lcg =
    !| .true.`), see the section comment above. `n_valid_genes` < `n_genes` sets every later gene's
    !| mean to NaN, in every study.
    subroutine build_adaptive_search_fixture(n_genes, n_studies, n_reps, use_lcg, n_valid_genes, gene_means, residuals)
        integer(int32), intent(in) :: n_genes
            !! Number of genes per study
        integer(int32), intent(in) :: n_studies
            !! Number of studies
        integer(int32), intent(in) :: n_reps
            !! Number of replicates per gene
        logical(c_bool), intent(in) :: use_lcg
            !! `.true.` for the pseudo-random residuals of fixture B, `.false.` for all-zero ones
        integer(int32), intent(in) :: n_valid_genes
            !! Genes `1:n_valid_genes` of each study get a mean, the rest NaN
        real(real64), intent(out) :: gene_means(n_genes, n_studies)
            !! Fixture mean expression
        real(real64), intent(out) :: residuals(n_reps, n_genes, n_studies)
            !! Fixture residuals
        integer(int32) :: i_gene, i_study, i_rep, k

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                if (i_gene <= n_valid_genes) then
                    gene_means(i_gene, i_study) = real(i_gene, real64) + real(i_study - 1, real64)/real(n_studies, real64)
                else
                    gene_means(i_gene, i_study) = ieee_value(0.0_real64, ieee_quiet_nan)
                end if
                do i_rep = 1, n_reps
                    if (use_lcg) then
                        k = i_rep + n_reps*(i_gene - 1) + (i_study - 1)*n_reps*n_genes
                        residuals(i_rep, i_gene, i_study) = 4.0_real64* &
                            (mod(1103515245.0_real64*real(k, real64) + 12345.0_real64, 2147483648.0_real64) &
                             /2147483648.0_real64 - 0.5_real64)
                    else
                        residuals(i_rep, i_gene, i_study) = 0.0_real64
                    end if
                end do
            end do
        end do
    end subroutine build_adaptive_search_fixture

    !> Test helper: call the generated run_js_comp_test_adaptive_parameter_search wrapper with 10
    !| bootstraps and METHOD_JOIN_MIN (random seed 1 unless given), sizing every output from
    !| calc_adaptive_js_comp_test_bounds unless `capacity` overrides it. `plateau_mode` is
    !| MODE_PLATEAU_CI_OVERLAP unless given (the search's default until the default became the
    !| effect-size criterion; the tests below were written for it), or omitted from the call when
    !| `omit_plateau_mode` is `.true.`, so that the search's own default applies.
    subroutine run_adaptive_search(gene_means, residuals, out, ierr, capacity, min_residuals_per_bin, &
                                   min_neighbor_overlap, plateau_mode, delta_median_threshold, delta_max_threshold, &
                                   delta_min_consecutive_transitions, min_study_neighbors, succeeding_ci_overlap, &
                                   random_seed, tau, mad_distance_factor, max_pooled_residuals, m_min, m_max, &
                                   gamma_occupancy, lower_residual_range_quantile, upper_residual_range_quantile, &
                                   bin_count_mode, omit_plateau_mode, delta_abs_tolerance, divergence_mode)
        real(real64), intent(in) :: gene_means(:, :)
            !! Mean expression of every gene in every study, NaN for a missing gene
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals of every replicate of every gene in every study
        type(adaptive_search_outputs), intent(out) :: out
            !! Every output of run_js_comp_test_adaptive_parameter_search
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure
        integer(int32), intent(in), optional :: capacity
            !! Overrides max_n_points_candidate
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Forwarded to the search
        real(real64), intent(in), optional :: min_neighbor_overlap
            !! Forwarded to the search
        integer(int32), intent(in), optional :: plateau_mode
            !! Forwarded to the search; MODE_PLATEAU_CI_OVERLAP when absent (see above)
        real(real64), intent(in), optional :: delta_median_threshold
            !! Forwarded to the search
        real(real64), intent(in), optional :: delta_max_threshold
            !! Forwarded to the search
        integer(int32), intent(in), optional :: delta_min_consecutive_transitions
            !! Forwarded to the search
        integer(int32), intent(in), optional :: min_study_neighbors
            !! Forwarded to the search
        real(real64), intent(in), optional :: succeeding_ci_overlap
            !! Forwarded to the search
        integer(int32), intent(in), optional :: random_seed
            !! Seed for the GSL random number generator; 1 when absent
        real(real64), intent(in), optional :: tau
            !! Forwarded to the search
        real(real64), intent(in), optional :: mad_distance_factor
            !! Forwarded to the search
        integer(int32), intent(in), optional :: max_pooled_residuals
            !! Forwarded to the search
        integer(int32), intent(in), optional :: m_min
            !! Forwarded to the search
        integer(int32), intent(in), optional :: m_max
            !! Forwarded to the search
        real(real64), intent(in), optional :: gamma_occupancy
            !! Forwarded to the search
        real(real64), intent(in), optional :: lower_residual_range_quantile
            !! Forwarded to the search
        real(real64), intent(in), optional :: upper_residual_range_quantile
            !! Forwarded to the search
        integer(int32), intent(in), optional :: bin_count_mode
            !! Forwarded to the search
        logical(c_bool), intent(in), optional :: omit_plateau_mode
            !! `.true.`: call the search without `plateau_mode` (`plateau_mode` must then be absent)
        real(real64), intent(in), optional :: delta_abs_tolerance
            !! Forwarded to the search
        integer(int32), intent(in), optional :: divergence_mode
            !! Forwarded to the search (absent: the search's default)
        integer(int32) :: n_studies, n_genes, n_reps, cap, bounds_ierr, seed
        ! Left unallocated to call the search without plateau_mode: an unallocated allocatable
        ! actual argument is an absent optional.
        integer(int32), allocatable :: forwarded_plateau_mode

        if (present(plateau_mode)) then
            forwarded_plateau_mode = plateau_mode
        else if (.not. present(omit_plateau_mode)) then
            forwarded_plateau_mode = MODE_PLATEAU_CI_OVERLAP
        else if (.not. omit_plateau_mode) then
            forwarded_plateau_mode = MODE_PLATEAU_CI_OVERLAP
        end if

        n_genes = size(gene_means, 1, kind=int32)
        n_studies = size(gene_means, 2, kind=int32)
        n_reps = size(residuals, 1, kind=int32)
        call calc_adaptive_js_comp_test_bounds(n_genes, n_studies, cap, bounds_ierr)
        call assert_equal_int(get_err_code(bounds_ierr), ERR_OK, "run_adaptive_search: bounds ierr")
        if (present(capacity)) cap = capacity
        seed = 1_int32
        if (present(random_seed)) seed = random_seed
        out%capacity = cap

        allocate (out%n_bins(cap), out%range_low(cap), out%range_high(cap), out%ci(2, n_studies), &
                  out%trace_jsd(n_studies, MAX_CANDIDATE_PAIRS), out%trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width_rel(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_delta(n_studies, MAX_CANDIDATE_PAIRS), out%trace_n_bins(cap, MAX_CANDIDATE_PAIRS), &
                  out%trace_occ_failed(cap, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_pooled(cap, MAX_CANDIDATE_PAIRS), out%trace_min_occ(cap, MAX_CANDIDATE_PAIRS), &
                  out%trace_mean_occ(cap, MAX_CANDIDATE_PAIRS), &
                  out%trace_max_occ(cap, MAX_CANDIDATE_PAIRS), out%trace_sturges(cap, MAX_CANDIDATE_PAIRS), &
                  out%trace_fd(cap, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_low(cap, MAX_CANDIDATE_PAIRS), out%trace_range_high(cap, MAX_CANDIDATE_PAIRS))
        ! Pre-filled, so a test can tell a slot the search set to its padding value from one it never wrote.
        out%n_bins = -7_int32
        out%range_low = -7.0_real64
        out%range_high = -7.0_real64
        out%trace_n_bins = -7_int32
        out%trace_occ_failed = .true.
        out%trace_n_pooled = -7_int32
        out%trace_min_occ = -7_int32
        out%trace_mean_occ = -7.0_real64
        out%trace_max_occ = -7_int32
        out%trace_sturges = -7_int32
        out%trace_fd = -7_int32
        out%trace_range_low = -7.0_real64
        out%trace_range_high = -7.0_real64

        call run_js_comp_test_adaptive_parameter_search(n_studies, n_genes, n_reps, gene_means, residuals, 10_int32, &
                                                        METHOD_JOIN_MIN, cap, out%k_start, out%k_step, out%k_max, &
                                                        out%n_points, out%n_bins, out%range_low, out%range_high, out%ci, &
                                                        out%plateau, out%n_admissible, out%trace_k_start, out%trace_k_step, &
                                                        out%trace_k_max, out%trace_n_points, out%trace_jsd, &
                                                        out%trace_ci_lower, out%trace_ci_upper, out%trace_ci_width, &
                                                        out%trace_ci_width_rel, out%trace_ci_overlap, out%trace_delta, &
                                                        out%trace_delta_median, &
                                                        out%trace_delta_max, out%trace_n_bins, out%trace_occ_failed, &
                                                        out%trace_n_pooled, out%trace_min_occ, out%trace_mean_occ, &
                                                        out%trace_max_occ, out%trace_sturges, out%trace_fd, &
                                                        out%trace_range_low, out%trace_range_high, out%n_tried, &
                                                        out%cand_k_start, out%cand_n_points, out%cand_status, &
                                                        min_residuals_per_bin=min_residuals_per_bin, &
                                                        min_neighbor_overlap=min_neighbor_overlap, &
                                                        plateau_mode=forwarded_plateau_mode, &
                                                        succeeding_ci_overlap=succeeding_ci_overlap, &
                                                        delta_median_threshold=delta_median_threshold, &
                                                        delta_max_threshold=delta_max_threshold, &
                                                        delta_min_consecutive_transitions=delta_min_consecutive_transitions, &
                                                        m_min=m_min, m_max=m_max, gamma_occupancy=gamma_occupancy, &
                                                        lower_residual_range_quantile=lower_residual_range_quantile, &
                                                        upper_residual_range_quantile=upper_residual_range_quantile, &
                                                        random_seed=seed, tau=tau, mad_distance_factor=mad_distance_factor, &
                                                        max_pooled_residuals=max_pooled_residuals, &
                                                        min_study_neighbors=min_study_neighbors, &
                                                        bin_count_mode=bin_count_mode, delta_abs_tolerance=delta_abs_tolerance, &
                                                        divergence_mode=divergence_mode, ierr=ierr)
    end subroutine run_adaptive_search

    !> Test helper: the trace column whose `trace_k_start` equals the selected `k_start`, or 0.
    integer(int32) function selected_trace_column(out) result(column)
        type(adaptive_search_outputs), intent(in) :: out
            !! Outputs of run_adaptive_search
        integer(int32) :: i_column

        column = 0_int32
        do i_column = 1, out%n_admissible
            if (out%trace_k_start(i_column) == out%k_start) column = i_column
        end do
    end function selected_trace_column

    !> Test helper: assert the three knobs, the point count and the candidate log.
    subroutine assert_adaptive_selection(out, knobs, n_points, cand_n_points, cand_status, name)
        type(adaptive_search_outputs), intent(in) :: out
            !! Outputs of run_adaptive_search
        integer(int32), intent(in) :: knobs(3)
            !! Expected selected `[k_start, k_step, k_max]`
        integer(int32), intent(in) :: n_points
            !! Expected selected point count
        integer(int32), intent(in) :: cand_n_points(:)
            !! Expected candidate log point counts; its length is the expected n_candidates_tried
        integer(int32), intent(in) :: cand_status(:)
            !! Expected candidate log statuses
        character(len=*), intent(in) :: name
            !! Message prefix
        integer(int32), parameter :: all_k_starts(4) = [20_int32, 16_int32, 12_int32, 10_int32]
        integer(int32) :: n_tried

        n_tried = size(cand_n_points, kind=int32)
        call assert_equal_array_int([out%k_start, out%k_step, out%k_max], knobs, 3_int32, name//"selected knobs")
        call assert_equal_int(out%n_points, n_points, name//"selected n_points")
        call assert_equal_int(out%n_tried, n_tried, name//"n_candidates_tried")
        call assert_equal_array_int(out%cand_k_start(1:n_tried), all_k_starts(1:n_tried), n_tried, name//"candidate_k_start")
        call assert_equal_array_int(out%cand_n_points(1:n_tried), cand_n_points, n_tried, name//"candidate_n_points")
        call assert_equal_array_int(out%cand_status(1:n_tried), cand_status, n_tried, name//"candidate_status")
    end subroutine assert_adaptive_selection

    !> Test helper for E4a-c: fixture B, every candidate admissible, no plateau in the given mode.
    !| The expected selection is computed here from the traces themselves, independently of the
    !| routine's own bookkeeping: the first column with the smallest median (for 2 studies, mean)
    !| confidence-interval width, which must be unique for the test to discriminate. The selected
    !| knobs, points, per-point bins and ranges, and interval must be that column's.
    subroutine check_adaptive_no_plateau_fallback(plateau_mode, name)
        integer(int32), intent(in) :: plateau_mode
            !! Plateau mode under test
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64) :: gene_means(500, 2), residuals(3, 500, 2)
        type(adaptive_search_outputs) :: out
        integer(int32) :: ierr, t, t_best, n_pts
        real(real64) :: widths(4), ci_row(2)

        call build_adaptive_search_fixture(500_int32, 2_int32, 3_int32, .true._c_bool, 500_int32, gene_means, residuals)
        ! Tiny effect-size thresholds: no real-valued delta ever qualifies, so effect size never
        ! plateaus. succeeding_ci_overlap = 1.0 lets only an interval lying entirely inside the
        ! running best count. Later, narrower intervals tend to nest inside earlier ones, so CI
        ! overlap still plateaus for most bootstrap seeds; a scan of seeds 1-60 found 39 and 41
        ! as the only ones where it never does. That precondition, not a hand-derived value, is
        ! what seed 39 buys, and it is asserted below (no plateau, four evaluated candidates).
        call run_adaptive_search(gene_means, residuals, out, ierr, plateau_mode=plateau_mode, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 succeeding_ci_overlap=1.0_real64, random_seed=39_int32)

        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"ierr")
        call assert_false(out%plateau, name//"no plateau")
        call assert_equal_int(out%n_admissible, 4_int32, name//"all four candidates admissible")
        call assert_equal_array_int(out%cand_status(1:4), [(ERR_OK, t=1, 4)], 4_int32, &
                                    name//"all evaluated")

        do t = 1, 4
            widths(t) = 0.5_real64*(out%trace_ci_width(1, t) + out%trace_ci_width(2, t))
        end do
        t_best = minloc(widths, dim=1)
        call assert_equal_int(count(widths == widths(t_best)), 1_int32, name//"unique smallest uncertainty")
        ! Not candidate 1, so the fallback is distinguishable from "nothing admissible, take the first".
        call assert_true(t_best > 1, name//"smallest uncertainty is not candidate 1")
        ! No CI plateau, so every candidate became the running best in turn: each overlap is
        ! against the candidate before it.
        call assert_ci_overlap_trace_vs_previous_column(out%trace_ci_lower, out%trace_ci_upper, out%trace_ci_overlap, &
                                                        2_int32, 4_int32, name)

        n_pts = out%trace_n_points(t_best)
        call assert_equal_array_int([out%k_start, out%k_step, out%k_max], &
                                    [out%trace_k_start(t_best), out%trace_k_step(t_best), out%trace_k_max(t_best)], &
                                    3_int32, name//"knobs of the smallest-uncertainty candidate")
        call assert_equal_int(out%n_points, n_pts, name//"its point count")
        call assert_equal_array_int(out%n_bins(1:n_pts), out%trace_n_bins(1:n_pts, t_best), n_pts, name//"its bins")
        call assert_equal_array_real(out%range_low(1:n_pts), out%trace_range_low(1:n_pts, t_best), n_pts, 0.0_real64, &
                                     name//"its R_low")
        call assert_equal_array_real(out%range_high(1:n_pts), out%trace_range_high(1:n_pts, t_best), n_pts, 0.0_real64, &
                                     name//"its R_high")
        ci_row = out%ci(1, :)
        call assert_equal_array_real(ci_row, out%trace_ci_lower(:, t_best), 2_int32, 0.0_real64, name//"its CI lower")
        ci_row = out%ci(2, :)
        call assert_equal_array_real(ci_row, out%trace_ci_upper(:, t_best), 2_int32, 0.0_real64, name//"its CI upper")
    end subroutine check_adaptive_no_plateau_fallback

    !> Test helper for the nothing-admissible cases (E5, E7a too few residuals, E7d): candidate 1's
    !| knobs (20, 5, 80) and logged point count, `m_min = 3` bins and a zero range on its points
    !| (on the first `min(n_points, capacity)` of them),
    !| the -1 interval, no plateau, nothing traced, and all four candidates logged with `status`.
    subroutine assert_adaptive_nothing_admissible(out, cand_n_points, status, name)
        type(adaptive_search_outputs), intent(in) :: out
            !! Outputs of run_adaptive_search
        integer(int32), intent(in) :: cand_n_points(4)
            !! Expected candidate log point counts
        integer(int32), intent(in) :: status
            !! Expected status of every candidate
        character(len=*), intent(in) :: name
            !! Message prefix
        integer(int32) :: n_pts, n_filled, i

        n_pts = cand_n_points(1)
        n_filled = min(n_pts, out%capacity)
        call assert_false(out%plateau, name//"no plateau")
        call assert_equal_int(out%n_admissible, 0_int32, name//"nothing admissible")
        call assert_adaptive_selection(out, [20_int32, 5_int32, 80_int32], n_pts, cand_n_points, [(status, i=1, 4)], name)
        call assert_equal_array_int(out%n_bins(1:n_filled), [(3_int32, i=1, n_filled)], n_filled, name//"m_min bins")
        call assert_equal_array_real(out%range_low(1:n_filled), [(0.0_real64, i=1, n_filled)], n_filled, 0.0_real64, &
                                     name//"R_low 0")
        call assert_equal_array_real(out%range_high(1:n_filled), [(0.0_real64, i=1, n_filled)], n_filled, 0.0_real64, &
                                     name//"R_high 0")
        call assert_equal_array_real(out%ci, reshape([-1.0_real64, -1.0_real64, -1.0_real64, -1.0_real64], [2, 2]), &
                                     4_int32, 0.0_real64, name//"CI -1")
    end subroutine assert_adaptive_nothing_admissible

    !> Test helper for E9: fixture B, every candidate evaluated (effect size with tiny thresholds).
    !| For every trace column, construct_adaptive_neighborhoods with its knobs and the same
    !| construction options, then run_js_comp_test_adaptive with the same occupancy options, must
    !| reproduce the traced point count, every traced per-point value and the observed global JSD
    !| exactly (tolerance 0). `trace_n_points` is returned for the caller's own checks.
    subroutine check_adaptive_round_trip(name, trace_n_points, trace_n_bins_1, tau, mad_distance_factor, &
                                         max_pooled_residuals, min_study_neighbors, m_min, m_max, gamma_occupancy, &
                                         min_residuals_per_bin, lower_residual_range_quantile, &
                                         upper_residual_range_quantile)
        character(len=*), intent(in) :: name
            !! Message prefix
        integer(int32), intent(out) :: trace_n_points(4)
            !! The search's traced point count per candidate
        integer(int32), intent(out) :: trace_n_bins_1(17)
            !! The search's traced bins of candidate 1's first 17 points
        real(real64), intent(in), optional :: tau
            !! Forwarded to the search and the construction
        real(real64), intent(in), optional :: mad_distance_factor
            !! Forwarded to the search and the construction
        integer(int32), intent(in), optional :: max_pooled_residuals
            !! Forwarded to the search and the construction
        integer(int32), intent(in), optional :: min_study_neighbors
            !! Forwarded to the search and the construction
        integer(int32), intent(in), optional :: m_min
            !! Forwarded to the search and the final run
        integer(int32), intent(in), optional :: m_max
            !! Forwarded to the search and the final run
        real(real64), intent(in), optional :: gamma_occupancy
            !! Forwarded to the search and the final run
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Forwarded to the search and the final run
        real(real64), intent(in), optional :: lower_residual_range_quantile
            !! Forwarded to the search and the final run
        real(real64), intent(in), optional :: upper_residual_range_quantile
            !! Forwarded to the search and the final run
        integer(int32), parameter :: n_genes = 500, n_studies = 2, n_reps = 3
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies)
        type(adaptive_search_outputs) :: out
        type(adaptive_run_outputs) :: run
        integer(int32) :: ierr, t, n_pts, n_points, max_nn, status
        real(real64) :: x_star(n_genes*n_studies), dispersion(n_genes*n_studies), mads(n_genes*n_studies)
        integer(int32) :: ranges(2, n_genes*n_studies), n_per_point(n_studies, n_genes*n_studies), stops(n_genes*n_studies)

        call build_adaptive_search_fixture(n_genes, n_studies, n_reps, .true._c_bool, n_genes, gene_means, residuals)
        call run_adaptive_search(gene_means, residuals, out, ierr, plateau_mode=MODE_PLATEAU_EFFECT_SIZE, &
                                 delta_median_threshold=1.0e-300_real64, delta_max_threshold=1.0e-300_real64, &
                                 tau=tau, mad_distance_factor=mad_distance_factor, max_pooled_residuals=max_pooled_residuals, &
                                 min_study_neighbors=min_study_neighbors, m_min=m_min, m_max=m_max, &
                                 gamma_occupancy=gamma_occupancy, min_residuals_per_bin=min_residuals_per_bin, &
                                 lower_residual_range_quantile=lower_residual_range_quantile, &
                                 upper_residual_range_quantile=upper_residual_range_quantile)
        call assert_equal_int(get_err_code(ierr), ERR_OK, name//"search ierr")
        call assert_equal_int(out%n_admissible, 4_int32, name//"all four candidates traced")
        call assert_true(all(out%trace_jsd(:, 1:4) > 0.0_real64), name//"non-zero JSDs, so the comparison is not vacuous")
        trace_n_points = out%trace_n_points(1:4)
        trace_n_bins_1 = out%trace_n_bins(1:17, 1)

        do t = 1, out%n_admissible
            call construct_adaptive_neighborhoods(n_studies, n_genes, n_reps, gene_means, residuals, out%trace_k_start(t), &
                                                  out%trace_k_step(t), out%trace_k_max(t), n_points, x_star, ranges, &
                                                  n_per_point, stops, dispersion, mads, max_nn, status, tau=tau, &
                                                  mad_distance_factor=mad_distance_factor, &
                                                  max_pooled_residuals=max_pooled_residuals, &
                                                  min_study_neighbors=min_study_neighbors, ierr=ierr)
            call assert_equal_int(get_err_code(ierr), ERR_OK, name//"construct ierr")
            call assert_equal_int(status, ERR_OK, name//"construction ok")
            n_pts = out%trace_n_points(t)
            call assert_equal_int(n_points, n_pts, name//"point count")
            call run_adaptive_final(gene_means, residuals, ranges(:, 1:n_points), run, ierr, m_min=m_min, m_max=m_max, min_residuals_per_bin=min_residuals_per_bin, &
                                    gamma_occupancy=gamma_occupancy, &
                                    lower_residual_range_quantile=lower_residual_range_quantile, &
                                    upper_residual_range_quantile=upper_residual_range_quantile)
            call assert_equal_int(get_err_code(ierr), ERR_OK, name//"final run ierr")
            call assert_equal_array_int(run%n_bins, out%trace_n_bins(1:n_pts, t), n_pts, name//"bins")
            call assert_equal_array_logical(run%occ_failed, out%trace_occ_failed(1:n_pts, t), n_pts, name//"occupancy_failed")
            call assert_equal_array_int(run%n_pooled, out%trace_n_pooled(1:n_pts, t), n_pts, name//"n_pooled_residuals")
            call assert_equal_array_int(run%min_occ, out%trace_min_occ(1:n_pts, t), n_pts, name//"min occupancy")
            call assert_equal_array_real(run%mean_occ, out%trace_mean_occ(1:n_pts, t), n_pts, 0.0_real64, &
                                         name//"mean occupancy")
            call assert_equal_array_int(run%max_occ, out%trace_max_occ(1:n_pts, t), n_pts, name//"max occupancy")
            call assert_equal_array_int(run%sturges, out%trace_sturges(1:n_pts, t), n_pts, name//"Sturges")
            call assert_equal_array_int(run%fd, out%trace_fd(1:n_pts, t), n_pts, name//"Freedman-Diaconis")
            call assert_equal_array_real(run%range_low, out%trace_range_low(1:n_pts, t), n_pts, 0.0_real64, name//"R_low")
            call assert_equal_array_real(run%range_high, out%trace_range_high(1:n_pts, t), n_pts, 0.0_real64, name//"R_high")
            call assert_equal_array_real(run%global_jsd, out%trace_jsd(:, t), n_studies, 0.0_real64, &
                                         name//"global JSD reproduced exactly")
        end do
    end subroutine check_adaptive_round_trip

    !> Test helper: fraction of `[a_min, a_max]` covered by `[b_min, b_max]`, the documented
    !| overlap measure of the CI-overlap criterion, restated here to replay that criterion.
    real(real64) function replay_fractional_overlap(a_min, a_max, b_min, b_max) result(overlap)
        real(real64), intent(in) :: a_min
            !! Lower bound of the interval being measured
        real(real64), intent(in) :: a_max
            !! Upper bound of the interval being measured
        real(real64), intent(in) :: b_min
            !! Lower bound of the reference interval
        real(real64), intent(in) :: b_max
            !! Upper bound of the reference interval

        if (a_max == a_min) then
            overlap = merge(1.0_real64, 0.0_real64, b_min <= a_max .and. b_max >= a_max)
        else
            overlap = max(0.0_real64, (min(a_max, b_max) - max(a_min, b_min))/(a_max - a_min))
        end if
    end function replay_fractional_overlap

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

    !> Test helper: two searches traced the same candidates with the same per-point traces, the
    !| meaningful rows `1:trace_n_points(t)` of every column compared exactly (the rows below are
    !| never written).
    subroutine assert_traced_bins_equal(name, a, b)
        character(len=*), intent(in) :: name
            !! Message prefix
        type(adaptive_search_outputs), intent(in) :: a
            !! The first search's outputs
        type(adaptive_search_outputs), intent(in) :: b
            !! The second search's outputs
        integer(int32) :: t, n_pts

        call assert_equal_int(b%n_admissible, a%n_admissible, name//"n_admissible_evaluated")
        call assert_equal_array_int(b%trace_n_points(1:a%n_admissible), a%trace_n_points(1:a%n_admissible), &
                                    a%n_admissible, name//"trace_n_points")
        do t = 1, a%n_admissible
            n_pts = a%trace_n_points(t)
            call assert_equal_array_int(b%trace_n_bins(1:n_pts, t), a%trace_n_bins(1:n_pts, t), n_pts, &
                                        name//"trace_selected_n_bins")
            call assert_equal_array_logical(b%trace_occ_failed(1:n_pts, t), a%trace_occ_failed(1:n_pts, t), n_pts, &
                                            name//"trace_occupancy_failed")
            call assert_equal_array_int(b%trace_min_occ(1:n_pts, t), a%trace_min_occ(1:n_pts, t), n_pts, &
                                        name//"trace_min_bin_occupancy")
            call assert_equal_array_real(b%trace_range_low(1:n_pts, t), a%trace_range_low(1:n_pts, t), n_pts, &
                                         0.0_real64, name//"trace_shared_residual_range_low")
        end do
    end subroutine assert_traced_bins_equal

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

    !> Test helper: every per-point slot a parameter search leaves unused holds its documented
    !| padding value, 0 (`.false.` for the failure flags): the returned arrays beyond the selected
    !| `min(n_points, capacity)` points, and in each evaluated trace column `t` the rows beyond
    !| `trace_n_points(t)`. The caller pre-fills every array with -7 (`.true.`), so a slot the search
    !| never wrote fails here. Also asserts that some slot was unused, so the check is not empty.
    subroutine assert_search_padding_zero(n_points, n_admissible, trace_n_points, n_bins, range_low, range_high, &
                                          trace_n_bins, trace_occ_failed, trace_n_pooled, trace_min_occ, &
                                          trace_mean_occ, trace_max_occ, trace_sturges, trace_fd, trace_range_low, &
                                          trace_range_high, name)
        integer(int32), intent(in) :: n_points
            !! The search's selected point count
        integer(int32), intent(in) :: n_admissible
            !! The search's number of evaluated trace columns
        integer(int32), intent(in) :: trace_n_points(:)
            !! Each trace column's point count
        integer(int32), intent(in) :: n_bins(:)
            !! The returned bin counts, sized by the capacity
        real(real64), intent(in) :: range_low(:)
            !! The returned R_low
        real(real64), intent(in) :: range_high(:)
            !! The returned R_high
        integer(int32), intent(in) :: trace_n_bins(:, :)
            !! The trace of the bin counts
        logical(c_bool), intent(in) :: trace_occ_failed(:, :)
            !! The trace of the bin-count failure flags
        integer(int32), intent(in) :: trace_n_pooled(:, :)
            !! The trace of the pooled residual counts
        integer(int32), intent(in) :: trace_min_occ(:, :)
            !! The trace of the minimum bin occupancy
        real(real64), intent(in) :: trace_mean_occ(:, :)
            !! The trace of the mean bin occupancy
        integer(int32), intent(in) :: trace_max_occ(:, :)
            !! The trace of the maximum bin occupancy
        integer(int32), intent(in) :: trace_sturges(:, :)
            !! The trace of the Sturges diagnostic
        integer(int32), intent(in) :: trace_fd(:, :)
            !! The trace of the Freedman-Diaconis diagnostic
        real(real64), intent(in) :: trace_range_low(:, :)
            !! The trace of R_low
        real(real64), intent(in) :: trace_range_high(:, :)
            !! The trace of R_high
        character(len=*), intent(in) :: name
            !! Message prefix
        integer(int32) :: capacity, n_filled, i_col, first
        logical(c_bool) :: any_padding

        capacity = size(n_bins, kind=int32)
        n_filled = min(n_points, capacity)
        any_padding = n_filled < capacity
        call assert_true(all(n_bins(n_filled + 1:) == 0_int32), name//"n_bins_per_point beyond n_points is 0")
        call assert_true(all(range_low(n_filled + 1:) == 0.0_real64), name//"R_low beyond n_points is 0")
        call assert_true(all(range_high(n_filled + 1:) == 0.0_real64), name//"R_high beyond n_points is 0")
        do i_col = 1, n_admissible
            first = trace_n_points(i_col) + 1_int32
            any_padding = any_padding .or. first <= capacity
            call assert_true(all(trace_n_bins(first:, i_col) == 0_int32), name//"trace_selected_n_bins padding is 0")
            call assert_true(.not. any(trace_occ_failed(first:, i_col)), name//"trace_occupancy_failed padding is .false.")
            call assert_true(all(trace_n_pooled(first:, i_col) == 0_int32), name//"trace_n_pooled_residuals padding is 0")
            call assert_true(all(trace_min_occ(first:, i_col) == 0_int32), name//"trace_min_bin_occupancy padding is 0")
            call assert_true(all(trace_mean_occ(first:, i_col) == 0.0_real64), name//"trace_mean_bin_occupancy padding is 0")
            call assert_true(all(trace_max_occ(first:, i_col) == 0_int32), name//"trace_max_bin_occupancy padding is 0")
            call assert_true(all(trace_sturges(first:, i_col) == 0_int32), name//"trace_sturges_bins padding is 0")
            call assert_true(all(trace_fd(first:, i_col) == 0_int32), name//"trace_fd_bins padding is 0")
            call assert_true(all(trace_range_low(first:, i_col) == 0.0_real64), &
                             name//"trace_shared_residual_range_low padding is 0")
            call assert_true(all(trace_range_high(first:, i_col) == 0.0_real64), &
                             name//"trace_shared_residual_range_high padding is 0")
        end do
        call assert_true(any_padding, name//"the fixture leaves some per-point slot unused")
    end subroutine assert_search_padding_zero

    !> Test helper: two adaptive searches agree on every output exactly -- the selected knobs and
    !| points, the candidate log, the final per-point arrays and interval, and every column
    !| `1:n_admissible_evaluated` of every trace, all rows.
    subroutine assert_adaptive_searches_identical(name, a, b)
        character(len=*), intent(in) :: name
            !! Message prefix
        type(adaptive_search_outputs), intent(in) :: a
            !! The first search's outputs
        type(adaptive_search_outputs), intent(in) :: b
            !! The second search's outputs
        integer(int32) :: n_studies, n_cap, n_adm, n_tried

        n_studies = size(a%ci, 2, kind=int32)
        n_cap = a%capacity
        n_adm = a%n_admissible
        n_tried = a%n_tried
        call assert_equal_array_int([b%k_start, b%k_step, b%k_max, b%n_points, b%n_admissible, b%n_tried, b%capacity], &
                                    [a%k_start, a%k_step, a%k_max, a%n_points, a%n_admissible, a%n_tried, a%capacity], &
                                    7_int32, name//"selection and counters")
        call assert_true(logical(a%plateau .eqv. b%plateau, kind=c_bool), name//"plateau_established")
        call assert_equal_array_int(b%cand_k_start(1:n_tried), a%cand_k_start(1:n_tried), n_tried, name//"candidate_k_start")
        call assert_equal_array_int(b%cand_n_points(1:n_tried), a%cand_n_points(1:n_tried), n_tried, &
                                    name//"candidate_n_points")
        call assert_equal_array_int(b%cand_status(1:n_tried), a%cand_status(1:n_tried), n_tried, name//"candidate_status")
        call assert_equal_array_int(b%n_bins, a%n_bins, n_cap, name//"n_bins_per_point")
        call assert_equal_array_real(b%range_low, a%range_low, n_cap, 0.0_real64, name//"R_low")
        call assert_equal_array_real(b%range_high, a%range_high, n_cap, 0.0_real64, name//"R_high")
        call assert_equal_array_real(b%ci, a%ci, 2_int32*n_studies, 0.0_real64, name//"best confidence interval")
        call assert_equal_array_int(b%trace_k_start(1:n_adm), a%trace_k_start(1:n_adm), n_adm, name//"trace_k_start")
        call assert_equal_array_int(b%trace_k_step(1:n_adm), a%trace_k_step(1:n_adm), n_adm, name//"trace_k_step")
        call assert_equal_array_int(b%trace_k_max(1:n_adm), a%trace_k_max(1:n_adm), n_adm, name//"trace_k_max")
        call assert_equal_array_int(b%trace_n_points(1:n_adm), a%trace_n_points(1:n_adm), n_adm, name//"trace_n_points")
        call assert_equal_array_real(b%trace_jsd(:, 1:n_adm), a%trace_jsd(:, 1:n_adm), n_studies*n_adm, 0.0_real64, &
                                     name//"trace_global_js_divergence")
        call assert_equal_array_real(b%trace_ci_lower(:, 1:n_adm), a%trace_ci_lower(:, 1:n_adm), n_studies*n_adm, &
                                     0.0_real64, name//"trace_ci_lower")
        call assert_equal_array_real(b%trace_ci_upper(:, 1:n_adm), a%trace_ci_upper(:, 1:n_adm), n_studies*n_adm, &
                                     0.0_real64, name//"trace_ci_upper")
        call assert_equal_array_real(b%trace_ci_width(:, 1:n_adm), a%trace_ci_width(:, 1:n_adm), n_studies*n_adm, &
                                     0.0_real64, name//"trace_ci_width")
        call assert_equal_array_real(b%trace_ci_width_rel(:, 1:n_adm), a%trace_ci_width_rel(:, 1:n_adm), &
                                     n_studies*n_adm, 0.0_real64, name//"trace_ci_width_relative")
        call assert_equal_array_real(b%trace_ci_overlap(:, 1:n_adm), a%trace_ci_overlap(:, 1:n_adm), n_studies*n_adm, &
                                     0.0_real64, name//"trace_ci_overlap")
        call assert_equal_array_real(b%trace_delta(:, 1:n_adm), a%trace_delta(:, 1:n_adm), n_studies*n_adm, 0.0_real64, &
                                     name//"trace_delta")
        call assert_equal_array_real(b%trace_delta_median(1:n_adm), a%trace_delta_median(1:n_adm), n_adm, 0.0_real64, &
                                     name//"trace_delta_median")
        call assert_equal_array_real(b%trace_delta_max(1:n_adm), a%trace_delta_max(1:n_adm), n_adm, 0.0_real64, &
                                     name//"trace_delta_max")
        call assert_equal_array_int(b%trace_n_bins(:, 1:n_adm), a%trace_n_bins(:, 1:n_adm), n_cap*n_adm, &
                                    name//"trace_selected_n_bins")
        call assert_equal_array_logical(b%trace_occ_failed(:, 1:n_adm), a%trace_occ_failed(:, 1:n_adm), n_cap*n_adm, &
                                        name//"trace_occupancy_failed")
        call assert_equal_array_int(b%trace_n_pooled(:, 1:n_adm), a%trace_n_pooled(:, 1:n_adm), n_cap*n_adm, &
                                    name//"trace_n_pooled_residuals")
        call assert_equal_array_int(b%trace_min_occ(:, 1:n_adm), a%trace_min_occ(:, 1:n_adm), n_cap*n_adm, &
                                    name//"trace_min_bin_occupancy")
        call assert_equal_array_real(b%trace_mean_occ(:, 1:n_adm), a%trace_mean_occ(:, 1:n_adm), n_cap*n_adm, 0.0_real64, &
                                     name//"trace_mean_bin_occupancy")
        call assert_equal_array_int(b%trace_max_occ(:, 1:n_adm), a%trace_max_occ(:, 1:n_adm), n_cap*n_adm, &
                                    name//"trace_max_bin_occupancy")
        call assert_equal_array_int(b%trace_sturges(:, 1:n_adm), a%trace_sturges(:, 1:n_adm), n_cap*n_adm, &
                                    name//"trace_sturges_bins")
        call assert_equal_array_int(b%trace_fd(:, 1:n_adm), a%trace_fd(:, 1:n_adm), n_cap*n_adm, name//"trace_fd_bins")
        call assert_equal_array_real(b%trace_range_low(:, 1:n_adm), a%trace_range_low(:, 1:n_adm), n_cap*n_adm, &
                                     0.0_real64, name//"trace_shared_residual_range_low")
        call assert_equal_array_real(b%trace_range_high(:, 1:n_adm), a%trace_range_high(:, 1:n_adm), n_cap*n_adm, &
                                     0.0_real64, name//"trace_shared_residual_range_high")
    end subroutine assert_adaptive_searches_identical

end module mod_test_js_comp_test_adaptive_search_fixtures

!> What the children of the `tox_data_integration_js_comp_test_fixed_k_search` suite share: helper
!| routines, the output holders of the searches and runs, and the tolerance. Copied from the
!| former single-file suite, so a helper that two suites need is kept in both fixtures modules.
module mod_test_js_comp_test_fixed_k_search_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_stone
    use tox_data_integration_js_comp_test_fixed_k_search, only: run_js_comp_test_parameter_search, &
                                                                calc_js_comp_test_candidate_bounds
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates
    use tox_data_integration_preprocessing, only: gather_pooled_neighborhood_residuals
    use tox_data_integration_js_comp_test_impl, only: METHOD_JOIN_MIN, MODE_PLATEAU_CI_OVERLAP, &
                                                      MODE_PLATEAU_EFFECT_SIZE, MODE_BIN_COUNT_OCCUPANCY, &
                                                      MAX_CANDIDATE_PAIRS
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates, &
                                                                     MODE_NEIGHBORHOOD_SIZE_LARGE, MAX_POINTS
    use tox_errors
    implicit none
    private
    public :: assert_bits_equal, assert_ci_overlap_trace_vs_previous_column, assert_fixed_k_grid, &
        assert_fixed_k_searches_equal, assert_fixed_k_searches_identical, assert_point_matches_stone, &
        assert_search_padding_zero, assert_selected_ci_matches_trace, assert_selected_is_smallest_median_width, &
        build_adaptive_search_fixture, build_adaptive_stone_fixture, build_lone_candidate_fixture, &
        fixed_k_search_outputs, run_fixed_k_constant_fixture, run_fixed_k_search, run_fixed_k_search_with_bounds, &
        stone_outputs, stone_reference_point, TOL, validate_fixed_k_bounds, GRID_2000_POINTS_FACTOR, &
        GRID_2000_MIN_POINTS, GRID_FLOOR_300, GRID_300_POINTS_FACTOR, GRID_300_MIN_POINTS

    real(real64), parameter :: TOL = 1d-12
    real(real64), parameter :: GRID_2000_POINTS_FACTOR = 6.7_real64
        !! With GRID_2000_MIN_POINTS: the two-candidate large-neighborhood grid (300, 26), (240, 33)
        !! at G = 2000 (`ceiling(6.7*sqrt(2000)) = ceiling(299.63) = 300`, `floor(2000/(0.25*300)) = 26`;
        !! `0.8*300 = 240` is the floor itself, `floor(2000/(0.25*240)) = 33`; `0.8*240 = 192 < 240` stops)
    integer(int32), parameter :: GRID_2000_MIN_POINTS = 240_int32
        !! The floor of that grid, see GRID_2000_POINTS_FACTOR
    integer(int32), parameter :: GRID_FLOOR_300 = 300_int32
        !! `grid_min_points` of the grid before the default floor became 200: at G <= 5625
        !! (`4*sqrt(G) <= 300`) it gives the single candidate `(300, floor(G/75))` the hand traces of
        !! the tests passing it were made for
    real(real64), parameter :: GRID_300_POINTS_FACTOR = 17.32_real64
        !! With GRID_300_MIN_POINTS: the two-candidate large-neighborhood grid (300, 4), (240, 5) at
        !! G = 300 (`ceiling(17.32*sqrt(300)) = ceiling(299.99) = 300`, `floor(300/(0.25*300)) = 4`;
        !! `0.8*300 = 240` is the floor itself, `floor(300/(0.25*240)) = 5`; `0.8*240 = 192 < 240`
        !! stops). Its first candidate is the first candidate of the retired `both` grid
    integer(int32), parameter :: GRID_300_MIN_POINTS = 240_int32
        !! The floor of that grid, see GRID_300_POINTS_FACTOR

    !> Test helper type: every output of determine_bin_count_stone, filled by run_stone.
    type :: stone_outputs
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        logical(c_bool) :: failed
        real(real64) :: range_low, range_high, mean_occ
    end type stone_outputs

    !> Test helper type: every output of run_js_comp_test_parameter_search, sized by run_fixed_k_search.
    type :: fixed_k_search_outputs
        integer(int32) :: n_points, n_neighbors, n_admissible
        integer(int32) :: trace_n_points(MAX_CANDIDATE_PAIRS), trace_n_neighbors(MAX_CANDIDATE_PAIRS)
        logical(c_bool) :: plateau
        real(real64) :: trace_delta_median(MAX_CANDIDATE_PAIRS), trace_delta_max(MAX_CANDIDATE_PAIRS)
        integer(int32), allocatable :: n_bins(:), trace_n_bins(:, :), trace_n_pooled(:, :), trace_min_occ(:, :)
        integer(int32), allocatable :: trace_max_occ(:, :), trace_sturges(:, :), trace_fd(:, :)
        logical(c_bool), allocatable :: trace_occ_failed(:, :)
        real(real64), allocatable :: range_low(:), range_high(:), ci(:, :), trace_jsd(:, :), trace_ci_lower(:, :)
        real(real64), allocatable :: trace_ci_upper(:, :), trace_ci_width(:, :), trace_ci_width_rel(:, :)
        real(real64), allocatable :: trace_ci_overlap(:, :)
        real(real64), allocatable :: trace_delta(:, :), trace_mean_occ(:, :), trace_range_low(:, :), trace_range_high(:, :)
    end type fixed_k_search_outputs

contains

    !> Test helper: the fixed-k search's returned CI is, exactly, the bootstrap CI it traced for the
    !| selected candidate (the one admissible trace column with the returned `n_points` and
    !| `n_neighbors`). Both are copied from the same values, so this holds on every compiler and
    !| floating-point model, unlike a comparison with hard-coded CI values.
    subroutine assert_selected_ci_matches_trace(ci, n_points, n_neighbors, trace_n_points, trace_n_neighbors, &
                                                trace_ci_lower, trace_ci_upper, n_studies, n_admissible, name)
        integer(int32), intent(in) :: n_studies
            !! Number of studies
        real(real64), intent(in) :: ci(2, n_studies)
            !! The returned best_candidate_pair_confidence_interval
        integer(int32), intent(in) :: n_points
            !! The selected candidate's n_points
        integer(int32), intent(in) :: n_neighbors
            !! The selected candidate's n_neighbors
        integer(int32), intent(in) :: trace_n_points(MAX_CANDIDATE_PAIRS)
            !! n_points of every admissible candidate, in trace order
        integer(int32), intent(in) :: trace_n_neighbors(MAX_CANDIDATE_PAIRS)
            !! n_neighbors of every admissible candidate, in trace order
        real(real64), intent(in) :: trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS)
            !! Traced lower CI bounds
        real(real64), intent(in) :: trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS)
            !! Traced upper CI bounds
        integer(int32), intent(in) :: n_admissible
            !! Number of valid trace columns
        character(len=*), intent(in) :: name
            !! Test name prefix for the messages

        integer(int32) :: i_column, selected_column, n_matches
        real(real64) :: ci_row(n_studies)

        n_matches = 0_int32
        selected_column = 0_int32
        do i_column = 1, n_admissible
            if (trace_n_points(i_column) == n_points .and. trace_n_neighbors(i_column) == n_neighbors) then
                n_matches = n_matches + 1_int32
                selected_column = i_column
            end if
        end do
        call assert_equal_int(n_matches, 1_int32, name//"the selected candidate has exactly one trace column")
        if (n_matches /= 1_int32) return
        ci_row = ci(1, :)
        call assert_equal_array_real(ci_row, trace_ci_lower(:, selected_column), n_studies, 0.0_real64, &
                                     name//"CI lower bounds are the selected candidate's traced ones")
        ci_row = ci(2, :)
        call assert_equal_array_real(ci_row, trace_ci_upper(:, selected_column), n_studies, 0.0_real64, &
                                     name//"CI upper bounds are the selected candidate's traced ones")
    end subroutine assert_selected_ci_matches_trace

    !> Test helper: the selected candidate is the admissible one with the smallest median CI width
    !| across studies (the first such one on a tie), replayed from `trace_ci_width`: the documented
    !| no-plateau fallback of the fixed-k search.
    subroutine assert_selected_is_smallest_median_width(trace_ci_width, trace_n_points, trace_n_neighbors, n_studies, &
                                                        n_admissible, n_points, n_neighbors, name)
        integer(int32), intent(in) :: n_studies
            !! Number of studies
        real(real64), intent(in) :: trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS)
            !! Traced CI widths
        integer(int32), intent(in) :: trace_n_points(MAX_CANDIDATE_PAIRS)
            !! Traced n_points
        integer(int32), intent(in) :: trace_n_neighbors(MAX_CANDIDATE_PAIRS)
            !! Traced n_neighbors
        integer(int32), intent(in) :: n_admissible
            !! Number of valid trace columns
        integer(int32), intent(in) :: n_points
            !! The selected n_points
        integer(int32), intent(in) :: n_neighbors
            !! The selected n_neighbors
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64) :: widths(n_studies), median, best_median, held
        integer(int32) :: t, i, j, best_t

        best_median = huge(1.0_real64)
        best_t = 0_int32
        do t = 1, n_admissible
            widths = trace_ci_width(:, t)
            ! Insertion sort of the few studies' widths, then the median.
            do i = 2, n_studies
                held = widths(i)
                j = i - 1_int32
                do while (j >= 1_int32)
                    if (widths(j) <= held) exit
                    widths(j + 1) = widths(j)
                    j = j - 1_int32
                end do
                widths(j + 1) = held
            end do
            if (mod(n_studies, 2_int32) == 1_int32) then
                median = widths(n_studies/2 + 1)
            else
                median = 0.5_real64*(widths(n_studies/2) + widths(n_studies/2 + 1))
            end if
            if (median < best_median) then
                best_median = median
                best_t = t
            end if
        end do
        call assert_true(best_t > 0_int32, name//"some admissible candidate")
        if (best_t == 0_int32) return
        call assert_equal_array_int([n_points, n_neighbors], [trace_n_points(best_t), trace_n_neighbors(best_t)], 2_int32, &
                                    name//"the selected candidate has the smallest median CI width")
    end subroutine assert_selected_is_smallest_median_width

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

    !> Test helper: run_js_comp_test_parameter_search on `gene_means`/`residuals` with every
    !| output allocated from calc_js_comp_test_candidate_bounds, 5 bootstraps, `METHOD_JOIN_MIN`,
    !| `min_neighbor_overlap = 0`, the effect-size plateau with thresholds 1e-300 (never reached by
    !| a nonzero change), seed 1, and unless given the two-candidate grid of GRID_300_POINTS_FACTOR
    !| (300, 4), (240, 5); the remaining optionals are forwarded.
    subroutine run_fixed_k_search(gene_means, residuals, out, ierr, min_residuals_per_bin, gamma_occupancy, &
                                  bin_count_mode, delta_abs_tolerance, delta_min_consecutive_transitions, divergence_mode, &
                                  plateau_mode, grid_points_factor, grid_min_points)
        real(real64), intent(in) :: gene_means(:, :)
            !! Mean expression of every gene in every study
        real(real64), intent(in) :: residuals(:, :, :)
            !! Signed residuals of every replicate of every gene in every study
        type(fixed_k_search_outputs), intent(out) :: out
            !! Every output of run_js_comp_test_parameter_search
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Forwarded to the search
        real(real64), intent(in), optional :: gamma_occupancy
            !! Forwarded to the search
        integer(int32), intent(in), optional :: bin_count_mode
            !! Forwarded to the search
        real(real64), intent(in), optional :: delta_abs_tolerance
            !! Forwarded to the search
        integer(int32), intent(in), optional :: delta_min_consecutive_transitions
            !! Forwarded to the search
        integer(int32), intent(in), optional :: divergence_mode
            !! Forwarded to the search (absent: the search's default)
        integer(int32), intent(in), optional :: plateau_mode
            !! Forwarded to the search; MODE_PLATEAU_EFFECT_SIZE when absent
        real(real64), intent(in), optional :: grid_points_factor
            !! Forwarded to the search and the candidate bounds; GRID_300_POINTS_FACTOR when absent
        integer(int32), intent(in), optional :: grid_min_points
            !! Forwarded to the search and the candidate bounds; GRID_300_MIN_POINTS when absent
        integer(int32) :: n_studies, n_genes, n_reps, max_points, max_neighbors, bounds_ierr, actual_plateau_mode
        integer(int32) :: actual_grid_min_points
        real(real64) :: actual_grid_points_factor

        n_genes = size(gene_means, 1, kind=int32)
        n_studies = size(gene_means, 2, kind=int32)
        n_reps = size(residuals, 1, kind=int32)
        actual_grid_points_factor = GRID_300_POINTS_FACTOR
        if (present(grid_points_factor)) actual_grid_points_factor = grid_points_factor
        actual_grid_min_points = GRID_300_MIN_POINTS
        if (present(grid_min_points)) actual_grid_min_points = grid_min_points
        call calc_js_comp_test_candidate_bounds(n_genes, max_points, max_neighbors, actual_grid_points_factor, &
                                                actual_grid_min_points, ierr=bounds_ierr)
        call assert_equal_int(get_err_code(bounds_ierr), ERR_OK, "run_fixed_k_search: bounds ierr")
        actual_plateau_mode = MODE_PLATEAU_EFFECT_SIZE
        if (present(plateau_mode)) actual_plateau_mode = plateau_mode

        allocate (out%n_bins(max_points), out%range_low(max_points), out%range_high(max_points), &
                  out%ci(2, n_studies), out%trace_jsd(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width_rel(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_delta(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_bins(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_occ_failed(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_pooled(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_min_occ(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_mean_occ(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_max_occ(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_sturges(max_points, MAX_CANDIDATE_PAIRS), out%trace_fd(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_low(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_high(max_points, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, n_genes, n_reps, gene_means, residuals, 5_int32, &
                                               METHOD_JOIN_MIN, max_points, max_neighbors, out%n_points, &
                                               out%n_neighbors, out%n_bins, out%range_low, out%range_high, out%ci, &
                                               out%plateau, out%n_admissible, out%trace_n_points, &
                                               out%trace_n_neighbors, out%trace_jsd, out%trace_ci_lower, &
                                               out%trace_ci_upper, out%trace_ci_width, out%trace_ci_width_rel, &
                                               out%trace_ci_overlap, out%trace_delta, out%trace_delta_median, &
                                               out%trace_delta_max, &
                                               out%trace_n_bins, out%trace_occ_failed, out%trace_n_pooled, &
                                               out%trace_min_occ, out%trace_mean_occ, out%trace_max_occ, &
                                               out%trace_sturges, out%trace_fd, out%trace_range_low, &
                                               out%trace_range_high, ierr=ierr, &
                                               min_residuals_per_bin=min_residuals_per_bin, &
                                               min_neighbor_overlap=0.0_real64, plateau_mode=actual_plateau_mode, &
                                               delta_median_threshold=1.0e-300_real64, &
                                               delta_max_threshold=1.0e-300_real64, gamma_occupancy=gamma_occupancy, &
                                               grid_points_factor=actual_grid_points_factor, &
                                               grid_min_points=actual_grid_min_points, random_seed=1_int32, &
                                               bin_count_mode=bin_count_mode, delta_abs_tolerance=delta_abs_tolerance, &
                                               delta_min_consecutive_transitions=delta_min_consecutive_transitions, &
                                               divergence_mode=divergence_mode)
    end subroutine run_fixed_k_search

    !> Test helper: two fixed-k searches returned the same selection, the same final bin counts and
    !| ranges, the same confidence interval and the same traces, every meaningful row
    !| `1:trace_n_points(t)` of every per-point trace compared exactly.
    subroutine assert_fixed_k_searches_equal(name, a, b)
        character(len=*), intent(in) :: name
            !! Message prefix
        type(fixed_k_search_outputs), intent(in) :: a
            !! The first search's outputs
        type(fixed_k_search_outputs), intent(in) :: b
            !! The second search's outputs
        integer(int32) :: t, n_pts, n_studies

        n_studies = size(a%ci, 2, kind=int32)
        call assert_equal_array_int([b%n_points, b%n_neighbors, b%n_admissible], [a%n_points, a%n_neighbors, a%n_admissible], &
                                    3_int32, name//"selection and counter")
        call assert_true(logical(a%plateau .eqv. b%plateau, kind=c_bool), name//"plateau_established")
        call assert_equal_array_int(b%n_bins(1:a%n_points), a%n_bins(1:a%n_points), a%n_points, name//"n_bins_per_point")
        call assert_equal_array_real(b%range_low(1:a%n_points), a%range_low(1:a%n_points), a%n_points, 0.0_real64, &
                                     name//"R_low")
        call assert_equal_array_real(b%range_high(1:a%n_points), a%range_high(1:a%n_points), a%n_points, 0.0_real64, &
                                     name//"R_high")
        call assert_equal_array_real(b%ci, a%ci, 2_int32*n_studies, 0.0_real64, name//"best confidence interval")
        call assert_equal_array_int(b%trace_n_points(1:a%n_admissible), a%trace_n_points(1:a%n_admissible), &
                                    a%n_admissible, name//"trace_n_points")
        call assert_equal_array_int(b%trace_n_neighbors(1:a%n_admissible), a%trace_n_neighbors(1:a%n_admissible), &
                                    a%n_admissible, name//"trace_n_neighbors")
        call assert_equal_array_real(b%trace_jsd(:, 1:a%n_admissible), a%trace_jsd(:, 1:a%n_admissible), &
                                     n_studies*a%n_admissible, 0.0_real64, name//"trace_global_js_divergence")
        call assert_equal_array_real(b%trace_ci_lower(:, 1:a%n_admissible), a%trace_ci_lower(:, 1:a%n_admissible), &
                                     n_studies*a%n_admissible, 0.0_real64, name//"trace_ci_lower")
        do t = 1, a%n_admissible
            n_pts = a%trace_n_points(t)
            call assert_equal_array_int(b%trace_n_bins(1:n_pts, t), a%trace_n_bins(1:n_pts, t), n_pts, &
                                        name//"trace_selected_n_bins")
            call assert_equal_array_logical(b%trace_occ_failed(1:n_pts, t), a%trace_occ_failed(1:n_pts, t), n_pts, &
                                            name//"trace_occupancy_failed")
            call assert_equal_array_int(b%trace_n_pooled(1:n_pts, t), a%trace_n_pooled(1:n_pts, t), n_pts, &
                                        name//"trace_n_pooled_residuals")
            call assert_equal_array_int(b%trace_min_occ(1:n_pts, t), a%trace_min_occ(1:n_pts, t), n_pts, &
                                        name//"trace_min_bin_occupancy")
            call assert_equal_array_real(b%trace_mean_occ(1:n_pts, t), a%trace_mean_occ(1:n_pts, t), n_pts, 0.0_real64, &
                                         name//"trace_mean_bin_occupancy")
            call assert_equal_array_int(b%trace_max_occ(1:n_pts, t), a%trace_max_occ(1:n_pts, t), n_pts, &
                                        name//"trace_max_bin_occupancy")
            call assert_equal_array_int(b%trace_sturges(1:n_pts, t), a%trace_sturges(1:n_pts, t), n_pts, &
                                        name//"trace_sturges_bins")
            call assert_equal_array_int(b%trace_fd(1:n_pts, t), a%trace_fd(1:n_pts, t), n_pts, name//"trace_fd_bins")
            call assert_equal_array_real(b%trace_range_low(1:n_pts, t), a%trace_range_low(1:n_pts, t), n_pts, &
                                         0.0_real64, name//"trace_shared_residual_range_low")
            call assert_equal_array_real(b%trace_range_high(1:n_pts, t), a%trace_range_high(1:n_pts, t), n_pts, &
                                         0.0_real64, name//"trace_shared_residual_range_high")
        end do
    end subroutine assert_fixed_k_searches_equal

    !> Test helper: run_js_comp_test_parameter_search on the 300-gene fixture above with the given
    !| bounds, every output allocated from those bounds exactly as a caller who trusted them would.
    !| The grid options are forwarded (absent: the search's defaults).
    subroutine run_fixed_k_search_with_bounds(max_n_points_candidate, max_n_neighbors_candidate, ierr, n_admissible, &
                                              grid_points_factor, grid_min_points)
        integer(int32), intent(in) :: max_n_points_candidate
            !! Passed as the search's `max_n_points_candidate`, and the extent of every output it sizes
        integer(int32), intent(in) :: max_n_neighbors_candidate
            !! Passed as the search's `max_n_neighbors_candidate`
        integer(int32), intent(out) :: ierr
            !! The search's error code
        integer(int32), intent(out) :: n_admissible
            !! The search's `n_admissible_evaluated`
        real(real64), intent(in), optional :: grid_points_factor
            !! Forwarded to the search
        integer(int32), intent(in), optional :: grid_min_points
            !! Forwarded to the search
        integer(int32), parameter :: n_studies = 2, n_genes = 300, n_reps = 3
        real(real64) :: gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies)
        type(fixed_k_search_outputs) :: out
        integer(int32) :: i_gene, i_study

        do i_study = 1, n_studies
            do i_gene = 1, n_genes
                gene_means(i_gene, i_study) = real(i_gene, real64)
                residuals(:, i_gene, i_study) = [-0.5_real64, 0.0_real64, 0.5_real64]
            end do
        end do

        allocate (out%n_bins(max_n_points_candidate), out%range_low(max_n_points_candidate), &
                  out%range_high(max_n_points_candidate), out%ci(2, n_studies), &
                  out%trace_jsd(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width_rel(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_delta(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_bins(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_occ_failed(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_pooled(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_min_occ(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_mean_occ(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_max_occ(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_sturges(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_fd(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_low(max_n_points_candidate, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_high(max_n_points_candidate, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, n_genes, n_reps, gene_means, residuals, 5_int32, &
                                               METHOD_JOIN_MIN, max_n_points_candidate, max_n_neighbors_candidate, &
                                               out%n_points, out%n_neighbors, out%n_bins, out%range_low, &
                                               out%range_high, out%ci, out%plateau, out%n_admissible, &
                                               out%trace_n_points, out%trace_n_neighbors, out%trace_jsd, &
                                               out%trace_ci_lower, out%trace_ci_upper, out%trace_ci_width, &
                                               out%trace_ci_width_rel, out%trace_ci_overlap, out%trace_delta, &
                                               out%trace_delta_median, &
                                               out%trace_delta_max, out%trace_n_bins, out%trace_occ_failed, &
                                               out%trace_n_pooled, out%trace_min_occ, out%trace_mean_occ, &
                                               out%trace_max_occ, out%trace_sturges, out%trace_fd, &
                                               out%trace_range_low, out%trace_range_high, ierr=ierr, &
                                               min_neighbor_overlap=0.0_real64, plateau_mode=MODE_PLATEAU_CI_OVERLAP, &
                                               random_seed=1_int32, grid_points_factor=grid_points_factor, &
                                               grid_min_points=grid_min_points)
        n_admissible = out%n_admissible
    end subroutine run_fixed_k_search_with_bounds

    !> Test helper: run_js_comp_test_parameter_search for `n_genes` genes (1 study, 1 replicate,
    !| constant data) with the given bounds and grid options and every output sized by the bounds.
    !| Made cheap: 1 bootstrap, the occupancy bin-count search and `min_residuals_per_bin =
    !| huge(1)`, so gate 2 rejects every candidate and no bootstrap runs. An undersized bound
    !| returns before any work.
    subroutine validate_fixed_k_bounds(n_genes, max_n_points_candidate, max_n_neighbors_candidate, grid_points_factor, &
                                       grid_min_points, ierr, n_admissible)
        integer(int32), intent(in) :: n_genes
            !! Number of genes of the single study
        integer(int32), intent(in) :: max_n_points_candidate
            !! Passed as the search's `max_n_points_candidate`, and the extent of every output it sizes
        integer(int32), intent(in) :: max_n_neighbors_candidate
            !! Passed as the search's `max_n_neighbors_candidate`
        real(real64), intent(in) :: grid_points_factor
            !! Passed to the search
        integer(int32), intent(in) :: grid_min_points
            !! Passed to the search
        integer(int32), intent(out) :: ierr
            !! The search's error code
        integer(int32), intent(out) :: n_admissible
            !! The search's `n_admissible_evaluated`
        real(real64), allocatable :: gene_means(:, :), residuals(:, :, :)
        type(fixed_k_search_outputs) :: out
        integer(int32) :: n_points_alloc

        n_points_alloc = max(1_int32, max_n_points_candidate)
        allocate (gene_means(n_genes, 1), residuals(1, n_genes, 1))
        gene_means = 1.0_real64
        residuals = 0.0_real64
        allocate (out%n_bins(n_points_alloc), out%range_low(n_points_alloc), out%range_high(n_points_alloc), &
                  out%ci(2, 1), out%trace_jsd(1, MAX_CANDIDATE_PAIRS), out%trace_ci_lower(1, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_upper(1, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width(1, MAX_CANDIDATE_PAIRS), out%trace_ci_width_rel(1, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_overlap(1, MAX_CANDIDATE_PAIRS), out%trace_delta(1, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_bins(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_occ_failed(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_pooled(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_min_occ(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_mean_occ(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_max_occ(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_sturges(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_fd(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_low(n_points_alloc, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_high(n_points_alloc, MAX_CANDIDATE_PAIRS))
        out%n_admissible = -1_int32

        call run_js_comp_test_parameter_search(1_int32, n_genes, 1_int32, gene_means, residuals, 1_int32, &
                                               METHOD_JOIN_MIN, max_n_points_candidate, max_n_neighbors_candidate, &
                                               out%n_points, out%n_neighbors, out%n_bins, out%range_low, &
                                               out%range_high, out%ci, out%plateau, out%n_admissible, &
                                               out%trace_n_points, out%trace_n_neighbors, out%trace_jsd, &
                                               out%trace_ci_lower, out%trace_ci_upper, out%trace_ci_width, &
                                               out%trace_ci_width_rel, out%trace_ci_overlap, out%trace_delta, &
                                               out%trace_delta_median, &
                                               out%trace_delta_max, out%trace_n_bins, out%trace_occ_failed, &
                                               out%trace_n_pooled, out%trace_min_occ, out%trace_mean_occ, &
                                               out%trace_max_occ, out%trace_sturges, out%trace_fd, &
                                               out%trace_range_low, out%trace_range_high, ierr=ierr, &
                                               min_residuals_per_bin=huge(1_int32), bin_count_mode=MODE_BIN_COUNT_OCCUPANCY, &
                                               grid_points_factor=grid_points_factor, grid_min_points=grid_min_points)
        n_admissible = out%n_admissible
    end subroutine validate_fixed_k_bounds

    !> Test helper: the lone-candidate fixture, 100 genes, 2 studies, 3 replicates, means 1..100 and
    !| residuals `[-0.5, 0, 0.5]` in both studies. With `max_n_genes_all_studies = 100`,
    !| `grid_points_factor = GRID_300_POINTS_FACTOR` (run_fixed_k_search's) and `grid_min_points =
    !| GRID_FLOOR_300` (passed by the tests using it; `ceiling(17.32*10) = 174` clamps up to 300,
    !| also the floor) the fixed-k grid is the single candidate (300, `floor(100/75) = 1`); this
    !| helper asserts that through generate_js_comp_test_candidates, so the tests using it really
    !| have one candidate.
    subroutine build_lone_candidate_fixture(name, gene_means, residuals)
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64), intent(out) :: gene_means(100, 2)
            !! Fixture mean expression
        real(real64), intent(out) :: residuals(3, 100, 2)
            !! Fixture residuals
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, i_gene

        call generate_js_comp_test_candidates(100_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              GRID_300_POINTS_FACTOR, GRID_FLOOR_300)
        call assert_equal_int(n_candidates, 1_int32, name//"the grid has exactly one candidate")
        call assert_equal_array_int(candidates(:, 1), [300_int32, 1_int32], 2_int32, name//"the lone candidate is (300, 1)")

        do i_gene = 1, 100
            gene_means(i_gene, :) = real(i_gene, real64)
            residuals(:, i_gene, 1) = [-0.5_real64, 0.0_real64, 0.5_real64]
            residuals(:, i_gene, 2) = [-0.5_real64, 0.0_real64, 0.5_real64]
        end do
    end subroutine build_lone_candidate_fixture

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

    !> Test helper: run_js_comp_test_parameter_search on the constant fixture above, every output
    !| allocated from calc_js_comp_test_candidate_bounds, 10 bootstraps, METHOD_JOIN_MIN, both gates
    !| relaxed (`min_residuals_per_bin = 0`, `min_neighbor_overlap = 0`), seed 1; `plateau_mode`,
    !| `neighborhood_size_mode` and the grid options are forwarded as given, so an absent one leaves
    !| the search's default.
    subroutine run_fixed_k_constant_fixture(out, ierr, plateau_mode, neighborhood_size_mode, grid_points_factor, &
                                            grid_min_points)
        type(fixed_k_search_outputs), intent(out) :: out
            !! Every output of run_js_comp_test_parameter_search
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure
        integer(int32), intent(in), optional :: plateau_mode
            !! Forwarded to the search
        integer(int32), intent(in), optional :: neighborhood_size_mode
            !! Forwarded to the search
        real(real64), intent(in), optional :: grid_points_factor
            !! Forwarded to the search and the candidate bounds
        integer(int32), intent(in), optional :: grid_min_points
            !! Forwarded to the search and the candidate bounds
        integer(int32), parameter :: n_studies = 2, n_genes = 10000, n_reps = 3
        real(real64), allocatable :: gene_means(:, :), residuals(:, :, :)
        integer(int32) :: max_points, max_neighbors, bounds_ierr

        allocate (gene_means(n_genes, n_studies), residuals(n_reps, n_genes, n_studies))
        gene_means = 5.0_real64
        residuals = 0.0_real64
        call calc_js_comp_test_candidate_bounds(n_genes, max_points, max_neighbors, grid_points_factor=grid_points_factor, &
                                                grid_min_points=grid_min_points, ierr=bounds_ierr)
        call assert_equal_int(get_err_code(bounds_ierr), ERR_OK, "run_fixed_k_constant_fixture: bounds ierr")

        allocate (out%n_bins(max_points), out%range_low(max_points), out%range_high(max_points), &
                  out%ci(2, n_studies), out%trace_jsd(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_lower(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_upper(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_width_rel(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_ci_overlap(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_delta(n_studies, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_bins(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_occ_failed(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_n_pooled(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_min_occ(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_mean_occ(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_max_occ(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_sturges(max_points, MAX_CANDIDATE_PAIRS), out%trace_fd(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_low(max_points, MAX_CANDIDATE_PAIRS), &
                  out%trace_range_high(max_points, MAX_CANDIDATE_PAIRS))

        call run_js_comp_test_parameter_search(n_studies, n_genes, n_reps, gene_means, residuals, 10_int32, &
                                               METHOD_JOIN_MIN, max_points, max_neighbors, out%n_points, &
                                               out%n_neighbors, out%n_bins, out%range_low, out%range_high, out%ci, &
                                               out%plateau, out%n_admissible, out%trace_n_points, &
                                               out%trace_n_neighbors, out%trace_jsd, out%trace_ci_lower, &
                                               out%trace_ci_upper, out%trace_ci_width, out%trace_ci_width_rel, &
                                               out%trace_ci_overlap, out%trace_delta, out%trace_delta_median, &
                                               out%trace_delta_max, &
                                               out%trace_n_bins, out%trace_occ_failed, out%trace_n_pooled, &
                                               out%trace_min_occ, out%trace_mean_occ, out%trace_max_occ, &
                                               out%trace_sturges, out%trace_fd, out%trace_range_low, &
                                               out%trace_range_high, ierr=ierr, min_residuals_per_bin=0_int32, &
                                               min_neighbor_overlap=0.0_real64, plateau_mode=plateau_mode, &
                                               neighborhood_size_mode=neighborhood_size_mode, random_seed=1_int32, &
                                               grid_points_factor=grid_points_factor, grid_min_points=grid_min_points)
    end subroutine run_fixed_k_constant_fixture

    !> Test helper: two fixed-k searches agree on every output exactly -- the selection, the final
    !| per-point arrays and interval, and every column `1:n_admissible_evaluated` of every trace,
    !| all rows (the rows beyond a candidate's points are written as padding).
    subroutine assert_fixed_k_searches_identical(name, a, b)
        character(len=*), intent(in) :: name
            !! Message prefix
        type(fixed_k_search_outputs), intent(in) :: a
            !! The first search's outputs
        type(fixed_k_search_outputs), intent(in) :: b
            !! The second search's outputs
        integer(int32) :: n_studies, n_cap, n_adm

        n_studies = size(a%ci, 2, kind=int32)
        n_cap = size(a%n_bins, kind=int32)
        n_adm = a%n_admissible
        call assert_equal_array_int([b%n_points, b%n_neighbors, b%n_admissible], [a%n_points, a%n_neighbors, a%n_admissible], &
                                    3_int32, name//"selection and counter")
        call assert_true(logical(a%plateau .eqv. b%plateau, kind=c_bool), name//"plateau_established")
        call assert_equal_array_int(b%n_bins, a%n_bins, n_cap, name//"n_bins_per_point")
        call assert_equal_array_real(b%range_low, a%range_low, n_cap, 0.0_real64, name//"R_low")
        call assert_equal_array_real(b%range_high, a%range_high, n_cap, 0.0_real64, name//"R_high")
        call assert_equal_array_real(b%ci, a%ci, 2_int32*n_studies, 0.0_real64, name//"best confidence interval")
        call assert_equal_array_int(b%trace_n_points(1:n_adm), a%trace_n_points(1:n_adm), n_adm, name//"trace_n_points")
        call assert_equal_array_int(b%trace_n_neighbors(1:n_adm), a%trace_n_neighbors(1:n_adm), n_adm, &
                                    name//"trace_n_neighbors")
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
    end subroutine assert_fixed_k_searches_identical

    !> Test helper: generate_js_comp_test_candidates for `n_genes` in `mode` (absent: the default)
    !| returns exactly `expected` (`[n_points, n_neighbors]` columns).
    subroutine assert_fixed_k_grid(name, n_genes, expected, mode)
        character(len=*), intent(in) :: name
            !! Message prefix
        integer(int32), intent(in) :: n_genes
            !! `max_n_genes_all_studies`
        integer(int32), intent(in) :: expected(:, :)
            !! Expected candidate pairs, one column each
        integer(int32), intent(in), optional :: mode
            !! Forwarded as `neighborhood_size_mode`
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, n_expected, actual_mode

        n_expected = size(expected, 2, kind=int32)
        actual_mode = MODE_NEIGHBORHOOD_SIZE_LARGE
        if (present(mode)) actual_mode = mode
        call generate_js_comp_test_candidates(n_genes, candidates, n_candidates, actual_mode, &
                                              4.0_real64, 200_int32)
        call assert_equal_int(n_candidates, n_expected, name//"number of candidates")
        if (n_candidates == n_expected) &
            call assert_equal_array_int(candidates(:, 1:n_expected), expected, 2_int32*n_expected, name//"candidates", &
                                        n_rows=2_int32)
    end subroutine assert_fixed_k_grid

end module mod_test_js_comp_test_fixed_k_search_fixtures

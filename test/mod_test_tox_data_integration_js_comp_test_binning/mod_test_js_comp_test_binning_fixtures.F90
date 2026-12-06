!> What the children of the `tox_data_integration_js_comp_test_binning` suite share: helper
!| routines, the output holders of the searches and runs, and the tolerance. Copied from the
!| former single-file suite, so a helper that two suites need is kept in both fixtures modules.
module mod_test_js_comp_test_binning_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
    use tox_data_integration
    use tox_data_integration_js_comp_test, only: determine_bin_count_stone, run_js_comp_test
    use tox_data_integration_js_comp_test_binning_impl, only: determine_bin_count_occupancy_exhaustive
    use tox_data_integration_preprocessing, only: gather_pooled_neighborhood_residuals
    use tox_data_integration_js_comp_test_impl, only: MODE_BIN_COUNT_STONE_SIZE_WEIGHTED, MODE_BIN_COUNT_STONE_POOLED, &
                                                      MAX_N_BINS
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_errors
    implicit none
    private
    public :: assert_block_ordered_like, assert_point_matches_stone, brute_force_stone_argmin, &
        build_run_js_comp_test_golden_fixture, exhaustive_occupancy_sorted, lcg_values, logistic_fixture, &
        loo_stone_score, run_golden_with_mode, run_stone, stone_outputs, stone_reference_point, stone_test_bin, &
        theorem2_score, TOL

    real(real64), parameter :: TOL = 1d-12

    !> Test helper type: every output of determine_bin_count_stone, filled by run_stone.
    type :: stone_outputs
        integer(int32) :: n_bins, n_pooled, min_occ, max_occ, sturges, fd, ierr
        logical(c_bool) :: failed
        real(real64) :: range_low, range_high, mean_occ
    end type stone_outputs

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

    !> Test helper: call determine_bin_count_stone with every knob explicit and collect its outputs.
    subroutine run_stone(values, labels, n_studies, mode, m_min, m_max, floor, lower_q, upper_q, out)
        real(real64), intent(in) :: values(:)
            !! Pooled residuals
        integer(int32), intent(in) :: labels(:)
            !! Study of each residual
        integer(int32), intent(in) :: n_studies
            !! Number of studies
        integer(int32), intent(in) :: mode
            !! bin_count_mode
        integer(int32), intent(in) :: m_min
            !! Smallest bin count tested
        integer(int32), intent(in) :: m_max
            !! Largest bin count tested
        integer(int32), intent(in) :: floor
            !! min_residuals_per_bin
        real(real64), intent(in) :: lower_q
            !! lower_residual_range_quantile
        real(real64), intent(in) :: upper_q
            !! upper_residual_range_quantile
        type(stone_outputs), intent(out) :: out
            !! Every output

        call determine_bin_count_stone(values, size(values, kind=int32), labels, n_studies, 1_int32, 1_int32, &
                                       out%n_bins, out%failed, out%range_low, out%range_high, out%n_pooled, &
                                       out%min_occ, out%mean_occ, out%max_occ, out%sturges, out%fd, &
                                       bin_count_mode=mode, m_min=m_min, m_max=m_max, min_residuals_per_bin=floor, &
                                       lower_residual_range_quantile=lower_q, upper_residual_range_quantile=upper_q, &
                                       ierr=out%ierr)
    end subroutine run_stone

    !> Test helper: the bin of `x` under the pipeline's clamp-then-bin rule.
    pure integer(int32) function stone_test_bin(x, range_low, range_high, m) result(bin_idx)
        real(real64), intent(in) :: x
            !! Value
        real(real64), intent(in) :: range_low
            !! Lower range end
        real(real64), intent(in) :: range_high
            !! Upper range end
        integer(int32), intent(in) :: m
            !! Number of bins

        real(real64) :: width

        width = (range_high - range_low)/real(m, real64)
        bin_idx = min(m, int((max(range_low, min(x, range_high)) - range_low)/width) + 1_int32)
    end function stone_test_bin

    !> Test helper: Stone's score by its brute-force leave-one-out definition,
    !| `J = integral(fhat^2) - (2/n) * sum_i fhat_(-i)(X_i)`, for `values` all inside the range.
    pure real(real64) function loo_stone_score(values, range_low, range_high, m) result(score)
        real(real64), intent(in) :: values(:)
            !! Sample, all inside [range_low, range_high]
        real(real64), intent(in) :: range_low
            !! Lower range end
        real(real64), intent(in) :: range_high
            !! Upper range end
        integer(int32), intent(in) :: m
            !! Number of bins

        integer(int32) :: bins(size(values)), i, k, n, same
        real(real64) :: h, integral, loo_sum

        n = size(values, kind=int32)
        h = (range_high - range_low)/real(m, real64)
        do i = 1, n
            bins(i) = stone_test_bin(values(i), range_low, range_high, m)
        end do
        integral = 0.0_real64
        do k = 1, m
            integral = integral + h*(real(count(bins == k), real64)/(real(n, real64)*h))**2
        end do
        loo_sum = 0.0_real64
        do i = 1, n
            same = count(bins == bins(i)) - 1_int32
            loo_sum = loo_sum + real(same, real64)/(real(n - 1_int32, real64)*h)
        end do
        score = integral - 2.0_real64/real(n, real64)*loo_sum
    end function loo_stone_score

    !> Test helper: Theorem 2 in the lecture notes' own form,
    !| `J = 2/(h(n-1)) - (n+1)/(h(n-1)) * sum_j (c_j/n)^2`.
    pure real(real64) function theorem2_score(counts, n, range_width) result(score)
        integer(int32), intent(in) :: counts(:)
            !! Count per bin
        integer(int32), intent(in) :: n
            !! Number of values
        real(real64), intent(in) :: range_width
            !! R_high - R_low

        real(real64) :: h

        h = range_width/real(size(counts), real64)
        score = 2.0_real64/(h*real(n - 1_int32, real64)) - real(n + 1_int32, real64)/(h*real(n - 1_int32, real64))* &
                sum((real(counts, real64)/real(n, real64))**2)
    end function theorem2_score

    !> Test helper: argmin of the brute-force leave-one-out score combined per `mode`, over
    !| `[m_min, m_max]`, with every value inside `[range_low, range_high]` and no floor; per-study
    !| modes skip a study with fewer than 2 values. Ties go to the smaller bin count.
    function brute_force_stone_argmin(values, labels, n_studies, mode, range_low, range_high, m_min, m_max) &
            result(best_m)
        real(real64), intent(in) :: values(:)
            !! Pooled values
        integer(int32), intent(in) :: labels(:)
            !! Study of each value
        integer(int32), intent(in) :: n_studies
            !! Number of studies
        integer(int32), intent(in) :: mode
            !! bin_count_mode
        real(real64), intent(in) :: range_low
            !! Lower range end
        real(real64), intent(in) :: range_high
            !! Upper range end
        integer(int32), intent(in) :: m_min
            !! Smallest bin count
        integer(int32), intent(in) :: m_max
            !! Largest bin count
        integer(int32) :: best_m

        integer(int32) :: m, k, n_k
        real(real64) :: score, best_score

        best_m = -1_int32
        best_score = huge(1.0_real64)
        do m = m_min, m_max
            if (mode == MODE_BIN_COUNT_STONE_POOLED) then
                score = loo_stone_score(values, range_low, range_high, m)
            else
                score = 0.0_real64
                do k = 1, n_studies
                    n_k = count(labels == k)
                    if (n_k < 2_int32) cycle
                    if (mode == MODE_BIN_COUNT_STONE_SIZE_WEIGHTED) then
                        score = score + real(n_k, real64)*loo_stone_score(pack(values, labels == k), range_low, &
                                                                          range_high, m)
                    else
                        score = score + loo_stone_score(pack(values, labels == k), range_low, range_high, m)
                    end if
                end do
            end if
            if (score < best_score) then
                best_score = score
                best_m = m
            end if
        end do
    end function brute_force_stone_argmin

    !> Test helper: `n` deterministic pseudo-random values in `[low, high)` from a linear
    !| congruential generator, so fixtures need no RNG state.
    subroutine lcg_values(seed, low, high, values)
        integer(int64), intent(in) :: seed
            !! Seed
        real(real64), intent(in) :: low
            !! Lower end
        real(real64), intent(in) :: high
            !! Upper end
        real(real64), intent(out) :: values(:)
            !! Generated values

        integer(int64), parameter :: lcg_mod = 2147483647_int64, lcg_mul = 48271_int64
        integer(int64) :: state
        integer(int32) :: i

        state = mod(seed, lcg_mod - 1_int64) + 1_int64
        do i = 1, size(values)
            state = mod(lcg_mul*state, lcg_mod)
            values(i) = low + (high - low)*real(state, real64)/real(lcg_mod, real64)
        end do
    end subroutine lcg_values

    !> Test helper: the logistic-quantile fixture `log(u/(1-u))` at `u = (i - 0.5)/1000`, a
    !| heavy-tailed, symmetric bell. With the default 5 %/95 % range, 50 values lie below and 50
    !| above it. Python reference (Theorem 2 on the inside values, `m` in [3, 120]): the
    !| inside-only argmin is m = 8; scoring the clamped histogram instead picks m = 120.
    subroutine logistic_fixture(values, labels)
        real(real64), intent(out) :: values(1000)
            !! Values
        integer(int32), intent(out) :: labels(1000)
            !! All study 1

        integer(int32) :: i
        real(real64) :: u

        do i = 1, 1000
            u = (real(i, real64) - 0.5_real64)/1000.0_real64
            values(i) = log(u/(1.0_real64 - u))
        end do
        labels = 1_int32
    end subroutine logistic_fixture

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

    !> Test helper: the pool order of `values(perm(first:last))` must equal that of `values(ref(first:last))`
    !| value by value (NaN matching NaN), and `perm(first:last)` must hold exactly the indices in
    !| `expected_members`.
    subroutine assert_block_ordered_like(name, values, perm, ref, first, last, expected_members)
        character(len=*), intent(in) :: name
            !! Message prefix
        real(real64), intent(in) :: values(:)
            !! The pooled values
        integer(int32), intent(in) :: perm(:)
            !! The grouped permutation under test
        integer(int32), intent(in) :: ref(:)
            !! The reference permutation, one sort per block
        integer(int32), intent(in) :: first
            !! First position of the block
        integer(int32), intent(in) :: last
            !! Last position of the block (first - 1 for an empty block)
        integer(int32), intent(in) :: expected_members(:)
            !! The indices the block must hold, in any order
        integer(int32) :: i_pos, n_block
        real(real64) :: got, expected

        n_block = last - first + 1_int32
        call assert_equal_int(n_block, size(expected_members, kind=int32), name//"block size")
        do i_pos = first, last
            got = values(perm(i_pos))
            expected = values(ref(i_pos))
            call assert_true(logical((ieee_is_nan(got) .and. ieee_is_nan(expected)) .or. got == expected, kind=c_bool), &
                             name//"value order equals the per-block sort")
            call assert_true(logical(any(expected_members == perm(i_pos)), kind=c_bool), name//"index belongs to the block")
            call assert_equal_int(count(perm(first:last) == perm(i_pos)), 1_int32, name//"index placed once")
        end do
    end subroutine assert_block_ordered_like

    !> Test helper: run_js_comp_test on the golden fixture (3 points, 4 neighbors, m in [2, 12]),
    !| `bin_count_mode` passed only when given. Returns the outputs needed by the Stone tests.
    subroutine run_golden_with_mode(neighborhood_indices, n_bins, failed, range_low, range_high, n_pooled, min_occ, &
                                    mean_occ, max_occ, sturges, fd, pmfs, counts, js, weights, global_jsd, p_values, &
                                    p_values_observed, ierr, min_residuals_per_bin, n_permutations, gamma_occupancy, &
                                    bin_count_mode)
        integer(int32), intent(out) :: neighborhood_indices(4, 3, 3)
            !! Pass A gene indices
        integer(int32), intent(out) :: n_bins(3)
            !! Per-point bin counts
        logical(c_bool), intent(out) :: failed(3)
            !! Per-point occupancy_failed flags
        real(real64), intent(out) :: range_low(3)
            !! Per-point R_low
        real(real64), intent(out) :: range_high(3)
            !! Per-point R_high
        integer(int32), intent(out) :: n_pooled(3)
            !! Per-point pooled residual counts
        integer(int32), intent(out) :: min_occ(3)
            !! Per-point minimum occupancy
        real(real64), intent(out) :: mean_occ(3)
            !! Per-point mean occupancy
        integer(int32), intent(out) :: max_occ(3)
            !! Per-point maximum occupancy
        integer(int32), intent(out) :: sturges(3)
            !! Per-point Sturges diagnostic
        integer(int32), intent(out) :: fd(3)
            !! Per-point Freedman-Diaconis diagnostic
        real(real64), intent(out) :: pmfs(3, MAX_N_BINS, 3)
            !! Per-point, per-study pmfs
        integer(int32), intent(out) :: counts(3, MAX_N_BINS, 3)
            !! Per-point, per-study counts
        real(real64), intent(out) :: js(3, 3)
            !! Per-point JSDs
        real(real64), intent(out) :: weights(3, 3)
            !! Per-point weights
        real(real64), intent(out) :: global_jsd(3)
            !! Global JSD per study
        real(real64), intent(out) :: p_values(3)
            !! Permutation p-values
        real(real64), intent(out) :: p_values_observed(3)
            !! Permutation p-values against the observed consensus
        integer(int32), intent(out) :: ierr
            !! Error code
        integer(int32), intent(in) :: min_residuals_per_bin
            !! Forwarded to run_js_comp_test
        integer(int32), intent(in) :: n_permutations
            !! Forwarded to run_js_comp_test
        real(real64), intent(in), optional :: gamma_occupancy
            !! Forwarded to run_js_comp_test
        integer(int32), intent(in), optional :: bin_count_mode
            !! Forwarded to run_js_comp_test
        real(real64) :: gene_means(10, 3), residuals(4, 10, 3), x_star(3), mean_pmf(3, MAX_N_BINS)
        integer(int32) :: gene_means_perms(10, 3), ranges(2, 3, 3), included(3, 3), mean_pmf_counts(3, MAX_N_BINS)
        integer(int32) :: mean_included(3), max_n_bins

        call build_run_js_comp_test_golden_fixture(gene_means, gene_means_perms, residuals, x_star)
        call run_js_comp_test(3_int32, 10_int32, 4_int32, 3_int32, 4_int32, gene_means, residuals, &
                              x_star, neighborhood_indices, ranges, n_bins, range_low, range_high, max_n_bins, failed, &
                              n_pooled, min_occ, mean_occ, max_occ, sturges, fd, pmfs, counts, included, mean_pmf, &
                              mean_pmf_counts, mean_included, js, weights, global_jsd, p_values, p_values_observed, &
                              ierr=ierr, n_permutations=n_permutations, random_seed=7_int32, m_min=2_int32, &
                              m_max=12_int32, min_residuals_per_bin=min_residuals_per_bin, gamma_occupancy=gamma_occupancy, &
                              bin_count_mode=bin_count_mode)
    end subroutine run_golden_with_mode

    !> Runs `determine_bin_count_occupancy_exhaustive` on residuals it sorts first, like the
    !| removed generated wrapper did, so the tests keep passing unsorted residuals.
    subroutine exhaustive_occupancy_sorted(residuals, n_residuals, n_pooled, r_low, r_high, selected_n_bins, &
                                           occupancy_failed, min_occ, mean_occ, max_occ, m_min, m_max, &
                                           min_residuals_per_bin)
        integer(int32), intent(in) :: n_residuals
            !! Number of pooled residuals
        real(real64), intent(in) :: residuals(n_residuals)
            !! Pooled residuals, NaN allowed
        integer(int32), intent(in) :: n_pooled
            !! Count of non-NaN residuals
        real(real64), intent(in) :: r_low
            !! Lower end of the shared range
        real(real64), intent(in) :: r_high
            !! Upper end of the shared range
        integer(int32), intent(out) :: selected_n_bins
            !! Selected bin count
        logical(c_bool), intent(out) :: occupancy_failed
            !! No admissible bin count
        integer(int32), intent(out) :: min_occ
            !! Minimum bin count at the selection
        real(real64), intent(out) :: mean_occ
            !! Mean bin count at the selection
        integer(int32), intent(out) :: max_occ
            !! Maximum bin count at the selection
        integer(int32), intent(in), optional :: m_min
            !! Smallest bin count tested
        integer(int32), intent(in), optional :: m_max
            !! Largest bin count tested
        integer(int32), intent(in), optional :: min_residuals_per_bin
            !! Minimum residuals per bin
        integer(int32) :: perm(n_residuals)

        call init_perm(perm)
        call sort_array_heapsort(residuals, perm)
        call determine_bin_count_occupancy_exhaustive(residuals, perm, n_residuals, n_pooled, r_low, r_high, &
                                                      selected_n_bins, occupancy_failed, min_occ, mean_occ, max_occ, &
                                                      m_min, m_max, min_residuals_per_bin)
    end subroutine exhaustive_occupancy_sorted

end module mod_test_js_comp_test_binning_fixtures

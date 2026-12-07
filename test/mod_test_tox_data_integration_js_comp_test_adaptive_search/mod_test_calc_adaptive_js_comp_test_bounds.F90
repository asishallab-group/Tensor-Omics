!> The `calc_adaptive_js_comp_test_bounds` cases of the `tox_data_integration_js_comp_test_adaptive_search` suite.
module mod_test_calc_adaptive_js_comp_test_bounds
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use tox_data_integration
    use tox_data_integration_js_comp_test_adaptive_search, only: calc_adaptive_js_comp_test_bounds
    use tox_data_integration_js_comp_test_adaptive_search_impl, only: generate_adaptive_js_comp_test_candidates
    use tox_data_integration_js_comp_test_impl, only: MAX_CANDIDATE_PAIRS
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: GAMMA
    use tox_data_integration_js_comp_test_adaptive_search_impl, only: ADAPTIVE_GAMMA, ADAPTIVE_K_START_MIN_ABS, &
                                                                      ADAPTIVE_K_STEP_FRACTION, ADAPTIVE_K_MAX_FACTOR
    use tox_errors
    use mod_test_js_comp_test_adaptive_search_fixtures, only: adaptive_residual_column, assert_adaptive_points, &
                                                              run_adaptive_construction
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_calc_adaptive_js_comp_test_bounds

contains

    !> Get array of all available tests.
    function get_all_tests_calc_adaptive_js_comp_test_bounds() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_adaptive_bounds_matches_generator_last_k_start", &
                                  test_adaptive_bounds_matches_generator_last_k_start)
        all_tests(2) = test_case("test_adaptive_bounds_validation", test_adaptive_bounds_validation)
        all_tests(3) = test_case("test_adaptive_constants_preclude_dead_clamps", &
                                  test_adaptive_constants_preclude_dead_clamps)
        all_tests(4) = test_case("test_adaptive_bounds_rejects_unrepresentable_k_start", &
                                  test_adaptive_bounds_rejects_unrepresentable_k_start)
        all_tests(5) = test_case("test_adaptive_x_star_chain_stops_on_k_max", &
                                  test_adaptive_x_star_chain_stops_on_k_max)
        all_tests(6) = test_case("test_adaptive_bounds_rejects_pool_beyond_int32", &
                                  test_adaptive_bounds_rejects_pool_beyond_int32)
    end function get_all_tests_calc_adaptive_js_comp_test_bounds

    !> Issue #217 (D5): the capacity producer uses the generator's last `k_start`, through both
    !| branches of its `min(N, ceiling(2*N/k_start_last) + 1)`. Hand-derived:
    !| - `G=2000, S=2`: `k_start_last=10` (D1), `ceil(8000/10)+1 = 801 < 4000` -> 801
    !| - `G=20000, S=3`: `k_start_last=42` (D4, capped), `ceil(120000/42)+1 = 2858+1 = 2859` -> 2859
    !| - `G=1, S=1`: `k_start_last=10`, `ceil(2/10)+1 = 2 > N=1` -> clamped to `N = 1`
    subroutine test_adaptive_bounds_matches_generator_last_k_start()
        integer(int32) :: candidates(3, MAX_CANDIDATE_PAIRS), n_candidates, max_n_points_candidate, ierr

        call generate_adaptive_js_comp_test_candidates(2000_int32, 2_int32, candidates, n_candidates)
        call calc_adaptive_js_comp_test_bounds(2000_int32, 2_int32, max_n_points_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_adaptive_bounds_matches_generator_last_k_start: ierr should be OK")
        call assert_equal_int(max_n_points_candidate, 801_int32, &
                              "test_adaptive_bounds_matches_generator_last_k_start: G=2000,S=2 gives 801")
        call assert_equal_int(max_n_points_candidate, (2_int32*4000_int32 + candidates(1, n_candidates) - 1_int32)/ &
                              candidates(1, n_candidates) + 1_int32, &
                              "test_adaptive_bounds_matches_generator_last_k_start: formula on generator's last k_start")

        call generate_adaptive_js_comp_test_candidates(20000_int32, 3_int32, candidates, n_candidates)
        call calc_adaptive_js_comp_test_bounds(20000_int32, 3_int32, max_n_points_candidate, ierr)
        call assert_equal_int(candidates(1, n_candidates), 42_int32, &
                              "test_adaptive_bounds_matches_generator_last_k_start: capped last k_start 42")
        call assert_equal_int(max_n_points_candidate, 2859_int32, &
                              "test_adaptive_bounds_matches_generator_last_k_start: G=20000,S=3 gives 2859")

        call calc_adaptive_js_comp_test_bounds(1_int32, 1_int32, max_n_points_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_adaptive_bounds_matches_generator_last_k_start: clamp case ierr OK")
        call assert_equal_int(max_n_points_candidate, 1_int32, &
                              "test_adaptive_bounds_matches_generator_last_k_start: clamped to N=1")
    end subroutine test_adaptive_bounds_matches_generator_last_k_start

    !> Issue #217 (D6b): the capacity producer's generated wrapper rejects a non-positive gene
    !| count (argument 1) and a non-positive study count (argument 2).
    subroutine test_adaptive_bounds_validation()
        integer(int32) :: max_n_points_candidate, ierr

        call calc_adaptive_js_comp_test_bounds(0_int32, 2_int32, max_n_points_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_adaptive_bounds_validation: max_n_genes_all_studies=0 rejected", arg_pos=1_int32)
        call calc_adaptive_js_comp_test_bounds(2000_int32, 0_int32, max_n_points_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_adaptive_bounds_validation: n_studies=0 rejected", arg_pos=2_int32)
    end subroutine test_adaptive_bounds_validation

    !> Issue #217: the constant conditions that let the adaptive candidate sequence do without a
    !| duplicate skip and without clamping `k_step`/`k_max`. For every `k_start >= floor_k >= 10`:
    !| - `(1 - ADAPTIVE_GAMMA) * ADAPTIVE_K_START_MIN_ABS >= 1`: one decay step lowers the real
    !|   value by at least 1, so consecutive floors differ (no repeated candidate)
    !| - `ADAPTIVE_K_STEP_FRACTION * ADAPTIVE_K_START_MIN_ABS > 0`: `ceiling` of a positive value
    !|   is at least 1, so `k_step >= 1`
    !| - `ADAPTIVE_K_MAX_FACTOR >= 1`: `k_max >= k_start`
    !| A retuning that breaks one of them fails here instead of silently changing the sequence.
    subroutine test_adaptive_constants_preclude_dead_clamps()
        call assert_true((1.0_real64 - ADAPTIVE_GAMMA)*real(ADAPTIVE_K_START_MIN_ABS, real64) >= 1.0_real64, &
                         "test_adaptive_constants_preclude_dead_clamps: (1-gamma)*k_start_min >= 1")
        call assert_true(ADAPTIVE_K_STEP_FRACTION*real(ADAPTIVE_K_START_MIN_ABS, real64) > 0.0_real64, &
                         "test_adaptive_constants_preclude_dead_clamps: k_step fraction * k_start_min > 0")
        call assert_true(ADAPTIVE_K_MAX_FACTOR >= 1.0_real64, &
                         "test_adaptive_constants_preclude_dead_clamps: k_max factor >= 1")
    end subroutine test_adaptive_constants_preclude_dead_clamps

    !> Issue #217: the producer enforces the generator's representability bound
    !| `k_start_1 <= huge(1_int32)/4 = 536870911` (hand-derived cases):
    !| - `G = S = huge(1_int32)`: `N ~ 4.6e18` (fits int64) -> rejected, by the pool bound
    !|   `N <= huge(1_int32)` (`test_adaptive_bounds_rejects_pool_beyond_int32`), which now fires
    !|   before the `k_start_1` bound, so the `ceiling(0.02*N)` branch of that bound is unreachable
    !| - exact boundary on the `2*S` floor, `G = 1`: `S = 268435456` gives `k_start_1 = 2*S =
    !|   536870912` -> rejected; `S = 268435455` gives `536870910` -> accepted, a single candidate,
    !|   capacity `min(N, ceiling(2*N/k_start_1) + 1) = min(268435455, 1 + 1) = 2`
    !| - `G = huge(1_int32)`, `S = 1`: `k_start_1 = ceiling(0.02*2147483647) = 42949673` -> accepted
    !| Rejections carry no argument position (0): the bound is joint in both arguments.
    subroutine test_adaptive_bounds_rejects_unrepresentable_k_start()
        integer(int32) :: max_n_points_candidate, ierr

        call calc_adaptive_js_comp_test_bounds(huge(1_int32), huge(1_int32), max_n_points_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_adaptive_bounds_rejects_unrepresentable_k_start: G=S=huge rejected", arg_pos=0_int32)

        call calc_adaptive_js_comp_test_bounds(1_int32, 268435456_int32, max_n_points_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_adaptive_bounds_rejects_unrepresentable_k_start: 2*S one past the bound rejected", &
                        arg_pos=0_int32)

        call calc_adaptive_js_comp_test_bounds(1_int32, 268435455_int32, max_n_points_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_adaptive_bounds_rejects_unrepresentable_k_start: 2*S at the bound accepted")
        call assert_equal_int(max_n_points_candidate, 2_int32, &
                              "test_adaptive_bounds_rejects_unrepresentable_k_start: capacity at the bound is 2")

        call calc_adaptive_js_comp_test_bounds(huge(1_int32), 1_int32, max_n_points_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_adaptive_bounds_rejects_unrepresentable_k_start: G=huge, S=1 accepted")
    end subroutine test_adaptive_bounds_rejects_unrepresentable_k_start

    !> Issue #217 (C6), the reference-point chain, every neighborhood stopping on K_MAX. One study,
    !| means [2, 0, 6, 1.25, 3, 1] sort to p1..p6 = 0, 1, 1.25, 2, 3, 6; every residual magnitude
    !| 1, so every round leaves S = 1 (relative change 0). k_start=1, k_step=1, k_max=2, all
    !| optionals at their defaults (factor 1).
    !| - x*=0 (p1): the only side is p2 -> [1,2], MAD of [0,1] = 0.5, target 1 + 0.5 = 1.5.
    !|   First mean >= 1.5 after p2 is p4 (2); p3 (1.25) is nearer (0.25 < 0.5) -> seed p3.
    !| - x*=1.25: p2 (d 0.25) beats p4 (d 0.75) -> [2,3], MAD 0.125, target 1.375 -> p4 is the
    !|   first position after p3, seed p4.
    !| - x*=2: p3 (d 0.75) beats p5 (d 1) -> [3,4], MAD 0.375, target 2.375 -> seed p5.
    !| - x*=3: p4 (d 1) beats p6 (d 3) -> [4,5], MAD 0.5, target 3.5 -> seed p6.
    !| - x*=6: only p5 -> [5,6], MAD 1.5; p6 is the largest mean, so the chain ends.
    subroutine test_adaptive_x_star_chain_stops_on_k_max()
        integer(int32), parameter :: n_genes = 6
        real(real64) :: gene_means(n_genes, 1), residuals(10, n_genes, 1)
        real(real64) :: x_star(n_genes), dispersion(n_genes), mads(n_genes)
        integer(int32) :: ranges(2, n_genes), n_per_point(1, n_genes), stops(n_genes)
        integer(int32) :: n_points, max_nn, status, i_gene

        gene_means(:, 1) = [2.0_real64, 0.0_real64, 6.0_real64, 1.25_real64, 3.0_real64, 1.0_real64]
        do i_gene = 1, n_genes
            residuals(:, i_gene, 1) = adaptive_residual_column(1.0_real64, 10_int32)
        end do

        call run_adaptive_construction(gene_means, residuals, 1_int32, 1_int32, 2_int32, n_points, x_star, ranges, &
                                       n_per_point, stops, dispersion, mads, max_nn, status)
        call assert_equal_int(status, ERR_OK, "test_adaptive_x_star_chain_stops_on_k_max: status")
        call assert_equal_int(max_nn, 2_int32, "test_adaptive_x_star_chain_stops_on_k_max: max_n_neighbors")
        call assert_adaptive_points("test_adaptive_x_star_chain_stops_on_k_max", n_points, x_star, ranges, &
                                    n_per_point, stops, dispersion, mads, &
                                    [0.0_real64, 1.25_real64, 2.0_real64, 3.0_real64, 6.0_real64], &
                                    reshape([1, 2, 2, 3, 3, 4, 4, 5, 5, 6], [2, 5]), &
                                    reshape([2, 2, 2, 2, 2], [1, 5]), [(STAT_ADAPTIVE_STOP_K_MAX, i_gene=1, 5)], &
                                    [(1.0_real64, i_gene=1, 5)], &
                                    [0.5_real64, 0.125_real64, 0.375_real64, 0.5_real64, 1.5_real64])
    end subroutine test_adaptive_x_star_chain_stops_on_k_max

    !> The pool size `N = max_n_genes_all_studies * n_studies` is formed in 64 bits, but every
    !| per-point array extent derived from it is 32-bit, so a pool beyond `huge(1_int32)` is
    !| rejected even though `k_start_1 = ceiling(0.02*N)` is far below its own bound there:
    !| - `G = S = 50000`: `N = 2.5e9 > 2147483647` -> rejected, no argument position (0), since
    !|   the bound is joint in both arguments (without the check this pair was accepted)
    !| - `G = 46341`, `S = 46341`: `N = 2147488281`, one pair past the limit -> rejected
    !| - `G = 46340`, `S = 46340`: `N = 2147395600 < 2147483647` -> accepted, capacity within `[1, N]`
    !| - `G = 2000`, `S = 2`: normal size -> accepted (control)
    !| The products are written as `int(.., int64)` so the test itself cannot overflow.
    subroutine test_adaptive_bounds_rejects_pool_beyond_int32()
        integer(int32) :: max_n_points_candidate, ierr

        call calc_adaptive_js_comp_test_bounds(50000_int32, 50000_int32, max_n_points_candidate, ierr)
        call assert_true(int(50000_int32, int64)*int(50000_int32, int64) > int(huge(1_int32), int64), &
                         "test_adaptive_bounds_rejects_pool_beyond_int32: fixture pool really exceeds int32")
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_adaptive_bounds_rejects_pool_beyond_int32: G=S=50000 rejected", arg_pos=0_int32)

        call calc_adaptive_js_comp_test_bounds(46341_int32, 46341_int32, max_n_points_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_adaptive_bounds_rejects_pool_beyond_int32: G=S=46341 one past the limit rejected", &
                        arg_pos=0_int32)

        call calc_adaptive_js_comp_test_bounds(46340_int32, 46340_int32, max_n_points_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_adaptive_bounds_rejects_pool_beyond_int32: G=S=46340 within the limit accepted")
        call assert_true(max_n_points_candidate >= 1_int32, &
                         "test_adaptive_bounds_rejects_pool_beyond_int32: G=S=46340 capacity is positive")

        call calc_adaptive_js_comp_test_bounds(2000_int32, 2_int32, max_n_points_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_adaptive_bounds_rejects_pool_beyond_int32: normal size accepted")
        call assert_equal_int(max_n_points_candidate, 801_int32, &
                              "test_adaptive_bounds_rejects_pool_beyond_int32: normal size capacity 801")
    end subroutine test_adaptive_bounds_rejects_pool_beyond_int32

end module mod_test_calc_adaptive_js_comp_test_bounds

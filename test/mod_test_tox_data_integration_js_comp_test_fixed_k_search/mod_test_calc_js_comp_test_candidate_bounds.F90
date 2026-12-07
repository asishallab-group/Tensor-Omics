!> The `calc_js_comp_test_candidate_bounds` cases of the `tox_data_integration_js_comp_test_fixed_k_search` suite.
module mod_test_calc_js_comp_test_candidate_bounds
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use tox_data_integration
    use tox_data_integration_js_comp_test_fixed_k_search, only: calc_js_comp_test_candidate_bounds
    use tox_data_integration_js_comp_test_impl, only: MAX_CANDIDATE_PAIRS
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates, &
                                                                     MAX_POINT_CANDIDATES, GAMMA, &
                                                                     N_POINTS_LOW_FRACTION, &
                                                                     calc_fixed_k_n_points_range, &
                                                                     MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                                                     MODE_NEIGHBORHOOD_SIZE_SMALL, MAX_POINTS, &
                                                                     fixed_k_n_neighbors_bound
    use tox_errors
    use mod_test_js_comp_test_fixed_k_search_fixtures, only: assert_fixed_k_grid, assert_fixed_k_searches_identical, &
                                                             fixed_k_search_outputs, run_fixed_k_constant_fixture, &
                                                             GRID_2000_POINTS_FACTOR, GRID_2000_MIN_POINTS
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_calc_js_comp_test_candidate_bounds

contains

    !> Get array of all available tests.
    function get_all_tests_calc_js_comp_test_candidate_bounds() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(12))
        all_tests(1) = test_case("test_generate_js_comp_test_candidates_collapses_at_2500", &
                                  test_generate_js_comp_test_candidates_collapses_at_2500)
        all_tests(2) = test_case("test_generate_js_comp_test_candidates_has_two_distinct_at_2501", &
                                  test_generate_js_comp_test_candidates_has_two_distinct_at_2501)
        all_tests(3) = test_case("test_candidate_bounds_rejects_nonpositive_genes", &
                                  test_candidate_bounds_rejects_nonpositive_genes)
        all_tests(4) = test_case("test_fixed_k_grid_point_candidates_bound", test_fixed_k_grid_point_candidates_bound)
        all_tests(5) = test_case("test_calc_fixed_k_n_points_range", test_calc_fixed_k_n_points_range)
        all_tests(6) = test_case("test_fixed_k_grid_neighborhood_size_modes_2000", &
                                  test_fixed_k_grid_neighborhood_size_modes_2000)
        all_tests(7) = test_case("test_fixed_k_grid_neighborhood_size_modes_26097", &
                                  test_fixed_k_grid_neighborhood_size_modes_26097)
        all_tests(8) = test_case("test_fixed_k_grid_options_by_hand", test_fixed_k_grid_options_by_hand)
        all_tests(9) = test_case("test_fixed_k_grid_options_defaults", test_fixed_k_grid_options_defaults)
        all_tests(10) = test_case("test_fixed_k_grid_caps_n_neighbors_at_gene_count", &
                                  test_fixed_k_grid_caps_n_neighbors_at_gene_count)
        all_tests(11) = test_case("test_fixed_k_grid_longest_grid_200000", test_fixed_k_grid_longest_grid_200000)
        all_tests(12) = test_case("test_fixed_k_grid_huge_points_factor_capped", &
                                  test_fixed_k_grid_huge_points_factor_capped)
    end function get_all_tests_calc_js_comp_test_candidate_bounds

    !> The small-G candidate-grid collapse of the default grid, bracketed at its exact threshold:
    !| with `max_n_genes_all_studies=2500`, `n_points_high = clamp(ceil(4*sqrt(2500)), 200, 1500) =
    !| 200` (`4*50 = 200` exactly) and `n_points_low = max(200, ceil(0.2*200)) = 200`; one GAMMA step
    !| gives `160 < 200`, and the coarsest candidate already is the floor, so the floor clamp adds
    !| nothing: the single candidate `(200, floor(2500/(0.25*200)) = 50)`.
    subroutine test_generate_js_comp_test_candidates_collapses_at_2500()
        character(len=*), parameter :: name = "test_generate_js_comp_test_candidates_collapses_at_2500: "
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, ierr

        call generate_js_comp_test_candidates(2500_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              4.0_real64, 200_int32)

        call assert_equal_int(n_candidates, 1_int32, name//"a single candidate")
        call assert_equal_array_int(candidates(:, 1), [200_int32, 50_int32], 2_int32, name//"(200, 50)")
    end subroutine test_generate_js_comp_test_candidates_collapses_at_2500

    !> The other side of the bracket: with `max_n_genes_all_studies=2501`,
    !| `n_points_high = ceil(4*sqrt(2501)) = ceil(200.04) = 201` and `n_points_low = 200`. The first
    !| candidate is `(201, floor(2501/(0.25*201)) = floor(49.77) = 49)`; one GAMMA step gives
    !| `160.8 < 200`, and since the coarsest candidate (201) is not the floor, the floor clamp adds
    !| `(200, floor(2501/(0.25*200)) = floor(50.02) = 50)` as the last candidate: two distinct
    !| `n_points` values.
    subroutine test_generate_js_comp_test_candidates_has_two_distinct_at_2501()
        character(len=*), parameter :: name = "test_generate_js_comp_test_candidates_has_two_distinct_at_2501: "
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates

        call generate_js_comp_test_candidates(2501_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              4.0_real64, 200_int32)

        call assert_equal_int(n_candidates, 2_int32, name//"two candidates")
        call assert_equal_array_int(candidates(:, 1:2), [201_int32, 49_int32, 200_int32, 50_int32], 4_int32, &
                                    name//"(201, 49) then the floor (200, 50)", n_rows=2_int32)
    end subroutine test_generate_js_comp_test_candidates_has_two_distinct_at_2501

    !> The candidate-grid producer's generated wrapper backs the documented `DM_MIN(1_int32)` on
    !| `max_n_genes_all_studies` (argument 1): zero and a negative gene count are both rejected
    !| with that position, and the smallest valid count `G=1` is accepted.
    subroutine test_candidate_bounds_rejects_nonpositive_genes()
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, ierr

        call calc_js_comp_test_candidate_bounds(0_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_candidate_bounds_rejects_nonpositive_genes: G=0 rejected", arg_pos=1_int32)
        call calc_js_comp_test_candidate_bounds(-5_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_candidate_bounds_rejects_nonpositive_genes: G=-5 rejected", arg_pos=1_int32)
        call calc_js_comp_test_candidate_bounds(1_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr=ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_candidate_bounds_rejects_nonpositive_genes: G=1 accepted")
    end subroutine test_candidate_bounds_rejects_nonpositive_genes

    !> MAX_POINT_CANDIDATES, the loop bound of the fixed-k grid's GAMMA decay, is 8 (the value the
    !| grid has always used, so no grid changes) and is exactly the most decayed values the decay can
    !| keep: `GAMMA**7 = 0.2097 >= N_POINTS_LOW_FRACTION = 0.2`, so an eighth value can still lie at or
    !| above `n_points_low = ceiling(0.2 * n_points_high)`, while `GAMMA**8 = 0.1678 < 0.2`, so a ninth
    !| never does and the bound never cuts the grid short. With the floor candidate the grid then
    !| holds at most 9 candidates, within MAX_CANDIDATE_PAIRS. A retuning of GAMMA or
    !| N_POINTS_LOW_FRACTION that breaks one of these fails here.
    subroutine test_fixed_k_grid_point_candidates_bound()
        character(*), parameter :: name = "test_fixed_k_grid_point_candidates_bound: "

        call assert_equal_int(MAX_POINT_CANDIDATES, 8_int32, name//"the value 8")
        call assert_true(GAMMA**(MAX_POINT_CANDIDATES - 1_int32) >= N_POINTS_LOW_FRACTION, &
                         name//"an eighth decayed value can still be kept")
        call assert_true(GAMMA**MAX_POINT_CANDIDATES < N_POINTS_LOW_FRACTION, name//"a ninth never is")
        call assert_true(MAX_POINT_CANDIDATES + 1_int32 <= MAX_CANDIDATE_PAIRS, &
                         name//"decayed values plus the floor fit MAX_CANDIDATE_PAIRS")
    end subroutine test_fixed_k_grid_point_candidates_bound

    !> calc_fixed_k_n_points_range, the one place of the fixed-k grid's n_points_high/n_points_low
    !| formula, at the default options (`grid_points_factor = 4`, `grid_min_points = 200`): G = 1 and
    !| G = 2000 (`ceiling(4*sqrt(G))` = 4 and 179) are clamped up to the floor 200; G = 2500 lands
    !| on it exactly (`4*50`); G = 10000 gives 400 unclamped; G = 140625 lands on MAX_POINTS = 1500
    !| exactly (`4*375`) and G = 200000 (1789) is clamped down to it.
    !| `n_points_low = max(200, ceiling(0.2*n_points_high))` is 200 up to `n_points_high = 1000`
    !| and 300 at 1500. The bounds producer's `max_n_points_candidate` is `n_points_high`, and its
    !| `max_n_neighbors_candidate` is `min(G, max(1, floor(G/(0.25*n_points_low))))` (the cap at G does
    !| not bind at a floor of 200 or more): 1 (`floor(1/50) = 0`),
    !| 40, 50, 200, `floor(140625/75) = 1875` and `floor(200000/75) = 2666`.
    subroutine test_calc_fixed_k_n_points_range()
        character(len=*), parameter :: name = "test_calc_fixed_k_n_points_range: "
        integer(int32), parameter :: n_cases = 6
        real(real64), parameter :: DEFAULT_GRID_POINTS_FACTOR = 4.0_real64
            !! The documented default of `grid_points_factor`
        integer(int32), parameter :: DEFAULT_GRID_MIN_POINTS = 200_int32
            !! The documented default of `grid_min_points`
        integer(int32), parameter :: gene_counts(n_cases) = [1_int32, 2000_int32, 2500_int32, 10000_int32, &
                                                             140625_int32, 200000_int32]
        integer(int32), parameter :: expected_high(n_cases) = [200_int32, 200_int32, 200_int32, 400_int32, &
                                                               1500_int32, 1500_int32]
        integer(int32), parameter :: expected_low(n_cases) = [200_int32, 200_int32, 200_int32, 200_int32, &
                                                              300_int32, 300_int32]
        integer(int32), parameter :: expected_neighbors(n_cases) = [1_int32, 40_int32, 50_int32, 200_int32, &
                                                                    1875_int32, 2666_int32]
        integer(int32) :: i_case, n_points_high, n_points_low, bound_n_points, bound_n_neighbors, ierr
        character(len=16) :: genes_text

        do i_case = 1, n_cases
            write (genes_text, '(i0)') gene_counts(i_case)
            call calc_fixed_k_n_points_range(gene_counts(i_case), DEFAULT_GRID_POINTS_FACTOR, DEFAULT_GRID_MIN_POINTS, &
                                             n_points_high, n_points_low)
            call assert_equal_int(n_points_high, expected_high(i_case), name//"n_points_high, G="//trim(genes_text))
            call assert_equal_int(n_points_low, expected_low(i_case), name//"n_points_low, G="//trim(genes_text))
            call calc_js_comp_test_candidate_bounds(gene_counts(i_case), bound_n_points, bound_n_neighbors, ierr=ierr)
            call assert_err(ierr, ERR_OK, name//"bounds ierr, G="//trim(genes_text))
            call assert_equal_int(bound_n_points, n_points_high, name//"bounds producer agrees, G="//trim(genes_text))
            call assert_equal_int(bound_n_neighbors, expected_neighbors(i_case), &
                                  name//"neighbors bound, G="//trim(genes_text))
            call assert_equal_int(fixed_k_n_neighbors_bound(gene_counts(i_case), n_points_low), expected_neighbors(i_case), &
                                  name//"fixed_k_n_neighbors_bound, G="//trim(genes_text))
        end do
    end subroutine test_calc_fixed_k_n_points_range

    !> G = 2000: `n_points_high = clamp(ceiling(4*sqrt(2000)) = ceiling(178.89) = 179, 200, 1500) =
    !| 200`, `n_points_low = max(200, ceiling(0.2*200) = 40) = 200`, and `200*0.8 = 160 < 200` ends
    !| the grid after one `n_points`, which already is the floor (no floor candidate added). Large:
    !| `floor(2000/(0.25*200)) = 40`; small: `floor(2000/(0.5*200)) = 20`. So large [(200, 40)],
    !| small [(200, 20)] (the single pair of test_adaptive_candidates_small_n_does_not_collapse),
    !| and the default is large.
    subroutine test_fixed_k_grid_neighborhood_size_modes_2000()
        character(len=*), parameter :: name = "test_fixed_k_grid_neighborhood_size_modes_2000: "

        call assert_fixed_k_grid(name//"large: ", 2000_int32, reshape([200_int32, 40_int32], [2, 1]), &
                                 MODE_NEIGHBORHOOD_SIZE_LARGE)
        call assert_fixed_k_grid(name//"small: ", 2000_int32, reshape([200_int32, 20_int32], [2, 1]), &
                                 MODE_NEIGHBORHOOD_SIZE_SMALL)
        call assert_fixed_k_grid(name//"default: ", 2000_int32, reshape([200_int32, 40_int32], [2, 1]))
    end subroutine test_fixed_k_grid_neighborhood_size_modes_2000

    !> G = 26097 (Kidney-sized): `4*sqrt(26097) = 646.18`, so `n_points_high = 647`,
    !| `n_points_low = max(200, ceiling(0.2*647) = ceiling(129.4) = 130) = 200`. The real
    !| `n_points_high` decays 647, 517.6, 414.08, 331.264, 265.0112, 212.00896, then 169.6 < 200
    !| stops: `n_points` = nint = 647, 518, 414, 331, 265, 212; the coarsest (212) is not the floor,
    !| so the floor 200 is added. Large, `floor(4*26097/h) = floor(104388/h)`: 104388/647 = 161.34 ->
    !| 161, /517.6 = 201.68 -> 201, /414.08 = 252.10 -> 252, /331.264 = 315.12 -> 315,
    !| /265.0112 = 393.90 -> 393, /212.00896 = 492.37 -> 492, floor /200 = 521.94 -> 521. Small,
    !| `floor(52194/h)`: 80.67 -> 80, 100.84 -> 100, 126.05 -> 126, 157.56 -> 157, 196.95 -> 196,
    !| 246.19 -> 246, floor /200 = 260.97 -> 260. Both grow smoothly; the default is large.
    subroutine test_fixed_k_grid_neighborhood_size_modes_26097()
        character(len=*), parameter :: name = "test_fixed_k_grid_neighborhood_size_modes_26097: "
        integer(int32), parameter :: large(2, 7) = reshape([647, 161, 518, 201, 414, 252, 331, 315, 265, 393, &
                                                            212, 492, 200, 521], [2, 7])
        integer(int32), parameter :: small(2, 7) = reshape([647, 80, 518, 100, 414, 126, 331, 157, 265, 196, &
                                                            212, 246, 200, 260], [2, 7])

        call assert_fixed_k_grid(name//"large: ", 26097_int32, large, MODE_NEIGHBORHOOD_SIZE_LARGE)
        call assert_fixed_k_grid(name//"small: ", 26097_int32, small, MODE_NEIGHBORHOOD_SIZE_SMALL)
        call assert_fixed_k_grid(name//"default: ", 26097_int32, large)
    end subroutine test_fixed_k_grid_neighborhood_size_modes_26097

    ! ---------------------------------------------------------------------------------------------
    ! Grid options of the fixed-k grid, the pairwise divergence for two studies, and the defaults
    ! of the options added or changed with them.
    ! ---------------------------------------------------------------------------------------------

    !> The fixed-k grid with non-default `grid_points_factor`/`grid_min_points`, by hand.
    !| - G = 2000, factor 10, floor 150: `n_points_high = ceiling(10*sqrt(2000)) = ceiling(447.21) =
    !|   448`, `n_points_low = max(150, ceiling(0.2*448) = 90) = 150`. GAMMA decay of the real value:
    !|   448 -> (448, `floor(2000/(0.25*448)) = floor(17.86) = 17`); 358.4 -> (358, `floor(22.32) =
    !|   22`); 286.72 -> (287, `floor(27.90) = 27`); 229.376 -> (229, `floor(34.88) = 34`);
    !|   183.5008 -> (184, `floor(43.59) = 43`); 146.80 < 150 stops. The coarsest (184) is not the
    !|   floor, so the floor clamp adds (150, `floor(2000/(0.25*150)) = floor(53.33) = 53`) as the
    !|   last candidate. Bounds: 448 points and `fixed_k_n_neighbors_bound = 53` neighbors.
    !| - G = 2000, factor 6.7, floor 240 (GRID_2000_*): `ceiling(299.63) = 300`, `n_points_low = 240`;
    !|   (300, 26), then 240 -> (240, `floor(2000/60) = 33`), then 192 < 240 stops. The coarsest
    !|   candidate already is the floor, so nothing is added. Bounds: 300 and 33. This case hits the
    !|   floor only because `300*0.8` rounds to exactly 240.0 in double precision; were it
    !|   239.99999999999997, the decay would stop and the floor clamp would add the same (240, 33),
    !|   so it cannot tell whether the duplicate check works.
    !| - G = 2000, factor 10.48, floor 240 (the duplicate check without a rounding coincidence):
    !|   `ceiling(10.48*sqrt(2000)) = ceiling(468.68) = 469`, `n_points_low = max(240, ceiling(93.8)) =
    !|   240`; 469 -> (469, `floor(2000/117.25) = floor(17.06) = 17`); 375.2 -> (375, `floor(21.32) =
    !|   21`); 300.16 -> (300, `floor(26.65) = 26`); 240.128 -> (240, `floor(33.32) = 33`): clearly
    !|   above the floor, yet it rounds to it; 192.10 < 240 stops. The coarsest candidate is then
    !|   the floor, and the duplicate check keeps the floor clamp from adding (240, 33) a second
    !|   time: four candidates, not five.
    !| The wrapper of calc_js_comp_test_candidate_bounds rejects `grid_points_factor <= 0`
    !| (position 4) and `grid_min_points` outside `[1, MAX_POINTS]` (position 5).
    subroutine test_fixed_k_grid_options_by_hand()
        character(len=*), parameter :: name = "test_fixed_k_grid_options_by_hand: "
        real(real64), parameter :: WIDE_POINTS_FACTOR = 10.0_real64
        integer(int32), parameter :: LOW_MIN_POINTS = 150_int32
        integer(int32), parameter :: expected_wide(2, 6) = reshape([448, 17, 358, 22, 287, 27, 229, 34, 184, 43, 150, 53], &
                                                                  [2, 6])
        integer(int32), parameter :: expected_2000(2, 2) = reshape([300, 26, 240, 33], [2, 2])
        real(real64), parameter :: ROUNDS_TO_FLOOR_FACTOR = 10.48_real64
        integer(int32), parameter :: expected_rounds_to_floor(2, 4) = reshape([469, 17, 375, 21, 300, 26, 240, 33], [2, 4])
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, ierr, n_points_high, n_points_low
        integer(int32) :: bound_points, bound_neighbors

        call calc_fixed_k_n_points_range(2000_int32, WIDE_POINTS_FACTOR, LOW_MIN_POINTS, n_points_high, n_points_low)
        call assert_equal_array_int([n_points_high, n_points_low], [448_int32, 150_int32], 2_int32, &
                                    name//"factor 10, floor 150: range")
        call generate_js_comp_test_candidates(2000_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              WIDE_POINTS_FACTOR, LOW_MIN_POINTS)
        call assert_equal_int(n_candidates, 6_int32, name//"factor 10, floor 150: five decayed candidates and the floor")
        if (n_candidates == 6_int32) &
            call assert_equal_array_int(candidates(:, 1:6), expected_wide, 12_int32, &
                                        name//"factor 10, floor 150: candidates, the floor added last", n_rows=2_int32)
        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, WIDE_POINTS_FACTOR, &
                                                LOW_MIN_POINTS, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), bound_points, bound_neighbors], [ERR_OK, 448_int32, 53_int32], &
                                    3_int32, name//"factor 10, floor 150: bounds")

        call calc_fixed_k_n_points_range(2000_int32, GRID_2000_POINTS_FACTOR, GRID_2000_MIN_POINTS, n_points_high, &
                                         n_points_low)
        call assert_equal_array_int([n_points_high, n_points_low], [300_int32, 240_int32], 2_int32, &
                                    name//"factor 6.7, floor 240: range")
        call generate_js_comp_test_candidates(2000_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              GRID_2000_POINTS_FACTOR, GRID_2000_MIN_POINTS)
        call assert_equal_int(n_candidates, 2_int32, name//"factor 6.7, floor 240: the floor is not added twice")
        if (n_candidates == 2_int32) &
            call assert_equal_array_int(candidates(:, 1:2), expected_2000, 4_int32, &
                                        name//"factor 6.7, floor 240: candidates", n_rows=2_int32)
        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, GRID_2000_POINTS_FACTOR, &
                                                GRID_2000_MIN_POINTS, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), bound_points, bound_neighbors], [ERR_OK, 300_int32, 33_int32], &
                                    3_int32, name//"factor 6.7, floor 240: bounds")

        call calc_fixed_k_n_points_range(2000_int32, ROUNDS_TO_FLOOR_FACTOR, GRID_2000_MIN_POINTS, n_points_high, &
                                         n_points_low)
        call assert_equal_array_int([n_points_high, n_points_low], [469_int32, 240_int32], 2_int32, &
                                    name//"factor 10.48, floor 240: range")
        call generate_js_comp_test_candidates(2000_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              ROUNDS_TO_FLOOR_FACTOR, GRID_2000_MIN_POINTS)
        call assert_equal_int(n_candidates, 4_int32, &
                              name//"factor 10.48, floor 240: 240.128 rounds to the floor, which is not added twice")
        if (n_candidates == 4_int32) &
            call assert_equal_array_int(candidates(:, 1:4), expected_rounds_to_floor, 8_int32, &
                                        name//"factor 10.48, floor 240: candidates", n_rows=2_int32)

        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, 0.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"bounds: grid_points_factor 0 rejected", arg_pos=4_int32)
        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, -2.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"bounds: grid_points_factor -2 rejected", arg_pos=4_int32)
        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, grid_min_points=0_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"bounds: grid_min_points 0 rejected", arg_pos=5_int32)
        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, &
                                                grid_min_points=MAX_POINTS + 1_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, name//"bounds: grid_min_points MAX_POINTS+1 rejected", arg_pos=5_int32)
    end subroutine test_fixed_k_grid_options_by_hand

    !> The defaults of the grid options are 4 and 200: the fixed-k search on the constant fixture of
    !| test_param_search_plateau_mode_default_is_effect_size (every output). The comparison can
    !| fail: `grid_min_points = 300` gives that search another trace (its floor candidate is
    !| (300, 133) instead of (200, 200), and 256 and 205 fall below it).
    subroutine test_fixed_k_grid_options_defaults()
        character(len=*), parameter :: name = "test_fixed_k_grid_options_defaults: "
        real(real64), parameter :: DEFAULT_GRID_POINTS_FACTOR = 4.0_real64
            !! The documented default of `grid_points_factor`
        integer(int32), parameter :: DEFAULT_GRID_MIN_POINTS = 200_int32
            !! The documented default of `grid_min_points`
        integer(int32), parameter :: OTHER_MIN_POINTS = 300_int32
        integer(int32) :: ierr_omitted, ierr_explicit, ierr_other
        type(fixed_k_search_outputs) :: omitted, explicit, other

        call run_fixed_k_constant_fixture(omitted, ierr_omitted)
        call run_fixed_k_constant_fixture(explicit, ierr_explicit, grid_points_factor=DEFAULT_GRID_POINTS_FACTOR, &
                                          grid_min_points=DEFAULT_GRID_MIN_POINTS)
        call run_fixed_k_constant_fixture(other, ierr_other, grid_min_points=OTHER_MIN_POINTS)
        call assert_err(ierr_omitted, ERR_OK, name//"search omitted: ierr")
        call assert_err(ierr_explicit, ERR_OK, name//"search explicit: ierr")
        call assert_err(ierr_other, ERR_OK, name//"search floor 300: ierr")
        call assert_fixed_k_searches_identical(name//"search omitted vs explicit 4/200: ", explicit, omitted)
        call assert_equal_array_int(other%trace_n_points(1:3), [400_int32, 320_int32, 300_int32], 3_int32, &
                                    name//"search floor 300: another grid is traced")
        call assert_true(omitted%trace_n_points(3) /= other%trace_n_points(3), &
                         name//"search: the comparison sees the grid")
    end subroutine test_fixed_k_grid_options_defaults

    !> The grid caps every `n_neighbors` at the gene count G. `n_neighbors = floor(G/(f*n_points))`
    !| exceeds G once `f*n_points < 1`, which a `grid_min_points` below 4 allows. Hand-derived:
    !| - G = 2, `grid_min_points = 2`, default factor 4: `n_points_high = clamp(ceiling(4*sqrt(2)) =
    !|   ceiling(5.66) = 6, 2, 1500) = 6`, `n_points_low = max(2, ceiling(0.2*6) = 2) = 2`. Decay 6,
    !|   4.8, 3.84, 3.072, 2.4576, then 1.97 < 2 stops; 2.4576 rounds to the floor, so no floor
    !|   candidate is added. Large (f = 0.25): `floor(2/1.5) = 1`, `floor(2/1.2) = 1`,
    !|   `floor(2/0.96) = floor(2.08) = 2`, `floor(2/0.768) = floor(2.60) = 2`, and
    !|   `floor(2/0.6144) = floor(3.26) = 3`, capped to 2. Without the cap the last candidate was
    !|   (2, 3): three neighbors out of two genes. Small (f = 0.5): 1, 1, 1, 1 and `floor(1.63) = 1`,
    !|   the cap does not bind. The bounds: `(6, min(2, floor(2/(0.25*2)) = 4) = 2)`.
    !| - G = 1000, `grid_points_factor = 0.001`, `grid_min_points = 1` (the small factor's case):
    !|   `ceiling(0.001*sqrt(1000)) = ceiling(0.032) = 1`, `n_points_low = max(1, ceiling(0.2)) = 1`,
    !|   one candidate `n_points = 1` (0.8 < 1 stops, the floor is that candidate). Large:
    !|   `floor(1000/0.25) = 4000`, small: `floor(1000/0.5) = 2000`, both capped to 1000. Bounds (1, 1000).
    !| - G = huge(1_int32), the same options: the single candidate `(1, G)`; uncapped,
    !|   `floor(4*G)` would overflow a 32-bit integer.
    !| With `grid_min_points >= 4` the cap never binds; the default grids of the other tests are
    !| unchanged by it.
    subroutine test_fixed_k_grid_caps_n_neighbors_at_gene_count()
        character(len=*), parameter :: name = "test_fixed_k_grid_caps_n_neighbors_at_gene_count: "
        real(real64), parameter :: TINY_POINTS_FACTOR = 0.001_real64
        integer(int32), parameter :: expected_two_large(2, 5) = reshape([6, 1, 5, 1, 4, 2, 3, 2, 2, 2], [2, 5])
        integer(int32), parameter :: expected_two_small(2, 5) = reshape([6, 1, 5, 1, 4, 1, 3, 1, 2, 1], [2, 5])
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, ierr, bound_points, bound_neighbors
        integer(int32) :: i_mode
        integer(int32), parameter :: modes(2) = [MODE_NEIGHBORHOOD_SIZE_LARGE, MODE_NEIGHBORHOOD_SIZE_SMALL]

        call generate_js_comp_test_candidates(2_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              4.0_real64, 2_int32)
        call assert_equal_int(n_candidates, 5_int32, name//"G = 2 large: five candidates")
        if (n_candidates == 5_int32) &
            call assert_equal_array_int(candidates(:, 1:5), expected_two_large, 10_int32, &
                                        name//"G = 2 large: candidates, the last one capped at 2", n_rows=2_int32)
        call assert_true(maxval(candidates(2, 1:n_candidates)) <= 2_int32, name//"G = 2 large: every n_neighbors <= G")
        call generate_js_comp_test_candidates(2_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_SMALL, &
                                              4.0_real64, 2_int32)
        call assert_equal_int(n_candidates, 5_int32, name//"G = 2 small: five candidates")
        if (n_candidates == 5_int32) &
            call assert_equal_array_int(candidates(:, 1:5), expected_two_small, 10_int32, &
                                        name//"G = 2 small: candidates", n_rows=2_int32)
        call calc_js_comp_test_candidate_bounds(2_int32, bound_points, bound_neighbors, grid_min_points=2_int32, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), bound_points, bound_neighbors], [ERR_OK, 6_int32, 2_int32], &
                                    3_int32, name//"G = 2: bounds, neighbors capped at 2")
        call assert_equal_int(fixed_k_n_neighbors_bound(2_int32, 2_int32), 2_int32, &
                              name//"G = 2: fixed_k_n_neighbors_bound capped at 2")

        do i_mode = 1, 2
            call generate_js_comp_test_candidates(1000_int32, candidates, n_candidates, modes(i_mode), &
                                                  TINY_POINTS_FACTOR, 1_int32)
            call assert_equal_int(n_candidates, 1_int32, name//"G = 1000: one candidate")
            call assert_equal_array_int(candidates(:, 1), [1_int32, 1000_int32], 2_int32, &
                                        name//"G = 1000: (1, 1000), capped from 4000 (large) and 2000 (small)")
        end do
        call calc_js_comp_test_candidate_bounds(1000_int32, bound_points, bound_neighbors, TINY_POINTS_FACTOR, 1_int32, &
                                                ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), bound_points, bound_neighbors], [ERR_OK, 1_int32, 1000_int32], &
                                    3_int32, name//"G = 1000: bounds")

        call generate_js_comp_test_candidates(huge(1_int32), candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              1.0e-300_real64, 1_int32)
        call assert_equal_int(n_candidates, 1_int32, name//"G = huge: one candidate")
        call assert_equal_array_int(candidates(:, 1), [1_int32, huge(1_int32)], 2_int32, &
                                    name//"G = huge: (1, G), no overflow")
    end subroutine test_fixed_k_grid_caps_n_neighbors_at_gene_count

    !> The longest fixed-k grid: 8 decayed values, the loop ending on its bound MAX_POINT_CANDIDATES
    !| rather than on `n_points_high < n_points_low`, plus the floor, 9 candidates (of
    !| MAX_CANDIDATE_PAIRS = 16). G = 200000, default options, by hand:
    !| `ceiling(4*sqrt(200000)) = ceiling(1788.85) = 1789`, clamped to MAX_POINTS = 1500;
    !| `n_points_low = max(200, ceiling(0.2*1500) = 300) = 300`. Decay (nint) and
    !| `n_neighbors = floor(200000/(0.25*x))` on the unrounded x:
    !| 1500 -> 533 (533.33); 1200 -> 666 (666.67); 960 -> 833 (833.33); 768 -> 1041 (1041.67);
    !| 614.4 -> (614, 1302) (1302.08); 491.52 -> (492, 1627) (1627.60); 393.216 -> (393, 2034)
    !| (2034.51); 314.5728 -> (315, 2543) (2543.13). Eight rounds done; the next value 251.66 is
    !| below 300, and 315 is not the floor, so the floor (300, `floor(200000/75) = 2666`) is added.
    !| The bounds are (1500, 2666).
    subroutine test_fixed_k_grid_longest_grid_200000()
        character(len=*), parameter :: name = "test_fixed_k_grid_longest_grid_200000: "
        integer(int32), parameter :: expected(2, 9) = reshape([1500, 533, 1200, 666, 960, 833, 768, 1041, 614, 1302, &
                                                               492, 1627, 393, 2034, 315, 2543, 300, 2666], [2, 9])
        integer(int32) :: bound_points, bound_neighbors, ierr

        call assert_fixed_k_grid(name, 200000_int32, expected)
        call calc_js_comp_test_candidate_bounds(200000_int32, bound_points, bound_neighbors, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), bound_points, bound_neighbors], &
                                    [ERR_OK, 1500_int32, 2666_int32], 3_int32, name//"bounds")
    end subroutine test_fixed_k_grid_longest_grid_200000

    !> A huge `grid_points_factor` hits the cap before `ceiling` in calc_fixed_k_n_points_range:
    !| G = 2000, factor 1e300: `1e300*sqrt(2000) = 4.5e301` is capped at MAX_POINTS = 1500 (without
    !| the cap `ceiling` of it would overflow a 32-bit integer), so `n_points_high = 1500` and
    !| `n_points_low = max(200, 300) = 300`. The grid is then the full nine-candidate one at G =
    !| 2000: 1500, 1200, 960, 768, 614, 492, 393, 315 with `floor(2000/(0.25*x))` = 5, 6, 8, 10, 13,
    !| 16, 20, 25, then the floor (300, `floor(2000/75) = 26`). The bounds are (1500, 26).
    subroutine test_fixed_k_grid_huge_points_factor_capped()
        character(len=*), parameter :: name = "test_fixed_k_grid_huge_points_factor_capped: "
        real(real64), parameter :: HUGE_POINTS_FACTOR = 1.0e300_real64
        integer(int32), parameter :: expected(2, 9) = reshape([1500, 5, 1200, 6, 960, 8, 768, 10, 614, 13, 492, 16, &
                                                               393, 20, 315, 25, 300, 26], [2, 9])
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, ierr, n_points_high, n_points_low
        integer(int32) :: bound_points, bound_neighbors

        call calc_fixed_k_n_points_range(2000_int32, HUGE_POINTS_FACTOR, 200_int32, n_points_high, n_points_low)
        call assert_equal_array_int([n_points_high, n_points_low], [1500_int32, 300_int32], 2_int32, name//"range")
        call generate_js_comp_test_candidates(2000_int32, candidates, n_candidates, MODE_NEIGHBORHOOD_SIZE_LARGE, &
                                              HUGE_POINTS_FACTOR, 200_int32)
        call assert_equal_int(n_candidates, 9_int32, name//"nine candidates")
        if (n_candidates == 9_int32) &
            call assert_equal_array_int(candidates(:, 1:9), expected, 18_int32, name//"candidates", n_rows=2_int32)
        call calc_js_comp_test_candidate_bounds(2000_int32, bound_points, bound_neighbors, HUGE_POINTS_FACTOR, ierr=ierr)
        call assert_equal_array_int([get_err_code(ierr), bound_points, bound_neighbors], [ERR_OK, 1500_int32, 26_int32], &
                                    3_int32, name//"bounds")
    end subroutine test_fixed_k_grid_huge_points_factor_capped

end module mod_test_calc_js_comp_test_candidate_bounds

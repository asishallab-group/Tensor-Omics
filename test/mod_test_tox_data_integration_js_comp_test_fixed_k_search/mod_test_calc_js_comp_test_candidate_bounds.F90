!> The `calc_js_comp_test_candidate_bounds` cases of the `tox_data_integration_js_comp_test_fixed_k_search` suite.
module mod_test_calc_js_comp_test_candidate_bounds
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use tox_data_integration
    use tox_data_integration_js_comp_test_fixed_k_search, only: calc_js_comp_test_candidate_bounds
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: generate_js_comp_test_candidates
    use tox_data_integration_js_comp_test_impl, only: MAX_CANDIDATE_PAIRS
    use tox_data_integration_js_comp_test_fixed_k_search_impl, only: KX_FACTORS, MAX_POINT_CANDIDATES, &
                                                                     calc_fixed_k_n_points_range
    use tox_errors
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_calc_js_comp_test_candidate_bounds

contains

    !> Get array of all available tests.
    function get_all_tests_calc_js_comp_test_candidate_bounds() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(5))
        all_tests(1) = test_case("test_generate_js_comp_test_candidates_collapses_at_8742", &
                                  test_generate_js_comp_test_candidates_collapses_at_8742)
        all_tests(2) = test_case("test_generate_js_comp_test_candidates_has_two_distinct_at_8743", &
                                  test_generate_js_comp_test_candidates_has_two_distinct_at_8743)
        all_tests(3) = test_case("test_candidate_bounds_rejects_nonpositive_genes", &
                                  test_candidate_bounds_rejects_nonpositive_genes)
        all_tests(4) = test_case("test_fixed_k_grid_fills_max_candidate_pairs_exactly", &
                                  test_fixed_k_grid_fills_max_candidate_pairs_exactly)
        all_tests(5) = test_case("test_calc_fixed_k_n_points_range", test_calc_fixed_k_n_points_range)
    end function get_all_tests_calc_js_comp_test_candidate_bounds

    !> The documented small-N candidate-grid collapse, bracketed at its exact threshold: with
    !| `max_n_genes_all_studies=8742`, `n_points_high = clamp(ceil(4*sqrt(8742)), 300, 1500) = 374`
    !| and `n_points_low = max(300, ceil(0.2*374)) = 300`; after one grid iteration
    !| `n_points_high` becomes `374*0.8 = 299.2 < 300`, so the loop exits before a second distinct
    !| `n_points` value is ever produced -- every candidate pair the grid returns must share the
    !| same `n_points`. This is real, derived behavior the grid depends on, not a bug.
    subroutine test_generate_js_comp_test_candidates_collapses_at_8742()
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, ierr

        call generate_js_comp_test_candidates(8742_int32, candidates, n_candidates)

        call assert_true(n_candidates >= 1_int32, &
                         "test_generate_js_comp_test_candidates_collapses_at_8742: at least one candidate")
        call assert_equal_int(count(candidates(1, 1:n_candidates) == candidates(1, 1)), n_candidates, &
                              "test_generate_js_comp_test_candidates_collapses_at_8742: "// &
                              "every candidate must share the same n_points")
        call assert_equal_int(candidates(1, 1), 374_int32, &
                              "test_generate_js_comp_test_candidates_collapses_at_8742: n_points should be 374")
    end subroutine test_generate_js_comp_test_candidates_collapses_at_8742

    !> The other side of the bracket: with `max_n_genes_all_studies=8743`,
    !| `n_points_high = ceil(4*sqrt(8743)) = 375` and `n_points_low = max(300, ceil(0.2*375)) = 300`;
    !| after one iteration `n_points_high` becomes `375*0.8 = 300.0`, which is NOT less than
    !| `n_points_low=300`, so the loop proceeds to a second, distinct `n_points=300` candidate. At
    !| least two distinct `n_points` values must appear in the grid.
    subroutine test_generate_js_comp_test_candidates_has_two_distinct_at_8743()
        integer(int32) :: candidates(2, MAX_CANDIDATE_PAIRS), n_candidates, ierr
        integer(int32) :: n_distinct_n_points, i_candidate

        call generate_js_comp_test_candidates(8743_int32, candidates, n_candidates)

        n_distinct_n_points = 0_int32
        do i_candidate = 1, n_candidates
            if (i_candidate == 1) then
                n_distinct_n_points = n_distinct_n_points + 1_int32
            else if (candidates(1, i_candidate) /= candidates(1, i_candidate - 1)) then
                n_distinct_n_points = n_distinct_n_points + 1_int32
            end if
        end do
        call assert_true(n_distinct_n_points >= 2_int32, &
                         "test_generate_js_comp_test_candidates_has_two_distinct_at_8743: "// &
                         "at least two distinct n_points values expected")
        call assert_equal_int(candidates(1, 1), 375_int32, &
                              "test_generate_js_comp_test_candidates_has_two_distinct_at_8743: "// &
                              "first n_points should be 375")
        call assert_equal_int(candidates(1, n_candidates), 300_int32, &
                              "test_generate_js_comp_test_candidates_has_two_distinct_at_8743: "// &
                              "last n_points should collapse to 300")
    end subroutine test_generate_js_comp_test_candidates_has_two_distinct_at_8743

    !> The candidate-grid producer's generated wrapper backs the documented `DM_MIN(1_int32)` on
    !| `max_n_genes_all_studies` (argument 1): zero and a negative gene count are both rejected
    !| with that position, and the smallest valid count `G=1` is accepted.
    subroutine test_candidate_bounds_rejects_nonpositive_genes()
        integer(int32) :: max_n_points_candidate, max_n_neighbors_candidate, ierr

        call calc_js_comp_test_candidate_bounds(0_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_candidate_bounds_rejects_nonpositive_genes: G=0 rejected", arg_pos=1_int32)
        call calc_js_comp_test_candidate_bounds(-5_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, &
                        "test_candidate_bounds_rejects_nonpositive_genes: G=-5 rejected", arg_pos=1_int32)
        call calc_js_comp_test_candidate_bounds(1_int32, max_n_points_candidate, max_n_neighbors_candidate, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, &
                              "test_candidate_bounds_rejects_nonpositive_genes: G=1 accepted")
    end subroutine test_candidate_bounds_rejects_nonpositive_genes

    !> The fixed-k grid derives MAX_POINT_CANDIDATES as `MAX_CANDIDATE_PAIRS / size(KX_FACTORS)`, so
    !| it can never write past its candidate array. The division must also be exact (16 / 2 = 8): a
    !| retuning that leaves a remainder would silently shorten the grid instead, and fails here.
    subroutine test_fixed_k_grid_fills_max_candidate_pairs_exactly()
        call assert_equal_int(MAX_POINT_CANDIDATES*size(KX_FACTORS, kind=int32), MAX_CANDIDATE_PAIRS, &
                              "test_fixed_k_grid_fills_max_candidate_pairs_exactly: size(KX_FACTORS)*MAX_POINT_CANDIDATES")
    end subroutine test_fixed_k_grid_fills_max_candidate_pairs_exactly

    !> calc_fixed_k_n_points_range, the one place of the fixed-k grid's n_points_high/n_points_low
    !| formula: G = 1 and G = 2000 (`ceiling(4*sqrt(G))` = 4 and 179) are clamped up to
    !| MIN_POINTS = 300; G = 5625 lands on it exactly (`4*75`); G = 10000 gives 400 unclamped;
    !| G = 140625 lands on MAX_POINTS = 1500 exactly (`4*375`) and G = 200000 (1789) is clamped down
    !| to it. `n_points_low = max(300, ceiling(0.2*n_points_high))` is 300 throughout, because
    !| `0.2*MAX_POINTS` is 300. The bounds producer's `max_n_points_candidate` is the same value.
    subroutine test_calc_fixed_k_n_points_range()
        character(len=*), parameter :: name = "test_calc_fixed_k_n_points_range: "
        integer(int32), parameter :: n_cases = 6
        integer(int32), parameter :: gene_counts(n_cases) = [1_int32, 2000_int32, 5625_int32, 10000_int32, &
                                                             140625_int32, 200000_int32]
        integer(int32), parameter :: expected_high(n_cases) = [300_int32, 300_int32, 300_int32, 400_int32, &
                                                               1500_int32, 1500_int32]
        integer(int32) :: i_case, n_points_high, n_points_low, bound_n_points, bound_n_neighbors, ierr
        character(len=16) :: genes_text

        do i_case = 1, n_cases
            write (genes_text, '(i0)') gene_counts(i_case)
            call calc_fixed_k_n_points_range(gene_counts(i_case), n_points_high, n_points_low)
            call assert_equal_int(n_points_high, expected_high(i_case), name//"n_points_high, G="//trim(genes_text))
            call assert_equal_int(n_points_low, 300_int32, name//"n_points_low, G="//trim(genes_text))
            call calc_js_comp_test_candidate_bounds(gene_counts(i_case), bound_n_points, bound_n_neighbors, ierr)
            call assert_err(ierr, ERR_OK, name//"bounds ierr, G="//trim(genes_text))
            call assert_equal_int(bound_n_points, n_points_high, name//"bounds producer agrees, G="//trim(genes_text))
        end do
    end subroutine test_calc_fixed_k_n_points_range

end module mod_test_calc_js_comp_test_candidate_bounds

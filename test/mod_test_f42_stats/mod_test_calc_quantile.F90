!> The `calc_quantile` cases, both tiers, and those of its Fortran-only helper
!| `calc_quantile_rank`: the quantile at level p is the sorted value at rank p*(n - 1) + 1,
!| interpolated linearly between the two neighbours of a fractional rank. Every expected value is
!| exact (the levels are sums of powers of two, and so are the interpolated fractions) except one:
!| level 0.75 between -huge and huge, which rounds and is compared within 4 ulps. Arguments
!| are numbered as the wrappers' dummies: array 1, n_array 2, then level 3 and n_considered 5 in
!| the plain tier, array_perm 3, level 4 and n_considered 6 in the expert one.
!|
!| Not pinned: `value` after a refusal, and what the expert tier returns for a permutation that
!| does not sort `array` (both undocumented).
module mod_test_calc_quantile
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use f42_stats, only: calc_quantile, calc_quantile_expert
    use f42_stats_impl, only: calc_quantile_rank
    use f42_math_impl, only: below, above
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_stats_fixtures, only: UNWRITTEN_REAL, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_calc_quantile

    integer(int32), parameter :: ARG_ARRAY = 1, ARG_N_ARRAY = 2, ARG_LEVEL_PLAIN = 3, ARG_N_CONSIDERED_PLAIN = 5, &
                                 ARG_ARRAY_PERM = 3, ARG_LEVEL_EXPERT = 4, ARG_N_CONSIDERED_EXPERT = 6

contains

    !> Every case of `calc_quantile`, `calc_quantile_expert` and `calc_quantile_rank`.
    function get_all_tests_calc_quantile() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(12))
        all_tests(1) = test_case("test_calc_quantile_values", test_calc_quantile_values)
        all_tests(2) = test_case("test_calc_quantile_single_element", test_calc_quantile_single_element)
        all_tests(3) = test_case("test_calc_quantile_equal_neighbours", test_calc_quantile_equal_neighbours)
        all_tests(4) = test_case("test_calc_quantile_n_considered", test_calc_quantile_n_considered)
        all_tests(5) = test_case("test_calc_quantile_expert", test_calc_quantile_expert)
        all_tests(6) = test_case("test_calc_quantile_rank", test_calc_quantile_rank)
        all_tests(7) = test_case("test_calc_quantile_dimensions", test_calc_quantile_dimensions)
        all_tests(8) = test_case("test_calc_quantile_level_bounds", test_calc_quantile_level_bounds)
        all_tests(9) = test_case("test_calc_quantile_n_considered_bounds", test_calc_quantile_n_considered_bounds)
        all_tests(10) = test_case("test_calc_quantile_rejects_nan_and_inf", test_calc_quantile_rejects_nan_and_inf)
        all_tests(11) = test_case("test_calc_quantile_expert_perm_bounds", test_calc_quantile_expert_perm_bounds)
        all_tests(12) = test_case("test_calc_quantile_span_past_huge", test_calc_quantile_span_past_huge)
    end function get_all_tests_calc_quantile

    !> Calls the plain tier, which sorts for itself, over all of `array` (n_considered left out),
    !| and checks ierr OK and the value, exactly.
    subroutine check_quantile(array, level, expected, msg)
        real(real64), contiguous, intent(in) :: array(:)
        real(real64), intent(in) :: level, expected
        character(*), intent(in) :: msg
        real(real64) :: value
        integer(int32) :: ierr

        value = UNWRITTEN_REAL
        call calc_quantile(array, size(array, kind=int32), level, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_real(value, expected, 0.0_real64, msg)
    end subroutine check_quantile

    !> Calls both tiers and checks that each refuses with `code`, naming argument `arg_pos_plain`
    !| in the plain tier and `arg_pos_expert` in the expert one. The expert tier gets the identity
    !| permutation, which is in range for any n_array >= 1.
    subroutine check_refused(array, n_array, level, n_considered, code, arg_pos_plain, arg_pos_expert, msg)
        real(real64), contiguous, intent(in) :: array(:)
        integer(int32), intent(in) :: n_array, n_considered, code, arg_pos_plain, arg_pos_expert
        real(real64), intent(in) :: level
        character(*), intent(in) :: msg
        integer(int32) :: array_perm(size(array)), ierr, i_value
        real(real64) :: value

        do i_value = 1, size(array)
            array_perm(i_value) = i_value
        end do
        call calc_quantile(array, n_array, level, value, n_considered, ierr)
        call assert_err(ierr, code, msg//" (plain)", arg_pos_plain)
        call calc_quantile_expert(array, n_array, array_perm, level, value, n_considered, ierr)
        call assert_err(ierr, code, msg//" (expert)", arg_pos_expert)
    end subroutine check_refused

    !> [40, 10, 30, 20] sorts to 10, 20, 30, 40. Level 0 is rank 1, 10, and level 1 rank 4, 40.
    !| Level 0.5 is rank 2.5, halfway between 20 and 30: 25. Level 0.25 is rank 1.75:
    !| 10 + 0.75*(20 - 10) = 17.5. In [30, 10, 20] level 0.5 is rank 2 exactly, 20, with no
    !| interpolation.
    subroutine test_calc_quantile_values()
        real(real64) :: four(4), three(3)

        four = [40.0_real64, 10.0_real64, 30.0_real64, 20.0_real64]
        call check_quantile(four, 0.0_real64, 10.0_real64, "test_calc_quantile_values: level 0")
        call check_quantile(four, 1.0_real64, 40.0_real64, "test_calc_quantile_values: level 1")
        call check_quantile(four, 0.5_real64, 25.0_real64, "test_calc_quantile_values: level 0.5")
        call check_quantile(four, 0.25_real64, 17.5_real64, "test_calc_quantile_values: level 0.25")
        three = [30.0_real64, 10.0_real64, 20.0_real64]
        call check_quantile(three, 0.5_real64, 20.0_real64, "test_calc_quantile_values: whole rank")
    end subroutine test_calc_quantile_values

    !> A single element is the quantile at every level: 42 at 0, 0.73 and 1.
    subroutine test_calc_quantile_single_element()
        real(real64) :: array(1)

        array = [42.0_real64]
        call check_quantile(array, 0.0_real64, 42.0_real64, "test_calc_quantile_single_element: level 0")
        call check_quantile(array, 0.73_real64, 42.0_real64, "test_calc_quantile_single_element: level 0.73")
        call check_quantile(array, 1.0_real64, 42.0_real64, "test_calc_quantile_single_element: level 1")
    end subroutine test_calc_quantile_single_element

    !> Interpolating between equal neighbours gives that value exactly, whatever the fraction: level
    !| 0.37 in three equal values is rank 1.74. This holds at huge in both signs too.
    subroutine test_calc_quantile_equal_neighbours()
        real(real64) :: array(3)

        array = [5.0_real64, 5.0_real64, 5.0_real64]
        call check_quantile(array, 0.37_real64, 5.0_real64, "test_calc_quantile_equal_neighbours: 5")
        array = [huge(1.0_real64), huge(1.0_real64), huge(1.0_real64)]
        call check_quantile(array, 0.37_real64, huge(1.0_real64), "test_calc_quantile_equal_neighbours: huge")
        array = [-huge(1.0_real64), -huge(1.0_real64), -huge(1.0_real64)]
        call check_quantile(array, 0.37_real64, -huge(1.0_real64), "test_calc_quantile_equal_neighbours: -huge")
    end subroutine test_calc_quantile_equal_neighbours

    !> n_considered takes the quantile over the n_considered smallest values. In [40, 10, 30, 20]:
    !| 0, the default, means all four (level 0.5 gives 25, as when it is left out); 2 means 10 and
    !| 20, so level 1 gives 20 and level 0.5 gives 15; 1 means the minimum, 10, at any level; and 4,
    !| the last valid value, means all four again.
    subroutine test_calc_quantile_n_considered()
        real(real64) :: array(4)

        array = [40.0_real64, 10.0_real64, 30.0_real64, 20.0_real64]
        call check_considered(0_int32, 0.5_real64, 25.0_real64, "0, level 0.5")
        call check_considered(2_int32, 1.0_real64, 20.0_real64, "2, level 1")
        call check_considered(2_int32, 0.5_real64, 15.0_real64, "2, level 0.5")
        call check_considered(1_int32, 0.0_real64, 10.0_real64, "1, level 0")
        call check_considered(1_int32, 0.75_real64, 10.0_real64, "1, level 0.75")
        call check_considered(4_int32, 0.5_real64, 25.0_real64, "4, level 0.5")
        call check_considered(4_int32, 1.0_real64, 40.0_real64, "4, level 1")

    contains

        subroutine check_considered(n_considered, level, expected, what)
            integer(int32), intent(in) :: n_considered
            real(real64), intent(in) :: level, expected
            character(*), intent(in) :: what
            real(real64) :: value
            integer(int32) :: ierr

            value = UNWRITTEN_REAL
            call calc_quantile(array, 4_int32, level, value, n_considered, ierr)
            call assert_err(ierr, ERR_OK, "test_calc_quantile_n_considered: "//what//", ierr")
            call assert_equal_real(value, expected, 0.0_real64, "test_calc_quantile_n_considered: "//what)
        end subroutine check_considered
    end subroutine test_calc_quantile_n_considered

    !> The expert tier takes the permutation as given: [40, 10, 30, 20] with [2, 4, 3, 1] gives
    !| test_calc_quantile_values' 10 and 40 at the bounds of level, 0 and 1, which this tier
    !| accepts too, 25 at level 0.5 and 17.5 at 0.25, and with n_considered 2 the 15 of
    !| test_calc_quantile_n_considered.
    subroutine test_calc_quantile_expert()
        real(real64) :: array(4), value
        integer(int32) :: array_perm(4), ierr

        array = [40.0_real64, 10.0_real64, 30.0_real64, 20.0_real64]
        array_perm = [2, 4, 3, 1]

        value = UNWRITTEN_REAL
        call calc_quantile_expert(array, 4_int32, array_perm, 0.0_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_expert: level 0, ierr")
        call assert_equal_real(value, 10.0_real64, 0.0_real64, "test_calc_quantile_expert: level 0")

        value = UNWRITTEN_REAL
        call calc_quantile_expert(array, 4_int32, array_perm, 1.0_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_expert: level 1, ierr")
        call assert_equal_real(value, 40.0_real64, 0.0_real64, "test_calc_quantile_expert: level 1")

        value = UNWRITTEN_REAL
        call calc_quantile_expert(array, 4_int32, array_perm, 0.5_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_expert: level 0.5, ierr")
        call assert_equal_real(value, 25.0_real64, 0.0_real64, "test_calc_quantile_expert: level 0.5")

        value = UNWRITTEN_REAL
        call calc_quantile_expert(array, 4_int32, array_perm, 0.25_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_expert: level 0.25, ierr")
        call assert_equal_real(value, 17.5_real64, 0.0_real64, "test_calc_quantile_expert: level 0.25")

        value = UNWRITTEN_REAL
        call calc_quantile_expert(array, 4_int32, array_perm, 0.5_real64, value, 2_int32, ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_expert: n_considered 2, ierr")
        call assert_equal_real(value, 15.0_real64, 0.0_real64, "test_calc_quantile_expert: n_considered 2")
    end subroutine test_calc_quantile_expert

    !> calc_quantile_rank(level, n) = level*(n - 1) + 1: level 0 is rank 1 and level 1 rank n, level
    !| 0.5 of 5 is the middle, 3, and level 0.25 of 5 is 2; with n = 1 every level is rank 1.
    subroutine test_calc_quantile_rank()
        call assert_equal_real(calc_quantile_rank(0.0_real64, 5_int32), 1.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: level 0")
        call assert_equal_real(calc_quantile_rank(1.0_real64, 5_int32), 5.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: level 1")
        call assert_equal_real(calc_quantile_rank(0.5_real64, 5_int32), 3.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: level 0.5")
        call assert_equal_real(calc_quantile_rank(0.25_real64, 5_int32), 2.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: level 0.25")
        call assert_equal_real(calc_quantile_rank(0.0_real64, 1_int32), 1.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: n 1, level 0")
        call assert_equal_real(calc_quantile_rank(0.73_real64, 1_int32), 1.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: n 1, level 0.73")
        call assert_equal_real(calc_quantile_rank(1.0_real64, 1_int32), 1.0_real64, 0.0_real64, &
                               "test_calc_quantile_rank: n 1, level 1")
    end subroutine test_calc_quantile_rank

    !> n_array is refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT) by both tiers, naming
    !| it; 1 is test_calc_quantile_single_element.
    subroutine test_calc_quantile_dimensions()
        real(real64) :: array(2)

        array = [1.0_real64, 2.0_real64]
        call check_refused(array, 0_int32, 0.5_real64, 0_int32, ERR_EMPTY_INPUT, ARG_N_ARRAY, ARG_N_ARRAY, &
                           "test_calc_quantile_dimensions: 0")
        call check_refused(array, -1_int32, 0.5_real64, 0_int32, ERR_INVALID_INPUT, ARG_N_ARRAY, ARG_N_ARRAY, &
                           "test_calc_quantile_dimensions: -1")
    end subroutine test_calc_quantile_dimensions

    !> level lies in [0, 1]: -tiny and the next double above 1 are refused (ERR_INVALID_INPUT) by
    !| both tiers, naming it, and so is 50, the median on the old percent scale (#149); NaN and
    !| +-Inf are refused as ERR_NAN_INF. 0 and 1 are accepted (test_calc_quantile_values,
    !| test_calc_quantile_expert).
    subroutine test_calc_quantile_level_bounds()
        real(real64) :: array(3)
        integer(int32) :: i_value

        array = [3.0_real64, 1.0_real64, 2.0_real64]
        call check_refused(array, 3_int32, below(0.0_real64), 0_int32, ERR_INVALID_INPUT, ARG_LEVEL_PLAIN, &
                           ARG_LEVEL_EXPERT, "test_calc_quantile_level_bounds: -tiny")
        call check_refused(array, 3_int32, above(1.0_real64), 0_int32, ERR_INVALID_INPUT, ARG_LEVEL_PLAIN, &
                           ARG_LEVEL_EXPERT, "test_calc_quantile_level_bounds: above 1")
        call check_refused(array, 3_int32, 50.0_real64, 0_int32, ERR_INVALID_INPUT, ARG_LEVEL_PLAIN, &
                           ARG_LEVEL_EXPERT, "test_calc_quantile_level_bounds: 50")
        do i_value = 1, N_NON_FINITE
            call check_refused(array, 3_int32, non_finite_value(i_value), 0_int32, ERR_NAN_INF, ARG_LEVEL_PLAIN, &
                               ARG_LEVEL_EXPERT, "test_calc_quantile_level_bounds: "//trim(NON_FINITE_NAMES(i_value)))
        end do
    end subroutine test_calc_quantile_level_bounds

    !> n_considered lies in [0, n_array]: -1 and n_array + 1 are refused by both tiers, naming it;
    !| 0 and n_array are accepted (test_calc_quantile_n_considered).
    subroutine test_calc_quantile_n_considered_bounds()
        real(real64) :: array(3)

        array = [3.0_real64, 1.0_real64, 2.0_real64]
        call check_refused(array, 3_int32, 0.5_real64, -1_int32, ERR_INVALID_INPUT, ARG_N_CONSIDERED_PLAIN, &
                           ARG_N_CONSIDERED_EXPERT, "test_calc_quantile_n_considered_bounds: -1")
        call check_refused(array, 3_int32, 0.5_real64, 4_int32, ERR_INVALID_INPUT, ARG_N_CONSIDERED_PLAIN, &
                           ARG_N_CONSIDERED_EXPERT, "test_calc_quantile_n_considered_bounds: n_array + 1")
    end subroutine test_calc_quantile_n_considered_bounds

    !> NaN, +Inf and -Inf in array are refused by both tiers (ERR_NAN_INF), naming it, in the first
    !| and in the last element.
    subroutine test_calc_quantile_rejects_nan_and_inf()
        real(real64) :: array(3)
        integer(int32) :: i_value, position

        do i_value = 1, N_NON_FINITE
            do position = 1, 3, 2
                array = [3.0_real64, 1.0_real64, 2.0_real64]
                array(position) = non_finite_value(i_value)
                call check_refused(array, 3_int32, 0.5_real64, 0_int32, ERR_NAN_INF, ARG_ARRAY, ARG_ARRAY, &
                                   "test_calc_quantile_rejects_nan_and_inf: "//trim(NON_FINITE_NAMES(i_value))// &
                                   ", element "//position)
            end do
        end do
    end subroutine test_calc_quantile_rejects_nan_and_inf

    !> Every entry of array_perm lies in [1, n_array]: 0 and n_array + 1 are refused, naming it.
    !| [2, 3, 1] sorts [3, 1, 2] and holds 1 and n_array: accepted, with the median 2.
    subroutine test_calc_quantile_expert_perm_bounds()
        real(real64) :: array(3), value
        integer(int32) :: array_perm(3), ierr

        array = [3.0_real64, 1.0_real64, 2.0_real64]

        array_perm = [2, 3, 1]
        value = UNWRITTEN_REAL
        call calc_quantile_expert(array, 3_int32, array_perm, 0.5_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_expert_perm_bounds: 1 and n_array, ierr")
        call assert_equal_real(value, 2.0_real64, 0.0_real64, "test_calc_quantile_expert_perm_bounds: 1 and n_array")

        array_perm = [2, 3, 0]
        call calc_quantile_expert(array, 3_int32, array_perm, 0.5_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_calc_quantile_expert_perm_bounds: 0", ARG_ARRAY_PERM)
        array_perm = [2, 4, 1]
        call calc_quantile_expert(array, 3_int32, array_perm, 0.5_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_calc_quantile_expert_perm_bounds: n_array + 1", ARG_ARRAY_PERM)
    end subroutine test_calc_quantile_expert_perm_bounds

    !> Neighbours more than huge apart interpolate without overflow (#223). In [huge, -huge] level 0
    !| is -huge, level 1 is huge, and level 0.5 is the midpoint 0; level 0.25 is -huge/2, a power of
    !| two away from -huge, so exact too. Level 0.75 is huge/2, up to the rounding of the fraction
    !| times the span, hence a few ulps. [-huge, 0] at level 0.5 is -huge/2, exactly. And over
    !| [huge, -huge, huge, -huge] (sorted -huge, -huge, huge, huge, so equal neighbours on both
    !| sides of the wide pair) the quantiles at the levels k/16 are finite and never decrease.
    !| (A regression case: the interpolation formed huge - (-huge) = +Inf, so level 0 gave NaN,
    !| 0*Inf, and level 0.5 gave +Inf, with ierr OK.)
    subroutine test_calc_quantile_span_past_huge()
        real(real64) :: two(2), four(4), value, previous_value
        integer(int32) :: ierr, k

        two = [huge(1.0_real64), -huge(1.0_real64)]
        call check_quantile(two, 0.0_real64, -huge(1.0_real64), "test_calc_quantile_span_past_huge: level 0")
        call check_quantile(two, 1.0_real64, huge(1.0_real64), "test_calc_quantile_span_past_huge: level 1")
        call check_quantile(two, 0.5_real64, 0.0_real64, "test_calc_quantile_span_past_huge: level 0.5")
        call check_quantile(two, 0.25_real64, -0.5_real64*huge(1.0_real64), "test_calc_quantile_span_past_huge: level 0.25")
        value = UNWRITTEN_REAL
        call calc_quantile(two, 2_int32, 0.75_real64, value, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_calc_quantile_span_past_huge: level 0.75, ierr")
        call assert_equal_real(value, 0.5_real64*huge(1.0_real64), 4.0_real64*spacing(0.5_real64*huge(1.0_real64)), &
                               "test_calc_quantile_span_past_huge: level 0.75")

        two = [-huge(1.0_real64), 0.0_real64]
        call check_quantile(two, 0.5_real64, -0.5_real64*huge(1.0_real64), "test_calc_quantile_span_past_huge: [-huge, 0]")

        four = [huge(1.0_real64), -huge(1.0_real64), huge(1.0_real64), -huge(1.0_real64)]
        previous_value = -huge(1.0_real64)
        do k = 0, 16
            call calc_quantile(four, 4_int32, real(k, real64)/16.0_real64, value, ierr=ierr)
            call assert_err(ierr, ERR_OK, "test_calc_quantile_span_past_huge: level "//k//"/16, ierr")
            call assert_true(ieee_is_finite(value), "test_calc_quantile_span_past_huge: level "//k//"/16 is finite")
            call assert_true(value >= previous_value, "test_calc_quantile_span_past_huge: level "//k// &
                             "/16 is not below the level before")
            previous_value = value
        end do
    end subroutine test_calc_quantile_span_past_huge
end module mod_test_calc_quantile

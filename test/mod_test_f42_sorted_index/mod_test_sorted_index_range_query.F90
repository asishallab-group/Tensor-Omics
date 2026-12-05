!> The `sorted_index_range_query` cases, both tiers: the indices of the values in [lower_bound,
!| upper_bound], both bounds inclusive, in ascending order of value. Every case runs the plain tier,
!| which sorts for itself, and the expert tier, which is handed an index derived by hand. Where the
!| values are distinct the cases pin the indices exactly; where values are equal, only which
!| indices come back, never their order, and -0.0 and 0.0 count as one value. Arguments are
!| numbered as the wrappers' dummies: values 1, n_values 2, lower_bound 3, upper_bound 4 in the
!| plain tier; values 1, values_perm 2, n_values 3, lower_bound 4, upper_bound 5 in the expert one.
!|
!| Not pinned: `output_indices` past `n_matches`, and both outputs after a refusal (undocumented);
!| the order of equal values; and what the expert tier returns for a `values_perm` that does not
!| sort `values`.
!|
!| The "lower_bound <= upper_bound" bound sits on upper_bound, so every fault names its own
!| argument: a non-finite bound names that bound (-Inf as upper_bound included, whose comparison
!| with a finite lower_bound would otherwise blame lower_bound), and a crossed pair names
!| upper_bound.
module mod_test_sorted_index_range_query
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_sorted_index, only: build_sorted_index, sorted_index_range_query, sorted_index_range_query_expert
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_sorted_index_fixtures, only: N_TEN, TEN_VALUES, TEN_INDEX, UNWRITTEN_INT, N_NON_FINITE, &
                                                  NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_sorted_index_range_query

    integer(int32), parameter :: ARG_VALUES = 1, ARG_N_VALUES_PLAIN = 2, ARG_LOWER_PLAIN = 3, ARG_UPPER_PLAIN = 4, &
                                 ARG_VALUES_PERM = 2, ARG_N_VALUES_EXPERT = 3, ARG_LOWER_EXPERT = 4, ARG_UPPER_EXPERT = 5

    !> The two tiers, as `query` takes them.
    integer(int32), parameter :: PLAIN = 1, EXPERT = 2
    character(*), parameter :: TIER_NAMES(2) = [" (plain) ", " (expert)"]

contains

    !> Every case of `sorted_index_range_query` and `sorted_index_range_query_expert`.
    function get_all_tests_sorted_index_range_query() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(14))
        all_tests(1) = test_case("test_sorted_index_range_query_values", test_sorted_index_range_query_values)
        all_tests(2) = test_case("test_sorted_index_range_query_inclusive_bounds", &
                                 test_sorted_index_range_query_inclusive_bounds)
        all_tests(3) = test_case("test_sorted_index_range_query_no_match", test_sorted_index_range_query_no_match)
        all_tests(4) = test_case("test_sorted_index_range_query_whole_range", test_sorted_index_range_query_whole_range)
        all_tests(5) = test_case("test_sorted_index_range_query_ties", test_sorted_index_range_query_ties)
        all_tests(6) = test_case("test_sorted_index_range_query_all_equal", test_sorted_index_range_query_all_equal)
        all_tests(7) = test_case("test_sorted_index_range_query_single_value", test_sorted_index_range_query_single_value)
        all_tests(8) = test_case("test_sorted_index_range_query_signed_zeros", test_sorted_index_range_query_signed_zeros)
        all_tests(9) = test_case("test_sorted_index_range_query_extremes", test_sorted_index_range_query_extremes)
        all_tests(10) = test_case("test_sorted_index_range_query_bound_order", test_sorted_index_range_query_bound_order)
        all_tests(11) = test_case("test_sorted_index_range_query_dimensions", test_sorted_index_range_query_dimensions)
        all_tests(12) = test_case("test_sorted_index_range_query_rejects_nan_and_inf", &
                                  test_sorted_index_range_query_rejects_nan_and_inf)
        all_tests(13) = test_case("test_sorted_index_range_query_expert_perm_bounds", &
                                  test_sorted_index_range_query_expert_perm_bounds)
        all_tests(14) = test_case("test_sorted_index_range_query_expert_reuses_index", &
                                  test_sorted_index_range_query_expert_reuses_index)
    end function get_all_tests_sorted_index_range_query

    !> Queries [lower, upper] over the first `n_values` of `values` through `tier`; the expert tier
    !| is handed `values_perm`, the plain one ignores it.
    subroutine query(tier, values, values_perm, n_values, lower, upper, output_indices, n_matches, ierr)
        integer(int32), intent(in) :: tier, n_values
        real(real64), intent(in) :: values(*), lower, upper
        integer(int32), intent(in) :: values_perm(*)
        integer(int32), intent(out) :: output_indices(*), n_matches, ierr

        if (tier == PLAIN) then
            call sorted_index_range_query(values, n_values, lower, upper, output_indices, n_matches, ierr)
        else
            call sorted_index_range_query_expert(values, values_perm, n_values, lower, upper, output_indices, n_matches, &
                                                 ierr)
        end if
    end subroutine query

    !> Queries [lower, upper] through both tiers and checks ierr OK, n_matches and the first
    !| `n_expected` indices against `expected`, exactly. For distinct values only.
    subroutine check_query(values, values_perm, lower, upper, expected, n_expected, msg)
        real(real64), contiguous, intent(in) :: values(:)
        integer(int32), contiguous, intent(in) :: values_perm(:), expected(:)
        real(real64), intent(in) :: lower, upper
        integer(int32), intent(in) :: n_expected
        character(*), intent(in) :: msg
        integer(int32) :: output_indices(size(values)), n_matches, ierr, tier

        do tier = PLAIN, EXPERT
            output_indices = UNWRITTEN_INT
            n_matches = UNWRITTEN_INT
            call query(tier, values, values_perm, size(values, kind=int32), lower, upper, output_indices, n_matches, ierr)
            call assert_err(ierr, ERR_OK, msg//trim(TIER_NAMES(tier))//": ierr")
            call assert_equal_int(n_matches, n_expected, msg//trim(TIER_NAMES(tier))//": n_matches")
            call assert_equal_array_int(output_indices, expected, n_expected, msg//trim(TIER_NAMES(tier)))
        end do
    end subroutine check_query

    !> Queries [lower, upper] through both tiers and checks ierr OK, n_matches, that the indices
    !| are distinct, and that `values(output_indices(k))` is `expected_values(k)` for every k up to
    !| `n_expected`. That pins which indices come back, and the order of distinct values, without
    !| pinning the order of equal ones.
    subroutine check_query_by_value(values, values_perm, lower, upper, expected_values, n_expected, msg)
        real(real64), contiguous, intent(in) :: values(:), expected_values(:)
        integer(int32), contiguous, intent(in) :: values_perm(:)
        real(real64), intent(in) :: lower, upper
        integer(int32), intent(in) :: n_expected
        character(*), intent(in) :: msg
        integer(int32) :: output_indices(size(values)), n_matches, ierr, tier, k

        do tier = PLAIN, EXPERT
            output_indices = UNWRITTEN_INT
            n_matches = UNWRITTEN_INT
            call query(tier, values, values_perm, size(values, kind=int32), lower, upper, output_indices, n_matches, ierr)
            call assert_err(ierr, ERR_OK, msg//trim(TIER_NAMES(tier))//": ierr")
            call assert_equal_int(n_matches, n_expected, msg//trim(TIER_NAMES(tier))//": n_matches")
            call assert_unique_int(output_indices, n_expected, msg//trim(TIER_NAMES(tier))//": distinct indices")
            do k = 1, n_expected
                call assert_in_range_int(output_indices(k), 1_int32, size(values, kind=int32), &
                                         msg//trim(TIER_NAMES(tier))//": index "//k//" in range")
                ! the guard only keeps a failing index from reading out of bounds
                if (output_indices(k) >= 1 .and. output_indices(k) <= size(values)) then
                    call assert_equal_real(values(output_indices(k)), expected_values(k), 0.0_real64, &
                                           msg//trim(TIER_NAMES(tier))//": the value of match "//k)
                end if
            end do
        end do
    end subroutine check_query_by_value

    !> Queries both tiers with `n_values` and checks that each refuses with `code`, naming argument
    !| `arg_pos_plain` in the plain tier and `arg_pos_expert` in the expert one. The expert tier is
    !| handed the identity, which is in range for any n_values up to size(values).
    subroutine check_refused(values, n_values, lower, upper, code, arg_pos_plain, arg_pos_expert, msg)
        real(real64), contiguous, intent(in) :: values(:)
        integer(int32), intent(in) :: n_values, code, arg_pos_plain, arg_pos_expert
        real(real64), intent(in) :: lower, upper
        character(*), intent(in) :: msg
        integer(int32) :: values_perm(size(values)), output_indices(size(values)), n_matches, ierr, k

        do k = 1, size(values)
            values_perm(k) = k
        end do
        call query(PLAIN, values, values_perm, n_values, lower, upper, output_indices, n_matches, ierr)
        call assert_err(ierr, code, msg//" (plain)", arg_pos_plain)
        call query(EXPERT, values, values_perm, n_values, lower, upper, output_indices, n_matches, ierr)
        call assert_err(ierr, code, msg//" (expert)", arg_pos_expert)
    end subroutine check_refused

    !> [2.5, 7.5] over [3, 1, 4, 2, 5, 7, 6, 9, 8, 10] holds the values 3 to 7. In ascending order they
    !| are at positions 1 (3), 3 (4), 5 (5), 7 (6) and 6 (7).
    subroutine test_sorted_index_range_query_values()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN), expected(N_TEN)

        values = TEN_VALUES
        values_perm = TEN_INDEX
        expected(1:5) = [1, 3, 5, 7, 6]
        call check_query(values, values_perm, 2.5_real64, 7.5_real64, expected, 5_int32, &
                         "test_sorted_index_range_query_values")
    end subroutine test_sorted_index_range_query_values

    !> Both bounds are inclusive. [3, 7] gives the five matches of [2.5, 7.5] (values 3 to 7), and
    !| [4, 4] the one 4, at position 3. [1, 10] gives all ten in ascending order, the whole index. One
    !| ulp inside each, [nearest(1, +1), nearest(10, -1)], drops the 1 (position 2) and the 10
    !| (position 10) and keeps the eight values between.
    subroutine test_sorted_index_range_query_inclusive_bounds()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN), expected(N_TEN)

        values = TEN_VALUES
        values_perm = TEN_INDEX
        expected(1:5) = [1, 3, 5, 7, 6]
        call check_query(values, values_perm, 3.0_real64, 7.0_real64, expected, 5_int32, &
                         "test_sorted_index_range_query_inclusive_bounds: [3, 7]")
        expected(1:1) = [3]
        call check_query(values, values_perm, 4.0_real64, 4.0_real64, expected, 1_int32, &
                         "test_sorted_index_range_query_inclusive_bounds: [4, 4]")
        expected = TEN_INDEX
        call check_query(values, values_perm, 1.0_real64, 10.0_real64, expected, N_TEN, &
                         "test_sorted_index_range_query_inclusive_bounds: [1, 10]")
        expected(1:8) = [4, 1, 3, 5, 7, 6, 9, 8]
        call check_query(values, values_perm, nearest(1.0_real64, 1.0_real64), nearest(10.0_real64, -1.0_real64), &
                         expected, 8_int32, "test_sorted_index_range_query_inclusive_bounds: one ulp inside 1 and 10")
    end subroutine test_sorted_index_range_query_inclusive_bounds

    !> A range holding none of the values gives n_matches 0, written: below them all ([-5, 0.5]),
    !| above them all ([10.5, 20]), and in the gap between 4 and 5, as a point ([4.5, 4.5]) and as an
    !| interval ([4.25, 4.75]).
    subroutine test_sorted_index_range_query_no_match()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN), expected(N_TEN)

        values = TEN_VALUES
        values_perm = TEN_INDEX
        expected = UNWRITTEN_INT
        call check_query(values, values_perm, -5.0_real64, 0.5_real64, expected, 0_int32, &
                         "test_sorted_index_range_query_no_match: below all")
        call check_query(values, values_perm, 10.5_real64, 20.0_real64, expected, 0_int32, &
                         "test_sorted_index_range_query_no_match: above all")
        call check_query(values, values_perm, 4.5_real64, 4.5_real64, expected, 0_int32, &
                         "test_sorted_index_range_query_no_match: a point in a gap")
        call check_query(values, values_perm, 4.25_real64, 4.75_real64, expected, 0_int32, &
                         "test_sorted_index_range_query_no_match: an interval in a gap")
    end subroutine test_sorted_index_range_query_no_match

    !> [-huge, huge] is the widest query, since both bounds must be finite: it gives all ten values
    !| in ascending order, the whole index.
    subroutine test_sorted_index_range_query_whole_range()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN), expected(N_TEN)

        values = TEN_VALUES
        values_perm = TEN_INDEX
        expected = TEN_INDEX
        call check_query(values, values_perm, -huge(1.0_real64), huge(1.0_real64), expected, N_TEN, &
                         "test_sorted_index_range_query_whole_range")
    end subroutine test_sorted_index_range_query_whole_range

    !> [2, 1, 2, 3, 2] holds 1 at position 2, the 2s at 1, 3 and 5, and 3 at 4; the expert tier gets
    !| [2, 1, 3, 5, 4], one index that sorts it. [2, 2] and [1.5, 2.5] give the three 2s; [1, 2]
    !| gives the 1, then the three 2s; [2, 3] the three 2s, then the 3.
    subroutine test_sorted_index_range_query_ties()
        real(real64) :: values(5), expected_values(5)
        integer(int32) :: values_perm(5)

        values = [2.0_real64, 1.0_real64, 2.0_real64, 3.0_real64, 2.0_real64]
        values_perm = [2, 1, 3, 5, 4]
        expected_values(1:3) = [2.0_real64, 2.0_real64, 2.0_real64]
        call check_query_by_value(values, values_perm, 2.0_real64, 2.0_real64, expected_values, 3_int32, &
                                  "test_sorted_index_range_query_ties: [2, 2]")
        call check_query_by_value(values, values_perm, 1.5_real64, 2.5_real64, expected_values, 3_int32, &
                                  "test_sorted_index_range_query_ties: [1.5, 2.5]")
        expected_values(1:4) = [1.0_real64, 2.0_real64, 2.0_real64, 2.0_real64]
        call check_query_by_value(values, values_perm, 1.0_real64, 2.0_real64, expected_values, 4_int32, &
                                  "test_sorted_index_range_query_ties: [1, 2]")
        expected_values(1:4) = [2.0_real64, 2.0_real64, 2.0_real64, 3.0_real64]
        call check_query_by_value(values, values_perm, 2.0_real64, 3.0_real64, expected_values, 4_int32, &
                                  "test_sorted_index_range_query_ties: [2, 3]")
    end subroutine test_sorted_index_range_query_ties

    !> Five 7s: [7, 7] gives all five indices, each once; [6, 6.5] and [7.5, 8], beside the value,
    !| give none. The expert tier gets the identity, which sorts them.
    subroutine test_sorted_index_range_query_all_equal()
        real(real64) :: values(5), expected_values(5)
        integer(int32) :: values_perm(5)

        values = 7.0_real64
        values_perm = [1, 2, 3, 4, 5]
        expected_values = 7.0_real64
        call check_query_by_value(values, values_perm, 7.0_real64, 7.0_real64, expected_values, 5_int32, &
                                  "test_sorted_index_range_query_all_equal: [7, 7]")
        call check_query_by_value(values, values_perm, 6.0_real64, 6.5_real64, expected_values, 0_int32, &
                                  "test_sorted_index_range_query_all_equal: [6, 6.5]")
        call check_query_by_value(values, values_perm, 7.5_real64, 8.0_real64, expected_values, 0_int32, &
                                  "test_sorted_index_range_query_all_equal: [7.5, 8]")
    end subroutine test_sorted_index_range_query_all_equal

    !> [42] (n_values 1, its last valid size): [42, 42] gives [1]; [41, 41.5] below it and
    !| [42.5, 50] above it give none.
    subroutine test_sorted_index_range_query_single_value()
        real(real64) :: values(1)
        integer(int32) :: values_perm(1), expected(1)

        values = [42.0_real64]
        values_perm = [1]
        expected = [1]
        call check_query(values, values_perm, 42.0_real64, 42.0_real64, expected, 1_int32, &
                         "test_sorted_index_range_query_single_value: [42, 42]")
        call check_query(values, values_perm, 41.0_real64, 41.5_real64, expected, 0_int32, &
                         "test_sorted_index_range_query_single_value: below")
        call check_query(values, values_perm, 42.5_real64, 50.0_real64, expected, 0_int32, &
                         "test_sorted_index_range_query_single_value: above")
    end subroutine test_sorted_index_range_query_single_value

    !> -0.0 and 0.0 are one value. In [0, -0, 1], [-0, -0] and [0, 0] each give both zeros, and so
    !| does a lower bound of 0.0 with an upper bound of -0.0, which is not above it, so accepted. The
    !| expert tier gets [1, 2, 3], which sorts them.
    subroutine test_sorted_index_range_query_signed_zeros()
        real(real64) :: values(3), expected_values(3)
        integer(int32) :: values_perm(3)

        values = [0.0_real64, -0.0_real64, 1.0_real64]
        values_perm = [1, 2, 3]
        expected_values(1:2) = [0.0_real64, 0.0_real64]
        call check_query_by_value(values, values_perm, -0.0_real64, -0.0_real64, expected_values, 2_int32, &
                                  "test_sorted_index_range_query_signed_zeros: [-0, -0]")
        call check_query_by_value(values, values_perm, 0.0_real64, 0.0_real64, expected_values, 2_int32, &
                                  "test_sorted_index_range_query_signed_zeros: [0, 0]")
        call check_query_by_value(values, values_perm, 0.0_real64, -0.0_real64, expected_values, 2_int32, &
                                  "test_sorted_index_range_query_signed_zeros: [0, -0]")
    end subroutine test_sorted_index_range_query_signed_zeros

    !> The largest and smallest finite magnitudes are values like any other. [huge, -huge, 0] sorts
    !| by [2, 3, 1]: [-huge, -huge] gives [2] and [huge, huge] gives [1]. [huge, -huge, 0, tiny, -tiny]
    !| sorts by [2, 5, 3, 4, 1], and [-tiny, tiny] gives -tiny, 0 and tiny: [5, 3, 4].
    subroutine test_sorted_index_range_query_extremes()
        real(real64) :: three(3), five(5)
        integer(int32) :: three_perm(3), five_perm(5), expected(5)

        three = [huge(1.0_real64), -huge(1.0_real64), 0.0_real64]
        three_perm = [2, 3, 1]
        expected(1:1) = [2]
        call check_query(three, three_perm, -huge(1.0_real64), -huge(1.0_real64), expected, 1_int32, &
                         "test_sorted_index_range_query_extremes: [-huge, -huge]")
        expected(1:1) = [1]
        call check_query(three, three_perm, huge(1.0_real64), huge(1.0_real64), expected, 1_int32, &
                         "test_sorted_index_range_query_extremes: [huge, huge]")

        five = [huge(1.0_real64), -huge(1.0_real64), 0.0_real64, tiny(1.0_real64), -tiny(1.0_real64)]
        five_perm = [2, 5, 3, 4, 1]
        expected(1:3) = [5, 3, 4]
        call check_query(five, five_perm, -tiny(1.0_real64), tiny(1.0_real64), expected, 3_int32, &
                         "test_sorted_index_range_query_extremes: [-tiny, tiny]")
    end subroutine test_sorted_index_range_query_extremes

    !> upper_bound may equal lower_bound: [2, 2] gives the 2, at position 4. With lower_bound one ulp
    !| above it, [nearest(2, +1), 2] is refused by both tiers as ERR_INVALID_INPUT, naming
    !| upper_bound, which carries the bound.
    subroutine test_sorted_index_range_query_bound_order()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN), expected(1)

        values = TEN_VALUES
        values_perm = TEN_INDEX
        expected = [4]
        call check_query(values, values_perm, 2.0_real64, 2.0_real64, expected, 1_int32, &
                         "test_sorted_index_range_query_bound_order: [2, 2]")
        call check_refused(values, N_TEN, nearest(2.0_real64, 1.0_real64), 2.0_real64, ERR_INVALID_INPUT, &
                           ARG_UPPER_PLAIN, ARG_UPPER_EXPERT, "test_sorted_index_range_query_bound_order: lower above upper")
    end subroutine test_sorted_index_range_query_bound_order

    !> n_values is refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT) by both tiers, naming
    !| it; 1 is test_sorted_index_range_query_single_value.
    subroutine test_sorted_index_range_query_dimensions()
        real(real64) :: values(3)

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        call check_refused(values, 0_int32, 1.0_real64, 2.0_real64, ERR_EMPTY_INPUT, ARG_N_VALUES_PLAIN, &
                           ARG_N_VALUES_EXPERT, "test_sorted_index_range_query_dimensions: 0")
        call check_refused(values, -1_int32, 1.0_real64, 2.0_real64, ERR_INVALID_INPUT, ARG_N_VALUES_PLAIN, &
                           ARG_N_VALUES_EXPERT, "test_sorted_index_range_query_dimensions: -1")
    end subroutine test_sorted_index_range_query_dimensions

    !> Both tiers refuse a non-finite value as ERR_NAN_INF, naming the argument that holds it: NaN,
    !| +Inf and -Inf in values (the first and the last element), as lower_bound and as upper_bound.
    !| (A regression case for -Inf as upper_bound: with lower_bound 1, the check lower <= upper ran
    !| first and refused lower_bound as ERR_INVALID_INPUT.)
    subroutine test_sorted_index_range_query_rejects_nan_and_inf()
        real(real64) :: values(3)
        integer(int32) :: i_value, position

        do i_value = 1, N_NON_FINITE
            do position = 1, 3, 2
                values = [3.0_real64, 1.0_real64, 2.0_real64]
                values(position) = non_finite_value(i_value)
                call check_refused(values, 3_int32, 1.0_real64, 2.0_real64, ERR_NAN_INF, ARG_VALUES, ARG_VALUES, &
                                   "test_sorted_index_range_query_rejects_nan_and_inf: values "// &
                                   trim(NON_FINITE_NAMES(i_value))//", element "//position)
            end do
        end do

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        do i_value = 1, N_NON_FINITE
            call check_refused(values, 3_int32, non_finite_value(i_value), 2.0_real64, ERR_NAN_INF, ARG_LOWER_PLAIN, &
                               ARG_LOWER_EXPERT, "test_sorted_index_range_query_rejects_nan_and_inf: lower_bound "// &
                               trim(NON_FINITE_NAMES(i_value)))
        end do
        do i_value = 1, N_NON_FINITE
            call check_refused(values, 3_int32, 1.0_real64, non_finite_value(i_value), ERR_NAN_INF, ARG_UPPER_PLAIN, &
                               ARG_UPPER_EXPERT, "test_sorted_index_range_query_rejects_nan_and_inf: upper_bound "// &
                               trim(NON_FINITE_NAMES(i_value)))
        end do
    end subroutine test_sorted_index_range_query_rejects_nan_and_inf

    !> Every entry of values_perm lies in [1, n_values]. Over [3, 1, 2], [2, 3, 1] sorts it and holds 1
    !| and n_values: accepted, and [1, 3] gives all three, [2, 3, 1]. An entry of 0 or of n_values + 1
    !| is refused as ERR_INVALID_INPUT, naming values_perm.
    subroutine test_sorted_index_range_query_expert_perm_bounds()
        real(real64) :: values(3)
        integer(int32) :: values_perm(3), output_indices(3), expected(3), n_matches, ierr

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        values_perm = [2, 3, 1]
        expected = [2, 3, 1]
        call check_query(values, values_perm, 1.0_real64, 3.0_real64, expected, 3_int32, &
                         "test_sorted_index_range_query_expert_perm_bounds: 1 and n_values")

        values_perm = [2, 3, 0]
        call sorted_index_range_query_expert(values, values_perm, 3_int32, 1.0_real64, 3.0_real64, output_indices, &
                                             n_matches, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_sorted_index_range_query_expert_perm_bounds: 0", ARG_VALUES_PERM)
        values_perm = [2, 4, 1]
        call sorted_index_range_query_expert(values, values_perm, 3_int32, 1.0_real64, 3.0_real64, output_indices, &
                                             n_matches, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_sorted_index_range_query_expert_perm_bounds: n_values + 1", &
                        ARG_VALUES_PERM)
    end subroutine test_sorted_index_range_query_expert_perm_bounds

    !> What the expert tier is for: one index from build_sorted_index, reused across queries. Over
    !| [3, 1, 4, 2, 5, 7, 6, 9, 8, 10], [2.5, 7.5] gives values 3 to 7 at [1, 3, 5, 7, 6]; [1, 1]
    !| gives the 1 at [2]; [8.5, 100] gives 9 and 10 at [8, 10].
    subroutine test_sorted_index_range_query_expert_reuses_index()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN), output_indices(N_TEN), expected(N_TEN), n_matches, ierr

        values = TEN_VALUES
        call build_sorted_index(values, N_TEN, values_perm, ierr)
        call assert_err(ierr, ERR_OK, "test_sorted_index_range_query_expert_reuses_index: build, ierr")

        n_matches = UNWRITTEN_INT
        call sorted_index_range_query_expert(values, values_perm, N_TEN, 2.5_real64, 7.5_real64, output_indices, &
                                             n_matches, ierr)
        call assert_err(ierr, ERR_OK, "test_sorted_index_range_query_expert_reuses_index: [2.5, 7.5], ierr")
        call assert_equal_int(n_matches, 5_int32, "test_sorted_index_range_query_expert_reuses_index: [2.5, 7.5], n")
        expected(1:5) = [1, 3, 5, 7, 6]
        call assert_equal_array_int(output_indices, expected, 5_int32, &
                                    "test_sorted_index_range_query_expert_reuses_index: [2.5, 7.5]")

        n_matches = UNWRITTEN_INT
        call sorted_index_range_query_expert(values, values_perm, N_TEN, 1.0_real64, 1.0_real64, output_indices, &
                                             n_matches, ierr)
        call assert_err(ierr, ERR_OK, "test_sorted_index_range_query_expert_reuses_index: [1, 1], ierr")
        call assert_equal_int(n_matches, 1_int32, "test_sorted_index_range_query_expert_reuses_index: [1, 1], n")
        expected(1:1) = [2]
        call assert_equal_array_int(output_indices, expected, 1_int32, &
                                    "test_sorted_index_range_query_expert_reuses_index: [1, 1]")

        n_matches = UNWRITTEN_INT
        call sorted_index_range_query_expert(values, values_perm, N_TEN, 8.5_real64, 100.0_real64, output_indices, &
                                             n_matches, ierr)
        call assert_err(ierr, ERR_OK, "test_sorted_index_range_query_expert_reuses_index: [8.5, 100], ierr")
        call assert_equal_int(n_matches, 2_int32, "test_sorted_index_range_query_expert_reuses_index: [8.5, 100], n")
        expected(1:2) = [8, 10]
        call assert_equal_array_int(output_indices, expected, 2_int32, &
                                    "test_sorted_index_range_query_expert_reuses_index: [8.5, 100]")
    end subroutine test_sorted_index_range_query_expert_reuses_index
end module mod_test_sorted_index_range_query

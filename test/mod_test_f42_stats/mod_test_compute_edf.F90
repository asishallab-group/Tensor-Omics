!> The `compute_edf` cases, both tiers: the sorted unique values, the fraction of the values at or
!| below each, and `n_unique`, all exact (every expected fraction is k/n, which a division rounds
!| correctly; n is a power of two wherever that keeps the comment's numbers exact too). Arguments
!| are numbered as the wrappers' dummies: values 1, n_values 2, values_perm 3 (expert).
!|
!| Not pinned: what the outputs hold past `n_unique`, and what the expert tier returns for a
!| permutation that does not sort `values` (both undocumented).
module mod_test_compute_edf
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_stats, only: compute_edf, compute_edf_expert
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_stats_fixtures, only: UNWRITTEN_INT, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_compute_edf

    integer(int32), parameter :: ARG_VALUES = 1, ARG_N_VALUES = 2, ARG_VALUES_PERM = 3

contains

    !> Every case of `compute_edf` and `compute_edf_expert`.
    function get_all_tests_compute_edf() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_compute_edf_unsorted", test_compute_edf_unsorted)
        all_tests(2) = test_case("test_compute_edf_all_equal", test_compute_edf_all_equal)
        all_tests(3) = test_case("test_compute_edf_single_value", test_compute_edf_single_value)
        all_tests(4) = test_case("test_compute_edf_all_unique", test_compute_edf_all_unique)
        all_tests(5) = test_case("test_compute_edf_negative_values", test_compute_edf_negative_values)
        all_tests(6) = test_case("test_compute_edf_signed_zeros", test_compute_edf_signed_zeros)
        all_tests(7) = test_case("test_compute_edf_huge", test_compute_edf_huge)
        all_tests(8) = test_case("test_compute_edf_expert", test_compute_edf_expert)
        all_tests(9) = test_case("test_compute_edf_dimensions", test_compute_edf_dimensions)
        all_tests(10) = test_case("test_compute_edf_rejects_nan_and_inf", test_compute_edf_rejects_nan_and_inf)
        all_tests(11) = test_case("test_compute_edf_expert_perm_bounds", test_compute_edf_expert_perm_bounds)
        all_tests(12) = test_case("test_compute_edf_lowest_value", test_compute_edf_lowest_value)
        all_tests(13) = test_case("test_compute_edf_many_values", test_compute_edf_many_values)
    end function get_all_tests_compute_edf

    !> Checks ierr OK, `n_unique` and the first `n_unique` entries of both outputs, exactly.
    subroutine check_result(ierr, n_unique, unique_values, cdf_values, expected_unique, expected_cdf, msg)
        integer(int32), intent(in) :: ierr, n_unique
        real(real64), contiguous, intent(in) :: unique_values(:), cdf_values(:), expected_unique(:), expected_cdf(:)
        character(*), intent(in) :: msg

        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_int(n_unique, size(expected_unique, kind=int32), msg//": n_unique")
        if (n_unique /= size(expected_unique)) return
        call assert_equal_array_real(unique_values, expected_unique, n_unique, 0.0_real64, msg//": unique_values")
        call assert_equal_array_real(cdf_values, expected_cdf, n_unique, 0.0_real64, msg//": cdf_values")
    end subroutine check_result

    !> Calls the plain tier, which sorts for itself, and checks its result.
    subroutine check_edf(values, expected_unique, expected_cdf, msg)
        real(real64), contiguous, intent(in) :: values(:), expected_unique(:), expected_cdf(:)
        character(*), intent(in) :: msg
        real(real64) :: unique_values(size(values)), cdf_values(size(values))
        integer(int32) :: n_unique, ierr

        n_unique = UNWRITTEN_INT
        call compute_edf(values, size(values, kind=int32), unique_values, cdf_values, n_unique, ierr)
        call check_result(ierr, n_unique, unique_values, cdf_values, expected_unique, expected_cdf, msg)
    end subroutine check_edf

    !> Calls both tiers and checks that each refuses with `code`, naming argument `arg_pos`; the
    !| expert tier gets the identity permutation, which is in range for any n_values >= 1.
    subroutine check_refused(values, n_values, code, arg_pos, msg)
        real(real64), contiguous, intent(in) :: values(:)
        integer(int32), intent(in) :: n_values, code, arg_pos
        character(*), intent(in) :: msg
        real(real64) :: unique_values(size(values)), cdf_values(size(values))
        integer(int32) :: values_perm(size(values)), n_unique, ierr, i_value

        do i_value = 1, size(values)
            values_perm(i_value) = i_value
        end do
        call compute_edf(values, n_values, unique_values, cdf_values, n_unique, ierr)
        call assert_err(ierr, code, msg//" (plain)", arg_pos)
        call compute_edf_expert(values, n_values, values_perm, unique_values, cdf_values, n_unique, ierr)
        call assert_err(ierr, code, msg//" (expert)", arg_pos)
    end subroutine check_refused

    !> [3, 1, 2, 1]: the unique values 1, 2, 3 hold 2, 3 and 4 of the 4 values at or below them,
    !| so the fractions are 0.5, 0.75 and 1.
    subroutine test_compute_edf_unsorted()
        real(real64) :: values(4), expected_unique(3), expected_cdf(3)

        values = [3.0_real64, 1.0_real64, 2.0_real64, 1.0_real64]
        expected_unique = [1.0_real64, 2.0_real64, 3.0_real64]
        expected_cdf = [0.5_real64, 0.75_real64, 1.0_real64]
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_unsorted")
    end subroutine test_compute_edf_unsorted

    !> Four equal values are one unique value with fraction 1.
    subroutine test_compute_edf_all_equal()
        real(real64) :: values(4), expected_unique(1), expected_cdf(1)

        values = [2.5_real64, 2.5_real64, 2.5_real64, 2.5_real64]
        expected_unique = [2.5_real64]
        expected_cdf = [1.0_real64]
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_all_equal")
    end subroutine test_compute_edf_all_equal

    !> One value, n_values' last valid size, is its own EDF: 42 with fraction 1.
    subroutine test_compute_edf_single_value()
        real(real64) :: values(1), expected_unique(1), expected_cdf(1)

        values = [42.0_real64]
        expected_unique = [42.0_real64]
        expected_cdf = [1.0_real64]
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_single_value")
    end subroutine test_compute_edf_single_value

    !> Eight distinct values in shuffled order: the k-th smallest, k, has k of the 8 values at or
    !| below it, so all eight fractions k/8 are checked, exact eighths.
    subroutine test_compute_edf_all_unique()
        real(real64) :: values(8), expected_unique(8), expected_cdf(8)
        integer(int32) :: k

        values = [8.0_real64, 3.0_real64, 5.0_real64, 1.0_real64, 7.0_real64, 2.0_real64, 6.0_real64, 4.0_real64]
        do k = 1, 8
            expected_unique(k) = real(k, real64)
            expected_cdf(k) = real(k, real64)/8.0_real64
        end do
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_all_unique")
    end subroutine test_compute_edf_all_unique

    !> [-2, 0, -1, -2]: -2 twice, then -1 and 0, so 0.5, 0.75, 1.
    subroutine test_compute_edf_negative_values()
        real(real64) :: values(4), expected_unique(3), expected_cdf(3)

        values = [-2.0_real64, 0.0_real64, -1.0_real64, -2.0_real64]
        expected_unique = [-2.0_real64, -1.0_real64, 0.0_real64]
        expected_cdf = [0.5_real64, 0.75_real64, 1.0_real64]
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_negative_values")
    end subroutine test_compute_edf_negative_values

    !> -0.0 and 0.0 compare equal, so [0, -0, 1, -0] has two unique values, a zero with 3 of 4 at
    !| or below it, and 1. Which zero's sign is kept depends on how the sort orders the equal
    !| zeros, which nothing documents, so the comparison (==) does not look at the sign.
    subroutine test_compute_edf_signed_zeros()
        real(real64) :: values(4), expected_unique(2), expected_cdf(2)

        values = [0.0_real64, -0.0_real64, 1.0_real64, -0.0_real64]
        expected_unique = [0.0_real64, 1.0_real64]
        expected_cdf = [0.75_real64, 1.0_real64]
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_signed_zeros")
    end subroutine test_compute_edf_signed_zeros

    !> huge is an ordinary value: [huge, 0] gives 0 and huge at 0.5 and 1, and [huge, 0, huge, -1]
    !| gives -1, 0 and huge at 0.25, 0.5 and 1.
    subroutine test_compute_edf_huge()
        real(real64) :: two_values(2), two_unique(2), two_cdf(2)
        real(real64) :: four_values(4), three_unique(3), three_cdf(3)

        two_values = [huge(1.0_real64), 0.0_real64]
        two_unique = [0.0_real64, huge(1.0_real64)]
        two_cdf = [0.5_real64, 1.0_real64]
        call check_edf(two_values, two_unique, two_cdf, "test_compute_edf_huge: [huge, 0]")

        four_values = [huge(1.0_real64), 0.0_real64, huge(1.0_real64), -1.0_real64]
        three_unique = [-1.0_real64, 0.0_real64, huge(1.0_real64)]
        three_cdf = [0.25_real64, 0.5_real64, 1.0_real64]
        call check_edf(four_values, three_unique, three_cdf, "test_compute_edf_huge: [huge, 0, huge, -1]")
    end subroutine test_compute_edf_huge

    !> The expert tier takes the permutation as given: [3, 1, 2, 1] sorted by [2, 4, 3, 1] or by
    !| [4, 2, 3, 1] (the two ones swapped) gives test_compute_edf_unsorted's 1, 2, 3 at 0.5, 0.75, 1.
    subroutine test_compute_edf_expert()
        real(real64) :: values(4), unique_values(4), cdf_values(4), expected_unique(3), expected_cdf(3)
        integer(int32) :: values_perm(4), n_unique, ierr

        values = [3.0_real64, 1.0_real64, 2.0_real64, 1.0_real64]
        expected_unique = [1.0_real64, 2.0_real64, 3.0_real64]
        expected_cdf = [0.5_real64, 0.75_real64, 1.0_real64]

        values_perm = [2, 4, 3, 1]
        n_unique = UNWRITTEN_INT
        call compute_edf_expert(values, 4_int32, values_perm, unique_values, cdf_values, n_unique, ierr)
        call check_result(ierr, n_unique, unique_values, cdf_values, expected_unique, expected_cdf, &
                          "test_compute_edf_expert: [2, 4, 3, 1]")

        values_perm = [4, 2, 3, 1]
        n_unique = UNWRITTEN_INT
        call compute_edf_expert(values, 4_int32, values_perm, unique_values, cdf_values, n_unique, ierr)
        call check_result(ierr, n_unique, unique_values, cdf_values, expected_unique, expected_cdf, &
                          "test_compute_edf_expert: [4, 2, 3, 1]")
    end subroutine test_compute_edf_expert

    !> n_values is refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT) by both tiers, naming
    !| it; 1 is test_compute_edf_single_value.
    subroutine test_compute_edf_dimensions()
        real(real64) :: values(2)

        values = [1.0_real64, 2.0_real64]
        call check_refused(values, 0_int32, ERR_EMPTY_INPUT, ARG_N_VALUES, "test_compute_edf_dimensions: 0")
        call check_refused(values, -1_int32, ERR_INVALID_INPUT, ARG_N_VALUES, "test_compute_edf_dimensions: -1")
    end subroutine test_compute_edf_dimensions

    !> NaN, +Inf and -Inf in values are refused by both tiers (ERR_NAN_INF), naming it, in the
    !| first and in the last element.
    subroutine test_compute_edf_rejects_nan_and_inf()
        real(real64) :: values(3)
        integer(int32) :: i_value, position

        do i_value = 1, N_NON_FINITE
            do position = 1, 3, 2
                values = [1.0_real64, 2.0_real64, 3.0_real64]
                values(position) = non_finite_value(i_value)
                call check_refused(values, 3_int32, ERR_NAN_INF, ARG_VALUES, &
                                   "test_compute_edf_rejects_nan_and_inf: "//trim(NON_FINITE_NAMES(i_value))// &
                                   ", element "//position)
            end do
        end do
    end subroutine test_compute_edf_rejects_nan_and_inf

    !> Every entry of values_perm lies in [1, n_values]: 0 and n_values + 1 are refused, naming
    !| it. The permutation [1, 2, 3] of sorted values holds both 1 and n_values and is accepted.
    subroutine test_compute_edf_expert_perm_bounds()
        real(real64) :: values(3), unique_values(3), cdf_values(3), expected_unique(3), expected_cdf(3)
        integer(int32) :: values_perm(3), n_unique, ierr

        values = [1.0_real64, 2.0_real64, 4.0_real64]
        expected_unique = values
        expected_cdf = [1.0_real64/3.0_real64, 2.0_real64/3.0_real64, 1.0_real64]

        values_perm = [1, 2, 3]
        n_unique = UNWRITTEN_INT
        call compute_edf_expert(values, 3_int32, values_perm, unique_values, cdf_values, n_unique, ierr)
        call check_result(ierr, n_unique, unique_values, cdf_values, expected_unique, expected_cdf, &
                          "test_compute_edf_expert_perm_bounds: 1 and n_values")

        values_perm = [0, 2, 3]
        call compute_edf_expert(values, 3_int32, values_perm, unique_values, cdf_values, n_unique, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_compute_edf_expert_perm_bounds: 0", ARG_VALUES_PERM)
        values_perm = [1, 2, 4]
        call compute_edf_expert(values, 3_int32, values_perm, unique_values, cdf_values, n_unique, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_compute_edf_expert_perm_bounds: n_values + 1", ARG_VALUES_PERM)
    end subroutine test_compute_edf_expert_perm_bounds

    !> -huge, the lowest double, is a value like any other: [2, -huge, 1, -huge] gives -huge, 1 and
    !| 2 at 0.5, 0.75 and 1, and [-huge] alone is one value at fraction 1. (A regression case: a
    !| first value of -huge was taken for the start marker and not counted, so -huge was lost and
    !| the first fraction written to cdf_values(0).)
    subroutine test_compute_edf_lowest_value()
        real(real64) :: four_values(4), three_unique(3), three_cdf(3)
        real(real64) :: one_value(1), one_unique(1), one_cdf(1)

        four_values = [2.0_real64, -huge(1.0_real64), 1.0_real64, -huge(1.0_real64)]
        three_unique = [-huge(1.0_real64), 1.0_real64, 2.0_real64]
        three_cdf = [0.5_real64, 0.75_real64, 1.0_real64]
        call check_edf(four_values, three_unique, three_cdf, "test_compute_edf_lowest_value: [2, -huge, 1, -huge]")

        one_value = [-huge(1.0_real64)]
        one_unique = [-huge(1.0_real64)]
        one_cdf = [1.0_real64]
        call check_edf(one_value, one_unique, one_cdf, "test_compute_edf_lowest_value: [-huge]")
    end subroutine test_compute_edf_lowest_value

    !> 100 values, each of 1..50 twice, given from 50 down to 1 so the sort has work to do: 50
    !| unique values, the k-th with 2k of the 100 at or below it, so every fraction k/50 is checked
    !| (2k/100, which rounds as k/50 does: the same number).
    subroutine test_compute_edf_many_values()
        real(real64) :: values(100), expected_unique(50), expected_cdf(50)
        integer(int32) :: i_value, k

        do i_value = 1, 100
            values(i_value) = real(51 - (i_value + 1)/2, real64)
        end do
        do k = 1, 50
            expected_unique(k) = real(k, real64)
            expected_cdf(k) = real(k, real64)/50.0_real64
        end do
        call check_edf(values, expected_unique, expected_cdf, "test_compute_edf_many_values")
    end subroutine test_compute_edf_many_values
end module mod_test_compute_edf

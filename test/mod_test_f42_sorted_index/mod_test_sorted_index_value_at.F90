!> The `sorted_index_value_at` cases, both tiers: the value at a rank of the sorted index, the
!| position-th smallest of `values`. Every value case runs the plain tier, which sorts for itself,
!| and the expert tier, which is handed an index derived by hand; every expected value is one of the
!| inputs, so it is compared exactly. Arguments are numbered as the wrappers' dummies: values 1,
!| n_values 2, position 3 in the plain tier; values 1, values_perm 2, n_values 3, position 4 in the
!| expert one.
!|
!| Not pinned: `sorted_value` after a refusal (undocumented).
module mod_test_sorted_index_value_at
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_sorted_index, only: sorted_index_value_at, sorted_index_value_at_expert
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_sorted_index_fixtures, only: N_TEN, TEN_VALUES, TEN_INDEX, UNWRITTEN_REAL, N_NON_FINITE, &
                                                  NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_sorted_index_value_at

    integer(int32), parameter :: ARG_VALUES = 1, ARG_N_VALUES_PLAIN = 2, ARG_POSITION_PLAIN = 3, &
                                 ARG_VALUES_PERM = 2, ARG_N_VALUES_EXPERT = 3, ARG_POSITION_EXPERT = 4

contains

    !> Every case of `sorted_index_value_at` and `sorted_index_value_at_expert`.
    function get_all_tests_sorted_index_value_at() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(10))
        all_tests(1) = test_case("test_sorted_index_value_at_values", test_sorted_index_value_at_values)
        all_tests(2) = test_case("test_sorted_index_value_at_single_value", test_sorted_index_value_at_single_value)
        all_tests(3) = test_case("test_sorted_index_value_at_ties", test_sorted_index_value_at_ties)
        all_tests(4) = test_case("test_sorted_index_value_at_signed_zeros", test_sorted_index_value_at_signed_zeros)
        all_tests(5) = test_case("test_sorted_index_value_at_extremes", test_sorted_index_value_at_extremes)
        all_tests(6) = test_case("test_sorted_index_value_at_expert_takes_the_index_as_given", &
                                 test_sorted_index_value_at_expert_takes_the_index_as_given)
        all_tests(7) = test_case("test_sorted_index_value_at_position_bounds", test_sorted_index_value_at_position_bounds)
        all_tests(8) = test_case("test_sorted_index_value_at_dimensions", test_sorted_index_value_at_dimensions)
        all_tests(9) = test_case("test_sorted_index_value_at_rejects_nan_and_inf", &
                                 test_sorted_index_value_at_rejects_nan_and_inf)
        all_tests(10) = test_case("test_sorted_index_value_at_expert_perm_bounds", &
                                  test_sorted_index_value_at_expert_perm_bounds)
    end function get_all_tests_sorted_index_value_at

    !> Looks up `position` through both tiers, the expert one handed `values_perm`, and checks ierr
    !| OK and the value, exactly.
    subroutine check_value_at(values, values_perm, position, expected, msg)
        real(real64), contiguous, intent(in) :: values(:)
        integer(int32), contiguous, intent(in) :: values_perm(:)
        integer(int32), intent(in) :: position
        real(real64), intent(in) :: expected
        character(*), intent(in) :: msg
        real(real64) :: sorted_value
        integer(int32) :: ierr

        sorted_value = UNWRITTEN_REAL
        call sorted_index_value_at(values, size(values, kind=int32), position, sorted_value, ierr)
        call assert_err(ierr, ERR_OK, msg//" (plain): ierr")
        call assert_equal_real(sorted_value, expected, 0.0_real64, msg//" (plain)")

        sorted_value = UNWRITTEN_REAL
        call sorted_index_value_at_expert(values, values_perm, size(values, kind=int32), position, sorted_value, ierr)
        call assert_err(ierr, ERR_OK, msg//" (expert): ierr")
        call assert_equal_real(sorted_value, expected, 0.0_real64, msg//" (expert)")
    end subroutine check_value_at

    !> Looks up `position` through both tiers with `n_values` and checks that each refuses with
    !| `code`, naming argument `arg_pos_plain` in the plain tier and `arg_pos_expert` in the expert
    !| one. The expert tier is handed the identity, which is in range for any n_values up to
    !| size(values).
    subroutine check_refused(values, n_values, position, code, arg_pos_plain, arg_pos_expert, msg)
        real(real64), contiguous, intent(in) :: values(:)
        integer(int32), intent(in) :: n_values, position, code, arg_pos_plain, arg_pos_expert
        character(*), intent(in) :: msg
        integer(int32) :: values_perm(size(values)), ierr, k
        real(real64) :: sorted_value

        do k = 1, size(values)
            values_perm(k) = k
        end do
        call sorted_index_value_at(values, n_values, position, sorted_value, ierr)
        call assert_err(ierr, code, msg//" (plain)", arg_pos_plain)
        call sorted_index_value_at_expert(values, values_perm, n_values, position, sorted_value, ierr)
        call assert_err(ierr, code, msg//" (expert)", arg_pos_expert)
    end subroutine check_refused

    !> [3, 1, 4, 2, 5, 7, 6, 9, 8, 10] holds the numbers 1 to 10, so the value at rank k is k: rank 1
    !| (the first valid position) is 1, rank 3 is 3, rank 7 is 7, and rank 10 (n_values, the last
    !| valid one) is 10. Ranks 1, 3 and 7 differ from values(position) (3, 4, 6), so a lookup that
    !| skips the index shows.
    subroutine test_sorted_index_value_at_values()
        real(real64) :: values(N_TEN)
        integer(int32) :: values_perm(N_TEN)

        values = TEN_VALUES
        values_perm = TEN_INDEX
        call check_value_at(values, values_perm, 1_int32, 1.0_real64, "test_sorted_index_value_at_values: rank 1")
        call check_value_at(values, values_perm, 3_int32, 3.0_real64, "test_sorted_index_value_at_values: rank 3")
        call check_value_at(values, values_perm, 7_int32, 7.0_real64, "test_sorted_index_value_at_values: rank 7")
        call check_value_at(values, values_perm, N_TEN, 10.0_real64, "test_sorted_index_value_at_values: rank 10")
    end subroutine test_sorted_index_value_at_values

    !> [42] (n_values 1, its last valid size): rank 1 is 42.
    subroutine test_sorted_index_value_at_single_value()
        real(real64) :: values(1)
        integer(int32) :: values_perm(1)

        values = [42.0_real64]
        values_perm = [1]
        call check_value_at(values, values_perm, 1_int32, 42.0_real64, "test_sorted_index_value_at_single_value")
    end subroutine test_sorted_index_value_at_single_value

    !> [2, 1, 2, 3, 2] ascends as 1, 2, 2, 2, 3, whichever of the equal values comes first: rank 1 is
    !| 1, ranks 2 to 4 are 2, rank 5 is 3. The expert tier gets [2, 1, 3, 5, 4], one index that sorts it.
    subroutine test_sorted_index_value_at_ties()
        real(real64) :: values(5), expected_values(5)
        integer(int32) :: values_perm(5), position

        values = [2.0_real64, 1.0_real64, 2.0_real64, 3.0_real64, 2.0_real64]
        values_perm = [2, 1, 3, 5, 4]
        expected_values = [1.0_real64, 2.0_real64, 2.0_real64, 2.0_real64, 3.0_real64]
        do position = 1, 5
            call check_value_at(values, values_perm, position, expected_values(position), &
                                "test_sorted_index_value_at_ties: rank "//position)
        end do
    end subroutine test_sorted_index_value_at_ties

    !> -0.0 and 0.0 are one value: [0, -0, 1] gives a zero at ranks 1 and 2 (compared with a
    !| tolerance of 0, which takes either sign) and 1 at rank 3. The expert tier gets [1, 2, 3].
    subroutine test_sorted_index_value_at_signed_zeros()
        real(real64) :: values(3)
        integer(int32) :: values_perm(3)

        values = [0.0_real64, -0.0_real64, 1.0_real64]
        values_perm = [1, 2, 3]
        call check_value_at(values, values_perm, 1_int32, 0.0_real64, "test_sorted_index_value_at_signed_zeros: rank 1")
        call check_value_at(values, values_perm, 2_int32, 0.0_real64, "test_sorted_index_value_at_signed_zeros: rank 2")
        call check_value_at(values, values_perm, 3_int32, 1.0_real64, "test_sorted_index_value_at_signed_zeros: rank 3")
    end subroutine test_sorted_index_value_at_signed_zeros

    !> [huge, -huge, 0, tiny, -tiny] ascends as -huge, -tiny, 0, tiny, huge, by the index
    !| [2, 5, 3, 4, 1].
    subroutine test_sorted_index_value_at_extremes()
        real(real64) :: values(5), expected_values(5)
        integer(int32) :: values_perm(5), position

        values = [huge(1.0_real64), -huge(1.0_real64), 0.0_real64, tiny(1.0_real64), -tiny(1.0_real64)]
        values_perm = [2, 5, 3, 4, 1]
        expected_values = [-huge(1.0_real64), -tiny(1.0_real64), 0.0_real64, tiny(1.0_real64), huge(1.0_real64)]
        do position = 1, 5
            call check_value_at(values, values_perm, position, expected_values(position), &
                                "test_sorted_index_value_at_extremes: rank "//position)
        end do
    end subroutine test_sorted_index_value_at_extremes

    !> The expert tier reads the index it is handed as it is, as documented: over [3, 1, 2], the
    !| identity [1, 2, 3] does not sort it, and rank 1 gives 3, the value its first entry points to,
    !| not the smallest.
    subroutine test_sorted_index_value_at_expert_takes_the_index_as_given()
        real(real64) :: values(3), sorted_value
        integer(int32) :: values_perm(3), ierr

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        values_perm = [1, 2, 3]
        sorted_value = UNWRITTEN_REAL
        call sorted_index_value_at_expert(values, values_perm, 3_int32, 1_int32, sorted_value, ierr)
        call assert_err(ierr, ERR_OK, "test_sorted_index_value_at_expert_takes_the_index_as_given: ierr")
        call assert_equal_real(sorted_value, 3.0_real64, 0.0_real64, &
                               "test_sorted_index_value_at_expert_takes_the_index_as_given")
    end subroutine test_sorted_index_value_at_expert_takes_the_index_as_given

    !> position lies in [1, n_values]: 0 and n_values + 1 are refused by both tiers as
    !| ERR_INVALID_INPUT, naming it; 1 and n_values are test_sorted_index_value_at_values.
    subroutine test_sorted_index_value_at_position_bounds()
        real(real64) :: values(3)

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        call check_refused(values, 3_int32, 0_int32, ERR_INVALID_INPUT, ARG_POSITION_PLAIN, ARG_POSITION_EXPERT, &
                           "test_sorted_index_value_at_position_bounds: 0")
        call check_refused(values, 3_int32, 4_int32, ERR_INVALID_INPUT, ARG_POSITION_PLAIN, ARG_POSITION_EXPERT, &
                           "test_sorted_index_value_at_position_bounds: n_values + 1")
    end subroutine test_sorted_index_value_at_position_bounds

    !> n_values is refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT) by both tiers, naming
    !| it; 1 is test_sorted_index_value_at_single_value.
    subroutine test_sorted_index_value_at_dimensions()
        real(real64) :: values(3)

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        call check_refused(values, 0_int32, 1_int32, ERR_EMPTY_INPUT, ARG_N_VALUES_PLAIN, ARG_N_VALUES_EXPERT, &
                           "test_sorted_index_value_at_dimensions: 0")
        call check_refused(values, -1_int32, 1_int32, ERR_INVALID_INPUT, ARG_N_VALUES_PLAIN, ARG_N_VALUES_EXPERT, &
                           "test_sorted_index_value_at_dimensions: -1")
    end subroutine test_sorted_index_value_at_dimensions

    !> NaN, +Inf and -Inf in values are refused by both tiers (ERR_NAN_INF), naming values, in the
    !| first and in the last element.
    subroutine test_sorted_index_value_at_rejects_nan_and_inf()
        real(real64) :: values(3)
        integer(int32) :: i_value, position

        do i_value = 1, N_NON_FINITE
            do position = 1, 3, 2
                values = [3.0_real64, 1.0_real64, 2.0_real64]
                values(position) = non_finite_value(i_value)
                call check_refused(values, 3_int32, 2_int32, ERR_NAN_INF, ARG_VALUES, ARG_VALUES, &
                                   "test_sorted_index_value_at_rejects_nan_and_inf: "// &
                                   trim(NON_FINITE_NAMES(i_value))//", element "//position)
            end do
        end do
    end subroutine test_sorted_index_value_at_rejects_nan_and_inf

    !> Every entry of values_perm lies in [1, n_values], not only the one looked up: over [3, 1, 2],
    !| [2, 3, 1] sorts it and holds 1 and n_values, accepted (rank 2 is 2); an entry of 0 or of
    !| n_values + 1 is refused as ERR_INVALID_INPUT, naming values_perm, even where rank 1 does not
    !| read it.
    subroutine test_sorted_index_value_at_expert_perm_bounds()
        real(real64) :: values(3), sorted_value
        integer(int32) :: values_perm(3), ierr

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        values_perm = [2, 3, 1]
        sorted_value = UNWRITTEN_REAL
        call sorted_index_value_at_expert(values, values_perm, 3_int32, 2_int32, sorted_value, ierr)
        call assert_err(ierr, ERR_OK, "test_sorted_index_value_at_expert_perm_bounds: 1 and n_values, ierr")
        call assert_equal_real(sorted_value, 2.0_real64, 0.0_real64, &
                               "test_sorted_index_value_at_expert_perm_bounds: 1 and n_values")

        values_perm = [2, 3, 0]
        call sorted_index_value_at_expert(values, values_perm, 3_int32, 1_int32, sorted_value, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_sorted_index_value_at_expert_perm_bounds: 0", ARG_VALUES_PERM)
        values_perm = [2, 4, 1]
        call sorted_index_value_at_expert(values, values_perm, 3_int32, 1_int32, sorted_value, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_sorted_index_value_at_expert_perm_bounds: n_values + 1", &
                        ARG_VALUES_PERM)
    end subroutine test_sorted_index_value_at_expert_perm_bounds
end module mod_test_sorted_index_value_at

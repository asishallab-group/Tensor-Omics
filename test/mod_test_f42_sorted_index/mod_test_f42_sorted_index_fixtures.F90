!> What the children of the `f42_sorted_index` suite share: the ten values most cases query, the
!| index that sorts them, the value an output holds before a call, and the three non-finite values
!| every procedure has to refuse.
module mod_test_f42_sorted_index_fixtures
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
    implicit none
    private
    public :: N_TEN, TEN_VALUES, TEN_INDEX, UNWRITTEN_INT, UNWRITTEN_REAL, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value

    !> How many values `TEN_VALUES` holds.
    integer(int32), parameter :: N_TEN = 10
    !> The numbers 1 to 10, shuffled: every value is distinct and a whole number, so every query
    !| result can be read off by hand.
    real(real64), parameter :: TEN_VALUES(N_TEN) = [3.0_real64, 1.0_real64, 4.0_real64, 2.0_real64, 5.0_real64, &
                                                    7.0_real64, 6.0_real64, 9.0_real64, 8.0_real64, 10.0_real64]
    !> The index that sorts `TEN_VALUES`: the positions of 1, 2, ..., 10 in it. The only one, since
    !| the values are distinct.
    integer(int32), parameter :: TEN_INDEX(N_TEN) = [2, 4, 1, 3, 5, 7, 6, 9, 8, 10]

    !> What an integer output (`n_matches`, an index entry) holds before a call, so that a procedure
    !| that never writes it shows. No expected value in this suite equals it.
    integer(int32), parameter :: UNWRITTEN_INT = -777_int32
    !> What a real output holds before a call; no expected value equals it either.
    real(real64), parameter :: UNWRITTEN_REAL = -777.0_real64

    !> How many non-finite values `non_finite_value` hands out.
    integer(int32), parameter :: N_NON_FINITE = 3
    !> The names of the non-finite values, for the assertion messages.
    character(*), parameter :: NON_FINITE_NAMES(N_NON_FINITE) = ["NaN ", "+Inf", "-Inf"]

contains

    !> The `i_value`-th non-finite value: NaN, +Inf, -Inf.
    function non_finite_value(i_value) result(value)
        integer(int32), intent(in) :: i_value
        real(real64) :: value

        select case (i_value)
        case (1)
            value = ieee_value(1.0_real64, ieee_quiet_nan)
        case (2)
            value = ieee_value(1.0_real64, ieee_positive_inf)
        case default
            value = ieee_value(1.0_real64, ieee_negative_inf)
        end select
    end function non_finite_value
end module mod_test_f42_sorted_index_fixtures

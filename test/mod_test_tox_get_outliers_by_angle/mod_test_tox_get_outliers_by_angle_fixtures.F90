!> What the children of the `tox_get_outliers_by_angle` suite share: the tolerances, the NaN and
!| infinity the input checks feed in, the values an output holds before a call, the vectors and
!| family assignments several cases pass, the documented sentinels and defaults, and an
!| assertion that every entry of an array is finite.
module mod_test_tox_get_outliers_by_angle_fixtures
    use asserts, only: assert_true
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: TOL_ULP, TOL_CHAIN, NAN_VALUE, INF_VALUE, UNWRITTEN, UNWRITTEN_INT, ZERO_DIRECTION, DIAGONAL_DIRECTION, &
              ONE_FAMILY_OF_THREE, ANGULAR_DEVIATIONS_SENTINEL, ANGULAR_DISPERSION_SENTINEL, RELATIVE_SENTINEL, &
              FAMILY_MEAN_ANGLE_SENTINEL, MIN_DISPERSION_DEFAULT, MAX_DISPERSION_DEFAULT, MAX_DISPERSION_LIMIT, &
              assert_all_finite

    !> A few units in the last place of an O(1) value: the rounding of one transcendental
    !| function call, or of `PI` itself
    real(real64), parameter :: TOL_ULP = 1.0e-15_real64
    !> Where several rounded operations stack up (a sum of sines, a logarithm of a rounded sum)
    real(real64), parameter :: TOL_CHAIN = 1.0e-13_real64

    !> A quiet NaN and positive infinity by their IEEE 754 bit patterns, as constants: an array
    !| constructor holding them then needs no temporary
    real(real64), parameter :: NAN_VALUE = transfer(int(z'7FF8000000000000', int64), 1.0_real64)
    real(real64), parameter :: INF_VALUE = transfer(int(z'7FF0000000000000', int64), 1.0_real64)

    real(real64), parameter :: UNWRITTEN = 777.0_real64
    integer(int32), parameter :: UNWRITTEN_INT = -777_int32

    !> The zero vector, which a family without a direction gets, and the unit diagonal (1, 1)/sqrt(2),
    !| the direction of several two-axis families in the cases
    real(real64), parameter :: ZERO_DIRECTION(2) = 0.0_real64
    real(real64), parameter :: DIAGONAL_DIRECTION(2) = [1.0_real64, 1.0_real64]/sqrt(2.0_real64)
    !> Three genes of the one family 1
    integer(int32), parameter :: ONE_FAMILY_OF_THREE(3) = 1

    ! The sentinels and defaults the implementation documents, repeated here on purpose: they are
    ! the published contract, and a change to one in the implementation must fail this suite
    real(real64), parameter :: ANGULAR_DEVIATIONS_SENTINEL = -1.0_real64
    real(real64), parameter :: ANGULAR_DISPERSION_SENTINEL = -1.0_real64
    real(real64), parameter :: RELATIVE_SENTINEL = -1.0_real64
    real(real64), parameter :: FAMILY_MEAN_ANGLE_SENTINEL = -4.0_real64

    real(real64), parameter :: MIN_DISPERSION_DEFAULT = 0.0_real64
    real(real64), parameter :: MAX_DISPERSION_DEFAULT = sqrt(-2.0_real64*log(0.5_real64))
    real(real64), parameter :: MAX_DISPERSION_LIMIT = 5.0_real64

contains

    !> Assert that no entry of a real array is NaN or infinite.
    subroutine assert_all_finite(values, n, msg)
        integer(int32), intent(in) :: n
        real(real64), intent(in) :: values(n)
        character(*), intent(in) :: msg

        call assert_true(all(ieee_is_finite(values)), msg//": all finite")
    end subroutine assert_all_finite
end module mod_test_tox_get_outliers_by_angle_fixtures

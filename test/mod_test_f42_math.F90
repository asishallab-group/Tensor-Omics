!> Unit test suite for the angle and logarithm helpers of f42_math_impl: `wrap_angle`,
!| `angular_distance`, `one_minus_cosine` and `log_one_minus`.
!|
!| Expected values are derived by hand in the comments. Where a value is not exact, the reference
!| is the true value rounded to double precision -- for `log_one_minus` computed to 60 digits
!| (Python `decimal`, `(1 - Decimal(x)).ln()`, `x` taken exactly) -- and the tolerance is stated
!| in units in the last place. Every comparison is written so that a NaN fails it.
module mod_test_f42_math
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_math_impl, only: PI, wrap_angle, angular_distance, one_minus_cosine, log_one_minus
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_f42_math

    !> A few units in the last place of an O(1) value: the rounding of one transcendental
    !| function call, or of `PI` itself
    real(real64), parameter :: TOL_ULP = 1.0e-15_real64
    real(real64), parameter :: EPS = epsilon(1.0_real64)

contains

    function get_all_tests_f42_math() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(7))
        all_tests(1) = test_case("test_wrap_angle", test_wrap_angle)
        all_tests(2) = test_case("test_angular_distance", test_angular_distance)
        all_tests(3) = test_case("test_one_minus_cosine", test_one_minus_cosine)
        all_tests(4) = test_case("test_log_one_minus_small", test_log_one_minus_small)
        all_tests(5) = test_case("test_log_one_minus_correctly_rounded", test_log_one_minus_correctly_rounded)
        all_tests(6) = test_case("test_log_one_minus_near_1e_3", test_log_one_minus_near_1e_3)
        all_tests(7) = test_case("test_log_one_minus_large", test_log_one_minus_large)
    end function get_all_tests_f42_math

    !> `abs(actual - expected) <= tol`, which a NaN fails
    subroutine assert_close(actual, expected, tol, msg)
        real(real64), intent(in) :: actual, expected, tol
        character(*), intent(in) :: msg

        call assert_true(abs(actual - expected) <= tol, msg//": got "//actual//", expected "//expected)
    end subroutine assert_close

    !> `actual` equals `expected` to the last bit (+0 and -0 alike), which a NaN fails
    subroutine assert_exact(actual, expected, msg)
        real(real64), intent(in) :: actual, expected
        character(*), intent(in) :: msg

        call assert_true(abs(actual - expected) <= 0.0_real64, msg//": got "//actual//", expected "//expected)
    end subroutine assert_exact

    !> wrap_angle maps into (-pi, pi]: pi and -pi both give pi, and a full turn is removed.
    subroutine test_wrap_angle()
        real(real64) :: just_above_pi, wrapped

        ! PI - modulo(PI - x, 2*PI) with x = 0: modulo(PI, 2*PI) = PI, so 0 exactly
        call assert_equal_real(wrap_angle(0.0_real64), 0.0_real64, 0.0_real64, "wrap(0)")
        ! x = PI: modulo(0, 2*PI) = 0, so PI exactly
        call assert_equal_real(wrap_angle(PI), PI, 0.0_real64, "wrap(pi) stays pi")
        ! x = -PI: modulo(2*PI, 2*PI) = 0, so PI exactly -- the interval is open at -pi
        call assert_equal_real(wrap_angle(-PI), PI, 0.0_real64, "wrap(-pi) is pi")
        ! x = PI/2: modulo(PI/2, 2*PI) = PI/2, so PI/2 exactly (halving is exact)
        call assert_equal_real(wrap_angle(PI/2), PI/2, 0.0_real64, "wrap(pi/2)")
        call assert_equal_real(wrap_angle(-PI/2), -PI/2, TOL_ULP, "wrap(-pi/2)")
        ! a full turn is removed: 3*pi/2 is -pi/2, 2*pi is 0, 3*pi is pi, -3*pi/2 is pi/2
        call assert_equal_real(wrap_angle(3*PI/2), -PI/2, TOL_ULP, "wrap(3pi/2)")
        call assert_equal_real(wrap_angle(2*PI), 0.0_real64, TOL_ULP, "wrap(2pi)")
        call assert_equal_real(wrap_angle(3*PI), PI, TOL_ULP, "wrap(3pi)")
        call assert_equal_real(wrap_angle(-3*PI/2), PI/2, TOL_ULP, "wrap(-3pi/2)")

        ! an angle already in (-pi, pi] comes back unchanged, to the last bit
        call assert_equal_real(wrap_angle(-1.0e-20_real64), -1.0e-20_real64, 0.0_real64, "wrap(-1e-20) unchanged")
        call assert_equal_real(wrap_angle(nearest(-PI, 1.0_real64)), nearest(-PI, 1.0_real64), 0.0_real64, &
                               "wrap(-pi + ulp) unchanged")
        call assert_equal_real(wrap_angle(0.7_real64), 0.7_real64, 0.0_real64, "wrap(0.7) unchanged")

        ! one ulp beyond pi is the same direction as pi: rounding may land it on exactly -pi,
        ! which must come back as pi, never below or at -pi
        just_above_pi = nearest(PI, 1.0_real64)
        wrapped = wrap_angle(just_above_pi)
        call assert_true(wrapped > -PI, "wrap(pi + ulp) is inside (-pi, pi]")
        call assert_true(wrapped <= PI, "wrap(pi + ulp) is at most pi")
        call assert_equal_real(abs(wrapped), PI, TOL_ULP, "wrap(pi + ulp) is next to +-pi")
    end subroutine test_wrap_angle

    !> The distance goes around the circle: never more than pi, the same both ways.
    subroutine test_angular_distance()
        real(real64) :: near_pi

        ! equal angles: 0 exactly
        call assert_exact(angular_distance(1.0_real64, 1.0_real64), 0.0_real64, "equal angles")
        ! pi and 0 are pi apart both ways: pi - 0 = pi stays pi; 0 - pi = -pi wraps to pi
        call assert_exact(angular_distance(PI, 0.0_real64), PI, "pi from 0")
        call assert_exact(angular_distance(0.0_real64, PI), PI, "0 from pi")
        ! across the seam: a = fl(pi - 0.1) and -a are 2a apart one way, 2 pi - 2a = 0.2 the other
        near_pi = PI - 0.1_real64
        call assert_close(angular_distance(near_pi, -near_pi), 0.2_real64, TOL_ULP, "across +pi")
        call assert_close(angular_distance(-near_pi, near_pi), 0.2_real64, TOL_ULP, "across -pi")
        ! pi and -pi/2: 3 pi/2 one way, pi/2 the other
        call assert_close(angular_distance(PI, -PI/2), PI/2, TOL_ULP, "pi from -pi/2")
        ! 3 and -3: 6 one way, 2 pi - 6 = 0.28318530717958623 the other
        call assert_close(angular_distance(3.0_real64, -3.0_real64), 0.28318530717958623_real64, TOL_ULP, &
                          "3 from -3")
        ! inside the half circle nothing wraps: 0.3 - 0.1 rounds to 0.19999999999999998
        call assert_exact(angular_distance(0.3_real64, 0.1_real64), 0.3_real64 - 0.1_real64, "0.3 from 0.1")
        call assert_exact(angular_distance(0.1_real64, 0.3_real64), 0.3_real64 - 0.1_real64, "0.1 from 0.3")
    end subroutine test_angular_distance

    !> 2 sin^2(x/2) keeps the small values that 1 - cos x rounds to zero.
    subroutine test_one_minus_cosine()
        ! 0 exactly
        call assert_exact(one_minus_cosine(0.0_real64), 0.0_real64, "x = 0")
        ! 1 - cos(1e-10) = 5e-21 (1 - 1e-20/12 + ...): cos(1e-10) rounds to 1, so the naive form
        ! gives 0. sin(5e-11) = 5e-11 to double precision; squaring and doubling add two roundings
        call assert_close(one_minus_cosine(1.0e-10_real64), 5.0e-21_real64, 4*EPS*5.0e-21_real64, "x = 1e-10")
        call assert_close(one_minus_cosine(-1.0e-10_real64), 5.0e-21_real64, 4*EPS*5.0e-21_real64, "x = -1e-10")
        ! 1 - cos(1e-4) = x^2/2 - x^4/24 + x^6/720 = 5e-9 - 4.1666...e-18 + 1.4e-27
        call assert_close(one_minus_cosine(1.0e-4_real64), 4.9999999958333333e-9_real64, 4*EPS*5.0e-9_real64, &
                          "x = 1e-4")
        ! large angles: 1 - cos(pi/2) = 1, 1 - cos(2 pi/3) = 3/2, 1 - cos(pi) = 2, 1 - cos(3 pi/2) = 1
        call assert_close(one_minus_cosine(PI/2), 1.0_real64, TOL_ULP, "x = pi/2")
        call assert_close(one_minus_cosine(2*PI/3), 1.5_real64, 2*TOL_ULP, "x = 2 pi/3")
        call assert_close(one_minus_cosine(PI), 2.0_real64, 2*TOL_ULP, "x = pi")
        call assert_close(one_minus_cosine(3*PI/2), 1.0_real64, 2*TOL_ULP, "x = 3 pi/2")
    end subroutine test_one_minus_cosine

    !> Small x: the series keeps every digit that 1 - x would round away.
    subroutine test_log_one_minus_small()
        real(real64) :: x

        ! 0 exactly, and a tiny x gives -x exactly: below half an ulp of 1, log1p is its argument
        call assert_exact(log_one_minus(0.0_real64), 0.0_real64, "x = 0")
        call assert_exact(log_one_minus(1.0e-300_real64), -1.0e-300_real64, "x = 1e-300")
        ! ln(1 - 1e-8) = -1.00000000500000003e-8; a plain log(1 - 1e-8) could be off by up to 1e-8 relative
        x = 1.0e-8_real64
        call assert_close(log_one_minus(x), -1.0000000050000001e-8_real64, 2*spacing(1.0e-8_real64), "x = 1e-8")
        ! x = 2^-30: ln(1 - x) = -9.313225750491594e-10 (reference to 60 digits)
        x = 2.0_real64**(-30)
        call assert_close(log_one_minus(x), -9.313225750491594e-10_real64, 2*spacing(9.3e-10_real64), "x = 2^-30")
    end subroutine test_log_one_minus_small

    !> At the three x below -- k * 2^-34, exact -- the result is the correctly rounded ln(1 - x).
    subroutine test_log_one_minus_correctly_rounded()
        integer(int32), parameter :: n_points = 3
        real(real64), parameter :: k(n_points) = [16300343.0_real64, 16301379.0_real64, 16302485.0_real64]
        ! ln(1 - k * 2^-34), correctly rounded
        real(real64), parameter :: expected(n_points) = [-0.0009492552383447765_real64, &
                                                         -0.0009493155987535507_real64, &
                                                         -0.0009493800375723441_real64]
        integer(int32) :: i_point

        do i_point = 1, n_points
            call assert_exact(log_one_minus(k(i_point)*2.0_real64**(-34)), expected(i_point), &
                              "correctly rounded at k = "//k(i_point))
        end do
    end subroutine test_log_one_minus_correctly_rounded

    !> Around x = 1e-3, where 1 - x rounds: the rounding would move ln(1 - x) by as much as
    !| 5.6e-17 again, relative 5.6e-14, had log1p not corrected for it.
    subroutine test_log_one_minus_near_1e_3()
        real(real64) :: x_below

        ! ln(1 - 1e-3) = -0.0010005003335835335; one ulp lower, -0.0010005003335835333
        x_below = nearest(1.0e-3_real64, -1.0_real64)
        call assert_close(log_one_minus(x_below), -0.0010005003335835333_real64, 2*spacing(1.0e-3_real64), &
                          "just below 1e-3")
        call assert_close(log_one_minus(1.0e-3_real64), -0.0010005003335835335_real64, 6.0e-17_real64, "x = 1e-3")
    end subroutine test_log_one_minus_near_1e_3

    !> Large x, up to the largest below 1.
    subroutine test_log_one_minus_large()
        ! ln(1/2) = -ln 2 = -0.6931471805599453; ln(3/4) = -0.2876820724517809
        call assert_close(log_one_minus(0.5_real64), -0.6931471805599453_real64, TOL_ULP, "x = 1/2")
        call assert_close(log_one_minus(0.25_real64), -0.2876820724517809_real64, TOL_ULP, "x = 1/4")
        ! the largest x below 1: 1 - x = 2^-53 exactly, ln(2^-53) = -53 ln 2 = -36.7368005696771
        call assert_close(log_one_minus(nearest(1.0_real64, -1.0_real64)), -36.7368005696771_real64, 1.0e-13_real64, &
                          "x = 1 - 2^-53")
    end subroutine test_log_one_minus_large
end module mod_test_f42_math

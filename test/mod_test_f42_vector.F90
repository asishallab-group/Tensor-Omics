!> Unit test suite for the overflow-safe direction and angle of f42_vector_impl: `has_direction`
!| and `angle_to_direction`. `scaled_length`, which both build on, is tested in the
!| `f42_reductions` suite with the other reductions.
!|
!| Expected values are derived by hand in the comments. Most are exact: the scaling is by a
!| power of two, so a scaled vector is the vector with a shifted exponent, and a vector and a
!| power-of-two multiple of it have the same unit vector to the last bit. A tolerance appears only
!| where `atan2` or the rounded `PI` stands between input and value. Every comparison is written so
!| that a NaN fails it.
module mod_test_f42_vector
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_math_impl, only: PI
    use f42_vector_impl, only: has_direction, angle_to_direction
    use test_suite, only: test_case
    use floating_point_environment, only: reads_subnormal_inputs
    implicit none
    private
    public :: get_all_tests_f42_vector

    !> A few units in the last place of an O(1) value: the rounding of one `atan2`, or of `PI`
    real(real64), parameter :: TOL_ULP = 1.0e-15_real64
    real(real64), parameter :: EPS = epsilon(1.0_real64)
    !> The smallest normal number, and one below it that is subnormal
    real(real64), parameter :: SMALLEST_NORMAL = tiny(1.0_real64)
    real(real64), parameter :: SUBNORMAL = tiny(1.0_real64)/4

contains

    function get_all_tests_f42_vector() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_has_direction", test_has_direction)
        all_tests(2) = test_case("test_angle_to_direction_exact", test_angle_to_direction_exact)
        all_tests(3) = test_case("test_angle_to_direction_near_0_and_pi", test_angle_to_direction_near_0_and_pi)
        all_tests(4) = test_case("test_angle_to_direction_extreme_magnitudes", test_angle_to_direction_extreme_magnitudes)
        all_tests(5) = test_case("test_angle_to_direction_without_direction", test_angle_to_direction_without_direction)
        all_tests(6) = test_case("test_angle_to_direction_subnormal", test_angle_to_direction_subnormal)
    end function get_all_tests_f42_vector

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

    !> Every vector but the zero vector has a direction, one made only of subnormal numbers too,
    !| unless the build reads those as zero.
    subroutine test_has_direction()
        real(real64), parameter :: zero_vector(3) = 0.0_real64, minus_zero_vector(2) = [-0.0_real64, 0.0_real64]
        real(real64), parameter :: all_subnormal(2) = [SUBNORMAL, -SUBNORMAL]
        real(real64), parameter :: largest_subnormal(1) = [nearest(SMALLEST_NORMAL, -1.0_real64)]
        real(real64), parameter :: smallest_normal_vector(1) = [SMALLEST_NORMAL]
        real(real64), parameter :: subnormal_beside_1e_300(3) = [0.0_real64, SUBNORMAL, 1.0e-300_real64]
        real(real64), parameter :: huge_minus_huge(2) = [huge(1.0_real64), -huge(1.0_real64)]
        real(real64), parameter :: three_four(2) = [3.0_real64, 4.0_real64]
        logical :: subnormals_read

        subnormals_read = reads_subnormal_inputs()
        call assert_false(has_direction(3, zero_vector), "zero vector")
        call assert_false(has_direction(2, minus_zero_vector), "-0 vector")
        call assert_true(has_direction(2, all_subnormal) .eqv. subnormals_read, "all subnormal")
        call assert_true(has_direction(1, largest_subnormal) .eqv. subnormals_read, "largest subnormal")
        call assert_true(has_direction(1, smallest_normal_vector), "smallest normal")
        call assert_true(has_direction(3, subnormal_beside_1e_300), "subnormal beside 1e-300")
        call assert_true(has_direction(2, huge_minus_huge), "(huge, -huge)")
        call assert_true(has_direction(2, three_four), "(3, 4)")
    end subroutine test_has_direction

    !> Identical, power-of-two multiple and antipodal directions give 0 and pi to the last bit.
    subroutine test_angle_to_direction_exact()
        real(real64), parameter :: v(3) = [1.0_real64, 2.0_real64, 3.0_real64]
        real(real64), parameter :: three_four(2) = [3.0_real64, 4.0_real64]
        real(real64), parameter :: v_times_2_40(3) = v*2.0_real64**40, v_times_2_600(3) = v*2.0_real64**600
        real(real64), parameter :: v_times_2_minus_700(3) = v*2.0_real64**(-700), minus_2_v(3) = -2*v
        real(real64), parameter :: e1(2) = [1.0_real64, 0.0_real64], five_e2(2) = [0.0_real64, 5.0_real64]
        real(real64), parameter :: at_60_degrees(2) = [0.5_real64, sqrt(3.0_real64)/2]

        ! u = v: |u - v| = 0, so 2 atan2(0, 2) = 0
        call assert_exact(angle_to_direction(3, v, v), 0.0_real64, "identical")
        call assert_exact(angle_to_direction(2, three_four, three_four), 0.0_real64, "identical (3, 4)")
        ! power-of-two multiples have the same unit vector, unscaled (2^40), across the
        ! scale-down boundary (2^600) and across the scale-up boundary (2^-700)
        call assert_exact(angle_to_direction(3, v, v_times_2_40), 0.0_real64, "v and v * 2^40")
        call assert_exact(angle_to_direction(3, v_times_2_600, v), 0.0_real64, "v * 2^600 and v")
        call assert_exact(angle_to_direction(3, v, v_times_2_minus_700), 0.0_real64, "v and v * 2^-700")
        ! -2v has the unit vector -u exactly: u + v = 0, so 2 atan2(2, 0) = 2 fl(pi/2) = PI
        call assert_exact(angle_to_direction(3, v, minus_2_v), PI, "v and -2v")
        ! orthogonal: |u - v| = |u + v| = sqrt(2), 2 atan2(1, 1) = pi/2
        call assert_close(angle_to_direction(2, e1, five_e2), PI/2, TOL_ULP, "orthogonal")
        ! 60 degrees: (1, 0) and (1, sqrt 3)/2
        call assert_close(angle_to_direction(2, e1, at_60_degrees), PI/3, 2*TOL_ULP, "60 degrees")
    end subroutine test_angle_to_direction_exact

    !> Near 0 and pi the angle keeps its full relative precision, where the acos of a dot product
    !| is off by ~1e-8: cos(1e-10) rounds to 1, so acos gives 0 there, and pi instead of pi - 1e-10.
    !| (1, 1e-10) is its own unit vector, since 1 + 1e-20 rounds to 1. Against (1, 0):
    !| |u - v| = 1e-10, |u + v| = 2, and 2 atan2(1e-10, 2) = 1e-10 to a few ulp. Against (-1, 0):
    !| |u - v| = 2, |u + v| = 1e-10, and 2 atan2(2, 1e-10) = pi - 1e-10 to an ulp of pi.
    subroutine test_angle_to_direction_near_0_and_pi()
        real(real64), parameter :: d = 1.0e-10_real64
        real(real64), parameter :: e1(2) = [1.0_real64, 0.0_real64], minus_e1(2) = [-1.0_real64, 0.0_real64]
        real(real64), parameter :: off_by_d(2) = [1.0_real64, d], off_by_2_minus_60(2) = [1.0_real64, 2.0_real64**(-60)]

        call assert_close(angle_to_direction(2, off_by_d, e1), d, 4*EPS*d, "near 0")
        call assert_close(angle_to_direction(2, e1, off_by_d), d, 4*EPS*d, "near 0, swapped")
        call assert_close(angle_to_direction(2, off_by_d, minus_e1), PI - d, 2*spacing(PI), "near pi")
        ! the smallest angle a direction can have from another: (1, 2^-60) against (1, 0) is 2^-60
        call assert_close(angle_to_direction(2, off_by_2_minus_60, e1), 2.0_real64**(-60), 4*EPS*2.0_real64**(-60), &
                          "2^-60")
    end subroutine test_angle_to_direction_near_0_and_pi

    !> Magnitudes whose squares overflow or underflow still give the right angle: 45 degrees
    !| between (a, a) and (b, 0) for any a, b > 0 of normal size.
    subroutine test_angle_to_direction_extreme_magnitudes()
        real(real64), parameter :: magnitudes(6) = [huge(1.0_real64), 1.0e300_real64, 1.0e155_real64, &
                                                    1.0e-155_real64, 1.0e-300_real64, tiny(1.0_real64)]
        integer(int32) :: i_a, i_b
        real(real64) :: a, b, vector(2), direction(2)

        do i_a = 1, size(magnitudes)
            do i_b = 1, size(magnitudes)
                a = magnitudes(i_a)
                b = magnitudes(i_b)
                vector = a
                direction(1) = b
                direction(2) = 0.0_real64
                call assert_close(angle_to_direction(2, vector, direction), PI/4, TOL_ULP, &
                                  "45 degrees, a = "//a//", b = "//b)
            end do
        end do
    end subroutine test_angle_to_direction_extreme_magnitudes

    !> -1 where either vector has no direction: it is zero.
    subroutine test_angle_to_direction_without_direction()
        real(real64), parameter :: zero_vector(2) = 0.0_real64, e1(2) = [1.0_real64, 0.0_real64]
        real(real64) :: no_axes(0)

        call assert_exact(angle_to_direction(2, zero_vector, e1), -1.0_real64, "zero vector")
        call assert_exact(angle_to_direction(2, e1, zero_vector), -1.0_real64, "zero direction")
        ! a zero-length vector has no direction either
        call assert_exact(angle_to_direction(0, no_axes, no_axes), -1.0_real64, "no axes")
    end subroutine test_angle_to_direction_without_direction

    !> Vectors made only of subnormal numbers have their directions: (s, s) scales to
    !| (2^-424, 2^-424), whose unit vector is that of (1, 1) to the last bit, so the angle is 0;
    !| (-s, 0) against (1, 1) is 3 pi/4. Where subnormal inputs read as zero, both are -1.
    subroutine test_angle_to_direction_subnormal()
        real(real64), parameter :: subnormal_diagonal(2) = [SUBNORMAL, SUBNORMAL], diagonal(2) = [1.0_real64, 1.0_real64]
        real(real64), parameter :: minus_subnormal_e1(2) = [-SUBNORMAL, 0.0_real64]

        if (reads_subnormal_inputs()) then
            call assert_exact(angle_to_direction(2, subnormal_diagonal, diagonal), 0.0_real64, "subnormal vector")
            call assert_close(angle_to_direction(2, diagonal, minus_subnormal_e1), 3*PI/4, 2*TOL_ULP, "subnormal direction")
        else
            call assert_exact(angle_to_direction(2, subnormal_diagonal, diagonal), -1.0_real64, &
                              "subnormal vector, read as zero")
            call assert_exact(angle_to_direction(2, diagonal, minus_subnormal_e1), -1.0_real64, &
                              "subnormal direction, read as zero")
        end if
    end subroutine test_angle_to_direction_subnormal
end module mod_test_f42_vector

!> The f42 reductions that sum over a set of values: `mean` and `std_dev` of `f42_math_impl`,
!| `scaled_length`, `norm` and `distance` of `f42_vector_impl`, and the power-of-two scaling
!| `scaling_exponent` they share, which keeps a sum or a sum of squares from overflowing or
!| underflowing for any finite input.
module mod_test_f42_reductions
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_support_underflow_control, ieee_get_underflow_mode, &
                                             ieee_set_underflow_mode, ieee_value, ieee_positive_inf
    use f42_math_impl, only: scaling_exponent, scaling_exponent_for_largest, scaling_factors, mean, std_dev
    use f42_vector_impl, only: norm, scaled_length, distance
    use test_suite, only: test_case
    use floating_point_environment, only: reads_subnormal_inputs
    implicit none
    public

    real(real64), parameter :: EPS = epsilon(1.0_real64)
    !> The edges of the range `scaling_exponent` leaves unscaled: a largest magnitude in
    !| [2**-470, 2**496] gets the exponent 0
    real(real64), parameter :: SMALLEST_UNSCALED = 2.0_real64**(-470), LARGEST_UNSCALED = 2.0_real64**496

contains

    !> Get array of all available tests.
    function get_all_tests_f42_reductions() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(19))
        all_tests(1) = test_case("test_scaling_exponent_range_edges", test_scaling_exponent_range_edges)
        all_tests(2) = test_case("test_mean_values", test_mean_values)
        all_tests(3) = test_case("test_mean_extreme_magnitudes", test_mean_extreme_magnitudes)
        all_tests(4) = test_case("test_std_dev_centered", test_std_dev_centered)
        all_tests(5) = test_case("test_std_dev_equal_values", test_std_dev_equal_values)
        all_tests(6) = test_case("test_std_dev_extreme_magnitudes", test_std_dev_extreme_magnitudes)
        all_tests(7) = test_case("test_std_dev_close_values_flushed", test_std_dev_close_values_flushed)
        all_tests(8) = test_case("test_scaled_length_zero_vector", test_scaled_length_zero_vector)
        all_tests(9) = test_case("test_scaled_length_plain", test_scaled_length_plain)
        all_tests(10) = test_case("test_scaled_length_boundaries", test_scaled_length_boundaries)
        all_tests(11) = test_case("test_norm_values", test_norm_values)
        all_tests(12) = test_case("test_norm_extreme_magnitudes", test_norm_extreme_magnitudes)
        all_tests(13) = test_case("test_distance_values", test_distance_values)
        all_tests(14) = test_case("test_distance_unscaled_range", test_distance_unscaled_range)
        all_tests(15) = test_case("test_distance_scaled_down", test_distance_scaled_down)
        all_tests(16) = test_case("test_distance_scaled_up", test_distance_scaled_up)
        all_tests(17) = test_case("test_distance_past_huge", test_distance_past_huge)
        all_tests(18) = test_case("test_distance_exponent_from_differences", test_distance_exponent_from_differences)
        all_tests(19) = test_case("test_scaling_factors", test_scaling_factors)
    end function get_all_tests_f42_reductions

    !> Values whose largest magnitude lies in [2**-470, 2**496] are not scaled (exponent 0); one ulp
    !| above the range they are scaled down by 2**600, one ulp below it up by 2**600. Checked on
    !| `scaling_exponent` and on the exponent `scaled_length` reports, which comes from it.
    subroutine test_scaling_exponent_range_edges()
        real(real64) :: edges(4), vector(2), scaled_norm
        integer(int32) :: expected(4), exponent, i_edge
        character(len=*), parameter :: names(4) = [character(len=21) :: "2**-470", "one ulp below 2**-470", &
                                                    "2**496", "one ulp above 2**496"]

        edges = [SMALLEST_UNSCALED, nearest(SMALLEST_UNSCALED, -1.0_real64), LARGEST_UNSCALED, &
                 nearest(LARGEST_UNSCALED, 1.0_real64)]
        expected = [0_int32, 600_int32, 0_int32, -600_int32]
        do i_edge = 1, size(edges)
            ! the largest magnitude decides, whatever its sign and whatever the smaller entries
            vector(1) = 0.5_real64*edges(i_edge)
            vector(2) = -edges(i_edge)
            call assert_equal_int(scaling_exponent(vector), expected(i_edge), &
                                  "test_scaling_exponent_range_edges: scaling_exponent, largest "//trim(names(i_edge)))
            call scaled_length(2, vector, exponent, scaled_norm)
            call assert_equal_int(exponent, expected(i_edge), &
                                  "test_scaling_exponent_range_edges: scaled_length, largest "//trim(names(i_edge)))
        end do
    end subroutine test_scaling_exponent_range_edges

    !> Means of ordinary values: [1, 2, 3, 4] gives exactly 2.5, and [0.1, 0.2, 0.3, 0.4] gives 0.25
    !| to 2 ulps, as none of those four is exact in binary.
    subroutine test_mean_values()
        real(real64) :: values(4)

        values = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        call assert_equal_real(mean(values), 2.5_real64, 0.0_real64, "test_mean_values: [1, 2, 3, 4]")
        values = [0.1_real64, 0.2_real64, 0.3_real64, 0.4_real64]
        call assert_equal_real(mean(values), 0.25_real64, 2*spacing(0.25_real64), "test_mean_values: [0.1, 0.2, 0.3, 0.4]")
    end subroutine test_mean_values

    !> The sum of values near huge does not overflow the mean: three copies of 1e308 average to
    !| 1e308, three of huge to huge, each to 1 ulp. Summed plainly, both sums are Inf.
    subroutine test_mean_extreme_magnitudes()
        real(real64) :: values(3), average

        values = 1.0e308_real64
        call assert_equal_real(mean(values), 1.0e308_real64, spacing(1.0e308_real64), &
                               "test_mean_extreme_magnitudes: three copies of 1e308")

        values = huge(1.0_real64)
        average = mean(values)
        call assert_true(ieee_is_finite(average), "test_mean_extreme_magnitudes: three copies of huge, finite")
        call assert_equal_real(average, huge(1.0_real64), spacing(huge(1.0_real64)), &
                               "test_mean_extreme_magnitudes: three copies of huge")
    end subroutine test_mean_extreme_magnitudes

    !> The centered form keeps the spread of values far from zero: [b + 1, b + 2, b + 3] has the
    !| population standard deviation sqrt(2/3) and the sample one 1, for b = 1e8 and 1e10 alike,
    !| where the sum of squares minus the squared mean loses those digits to cancellation.
    !| [1e200, 2e200, 3e200], whose squares overflow, has sqrt(2/3)*1e200 and 1e200. All to 4 eps,
    !| relative.
    subroutine test_std_dev_centered()
        real(real64) :: values(3), offsets(2), population, sample
        integer(int32) :: i_offset
        character(len=64) :: label

        offsets = [1.0e8_real64, 1.0e10_real64]
        do i_offset = 1, size(offsets)
            write (label, '(a, es7.1)') "test_std_dev_centered: b = ", offsets(i_offset)
            values = offsets(i_offset) + [1.0_real64, 2.0_real64, 3.0_real64]
            population = sqrt(2.0_real64/3.0_real64)
            call assert_equal_real(std_dev(values), population, 4*EPS*population, trim(label)//", population")
            call assert_equal_real(std_dev(values, do_bessel_correction=.true._c_bool), 1.0_real64, 4*EPS, &
                                   trim(label)//", sample (Bessel)")
        end do

        values = [1.0e200_real64, 2.0e200_real64, 3.0e200_real64]
        population = sqrt(2.0_real64/3.0_real64)*1.0e200_real64
        sample = 1.0e200_real64
        call assert_equal_real(std_dev(values), population, 4*EPS*population, &
                               "test_std_dev_centered: [1e200, 2e200, 3e200], population")
        call assert_equal_real(std_dev(values, do_bessel_correction=.true._c_bool), sample, 4*EPS*sample, &
                               "test_std_dev_centered: [1e200, 2e200, 3e200], sample (Bessel)")
    end subroutine test_std_dev_centered

    !> Values that are all equal have a spread of exactly 0 in both modes, even where their computed
    !| mean is not exactly the value: ten copies of 0.1, three of 1e308.
    subroutine test_std_dev_equal_values()
        real(real64) :: tenths(10), large(3)

        tenths = 0.1_real64
        call assert_equal_real(std_dev(tenths), 0.0_real64, 0.0_real64, "test_std_dev_equal_values: ten copies of 0.1, population")
        call assert_equal_real(std_dev(tenths, do_bessel_correction=.true._c_bool), 0.0_real64, 0.0_real64, &
                               "test_std_dev_equal_values: ten copies of 0.1, sample (Bessel)")

        large = 1.0e308_real64
        call assert_equal_real(std_dev(large), 0.0_real64, 0.0_real64, "test_std_dev_equal_values: three copies of 1e308, population")
        call assert_equal_real(std_dev(large, do_bessel_correction=.true._c_bool), 0.0_real64, 0.0_real64, &
                               "test_std_dev_equal_values: three copies of 1e308, sample (Bessel)")
    end subroutine test_std_dev_equal_values

    !> [huge, -huge] has the population standard deviation huge; with Bessel's correction it is
    !| sqrt(2)*huge, past the largest real64, so Inf.
    subroutine test_std_dev_extreme_magnitudes()
        real(real64) :: values(2), sample

        values = [huge(1.0_real64), -huge(1.0_real64)]
        call assert_equal_real(std_dev(values), huge(1.0_real64), 0.0_real64, &
                               "test_std_dev_extreme_magnitudes: [huge, -huge], population")
        sample = std_dev(values, do_bessel_correction=.true._c_bool)
        call assert_true(sample > huge(1.0_real64) .and. .not. ieee_is_finite(sample), &
                         "test_std_dev_extreme_magnitudes: [huge, -huge], sample (Bessel) is past huge, Inf")
    end subroutine test_std_dev_extreme_magnitudes

    !> Distinct values close together keep their spread where results below `tiny` are flushed to
    !| zero: [2**-470, 2**-470 + 2**-520] has the population standard deviation 2**-521 exactly and
    !| the sample one 2**-520.5, and [2**-465, 2**-465 + 2**-515] has 2**-516 and 2**-515.5 (the
    !| sample ones to 4 eps, relative). Their squared distances lie far below `tiny`. With gradual
    !| underflow those squares are exact subnormals, so the spread comes out right either way; the
    !| run with underflow set to flush to zero, where the host supports switching, is the one that
    !| shows the distances are scaled before they are squared. The default mode must agree.
    subroutine test_std_dev_close_values_flushed()
        integer(int32), parameter :: N_BASES = 2, DEFAULT_MODE = 1, FLUSHED_MODE = 2
        real(real64), parameter :: bases(N_BASES) = [2.0_real64**(-470), 2.0_real64**(-465)]
        real(real64), parameter :: gaps(N_BASES) = [2.0_real64**(-520), 2.0_real64**(-515)]
        character(len=*), parameter :: base_names(N_BASES) = [character(len=7) :: "2**-470", "2**-465"]
        character(len=*), parameter :: mode_names(2) = [character(len=24) :: "default underflow mode", &
                                                        "underflow flushed to 0"]
        real(real64) :: values(2), population(N_BASES, 2), sample(N_BASES, 2)
        real(real64), volatile :: smallest_normal
        real(real64) :: half_of_smallest_normal
        logical :: can_flush, gradual_mode
        integer(int32) :: i_base, i_mode, n_modes
        character(len=96) :: label

        call measure_spreads(DEFAULT_MODE)

        ! Nothing between switching to flush-to-zero and switching back may return early, so the
        ! results are only stored here and checked after the saved mode is restored.
        n_modes = DEFAULT_MODE
        can_flush = ieee_support_underflow_control(1.0_real64)
        if (can_flush) then
            n_modes = FLUSHED_MODE
            smallest_normal = tiny(1.0_real64)
            call ieee_get_underflow_mode(gradual_mode)
            call ieee_set_underflow_mode(.false.)
            call measure_spreads(FLUSHED_MODE)
            half_of_smallest_normal = smallest_normal/2.0_real64
            call ieee_set_underflow_mode(gradual_mode)
            call assert_equal_real(half_of_smallest_normal, 0.0_real64, 0.0_real64, &
                                   "test_std_dev_close_values_flushed: flush-to-zero is in force, tiny/2 reads as 0")
        end if

        do i_mode = 1, n_modes
            do i_base = 1, N_BASES
                label = "test_std_dev_close_values_flushed: "//trim(base_names(i_base))//", "//trim(mode_names(i_mode))
                call assert_equal_real(population(i_base, i_mode), gaps(i_base)/2.0_real64, 0.0_real64, &
                                       trim(label)//", population")
                call assert_equal_real(sample(i_base, i_mode), gaps(i_base)/sqrt(2.0_real64), &
                                       4*EPS*gaps(i_base)/sqrt(2.0_real64), &
                                       trim(label)//", sample (Bessel)")
            end do
        end do

    contains

        !> Both spreads of each pair of values, in the underflow mode now in force.
        subroutine measure_spreads(i_mode_now)
            integer(int32), intent(in) :: i_mode_now
                !! Column of `population` and `sample` the results go to

            integer(int32) :: i_pair

            do i_pair = 1, N_BASES
                values(1) = bases(i_pair)
                values(2) = bases(i_pair) + gaps(i_pair)
                population(i_pair, i_mode_now) = std_dev(values)
                sample(i_pair, i_mode_now) = std_dev(values, do_bessel_correction=.true._c_bool)
            end do
        end subroutine measure_spreads
    end subroutine test_std_dev_close_values_flushed

    !> The zero vector, and only it, has a scaled length of exactly 0; the smallest normal vector
    !| still has a positive one.
    subroutine test_scaled_length_zero_vector()
        real(real64) :: vector(3), scaled_norm
        integer(int32) :: exponent

        vector = 0.0_real64
        call scaled_length(3, vector, exponent, scaled_norm)
        call assert_equal_real(scaled_norm, 0.0_real64, 0.0_real64, "test_scaled_length_zero_vector: the zero vector")

        vector = [tiny(1.0_real64), 0.0_real64, 0.0_real64]
        call scaled_length(3, vector, exponent, scaled_norm)
        call assert_true(scaled_norm > 0.0_real64, "test_scaled_length_zero_vector: [tiny, 0, 0] has a positive length")
        call assert_equal_real(scale(scaled_norm, -exponent), tiny(1.0_real64), 0.0_real64, &
                               "test_scaled_length_zero_vector: [tiny, 0, 0] has length tiny")
    end subroutine test_scaled_length_zero_vector

    !> Call scaled_length and check both outputs exactly.
    subroutine check_scaled_length(vector, expected_exponent, expected_norm, msg)
        real(real64), contiguous, intent(in) :: vector(:)
        integer(int32), intent(in) :: expected_exponent
        real(real64), intent(in) :: expected_norm
        character(*), intent(in) :: msg
        integer(int32) :: exponent
        real(real64) :: scaled_norm

        call scaled_length(size(vector, kind=int32), vector, exponent, scaled_norm)
        call assert_equal_int(exponent, expected_exponent, msg//": exponent")
        call assert_equal_real(scaled_norm, expected_norm, 0.0_real64, msg//": scaled norm")
    end subroutine check_scaled_length

    !> Call scaled_length on a vector of length zero: its exponent means nothing.
    subroutine check_zero_length(vector, msg)
        real(real64), contiguous, intent(in) :: vector(:)
        character(*), intent(in) :: msg
        integer(int32) :: exponent
        real(real64) :: scaled_norm

        call scaled_length(size(vector, kind=int32), vector, exponent, scaled_norm)
        call assert_equal_real(scaled_norm, 0.0_real64, 0.0_real64, msg//": scaled norm")
    end subroutine check_zero_length

    !> Ordinary vectors need no scaling; the zero vector has length zero.
    subroutine test_scaled_length_plain()
        real(real64), parameter :: three_four(2) = [3.0_real64, 4.0_real64]
        real(real64), parameter :: minus_three_zero_four(3) = [-3.0_real64, 0.0_real64, 4.0_real64]
        real(real64), parameter :: zero_vector(3) = 0.0_real64, minus_zero_vector(2) = [-0.0_real64, 0.0_real64]

        ! (3, 4): 9 + 16 = 25, sqrt 5, all exact
        call check_scaled_length(three_four, 0_int32, 5.0_real64, "(3, 4)")
        call check_scaled_length(minus_three_zero_four, 0_int32, 5.0_real64, "(-3, 0, 4)")
        call check_zero_length(zero_vector, "zero vector")
        call check_zero_length(minus_zero_vector, "-0 vector")
    end subroutine test_scaled_length_plain

    !> The three boundaries: subnormal, 2^-470 and 2^496. On each side the exponent is the documented
    !| one, and since it scales by a power of two the scaled norm is exact: (3, 4) * 2^e has the scaled
    !| norm 5 * 2^(e + exponent).
    subroutine test_scaled_length_boundaries()
        ! the smallest normal number, and one below it that is subnormal
        real(real64), parameter :: SMALLEST_NORMAL = tiny(1.0_real64)
        real(real64), parameter :: SUBNORMAL = tiny(1.0_real64)/4
        ! the scaling exponents scaling_exponent documents
        integer(int32), parameter :: SCALE_DOWN = -600_int32, SCALE_UP = 600_int32
        real(real64), parameter :: all_subnormal(3) = [SUBNORMAL, -SUBNORMAL/2, 0.0_real64]
        real(real64), parameter :: smallest_normal_vector(2) = [SMALLEST_NORMAL, 0.0_real64]
        real(real64), parameter :: subnormal_beside_normal(2) = [SUBNORMAL, SMALLEST_NORMAL]
        real(real64), parameter :: smallest_unscaled_vector(2) = [SMALLEST_UNSCALED, 0.0_real64]
        real(real64), parameter :: below_smallest_unscaled(2) = [nearest(SMALLEST_UNSCALED, -1.0_real64), 0.0_real64]
        real(real64), parameter :: three_four_times_2_minus_1000(2) = [3.0_real64, 4.0_real64]*2.0_real64**(-1000)
        real(real64), parameter :: three_four_times_2_494(2) = [3.0_real64, 4.0_real64]*2.0_real64**494
        real(real64), parameter :: above_largest_unscaled(2) = [nearest(LARGEST_UNSCALED, 1.0_real64), 0.0_real64]
        real(real64), parameter :: three_four_times_2_1000(2) = [3.0_real64, 4.0_real64]*2.0_real64**1000
        real(real64), parameter :: huge_pair(2) = huge(1.0_real64)
        integer(int32) :: exponent
        real(real64) :: scaled_norm
        logical :: gradual_underflow

        ! largest component subnormal: below 2^-470, so scaled up, to 2^-424 and -2^-425, whose
        ! squares are normal; the norm is 2^-424 * sqrt(1 + 1/4). Where subnormal inputs read as
        ! zero, it is the zero vector instead.
        call scaled_length(3, all_subnormal, exponent, scaled_norm)
        call assert_equal_int(exponent, SCALE_UP, "all subnormal: exponent")
        if (reads_subnormal_inputs()) then
            call assert_equal_real(scaled_norm/scale(SUBNORMAL, SCALE_UP), sqrt(1.25_real64), 2*EPS, "all subnormal: norm")
        else
            call assert_equal_real(scaled_norm, 0.0_real64, 0.0_real64, "all subnormal, read as zero: norm")
        end if
        ! largest component the smallest normal number: below 2^-470, so scaled up; the norm of a
        ! single component is that component, tiny * 2^600 = 2^-422
        call check_scaled_length(smallest_normal_vector, SCALE_UP, scale(SMALLEST_NORMAL, SCALE_UP), "tiny")
        ! a subnormal next to a normal component takes part once scaled: tiny/4 and tiny become
        ! 2^-424 and 2^-422, whose squares are normal, so the norm is 2^-422 * sqrt(1 + 1/16) --
        ! where subnormals exist at all; an environment that flushes them reads tiny/4 as zero
        call scaled_length(2, subnormal_beside_normal, exponent, scaled_norm)
        call assert_equal_int(exponent, SCALE_UP, "tiny beside a subnormal: exponent")
        call ieee_get_underflow_mode(gradual_underflow)
        if (gradual_underflow) then
            call assert_equal_real(scaled_norm/scale(SMALLEST_NORMAL, SCALE_UP), sqrt(17.0_real64)/4, 2*EPS, &
                                   "tiny beside a subnormal: norm")
        end if
        ! exactly 2^-470 needs no scaling (2^-940 is still normal); one ulp below it does
        call check_scaled_length(smallest_unscaled_vector, 0_int32, SMALLEST_UNSCALED, "2^-470")
        call check_scaled_length(below_smallest_unscaled, SCALE_UP, &
                                 scale(nearest(SMALLEST_UNSCALED, -1.0_real64), SCALE_UP), "2^-470 - ulp")
        ! (3, 4) * 2^-1000: largest 2^-998, scaled up to (3, 4) * 2^-400, norm 5 * 2^-400
        call check_scaled_length(three_four_times_2_minus_1000, SCALE_UP, 5*2.0_real64**(-400), "(3, 4) * 2^-1000")
        ! (3, 4) * 2^494: largest exactly 2^496, no scaling; 25 * 2^988 is still finite
        call check_scaled_length(three_four_times_2_494, 0_int32, 5*2.0_real64**494, "(3, 4) * 2^494")
        ! one ulp above 2^496: scaled down
        call check_scaled_length(above_largest_unscaled, SCALE_DOWN, &
                                 scale(nearest(LARGEST_UNSCALED, 1.0_real64), SCALE_DOWN), "2^496 + ulp")
        ! (3, 4) * 2^1000: scaled down to (3, 4) * 2^400, norm 5 * 2^400
        call check_scaled_length(three_four_times_2_1000, SCALE_DOWN, 5*2.0_real64**400, "(3, 4) * 2^1000")
        ! (huge, huge): the plain sum of squares overflows; scaled, the norm is huge * 2^-600 * sqrt(2)
        call scaled_length(2, huge_pair, exponent, scaled_norm)
        call assert_equal_int(exponent, SCALE_DOWN, "(huge, huge): exponent")
        call assert_true(ieee_is_finite(scaled_norm), "(huge, huge): finite scaled norm")
        call assert_equal_real(scaled_norm/scale(huge(1.0_real64), SCALE_DOWN), sqrt(2.0_real64), 2*EPS, "(huge, huge): norm")
    end subroutine test_scaled_length_boundaries

    !> Lengths of ordinary vectors: [3, 4] has length 5, [1, 2, 2] length 3, and the zero vector 0.
    subroutine test_norm_values()
        real(real64) :: pair(2), triple(3), zeros(4)

        pair = [3.0_real64, 4.0_real64]
        call assert_equal_real(norm(pair), 5.0_real64, 0.0_real64, "test_norm_values: [3, 4]")
        triple = [1.0_real64, -2.0_real64, 2.0_real64]
        call assert_equal_real(norm(triple), 3.0_real64, 0.0_real64, "test_norm_values: [1, -2, 2]")
        zeros = 0.0_real64
        call assert_equal_real(norm(zeros), 0.0_real64, 0.0_real64, "test_norm_values: the zero vector")
    end subroutine test_norm_values

    !> Squares past the real64 range do not overflow the norm: four entries of 1e300 have norm
    !| 2e300. The norm is Inf only where the true length exceeds huge, as for [huge, huge], whose
    !| length is sqrt(2)*huge.
    subroutine test_norm_extreme_magnitudes()
        real(real64) :: large(4), huge_pair(2), length

        large = 1.0e300_real64
        call assert_equal_real(norm(large), 2.0e300_real64, 2*EPS*2.0e300_real64, &
                               "test_norm_extreme_magnitudes: four entries of 1e300")

        huge_pair = huge(1.0_real64)
        length = norm(huge_pair)
        call assert_true(length > huge(1.0_real64) .and. .not. ieee_is_finite(length), &
                         "test_norm_extreme_magnitudes: [huge, huge] has a length past huge, Inf")
    end subroutine test_norm_extreme_magnitudes

    !> The factors for the rule's three exponents are exact powers of two, normal numbers: -600 gives
    !| 2**-600 and 1, 0 gives 1 and 1, 600 gives 1 and 2**600. Applied to a value, `value*down*up`
    !| equals `scale(value, exponent)`, and the factors of -exponent undo it exactly. The exponents
    !| are taken from `scaling_exponent_for_largest` itself (2**497, 1, 2**-471), so a change of the
    !| rule's exponents reaches this case.
    subroutine test_scaling_factors()
        real(real64), parameter :: LARGEST(3) = [2.0_real64**497, 1.0_real64, 2.0_real64**(-471)]
        real(real64), parameter :: EXPECTED_DOWN(3) = [2.0_real64**(-600), 1.0_real64, 1.0_real64]
        real(real64), parameter :: EXPECTED_UP(3) = [1.0_real64, 1.0_real64, 2.0_real64**600]
        real(real64), parameter :: VALUES(3) = [3.0_real64, -0.75_real64, 2.0_real64**100]
        real(real64) :: down, up, back_down, back_up, scaled
        integer(int32) :: exponent, i_case, i_value
        character(len=40) :: msg

        do i_case = 1, 3
            exponent = scaling_exponent_for_largest(LARGEST(i_case))
            write (msg, '(a,i0)') "test_scaling_factors: exponent ", exponent
            call scaling_factors(exponent, down, up)
            call assert_equal_real(down, EXPECTED_DOWN(i_case), 0.0_real64, trim(msg)//": down")
            call assert_equal_real(up, EXPECTED_UP(i_case), 0.0_real64, trim(msg)//": up")
            call assert_true(down >= tiny(1.0_real64) .and. up >= tiny(1.0_real64), trim(msg)//": normal factors")
            call scaling_factors(-exponent, back_down, back_up)
            do i_value = 1, 3
                scaled = VALUES(i_value)*down*up
                call assert_equal_real(scaled, scale(VALUES(i_value), exponent), 0.0_real64, &
                                       trim(msg)//": value*down*up = scale(value, exponent)")
                call assert_equal_real(scaled*back_down*back_up, VALUES(i_value), 0.0_real64, &
                                       trim(msg)//": the factors of -exponent undo it")
            end do
        end do
    end subroutine test_scaling_factors

    !> Calls `distance` on (`vec1`, `vec2`) and on (`vec2`, `vec1`), and checks the result is
    !| exactly `expected` both times.
    subroutine check_distance(n_dims, vec1, vec2, expected, msg)
        integer(int32), intent(in) :: n_dims
        real(real64), intent(in) :: vec1(n_dims), vec2(n_dims), expected
        character(*), intent(in) :: msg

        call assert_equal_real(distance(vec1, vec2), expected, 0.0_real64, msg)
        call assert_equal_real(distance(vec2, vec1), expected, 0.0_real64, msg//", vectors swapped")
    end subroutine check_distance

    !> Distances of ordinary vectors, from Pythagorean triples and a quadruple: [3, 4] to the
    !| origin is 5, [1, 2, 3] to [2, 0, 5] (differences [-1, 2, -2]) is 3, [1, 2, 3, 4] to
    !| [3, 6, 8, 10] (differences [2, 4, 5, 6]) is 9; a vector is at distance 0 from itself, and so
    !| are two vectors of no elements.
    subroutine test_distance_values()
        real(real64) :: pair(2), origin(2), triple_a(3), triple_b(3), four_a(4), four_b(4), none(0)

        pair = [3.0_real64, 4.0_real64]
        origin = 0.0_real64
        call check_distance(2, pair, origin, 5.0_real64, "test_distance_values: [3, 4] to the origin")
        triple_a = [1.0_real64, 2.0_real64, 3.0_real64]
        triple_b = [2.0_real64, 0.0_real64, 5.0_real64]
        call check_distance(3, triple_a, triple_b, 3.0_real64, "test_distance_values: [1, 2, 3] to [2, 0, 5]")
        four_a = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        four_b = [3.0_real64, 6.0_real64, 8.0_real64, 10.0_real64]
        call check_distance(4, four_a, four_b, 9.0_real64, "test_distance_values: [1, 2, 3, 4] to [3, 6, 8, 10]")
        triple_a = [1.5_real64, -2.7_real64, 1.0e300_real64]
        call check_distance(3, triple_a, triple_a, 0.0_real64, "test_distance_values: a vector to itself")
        call check_distance(0, none, none, 0.0_real64, "test_distance_values: no elements")
    end subroutine test_distance_values

    !> Differences whose largest magnitude lies in [2**-470, 2**496] are not scaled (exponent 0):
    !| - ordinary values, not exact in binary, give the plain formula's result bit for bit,
    !|   `sqrt((a1 - b1)**2 + (a2 - b2)**2)`; two elements, so the order of the sum cannot matter;
    !| - near both ends of the range (largest differences 2**492 and 2**-466, not the edges
    !|   themselves, which `test_scaling_exponent_range_edges` pins on the exponent),
    !|   [3, 4]*2**490 and [3, 4]*2**-468 to the origin are exactly 5*2**490 and 5*2**-468, as
    !|   their squares are normal numbers.
    subroutine test_distance_unscaled_range()
        integer(int32), parameter :: N_PAIRS = 3
        real(real64) :: firsts(2, N_PAIRS), seconds(2, N_PAIRS), vec1(2), vec2(2), origin(2), plain
        integer(int32) :: i_pair

        firsts(:, 1) = [0.1_real64, 0.7_real64]
        seconds(:, 1) = [0.3_real64, -0.2_real64]
        firsts(:, 2) = [12.345_real64, 6.789_real64]
        seconds(:, 2) = [-1.0e-3_real64, 9876.54321_real64]
        firsts(:, 3) = [2.2e-130_real64, -7.1e-131_real64]
        seconds(:, 3) = [1.3e-130_real64, 4.4e-131_real64]
        do i_pair = 1, N_PAIRS
            vec1 = firsts(:, i_pair)
            vec2 = seconds(:, i_pair)
            plain = sqrt((vec1(1) - vec2(1))**2 + (vec1(2) - vec2(2))**2)
            call check_distance(2, vec1, vec2, plain, "test_distance_unscaled_range: the plain formula")
        end do

        origin = 0.0_real64
        vec1 = [3.0_real64, 4.0_real64]*2.0_real64**490
        call check_distance(2, vec1, origin, 5.0_real64*2.0_real64**490, "test_distance_unscaled_range: [3, 4]*2**490")
        vec1 = [3.0_real64, 4.0_real64]*2.0_real64**(-468)
        call check_distance(2, vec1, origin, 5.0_real64*2.0_real64**(-468), "test_distance_unscaled_range: [3, 4]*2**-468")
    end subroutine test_distance_unscaled_range

    !> A largest difference above 2**496 is scaled down, so squares past `huge` do not overflow:
    !| - [3, 4]*2**600 to the origin is exactly 5*2**600 (unscaled, the squares are 9 and 16
    !|   times 2**1200, Inf);
    !| - [huge] to [0] is huge, and [huge/2] to [-huge/2] too, a difference of exactly huge;
    !| - [1, -1]*2**600 to [-2, 3]*2**600 differs by [3, -4]*2**600: exactly 5*2**600.
    subroutine test_distance_scaled_down()
        real(real64), parameter :: HUGE_VALUE = huge(1.0_real64), LARGE_SCALE = 2.0_real64**600
        real(real64) :: vec1(2), vec2(2), single1(1), single2(1)

        vec1 = [3.0_real64, 4.0_real64]*LARGE_SCALE
        vec2 = 0.0_real64
        call check_distance(2, vec1, vec2, 5.0_real64*LARGE_SCALE, "test_distance_scaled_down: [3, 4]*2**600")
        vec1 = [1.0_real64, -1.0_real64]*LARGE_SCALE
        vec2 = [-2.0_real64, 3.0_real64]*LARGE_SCALE
        call check_distance(2, vec1, vec2, 5.0_real64*LARGE_SCALE, "test_distance_scaled_down: differences [3, -4]*2**600")

        single1 = HUGE_VALUE
        single2 = 0.0_real64
        call check_distance(1, single1, single2, HUGE_VALUE, "test_distance_scaled_down: [huge] to [0]")
        single1 = HUGE_VALUE/2
        single2 = -HUGE_VALUE/2
        call check_distance(1, single1, single2, HUGE_VALUE, "test_distance_scaled_down: [huge/2] to [-huge/2]")
    end subroutine test_distance_scaled_down

    !> A largest difference below 2**-470 is scaled up, so squares below `tiny` keep their value:
    !| - [3, 4]*2**-540 to the origin is exactly 5*2**-540 (unscaled, both squares are below the
    !|   smallest subnormal, and the distance 0);
    !| - [3*2**-538] to [0] is 3*2**-538 (unscaled, the subnormal square rounds: sqrt(2)*2**-537);
    !| - [tiny] to [-tiny] is 2*tiny.
    subroutine test_distance_scaled_up()
        real(real64), parameter :: SMALL_SCALE = 2.0_real64**(-540)
        real(real64) :: vec1(2), vec2(2), single1(1), single2(1)

        vec1 = [3.0_real64, 4.0_real64]*SMALL_SCALE
        vec2 = 0.0_real64
        call check_distance(2, vec1, vec2, 5.0_real64*SMALL_SCALE, "test_distance_scaled_up: [3, 4]*2**-540")

        single1 = 3.0_real64*2.0_real64**(-538)
        single2 = 0.0_real64
        call check_distance(1, single1, single2, 3.0_real64*2.0_real64**(-538), "test_distance_scaled_up: [3*2**-538] to [0]")
        single1 = tiny(1.0_real64)
        single2 = -tiny(1.0_real64)
        call check_distance(1, single1, single2, 2.0_real64*tiny(1.0_real64), "test_distance_scaled_up: [tiny] to [-tiny]")
    end subroutine test_distance_scaled_up

    !> The distance is Inf only where the true distance exceeds `huge`: [huge] to [-huge] is
    !| 2*huge, and [huge, huge] to the origin sqrt(2)*huge; both are +Inf.
    subroutine test_distance_past_huge()
        real(real64), parameter :: HUGE_VALUE = huge(1.0_real64)
        real(real64) :: vec1(2), vec2(2), single1(1), single2(1), positive_inf

        positive_inf = ieee_value(1.0_real64, ieee_positive_inf)
        single1 = HUGE_VALUE
        single2 = -HUGE_VALUE
        call check_distance(1, single1, single2, positive_inf, "test_distance_past_huge: [huge] to [-huge]")
        vec1 = HUGE_VALUE
        vec2 = 0.0_real64
        call check_distance(2, vec1, vec2, positive_inf, "test_distance_past_huge: [huge, huge] to the origin")
    end subroutine test_distance_past_huge

    !> The exponent comes from the differences, not from the values: [2**500, 2**-500] to
    !| [2**500, 0] differs by [0, 2**-500], whose largest magnitude lies below the range, so it is
    !| scaled up and the distance is exactly 2**-500. An exponent taken from the values (2**500,
    !| above the range) would scale the difference down to 2**-1100, whose square is 0.
    subroutine test_distance_exponent_from_differences()
        real(real64) :: vec1(2), vec2(2)

        vec1 = [2.0_real64**500, 2.0_real64**(-500)]
        vec2 = [2.0_real64**500, 0.0_real64]
        call check_distance(2, vec1, vec2, 2.0_real64**(-500), &
                            "test_distance_exponent_from_differences: [2**500, 2**-500] to [2**500, 0]")
    end subroutine test_distance_exponent_from_differences

end module mod_test_f42_reductions

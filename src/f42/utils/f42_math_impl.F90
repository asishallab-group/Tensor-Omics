#include <src/macros.h>

!> Elementary mathematics: the constants, approximate equality, clamping, angles and logarithms.
!|
!| One of the modules [[f42_utils_impl(module)]] gathers; `use f42_utils_impl` reaches all of them.
module f42_math_impl
    use f42_safeguard
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use tox_errors, only: ERR_DIVISION_BY_ZERO, set_ok, set_err, validate_in_range_real
    use tox_errors, only: is_err
    use, intrinsic :: ieee_arithmetic, only: ieee_next_after, ieee_value, ieee_positive_inf, ieee_negative_inf, ieee_is_finite
    M_IMPLICIT_NONE
    private :: scaled_mean

    !> Generic clamp of a scalar into `[min_val, max_val]`, dispatches on the value's type.
    interface clamp
        module procedure clamp_real, clamp_int
    end interface clamp

    !> Tolerance-based approximate equality for `real(real64)`.
    !| Called as `is_close(a, b)` with the machine-epsilon tolerance, or as
    !| `is_close(a, b, eps)` where the caller has its own notion of "the same" -- a domain
    !| epsilon such as a smoothing floor, which is coarser than anything the arithmetic
    !| itself would justify. See [[f42_math_impl(module):is_close_within(function)]].
    interface is_close
        module procedure is_close_default
        module procedure is_close_within
    end interface is_close

    !> Tolerance-based approximate equality operator for `real(real64)`; see [[f42_math_impl(module):is_close_default(function)]].
    !| An operator takes exactly its two operands, so the custom-tolerance form is reachable
    !| only by calling [[f42_math_impl(module):is_close(interface)]] directly.
    interface operator(.isclose.)
        module procedure is_close_default
    end interface operator(.isclose.)

#define CM_EPS epsilon(1.0_real64)

    real(real64), parameter :: PI = 4.0_real64*atan(1.0_real64)
        !! The mathematical constant \( \pi \).
    real(real64), parameter :: EPS = CM_EPS
        !! Machine epsilon for `real64`, the base tolerance used by [[f42_math_impl(module):is_close(interface)]].
    real(real64), parameter :: LOG_2 = log(2.0_real64)
        !! Natural logarithm of 2, used to compute base-2 logarithms in [[f42_math_impl(module):logx(subroutine)]].

contains

    !> AUTHOR_FRANZ_ERIC_SILL
    !| The power of two a set of values is scaled by, as `scale(value, exponent)`, before their sum
    !| or their sum of squares is formed, so that neither overflows nor underflows: 0 while the
    !| largest magnitude lies in \([2^{-470}, 2^{496}]\), so ordinary data is not scaled at all;
    !| `-600` above that range, and `600` below it, the zero set included. Scaling by a power of two
    !| is exact, and `scale(result, -exponent)` brings a sum, a mean or a length back to the values'
    !| own magnitude.
    !|
    !| Inside the range, the squares of any `int32` count of values sum to a finite number, and a
    !| value whose square falls below `tiny` is too small, next to the largest one, to change the
    !| sum. A largest magnitude above the range always lands inside it once scaled, and so does a
    !| non-zero one below the range, unless it lies below about \(2^{-1070}\), among the smallest
    !| subnormal numbers: there it lands just short of the range, at \(2^{-474}\) or more, where its
    !| square is still a normal number.
    pure integer(int32) function scaling_exponent(values) result(exponent)
        real(real64), dimension(:), intent(in) :: values
            !! The set of values, of any magnitude

        integer(int32) :: i_value
        real(real64) :: largest

        largest = 0.0_real64
        do concurrent(i_value=1:size(values, kind=int32)) shared(values) reduce(max:largest)
            largest = max(largest, abs(values(i_value)))
        end do
        exponent = scaling_exponent_for_largest(largest)
    end function scaling_exponent

    !> AUTHOR_FRANZ_ERIC_SILL
    !| The power of two [[f42_math_impl(module):scaling_exponent(function)]] picks for a set whose
    !| largest magnitude is `largest`, for callers that know that magnitude already, or that scale
    !| values they compute rather than hold, as [[f42_vector_impl(module):distance(function)]]
    !| scales differences.
    pure integer(int32) function scaling_exponent_for_largest(largest) result(exponent)
        real(real64), intent(in) :: largest
            !! The largest magnitude in the set, never negative

        real(real64), parameter :: LARGEST_UNSCALED = 2.0_real64**496
        real(real64), parameter :: SMALLEST_UNSCALED = 2.0_real64**(-470)
        integer(int32), parameter :: SCALE_DOWN = -600_int32, SCALE_UP = 600_int32

        ! An exponent rather than a factor 2**exponent to multiply by: an optimizer that does not
        ! keep to the source may hoist a factor out of a sum, and 2**-exponent(x) is subnormal
        ! for x near huge, so it reads as zero where subnormals are flushed.
        exponent = 0_int32
        if (largest > LARGEST_UNSCALED) exponent = SCALE_DOWN
        if (largest < SMALLEST_UNSCALED) exponent = SCALE_UP
    end function scaling_exponent_for_largest

    !> AUTHOR_FRANZ_ERIC_SILL
    !| The two constant factors that apply the power of two `2**exponent` in two steps, for an
    !| `exponent` from [[f42_math_impl(module):scaling_exponent_for_largest(function)]]: `down` is
    !| `2**min(exponent, 0)` and `up` is `2**max(exponent, 0)`, so for the rule's exponents -600, 0
    !| and 600 they are `2**-600` and 1, 1 and 1, or 1 and `2**600` -- exact, normal numbers. A
    !| difference formed as `(a*down - b*down)*up` cannot overflow where a scale-down is needed,
    !| and is scaled up only after it is formed.
    !|
    !| Factors rather than `scale()` calls, for loops over many elements: `scale()` is a library
    !| call per element on gfortran and ifx and keeps the loop from vectorising, many times the
    !| cost of a multiplication by a constant. The concern recorded in
    !| [[f42_math_impl(module):scaling_exponent_for_largest(function)]], that an optimizer may hoist
    !| a factor out of a sum, applies to ifx without `-fp-model precise`, which is not a build the
    !| project ships. The factors are fixed by the exponent alone, never `2**-exponent(x)` of a
    !| value, so none is subnormal. The thresholds stay in
    !| [[f42_math_impl(module):scaling_exponent_for_largest(function)]]; this only turns its result
    !| into factors.
    pure subroutine scaling_factors(exponent, down, up)
        integer(int32), intent(in) :: exponent
            !! The power of two, from [[f42_math_impl(module):scaling_exponent_for_largest(function)]]
        real(real64), intent(out) :: down
            !! `2**min(exponent, 0)`, applied first
        real(real64), intent(out) :: up
            !! `2**max(exponent, 0)`, applied second

        down = scale(1.0_real64, min(exponent, 0_int32))
        up = scale(1.0_real64, max(exponent, 0_int32))
    end subroutine scaling_factors

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Calculates the arithmetic mean of vector. The values are summed scaled by the power of two
    !| [[f42_math_impl(module):scaling_exponent(function)]] picks, so the sum overflows for no
    !| finite values: the mean of `[huge, huge, huge]` is `huge`. Ordinary data is summed unscaled.
    pure real(real64) function mean(vec)
        real(real64), dimension(:), intent(in) :: vec
            !! Vector to compute the mean value from

        integer(int32) :: exponent

        exponent = scaling_exponent(vec)
        mean = scale(scaled_mean(vec, exponent), -exponent)
    end function mean

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Calculates the standard deviation of vector, with or without Bessel's correction, in the
    !| centered two-pass form: the mean first, then the squared distances from it. The mean is
    !| computed with the values scaled by the power of two
    !| [[f42_math_impl(module):scaling_exponent(function)]] picks for them, and the squares with the
    !| distances scaled once more, by the power of two picked for the largest distance. So no sum
    !| overflows for finite values, and the squares of distances far smaller than the values, as
    !| between distinct values close together, do not underflow even where the build flushes
    !| subnormal numbers to zero. The result is Inf only where the true spread exceeds `huge`, as
    !| Bessel's correction gives for `[huge, -huge]`.
    !|
    !| Values that are all equal, a single value included, have no spread: their standard deviation
    !| is exactly 0 in either mode, decided on the values themselves rather than on their computed
    !| mean, which can round away from them.
    pure real(real64) function std_dev(vec, do_bessel_correction)
        real(real64), dimension(:), intent(in) :: vec
            !! Vector to compute the standard deviation value from
        logical(c_bool), intent(in), optional :: do_bessel_correction
            !! Tells whether to apply the bessel's correction or not, default: `.false.`. With
            !! \(n = \texttt{size}(vec)\) and \(\bar{x} = \texttt{mean}(vec)\):
            !!
            !! |    Case     |                          Formula                                  |
            !! |-------------|-------------------------------------------------------------------|
            !! |  `.true.`   | \(\sqrt{\frac{1}{n - 1} \sum_{i=1}^{n} (vec(i) - \bar{x})^{2}}\) |
            !! |  `.false.`  | \(\sqrt{\frac{1}{n} \sum_{i=1}^{n} (vec(i) - \bar{x})^{2}}\)     |

        logical(c_bool) :: bessel
        integer(int32) :: n_elements, i_element, exponent, distance_exponent
        real(real64) :: mean_scaled, largest_distance, squares_sum_scaled, divisor

        M_DEFAULT_VAL(do_bessel_correction, bessel, .false.)

        n_elements = size(vec, kind=int32)

        ! Values that all equal the first have no spread. The loop runs past its end only then,
        ! which also covers a single value, where Bessel's n - 1 would divide 0 by 0.
        do i_element = 2, n_elements
            if (vec(i_element) /= vec(1)) exit
        end do
        if (i_element > n_elements) then
            std_dev = 0.0_real64
            return
        end if

        exponent = scaling_exponent(vec)
        mean_scaled = scaled_mean(vec, exponent)

        ! The distances from the mean get their own exponent: picked for the values, it leaves
        ! distances far smaller than the values (distinct values close together near 2**-470, say)
        ! with squares below tiny, which a build that flushes subnormals turns into a spread of 0.
        largest_distance = 0.0_real64
        do concurrent(i_element=1:n_elements) shared(vec, exponent, mean_scaled) reduce(max:largest_distance)
            largest_distance = max(largest_distance, abs(scale(vec(i_element), exponent) - mean_scaled))
        end do
        distance_exponent = scaling_exponent_for_largest(largest_distance)

        squares_sum_scaled = 0.0_real64
        do concurrent(i_element=1:n_elements) shared(vec, exponent, mean_scaled, distance_exponent) &
            reduce(+:squares_sum_scaled)
            squares_sum_scaled = squares_sum_scaled &
                                 + scale(scale(vec(i_element), exponent) - mean_scaled, distance_exponent)**2
        end do

        if (bessel) then
            divisor = real(n_elements - 1, kind=real64)
        else
            divisor = real(n_elements, kind=real64)
        end if
        ! One exponent at a time: together they can reach 1200, more than scale() takes safely
        ! on every compiler.
        std_dev = scale(scale(sqrt(squares_sum_scaled/divisor), -distance_exponent), -exponent)
    end function std_dev

    !> AUTHOR_FRANZ_ERIC_SILL
    !| The mean of `scale(vec, exponent)`, for [[f42_math_impl(module):mean(function)]] and
    !| [[f42_math_impl(module):std_dev(function)]], which keep working in those scaled
    !| coordinates.
    pure real(real64) function scaled_mean(vec, exponent)
        real(real64), dimension(:), intent(in) :: vec
            !! The values
        integer(int32), intent(in) :: exponent
            !! Power of two the values are scaled by, from
            !! [[f42_math_impl(module):scaling_exponent(function)]]

        integer(int32) :: i_element
        real(real64) :: scaled_sum

        scaled_sum = 0.0_real64
        do concurrent(i_element=1:size(vec, kind=int32)) shared(vec, exponent) reduce(+:scaled_sum)
            scaled_sum = scaled_sum + scale(vec(i_element), exponent)
        end do
        scaled_mean = scaled_sum/real(size(vec, kind=int32), real64)
    end function scaled_mean

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Clamps a value into a range `min_val <= val <= max_val`. If `max_val < min_val`, `min_val` is returned
    pure real(real64) function clamp_real(val, min_val, max_val) result(clamped)
        real(real64), intent(in) :: val
            !! Value to be clamped
        real(real64), intent(in) :: min_val
            !! Lower bound
        real(real64), intent(in) :: max_val
            !! Upper bound

        clamped = max(min_val, min(val, max_val))
    end function clamp_real

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Clamps a value into a range `min_val <= val <= max_val`. If `max_val < min_val`, `min_val` is returned
    pure integer(int32) function clamp_int(val, min_val, max_val) result(clamped)
        integer(int32), intent(in) :: val
            !! Value to be clamped
        integer(int32), intent(in) :: min_val
            !! Lower bound
        integer(int32), intent(in) :: max_val
            !! Upper bound

        clamped = max(min_val, min(val, max_val))
    end function clamp_int

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Compute logarithm for any base
    pure subroutine logx(val, base, exponent, ierr)
        real(real64), intent(in) :: val
            !! Value (`x` in \( b^y = x \))
        real(real64), intent(in) :: base
            !! Base (`b` in \( b^y = x \))
        real(real64), intent(out) :: exponent
            !! Exponent (`y` in \( b^y = x \))
        integer(int32), intent(out) :: ierr
            !! Error code

        call set_ok(ierr)

        call validate_in_range_real(val, ierr, min=above(0.0_real64), arg_pos=1_int32)
        call validate_in_range_real(base, ierr, min=above(0.0_real64), arg_pos=2_int32)
        if (is_close(base, 1.0_real64)) call set_err(ierr, ERR_DIVISION_BY_ZERO, arg_pos=2_int32)

        if (is_err(ierr)) return

        call logx_helper(val, base, exponent)
    end subroutine logx

    !> AUTHOR_FRANZ_ERIC_SILL
    !| (no input validation) Compute logarithm for any base: `log_base(val) = log(val)/log(base)`.
    !| Ensure `val > 0`, `base > 0` and `base /= 1`, yields a NaN/Inf result otherwise.
    !|
    !| For a caller that has already established those three facts about a whole array -- so the
    !| per-element check would only re-derive what is known -- and therefore wants the transform
    !| in a `do concurrent` with no shared `ierr` to write.
    pure subroutine logx_helper(val, base, exponent)
        real(real64), intent(in) :: val
            !! Value (`x` in \( b^y = x \)), must be `> 0`
        real(real64), intent(in) :: base
            !! Base (`b` in \( b^y = x \)), must be `> 0` and `/= 1`
        real(real64), intent(out) :: exponent
            !! Exponent (`y` in \( b^y = x \))

        if (base == 2.0_real64) then
            exponent = log(val)/LOG_2
        else
            exponent = log(val)/log(base)
        end if
    end subroutine logx_helper

    !> AUTHOR_FRANZ_ERIC_SILL
    !| `log(1 + x)`, accurate for tiny `x` as well. Forming `1 + x` first rounds away most digits of
    !| a tiny `x` -- `1 + 1e-15` is `1.00000000000000111` -- so `log(1 + x)` is 11% off there.
    !| Fortran has no `log1p` intrinsic. This takes the rounded `u = 1 + x` and corrects for the
    !| rounding it suffered, `log(u)*x/(u - 1)` (Goldberg, "What Every Computer Scientist Should Know
    !| About Floating-Point Arithmetic", Theorem 4), exact to a few ulps.
    !|
    !| The correction relies on `(1 + x) - 1` being evaluated as written, so it is spelled out in
    !| parentheses, which the Fortran standard requires a compiler to respect. gfortran does by
    !| default; ifx only with `-assume protect_parens`, which fpm.toml sets for every ifx build.
    !| Held in a variable instead, ifx folds `u - 1` back to `x` even then.
    !|
    !| (no input validation) Ensure `x > -1`; yields a NaN/Inf result otherwise.
    pure real(real64) function log1p(x)
        real(real64), intent(in) :: x
            !! Argument, must be `> -1`

        if ((1.0_real64 + x) == 1.0_real64) then
            ! `x` is below half an ulp of 1, where log(1 + x) = x to double precision
            log1p = x
        else
            log1p = log(1.0_real64 + x)*(x/((1.0_real64 + x) - 1.0_real64))
        end if
    end function log1p

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns the next representable float lower than a value. Helpful for exclusive upper bounds in ranges. Doesn't return denormals, thus `below(0.0_real64)==-tiny(1.0_real64)` and `below(tiny(1.0_real64))==0.0_real64`
    pure real(real64) function below(val)
        real(real64), intent(in) :: val

        if (val == 0.0_real64) then
            below = -tiny(1.0_real64)
        else if (val == tiny(1.0_real64)) then
            below = 0.0_real64
        else
            below = ieee_next_after(val, M_NEG_INF)
        end if
    end function below

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns the next representable float greater than a value. Helpful for exclusive upper bounds in ranges. Doesn't return denormals, thus `above(0.0_real64)==tiny(1.0_real64)` and `above(-tiny(1.0_real64))==0.0_real64`
    pure real(real64) function above(val)
        real(real64), intent(in) :: val

        if (val == 0.0_real64) then
            above = tiny(1.0_real64)
        else if (val == -tiny(1.0_real64)) then
            above = 0.0_real64
        else
            above = ieee_next_after(val, M_POS_INF)
        end if
    end function above

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Checks if two values are close to eachother, using a tolerance of `max(1d-12, EPS*max(abs(a), abs(b)))` with `EPS=CM_EPS`
    pure logical function is_close_default(a, b)
        real(real64), intent(in) :: a
            !! First variable of comparison `a==b`
        real(real64), intent(in) :: b
            !! Second variable of comparison `a==b`

        is_close_default = is_close_within(a, b, EPS)
    end function is_close_default

    pure logical function is_close_within(a, b, eps)
        real(real64), intent(in) :: a
            !! First variable of comparison `a==b`
        real(real64), intent(in) :: b
            !! Second variable of comparison `a==b`
        real(real64), intent(in) :: eps
            !! Relative tolerance factor, scaled by the larger operand. Pass a domain epsilon
            !! to compare on that domain's terms rather than the arithmetic's.

        real(real64) :: rel_tolerance

        if (ieee_is_finite(a) .and. ieee_is_finite(b)) then
            ! The absolute floor keeps the comparison meaningful where both operands are
            ! near zero and the relative term collapses with them.
            rel_tolerance = eps*max(abs(a), abs(b))
            is_close_within = abs(a - b) <= max(rel_tolerance, 1d-12)
        else
            is_close_within = a == b
        end if
    end function is_close_within

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns the given degrees in positive radian value \( -90^{\circ} \Rightarrow \frac{3\cdot \pi}{2}, \text{not} -\frac{\pi}{2} \)
    pure real(real64) function radians(degrees)
        real(real64), intent(in) :: degrees
            !! degrees to be converted

        radians = modulo(degrees, 360.0_real64)*PI/180
    end function radians

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns the given radians in positive degree value \( -\frac{\pi}{2} \Rightarrow 270^{\circ}, \text{not} -90^{\circ} \)
    pure real(real64) function degrees(radians)
        real(real64), intent(in) :: radians
            !! radians to be converted

        degrees = modulo(radians, 2*PI)*180/PI
    end function degrees

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns the given angle wrapped into \( (-\pi, \pi] \), the same direction on the circle:
    !| \( \pi \) stays \( \pi \), \( -\pi \Rightarrow \pi \), \( \frac{3\cdot \pi}{2} \Rightarrow -\frac{\pi}{2} \).
    !| An angle already in \( (-\pi, \pi] \) is returned unchanged, to the last bit.
    !| The angle must be finite; a NaN or infinite one gives NaN.
    pure elemental real(real64) function wrap_angle(angle) result(wrapped)
        real(real64), intent(in) :: angle
            !! angle to be wrapped, in radians

        if (angle > -PI .and. angle <= PI) then
            wrapped = angle
            return
        end if

        ! `modulo` lies in [0, 2*PI), so `PI - modulo` lies in (-PI, PI]. Rounding can still land
        ! a value a hair beyond PI on exactly -PI, which is the same direction as PI.
        wrapped = PI - modulo(PI - angle, 2*PI)
        if (wrapped <= -PI) wrapped = PI
    end function wrap_angle

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns the absolute distance around the circle between two angles, in \( [0, \pi] \): an
    !| angle just below \( \pi \) and one just above \( -\pi \) are close. Their difference is
    !| wrapped by [[f42_math_impl(module):wrap_angle(function)]], so it must be finite.
    pure elemental real(real64) function angular_distance(angle, reference_angle) result(distance)
        real(real64), intent(in) :: angle
            !! An angle in radians
        real(real64), intent(in) :: reference_angle
            !! The angle it is measured from, in radians

        distance = abs(wrap_angle(angle - reference_angle))
    end function angular_distance

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns \( 1 - \cos x \), computed as \( 2\sin^2(x/2) \), which keeps its full relative
    !| precision for small \( x \), where \( 1 - \cos x \) cancels.
    pure elemental real(real64) function one_minus_cosine(angle)
        real(real64), intent(in) :: angle
            !! Angle in radians

        one_minus_cosine = 2.0_real64*sin(0.5_real64*angle)**2
    end function one_minus_cosine

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Returns \( \ln(1 - x) \), accurate also where \( x \) is small and \( 1 - x \) would round
    !| away its digits: [[f42_math_impl(module):log1p(function)]] of \( -x \).
    !|
    !| (no input validation) Ensure `x < 1`; `x >= 1` yields an infinite or NaN result.
    pure elemental real(real64) function log_one_minus(x)
        real(real64), intent(in) :: x
            !! Argument, must be `< 1`

        log_one_minus = log1p(-x)
    end function log_one_minus

    !> AUTHOR_AARON_SCHROEDER
    !| Find the next power of two greater than or equal to n
    function next_power_of_two(n) result(power)
        integer(int32), intent(in) :: n
            !! input value
        integer(int32) :: power
            !! next greater value that is a power of two

        ! Guard against n<=0: for n==0, `n-1==-1` has all bits set, so `leadz(-1)==0` and the
        ! unguarded formula would compute `2**bit_size(n)`, an out-of-range shift. Negative n is
        ! similarly undefined. The smallest power of two is 1, so clamp to that.
        if (n <= 0) then
            power = 1
            return
        end if

        power = 2**(bit_size(n) - leadz(n - 1))
    end function next_power_of_two
end module f42_math_impl

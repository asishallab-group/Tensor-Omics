!> The `loess_smooth_2d` cases: the Gaussian-weighted mean of the used reference points within
!| the cutoff, the exact match that overrides it, the nearest-neighbour fallback and its tie rule,
!| the subset `indices_used` selects, and every bound and dimension check. Arguments are numbered
!| as the wrapper's dummies: n_total 1, n_target 2, x_ref 3, y_ref 4, indices_used 5, n_used 6,
!| x_query 7, kernel_sigma 8, kernel_cutoff 9.
!|
!| Not pinned: `y_out` after a refusal (undocumented), and a weighted sum that passes huge on
!| finite input (`y_ref = [huge, huge]` gives +Inf), which belongs to #223's class of overflow
!| cases.
module mod_test_loess_smooth_2d
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_stats, only: loess_smooth_2d
    use f42_math_impl, only: below
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_stats_fixtures, only: UNWRITTEN_REAL, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_loess_smooth_2d

    integer(int32), parameter :: ARG_N_TOTAL = 1, ARG_N_TARGET = 2, ARG_X_REF = 3, ARG_Y_REF = 4, &
                                 ARG_INDICES_USED = 5, ARG_N_USED = 6, ARG_X_QUERY = 7, ARG_SIGMA = 8, &
                                 ARG_CUTOFF = 9
    !> A cutoff, in units of sigma, that no distance in these cases reaches: every used point is
    !| weighted.
    real(real64), parameter :: WIDE_CUTOFF = 1.0e300_real64

contains

    !> Every case of `loess_smooth_2d`.
    function get_all_tests_loess_smooth_2d() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(14))
        all_tests(1) = test_case("test_loess_smooth_2d_exact_match", test_loess_smooth_2d_exact_match)
        all_tests(2) = test_case("test_loess_smooth_2d_equal_weights", test_loess_smooth_2d_equal_weights)
        all_tests(3) = test_case("test_loess_smooth_2d_unequal_weights", test_loess_smooth_2d_unequal_weights)
        all_tests(4) = test_case("test_loess_smooth_2d_cutoff_boundary", test_loess_smooth_2d_cutoff_boundary)
        all_tests(5) = test_case("test_loess_smooth_2d_zero_cutoff", test_loess_smooth_2d_zero_cutoff)
        all_tests(6) = test_case("test_loess_smooth_2d_zero_sigma", test_loess_smooth_2d_zero_sigma)
        all_tests(7) = test_case("test_loess_smooth_2d_nearest_tie", test_loess_smooth_2d_nearest_tie)
        all_tests(8) = test_case("test_loess_smooth_2d_weights_underflow", test_loess_smooth_2d_weights_underflow)
        all_tests(9) = test_case("test_loess_smooth_2d_indices_select_a_subset", test_loess_smooth_2d_indices_select_a_subset)
        all_tests(10) = test_case("test_loess_smooth_2d_one_used_point", test_loess_smooth_2d_one_used_point)
        all_tests(11) = test_case("test_loess_smooth_2d_dimensions", test_loess_smooth_2d_dimensions)
        all_tests(12) = test_case("test_loess_smooth_2d_sigma_and_cutoff_bounds", test_loess_smooth_2d_sigma_and_cutoff_bounds)
        all_tests(13) = test_case("test_loess_smooth_2d_indices_used_bounds", test_loess_smooth_2d_indices_used_bounds)
        all_tests(14) = test_case("test_loess_smooth_2d_rejects_nan_and_inf", test_loess_smooth_2d_rejects_nan_and_inf)
    end function get_all_tests_loess_smooth_2d

    !> Smooths at every query with every reference point used, and checks ierr OK and each result
    !| against `expected` within `tol`.
    subroutine check_smoothed(x_ref, y_ref, x_query, kernel_sigma, kernel_cutoff, expected, tol, msg)
        real(real64), contiguous, intent(in) :: x_ref(:), y_ref(:), x_query(:), expected(:)
        real(real64), intent(in) :: kernel_sigma, kernel_cutoff, tol
        character(*), intent(in) :: msg
        integer(int32) :: indices_used(size(x_ref)), i_ref
        real(real64) :: y_out(size(x_query))
        integer(int32) :: ierr

        do i_ref = 1, size(x_ref)
            indices_used(i_ref) = i_ref
        end do
        y_out = UNWRITTEN_REAL
        call loess_smooth_2d(size(x_ref, kind=int32), size(x_query, kind=int32), x_ref, y_ref, indices_used, &
                             size(indices_used, kind=int32), x_query, kernel_sigma, kernel_cutoff, y_out, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_array_real(y_out, expected, size(expected, kind=int32), tol, msg//": y_out")
    end subroutine check_smoothed

    !> Calls loess_smooth_2d and checks that it refuses with `code`, naming argument `arg_pos`.
    subroutine check_refused(n_total, n_target, x_ref, y_ref, indices_used, n_used, x_query, kernel_sigma, &
                             kernel_cutoff, code, arg_pos, msg)
        integer(int32), intent(in) :: n_total, n_target, n_used, code, arg_pos
        real(real64), contiguous, intent(in) :: x_ref(:), y_ref(:), x_query(:)
        integer(int32), contiguous, intent(in) :: indices_used(:)
        real(real64), intent(in) :: kernel_sigma, kernel_cutoff
        character(*), intent(in) :: msg
        real(real64) :: y_out(size(x_query))
        integer(int32) :: ierr

        call loess_smooth_2d(n_total, n_target, x_ref, y_ref, indices_used, n_used, x_query, kernel_sigma, &
                             kernel_cutoff, y_out, ierr)
        call assert_err(ierr, code, msg, arg_pos)
    end subroutine check_refused

    !> A query equal to a used x returns that point's y exactly, even after a point close by was
    !| weighted: x = 1 lies 2**-52 from the first query and comes first, so its weight is added
    !| before the match at nearest(1, +1) is found, and the match still wins (7, not a mean of 3
    !| and 7). The second query matches x = 3 exactly: 11.
    subroutine test_loess_smooth_2d_exact_match()
        real(real64) :: x_ref(3), y_ref(3), x_query(2), expected(2)

        x_ref = [1.0_real64, nearest(1.0_real64, 1.0_real64), 3.0_real64]
        y_ref = [3.0_real64, 7.0_real64, 11.0_real64]
        x_query = [nearest(1.0_real64, 1.0_real64), 3.0_real64]
        expected = [7.0_real64, 11.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, WIDE_CUTOFF, expected, 0.0_real64, &
                            "test_loess_smooth_2d_exact_match")
    end subroutine test_loess_smooth_2d_exact_match

    !> Two points at equal distance get equal weights w = exp(-0.25): x = 1 and 2 with y = 0 and 4,
    !| queried at 1.5, give (0*w + 4*w)/(w + w) = 2. Each step is exact (4*w and w + w are powers
    !| of two times w), so the result is exactly 2.
    subroutine test_loess_smooth_2d_equal_weights()
        real(real64) :: x_ref(2), y_ref(2), x_query(1), expected(1)

        x_ref = [1.0_real64, 2.0_real64]
        y_ref = [0.0_real64, 4.0_real64]
        x_query = [1.5_real64]
        expected = [2.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, WIDE_CUTOFF, expected, 0.0_real64, &
                            "test_loess_smooth_2d_equal_weights")
    end subroutine test_loess_smooth_2d_equal_weights

    !> x = 0, 1, 2 with y = 0, 10, 20, sigma 1, every point inside the cutoff. The weights are
    !| exp(-(q - x)**2), and the expected means were computed apart from the code, with Python's
    !| decimal module at 50 digits on the exact doubles 0.9 and 1.1:
    !| (10*exp(-0.01) + 20*exp(-1.21))/(exp(-0.81) + exp(-0.01) + exp(-1.21)) = 9.15376868907830137 and,
    !| mirrored, 10.84623131092169957. `exp` is a library call that may differ in the last ulp
    !| between compilers and profiles, hence the tolerance.
    subroutine test_loess_smooth_2d_unequal_weights()
        real(real64) :: x_ref(3), y_ref(3), x_query(2), expected(2)

        x_ref = [0.0_real64, 1.0_real64, 2.0_real64]
        y_ref = [0.0_real64, 10.0_real64, 20.0_real64]
        x_query = [0.9_real64, 1.1_real64]
        expected = [9.15376868907830137_real64, 10.84623131092169957_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, WIDE_CUTOFF, expected, 1.0e-12_real64, &
                            "test_loess_smooth_2d_unequal_weights")
    end subroutine test_loess_smooth_2d_unequal_weights

    !> A point is weighted when its distance is at most cutoff*sigma. Query 0 between x = -1 and 1
    !| (y = 0 and 4): with cutoff 1 both lie on the boundary and are weighted alike, giving exactly
    !| 2; with the next double below 1 neither is, and the fallback takes the nearest neighbour,
    !| the first of the tie, 0. With sigma 2 a cutoff of 0.5 is the boundary again: 2.
    subroutine test_loess_smooth_2d_cutoff_boundary()
        real(real64) :: x_ref(2), y_ref(2), x_query(1), expected(1)

        x_ref = [-1.0_real64, 1.0_real64]
        y_ref = [0.0_real64, 4.0_real64]
        x_query = [0.0_real64]
        expected = [2.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, 1.0_real64, expected, 0.0_real64, &
                            "test_loess_smooth_2d_cutoff_boundary: on it")
        call check_smoothed(x_ref, y_ref, x_query, 2.0_real64, 0.5_real64, expected, 0.0_real64, &
                            "test_loess_smooth_2d_cutoff_boundary: in units of sigma")
        expected = [0.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, nearest(1.0_real64, -1.0_real64), expected, &
                            0.0_real64, "test_loess_smooth_2d_cutoff_boundary: just below it")
    end subroutine test_loess_smooth_2d_cutoff_boundary

    !> A cutoff of 0 weights only points at distance 0, which the exact match takes first, so every
    !| other query gets its nearest neighbour: 0.9 among x = 0, 1, 2 gives y(2) = 10, where a wide
    !| cutoff gives 9.15 (test_loess_smooth_2d_unequal_weights).
    subroutine test_loess_smooth_2d_zero_cutoff()
        real(real64) :: x_ref(3), y_ref(3), x_query(1), expected(1)

        x_ref = [0.0_real64, 1.0_real64, 2.0_real64]
        y_ref = [0.0_real64, 10.0_real64, 20.0_real64]
        x_query = [0.9_real64]
        expected = [10.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, 0.0_real64, expected, 0.0_real64, &
                            "test_loess_smooth_2d_zero_cutoff")
    end subroutine test_loess_smooth_2d_zero_cutoff

    !> A sigma of 0, the bound's last valid value, switches the kernel off whatever the cutoff:
    !| every query gets its nearest neighbour, 10 for 0.9 among x = 0, 1, 2, and 20 for 1.6.
    subroutine test_loess_smooth_2d_zero_sigma()
        real(real64) :: x_ref(3), y_ref(3), x_query(2), expected(2)

        x_ref = [0.0_real64, 1.0_real64, 2.0_real64]
        y_ref = [0.0_real64, 10.0_real64, 20.0_real64]
        x_query = [0.9_real64, 1.6_real64]
        expected = [10.0_real64, 20.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 0.0_real64, WIDE_CUTOFF, expected, 0.0_real64, &
                            "test_loess_smooth_2d_zero_sigma")
    end subroutine test_loess_smooth_2d_zero_sigma

    !> Two nearest neighbours at the same distance: the first in `indices_used` order wins, not the
    !| lower index. Query 0 between x = -1 (y = 5) and x = 1 (y = 9), kernel off: 5 when the indices
    !| are [1, 2], 9 when they are [2, 1].
    subroutine test_loess_smooth_2d_nearest_tie()
        real(real64) :: x_ref(2), y_ref(2), x_query(1), y_out(1)
        integer(int32) :: indices_used(2), ierr

        x_ref = [-1.0_real64, 1.0_real64]
        y_ref = [5.0_real64, 9.0_real64]
        x_query = [0.0_real64]

        indices_used = [1, 2]
        call loess_smooth_2d(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 0.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_nearest_tie: [1, 2], ierr")
        call assert_equal_real(y_out(1), 5.0_real64, 0.0_real64, "test_loess_smooth_2d_nearest_tie: [1, 2]")

        indices_used = [2, 1]
        call loess_smooth_2d(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 0.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_nearest_tie: [2, 1], ierr")
        call assert_equal_real(y_out(1), 9.0_real64, 0.0_real64, "test_loess_smooth_2d_nearest_tie: [2, 1]")
    end subroutine test_loess_smooth_2d_nearest_tie

    !> A query 40 sigmas from the nearest point has weights exp(-1600) and exp(-1681), both 0 in
    !| double precision, so nothing is weighted and the nearest neighbour is taken: 41 among x = 0
    !| and 1 (y = 2 and 6) gives 6.
    subroutine test_loess_smooth_2d_weights_underflow()
        real(real64) :: x_ref(2), y_ref(2), x_query(1), expected(1)

        x_ref = [0.0_real64, 1.0_real64]
        y_ref = [2.0_real64, 6.0_real64]
        x_query = [41.0_real64]
        expected = [6.0_real64]
        call check_smoothed(x_ref, y_ref, x_query, 1.0_real64, WIDE_CUTOFF, expected, 0.0_real64, &
                            "test_loess_smooth_2d_weights_underflow")
    end subroutine test_loess_smooth_2d_weights_underflow

    !> Only the points `indices_used` names count. Of x = 0, 1, 2 (y = 0, 100, 16) only 1 and 3 are
    !| used, so the query 1 is no exact match: both used points lie at distance 1, and the mean
    !| (0*w + 16*w)/(w + w) is exactly 8; the excluded point would have given 100.
    subroutine test_loess_smooth_2d_indices_select_a_subset()
        real(real64) :: x_ref(3), y_ref(3), x_query(1), y_out(1)
        integer(int32) :: indices_used(2), ierr

        x_ref = [0.0_real64, 1.0_real64, 2.0_real64]
        y_ref = [0.0_real64, 100.0_real64, 16.0_real64]
        x_query = [1.0_real64]
        indices_used = [1, 3]
        call loess_smooth_2d(3_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_indices_select_a_subset: ierr")
        call assert_equal_real(y_out(1), 8.0_real64, 0.0_real64, "test_loess_smooth_2d_indices_select_a_subset")
    end subroutine test_loess_smooth_2d_indices_select_a_subset

    !> With one used point (x = 5, y = 8; the other is excluded) every query gets 8: weighted
    !| (8*w/w, exact since 8 is a power of two), matched exactly, or by the fallback once the
    !| weight underflows at a distance of 995.
    subroutine test_loess_smooth_2d_one_used_point()
        real(real64) :: x_ref(2), y_ref(2), x_query(3), y_out(3), expected(3)
        integer(int32) :: indices_used(1), ierr

        x_ref = [0.0_real64, 5.0_real64]
        y_ref = [3.0_real64, 8.0_real64]
        x_query = [4.0_real64, 5.0_real64, 1000.0_real64]
        indices_used = [2]
        expected = [8.0_real64, 8.0_real64, 8.0_real64]
        call loess_smooth_2d(2_int32, 3_int32, x_ref, y_ref, indices_used, 1_int32, x_query, 1.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_one_used_point: ierr")
        call assert_equal_array_real(y_out, expected, 3, 0.0_real64, "test_loess_smooth_2d_one_used_point")
    end subroutine test_loess_smooth_2d_one_used_point

    !> n_total, n_target and n_used are each refused at 0 (ERR_EMPTY_INPUT) and -1
    !| (ERR_INVALID_INPUT), naming it, while the other two stay valid; 1 for all three, their last
    !| valid value, smooths at distance 1 from the one point to its y, 8 (8*w/w, exact).
    subroutine test_loess_smooth_2d_dimensions()
        real(real64) :: x_ref(1), y_ref(1), x_query(1), y_out(1)
        integer(int32) :: indices_used(1), ierr, i_size
        integer(int32), parameter :: INVALID_SIZES(2) = [0_int32, -1_int32]
        integer(int32), parameter :: CODES(2) = [ERR_EMPTY_INPUT, ERR_INVALID_INPUT]

        x_ref = [2.0_real64]
        y_ref = [8.0_real64]
        x_query = [3.0_real64]
        indices_used = [1]

        call loess_smooth_2d(1_int32, 1_int32, x_ref, y_ref, indices_used, 1_int32, x_query, 1.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_dimensions: all 1, ierr")
        call assert_equal_real(y_out(1), 8.0_real64, 0.0_real64, "test_loess_smooth_2d_dimensions: all 1")

        do i_size = 1, 2
            call check_refused(INVALID_SIZES(i_size), 1_int32, x_ref, y_ref, indices_used, 1_int32, x_query, &
                               1.0_real64, WIDE_CUTOFF, CODES(i_size), ARG_N_TOTAL, &
                               "test_loess_smooth_2d_dimensions: n_total "//INVALID_SIZES(i_size))
            call check_refused(1_int32, INVALID_SIZES(i_size), x_ref, y_ref, indices_used, 1_int32, x_query, &
                               1.0_real64, WIDE_CUTOFF, CODES(i_size), ARG_N_TARGET, &
                               "test_loess_smooth_2d_dimensions: n_target "//INVALID_SIZES(i_size))
            call check_refused(1_int32, 1_int32, x_ref, y_ref, indices_used, INVALID_SIZES(i_size), x_query, &
                               1.0_real64, WIDE_CUTOFF, CODES(i_size), ARG_N_USED, &
                               "test_loess_smooth_2d_dimensions: n_used "//INVALID_SIZES(i_size))
        end do
    end subroutine test_loess_smooth_2d_dimensions

    !> kernel_sigma and kernel_cutoff lie in [0, ...): -tiny is refused (ERR_INVALID_INPUT), and
    !| NaN and +-Inf (ERR_NAN_INF), naming the argument; 0 is accepted (the values 0 gives are
    !| test_loess_smooth_2d_zero_sigma's and test_loess_smooth_2d_zero_cutoff's).
    subroutine test_loess_smooth_2d_sigma_and_cutoff_bounds()
        real(real64) :: x_ref(2), y_ref(2), x_query(1), y_out(1)
        integer(int32) :: indices_used(2), ierr, i_value

        x_ref = [0.0_real64, 1.0_real64]
        y_ref = [2.0_real64, 6.0_real64]
        x_query = [0.25_real64]
        indices_used = [1, 2]

        call check_refused(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, below(0.0_real64), &
                           WIDE_CUTOFF, ERR_INVALID_INPUT, ARG_SIGMA, "test_loess_smooth_2d_sigma_and_cutoff_bounds: sigma -tiny")
        call check_refused(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                           below(0.0_real64), ERR_INVALID_INPUT, ARG_CUTOFF, &
                           "test_loess_smooth_2d_sigma_and_cutoff_bounds: cutoff -tiny")
        do i_value = 1, N_NON_FINITE
            call check_refused(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, &
                               non_finite_value(i_value), WIDE_CUTOFF, ERR_NAN_INF, ARG_SIGMA, &
                               "test_loess_smooth_2d_sigma_and_cutoff_bounds: sigma "//trim(NON_FINITE_NAMES(i_value)))
            call check_refused(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                               non_finite_value(i_value), ERR_NAN_INF, ARG_CUTOFF, &
                               "test_loess_smooth_2d_sigma_and_cutoff_bounds: cutoff "//trim(NON_FINITE_NAMES(i_value)))
        end do

        ! the last valid value of each: 0.25 is nearer to x = 0, so the fallback gives 2
        call loess_smooth_2d(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 0.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_sigma_and_cutoff_bounds: sigma 0, ierr")
        call assert_equal_real(y_out(1), 2.0_real64, 0.0_real64, "test_loess_smooth_2d_sigma_and_cutoff_bounds: sigma 0")
        call loess_smooth_2d(2_int32, 1_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                             0.0_real64, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_sigma_and_cutoff_bounds: cutoff 0, ierr")
        call assert_equal_real(y_out(1), 2.0_real64, 0.0_real64, "test_loess_smooth_2d_sigma_and_cutoff_bounds: cutoff 0")
    end subroutine test_loess_smooth_2d_sigma_and_cutoff_bounds

    !> Every entry of indices_used lies in [1, n_total]: 0 and n_total + 1 are refused, naming it;
    !| 1 and n_total are accepted and select that point, which the query matches exactly.
    subroutine test_loess_smooth_2d_indices_used_bounds()
        real(real64) :: x_ref(3), y_ref(3), x_query(1), y_out(1)
        integer(int32) :: indices_used(1), ierr

        x_ref = [0.0_real64, 1.0_real64, 2.0_real64]
        y_ref = [5.0_real64, 6.0_real64, 7.0_real64]

        x_query = [0.0_real64]
        indices_used = [1]
        call loess_smooth_2d(3_int32, 1_int32, x_ref, y_ref, indices_used, 1_int32, x_query, 1.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_indices_used_bounds: 1, ierr")
        call assert_equal_real(y_out(1), 5.0_real64, 0.0_real64, "test_loess_smooth_2d_indices_used_bounds: 1")

        x_query = [2.0_real64]
        indices_used = [3]
        call loess_smooth_2d(3_int32, 1_int32, x_ref, y_ref, indices_used, 1_int32, x_query, 1.0_real64, &
                             WIDE_CUTOFF, y_out, ierr)
        call assert_err(ierr, ERR_OK, "test_loess_smooth_2d_indices_used_bounds: n_total, ierr")
        call assert_equal_real(y_out(1), 7.0_real64, 0.0_real64, "test_loess_smooth_2d_indices_used_bounds: n_total")

        indices_used = [0]
        call check_refused(3_int32, 1_int32, x_ref, y_ref, indices_used, 1_int32, x_query, 1.0_real64, WIDE_CUTOFF, &
                           ERR_INVALID_INPUT, ARG_INDICES_USED, "test_loess_smooth_2d_indices_used_bounds: 0")
        indices_used = [4]
        call check_refused(3_int32, 1_int32, x_ref, y_ref, indices_used, 1_int32, x_query, 1.0_real64, WIDE_CUTOFF, &
                           ERR_INVALID_INPUT, ARG_INDICES_USED, "test_loess_smooth_2d_indices_used_bounds: n_total + 1")
    end subroutine test_loess_smooth_2d_indices_used_bounds

    !> NaN, +Inf and -Inf are refused in x_ref, y_ref and x_query (ERR_NAN_INF), each naming its
    !| argument, in the first and in the last element.
    subroutine test_loess_smooth_2d_rejects_nan_and_inf()
        real(real64) :: x_ref(2), y_ref(2), x_query(2)
        integer(int32) :: indices_used(2), i_value, position
        character(len=80) :: what

        indices_used = [1, 2]
        do i_value = 1, N_NON_FINITE
            do position = 1, 2
                what = "test_loess_smooth_2d_rejects_nan_and_inf: "//trim(NON_FINITE_NAMES(i_value))//" in"

                call reset()
                x_ref(position) = non_finite_value(i_value)
                call check_refused(2_int32, 2_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                                   WIDE_CUTOFF, ERR_NAN_INF, ARG_X_REF, trim(what)//" x_ref, element "//position)
                call reset()
                y_ref(position) = non_finite_value(i_value)
                call check_refused(2_int32, 2_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                                   WIDE_CUTOFF, ERR_NAN_INF, ARG_Y_REF, trim(what)//" y_ref, element "//position)
                call reset()
                x_query(position) = non_finite_value(i_value)
                call check_refused(2_int32, 2_int32, x_ref, y_ref, indices_used, 2_int32, x_query, 1.0_real64, &
                                   WIDE_CUTOFF, ERR_NAN_INF, ARG_X_QUERY, trim(what)//" x_query, element "//position)
            end do
        end do

    contains

        subroutine reset()
            x_ref = [0.0_real64, 1.0_real64]
            y_ref = [2.0_real64, 6.0_real64]
            x_query = [0.25_real64, 0.75_real64]
        end subroutine reset
    end subroutine test_loess_smooth_2d_rejects_nan_and_inf
end module mod_test_loess_smooth_2d

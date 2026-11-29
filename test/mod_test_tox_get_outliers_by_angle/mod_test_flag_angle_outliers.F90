!> The `flag_angle_outliers` cases: the strict rule `v > 0 .and. v > threshold`, against the
!| thresholds `compute_angle_outlier_threshold` gives (ties, zeros, the largest value at every
!| level) and against any threshold the caller passes, and every input check.
module mod_test_flag_angle_outliers
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use tox_get_outliers_by_angle, only: compute_angle_outlier_threshold, flag_angle_outliers
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: NAN_VALUE, INF_VALUE, RELATIVE_SENTINEL
    implicit none
    private
    public :: get_all_tests_flag_angle_outliers

contains

    !> Every case of `flag_angle_outliers`.
    function get_all_tests_flag_angle_outliers() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(4))
        all_tests(1) = test_case("test_threshold_and_flags_with_ties_and_zeros", &
                                 test_threshold_and_flags_with_ties_and_zeros)
        all_tests(2) = test_case("test_flag_rule", test_flag_rule)
        all_tests(3) = test_case("test_largest_flagged_iff_above_threshold", test_largest_flagged_iff_above_threshold)
        all_tests(4) = test_case("test_validation_flag_angle_outliers", test_validation_flag_angle_outliers)
    end function get_all_tests_flag_angle_outliers

    !> Ties all reach the threshold; zeros never count as outliers, even when they are the
    !| threshold.
    subroutine test_threshold_and_flags_with_ties_and_zeros()
        real(real64) :: ties(4), zeros(3), threshold
        logical(c_bool) :: flags_ties(4), flags_zeros(3)
        integer(int32) :: ierr

        ! 2, 2, 2: every quantile is 2, and no value lies strictly above it -- all equal, none flagged
        ties = [2.0_real64, RELATIVE_SENTINEL, 2.0_real64, 2.0_real64]
        call compute_angle_outlier_threshold(4, ties, threshold, quantile_level=0.5_real64, ierr=ierr)
        call assert_err(ierr, ERR_OK, "ties: ierr")
        call assert_equal_real(threshold, 2.0_real64, 0.0_real64, "ties: threshold 2")
        flags_ties = .true.
        call flag_angle_outliers(4, ties, threshold, flags_ties, ierr=ierr)
        call assert_false(any(flags_ties), "ties: values equal to the threshold are not flagged")

        ! 0, 0: the threshold is 0, but a deviation of zero is never an outlier
        zeros = [0.0_real64, 0.0_real64, RELATIVE_SENTINEL]
        call compute_angle_outlier_threshold(3, zeros, threshold, ierr=ierr)
        call assert_equal_real(threshold, 0.0_real64, 0.0_real64, "zeros: threshold 0")
        flags_zeros = .true.
        call flag_angle_outliers(3, zeros, threshold, flags_zeros, ierr=ierr)
        call assert_false(any(flags_zeros), "zeros: nothing flagged")
    end subroutine test_threshold_and_flags_with_ties_and_zeros

    !> is_outlier = v > 0 .and. v > threshold, whatever threshold the caller passes.
    subroutine test_flag_rule()
        logical(c_bool), parameter :: expected_below_all(4) = [.false._c_bool, .false._c_bool, .true._c_bool, .true._c_bool]
        logical(c_bool), parameter :: expected_largest_only(4) = [.false._c_bool, .false._c_bool, .false._c_bool, &
                                                                  .true._c_bool]
        real(real64) :: values(4)
        logical(c_bool) :: is_outlier(4)
        integer(int32) :: ierr

        values = [RELATIVE_SENTINEL, 0.0_real64, 0.5_real64, 3.0_real64]

        ! a negative threshold must not reach the sentinel or the zero
        is_outlier = .true.
        call flag_angle_outliers(4, values, -5.0_real64, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_OK, "flag rule: ierr")
        call assert_equal_array_logical(is_outlier, expected_below_all, 4, "flag rule: negative threshold")
        ! a value exactly equal to the threshold is not flagged
        call flag_angle_outliers(4, values, 0.5_real64, is_outlier, ierr=ierr)
        call assert_equal_array_logical(is_outlier, expected_largest_only, 4, &
                                        "flag rule: a value equal to the threshold is not flagged")
        call flag_angle_outliers(4, values, 0.6_real64, is_outlier, ierr=ierr)
        call assert_equal_array_logical(is_outlier, expected_largest_only, 4, "flag rule: above one value")
        call flag_angle_outliers(4, values, huge(1.0_real64), is_outlier, ierr=ierr)
        call assert_false(any(is_outlier), "flag rule: huge threshold flags nothing")
    end subroutine test_flag_rule

    !> A ranking cut with a strict comparison: the largest value is flagged exactly when it lies
    !| strictly above the threshold -- at every level for a unique maximum below level 1, never for
    !| top values that tie at the threshold.
    subroutine test_largest_flagged_iff_above_threshold()
        integer(int32), parameter :: n_genes = 24
        real(real64) :: values(n_genes), threshold, level, tied_top(5)
        logical(c_bool) :: is_outlier(n_genes), tied_flags(5)
        integer(int32) :: ierr, i_gene, i_level, i_largest

        ! distinct values 0.5 * (7 i mod 23), with every fifth gene a sentinel
        do i_gene = 1, n_genes
            values(i_gene) = 0.5_real64*real(mod(7*i_gene, 23), real64)
            if (mod(i_gene, 5) == 0) values(i_gene) = RELATIVE_SENTINEL
        end do
        i_largest = maxloc(values, dim=1)

        do i_level = 0, 10
            level = real(i_level, real64)/10.0_real64
            call compute_angle_outlier_threshold(n_genes, values, threshold, quantile_level=level, ierr=ierr)
            call assert_err(ierr, ERR_OK, "largest: ierr at level "//level)
            call flag_angle_outliers(n_genes, values, threshold, is_outlier, ierr=ierr)
            call assert_true(is_outlier(i_largest) .eqv. (values(i_largest) > threshold), &
                             "largest: flagged iff strictly above the threshold, at level "//level)
        end do

        ! a unique maximum above the interpolated threshold: level 0.9 over the 20 values puts the
        ! type-7 rank at 0.9 * 19 + 1 = 18.1, below the two largest, so the maximum is flagged
        call compute_angle_outlier_threshold(n_genes, values, threshold, quantile_level=0.9_real64, ierr=ierr)
        call flag_angle_outliers(n_genes, values, threshold, is_outlier, ierr=ierr)
        call assert_true(is_outlier(i_largest), "largest: a unique maximum above the threshold is flagged")
        ! level 1 makes the threshold the maximum itself, which is then not above it
        call compute_angle_outlier_threshold(n_genes, values, threshold, quantile_level=1.0_real64, ierr=ierr)
        call flag_angle_outliers(n_genes, values, threshold, is_outlier, ierr=ierr)
        call assert_false(any(is_outlier), "largest: at level 1 nothing lies above the threshold")

        ! 1, 2, 5, 5, 5: level 0.5 has rank 3, the first of the tied top values, so the threshold is
        ! 5 and none of the tied maxima is flagged
        tied_top = [1.0_real64, 5.0_real64, 2.0_real64, 5.0_real64, 5.0_real64]
        call compute_angle_outlier_threshold(5, tied_top, threshold, quantile_level=0.5_real64, ierr=ierr)
        call assert_equal_real(threshold, 5.0_real64, 0.0_real64, "tied top: threshold equals the tied maxima")
        tied_flags = .true.
        call flag_angle_outliers(5, tied_top, threshold, tied_flags, ierr=ierr)
        call assert_false(any(tied_flags), "tied top: maxima tied at the threshold are not flagged")
    end subroutine test_largest_flagged_iff_above_threshold

    subroutine test_validation_flag_angle_outliers()
        real(real64), parameter :: value_negative(2) = [-0.5_real64, 0.0_real64], value_nan(2) = [NAN_VALUE, 0.0_real64]
        real(real64) :: values(2)
        logical(c_bool) :: is_outlier(2)
        integer(int32) :: ierr

        values = [0.0_real64, RELATIVE_SENTINEL]

        call flag_angle_outliers(2, values, -1.0_real64, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_OK, "flag: valid input, any finite threshold")
        call flag_angle_outliers(0, values, 1.0_real64, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "flag: n_genes 0", 1)
        call flag_angle_outliers(2, value_negative, 1.0_real64, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "flag: negative value other than the sentinel", 2)
        call flag_angle_outliers(2, value_nan, 1.0_real64, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "flag: NaN value", 2)
        call flag_angle_outliers(2, values, NAN_VALUE, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "flag: NaN threshold", 3)
        call flag_angle_outliers(2, values, INF_VALUE, is_outlier, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "flag: infinite threshold", 3)
    end subroutine test_validation_flag_angle_outliers
end module mod_test_flag_angle_outliers

!> The `bitmasks_from_logical_2D` cases, through the generated wrapper: every column of flags
!| packs into a column of words of its own, padded to whole words. Every output word is pre-filled
!| with all bits set, so a word the procedure does not write shows. Arguments are numbered as the
!| wrapper's dummies: n_bits 1, n_masks 2, n_words 3.
!|
!| Not pinned: `bitmasks` after a refusal (undocumented).
module mod_test_bitmasks_from_logical_2D
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_bit_masks, only: bitmasks_from_logical_2D
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, ALL_BITS
    implicit none
    private
    public :: get_all_tests_bitmasks_from_logical_2D

    integer(int32), parameter :: ARG_N_BITS = 1, ARG_N_MASKS = 2, ARG_N_WORDS = 3

contains

    !> Every case of `bitmasks_from_logical_2D`.
    function get_all_tests_bitmasks_from_logical_2D() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(5))
        all_tests(1) = test_case("test_bitmasks_from_logical_2D_values", test_bitmasks_from_logical_2D_values)
        all_tests(2) = test_case("test_bitmasks_from_logical_2D_one_mask", test_bitmasks_from_logical_2D_one_mask)
        all_tests(3) = test_case("test_bitmasks_from_logical_2D_n_bits_bounds", &
                                 test_bitmasks_from_logical_2D_n_bits_bounds)
        all_tests(4) = test_case("test_bitmasks_from_logical_2D_n_masks_bounds", &
                                 test_bitmasks_from_logical_2D_n_masks_bounds)
        all_tests(5) = test_case("test_bitmasks_from_logical_2D_n_words_bounds", &
                                 test_bitmasks_from_logical_2D_n_words_bounds)
    end function get_all_tests_bitmasks_from_logical_2D

    !> Three columns of 33 flags: each column packs into its own 2 words.
    !| column 1: flags 1, 33 -> [bit 0 -> 1, bit 0 -> 1]
    !| column 2: flag 32 only -> [bit 31 -> -2^31, 0]
    !| column 3: all 33 flags -> [all 32 bits -> -1, flag 33 alone in word 2 -> 1]
    subroutine test_bitmasks_from_logical_2D_values()
        integer(int32), parameter :: n_bits = 33_int32, n_masks = 3_int32, n_words = 2_int32
        logical(c_bool) :: flags(n_bits, n_masks)
        integer(int32) :: bitmasks(n_words, n_masks), expected(n_words, n_masks), ierr

        flags = .false._c_bool
        flags(1, 1) = .true._c_bool
        flags(33, 1) = .true._c_bool
        flags(32, 2) = .true._c_bool
        flags(:, 3) = .true._c_bool
        bitmasks = ALL_BITS
        expected(:, 1) = [1_int32, 1_int32]
        expected(:, 2) = [ONLY_BIT_31, 0_int32]
        expected(:, 3) = [ALL_BITS, 1_int32]

        call bitmasks_from_logical_2D(n_bits, n_masks, n_words, flags, bitmasks, ierr)

        call assert_err(ierr, ERR_OK, "test_bitmasks_from_logical_2D_values: ierr")
        call assert_equal_array_int(bitmasks, expected, n_words*n_masks, "test_bitmasks_from_logical_2D_values: words", &
                                    n_rows=n_words)
    end subroutine test_bitmasks_from_logical_2D_values

    !> One mask, n_masks 1 (the last valid value): flags 32 and 33 of 33 -> [bit 31 -> -2^31, bit 0 -> 1].
    subroutine test_bitmasks_from_logical_2D_one_mask()
        integer(int32), parameter :: n_bits = 33_int32, n_masks = 1_int32, n_words = 2_int32
        logical(c_bool) :: flags(n_bits, n_masks)
        integer(int32) :: bitmasks(n_words, n_masks), expected(n_words, n_masks), ierr

        flags = .false._c_bool
        flags(32, 1) = .true._c_bool
        flags(33, 1) = .true._c_bool
        bitmasks = ALL_BITS
        expected(:, 1) = [ONLY_BIT_31, 1_int32]

        call bitmasks_from_logical_2D(n_bits, n_masks, n_words, flags, bitmasks, ierr)

        call assert_err(ierr, ERR_OK, "test_bitmasks_from_logical_2D_one_mask: ierr")
        call assert_equal_array_int(bitmasks, expected, n_words*n_masks, "test_bitmasks_from_logical_2D_one_mask: words")
    end subroutine test_bitmasks_from_logical_2D_one_mask

    !> n_bits 0 and -1 are refused (ERR_INVALID_INPUT), naming n_bits. n_words is 0, what 0 flags
    !| take; for -1 it is wrong as well, and the first fault found is the one named. 1 is accepted:
    !| two masks of one flag, set and clear, pack to the words 1 and 0.
    subroutine test_bitmasks_from_logical_2D_n_bits_bounds()
        logical(c_bool) :: flags(1, 2)
        integer(int32) :: bitmasks(1, 2), expected(1, 2), ierr

        flags(1, :) = [.true._c_bool, .false._c_bool]
        call bitmasks_from_logical_2D(0_int32, 2_int32, 0_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_from_logical_2D_n_bits_bounds: 0", ARG_N_BITS)
        call bitmasks_from_logical_2D(-1_int32, 2_int32, 0_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_from_logical_2D_n_bits_bounds: -1", ARG_N_BITS)

        bitmasks = ALL_BITS
        expected(1, :) = [1_int32, 0_int32]
        call bitmasks_from_logical_2D(1_int32, 2_int32, 1_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmasks_from_logical_2D_n_bits_bounds: 1, ierr")
        call assert_equal_array_int(bitmasks, expected, 2_int32, "test_bitmasks_from_logical_2D_n_bits_bounds: 1, words")
    end subroutine test_bitmasks_from_logical_2D_n_bits_bounds

    !> No masks are refused as ERR_EMPTY_INPUT, a negative count as ERR_INVALID_INPUT, both naming
    !| n_masks. 1 is test_bitmasks_from_logical_2D_one_mask.
    subroutine test_bitmasks_from_logical_2D_n_masks_bounds()
        logical(c_bool) :: flags(33, 1)
        integer(int32) :: bitmasks(2, 1), ierr

        flags = .true._c_bool
        call bitmasks_from_logical_2D(33_int32, 0_int32, 2_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "test_bitmasks_from_logical_2D_n_masks_bounds: 0", ARG_N_MASKS)
        call bitmasks_from_logical_2D(33_int32, -1_int32, 2_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_from_logical_2D_n_masks_bounds: -1", ARG_N_MASKS)
    end subroutine test_bitmasks_from_logical_2D_n_masks_bounds

    !> 33 flags take exactly 2 words per mask: 1 and 3 are refused (ERR_INVALID_INPUT), naming
    !| n_words; 2 is test_bitmasks_from_logical_2D_values.
    subroutine test_bitmasks_from_logical_2D_n_words_bounds()
        logical(c_bool) :: flags(33, 2)
        integer(int32) :: bitmasks(3, 2), ierr

        flags = .true._c_bool
        call bitmasks_from_logical_2D(33_int32, 2_int32, 1_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_from_logical_2D_n_words_bounds: 1", ARG_N_WORDS)
        call bitmasks_from_logical_2D(33_int32, 2_int32, 3_int32, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_from_logical_2D_n_words_bounds: 3", ARG_N_WORDS)
    end subroutine test_bitmasks_from_logical_2D_n_words_bounds
end module mod_test_bitmasks_from_logical_2D

!> The `bitmasks_to_logical_2D` cases, through the generated wrapper: every column of words
!| unpacks into a column of flags of its own. Every output flag is pre-filled with the opposite of
!| what is expected of it, so a flag the procedure does not write shows. Arguments are numbered as
!| the wrapper's dummies: n_bits 1, n_masks 2, n_words 3.
!|
!| Not pinned: `flags` after a refusal (undocumented).
module mod_test_bitmasks_to_logical_2D
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_bit_masks, only: bitmasks_from_logical_2D, bitmasks_to_logical_2D
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, ALL_BITS
    implicit none
    private
    public :: get_all_tests_bitmasks_to_logical_2D

    integer(int32), parameter :: ARG_N_BITS = 1, ARG_N_MASKS = 2, ARG_N_WORDS = 3

contains

    !> Every case of `bitmasks_to_logical_2D`.
    function get_all_tests_bitmasks_to_logical_2D() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_bitmasks_to_logical_2D_values", test_bitmasks_to_logical_2D_values)
        all_tests(2) = test_case("test_bitmasks_to_logical_2D_one_mask", test_bitmasks_to_logical_2D_one_mask)
        all_tests(3) = test_case("test_bitmasks_to_logical_2D_round_trip", test_bitmasks_to_logical_2D_round_trip)
        all_tests(4) = test_case("test_bitmasks_to_logical_2D_n_bits_bounds", test_bitmasks_to_logical_2D_n_bits_bounds)
        all_tests(5) = test_case("test_bitmasks_to_logical_2D_n_masks_bounds", test_bitmasks_to_logical_2D_n_masks_bounds)
        all_tests(6) = test_case("test_bitmasks_to_logical_2D_n_words_bounds", test_bitmasks_to_logical_2D_n_words_bounds)
    end function get_all_tests_bitmasks_to_logical_2D

    !> Unpacking the words of test_bitmasks_from_logical_2D_values gives its flags back, column by
    !| column: [1, 1] -> flags 1, 33; [-2^31, 0] -> flag 32; [-1, 1] -> all 33 flags.
    subroutine test_bitmasks_to_logical_2D_values()
        integer(int32), parameter :: n_bits = 33_int32, n_masks = 3_int32, n_words = 2_int32
        logical(c_bool) :: flags(n_bits, n_masks), expected(n_bits, n_masks)
        integer(int32) :: bitmasks(n_words, n_masks), ierr

        bitmasks(:, 1) = [1_int32, 1_int32]
        bitmasks(:, 2) = [ONLY_BIT_31, 0_int32]
        bitmasks(:, 3) = [ALL_BITS, 1_int32]
        expected = .false._c_bool
        expected(1, 1) = .true._c_bool
        expected(33, 1) = .true._c_bool
        expected(32, 2) = .true._c_bool
        expected(:, 3) = .true._c_bool
        flags = .not. expected

        call bitmasks_to_logical_2D(n_bits, n_masks, n_words, bitmasks, flags, ierr)

        call assert_err(ierr, ERR_OK, "test_bitmasks_to_logical_2D_values: ierr")
        call assert_equal_array_logical(flags, expected, n_bits*n_masks, "test_bitmasks_to_logical_2D_values: flags", &
                                        n_rows=n_bits)
    end subroutine test_bitmasks_to_logical_2D_values

    !> One mask, n_masks 1 (the last valid value): [-2^31, 1] -> flags 32 and 33 of 33.
    subroutine test_bitmasks_to_logical_2D_one_mask()
        integer(int32), parameter :: n_bits = 33_int32, n_masks = 1_int32, n_words = 2_int32
        logical(c_bool) :: flags(n_bits, n_masks), expected(n_bits, n_masks)
        integer(int32) :: bitmasks(n_words, n_masks), ierr

        bitmasks(:, 1) = [ONLY_BIT_31, 1_int32]
        expected = .false._c_bool
        expected(32, 1) = .true._c_bool
        expected(33, 1) = .true._c_bool
        flags = .not. expected

        call bitmasks_to_logical_2D(n_bits, n_masks, n_words, bitmasks, flags, ierr)

        call assert_err(ierr, ERR_OK, "test_bitmasks_to_logical_2D_one_mask: ierr")
        call assert_equal_array_logical(flags, expected, n_bits*n_masks, "test_bitmasks_to_logical_2D_one_mask: flags")
    end subroutine test_bitmasks_to_logical_2D_one_mask

    !> Pack then unpack a (33, 3) flag matrix, a different pattern in every column, gives it back.
    subroutine test_bitmasks_to_logical_2D_round_trip()
        integer(int32), parameter :: n_bits = 33_int32, n_masks = 3_int32, n_words = 2_int32
        logical(c_bool) :: flags(n_bits, n_masks), unpacked(n_bits, n_masks)
        integer(int32) :: bitmasks(n_words, n_masks), i_bit, i_mask, ierr

        do i_mask = 1_int32, n_masks
            do i_bit = 1_int32, n_bits
                flags(i_bit, i_mask) = logical(mod(i_bit + i_mask, 4_int32) == 0_int32, c_bool)
                unpacked(i_bit, i_mask) = .not. flags(i_bit, i_mask)
            end do
        end do

        call bitmasks_from_logical_2D(n_bits, n_masks, n_words, flags, bitmasks, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmasks_to_logical_2D_round_trip: ierr packing")
        call bitmasks_to_logical_2D(n_bits, n_masks, n_words, bitmasks, unpacked, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmasks_to_logical_2D_round_trip: ierr unpacking")

        call assert_equal_array_logical(unpacked, flags, n_bits*n_masks, "test_bitmasks_to_logical_2D_round_trip: flags", &
                                        n_rows=n_bits)
    end subroutine test_bitmasks_to_logical_2D_round_trip

    !> n_bits 0 and -1 are refused (ERR_INVALID_INPUT), naming n_bits. n_words is 0, what 0 flags
    !| take; for -1 it is wrong as well, and the first fault found is the one named. 1 is accepted:
    !| two masks of one flag, the words 1 and 0, unpack to a set and a clear flag.
    subroutine test_bitmasks_to_logical_2D_n_bits_bounds()
        integer(int32) :: bitmasks(1, 2), ierr
        logical(c_bool) :: flags(1, 2), expected(1, 2)

        bitmasks(1, :) = [1_int32, 0_int32]
        call bitmasks_to_logical_2D(0_int32, 2_int32, 0_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_to_logical_2D_n_bits_bounds: 0", ARG_N_BITS)
        call bitmasks_to_logical_2D(-1_int32, 2_int32, 0_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_to_logical_2D_n_bits_bounds: -1", ARG_N_BITS)

        flags(1, :) = [.false._c_bool, .true._c_bool]
        expected(1, :) = [.true._c_bool, .false._c_bool]
        call bitmasks_to_logical_2D(1_int32, 2_int32, 1_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmasks_to_logical_2D_n_bits_bounds: 1, ierr")
        call assert_equal_array_logical(flags, expected, 2_int32, "test_bitmasks_to_logical_2D_n_bits_bounds: 1, flags")
    end subroutine test_bitmasks_to_logical_2D_n_bits_bounds

    !> No masks are refused as ERR_EMPTY_INPUT, a negative count as ERR_INVALID_INPUT, both naming
    !| n_masks. 1 is test_bitmasks_to_logical_2D_one_mask.
    subroutine test_bitmasks_to_logical_2D_n_masks_bounds()
        integer(int32) :: bitmasks(2, 1), ierr
        logical(c_bool) :: flags(33, 1)

        bitmasks = 1_int32
        call bitmasks_to_logical_2D(33_int32, 0_int32, 2_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "test_bitmasks_to_logical_2D_n_masks_bounds: 0", ARG_N_MASKS)
        call bitmasks_to_logical_2D(33_int32, -1_int32, 2_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_to_logical_2D_n_masks_bounds: -1", ARG_N_MASKS)
    end subroutine test_bitmasks_to_logical_2D_n_masks_bounds

    !> 33 flags take exactly 2 words per mask: 1 and 3 are refused (ERR_INVALID_INPUT), naming
    !| n_words; 2 is test_bitmasks_to_logical_2D_values.
    subroutine test_bitmasks_to_logical_2D_n_words_bounds()
        integer(int32) :: bitmasks(3, 2), ierr
        logical(c_bool) :: flags(33, 2)

        bitmasks = 1_int32
        call bitmasks_to_logical_2D(33_int32, 2_int32, 1_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_to_logical_2D_n_words_bounds: 1", ARG_N_WORDS)
        call bitmasks_to_logical_2D(33_int32, 2_int32, 3_int32, bitmasks, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmasks_to_logical_2D_n_words_bounds: 3", ARG_N_WORDS)
    end subroutine test_bitmasks_to_logical_2D_n_words_bounds
end module mod_test_bitmasks_to_logical_2D

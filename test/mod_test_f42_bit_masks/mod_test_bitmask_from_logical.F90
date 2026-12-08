!> The `bitmask_from_logical` cases, through the generated wrapper. Every output word is
!| pre-filled with all bits set, so a word the procedure does not write, or writes only in part,
!| shows. Arguments are numbered as the wrapper's dummies: n_bits 1, n_words 2.
!|
!| Not pinned: `bitmask` after a refusal (undocumented).
module mod_test_bitmask_from_logical
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_bit_masks, only: bitmask_from_logical
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, ALL_BITS, SAMPLE_N_BITS, SAMPLE_N_WORDS, &
                                               SAMPLE_SET_FLAGS, SAMPLE_MASK
    implicit none
    private
    public :: get_all_tests_bitmask_from_logical

    integer(int32), parameter :: ARG_N_BITS = 1, ARG_N_WORDS = 2

contains

    !> Every case of `bitmask_from_logical`.
    function get_all_tests_bitmask_from_logical() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(7))
        all_tests(1) = test_case("test_bitmask_from_logical_values", test_bitmask_from_logical_values)
        all_tests(2) = test_case("test_bitmask_from_logical_whole_words", test_bitmask_from_logical_whole_words)
        all_tests(3) = test_case("test_bitmask_from_logical_clears_tail", test_bitmask_from_logical_clears_tail)
        all_tests(4) = test_case("test_bitmask_from_logical_one_flag", test_bitmask_from_logical_one_flag)
        all_tests(5) = test_case("test_bitmask_from_logical_one_full_word", test_bitmask_from_logical_one_full_word)
        all_tests(6) = test_case("test_bitmask_from_logical_n_bits_bounds", test_bitmask_from_logical_n_bits_bounds)
        all_tests(7) = test_case("test_bitmask_from_logical_n_words_bounds", test_bitmask_from_logical_n_words_bounds)
    end function get_all_tests_bitmask_from_logical

    !> Packs `flags` through the wrapper into words pre-filled with all bits set, and checks ierr OK
    !| and every word against `expected`.
    subroutine check_packed(flags, expected, msg)
        logical(c_bool), contiguous, intent(in) :: flags(:)
        integer(int32), contiguous, intent(in) :: expected(:)
        character(*), intent(in) :: msg
        integer(int32) :: bitmask(size(expected)), ierr

        bitmask = ALL_BITS
        call bitmask_from_logical(size(flags, kind=int32), size(expected, kind=int32), flags, bitmask, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_array_int(bitmask, expected, size(expected, kind=int32), msg)
    end subroutine check_packed

    !> Packing 40 flags (not a multiple of 32) gives the sample words exactly.
    subroutine test_bitmask_from_logical_values()
        logical(c_bool) :: flags(SAMPLE_N_BITS)
        integer(int32) :: expected(SAMPLE_N_WORDS)

        flags = .false._c_bool
        flags(SAMPLE_SET_FLAGS) = .true._c_bool
        expected = SAMPLE_MASK
        call check_packed(flags, expected, "test_bitmask_from_logical_values: words")
    end subroutine test_bitmask_from_logical_values

    !> Packing 64 flags (a multiple of 32): flags 1, 32, 33, 64 set bits 0 and 31 of both words,
    !| 1 - 2^31 = -2147483647 each.
    subroutine test_bitmask_from_logical_whole_words()
        logical(c_bool) :: flags(64)
        integer(int32) :: expected(2)

        flags = .false._c_bool
        flags([1_int32, 32_int32, 33_int32, 64_int32]) = .true._c_bool
        expected = [-2147483647_int32, -2147483647_int32]
        call check_packed(flags, expected, "test_bitmask_from_logical_whole_words: words")
    end subroutine test_bitmask_from_logical_whole_words

    !> Packing 40 set flags leaves the 24 bits past flag 40 zero: word 1 all 32 bits (-1), word 2
    !| flags 33..40 -> bits 0..7 -> 255.
    subroutine test_bitmask_from_logical_clears_tail()
        logical(c_bool) :: flags(SAMPLE_N_BITS)
        integer(int32) :: expected(SAMPLE_N_WORDS)

        flags = .true._c_bool
        expected = [ALL_BITS, 255_int32]
        call check_packed(flags, expected, "test_bitmask_from_logical_clears_tail: words")
    end subroutine test_bitmask_from_logical_clears_tail

    !> The smallest mask, n_bits 1 (the last valid value): a set flag packs to 1, a clear one to 0.
    subroutine test_bitmask_from_logical_one_flag()
        logical(c_bool) :: flags(1)
        integer(int32) :: expected(1)

        flags = .true._c_bool
        expected = 1_int32
        call check_packed(flags, expected, "test_bitmask_from_logical_one_flag: set")
        flags = .false._c_bool
        expected = 0_int32
        call check_packed(flags, expected, "test_bitmask_from_logical_one_flag: clear")
    end subroutine test_bitmask_from_logical_one_flag

    !> 32 flags fill one word exactly: flag 32 alone is bit 31 (-2^31), flags 1..31 are bits 0..30
    !| (2^31 - 1 = huge).
    subroutine test_bitmask_from_logical_one_full_word()
        logical(c_bool) :: flags(32)
        integer(int32) :: expected(1)

        flags = .false._c_bool
        flags(32) = .true._c_bool
        expected = ONLY_BIT_31
        call check_packed(flags, expected, "test_bitmask_from_logical_one_full_word: flag 32 alone")
        flags = .true._c_bool
        flags(32) = .false._c_bool
        expected = huge(0_int32)
        call check_packed(flags, expected, "test_bitmask_from_logical_one_full_word: flags 1 to 31")
    end subroutine test_bitmask_from_logical_one_full_word

    !> n_bits 0 and -1 are refused (ERR_INVALID_INPUT), naming n_bits. n_words is 0, what 0 flags
    !| take; for -1 it is wrong as well, and the first fault found is the one named. 1 is
    !| test_bitmask_from_logical_one_flag.
    subroutine test_bitmask_from_logical_n_bits_bounds()
        logical(c_bool) :: flags(1)
        integer(int32) :: bitmask(1), ierr

        flags = .true._c_bool
        call bitmask_from_logical(0_int32, 0_int32, flags, bitmask, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_from_logical_n_bits_bounds: 0", ARG_N_BITS)
        call bitmask_from_logical(-1_int32, 0_int32, flags, bitmask, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_from_logical_n_bits_bounds: -1", ARG_N_BITS)
    end subroutine test_bitmask_from_logical_n_bits_bounds

    !> 40 flags take exactly 2 words: 1 and 3 are refused (ERR_INVALID_INPUT), naming n_words; 2 is
    !| test_bitmask_from_logical_values.
    subroutine test_bitmask_from_logical_n_words_bounds()
        logical(c_bool) :: flags(SAMPLE_N_BITS)
        integer(int32) :: bitmask(3), ierr

        flags = .false._c_bool
        flags(SAMPLE_SET_FLAGS) = .true._c_bool
        call bitmask_from_logical(SAMPLE_N_BITS, 1_int32, flags, bitmask, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_from_logical_n_words_bounds: 1", ARG_N_WORDS)
        call bitmask_from_logical(SAMPLE_N_BITS, 3_int32, flags, bitmask, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_from_logical_n_words_bounds: 3", ARG_N_WORDS)
    end subroutine test_bitmask_from_logical_n_words_bounds
end module mod_test_bitmask_from_logical

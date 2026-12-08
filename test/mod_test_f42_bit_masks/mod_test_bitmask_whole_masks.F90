!> The cases of the whole-mask procedures, which change a mask in place: `bitmask_fill`,
!| `bitmask_copy`, `bitmask_and`, `bitmask_or`, `bitmask_and_not`, `bitmask_xor` and `bitmask_not`.
!| They are Fortran-only and validate nothing, so they are called through `f42_bit_masks_impl`,
!| with arguments inside their documented contract only.
module mod_test_bitmask_whole_masks
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_bit_masks_impl, only: bitmask_fill, bitmask_copy, bitmask_and, bitmask_or, bitmask_and_not, &
                                  bitmask_xor, bitmask_not
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, ALL_BITS, SAMPLE_N_BITS, SAMPLE_N_WORDS, SAMPLE_MASK, &
                                               OTHER_MASK
    implicit none
    private
    public :: get_all_tests_bitmask_whole_masks

contains

    !> Every case of the whole-mask procedures.
    function get_all_tests_bitmask_whole_masks() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_bitmask_fill_true_clears_tail", test_bitmask_fill_true_clears_tail)
        all_tests(2) = test_case("test_bitmask_fill_true_whole_words", test_bitmask_fill_true_whole_words)
        all_tests(3) = test_case("test_bitmask_fill_false", test_bitmask_fill_false)
        all_tests(4) = test_case("test_bitmask_fill_one_partial_word", test_bitmask_fill_one_partial_word)
        all_tests(5) = test_case("test_bitmask_copy", test_bitmask_copy)
        all_tests(6) = test_case("test_bitmask_and", test_bitmask_and)
        all_tests(7) = test_case("test_bitmask_or", test_bitmask_or)
        all_tests(8) = test_case("test_bitmask_and_not", test_bitmask_and_not)
        all_tests(9) = test_case("test_bitmask_xor", test_bitmask_xor)
        all_tests(10) = test_case("test_bitmask_not_clears_tail", test_bitmask_not_clears_tail)
        all_tests(11) = test_case("test_bitmask_not_twice_restores", test_bitmask_not_twice_restores)
        all_tests(12) = test_case("test_bitmask_not_whole_words", test_bitmask_not_whole_words)
        all_tests(13) = test_case("test_bitmask_not_one_partial_word", test_bitmask_not_one_partial_word)
    end function get_all_tests_bitmask_whole_masks

    !> Filling 40 flags: word 1 all ones, word 2 only its 8 valid bits.
    subroutine test_bitmask_fill_true_clears_tail()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS)

        bitmask = [0_int32, ALL_BITS]
        expected = [ALL_BITS, 255_int32]                   ! flags 33..40 -> bits 0..7 -> 255

        call bitmask_fill(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, .true._c_bool)

        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_fill_true_clears_tail: words")
    end subroutine test_bitmask_fill_true_clears_tail

    !> Filling 64 flags: both words all ones.
    subroutine test_bitmask_fill_true_whole_words()
        integer(int32), parameter :: n_bits = 64_int32, n_words = 2_int32
        integer(int32) :: bitmask(n_words), expected(n_words)

        bitmask = 0_int32
        expected = [ALL_BITS, ALL_BITS]

        call bitmask_fill(n_bits, n_words, bitmask, .true._c_bool)

        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_fill_true_whole_words: words")
    end subroutine test_bitmask_fill_true_whole_words

    !> Filling with .false. clears every word.
    subroutine test_bitmask_fill_false()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS)

        bitmask = [ALL_BITS, 255_int32]
        expected = 0_int32

        call bitmask_fill(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, .false._c_bool)

        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_fill_false: words")
    end subroutine test_bitmask_fill_false

    !> Filling one partial word, the mask's only word and so also its last: 31 flags are bits
    !| 0..30, 2^31 - 1 = huge, bit 31 left clear; 1 flag is bit 0 alone, 1.
    subroutine test_bitmask_fill_one_partial_word()
        integer(int32) :: bitmask(1)

        bitmask = 0_int32
        call bitmask_fill(31_int32, 1_int32, bitmask, .true._c_bool)
        call assert_equal_int(bitmask(1), huge(0_int32), "test_bitmask_fill_one_partial_word: 31 flags")

        bitmask = 0_int32
        call bitmask_fill(1_int32, 1_int32, bitmask, .true._c_bool)
        call assert_equal_int(bitmask(1), 1_int32, "test_bitmask_fill_one_partial_word: 1 flag")
    end subroutine test_bitmask_fill_one_partial_word

    !> A copy has the source's words, bit 31 included.
    subroutine test_bitmask_copy()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)

        bitmask = 0_int32

        call bitmask_copy(SAMPLE_N_WORDS, SAMPLE_MASK, bitmask)

        call assert_equal_array_int(bitmask, SAMPLE_MASK, SAMPLE_N_WORDS, "test_bitmask_copy: words")
    end subroutine test_bitmask_copy

    !> sample .and. other: flags 2, 32 | 33, 36.
    subroutine test_bitmask_and()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS)

        bitmask = SAMPLE_MASK
        ! word 1: bits {0,1,3,31} .and. {1,2,31} = {1,31} -> 2 - 2^31 = -2147483646
        ! word 2: bits {0,3,7} .and. {0,3} = {0,3} -> 9
        expected = [-2147483646_int32, 9_int32]

        call bitmask_and(SAMPLE_N_WORDS, OTHER_MASK, bitmask)

        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_and: words")
    end subroutine test_bitmask_and

    !> sample .or. other: flags 1, 2, 3, 4, 32 | 33, 36, 40.
    subroutine test_bitmask_or()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS)

        bitmask = SAMPLE_MASK
        ! word 1: bits {0,1,3,31} .or. {1,2,31} = {0,1,2,3,31} -> 15 - 2^31 = -2147483633
        ! word 2: bits {0,3,7} .or. {0,3} = {0,3,7} -> 137
        expected = [-2147483633_int32, 137_int32]

        call bitmask_or(SAMPLE_N_WORDS, OTHER_MASK, bitmask)

        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_or: words")
    end subroutine test_bitmask_or

    !> sample .and. .not. other: flags 1, 4 | 40; and bit 31 survives when other lacks it.
    subroutine test_bitmask_and_not()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS), other(SAMPLE_N_WORDS)

        bitmask = SAMPLE_MASK
        ! word 1: bits {0,1,3,31} minus {1,2,31} = {0,3} -> 9
        ! word 2: bits {0,3,7} minus {0,3} = {7} -> 128
        expected = [9_int32, 128_int32]
        call bitmask_and_not(SAMPLE_N_WORDS, OTHER_MASK, bitmask)
        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_and_not: sample minus other")

        bitmask = [-2147483647_int32, 0_int32]             ! flags 1, 32: 1 - 2^31
        other = [1_int32, 0_int32]                          ! flag 1
        expected = [ONLY_BIT_31, 0_int32]                   ! flag 32 is left
        call bitmask_and_not(SAMPLE_N_WORDS, other, bitmask)
        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_and_not: bit 31 survives")
    end subroutine test_bitmask_and_not

    !> sample .neqv. other: flags 1, 3, 4 | 40; and bit 31 set when only one side has it.
    subroutine test_bitmask_xor()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS), other(SAMPLE_N_WORDS)

        bitmask = SAMPLE_MASK
        ! word 1: bits {0,1,3,31} xor {1,2,31} = {0,2,3} -> 1 + 4 + 8 = 13
        ! word 2: bits {0,3,7} xor {0,3} = {7} -> 128
        expected = [13_int32, 128_int32]
        call bitmask_xor(SAMPLE_N_WORDS, OTHER_MASK, bitmask)
        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_xor: sample xor other")

        bitmask = [ONLY_BIT_31, 0_int32]                   ! flag 32
        other = [1_int32, 0_int32]                          ! flag 1
        expected = [-2147483647_int32, 0_int32]             ! flags 1, 32: 1 - 2^31
        call bitmask_xor(SAMPLE_N_WORDS, other, bitmask)
        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_xor: bit 31 from one side")
    end subroutine test_bitmask_xor

    !> Negating 40 flags: the 24 tail bits of word 2 stay zero.
    subroutine test_bitmask_not_clears_tail()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS)

        bitmask = SAMPLE_MASK
        ! word 1: every bit but {0,1,3,31} -> (2^31 - 1) - 11 = 2147483636
        ! word 2: bits 0..7 but {0,3,7} = {1,2,4,5,6} -> 2 + 4 + 16 + 32 + 64 = 118
        expected = [2147483636_int32, 118_int32]

        call bitmask_not(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask)

        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_not_clears_tail: words")
    end subroutine test_bitmask_not_clears_tail

    !> Negating twice gives the mask back.
    subroutine test_bitmask_not_twice_restores()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)

        bitmask = SAMPLE_MASK

        call bitmask_not(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask)
        call bitmask_not(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask)

        call assert_equal_array_int(bitmask, SAMPLE_MASK, SAMPLE_N_WORDS, "test_bitmask_not_twice_restores: words")
    end subroutine test_bitmask_not_twice_restores

    !> Negating 64 flags (no tail): every bit flips, bit 31 included.
    subroutine test_bitmask_not_whole_words()
        integer(int32), parameter :: n_bits = 64_int32, n_words = 2_int32
        integer(int32) :: bitmask(n_words), expected(n_words)

        bitmask = [ONLY_BIT_31, 0_int32]
        expected = [huge(0_int32), ALL_BITS]               ! bits 0..30 -> 2^31 - 1; all 32 bits -> -1

        call bitmask_not(n_bits, n_words, bitmask)

        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_not_whole_words: words")
    end subroutine test_bitmask_not_whole_words

    !> Negating one partial word of 31 flags, bits 0..30: no flag set (0) becomes all of them
    !| (2^31 - 1 = huge), bit 31 kept clear, and all of them become none.
    subroutine test_bitmask_not_one_partial_word()
        integer(int32) :: bitmask(1)

        bitmask = 0_int32
        call bitmask_not(31_int32, 1_int32, bitmask)
        call assert_equal_int(bitmask(1), huge(0_int32), "test_bitmask_not_one_partial_word: 0 -> huge")

        bitmask = huge(0_int32)
        call bitmask_not(31_int32, 1_int32, bitmask)
        call assert_equal_int(bitmask(1), 0_int32, "test_bitmask_not_one_partial_word: huge -> 0")
    end subroutine test_bitmask_not_one_partial_word
end module mod_test_bitmask_whole_masks

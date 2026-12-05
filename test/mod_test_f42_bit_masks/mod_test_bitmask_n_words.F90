#include <src/macros.h>

!> The `bitmask_n_words` cases, through the generated wrapper: 32 flags to a word, so a mask takes
!| one word per 32 flags, the last one possibly partial, and no flags take no words. Arguments are
!| numbered as the wrapper's dummies: n_bits 1, n_words 2.
module mod_test_bitmask_n_words
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_bit_masks, only: bitmask_n_words
    use tox_errors
    use test_suite, only: test_case
    implicit none
    private
    public :: get_all_tests_bitmask_n_words

    integer(int32), parameter :: ARG_N_BITS = 1

contains

    !> Every case of `bitmask_n_words`.
    function get_all_tests_bitmask_n_words() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(4))
        all_tests(1) = test_case("test_bitmask_n_words_values", test_bitmask_n_words_values)
        all_tests(2) = test_case("test_bitmask_n_words_largest", test_bitmask_n_words_largest)
        all_tests(3) = test_case("test_bitmask_n_words_bounds", test_bitmask_n_words_bounds)
        all_tests(4) = test_case("test_bitmask_n_words_macro", test_bitmask_n_words_macro)
    end function get_all_tests_bitmask_n_words

    !> Calls the wrapper and checks ierr OK and the word count.
    subroutine check_n_words(n_bits, expected, msg)
        integer(int32), intent(in) :: n_bits, expected
        character(*), intent(in) :: msg
        integer(int32) :: n_words, ierr

        n_words = -1_int32
        call bitmask_n_words(n_bits, n_words, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_int(n_words, expected, msg)
    end subroutine check_n_words

    !> Words per mask: none for no flags (0, the last valid n_bits), and at and around the word
    !| boundaries: 1, 31 and 32 flags take 1 word, 33 and 64 take 2, 65 take 3.
    subroutine test_bitmask_n_words_values()
        call check_n_words(0_int32, 0_int32, "test_bitmask_n_words_values: 0 flags take 0 words")
        call check_n_words(1_int32, 1_int32, "test_bitmask_n_words_values: 1 flag takes 1 word")
        call check_n_words(31_int32, 1_int32, "test_bitmask_n_words_values: 31 flags take 1 word")
        call check_n_words(32_int32, 1_int32, "test_bitmask_n_words_values: 32 flags take 1 word")
        call check_n_words(33_int32, 2_int32, "test_bitmask_n_words_values: 33 flags take 2 words")
        call check_n_words(64_int32, 2_int32, "test_bitmask_n_words_values: 64 flags take 2 words")
        call check_n_words(65_int32, 3_int32, "test_bitmask_n_words_values: 65 flags take 3 words")
    end subroutine test_bitmask_n_words_values

    !> The largest mask, without overflow: huge = 2^31 - 1 = 67108863*32 + 31, so 67108863 full
    !| words and one partial = 2^26.
    subroutine test_bitmask_n_words_largest()
        call check_n_words(huge(0_int32), 67108864_int32, "test_bitmask_n_words_largest: huge(0_int32) flags take 2^26 words")
    end subroutine test_bitmask_n_words_largest

    !> A negative n_bits is refused (ERR_INVALID_INPUT), naming it: -1, the first invalid value, and
    !| -huge. 0 is test_bitmask_n_words_values.
    subroutine test_bitmask_n_words_bounds()
        integer(int32) :: n_words, ierr

        call bitmask_n_words(-1_int32, n_words, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_n_words_bounds: -1", ARG_N_BITS)
        call bitmask_n_words(-huge(0_int32), n_words, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_n_words_bounds: -huge", ARG_N_BITS)
    end subroutine test_bitmask_n_words_bounds

    !> The macro Fortran loops use inline agrees with the procedure, for 0, 33 and huge(0_int32).
    subroutine test_bitmask_n_words_macro()
        integer(int32) :: n_bits, n_words

        n_bits = 0_int32
        n_words = M_BIT_MASK_N_WORDS(n_bits)
        call assert_equal_int(n_words, 0_int32, "test_bitmask_n_words_macro: 0 flags take 0 words")
        n_bits = 33_int32
        n_words = M_BIT_MASK_N_WORDS(n_bits)
        call assert_equal_int(n_words, 2_int32, "test_bitmask_n_words_macro: 33 flags take 2 words")
        n_bits = huge(0_int32)
        n_words = M_BIT_MASK_N_WORDS(n_bits)
        call assert_equal_int(n_words, 67108864_int32, "test_bitmask_n_words_macro: huge(0_int32) flags take 2^26 words")
    end subroutine test_bitmask_n_words_macro
end module mod_test_bitmask_n_words

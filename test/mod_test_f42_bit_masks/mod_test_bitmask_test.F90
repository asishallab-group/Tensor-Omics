#include <src/macros.h>

!> The `bitmask_test` cases, through the generated wrapper. Arguments are numbered as the wrapper's
!| dummies: n_bits 1, n_words 2, bitmask 3, i_bit 4. The first fault found is the one named, so an
!| invalid n_bits is named before n_words or i_bit.
!|
!| Not pinned: `is_set` after a refusal (undocumented), and what the implementation answers for an
!| i_bit past n_bits (the wrapper refuses it first; the documentation promises nothing).
module mod_test_bitmask_test
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_bit_masks, only: bitmask_test
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: SAMPLE_N_BITS, SAMPLE_N_WORDS, SAMPLE_MASK, MASK_70_N_BITS, &
                                               MASK_70_N_WORDS, MASK_70
    implicit none
    private
    public :: get_all_tests_bitmask_test

    integer(int32), parameter :: ARG_N_BITS = 1, ARG_N_WORDS = 2, ARG_I_BIT = 4

contains

    !> Every case of `bitmask_test`.
    function get_all_tests_bitmask_test() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_bitmask_test_values", test_bitmask_test_values)
        all_tests(2) = test_case("test_bitmask_test_one_flag", test_bitmask_test_one_flag)
        all_tests(3) = test_case("test_bitmask_test_macro", test_bitmask_test_macro)
        all_tests(4) = test_case("test_bitmask_test_n_bits_bounds", test_bitmask_test_n_bits_bounds)
        all_tests(5) = test_case("test_bitmask_test_n_words_bounds", test_bitmask_test_n_words_bounds)
        all_tests(6) = test_case("test_bitmask_test_i_bit_bounds", test_bitmask_test_i_bit_bounds)
    end function get_all_tests_bitmask_test

    !> Calls the wrapper and checks ierr OK and whether flag `i_bit` is set.
    subroutine check_flag(n_bits, n_words, bitmask, i_bit, expected, msg)
        integer(int32), intent(in) :: n_bits, n_words, i_bit
        integer(int32), intent(in) :: bitmask(n_words)
        logical, intent(in) :: expected
        character(*), intent(in) :: msg
        logical(c_bool) :: is_set
        integer(int32) :: ierr

        is_set = .not. logical(expected, c_bool)
        call bitmask_test(n_bits, n_words, bitmask, i_bit, is_set, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        if (expected) then
            call assert_true(is_set, msg)
        else
            call assert_false(is_set, msg)
        end if
    end subroutine check_flag

    !> Single flags of the 70-flag mask: in word 1, at bit 31, first of word 2, and the last flag;
    !| set ones (1, 5, 32, 33, 70) and clear ones beside them (2, 31, 34, 64, 69).
    subroutine test_bitmask_test_values()
        integer(int32) :: bitmask(MASK_70_N_WORDS)

        bitmask = MASK_70
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 1_int32, .true., &
                        "test_bitmask_test_values: flag 1")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 5_int32, .true., &
                        "test_bitmask_test_values: flag 5")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 32_int32, .true., &
                        "test_bitmask_test_values: flag 32 (bit 31)")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 33_int32, .true., &
                        "test_bitmask_test_values: flag 33 (word 2)")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 70_int32, .true., &
                        "test_bitmask_test_values: flag 70 (last)")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 2_int32, .false., &
                        "test_bitmask_test_values: flag 2 is clear")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 31_int32, .false., &
                        "test_bitmask_test_values: flag 31 is clear")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 34_int32, .false., &
                        "test_bitmask_test_values: flag 34 is clear")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 64_int32, .false., &
                        "test_bitmask_test_values: flag 64 is clear")
        call check_flag(MASK_70_N_BITS, MASK_70_N_WORDS, bitmask, 69_int32, .false., &
                        "test_bitmask_test_values: flag 69 is clear")
    end subroutine test_bitmask_test_values

    !> The smallest mask, n_bits 1 (the last valid value): the word 1 sets its flag, the word 0 does not.
    subroutine test_bitmask_test_one_flag()
        integer(int32) :: bitmask(1)

        bitmask = 1_int32
        call check_flag(1_int32, 1_int32, bitmask, 1_int32, .true., &
                        "test_bitmask_test_one_flag: word 1 sets flag 1")
        bitmask = 0_int32
        call check_flag(1_int32, 1_int32, bitmask, 1_int32, .false., &
                        "test_bitmask_test_one_flag: word 0 clears flag 1")
    end subroutine test_bitmask_test_one_flag

    !> The macro Fortran loops use inline reads the same flags of the 70-flag mask.
    subroutine test_bitmask_test_macro()
        integer(int32) :: bitmask(MASK_70_N_WORDS), i_bit

        bitmask = MASK_70

        i_bit = 1_int32
        call assert_true(M_BIT_MASK_TEST(bitmask, i_bit), "test_bitmask_test_macro: flag 1")
        i_bit = 32_int32
        call assert_true(M_BIT_MASK_TEST(bitmask, i_bit), "test_bitmask_test_macro: flag 32 (bit 31)")
        i_bit = 33_int32
        call assert_true(M_BIT_MASK_TEST(bitmask, i_bit), "test_bitmask_test_macro: flag 33 (word 2)")
        i_bit = 70_int32
        call assert_true(M_BIT_MASK_TEST(bitmask, i_bit), "test_bitmask_test_macro: flag 70 (last)")
        i_bit = 31_int32
        call assert_false(M_BIT_MASK_TEST(bitmask, i_bit), "test_bitmask_test_macro: flag 31 is clear")
        i_bit = 69_int32
        call assert_false(M_BIT_MASK_TEST(bitmask, i_bit), "test_bitmask_test_macro: flag 69 is clear")
    end subroutine test_bitmask_test_macro

    !> n_bits 0 and -1 are refused (ERR_INVALID_INPUT), naming n_bits: at 0 with the 0 words that
    !| many flags take, and i_bit 1 past it, which is named second, so argument 1, not 4.
    !| 1 is test_bitmask_test_one_flag.
    subroutine test_bitmask_test_n_bits_bounds()
        integer(int32) :: bitmask(1), ierr
        logical(c_bool) :: is_set

        bitmask = 1_int32
        call bitmask_test(0_int32, 0_int32, bitmask, 1_int32, is_set, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_test_n_bits_bounds: 0", ARG_N_BITS)
        call bitmask_test(-1_int32, 0_int32, bitmask, 1_int32, is_set, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_test_n_bits_bounds: -1", ARG_N_BITS)
    end subroutine test_bitmask_test_n_bits_bounds

    !> 40 flags take exactly 2 words: 1 and 3 are refused (ERR_INVALID_INPUT), naming n_words; 2 is
    !| accepted.
    subroutine test_bitmask_test_n_words_bounds()
        integer(int32) :: bitmask(3), ierr
        logical(c_bool) :: is_set

        bitmask = [SAMPLE_MASK(1), SAMPLE_MASK(2), 0_int32]
        call bitmask_test(SAMPLE_N_BITS, 1_int32, bitmask, 1_int32, is_set, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_test_n_words_bounds: 1", ARG_N_WORDS)
        call bitmask_test(SAMPLE_N_BITS, 3_int32, bitmask, 1_int32, is_set, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_test_n_words_bounds: 3", ARG_N_WORDS)
        call bitmask_test(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, 1_int32, is_set, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmask_test_n_words_bounds: 2")
    end subroutine test_bitmask_test_n_words_bounds

    !> i_bit must be a flag of the mask: 0, and 41 of 40 flags, which still lies inside word 2, are
    !| refused (ERR_INVALID_INPUT), naming i_bit; 1 and 40, both set in the sample, are accepted.
    subroutine test_bitmask_test_i_bit_bounds()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), ierr
        logical(c_bool) :: is_set

        bitmask = SAMPLE_MASK
        call bitmask_test(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, 0_int32, is_set, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_test_i_bit_bounds: 0", ARG_I_BIT)
        call bitmask_test(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, 41_int32, is_set, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_test_i_bit_bounds: 41", ARG_I_BIT)
        call check_flag(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, 1_int32, .true., &
                        "test_bitmask_test_i_bit_bounds: 1 is set")
        call check_flag(SAMPLE_N_BITS, SAMPLE_N_WORDS, bitmask, 40_int32, .true., &
                        "test_bitmask_test_i_bit_bounds: 40 is set")
    end subroutine test_bitmask_test_i_bit_bounds
end module mod_test_bitmask_test

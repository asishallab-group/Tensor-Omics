!> The cases of the single-flag procedures, `bitmask_set` and `bitmask_clear`. They are
!| Fortran-only and validate nothing, so they are called through `f42_bit_masks_impl`, with
!| arguments inside their documented contract only.
module mod_test_bitmask_single_flags
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_bit_masks_impl, only: bitmask_set, bitmask_clear
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, ALL_BITS, SAMPLE_N_WORDS, SAMPLE_MASK
    implicit none
    private
    public :: get_all_tests_bitmask_single_flags

contains

    !> Every case of the single-flag procedures.
    function get_all_tests_bitmask_single_flags() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(5))
        all_tests(1) = test_case("test_bitmask_set_flags", test_bitmask_set_flags)
        all_tests(2) = test_case("test_bitmask_set_keeps_set_flag", test_bitmask_set_keeps_set_flag)
        all_tests(3) = test_case("test_bitmask_clear_flags", test_bitmask_clear_flags)
        all_tests(4) = test_case("test_bitmask_clear_keeps_clear_flag", test_bitmask_clear_keeps_clear_flag)
        all_tests(5) = test_case("test_bitmask_set_clear_last_flag", test_bitmask_set_clear_last_flag)
    end function get_all_tests_bitmask_single_flags

    !> Setting flag 32, then the first flag of word 2, then flag 1, each leaving its neighbours alone.
    subroutine test_bitmask_set_flags()
        integer(int32), parameter :: n_words = 2_int32
        integer(int32) :: bitmask(n_words), expected(n_words)

        bitmask = 0_int32

        call bitmask_set(n_words, bitmask, 32_int32)
        expected = [ONLY_BIT_31, 0_int32]                  ! bit 31 of word 1
        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_set_flags: after flag 32")

        call bitmask_set(n_words, bitmask, 33_int32)
        expected = [ONLY_BIT_31, 1_int32]                  ! plus bit 0 of word 2
        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_set_flags: after flag 33")

        call bitmask_set(n_words, bitmask, 1_int32)
        expected = [-2147483647_int32, 1_int32]            ! plus bit 0 of word 1: 1 - 2^31
        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_set_flags: after flag 1")
    end subroutine test_bitmask_set_flags

    !> Setting a flag that is already set changes nothing.
    subroutine test_bitmask_set_keeps_set_flag()
        integer(int32), parameter :: n_words = 2_int32
        integer(int32) :: bitmask(n_words)

        bitmask = SAMPLE_MASK
        call bitmask_set(n_words, bitmask, 4_int32)
        call bitmask_set(n_words, bitmask, 32_int32)
        call bitmask_set(n_words, bitmask, 33_int32)

        call assert_equal_array_int(bitmask, SAMPLE_MASK, n_words, "test_bitmask_set_keeps_set_flag: words")
    end subroutine test_bitmask_set_keeps_set_flag

    !> Clearing flag 32, then the first flag of word 2, then flag 1, each leaving its neighbours alone.
    subroutine test_bitmask_clear_flags()
        integer(int32), parameter :: n_words = 2_int32
        integer(int32) :: bitmask(n_words), expected(n_words)

        bitmask = [ALL_BITS, ALL_BITS]

        call bitmask_clear(n_words, bitmask, 32_int32)
        expected = [huge(0_int32), ALL_BITS]               ! bits 0..30 of word 1: 2^31 - 1
        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_clear_flags: after flag 32")

        call bitmask_clear(n_words, bitmask, 33_int32)
        expected = [huge(0_int32), -2_int32]               ! word 2 without bit 0: -1 - 1
        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_clear_flags: after flag 33")

        call bitmask_clear(n_words, bitmask, 1_int32)
        expected = [2147483646_int32, -2_int32]            ! word 1 without bits 0 and 31: 2^31 - 2
        call assert_equal_array_int(bitmask, expected, n_words, "test_bitmask_clear_flags: after flag 1")
    end subroutine test_bitmask_clear_flags

    !> Clearing a flag that is already clear changes nothing.
    subroutine test_bitmask_clear_keeps_clear_flag()
        integer(int32), parameter :: n_words = 2_int32
        integer(int32) :: bitmask(n_words)

        bitmask = SAMPLE_MASK
        call bitmask_clear(n_words, bitmask, 3_int32)
        call bitmask_clear(n_words, bitmask, 31_int32)
        call bitmask_clear(n_words, bitmask, 34_int32)

        call assert_equal_array_int(bitmask, SAMPLE_MASK, n_words, "test_bitmask_clear_keeps_clear_flag: words")
    end subroutine test_bitmask_clear_keeps_clear_flag

    !> The last flag of a 40-flag mask, flag 40, is bit 7 of word 2 (40 - 1 = 32 + 7): setting it
    !| gives 2^7 = 128 there, and clearing it gives 0 back; word 1 stays 0.
    subroutine test_bitmask_set_clear_last_flag()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), expected(SAMPLE_N_WORDS)

        bitmask = 0_int32

        call bitmask_set(SAMPLE_N_WORDS, bitmask, 40_int32)
        expected = [0_int32, 128_int32]
        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_set_clear_last_flag: set")

        call bitmask_clear(SAMPLE_N_WORDS, bitmask, 40_int32)
        expected = 0_int32
        call assert_equal_array_int(bitmask, expected, SAMPLE_N_WORDS, "test_bitmask_set_clear_last_flag: cleared")
    end subroutine test_bitmask_set_clear_last_flag
end module mod_test_bitmask_single_flags

!> The `bitmask_to_logical` cases, through the generated wrapper. Every output flag is pre-filled
!| with the opposite of what is expected of it, so a flag the procedure does not write shows.
!| Arguments are numbered as the wrapper's dummies: n_bits 1, n_words 2.
!|
!| Not pinned: `flags` after a refusal (undocumented). The largest mask, n_bits = huge(0_int32),
!| needs 2 GB of flags and is not a case; the commit that made it work records its probe.
module mod_test_bitmask_to_logical
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_bit_masks, only: bitmask_from_logical, bitmask_to_logical
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: SAMPLE_N_BITS, SAMPLE_N_WORDS, SAMPLE_SET_FLAGS, SAMPLE_MASK
    implicit none
    private
    public :: get_all_tests_bitmask_to_logical

    integer(int32), parameter :: ARG_N_BITS = 1, ARG_N_WORDS = 2

contains

    !> Every case of `bitmask_to_logical`.
    function get_all_tests_bitmask_to_logical() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(6))
        all_tests(1) = test_case("test_bitmask_to_logical_values", test_bitmask_to_logical_values)
        all_tests(2) = test_case("test_bitmask_to_logical_whole_words", test_bitmask_to_logical_whole_words)
        all_tests(3) = test_case("test_bitmask_to_logical_one_flag", test_bitmask_to_logical_one_flag)
        all_tests(4) = test_case("test_bitmask_to_logical_round_trip", test_bitmask_to_logical_round_trip)
        all_tests(5) = test_case("test_bitmask_to_logical_n_bits_bounds", test_bitmask_to_logical_n_bits_bounds)
        all_tests(6) = test_case("test_bitmask_to_logical_n_words_bounds", test_bitmask_to_logical_n_words_bounds)
    end function get_all_tests_bitmask_to_logical

    !> Unpacks `bitmask` through the wrapper into flags pre-filled with the opposite of `expected`,
    !| and checks ierr OK and every flag against `expected`.
    subroutine check_unpacked(bitmask, expected, msg)
        integer(int32), contiguous, intent(in) :: bitmask(:)
        logical(c_bool), contiguous, intent(in) :: expected(:)
        character(*), intent(in) :: msg
        logical(c_bool) :: flags(size(expected))
        integer(int32) :: ierr, i_bit

        do i_bit = 1, size(expected)
            flags(i_bit) = .not. expected(i_bit)
        end do
        call bitmask_to_logical(size(expected, kind=int32), size(bitmask, kind=int32), bitmask, flags, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_array_logical(flags, expected, size(expected, kind=int32), msg)
    end subroutine check_unpacked

    !> Unpacking the sample words gives exactly the sample flags.
    subroutine test_bitmask_to_logical_values()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)
        logical(c_bool) :: expected(SAMPLE_N_BITS)

        bitmask = SAMPLE_MASK
        expected = .false._c_bool
        expected(SAMPLE_SET_FLAGS) = .true._c_bool
        call check_unpacked(bitmask, expected, "test_bitmask_to_logical_values: flags")
    end subroutine test_bitmask_to_logical_values

    !> Unpacking two whole words of 1 - 2^31 = -2147483647, bits 0 and 31 each, gives flags 1, 32,
    !| 33 and 64 of 64.
    subroutine test_bitmask_to_logical_whole_words()
        integer(int32) :: bitmask(2)
        logical(c_bool) :: expected(64)

        bitmask = [-2147483647_int32, -2147483647_int32]
        expected = .false._c_bool
        expected([1_int32, 32_int32, 33_int32, 64_int32]) = .true._c_bool
        call check_unpacked(bitmask, expected, "test_bitmask_to_logical_whole_words: flags")
    end subroutine test_bitmask_to_logical_whole_words

    !> The smallest mask, n_bits 1 (the last valid value): the word 1 unpacks to a set flag, the
    !| word 0 to a clear one.
    subroutine test_bitmask_to_logical_one_flag()
        integer(int32) :: bitmask(1)
        logical(c_bool) :: expected(1)

        bitmask = 1_int32
        expected = .true._c_bool
        call check_unpacked(bitmask, expected, "test_bitmask_to_logical_one_flag: word 1")
        bitmask = 0_int32
        expected = .false._c_bool
        call check_unpacked(bitmask, expected, "test_bitmask_to_logical_one_flag: word 0")
    end subroutine test_bitmask_to_logical_one_flag

    !> Pack then unpack 70 flags (3 words, the last partial), every third flag and 32, 33 and 70
    !| set, gives the flags back.
    subroutine test_bitmask_to_logical_round_trip()
        integer(int32), parameter :: n_bits = 70_int32, n_words = 3_int32
        logical(c_bool) :: flags(n_bits), unpacked(n_bits)
        integer(int32) :: bitmask(n_words), i_bit, ierr

        do i_bit = 1_int32, n_bits
            flags(i_bit) = logical(mod(i_bit, 3_int32) == 0_int32 .or. i_bit == 32_int32 &
                                   .or. i_bit == 33_int32 .or. i_bit == n_bits, c_bool)
            unpacked(i_bit) = .not. flags(i_bit)
        end do

        call bitmask_from_logical(n_bits, n_words, flags, bitmask, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmask_to_logical_round_trip: ierr packing")
        call bitmask_to_logical(n_bits, n_words, bitmask, unpacked, ierr)
        call assert_err(ierr, ERR_OK, "test_bitmask_to_logical_round_trip: ierr unpacking")

        call assert_equal_array_logical(unpacked, flags, n_bits, "test_bitmask_to_logical_round_trip: flags")
    end subroutine test_bitmask_to_logical_round_trip

    !> n_bits 0 and -1 are refused (ERR_INVALID_INPUT), naming n_bits. n_words is 0, what 0 flags
    !| take; for -1 it is wrong as well, and the first fault found is the one named. 1 is
    !| test_bitmask_to_logical_one_flag.
    subroutine test_bitmask_to_logical_n_bits_bounds()
        integer(int32) :: bitmask(1), ierr
        logical(c_bool) :: flags(1)

        bitmask = 1_int32
        call bitmask_to_logical(0_int32, 0_int32, bitmask, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_to_logical_n_bits_bounds: 0", ARG_N_BITS)
        call bitmask_to_logical(-1_int32, 0_int32, bitmask, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_to_logical_n_bits_bounds: -1", ARG_N_BITS)
    end subroutine test_bitmask_to_logical_n_bits_bounds

    !> 40 flags take exactly 2 words: 1 and 3 are refused (ERR_INVALID_INPUT), naming n_words; 2 is
    !| test_bitmask_to_logical_values.
    subroutine test_bitmask_to_logical_n_words_bounds()
        integer(int32) :: bitmask(3), ierr
        logical(c_bool) :: flags(SAMPLE_N_BITS)

        bitmask = [SAMPLE_MASK(1), SAMPLE_MASK(2), 0_int32]
        call bitmask_to_logical(SAMPLE_N_BITS, 1_int32, bitmask, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_to_logical_n_words_bounds: 1", ARG_N_WORDS)
        call bitmask_to_logical(SAMPLE_N_BITS, 3_int32, bitmask, flags, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_bitmask_to_logical_n_words_bounds: 3", ARG_N_WORDS)
    end subroutine test_bitmask_to_logical_n_words_bounds
end module mod_test_bitmask_to_logical

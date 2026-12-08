!> The cases of the position procedures, which find set flags: `bitmask_first`, `bitmask_last`,
!| `bitmask_next` and `bitmask_indices`. They are Fortran-only and validate nothing, so they are
!| called through `f42_bit_masks_impl`, with arguments inside their documented contract only.
module mod_test_bitmask_positions
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_bit_masks_impl, only: bitmask_count, bitmask_first, bitmask_last, bitmask_next, bitmask_indices
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, SAMPLE_N_WORDS, SAMPLE_SET_FLAGS, SAMPLE_MASK
    implicit none
    private
    public :: get_all_tests_bitmask_positions

    !> What a buffer around an `indices` argument holds before a call, so a write past `indices`
    !| shows. No index equals it.
    integer(int32), parameter :: UNWRITTEN_INDEX = -7_int32

contains

    !> Every case of the position procedures.
    function get_all_tests_bitmask_positions() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_bitmask_first_last_empty", test_bitmask_first_last_empty)
        all_tests(2) = test_case("test_bitmask_first_last_flag_32", test_bitmask_first_last_flag_32)
        all_tests(3) = test_case("test_bitmask_first_last_several_words", test_bitmask_first_last_several_words)
        all_tests(4) = test_case("test_bitmask_positions_no_words", test_bitmask_positions_no_words)
        all_tests(5) = test_case("test_bitmask_next", test_bitmask_next)
        all_tests(6) = test_case("test_bitmask_next_stepping_loop", test_bitmask_next_stepping_loop)
        all_tests(7) = test_case("test_bitmask_next_negative_after_bit", test_bitmask_next_negative_after_bit)
        all_tests(8) = test_case("test_bitmask_next_last_full_word", test_bitmask_next_last_full_word)
        all_tests(9) = test_case("test_bitmask_indices_all", test_bitmask_indices_all)
        all_tests(10) = test_case("test_bitmask_indices_first_n_set", test_bitmask_indices_first_n_set)
        all_tests(11) = test_case("test_bitmask_indices_larger_n_set", test_bitmask_indices_larger_n_set)
        all_tests(12) = test_case("test_bitmask_indices_n_set_zero", test_bitmask_indices_n_set_zero)
        all_tests(13) = test_case("test_bitmask_indices_negative_n_set", test_bitmask_indices_negative_n_set)
    end function get_all_tests_bitmask_positions

    !> No flag set: first, last and next all give 0.
    subroutine test_bitmask_first_last_empty()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)

        bitmask = 0_int32

        call assert_equal_int(bitmask_first(SAMPLE_N_WORDS, bitmask), 0_int32, "test_bitmask_first_last_empty: first")
        call assert_equal_int(bitmask_last(SAMPLE_N_WORDS, bitmask), 0_int32, "test_bitmask_first_last_empty: last")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, bitmask, 0_int32), 0_int32, &
                              "test_bitmask_first_last_empty: next after 0")
    end subroutine test_bitmask_first_last_empty

    !> Flag 32 alone (a negative word): it is both the first and the last flag.
    subroutine test_bitmask_first_last_flag_32()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)

        bitmask = [ONLY_BIT_31, 0_int32]

        call assert_equal_int(bitmask_first(SAMPLE_N_WORDS, bitmask), 32_int32, "test_bitmask_first_last_flag_32: first")
        call assert_equal_int(bitmask_last(SAMPLE_N_WORDS, bitmask), 32_int32, "test_bitmask_first_last_flag_32: last")
    end subroutine test_bitmask_first_last_flag_32

    !> First and last flags spread over three words, the first word empty.
    subroutine test_bitmask_first_last_several_words()
        integer(int32), parameter :: n_words = 3_int32
        integer(int32) :: bitmask(n_words)

        ! word 2 bit 3 -> flag 32 + 4 = 36; word 3 bit 31 -> flag 64 + 32 = 96
        bitmask = [0_int32, 8_int32, ONLY_BIT_31]
        call assert_equal_int(bitmask_first(n_words, bitmask), 36_int32, "test_bitmask_first_last_several_words: first 36")
        call assert_equal_int(bitmask_last(n_words, bitmask), 96_int32, "test_bitmask_first_last_several_words: last 96")

        ! word 1 bit 1 -> flag 2; word 3 bit 0 -> flag 65
        bitmask = [2_int32, 0_int32, 1_int32]
        call assert_equal_int(bitmask_first(n_words, bitmask), 2_int32, "test_bitmask_first_last_several_words: first 2")
        call assert_equal_int(bitmask_last(n_words, bitmask), 65_int32, "test_bitmask_first_last_several_words: last 65")
    end subroutine test_bitmask_first_last_several_words

    !> A mask of no words (n_words 0) has no set flag: first, last and next give 0.
    subroutine test_bitmask_positions_no_words()
        integer(int32) :: empty_mask(0)

        call assert_equal_int(bitmask_first(0_int32, empty_mask), 0_int32, "test_bitmask_positions_no_words: first")
        call assert_equal_int(bitmask_last(0_int32, empty_mask), 0_int32, "test_bitmask_positions_no_words: last")
        call assert_equal_int(bitmask_next(0_int32, empty_mask, 0_int32), 0_int32, &
                              "test_bitmask_positions_no_words: next after 0")
    end subroutine test_bitmask_positions_no_words

    !> The next set flag of the sample (1, 2, 4, 32 | 33, 36, 40) from various starting points.
    subroutine test_bitmask_next()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)

        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 0_int32), 1_int32, "test_bitmask_next: after 0")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 1_int32), 2_int32, "test_bitmask_next: after 1")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 2_int32), 4_int32, "test_bitmask_next: after 2")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 4_int32), 32_int32, "test_bitmask_next: after 4")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 31_int32), 32_int32, "test_bitmask_next: after 31")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 32_int32), 33_int32, "test_bitmask_next: after 32")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 36_int32), 40_int32, "test_bitmask_next: after 36")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 40_int32), 0_int32, &
                              "test_bitmask_next: after the last set flag")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 32_int32*SAMPLE_N_WORDS), 0_int32, &
                              "test_bitmask_next: after_bit = 32*n_words, past the end")

        bitmask = [-2147483647_int32, 0_int32]             ! flags 1, 32
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, bitmask, 1_int32), 32_int32, &
                              "test_bitmask_next: skips to bit 31 of the same word")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, bitmask, 31_int32), 32_int32, &
                              "test_bitmask_next: after 31 finds 32")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, bitmask, 32_int32), 0_int32, &
                              "test_bitmask_next: nothing after 32")
    end subroutine test_bitmask_next

    !> The documented stepping loop visits exactly the sample's set flags, in order.
    subroutine test_bitmask_next_stepping_loop()
        integer(int32) :: visited(size(SAMPLE_SET_FLAGS)), n_visited, i_bit

        visited = 0_int32
        n_visited = 0_int32
        i_bit = bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, 0_int32)
        do while (i_bit /= 0_int32)
            n_visited = n_visited + 1_int32
            if (n_visited > size(visited, kind=int32)) exit  ! a next that never reaches 0 must not hang the test
            visited(n_visited) = i_bit
            i_bit = bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, i_bit)
        end do

        call assert_equal_int(n_visited, size(SAMPLE_SET_FLAGS, kind=int32), "test_bitmask_next_stepping_loop: number visited")
        call assert_equal_array_int(visited, SAMPLE_SET_FLAGS, size(SAMPLE_SET_FLAGS, kind=int32), &
                                    "test_bitmask_next_stepping_loop: flags visited")
    end subroutine test_bitmask_next_stepping_loop

    !> A negative after_bit searches the whole mask, like 0.
    subroutine test_bitmask_next_negative_after_bit()
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, -1_int32), 1_int32, &
                              "test_bitmask_next_negative_after_bit: after -1")
        call assert_equal_int(bitmask_next(SAMPLE_N_WORDS, SAMPLE_MASK, -huge(0_int32)), 1_int32, &
                              "test_bitmask_next_negative_after_bit: after -huge")
    end subroutine test_bitmask_next_negative_after_bit

    !> The last flag of a full last word: only bit 31 of word 2 set, flag 32 + 32 = 64. After 63 it
    !| is found; after 64, the mask's last flag, and after huge(0_int32), far past it, nothing is.
    subroutine test_bitmask_next_last_full_word()
        integer(int32) :: bitmask(2)

        bitmask = [0_int32, ONLY_BIT_31]
        call assert_equal_int(bitmask_next(2_int32, bitmask, 63_int32), 64_int32, &
                              "test_bitmask_next_last_full_word: after 63")
        call assert_equal_int(bitmask_next(2_int32, bitmask, 64_int32), 0_int32, &
                              "test_bitmask_next_last_full_word: after 64")
        call assert_equal_int(bitmask_next(2_int32, bitmask, huge(0_int32)), 0_int32, &
                              "test_bitmask_next_last_full_word: after huge")
    end subroutine test_bitmask_next_last_full_word

    !> With n_set from bitmask_count, every set flag's index, 32 and 33 included.
    subroutine test_bitmask_indices_all()
        integer(int32) :: indices(size(SAMPLE_SET_FLAGS)), n_set

        n_set = bitmask_count(SAMPLE_N_WORDS, SAMPLE_MASK)
        call assert_equal_int(n_set, size(SAMPLE_SET_FLAGS, kind=int32), "test_bitmask_indices_all: count")

        call bitmask_indices(SAMPLE_N_WORDS, n_set, SAMPLE_MASK, indices)

        call assert_equal_array_int(indices, SAMPLE_SET_FLAGS, n_set, "test_bitmask_indices_all: indices")
    end subroutine test_bitmask_indices_all

    !> A smaller n_set gives only the first n_set indices.
    subroutine test_bitmask_indices_first_n_set()
        integer(int32), parameter :: n_set = 4_int32
        integer(int32) :: indices(n_set), expected(n_set)

        expected = [1_int32, 2_int32, 4_int32, 32_int32]

        call bitmask_indices(SAMPLE_N_WORDS, n_set, SAMPLE_MASK, indices)

        call assert_equal_array_int(indices, expected, n_set, "test_bitmask_indices_first_n_set: indices")
    end subroutine test_bitmask_indices_first_n_set

    !> A larger n_set gives every index, then fills the rest with 0.
    subroutine test_bitmask_indices_larger_n_set()
        integer(int32), parameter :: n_set = 9_int32
        integer(int32) :: indices(n_set), expected(n_set)

        ! the sample's seven set flags, then two zeros
        expected = [1_int32, 2_int32, 4_int32, 32_int32, 33_int32, 36_int32, 40_int32, 0_int32, 0_int32]
        indices = -1_int32

        call bitmask_indices(SAMPLE_N_WORDS, n_set, SAMPLE_MASK, indices)

        call assert_equal_array_int(indices, expected, n_set, "test_bitmask_indices_larger_n_set: indices")
    end subroutine test_bitmask_indices_larger_n_set

    !> n_set 0 collects nothing: `indices` is the empty section buffer(2:1) of a buffer of four,
    !| and the sample has set flags to collect, yet no element of the buffer is written.
    subroutine test_bitmask_indices_n_set_zero()
        integer(int32) :: buffer(4), expected(4)

        buffer = UNWRITTEN_INDEX
        expected = UNWRITTEN_INDEX

        call bitmask_indices(SAMPLE_N_WORDS, 0_int32, SAMPLE_MASK, buffer(2:1))

        call assert_equal_array_int(buffer, expected, 4_int32, "test_bitmask_indices_n_set_zero: buffer")
    end subroutine test_bitmask_indices_n_set_zero

    !> A negative n_set collects nothing, like 0: `indices` is the empty section buffer(2:1) of a
    !| buffer of four, and the one word 5 sets flags 1 and 3, yet no element of the buffer is
    !| written. (Two set flags, so a procedure that does write them stays inside the buffer.)
    subroutine test_bitmask_indices_negative_n_set()
        integer(int32) :: buffer(4), expected(4), bitmask(1)

        buffer = UNWRITTEN_INDEX
        expected = UNWRITTEN_INDEX
        bitmask = 5_int32

        call bitmask_indices(1_int32, -1_int32, bitmask, buffer(2:1))

        call assert_equal_array_int(buffer, expected, 4_int32, "test_bitmask_indices_negative_n_set: buffer")
    end subroutine test_bitmask_indices_negative_n_set
end module mod_test_bitmask_positions

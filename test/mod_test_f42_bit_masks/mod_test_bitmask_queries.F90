!> The cases of the queries, which read masks and change nothing: `bitmask_count`,
!| `bitmask_and_count`, `bitmask_any`, `bitmask_all`, `bitmask_any_and`, `bitmask_equal` and
!| `bitmask_is_subset`. They are Fortran-only and validate nothing, so they are called through
!| `f42_bit_masks_impl`, with arguments inside their documented contract only.
module mod_test_bitmask_queries
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use f42_bit_masks_impl, only: bitmask_count, bitmask_and_count, bitmask_any, bitmask_all, bitmask_any_and, &
                                  bitmask_equal, bitmask_is_subset
    use test_suite, only: test_case
    use mod_test_f42_bit_masks_fixtures, only: ONLY_BIT_31, ALL_BITS, SAMPLE_N_WORDS, SAMPLE_MASK, OTHER_MASK
    implicit none
    private
    public :: get_all_tests_bitmask_queries

contains

    !> Every case of the queries.
    function get_all_tests_bitmask_queries() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(9))
        all_tests(1) = test_case("test_bitmask_count", test_bitmask_count)
        all_tests(2) = test_case("test_bitmask_and_count", test_bitmask_and_count)
        all_tests(3) = test_case("test_bitmask_any", test_bitmask_any)
        all_tests(4) = test_case("test_bitmask_all", test_bitmask_all)
        all_tests(5) = test_case("test_bitmask_all_one_word", test_bitmask_all_one_word)
        all_tests(6) = test_case("test_bitmask_any_and", test_bitmask_any_and)
        all_tests(7) = test_case("test_bitmask_equal", test_bitmask_equal)
        all_tests(8) = test_case("test_bitmask_is_subset", test_bitmask_is_subset)
        all_tests(9) = test_case("test_bitmask_queries_no_words", test_bitmask_queries_no_words)
    end function get_all_tests_bitmask_queries

    !> Set flags counted across words, bit 31 and all-ones words included.
    subroutine test_bitmask_count()
        integer(int32) :: bitmask(SAMPLE_N_WORDS)

        call assert_equal_int(bitmask_count(SAMPLE_N_WORDS, SAMPLE_MASK), 7_int32, &
                              "test_bitmask_count: the 7 sample flags")

        bitmask = [ONLY_BIT_31, 0_int32]
        call assert_equal_int(bitmask_count(SAMPLE_N_WORDS, bitmask), 1_int32, "test_bitmask_count: bit 31 alone")

        bitmask = [ALL_BITS, ALL_BITS]
        call assert_equal_int(bitmask_count(SAMPLE_N_WORDS, bitmask), 64_int32, "test_bitmask_count: all-ones words")

        bitmask = 0_int32
        call assert_equal_int(bitmask_count(SAMPLE_N_WORDS, bitmask), 0_int32, "test_bitmask_count: no flag")
    end subroutine test_bitmask_count

    !> count(sample .and. other) = flags 2, 32 | 33, 36 = 4.
    subroutine test_bitmask_and_count()
        integer(int32) :: left(SAMPLE_N_WORDS), right(SAMPLE_N_WORDS)

        call assert_equal_int(bitmask_and_count(SAMPLE_N_WORDS, SAMPLE_MASK, OTHER_MASK), 4_int32, &
                              "test_bitmask_and_count: sample and other share 4 flags")

        left = [5_int32, 0_int32]                           ! flags 1, 3
        right = [2_int32, 1_int32]                          ! flags 2, 33
        call assert_equal_int(bitmask_and_count(SAMPLE_N_WORDS, left, right), 0_int32, &
                              "test_bitmask_and_count: disjoint masks")
    end subroutine test_bitmask_and_count

    !> Any flag set: not for a zero or empty mask; yes for bit 31 alone and for the last word alone.
    subroutine test_bitmask_any()
        integer(int32) :: bitmask(SAMPLE_N_WORDS), empty_mask(0)

        bitmask = 0_int32
        call assert_false(bitmask_any(SAMPLE_N_WORDS, bitmask), "test_bitmask_any: zero mask")
        call assert_false(bitmask_any(0_int32, empty_mask), "test_bitmask_any: mask of no words")

        bitmask = [ONLY_BIT_31, 0_int32]
        call assert_true(bitmask_any(SAMPLE_N_WORDS, bitmask), "test_bitmask_any: only bit 31 (negative word)")

        bitmask = [0_int32, 1_int32]
        call assert_true(bitmask_any(SAMPLE_N_WORDS, bitmask), "test_bitmask_any: only flag 33")
    end subroutine test_bitmask_any

    !> Every flag set: full masks of 40 and 64 flags, one missing flag anywhere, no flags.
    subroutine test_bitmask_all()
        integer(int32) :: bitmask(2), empty_mask(0)

        bitmask = [ALL_BITS, 255_int32]                    ! 40 flags, all set
        call assert_true(bitmask_all(40_int32, 2_int32, bitmask), "test_bitmask_all: 40 flags all set")

        bitmask = [ALL_BITS, 127_int32]                    ! flag 40 (bit 7 of word 2) missing
        call assert_false(bitmask_all(40_int32, 2_int32, bitmask), "test_bitmask_all: 40 flags, flag 40 missing")

        bitmask = [huge(0_int32), 255_int32]               ! flag 32 (bit 31 of word 1) missing
        call assert_false(bitmask_all(40_int32, 2_int32, bitmask), "test_bitmask_all: 40 flags, flag 32 missing")

        bitmask = [ALL_BITS, ALL_BITS]
        call assert_true(bitmask_all(64_int32, 2_int32, bitmask), "test_bitmask_all: 64 flags all set")

        bitmask = [ALL_BITS, huge(0_int32)]                ! flag 64 (bit 31 of word 2) missing
        call assert_false(bitmask_all(64_int32, 2_int32, bitmask), "test_bitmask_all: 64 flags, flag 64 missing")

        call assert_true(bitmask_all(0_int32, 0_int32, empty_mask), "test_bitmask_all: a mask without flags")
    end subroutine test_bitmask_all

    !> Every flag set in a mask of one word, which is also its last: 31 flags are bits 0..30, so
    !| huge (2^31 - 1) has them all and huge - 1 lacks flag 1; 32 flags are all 32 bits, so -1 has
    !| them all and huge lacks flag 32 (bit 31).
    subroutine test_bitmask_all_one_word()
        integer(int32) :: bitmask(1)

        bitmask = huge(0_int32)
        call assert_true(bitmask_all(31_int32, 1_int32, bitmask), "test_bitmask_all_one_word: 31 flags, huge")
        bitmask = huge(0_int32) - 1_int32
        call assert_false(bitmask_all(31_int32, 1_int32, bitmask), "test_bitmask_all_one_word: 31 flags, huge - 1")

        bitmask = ALL_BITS
        call assert_true(bitmask_all(32_int32, 1_int32, bitmask), "test_bitmask_all_one_word: 32 flags, -1")
        bitmask = huge(0_int32)
        call assert_false(bitmask_all(32_int32, 1_int32, bitmask), "test_bitmask_all_one_word: 32 flags, huge")
    end subroutine test_bitmask_all_one_word

    !> Whether two masks share a flag, bit 31 and word 2 included.
    subroutine test_bitmask_any_and()
        integer(int32) :: left(SAMPLE_N_WORDS), right(SAMPLE_N_WORDS)

        call assert_true(bitmask_any_and(SAMPLE_N_WORDS, SAMPLE_MASK, OTHER_MASK), &
                         "test_bitmask_any_and: sample and other share flags")

        left = [ONLY_BIT_31, 0_int32]
        right = [ONLY_BIT_31, 0_int32]
        call assert_true(bitmask_any_and(SAMPLE_N_WORDS, left, right), "test_bitmask_any_and: share only flag 32")

        left = [0_int32, 1_int32]
        right = [0_int32, 1_int32]
        call assert_true(bitmask_any_and(SAMPLE_N_WORDS, left, right), "test_bitmask_any_and: share only flag 33")

        left = [5_int32, 0_int32]                           ! flags 1, 3
        right = [2_int32, 1_int32]                          ! flags 2, 33
        call assert_false(bitmask_any_and(SAMPLE_N_WORDS, left, right), "test_bitmask_any_and: disjoint masks")
    end subroutine test_bitmask_any_and

    !> Equal masks, and masks differing only in bit 31 or only in word 2.
    subroutine test_bitmask_equal()
        integer(int32) :: right(SAMPLE_N_WORDS)

        right = SAMPLE_MASK
        call assert_true(bitmask_equal(SAMPLE_N_WORDS, SAMPLE_MASK, right), "test_bitmask_equal: same flags")

        right = [11_int32, 137_int32]                       ! the sample without flag 32
        call assert_false(bitmask_equal(SAMPLE_N_WORDS, SAMPLE_MASK, right), "test_bitmask_equal: differ in bit 31")

        right = [-2147483637_int32, 9_int32]                ! the sample without flag 40
        call assert_false(bitmask_equal(SAMPLE_N_WORDS, SAMPLE_MASK, right), "test_bitmask_equal: differ in word 2")
    end subroutine test_bitmask_equal

    !> Subsets: a true subset, the reverse, equal masks, the empty mask, one flag outside.
    subroutine test_bitmask_is_subset()
        integer(int32) :: subset(SAMPLE_N_WORDS), empty_mask(SAMPLE_N_WORDS)

        subset = [-2147483647_int32, 8_int32]               ! flags 1, 32 (1 - 2^31) | 36 (bit 3)
        empty_mask = 0_int32

        call assert_true(bitmask_is_subset(SAMPLE_N_WORDS, subset, SAMPLE_MASK), &
                         "test_bitmask_is_subset: flags 1, 32, 36 are in the sample")
        call assert_false(bitmask_is_subset(SAMPLE_N_WORDS, SAMPLE_MASK, subset), &
                          "test_bitmask_is_subset: the sample is not in flags 1, 32, 36")
        call assert_true(bitmask_is_subset(SAMPLE_N_WORDS, SAMPLE_MASK, SAMPLE_MASK), &
                         "test_bitmask_is_subset: a mask is a subset of itself")
        call assert_true(bitmask_is_subset(SAMPLE_N_WORDS, empty_mask, SAMPLE_MASK), &
                         "test_bitmask_is_subset: the empty mask is in the sample")
        call assert_true(bitmask_is_subset(SAMPLE_N_WORDS, empty_mask, empty_mask), &
                         "test_bitmask_is_subset: the empty mask is in the empty mask")

        subset = [4_int32, 0_int32]                         ! flag 3, which the sample lacks
        call assert_false(bitmask_is_subset(SAMPLE_N_WORDS, subset, SAMPLE_MASK), &
                          "test_bitmask_is_subset: flag 3 is not in the sample")
    end subroutine test_bitmask_is_subset

    !> Masks of no words (n_words 0, the masks of no flags): nothing to count, so both counts are 0;
    !| two empty masks are equal, each is a subset of the other, and they share no flag.
    subroutine test_bitmask_queries_no_words()
        integer(int32) :: left(0), right(0)

        call assert_equal_int(bitmask_count(0_int32, left), 0_int32, "test_bitmask_queries_no_words: count")
        call assert_equal_int(bitmask_and_count(0_int32, left, right), 0_int32, &
                              "test_bitmask_queries_no_words: and_count")
        call assert_true(bitmask_equal(0_int32, left, right), "test_bitmask_queries_no_words: equal")
        call assert_true(bitmask_is_subset(0_int32, left, right), "test_bitmask_queries_no_words: is_subset")
        call assert_false(bitmask_any_and(0_int32, left, right), "test_bitmask_queries_no_words: any_and")
    end subroutine test_bitmask_queries_no_words
end module mod_test_bitmask_queries

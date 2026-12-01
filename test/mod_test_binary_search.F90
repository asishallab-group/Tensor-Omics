#include <src/macros.h>

!> Unit test suite for binary_search routine.
module mod_test_binary_search
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use f42_utils_impl
    use tox_errors
    use test_suite, only: test_case
    implicit none

contains

    !> Get array of all available tests.
    function get_all_tests_binary_search() result(all_tests)
        type(test_case), allocatable :: all_tests(:)
        allocate (all_tests(5))

        all_tests(1) = test_case("test_binary_search_insertion", test_binary_search_insertion)
        all_tests(2) = test_case("test_binary_search", test_binary_search)
        all_tests(3) = test_case("test_binary_search_insertion_singleton", test_binary_search_insertion_singleton)
        all_tests(4) = test_case("test_binary_search_insertion_increasing", test_binary_search_insertion_increasing)
        all_tests(5) = test_case("test_binary_search_insertion_duplicates", test_binary_search_insertion_duplicates)
    end function get_all_tests_binary_search

    subroutine test_binary_search_insertion()
        real(real64), dimension(7) :: arr
        integer(int32), dimension(7) :: perm
        integer(int32) :: idx

        ! Sorted values with a duplicate and a NaN at the end
        arr = [1.0_real64, 3.0_real64, 3.0_real64, 5.0_real64, 7.0_real64, 9.0_real64, M_NAN]
        perm = [1, 2, 3, 4, 5, 6, 7]   ! already sorted, NaN last

        ! Insert before first element
        idx = binary_search_insertion(arr, perm, 0.5_real64)
        call assert_equal_int(idx, 1_int32, "test_binary_search_insertion: Insert before first element")

        ! Insert equal to first element
        idx = binary_search_insertion(arr, perm, 1.0_real64)
        call assert_equal_int(idx, 1_int32, "test_binary_search_insertion: Insert equal to first element")

        ! Insert equal to duplicate value (3.0)
        idx = binary_search_insertion(arr, perm, 3.0_real64)
        call assert_equal_int(idx, 2_int32, "test_binary_search_insertion: Insert equal to duplicate value")

        ! Insert between duplicates
        idx = binary_search_insertion(arr, perm, 4.0_real64)
        call assert_equal_int(idx, 4_int32, "test_binary_search_insertion: Insert between duplicates")

        ! Insert before NaN (should treat NaN as largest)
        idx = binary_search_insertion(arr, perm, 10.0_real64)
        call assert_equal_int(idx, 7_int32, "test_binary_search_insertion: Insert before NaN")

        ! Insert after all real values (NaN is last)
        idx = binary_search_insertion(arr, perm, huge(1.0_real64))
        call assert_equal_int(idx, 7_int32, "test_binary_search_insertion: Insert before NaN with huge value")

        ! Insert using restricted range (lower > upper → should return lower)
        idx = binary_search_insertion(arr, perm, 4.0_real64, lower_idx=5, upper_idx=4)
        call assert_equal_int(idx, 5_int32, "test_binary_search_insertion: Insert with empty search range")

        ! Insert using restricted range inside duplicates
        idx = binary_search_insertion(arr, perm, 3.5_real64, lower_idx=2, upper_idx=3)
        call assert_equal_int(idx, 4_int32, "test_binary_search_insertion: Insert inside restricted duplicate range")
    end subroutine test_binary_search_insertion

    subroutine test_binary_search()
        real(real64), dimension(7) :: arr
        integer(int32), dimension(7) :: perm
        integer(int32) :: idx

        ! Unsorted array with duplicates and NaN
        arr = [10.0_real64, 5.0_real64, 20.0_real64, 15.0_real64, 5.0_real64, 30.0_real64, M_NAN]
        perm = [2, 5, 1, 4, 3, 6, 7]
        ! arr(perm) = [5,5,10,15,20,30,NaN]

        ! Find first duplicate value
        idx = binary_search(arr, perm, 5.0_real64)
        call assert_equal_int(idx, 1_int32, "test_binary_search: Find first occurrence of duplicate")

        ! Find middle value
        idx = binary_search(arr, perm, 15.0_real64)
        call assert_equal_int(idx, 4_int32, "test_binary_search: Find middle value")

        ! Find last real value
        idx = binary_search(arr, perm, 30.0_real64)
        call assert_equal_int(idx, 6_int32, "test_binary_search: Find last real value")

        ! Search for NaN (should not be found)
        idx = binary_search(arr, perm, M_NAN)
        call assert_equal_int(idx, size(perm, kind=int32), "test_binary_search: NaN should not be found")

        ! Search for value smaller than all elements
        idx = binary_search(arr, perm, -100.0_real64)
        call assert_equal_int(idx, -1_int32, "test_binary_search: Value smaller than all elements")

        ! Search for value larger than all elements
        idx = binary_search(arr, perm, 100.0_real64)
        call assert_equal_int(idx, -1_int32, "test_binary_search: Value larger than all elements")

        ! Search for value between duplicates
        idx = binary_search(arr, perm, 7.0_real64)
        call assert_equal_int(idx, -1_int32, "test_binary_search: Value between duplicates but not present")

        ! Search in array with only NaN
        arr = M_NAN
        idx = binary_search(arr, perm, 1.0_real64)
        call assert_equal_int(idx, -1_int32, "test_binary_search: Search non-NaN in all-NaN array")
        idx = binary_search(arr, perm, M_NAN)
        call assert_equal_int(idx, size(perm, kind=int32), "test_binary_search: Search non-NaN in all-NaN array")

    end subroutine test_binary_search

    !> binary_search_insertion returns the first position pos in [1, n] whose value
    !| arr(perm(pos)) is >= x, or n + 1 if there is none. With one value, 2: x below, equal
    !| and above it gives 1, 1 and 2.
    subroutine test_binary_search_insertion_singleton()
        real(real64) :: s(1)
        integer(int32) :: perm(1)
        integer(int32) :: pos

        s(1) = 2.0_real64
        perm(1) = 1_int32

        pos = binary_search_insertion(s, perm, 1.0_real64)
        call assert_equal_int(pos, 1_int32, "test_binary_search_insertion_singleton: x < min -> 1")

        pos = binary_search_insertion(s, perm, 2.0_real64)
        call assert_equal_int(pos, 1_int32, "test_binary_search_insertion_singleton: x == min -> 1")

        pos = binary_search_insertion(s, perm, 3.0_real64)
        call assert_equal_int(pos, 2_int32, "test_binary_search_insertion_singleton: x > max -> n + 1")
    end subroutine test_binary_search_insertion_singleton

    !> Strictly increasing values 1..5 in place (identity permutation): x = 0.5 and 1 give 1,
    !| 2.5 gives 3 (the first value >= 2.5 is 3), 5 gives 5, and 6 gives n + 1.
    subroutine test_binary_search_insertion_increasing()
        real(real64) :: s(5)
        integer(int32) :: perm(5)
        integer(int32) :: pos

        s = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64]
        perm = [1_int32, 2_int32, 3_int32, 4_int32, 5_int32]

        pos = binary_search_insertion(s, perm, 0.5_real64)
        call assert_equal_int(pos, 1_int32, "test_binary_search_insertion_increasing: x < min -> 1")

        pos = binary_search_insertion(s, perm, 1.0_real64)
        call assert_equal_int(pos, 1_int32, "test_binary_search_insertion_increasing: x == min -> 1")

        pos = binary_search_insertion(s, perm, 2.5_real64)
        call assert_equal_int(pos, 3_int32, "test_binary_search_insertion_increasing: x = 2.5 -> 3")

        pos = binary_search_insertion(s, perm, 5.0_real64)
        call assert_equal_int(pos, 5_int32, "test_binary_search_insertion_increasing: x == max -> n")

        pos = binary_search_insertion(s, perm, 6.0_real64)
        call assert_equal_int(pos, 6_int32, "test_binary_search_insertion_increasing: x > max -> n + 1")
    end subroutine test_binary_search_insertion_increasing

    !> Duplicates give the first of them: [2, 0, 9, 2, 5, 2] sorted by [2, 1, 4, 6, 5, 3] is
    !| 0, 2, 2, 2, 5, 9, so x = 2 gives 2, x = 3 gives 5 (the 5), and x = 9 gives 6.
    subroutine test_binary_search_insertion_duplicates()
        real(real64) :: s(6)
        integer(int32) :: perm(6)
        integer(int32) :: pos

        s = [2.0_real64, 0.0_real64, 9.0_real64, 2.0_real64, 5.0_real64, 2.0_real64]
        perm = [2_int32, 1_int32, 4_int32, 6_int32, 5_int32, 3_int32]

        pos = binary_search_insertion(s, perm, 2.0_real64)
        call assert_equal_int(pos, 2_int32, "test_binary_search_insertion_duplicates: x = 2 -> first 2 at 2")

        pos = binary_search_insertion(s, perm, 3.0_real64)
        call assert_equal_int(pos, 5_int32, "test_binary_search_insertion_duplicates: x = 3 -> 5")

        pos = binary_search_insertion(s, perm, 9.0_real64)
        call assert_equal_int(pos, 6_int32, "test_binary_search_insertion_duplicates: x = 9 -> 6")
    end subroutine test_binary_search_insertion_duplicates
end module mod_test_binary_search

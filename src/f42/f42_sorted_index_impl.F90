#include <src/macros.h>

!> Flat-index-based Binary Search Tree (BST) utilities for 1D range queries.
!| This module provides routines to build a BST index (via sorting), access sorted values,
!| and perform range queries over a real-valued array using the sorted index.
module f42_sorted_index_impl
    use f42_sort_impl, only: sort_array_heapsort, init_perm, binary_search_insertion
    use, intrinsic :: iso_fortran_env, only: int32, real64
    M_IMPLICIT_NONE
    public :: build_sorted_index_impl, sorted_index_range_query_impl, sorted_index_value_at_impl
contains

    !> summary: Build the BST index by sorting indices using values in x
    !| AUTHOR_AARON_SCHROEDER
    pure subroutine build_sorted_index_impl(values, n_values, sorted_indices)
        integer(int32), intent(in) :: n_values
            !! Number of elements in values array
        real(real64), intent(in) :: values(n_values)
            !! Input real array to be indexed
        integer(int32), intent(out) :: sorted_indices(n_values)
            !! Output permutation index

        call init_perm(sorted_indices)
        call sort_array_heapsort(values, sorted_indices)
    end subroutine build_sorted_index_impl

    !> summary: Perform a 1D range query over the sorted index
    !| AUTHOR_AARON_SCHROEDER
    pure subroutine sorted_index_range_query_impl(values, values_perm, n_values, lower_bound, upper_bound, &
                                                  output_indices, n_matches)

        integer(int32), intent(in) :: n_values
            !! Number of elements
        real(real64), intent(in) :: values(n_values)
            !! Input real array
        integer(int32), intent(in) :: values_perm(n_values)
            !! Permutation of `values` in ascending order -- the BST index. The allocating entry
            !! point builds and heapsorts it for you; the expert one takes whatever order you
            !! supply, so a caller that already holds one from
            !! [[f42_sorted_index(module):build_sorted_index]] can reuse it across queries.
            !! DM_MIN(1_int32)
            !! DM_MAX(n_values)
        real(real64), intent(in) :: lower_bound
            !! Lower bound of range (inclusive)
            !! DM_MAX(upper_bound)
        real(real64), intent(in) :: upper_bound
            !! Upper bound of range (inclusive)
        integer(int32), intent(out) :: output_indices(n_values)
            !! Output array of matching indices.
            !! DM_RESULT_SIZE_IS(n_matches)
        integer(int32), intent(out) :: n_matches
            !! Number of matches found
        integer(int32) :: i_value

        n_matches = 0

        ! find index of first value in range
        i_value = binary_search_insertion(values, values_perm, lower_bound)
        do while (i_value <= n_values)
            ! check if value is in range and add to output, else exit loop
            if (values(values_perm(i_value)) <= upper_bound) then
                n_matches = n_matches + 1
                output_indices(n_matches) = values_perm(i_value)
                i_value = i_value + 1
            else
                exit
            end if
        end do
    end subroutine sorted_index_range_query_impl

    !> summary: The value at a rank of the sorted index: the position-th smallest of `values`
    !| AUTHOR_AARON_SCHROEDER
    pure function sorted_index_value_at_impl(values, values_perm, n_values, position) result(sorted_value)
        integer(int32), intent(in) :: n_values
            !! Number of elements
        real(real64), intent(in) :: values(n_values)
            !! Input real array
        integer(int32), intent(in) :: values_perm(n_values)
            !! Permutation of `values` in ascending order, as
            !! [[f42_sorted_index(module):build_sorted_index]] returns it. The allocating entry point
            !! builds it for you; the expert one takes the index you supply as it is, so a caller
            !! that already holds one can reuse it: the result is the value its `position`-th entry
            !! points to.
            !! DM_MIN(1_int32)
            !! DM_MAX(n_values)
        integer(int32), intent(in) :: position
            !! The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
            !! DM_MIN(1_int32)
            !! DM_MAX(n_values)
        real(real64) :: sorted_value
            !! The value at that rank: the position-th smallest of `values`

        sorted_value = values(values_perm(position))
    end function sorted_index_value_at_impl

end module f42_sorted_index_impl

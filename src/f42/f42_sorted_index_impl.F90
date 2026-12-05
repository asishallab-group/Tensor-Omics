#include <src/macros.h>

!> A sorted index of a real array, and lookups through it.
!|
!| The sorted index of `values` is an argsort: the 1-based positions of the values, ordered so
!| that the values they point to ascend. Equal values (and -0.0 beside 0.0, which compare equal)
!| come in an unspecified order. [[f42_sorted_index(module):build_sorted_index]] returns it;
!| [[f42_sorted_index(module):sorted_index_range_query]] finds the values in a range, and
!| [[f42_sorted_index(module):sorted_index_value_at]] the value at a rank. Each lookup builds the
!| index for itself; its expert tier takes one you already hold, so a single index can serve many
!| lookups.
module f42_sorted_index_impl
    use f42_sort_impl, only: sort_array_heapsort, init_perm, binary_search_insertion
    use, intrinsic :: iso_fortran_env, only: int32, real64
    M_IMPLICIT_NONE
    public :: build_sorted_index_impl, sorted_index_range_query_impl, sorted_index_value_at_impl
contains

    !> summary: The sorted index of `values`: the positions that put it in ascending order
    !| AUTHOR_AARON_SCHROEDER
    pure subroutine build_sorted_index_impl(values, n_values, sorted_indices)
        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), intent(in) :: values(n_values)
            !! The values to index
        integer(int32), intent(out) :: sorted_indices(n_values)
            !! The 1-based positions of the values in ascending order of value: the first points
            !! to the smallest value, the last to the largest. Equal values come in an unspecified
            !! order.

        call init_perm(sorted_indices)
        call sort_array_heapsort(values, sorted_indices)
    end subroutine build_sorted_index_impl

    !> summary: The positions of the values in [lower_bound, upper_bound], in ascending order of value
    !| AUTHOR_AARON_SCHROEDER
    !| Finds the values between two inclusive bounds through the sorted index of `values`.
    !| With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    !| index, O(log n_values + n_matches). Each entry point first validates every value (and the
    !| expert one every index entry), O(n_values); the allocating one also builds the index, an
    !| O(n_values log n_values) sort.
    pure subroutine sorted_index_range_query_impl(values, values_perm, n_values, lower_bound, upper_bound, &
                                                  output_indices, n_matches)

        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), intent(in) :: values(n_values)
            !! The values to search
        integer(int32), intent(in) :: values_perm(n_values)
            !! The sorted index of `values`, as [[f42_sorted_index(module):build_sorted_index]]
            !! returns it. The allocating entry point builds it for you; the expert one takes the
            !! index you supply, so a caller that already holds one can reuse it across queries.
            !! Its entries are only checked to lie within `values`: an index that does not sort
            !! `values` gives unspecified positions, possibly repeated, each within `values`.
            !! DM_MIN(1_int32)
            !! DM_MAX(n_values)
        real(real64), intent(in) :: lower_bound
            !! The smallest value to match, inclusive
            !! DM_MAX(upper_bound)
        real(real64), intent(in) :: upper_bound
            !! The largest value to match, inclusive
        integer(int32), intent(out) :: output_indices(n_values)
            !! The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
            !! ascending order of value; equal values come in an unspecified order.
            !! DM_RESULT_SIZE_IS(n_matches)
        integer(int32), intent(out) :: n_matches
            !! How many values lie in [lower_bound, upper_bound]; 0 if none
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
            !! Number of values
        real(real64), intent(in) :: values(n_values)
            !! The values to look up
        integer(int32), intent(in) :: values_perm(n_values)
            !! The sorted index of `values`, as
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

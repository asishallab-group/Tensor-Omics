#ifndef NO_C_BINDING
#include <src/macros.h>

!> summary: C-wrappers for [[f42_sorted_index(module)]]
!| A sorted index of a real array, and lookups through it.
!|
!| The sorted index of `values` is an argsort: the 1-based positions of the values, ordered so
!| that the values they point to ascend. Equal values (and -0.0 beside 0.0, which compare equal)
!| come in an unspecified order. [[f42_sorted_index(module):build_sorted_index]] returns it;
!| [[f42_sorted_index(module):sorted_index_range_query]] finds the values in a range, and
!| [[f42_sorted_index(module):sorted_index_value_at]] the value at a rank. Each lookup builds the
!| index for itself; its expert tier takes one you already hold, so a single index can serve many
!| lookups.
module f42_sorted_index_c
    use f42_safeguard
    use, intrinsic :: iso_c_binding, only: c_associated, c_double, c_int, c_loc
    use tox_errors, only: set_ok, set_err, ERR_POINTER_NULL
    M_IMPLICIT_NONE
    private

    public :: sorted_index_value_at_c
    public :: sorted_index_value_at_expert_c
    public :: build_sorted_index_c
    public :: sorted_index_range_query_c
    public :: sorted_index_range_query_expert_c

contains

    !> summary: C-wrapper for [[f42_sorted_index(module):sorted_index_value_at(subroutine)]]
    subroutine sorted_index_value_at_c(&
            values,&
            n_values,&
            position,&
            sorted_value,&
            ierr&
        ) bind(C, name="sorted_index_value_at_c")
        use f42_sorted_index, only: sorted_index_value_at

        integer(c_int), intent(in), target :: n_values
            !! Number of values
        real(c_double), dimension(n_values), intent(in), target :: values
            !! The values to look up
        integer(c_int), intent(in), target :: position
            !! The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(c_double), intent(out), target :: sorted_value
            !! The value at that rank: the position-th smallest of `values`
        integer(c_int), intent(out), target :: ierr
            !! Error code; zero on success, non-zero on failure.

        M_CHECK_IERR_NON_NULL
        call set_ok(ierr)
        M_CHECK_NON_NULL(n_values)
        M_CHECK_NON_NULL(position)
        M_CHECK_NON_NULL(sorted_value)
        M_CHECK_ARRAY_NON_NULL(values, n_values)

        call sorted_index_value_at(&
            values = values,&
            n_values = n_values,&
            position = position,&
            sorted_value = sorted_value,&
            ierr = ierr&
        )
    end subroutine sorted_index_value_at_c

    !> summary: C-wrapper for [[f42_sorted_index(module):sorted_index_value_at_expert(subroutine)]]
    subroutine sorted_index_value_at_expert_c(&
            values,&
            values_perm,&
            n_values,&
            position,&
            sorted_value,&
            ierr&
        ) bind(C, name="sorted_index_value_at_expert_c")
        use f42_sorted_index, only: sorted_index_value_at_expert

        integer(c_int), intent(in), target :: n_values
            !! Number of values
        real(c_double), dimension(n_values), intent(in), target :: values
            !! The values to look up
        integer(c_int), dimension(n_values), intent(in), target :: values_perm
            !! The sorted index of `values`, as
            !! [[f42_sorted_index(module):build_sorted_index]] returns it. The allocating entry point
            !! builds it for you; the expert one takes the index you supply as it is, so a caller
            !! that already holds one can reuse it: the result is the value its `position`-th entry
            !! points to.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        integer(c_int), intent(in), target :: position
            !! The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(c_double), intent(out), target :: sorted_value
            !! The value at that rank: the position-th smallest of `values`
        integer(c_int), intent(out), target :: ierr
            !! Error code; zero on success, non-zero on failure.

        M_CHECK_IERR_NON_NULL
        call set_ok(ierr)
        M_CHECK_NON_NULL(n_values)
        M_CHECK_NON_NULL(position)
        M_CHECK_NON_NULL(sorted_value)
        M_CHECK_ARRAY_NON_NULL(values, n_values)
        M_CHECK_ARRAY_NON_NULL(values_perm, n_values)

        call sorted_index_value_at_expert(&
            values = values,&
            values_perm = values_perm,&
            n_values = n_values,&
            position = position,&
            sorted_value = sorted_value,&
            ierr = ierr&
        )
    end subroutine sorted_index_value_at_expert_c

    !> summary: C-wrapper for [[f42_sorted_index(module):build_sorted_index(subroutine)]]
    subroutine build_sorted_index_c(&
            values,&
            n_values,&
            sorted_indices,&
            ierr&
        ) bind(C, name="build_sorted_index_c")
        use f42_sorted_index, only: build_sorted_index

        integer(c_int), intent(in), target :: n_values
            !! Number of values
        real(c_double), dimension(n_values), intent(in), target :: values
            !! The values to index
        integer(c_int), dimension(n_values), intent(out), target :: sorted_indices
            !! The 1-based positions of the values in ascending order of value: the first points
            !! to the smallest value, the last to the largest. Equal values come in an unspecified
            !! order.
        integer(c_int), intent(out), target :: ierr
            !! Error code; zero on success, non-zero on failure.

        M_CHECK_IERR_NON_NULL
        call set_ok(ierr)
        M_CHECK_NON_NULL(n_values)
        M_CHECK_ARRAY_NON_NULL(values, n_values)
        M_CHECK_ARRAY_NON_NULL(sorted_indices, n_values)

        call build_sorted_index(&
            values = values,&
            n_values = n_values,&
            sorted_indices = sorted_indices,&
            ierr = ierr&
        )
    end subroutine build_sorted_index_c

    !> summary: C-wrapper for [[f42_sorted_index(module):sorted_index_range_query(subroutine)]]
    !| Finds the values between two inclusive bounds through the sorted index of `values`.
    !| With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    !| index, O(log n_values + n_matches). Each entry point first validates every value (and the
    !| expert one every index entry), O(n_values); the allocating one also builds the index, an
    !| O(n_values log n_values) sort.
    subroutine sorted_index_range_query_c(&
            values,&
            n_values,&
            lower_bound,&
            upper_bound,&
            output_indices,&
            n_matches,&
            ierr&
        ) bind(C, name="sorted_index_range_query_c")
        use f42_sorted_index, only: sorted_index_range_query

        integer(c_int), intent(in), target :: n_values
            !! Number of values
        real(c_double), dimension(n_values), intent(in), target :: values
            !! The values to search
        real(c_double), intent(in), target :: lower_bound
            !! The smallest value to match, inclusive
        real(c_double), intent(in), target :: upper_bound
            !! The largest value to match, inclusive
            !! The minimum valid value is `lower_bound`.
        integer(c_int), dimension(n_values), intent(out), target :: output_indices
            !! The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
            !! ascending order of value; equal values come in an unspecified order.
            !! The first `n_matches` elements will hold the results.
        integer(c_int), intent(out), target :: n_matches
            !! How many values lie in [lower_bound, upper_bound]; 0 if none
        integer(c_int), intent(out), target :: ierr
            !! Error code; zero on success, non-zero on failure.

        M_CHECK_IERR_NON_NULL
        call set_ok(ierr)
        M_CHECK_NON_NULL(n_values)
        M_CHECK_NON_NULL(lower_bound)
        M_CHECK_NON_NULL(upper_bound)
        M_CHECK_NON_NULL(n_matches)
        M_CHECK_ARRAY_NON_NULL(values, n_values)
        M_CHECK_ARRAY_NON_NULL(output_indices, n_values)

        call sorted_index_range_query(&
            values = values,&
            n_values = n_values,&
            lower_bound = lower_bound,&
            upper_bound = upper_bound,&
            output_indices = output_indices,&
            n_matches = n_matches,&
            ierr = ierr&
        )
    end subroutine sorted_index_range_query_c

    !> summary: C-wrapper for [[f42_sorted_index(module):sorted_index_range_query_expert(subroutine)]]
    !| Finds the values between two inclusive bounds through the sorted index of `values`.
    !| With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    !| index, O(log n_values + n_matches). Each entry point first validates every value (and the
    !| expert one every index entry), O(n_values); the allocating one also builds the index, an
    !| O(n_values log n_values) sort.
    subroutine sorted_index_range_query_expert_c(&
            values,&
            values_perm,&
            n_values,&
            lower_bound,&
            upper_bound,&
            output_indices,&
            n_matches,&
            ierr&
        ) bind(C, name="sorted_index_range_query_expert_c")
        use f42_sorted_index, only: sorted_index_range_query_expert

        integer(c_int), intent(in), target :: n_values
            !! Number of values
        real(c_double), dimension(n_values), intent(in), target :: values
            !! The values to search
        integer(c_int), dimension(n_values), intent(in), target :: values_perm
            !! The sorted index of `values`, as [[f42_sorted_index(module):build_sorted_index]]
            !! returns it. The allocating entry point builds it for you; the expert one takes the
            !! index you supply, so a caller that already holds one can reuse it across queries.
            !! Its entries are only checked to lie within `values`: an index that does not sort
            !! `values` gives unspecified positions, possibly repeated, each within `values`.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(c_double), intent(in), target :: lower_bound
            !! The smallest value to match, inclusive
        real(c_double), intent(in), target :: upper_bound
            !! The largest value to match, inclusive
            !! The minimum valid value is `lower_bound`.
        integer(c_int), dimension(n_values), intent(out), target :: output_indices
            !! The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
            !! ascending order of value; equal values come in an unspecified order.
            !! The first `n_matches` elements will hold the results.
        integer(c_int), intent(out), target :: n_matches
            !! How many values lie in [lower_bound, upper_bound]; 0 if none
        integer(c_int), intent(out), target :: ierr
            !! Error code; zero on success, non-zero on failure.

        M_CHECK_IERR_NON_NULL
        call set_ok(ierr)
        M_CHECK_NON_NULL(n_values)
        M_CHECK_NON_NULL(lower_bound)
        M_CHECK_NON_NULL(upper_bound)
        M_CHECK_NON_NULL(n_matches)
        M_CHECK_ARRAY_NON_NULL(values, n_values)
        M_CHECK_ARRAY_NON_NULL(values_perm, n_values)
        M_CHECK_ARRAY_NON_NULL(output_indices, n_values)

        call sorted_index_range_query_expert(&
            values = values,&
            values_perm = values_perm,&
            n_values = n_values,&
            lower_bound = lower_bound,&
            upper_bound = upper_bound,&
            output_indices = output_indices,&
            n_matches = n_matches,&
            ierr = ierr&
        )
    end subroutine sorted_index_range_query_expert_c

end module f42_sorted_index_c
#endif

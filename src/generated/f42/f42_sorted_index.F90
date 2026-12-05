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
!|
!| Generated from [[f42_sorted_index_impl(module)]]; do not edit -- regenerate instead.
module f42_sorted_index
    use f42_sorted_index_impl, only: build_sorted_index_impl, sorted_index_range_query_impl, sorted_index_value_at_impl
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_errors, only: set_ok, is_err, ERR_ALLOC_FAIL, set_err
    use tox_errors, only: validate_all_in_range_int, validate_all_in_range_real, validate_dimension_size, validate_in_range_int
    use tox_errors, only: validate_in_range_real
    M_IMPLICIT_NONE
    private

    public :: sorted_index_value_at
    public :: sorted_index_value_at_expert
    public :: build_sorted_index
    public :: sorted_index_range_query
    public :: sorted_index_range_query_expert

contains

    !> summary: Validates its inputs, prepares what [[f42_sorted_index_impl(module):sorted_index_value_at_impl]] needs, then calls it. The entry point to reach for first; see [[f42_sorted_index(module):sorted_index_value_at_expert]] to prepare it yourself.
    pure subroutine sorted_index_value_at(&
            values,&
            n_values,&
            position,&
            sorted_value,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), dimension(n_values), intent(in) :: values
            !! The values to look up
        integer(int32), intent(in) :: position
            !! The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(real64), intent(out) :: sorted_value
            !! The value at that rank: the position-th smallest of `values`
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.
        integer(int32), dimension(:), allocatable :: values_perm

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=2_int32)
        call validate_in_range_int(position, ierr, arg_pos=3_int32, min=1_int32, max=n_values)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        if (is_err(ierr)) return
#endif

        M_ALLOCATE(values_perm(n_values))
        call init_perm(values_perm)
        call sort_array_heapsort(values, values_perm)

        sorted_value = sorted_index_value_at_impl(&
            values = values,&
            values_perm = values_perm,&
            n_values = n_values,&
            position = position&
        )
    end subroutine sorted_index_value_at

    !> summary: Validates its inputs, then calls [[f42_sorted_index_impl(module):sorted_index_value_at_impl]] with what you supply. The expert entry point: it allocates nothing and prepares nothing; [[f42_sorted_index(module):sorted_index_value_at]] does both.
    pure subroutine sorted_index_value_at_expert(&
            values,&
            values_perm,&
            n_values,&
            position,&
            sorted_value,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), dimension(n_values), intent(in) :: values
            !! The values to look up
        integer(int32), dimension(n_values), intent(in) :: values_perm
            !! The sorted index of `values`, as
            !! [[f42_sorted_index(module):build_sorted_index]] returns it. The allocating entry point
            !! builds it for you; the expert one takes the index you supply as it is, so a caller
            !! that already holds one can reuse it: the result is the value its `position`-th entry
            !! points to.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        integer(int32), intent(in) :: position
            !! The rank to look up, 1-based: 1 is the smallest value, `n_values` the largest
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(real64), intent(out) :: sorted_value
            !! The value at that rank: the position-th smallest of `values`
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=3_int32)
        call validate_in_range_int(position, ierr, arg_pos=4_int32, min=1_int32, max=n_values)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        call validate_all_in_range_int(values_perm, n_values, ierr, arg_pos=2_int32, min=1_int32, max=n_values)
        if (is_err(ierr)) return
#endif

        sorted_value = sorted_index_value_at_impl(&
            values = values,&
            values_perm = values_perm,&
            n_values = n_values,&
            position = position&
        )
    end subroutine sorted_index_value_at_expert

    !> summary: Validates its inputs, then calls [[f42_sorted_index_impl(module):build_sorted_index_impl]].
    pure subroutine build_sorted_index(&
            values,&
            n_values,&
            sorted_indices,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), dimension(n_values), intent(in) :: values
            !! The values to index
        integer(int32), dimension(n_values), intent(out) :: sorted_indices
            !! The 1-based positions of the values in ascending order of value: the first points
            !! to the smallest value, the last to the largest. Equal values come in an unspecified
            !! order.
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=2_int32)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        if (is_err(ierr)) return
#endif

        call build_sorted_index_impl(&
            values = values,&
            n_values = n_values,&
            sorted_indices = sorted_indices&
        )
    end subroutine build_sorted_index

    !> summary: Validates its inputs, prepares what [[f42_sorted_index_impl(module):sorted_index_range_query_impl]] needs, then calls it. The entry point to reach for first; see [[f42_sorted_index(module):sorted_index_range_query_expert]] to prepare it yourself.
    !| Finds the values between two inclusive bounds through the sorted index of `values`.
    !| With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    !| index, O(log n_values + n_matches). Each entry point first validates every value (and the
    !| expert one every index entry), O(n_values); the allocating one also builds the index, an
    !| O(n_values log n_values) sort.
    pure subroutine sorted_index_range_query(&
            values,&
            n_values,&
            lower_bound,&
            upper_bound,&
            output_indices,&
            n_matches,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), dimension(n_values), intent(in) :: values
            !! The values to search
        real(real64), intent(in) :: lower_bound
            !! The smallest value to match, inclusive
        real(real64), intent(in) :: upper_bound
            !! The largest value to match, inclusive
            !! The minimum valid value is `lower_bound`.
        integer(int32), dimension(n_values), intent(out) :: output_indices
            !! The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
            !! ascending order of value; equal values come in an unspecified order.
            !! The first `n_matches` elements will hold the results.
        integer(int32), intent(out) :: n_matches
            !! How many values lie in [lower_bound, upper_bound]; 0 if none
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.
        integer(int32), dimension(:), allocatable :: values_perm

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=2_int32)
        call validate_in_range_real(lower_bound, ierr, arg_pos=3_int32)
        call validate_in_range_real(upper_bound, ierr, arg_pos=4_int32, min=lower_bound)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        if (is_err(ierr)) return
#endif

        M_ALLOCATE(values_perm(n_values))
        call init_perm(values_perm)
        call sort_array_heapsort(values, values_perm)

        call sorted_index_range_query_impl(&
            values = values,&
            values_perm = values_perm,&
            n_values = n_values,&
            lower_bound = lower_bound,&
            upper_bound = upper_bound,&
            output_indices = output_indices,&
            n_matches = n_matches&
        )
    end subroutine sorted_index_range_query

    !> summary: Validates its inputs, then calls [[f42_sorted_index_impl(module):sorted_index_range_query_impl]] with what you supply. The expert entry point: it allocates nothing and prepares nothing; [[f42_sorted_index(module):sorted_index_range_query]] does both.
    !| Finds the values between two inclusive bounds through the sorted index of `values`.
    !| With the index in hand, the lookup is a binary search for `lower_bound` and a scan along the
    !| index, O(log n_values + n_matches). Each entry point first validates every value (and the
    !| expert one every index entry), O(n_values); the allocating one also builds the index, an
    !| O(n_values log n_values) sort.
    pure subroutine sorted_index_range_query_expert(&
            values,&
            values_perm,&
            n_values,&
            lower_bound,&
            upper_bound,&
            output_indices,&
            n_matches,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values
        real(real64), dimension(n_values), intent(in) :: values
            !! The values to search
        integer(int32), dimension(n_values), intent(in) :: values_perm
            !! The sorted index of `values`, as [[f42_sorted_index(module):build_sorted_index]]
            !! returns it. The allocating entry point builds it for you; the expert one takes the
            !! index you supply, so a caller that already holds one can reuse it across queries.
            !! Its entries are only checked to lie within `values`: an index that does not sort
            !! `values` gives unspecified positions, possibly repeated, each within `values`.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(real64), intent(in) :: lower_bound
            !! The smallest value to match, inclusive
        real(real64), intent(in) :: upper_bound
            !! The largest value to match, inclusive
            !! The minimum valid value is `lower_bound`.
        integer(int32), dimension(n_values), intent(out) :: output_indices
            !! The 1-based positions in `values` of the values in [lower_bound, upper_bound], in
            !! ascending order of value; equal values come in an unspecified order.
            !! The first `n_matches` elements will hold the results.
        integer(int32), intent(out) :: n_matches
            !! How many values lie in [lower_bound, upper_bound]; 0 if none
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=3_int32)
        call validate_in_range_real(lower_bound, ierr, arg_pos=4_int32)
        call validate_in_range_real(upper_bound, ierr, arg_pos=5_int32, min=lower_bound)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        call validate_all_in_range_int(values_perm, n_values, ierr, arg_pos=2_int32, min=1_int32, max=n_values)
        if (is_err(ierr)) return
#endif

        call sorted_index_range_query_impl(&
            values = values,&
            values_perm = values_perm,&
            n_values = n_values,&
            lower_bound = lower_bound,&
            upper_bound = upper_bound,&
            output_indices = output_indices,&
            n_matches = n_matches&
        )
    end subroutine sorted_index_range_query_expert

end module f42_sorted_index

#include <src/macros.h>

!> Flat-index-based Binary Search Tree (BST) utilities for 1D range queries.
!| This module provides routines to build a BST index (via sorting), access sorted values,
!| and perform range queries over a real-valued array using the sorted index.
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
            !! Number of elements
        real(real64), dimension(n_values), intent(in) :: values
            !! Input real array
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
            !! Number of elements
        real(real64), dimension(n_values), intent(in) :: values
            !! Input real array
        integer(int32), dimension(n_values), intent(in) :: values_perm
            !! Permutation of `values` in ascending order, as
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
            !! Number of elements in values array
        real(real64), dimension(n_values), intent(in) :: values
            !! Input real array to be indexed
        integer(int32), dimension(n_values), intent(out) :: sorted_indices
            !! Output permutation index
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
            !! Number of elements
        real(real64), dimension(n_values), intent(in) :: values
            !! Input real array
        real(real64), intent(in) :: lower_bound
            !! Lower bound of range (inclusive)
            !! The maximum valid value is `upper_bound`.
        real(real64), intent(in) :: upper_bound
            !! Upper bound of range (inclusive)
        integer(int32), dimension(n_values), intent(out) :: output_indices
            !! Output array of matching indices.
            !! The first `n_matches` elements will hold the results.
        integer(int32), intent(out) :: n_matches
            !! Number of matches found
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.
        integer(int32), dimension(:), allocatable :: values_perm

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=2_int32)
        call validate_in_range_real(lower_bound, ierr, arg_pos=3_int32, max=upper_bound)
        call validate_in_range_real(upper_bound, ierr, arg_pos=4_int32)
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
            !! Number of elements
        real(real64), dimension(n_values), intent(in) :: values
            !! Input real array
        integer(int32), dimension(n_values), intent(in) :: values_perm
            !! Permutation of `values` in ascending order -- the BST index. The allocating entry
            !! point builds and heapsorts it for you; the expert one takes whatever order you
            !! supply, so a caller that already holds one from
            !! [[f42_sorted_index(module):build_sorted_index]] can reuse it across queries.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(real64), intent(in) :: lower_bound
            !! Lower bound of range (inclusive)
            !! The maximum valid value is `upper_bound`.
        real(real64), intent(in) :: upper_bound
            !! Upper bound of range (inclusive)
        integer(int32), dimension(n_values), intent(out) :: output_indices
            !! Output array of matching indices.
            !! The first `n_matches` elements will hold the results.
        integer(int32), intent(out) :: n_matches
            !! Number of matches found
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=3_int32)
        call validate_in_range_real(lower_bound, ierr, arg_pos=4_int32, max=upper_bound)
        call validate_in_range_real(upper_bound, ierr, arg_pos=5_int32)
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

#include <src/macros.h>

!> Descriptive statistics: quantiles, empirical distribution functions, and 2-D LOESS smoothing.
!|
!| One of the modules the `f42_utils` family gathers.
!|
!| Generated from [[f42_stats_impl(module)]]; do not edit -- regenerate instead.
module f42_stats
    use f42_stats_impl, only: calc_quantile_impl, compute_edf_impl, compute_scaled_distance_tail_probability_impl, loess_smooth_2d_impl
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use f42_sort_impl, only: init_perm, sort_array_heapsort
    use tox_errors, only: set_ok, is_err, ERR_ALLOC_FAIL, set_err
    use tox_errors, only: validate_all_in_range_int, validate_all_in_range_real, validate_dimension_size, validate_in_range_int
    use tox_errors, only: validate_in_range_real
    M_IMPLICIT_NONE
    private

    public :: loess_smooth_2d
    public :: compute_edf
    public :: compute_edf_expert
    public :: calc_quantile
    public :: calc_quantile_expert
    public :: compute_scaled_distance_tail_probability
    public :: compute_scaled_distance_tail_probability_expert

contains

    !> summary: Validates its inputs, then calls [[f42_stats_impl(module):loess_smooth_2d_impl]].
    !| Smooths `y_ref` at `x_query` using reference points `x_ref`, `y_ref`, and kernel parameters.
    !| The user must pre-filter data and provide only valid indices in indices_used.
    !|
    !| A query equal to a used `x_ref` gets that point's `y_ref`. Any other query gets the mean of
    !| the used points within the cutoff, each weighted by exp(-(distance/kernel_sigma)**2); where
    !| no point has a weight (none within the cutoff, `kernel_sigma` zero, or every weight too small
    !| to represent) it gets the `y_ref` of its nearest used point, the first in `indices_used` order
    !| among equally near ones.
    pure subroutine loess_smooth_2d(&
            n_total,&
            n_target,&
            x_ref,&
            y_ref,&
            indices_used,&
            n_used,&
            x_query,&
            kernel_sigma,&
            kernel_cutoff,&
            y_out,&
            ierr&
        )
        integer(int32), intent(in) :: n_total
            !! Total number of reference points.
        integer(int32), intent(in) :: n_target
            !! Number of target points to smooth.
        integer(int32), intent(in) :: n_used
            !! Number of indices actually used for smoothing.
        real(real64), dimension(n_total), intent(in) :: x_ref
            !! Reference x-coordinates.
        real(real64), dimension(n_total), intent(in) :: y_ref
            !! Reference y-coordinates (length n_total).
        integer(int32), dimension(n_used), intent(in) :: indices_used
            !! Indices of reference points used for smoothing (only valid indices).
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_total`.
        real(real64), dimension(n_target), intent(in) :: x_query
            !! Target x-coordinates to smooth.
        real(real64), intent(in) :: kernel_sigma
            !! Bandwidth parameter for the kernel. Zero switches the kernel off: every query gets
            !! its nearest neighbour.
            !! The minimum valid value is `0.0_real64`.
        real(real64), intent(in) :: kernel_cutoff
            !! Cutoff for the kernel, in units of `kernel_sigma`: a point is weighted only when its
            !! distance to the query is at most `kernel_cutoff*kernel_sigma`. Zero weights no
            !! point, so every query gets its nearest neighbour.
            !! The minimum valid value is `0.0_real64`.
        real(real64), dimension(n_target), intent(out) :: y_out
            !! Output smoothed values (length n_target).
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_total, ierr, arg_pos=1_int32)
        call validate_dimension_size(n_target, ierr, arg_pos=2_int32)
        call validate_dimension_size(n_used, ierr, arg_pos=6_int32)
        call validate_in_range_real(kernel_sigma, ierr, arg_pos=8_int32, min=0.0_real64)
        call validate_in_range_real(kernel_cutoff, ierr, arg_pos=9_int32, min=0.0_real64)
        call validate_all_in_range_real(x_ref, n_total, ierr, arg_pos=3_int32)
        call validate_all_in_range_real(y_ref, n_total, ierr, arg_pos=4_int32)
        call validate_all_in_range_int(indices_used, n_used, ierr, arg_pos=5_int32, min=1_int32, max=n_total)
        call validate_all_in_range_real(x_query, n_target, ierr, arg_pos=7_int32)
        if (is_err(ierr)) return
#endif

        call loess_smooth_2d_impl(&
            n_total = n_total,&
            n_target = n_target,&
            x_ref = x_ref,&
            y_ref = y_ref,&
            indices_used = indices_used,&
            n_used = n_used,&
            x_query = x_query,&
            kernel_sigma = kernel_sigma,&
            kernel_cutoff = kernel_cutoff,&
            y_out = y_out&
        )
    end subroutine loess_smooth_2d

    !> summary: Validates its inputs, prepares what [[f42_stats_impl(module):compute_edf_impl]] needs, then calls it. The entry point to reach for first; see [[f42_stats(module):compute_edf_expert]] to prepare it yourself.
    !| Returns the sorted unique values and the fraction of `values` at or below each.
    !| The fractions lie in (0, 1]. Values are compared exactly, so -0.0 and 0.0 are one value.
    pure subroutine compute_edf(&
            values,&
            n_values,&
            unique_values,&
            cdf_values,&
            n_unique,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values in the input array.
        real(real64), dimension(n_values), intent(in) :: values
            !! Array of observed data values (e.g., contributions or spikes).
        real(real64), dimension(n_values), intent(out) :: unique_values
            !! Sorted unique data values.
            !! The first `n_unique` elements will hold the results.
        real(real64), dimension(n_values), intent(out) :: cdf_values
            !! Corresponding cumulative frequencies between 0 and 1.
            !! The first `n_unique` elements will hold the results.
        integer(int32), intent(out) :: n_unique
            !! Number of unique values found (actual size of output arrays)
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.
        integer(int32), dimension(:), allocatable :: values_perm

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=2_int32)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        if (is_err(ierr)) return
#endif

        M_ALLOCATE(values_perm(n_values))
        call init_perm(values_perm)
        call sort_array_heapsort(values, values_perm)

        call compute_edf_impl(&
            values = values,&
            n_values = n_values,&
            values_perm = values_perm,&
            unique_values = unique_values,&
            cdf_values = cdf_values,&
            n_unique = n_unique&
        )
    end subroutine compute_edf

    !> summary: Validates its inputs, then calls [[f42_stats_impl(module):compute_edf_impl]] with what you supply. The expert entry point: it allocates nothing and prepares nothing; [[f42_stats(module):compute_edf]] does both.
    !| Returns the sorted unique values and the fraction of `values` at or below each.
    !| The fractions lie in (0, 1]. Values are compared exactly, so -0.0 and 0.0 are one value.
    pure subroutine compute_edf_expert(&
            values,&
            n_values,&
            values_perm,&
            unique_values,&
            cdf_values,&
            n_unique,&
            ierr&
        )
        integer(int32), intent(in) :: n_values
            !! Number of values in the input array.
        real(real64), dimension(n_values), intent(in) :: values
            !! Array of observed data values (e.g., contributions or spikes).
        integer(int32), dimension(n_values), intent(in) :: values_perm
            !! Permutation of `values` in ascending order. The allocating entry point builds
            !! and heapsorts it for you; the expert one takes whatever order you supply.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_values`.
        real(real64), dimension(n_values), intent(out) :: unique_values
            !! Sorted unique data values.
            !! The first `n_unique` elements will hold the results.
        real(real64), dimension(n_values), intent(out) :: cdf_values
            !! Corresponding cumulative frequencies between 0 and 1.
            !! The first `n_unique` elements will hold the results.
        integer(int32), intent(out) :: n_unique
            !! Number of unique values found (actual size of output arrays)
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_values, ierr, arg_pos=2_int32)
        call validate_all_in_range_real(values, n_values, ierr, arg_pos=1_int32)
        call validate_all_in_range_int(values_perm, n_values, ierr, arg_pos=3_int32, min=1_int32, max=n_values)
        if (is_err(ierr)) return
#endif

        call compute_edf_impl(&
            values = values,&
            n_values = n_values,&
            values_perm = values_perm,&
            unique_values = unique_values,&
            cdf_values = cdf_values,&
            n_unique = n_unique&
        )
    end subroutine compute_edf_expert

    !> summary: Validates its inputs, prepares what [[f42_stats_impl(module):calc_quantile_impl]] needs, then calls it. The entry point to reach for first; see [[f42_stats(module):calc_quantile_expert]] to prepare it yourself.
    !| Uses linear interpolation between adjacent values.
    pure subroutine calc_quantile(&
            array,&
            n_array,&
            level,&
            value,&
            n_considered,&
            ierr&
        )
        integer(int32), intent(in) :: n_array
            !! number of elements in `array`
        real(real64), dimension(n_array), intent(in) :: array
            !! input array
        real(real64), intent(in) :: level
            !! quantile level as a fraction in [0,1] (e.g. 0.95 for the 95th percentile)
            !! The minimum valid value is `0.0_real64`.
            !! The maximum valid value is `1.0_real64`.
        real(real64), intent(out) :: value
            !! the quantile: the value a fraction `level` of the considered entries lies at or below
        integer(int32), intent(in), optional :: n_considered
            !! How many leading entries of `array_perm` the quantile is taken over, for a
            !! quantile of a subset -- the trailing entries are ignored rather than sliced
            !! off, so the permutation stays the shape the sort produced. Zero, the default,
            !! considers all `n_array` of them.
            !! The default value is `0_int32`.
            !! The minimum valid value is `0_int32`.
            !! The maximum valid value is `n_array`.
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.
        integer(int32), dimension(:), allocatable :: array_perm

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_array, ierr, arg_pos=2_int32)
        call validate_in_range_real(level, ierr, arg_pos=3_int32, min=0.0_real64, max=1.0_real64)
        call validate_in_range_int(n_considered, ierr, arg_pos=5_int32, min=0_int32, max=n_array)
        call validate_all_in_range_real(array, n_array, ierr, arg_pos=1_int32)
        if (is_err(ierr)) return
#endif

        M_ALLOCATE(array_perm(n_array))
        call init_perm(array_perm)
        call sort_array_heapsort(array, array_perm)

        call calc_quantile_impl(&
            array = array,&
            n_array = n_array,&
            array_perm = array_perm,&
            level = level,&
            value = value,&
            n_considered = n_considered&
        )
    end subroutine calc_quantile

    !> summary: Validates its inputs, then calls [[f42_stats_impl(module):calc_quantile_impl]] with what you supply. The expert entry point: it allocates nothing and prepares nothing; [[f42_stats(module):calc_quantile]] does both.
    !| Uses linear interpolation between adjacent values.
    pure subroutine calc_quantile_expert(&
            array,&
            n_array,&
            array_perm,&
            level,&
            value,&
            n_considered,&
            ierr&
        )
        integer(int32), intent(in) :: n_array
            !! number of elements in `array`
        real(real64), dimension(n_array), intent(in) :: array
            !! input array
        integer(int32), dimension(n_array), intent(in) :: array_perm
            !! Permutation of `array` in ascending order. The allocating entry point builds and
            !! heapsorts it for you; the expert one takes whatever order you supply.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_array`.
        real(real64), intent(in) :: level
            !! quantile level as a fraction in [0,1] (e.g. 0.95 for the 95th percentile)
            !! The minimum valid value is `0.0_real64`.
            !! The maximum valid value is `1.0_real64`.
        real(real64), intent(out) :: value
            !! the quantile: the value a fraction `level` of the considered entries lies at or below
        integer(int32), intent(in), optional :: n_considered
            !! How many leading entries of `array_perm` the quantile is taken over, for a
            !! quantile of a subset -- the trailing entries are ignored rather than sliced
            !! off, so the permutation stays the shape the sort produced. Zero, the default,
            !! considers all `n_array` of them.
            !! The default value is `0_int32`.
            !! The minimum valid value is `0_int32`.
            !! The maximum valid value is `n_array`.
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_array, ierr, arg_pos=2_int32)
        call validate_in_range_real(level, ierr, arg_pos=4_int32, min=0.0_real64, max=1.0_real64)
        call validate_in_range_int(n_considered, ierr, arg_pos=6_int32, min=0_int32, max=n_array)
        call validate_all_in_range_real(array, n_array, ierr, arg_pos=1_int32)
        call validate_all_in_range_int(array_perm, n_array, ierr, arg_pos=3_int32, min=1_int32, max=n_array)
        if (is_err(ierr)) return
#endif

        call calc_quantile_impl(&
            array = array,&
            n_array = n_array,&
            array_perm = array_perm,&
            level = level,&
            value = value,&
            n_considered = n_considered&
        )
    end subroutine calc_quantile_expert

    !> summary: Validates its inputs, prepares what [[f42_stats_impl(module):compute_scaled_distance_tail_probability_impl]] needs, then calls it. The entry point to reach for first; see [[f42_stats(module):compute_scaled_distance_tail_probability_expert]] to prepare it yourself.
    !| This is NOT a null-hypothesis-testing p-value: each distance is compared against the
    !| observed distribution it was drawn from, not an independently generated null distribution.
    !| It instead measures how extreme an observed distance is relative to all observed distances.
    !|
    !| Implements:
    !| T(d) = ( #{di in D | di >= d} + c ) / ( |D| + c )
    !|
    !| Because distances are non-negative, a one-sided upper-tail probability is used.
    !|
    !| Assumptions / preconditions:
    !| - sorted_rdi(1:n_genes) contains the empirical distribution D, in any order.
    !| - If invalid RDIs exist (negative), they should already be mapped to 0 in the distribution
    pure subroutine compute_scaled_distance_tail_probability(&
            n_genes,&
            rdi,&
            sorted_rdi,&
            tail_probability,&
            c_const,&
            ierr&
        )
        integer(int32), intent(in) :: n_genes
            !! Number of genes being processed.
        real(real64), dimension(n_genes), intent(in) :: rdi
            !! The distances d to score, one per gene. A negative one is taken as invalid and gets 1.
        real(real64), dimension(n_genes), intent(in) :: sorted_rdi
            !! The empirical distribution D, with non-negative values, in any order: the plain entry
            !! point sorts a permutation of it, the expert one takes `sorted_rdi_perm`.
        real(real64), dimension(n_genes), intent(out) :: tail_probability
            !! Output array to store the computed upper-tail probability for each gene.
        real(real64), intent(in) :: c_const
            !! The pseudo-count c, added to the count and to |D|; typically 1. Zero gives the plain
            !! fraction of D at or above d.
            !! The minimum valid value is `0.0_real64`.
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.
        integer(int32), dimension(:), allocatable :: sorted_rdi_perm

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_genes, ierr, arg_pos=1_int32)
        call validate_in_range_real(c_const, ierr, arg_pos=5_int32, min=0.0_real64)
        call validate_all_in_range_real(rdi, n_genes, ierr, arg_pos=2_int32)
        call validate_all_in_range_real(sorted_rdi, n_genes, ierr, arg_pos=3_int32)
        if (is_err(ierr)) return
#endif

        M_ALLOCATE(sorted_rdi_perm(n_genes))
        call init_perm(sorted_rdi_perm)
        call sort_array_heapsort(sorted_rdi, sorted_rdi_perm)

        call compute_scaled_distance_tail_probability_impl(&
            n_genes = n_genes,&
            rdi = rdi,&
            sorted_rdi = sorted_rdi,&
            sorted_rdi_perm = sorted_rdi_perm,&
            tail_probability = tail_probability,&
            c_const = c_const&
        )
    end subroutine compute_scaled_distance_tail_probability

    !> summary: Validates its inputs, then calls [[f42_stats_impl(module):compute_scaled_distance_tail_probability_impl]] with what you supply. The expert entry point: it allocates nothing and prepares nothing; [[f42_stats(module):compute_scaled_distance_tail_probability]] does both.
    !| This is NOT a null-hypothesis-testing p-value: each distance is compared against the
    !| observed distribution it was drawn from, not an independently generated null distribution.
    !| It instead measures how extreme an observed distance is relative to all observed distances.
    !|
    !| Implements:
    !| T(d) = ( #{di in D | di >= d} + c ) / ( |D| + c )
    !|
    !| Because distances are non-negative, a one-sided upper-tail probability is used.
    !|
    !| Assumptions / preconditions:
    !| - sorted_rdi(1:n_genes) contains the empirical distribution D, in any order.
    !| - If invalid RDIs exist (negative), they should already be mapped to 0 in the distribution
    pure subroutine compute_scaled_distance_tail_probability_expert(&
            n_genes,&
            rdi,&
            sorted_rdi,&
            sorted_rdi_perm,&
            tail_probability,&
            c_const,&
            ierr&
        )
        integer(int32), intent(in) :: n_genes
            !! Number of genes being processed.
        real(real64), dimension(n_genes), intent(in) :: rdi
            !! The distances d to score, one per gene. A negative one is taken as invalid and gets 1.
        real(real64), dimension(n_genes), intent(in) :: sorted_rdi
            !! The empirical distribution D, with non-negative values, in any order: the plain entry
            !! point sorts a permutation of it, the expert one takes `sorted_rdi_perm`.
        integer(int32), dimension(n_genes), intent(in) :: sorted_rdi_perm
            !! Permutation of `sorted_rdi` in ascending order. The allocating entry point builds
            !! and heapsorts it for you; the expert one takes whatever order you supply.
            !! The minimum valid value is `1_int32`.
            !! The maximum valid value is `n_genes`.
        real(real64), dimension(n_genes), intent(out) :: tail_probability
            !! Output array to store the computed upper-tail probability for each gene.
        real(real64), intent(in) :: c_const
            !! The pseudo-count c, added to the count and to |D|; typically 1. Zero gives the plain
            !! fraction of D at or above d.
            !! The minimum valid value is `0.0_real64`.
        integer(int32), intent(out) :: ierr
            !! Error code; zero on success, non-zero on failure.

        call set_ok(ierr)
#ifndef NO_INPUT_VALIDATION
        call validate_dimension_size(n_genes, ierr, arg_pos=1_int32)
        call validate_in_range_real(c_const, ierr, arg_pos=6_int32, min=0.0_real64)
        call validate_all_in_range_real(rdi, n_genes, ierr, arg_pos=2_int32)
        call validate_all_in_range_real(sorted_rdi, n_genes, ierr, arg_pos=3_int32)
        call validate_all_in_range_int(sorted_rdi_perm, n_genes, ierr, arg_pos=4_int32, min=1_int32, max=n_genes)
        if (is_err(ierr)) return
#endif

        call compute_scaled_distance_tail_probability_impl(&
            n_genes = n_genes,&
            rdi = rdi,&
            sorted_rdi = sorted_rdi,&
            sorted_rdi_perm = sorted_rdi_perm,&
            tail_probability = tail_probability,&
            c_const = c_const&
        )
    end subroutine compute_scaled_distance_tail_probability_expert

end module f42_stats

! filepath: test/run_tests.f90
program main
    use, intrinsic :: iso_fortran_env, only: int32
    use test_suite
    use mod_test_compute_edf, only: get_all_tests_compute_edf
    use mod_test_quantile, only: get_all_tests_quantile
    use mod_test_bst, only: get_all_tests_bst
    use mod_test_kd_tree, only: get_all_tests_kd_tree
    use mod_test_sorting, only: get_all_tests_sorting
    use mod_test_asserts, only: get_all_tests_asserts
    use mod_test_get_outliers, only: get_all_tests_get_outliers
    use mod_test_loess_smoothing, only: get_all_tests_loess_smoothing
    use mod_test_tox_normalization, only: get_all_tests_tox_normalization
    use mod_test_tox_euclidean_distance, only: get_all_tests_tox_euclidean_distance
    use mod_test_tox_relative_axis_plane_tools, only: get_all_tests_tox_relative_axis_plane_tools
    use mod_test_tox_tissue_versatility, only: get_all_tests_tox_tissue_versatility
    use mod_test_tox_data, only: get_all_tests_tox_data
    use mod_test_tox_shift_vectors, only: get_all_tests_tox_shift_vectors
    use mod_test_tox_gene_centroids, only: get_all_tests_tox_gene_centroids
    use mod_test_conversions, only: get_all_tests_conversions
    use mod_test_arrays, only: get_all_tests_arrays
    use mod_test_tox_paralog_analysis, only: get_all_tests_tox_paralog_analysis
    use mod_test_tox_trajectory_contribution_analysis, only: get_all_tests_tox_trajectory_contribution_analysis
    use mod_test_tox_trajectory_normalization, only: get_all_tests_tox_trajectory_normalization
    use mod_test_tox_clustering, only: get_all_tests_tox_clustering
    use mod_test_data_integration, only: get_all_tests_data_integration
    use mod_test_binary_search, only: get_all_tests_binary_search
    use mod_test_stc, only: get_all_tests_stc
    use mod_test_tail_probability, only: get_all_tests_tail_probability
    use mod_test_f42_bit_masks, only: get_all_tests_f42_bit_masks
    use mod_test_f42_reductions, only: get_all_tests_f42_reductions
    use mod_test_tox_data_tools, only: get_all_tests_tox_data_tools
    use mod_test_tox_data_accessors, only: get_all_tests_tox_data_accessors
    use mod_test_tox_data_read_write, only: get_all_tests_tox_data_read_write
    use mod_test_f42_array_checks, only: get_all_tests_f42_array_checks
    use mod_test_sorted_stats, only: get_all_tests_sorted_stats
    use mod_test_random_gsl, only: get_all_tests_random_gsl
    use mod_test_tox_data_integration_js_comp_test_binning, only: get_all_tests_tox_data_integration_js_comp_test_binning
    use mod_test_tox_data_integration_js_comp_test_fixed_k_search, only: &
        get_all_tests_tox_data_integration_js_comp_test_fixed_k_search
    use mod_test_tox_data_integration_js_comp_test_adaptive_search, only: &
        get_all_tests_tox_data_integration_js_comp_test_adaptive_search
    use mod_test_tox_data_integration_js_comp_test_run, only: get_all_tests_tox_data_integration_js_comp_test_run
    use mod_test_data_integration_js_comp_test_permutation_common, only: get_all_tests_js_comp_test_permutation_common
    use mod_test_data_integration_js_comp_test_permutation_fixed_k, only: get_all_tests_js_comp_test_permutation_fixed_k
    use mod_test_data_integration_js_comp_test_permutation_adaptive, only: &
        get_all_tests_js_comp_test_permutation_adaptive
    implicit none

    integer :: nargs
    character(len=128) :: requested_suite
    character(len=512) :: test_list

    call initialize_suites()
    call add_suite("bst", get_all_tests_bst)
    call add_suite("compute_edf", get_all_tests_compute_edf)
    call add_suite("quantile", get_all_tests_quantile)
    call add_suite("kd_tree", get_all_tests_kd_tree)
    call add_suite("sorting", get_all_tests_sorting)
    call add_suite("asserts", get_all_tests_asserts)
    call add_suite("get_outliers", get_all_tests_get_outliers)
    call add_suite("loess_smoothing", get_all_tests_loess_smoothing)
    call add_suite("tox_normalization", get_all_tests_tox_normalization)
    call add_suite("tox_euclidean_distance", get_all_tests_tox_euclidean_distance)
    call add_suite("tox_relative_axis_plane_tools", get_all_tests_tox_relative_axis_plane_tools)
    call add_suite("tox_tissue_versatility", get_all_tests_tox_tissue_versatility)
    call add_suite("tox_data", get_all_tests_tox_data)
    call add_suite("tox_shift_vectors", get_all_tests_tox_shift_vectors)
    call add_suite("arrays", get_all_tests_arrays)
    call add_suite("tox_gene_centroids", get_all_tests_tox_gene_centroids)
    call add_suite("tox_paralog_analysis", get_all_tests_tox_paralog_analysis)
    call add_suite("tox_trajectory_contribution_analysis", get_all_tests_tox_trajectory_contribution_analysis)
    call add_suite("tox_trajectory_normalization", get_all_tests_tox_trajectory_normalization)
    call add_suite("conversions", get_all_tests_conversions)
    call add_suite("tox_clustering", get_all_tests_tox_clustering)
    call add_suite("data_integration", get_all_tests_data_integration)
    call add_suite("binary_search", get_all_tests_binary_search)
    call add_suite("sorted_stats", get_all_tests_sorted_stats)
    call add_suite("shatter_cluster_data", get_all_tests_stc)
    call add_suite("tail_probability", get_all_tests_tail_probability)
    call add_suite("f42_bit_masks", get_all_tests_f42_bit_masks)
    call add_suite("f42_reductions", get_all_tests_f42_reductions)
    call add_suite("tox_data_tools", get_all_tests_tox_data_tools)
    call add_suite("tox_data_accessors", get_all_tests_tox_data_accessors)
    call add_suite("tox_data_read_write", get_all_tests_tox_data_read_write)
    call add_suite("f42_array_checks", get_all_tests_f42_array_checks)
    call add_suite("random_gsl", get_all_tests_random_gsl)
    call add_suite("tox_data_integration_js_comp_test_binning", get_all_tests_tox_data_integration_js_comp_test_binning)
    call add_suite("tox_data_integration_js_comp_test_fixed_k_search", &
                   get_all_tests_tox_data_integration_js_comp_test_fixed_k_search)
    call add_suite("tox_data_integration_js_comp_test_adaptive_search", &
                   get_all_tests_tox_data_integration_js_comp_test_adaptive_search)
    call add_suite("tox_data_integration_js_comp_test_run", get_all_tests_tox_data_integration_js_comp_test_run)
    call add_suite("data_integration_js_comp_test_permutation_common", get_all_tests_js_comp_test_permutation_common)
    call add_suite("data_integration_js_comp_test_permutation_fixed_k", get_all_tests_js_comp_test_permutation_fixed_k)
    call add_suite("data_integration_js_comp_test_permutation_adaptive", get_all_tests_js_comp_test_permutation_adaptive)

    nargs = command_argument_count()

    select case (nargs)
    case (0)
        call run_all_suites()
    case (1)
        call get_command_argument(1, requested_suite)
        call run_suite_all(trim(requested_suite))
    case (2)
        call get_command_argument(1, requested_suite)
        call get_command_argument(2, test_list)
        call run_suite_named(trim(requested_suite), trim(test_list))
    case default
        print *, "Too many arguments."
        call print_usage()
        stop 1
    end select

    call report_and_exit()

contains
    !> Print usage information.
    subroutine print_usage()
        integer :: i

        print *, "Usage:"
        print *, "  run_tests"
        print *, "  run_tests <suite>"
        print *, "  run_tests <suite> <test1,test2,...>"
        print *, ""
        print *, "Available test suites:"
        do i = 1, size(available_suites)
            print *, "  ", trim(available_suites(i)%name)
        end do
    end subroutine print_usage

end program main
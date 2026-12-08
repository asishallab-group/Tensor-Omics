!> Unit test suite for kd_tree module.
module mod_test_kd_tree
    use f42_kd_tree
    use f42_kd_tree_impl, only: KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH
    use f42_utils_impl
    use tox_errors
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
                                             ieee_negative_inf
    use test_suite, only: test_case
    implicit none
    public

    !> The query point of the shared line fixture's tests below: x=5, which is point index 6.
    real(real64), parameter :: QUERY_AT_X5(2) = [5.0d0, 0.0d0]

contains

    !> Get array of all available tests.
    function get_all_tests_kd_tree() result(all_tests)
        type(test_case), allocatable :: all_tests(:)
        allocate (all_tests(41))

        all_tests(1) = test_case("test_kd_2d_cartesian", test_kd_2d_cartesian)
        all_tests(2) = test_case("test_kd_3d_spherical", test_kd_3d_spherical)
        all_tests(3) = test_case("test_kd_empty_array", test_kd_empty_array)
        all_tests(4) = test_case("test_kd_single_point", test_kd_single_point)
        all_tests(5) = test_case("test_kd_identical_points", test_kd_identical_points)
        all_tests(6) = test_case("test_kd_unit_vectors", test_kd_unit_vectors)
        all_tests(7) = test_case("test_kd_high_dim_low_points", test_kd_high_dim_low_points)
        all_tests(8) = test_case("test_kd_1d_sorted", test_kd_1d_sorted)
        all_tests(9) = test_case("test_kd_2d_minimal", test_kd_2d_minimal)
        all_tests(10) = test_case("test_kd_1d_minimal", test_kd_1d_minimal)
        all_tests(11) = test_case("test_kd_3d_large", test_kd_3d_large)
        all_tests(12) = test_case("test_kd_5d_medium", test_kd_5d_medium)
        all_tests(13) = test_case("test_kd_knn_query_basic", test_kd_knn_query_basic)
        all_tests(14) = test_case("test_kd_knn_query_k_equals_n", test_kd_knn_query_k_equals_n)
        all_tests(15) = test_case("test_kd_knn_query_invalid_k", test_kd_knn_query_invalid_k)
        all_tests(16) = test_case("test_kd_range_query_mask_basic", test_kd_range_query_mask_basic)
        all_tests(17) = test_case("test_kd_range_query_mask_negative_radius", test_kd_range_query_mask_negative_radius)
        all_tests(18) = test_case("test_kd_range_query_list_basic", test_kd_range_query_list_basic)
        all_tests(19) = test_case("test_kd_range_query_list_negative_radius", test_kd_range_query_list_negative_radius)
        all_tests(20) = test_case("test_kd_range_query_count_basic", test_kd_range_query_count_basic)
        all_tests(21) = test_case("test_kd_range_query_count_matches_list", test_kd_range_query_count_matches_list)
        all_tests(22) = test_case("test_kd_adversarial_duplicates_large", test_kd_adversarial_duplicates_large)
        all_tests(23) = test_case("test_vicinity_vectors_basic_2d", test_vicinity_vectors_basic_2d)
        all_tests(24) = test_case("test_vicinity_vectors_expert_matches_plain", test_vicinity_vectors_expert_matches_plain)
        all_tests(25) = test_case("test_vicinity_vectors_zero_radius_duplicates", test_vicinity_vectors_zero_radius_duplicates)
        all_tests(26) = test_case("test_vicinity_vectors_boundary_inclusive", test_vicinity_vectors_boundary_inclusive)
        all_tests(27) = test_case("test_vicinity_vectors_rounded_boundary", test_vicinity_vectors_rounded_boundary)
        all_tests(28) = test_case("test_vicinity_vectors_no_matches", test_vicinity_vectors_no_matches)
        all_tests(29) = test_case("test_vicinity_vectors_all_matches", test_vicinity_vectors_all_matches)
        all_tests(30) = test_case("test_vicinity_vectors_single_point", test_vicinity_vectors_single_point)
        all_tests(31) = test_case("test_vicinity_vectors_large_1d_bruteforce", test_vicinity_vectors_large_1d_bruteforce)
        all_tests(32) = test_case("test_vicinity_vectors_negative_radius", test_vicinity_vectors_negative_radius)
        all_tests(33) = test_case("test_vicinity_vectors_nonfinite_radius", test_vicinity_vectors_nonfinite_radius)
        all_tests(34) = test_case("test_vicinity_vectors_nonfinite_query_point", test_vicinity_vectors_nonfinite_query_point)
        all_tests(35) = test_case("test_vicinity_vectors_nonfinite_points", test_vicinity_vectors_nonfinite_points)
        all_tests(36) = test_case("test_vicinity_vectors_dimension_order_low", test_vicinity_vectors_dimension_order_low)
        all_tests(37) = test_case("test_vicinity_vectors_dimension_order_high", test_vicinity_vectors_dimension_order_high)
        all_tests(38) = test_case("test_vicinity_vectors_kd_index_low", test_vicinity_vectors_kd_index_low)
        all_tests(39) = test_case("test_vicinity_vectors_kd_index_high", test_vicinity_vectors_kd_index_high)
        all_tests(40) = test_case("test_vicinity_vectors_zero_points", test_vicinity_vectors_zero_points)
        all_tests(41) = test_case("test_vicinity_vectors_zero_dimensions", test_vicinity_vectors_zero_dimensions)
    end function get_all_tests_kd_tree

    !> Test 2D Cartesian KD-Tree.
    subroutine test_kd_2d_cartesian()
        integer(int32), parameter :: d = 2, n = 6
        real(real64) :: X(d, n) = reshape([1.0d0, 2.0d0, 2.0d0, 3.0d0, 3.0d0, 1.0d0, &
                                           4.0d0, 0.0d0, 0.0d0, 4.0d0, 5.0d0, 2.0d0], [d, n])
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(kd_ix, n, "2D Cartesian KD-Tree")

        ! the allocating entry point owns the four work arrays and must agree
        block
            integer(int32) :: own_ix(n)
            call build_kd_index(X, d, n, own_ix, dim_order, ierr)
            call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error (allocating)')
            call assert_true(all(own_ix == kd_ix), "Allocating build_kd_index returned a different order")
        end block
    end subroutine test_kd_2d_cartesian

    !> Test 3D Spherical KD-Tree.
    subroutine test_kd_3d_spherical()
        integer(int32), parameter :: d = 3, n = 8
        real(real64) :: V(d, n)
        integer(int32) :: sphere_ix(n), dim_order(d) = [1, 2, 3]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call random_unit_vectors(V, d, n)
        call build_kd_index_expert(V, d, n, sphere_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')
        call assert_permutation(sphere_ix, n, "3D Spherical KD-Tree")
    end subroutine test_kd_3d_spherical

    !> Test KD-Tree with empty array.
    subroutine test_kd_empty_array()
        integer(int32), parameter :: d = 2, n = 0
        real(real64) :: X(d, n)
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        ! This should return ERR_EMPTY_INPUT
        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(ierr, create_err_code(ERR_EMPTY_INPUT, arg_pos=3_int32), 'Expected error, but did''nt get one')

        call assert_true(.true., "KD-Tree empty array handling")
    end subroutine test_kd_empty_array

    !> Test KD-Tree with single point.
    subroutine test_kd_single_point()
        integer(int32), parameter :: d = 2, n = 1
        real(real64) :: X(d, n) = reshape([1.0d0, 2.0d0], [d, n])
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_equal_int(kd_ix(1), 1, "KD-Tree single point index incorrect")
    end subroutine test_kd_single_point

    !> Test KD-Tree with identical points.
    subroutine test_kd_identical_points()
        integer(int32), parameter :: d = 3, n = 5
        real(real64) :: X(d, n) = 1.0d0
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2, 3]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(kd_ix, n, "KD-Tree identical points")
    end subroutine test_kd_identical_points

    !> Test KD-Tree with unit vectors.
    subroutine test_kd_unit_vectors()
        integer(int32), parameter :: d = 4, n = 4
        real(real64) :: V(d, n) = 0.0d0
        integer(int32) :: sphere_ix(n), dim_order(d) = [1, 2, 3, 4]
        integer(int32) :: work(n), perm(n)
        real(real64) :: subarray(n)
        integer(int32) :: i, ierr
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        do i = 1, d
            V(i, i) = 1.0d0
        end do

        call build_kd_index_expert(V, d, n, sphere_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(sphere_ix, n, "KD-Tree unit vectors")
    end subroutine test_kd_unit_vectors

    !> Test KD-Tree with high dimension and few points.
    subroutine test_kd_high_dim_low_points()
        integer(int32), parameter :: d = 10, n = 3
        real(real64) :: X(d, n)
        integer :: i
        integer(int32) :: kd_ix(n), dim_order(d) = [(i, i=1, d)]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        call set_ok(ierr)

        call random_matrix(X, d, n)
        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')
        call assert_permutation(kd_ix, n, "KD-Tree high dimension low points")
    end subroutine test_kd_high_dim_low_points

    !> Test 1D sorted KD-Tree.
    subroutine test_kd_1d_sorted()
        integer(int32), parameter :: d = 1, n = 10
        real(real64) :: X(d, n)
        integer(int32) :: kd_ix(n), dim_order(d) = [1]
        integer(int32) :: work(n), perm(n)
        real(real64) :: subarray(n)
        integer(int32) :: i, ierr
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        do i = 1, n
            X(1, i) = i
        end do

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(kd_ix, n, "1D sorted KD-Tree")
    end subroutine test_kd_1d_sorted

    !> Test 2D minimal KD-Tree.
    subroutine test_kd_2d_minimal()
        integer(int32), parameter :: d = 2, n = 2
        real(real64) :: X(d, n) = reshape([1.0d0, 2.0d0, 2.0d0, 1.0d0], [d, n])
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(kd_ix, n, "2D minimal KD-Tree")
    end subroutine test_kd_2d_minimal

    !> Test 1D minimal KD-Tree.
    subroutine test_kd_1d_minimal()
        integer(int32), parameter :: d = 1, n = 2
        real(real64) :: X(d, n) = reshape([1.0d0, 2.0d0], [d, n])
        integer(int32) :: kd_ix(n), dim_order(d) = [1]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(kd_ix, n, "1D minimal KD-Tree")
    end subroutine test_kd_1d_minimal

    !> Test 3D large KD-Tree.
    subroutine test_kd_3d_large()
        integer(int32), parameter :: d = 3, n = 100
        real(real64) :: X(d, n)
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2, 3]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call random_matrix(X, d, n)
        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        call assert_permutation(kd_ix, n, "3D large KD-Tree")
    end subroutine test_kd_3d_large

    !> Test 5D medium KD-Tree.
    subroutine test_kd_5d_medium()
        integer(int32), parameter :: d = 5, n = 10
        real(real64) :: X(d, n)
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2, 3, 4, 5]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        call set_ok(ierr)

        call random_matrix(X, d, n)
        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')
        call assert_permutation(kd_ix, n, "5D medium KD-Tree")
    end subroutine test_kd_5d_medium

    ! --- kd_knn_query / kd_range_query_mask / kd_range_query_list / kd_range_query_count ----
    !
    ! Shared fixture for these tests: D=2, N=11 points on a line, (0,0),(1,0),...,(10,0), so
    ! point i (1-indexed) has x=i-1. Distances and radius memberships are then trivial to
    ! hand-verify.

    !> Build the shared 11-point line fixture and its k-d tree.
    subroutine build_line_fixture(vectors, kd_indices, dim_order)
        real(real64), intent(out) :: vectors(2, 11)
        integer(int32), intent(out) :: kd_indices(11)
        integer(int32), intent(out) :: dim_order(2)
        integer(int32) :: i, ierr

        do i = 1, 11
            vectors(1, i) = real(i - 1, real64)
            vectors(2, i) = 0.0d0
        end do
        dim_order = [1, 2]

        call build_kd_index(vectors, 2_int32, 11_int32, kd_indices, dim_order, ierr)
        if (.not. is_ok(ierr)) then
            write (*, *) 'build_line_fixture: build_kd_index failed: ', ierr
            error stop
        end if
    end subroutine build_line_fixture

    !> Query at x=5 (point index 6), k=3: nearest are x=4,5,6 (indices 5,6,7), distances 1,0,1.
    subroutine test_kd_knn_query_basic()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbors(3), ierr
        real(real64)   :: distances(3)
        logical(c_bool)        :: found(11)
        integer(int32) :: i

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_knn_query(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                QUERY_AT_X5, 3_int32, neighbors, distances, ierr)
        call assert_true(is_ok(ierr), "kd_knn_query should succeed")

        found = .false.
        do i = 1, 3
            found(neighbors(i)) = .true.
        end do
        call assert_true(found(5) .and. found(6) .and. found(7), &
                         "kd_knn_query: nearest 3 to x=5 should be indices {5,6,7}")
        call assert_equal_real(minval(distances), 0.0d0, 1.0d-9, "kd_knn_query: closest neighbor is exact match")
        call assert_equal_real(maxval(distances), 1.0d0, 1.0d-9, "kd_knn_query: farthest of the 3 is at distance 1")
    end subroutine test_kd_knn_query_basic

    !> k=n_points must return every point exactly once.
    subroutine test_kd_knn_query_k_equals_n()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbors(11), ierr
        real(real64)   :: distances(11)

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_knn_query(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                QUERY_AT_X5, 11_int32, neighbors, distances, ierr)
        call assert_true(is_ok(ierr), "kd_knn_query with k=n_points should succeed")
        call assert_permutation(neighbors, 11_int32, "kd_knn_query with k=n_points covers every point once")
    end subroutine test_kd_knn_query_k_equals_n

    !> k=0 and k>n_points must both be rejected by validation.
    subroutine test_kd_knn_query_invalid_k()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbors(11), ierr
        real(real64)   :: distances(11)

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_knn_query(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                QUERY_AT_X5, 0_int32, neighbors(1:0), distances(1:0), ierr)
        call assert_true(is_err(ierr), "kd_knn_query should reject k_neighbors=0")

        call kd_knn_query(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                QUERY_AT_X5, 12_int32, neighbors, distances, ierr)
        call assert_true(is_err(ierr), "kd_knn_query should reject k_neighbors > n_points")
    end subroutine test_kd_knn_query_invalid_k

    !> Query at x=5, radius=1.5: matches x=4,5,6 (indices 5,6,7), nothing else.
    subroutine test_kd_range_query_mask_basic()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        logical(c_bool)        :: in_radius_mask(11), expected(11)
        integer(int32) :: ierr

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_range_query_mask(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                       QUERY_AT_X5, 1.5d0, in_radius_mask, ierr)
        call assert_true(is_ok(ierr), "kd_range_query_mask should succeed")

        expected = .false.
        expected(5:7) = .true.
        call assert_equal_array_logical(in_radius_mask, expected, 11_int32, "kd_range_query_mask at x=5, radius=1.5")
    end subroutine test_kd_range_query_mask_basic

    !> A negative radius must be rejected by validation.
    subroutine test_kd_range_query_mask_negative_radius()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        logical(c_bool)        :: in_radius_mask(11)
        integer(int32) :: ierr

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_range_query_mask(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                       QUERY_AT_X5, -1.0d0, in_radius_mask, ierr)
        call assert_true(is_err(ierr), "kd_range_query_mask should reject a negative radius")
    end subroutine test_kd_range_query_mask_negative_radius

    !> Same fixture/radius as the mask test: the compact list must name exactly {5,6,7}.
    subroutine test_kd_range_query_list_basic()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbors(11), n_found, ierr
        logical(c_bool)        :: found(11)
        integer(int32) :: i

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_range_query_list(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                       QUERY_AT_X5, 1.5d0, neighbors, n_found, ierr)
        call assert_true(is_ok(ierr), "kd_range_query_list should succeed")
        call assert_equal_int(n_found, 3, "kd_range_query_list: 3 points within radius 1.5 of x=5")

        found = .false.
        do i = 1, n_found
            found(neighbors(i)) = .true.
        end do
        call assert_true(found(5) .and. found(6) .and. found(7), &
                         "kd_range_query_list: found points should be exactly indices {5,6,7}")
    end subroutine test_kd_range_query_list_basic

    !> A negative radius must be rejected by validation.
    subroutine test_kd_range_query_list_negative_radius()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbors(11), n_found, ierr

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_range_query_list(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                       QUERY_AT_X5, -1.0d0, neighbors, n_found, ierr)
        call assert_true(is_err(ierr), "kd_range_query_list should reject a negative radius")
    end subroutine test_kd_range_query_list_negative_radius

    !> Same fixture/radius: the count-only form must agree with the mask/list forms (3).
    subroutine test_kd_range_query_count_basic()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbor_count, ierr

        call build_line_fixture(vectors, kd_indices, dim_order)

        call kd_range_query_count(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                        QUERY_AT_X5, 1.5d0, neighbor_count, ierr)
        call assert_true(is_ok(ierr), "kd_range_query_count should succeed")
        call assert_equal_int(neighbor_count, 3, "kd_range_query_count: 3 points within radius 1.5 of x=5")
    end subroutine test_kd_range_query_count_basic

    !> Cross-check: for a range of query points/radii, count must always equal list's n_found
    !| and the number of .true. entries in the mask -- the three query forms must agree.
    subroutine test_kd_range_query_count_matches_list()
        real(real64)   :: vectors(2, 11)
        integer(int32) :: kd_indices(11), dim_order(2)
        integer(int32) :: neighbors(11), n_found, neighbor_count, ierr
        logical(c_bool)        :: in_radius_mask(11)
        real(real64)   :: query_point(2)
        integer(int32) :: qi

        call build_line_fixture(vectors, kd_indices, dim_order)

        do qi = 0, 10
            query_point = [real(qi, real64), 0.0d0]

            call kd_range_query_list(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                           query_point, 2.5d0, neighbors, n_found, ierr)
            call assert_true(is_ok(ierr), "kd_range_query_list should succeed")

            call kd_range_query_count(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                            query_point, 2.5d0, neighbor_count, ierr)
            call assert_true(is_ok(ierr), "kd_range_query_count should succeed")

            call kd_range_query_mask(vectors, 2_int32, 11_int32, kd_indices, dim_order, &
                                           query_point, 2.5d0, in_radius_mask, ierr)
            call assert_true(is_ok(ierr), "kd_range_query_mask should succeed")

            call assert_equal_int(neighbor_count, n_found, "count must match list's n_found")
            call assert_equal_int(neighbor_count, count(in_radius_mask, kind=int32), "count must match mask's true count")
        end do
    end subroutine test_kd_range_query_count_matches_list

    !> Helper: Generate random unit vectors.
    subroutine random_unit_vectors(V, d, n)
        integer(int32), intent(in) :: d, n
        real(real64), intent(out) :: V(d, n)
        integer(int32) :: i
        real(real64) :: norm
        call random_seed()
        do i = 1, n
            call random_number(V(:, i))
            V(:, i) = V(:, i) - 0.5d0
            norm = sqrt(sum(V(:, i)**2))
            if (norm > 0) V(:, i) = V(:, i)/norm
        end do
    end subroutine random_unit_vectors

    !> Helper: Generate random matrix.
    subroutine random_matrix(X, d, n)
        integer(int32), intent(in) :: d, n
        real(real64), intent(out) :: X(d, n)
        integer(int32) :: j
        call random_seed()
        do j = 1, n
            call random_number(X(:, j))
        end do
    end subroutine random_matrix

    !> Helper: Convert integer to string.
    function str(i) result(s)
        integer(int32), intent(in) :: i
        character(len=32) :: s
        write (s, *) i
        s = adjustl(s)
    end function str

    !> Stresses median_select_by_dimension_helper's Hoare-partition-with-ties handling: a large
    !| (n=500), heavily-duplicated 3D point set (only 7 distinct values per axis, cycling), so
    !| every partition round leaves a "gap" of several pivot-equal elements the quickselect has
    !| to narrow through correctly rather than assume already placed. Verifies the tree stays a
    !| valid permutation and a 1-NN query still matches a brute-force reference.
    subroutine test_kd_adversarial_duplicates_large()
        integer(int32), parameter :: d = 3, n = 500
        real(real64) :: X(d, n)
        integer(int32) :: kd_ix(n), dim_order(d) = [1, 2, 3]
        integer(int32) :: work(n), perm(n), ierr
        real(real64) :: subarray(n)
        integer(int32) :: recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        integer(int32) :: i, j
        real(real64) :: query_point(d)
        integer(int32) :: neighbors(1)
        real(real64) :: distances(1)
        real(real64) :: brute_best, dist_sq

        call set_ok(ierr)

        do i = 1, n
            do j = 1, d
                X(j, i) = real(mod(i*j, 7), real64)
            end do
        end do

        call build_kd_index_expert(X, d, n, kd_ix, dim_order, work, subarray, perm, recursion_stack, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')
        call assert_permutation(kd_ix, n, "Adversarial duplicate-heavy KD-Tree")

        query_point = X(:, 1)
        call kd_knn_query(X, d, n, kd_ix, dim_order, query_point, 1_int32, neighbors, distances, ierr)
        call assert_equal_int(get_err_code(ierr), ERR_OK, 'Unexpected error')

        brute_best = huge(1.0_real64)
        do i = 1, n
            dist_sq = sum((X(:, i) - query_point)**2)
            if (dist_sq < brute_best) brute_best = dist_sq
        end do

        call assert_equal_real(distances(1), sqrt(brute_best), 1.0e-9_real64, "1-NN distance matches brute force")
    end subroutine test_kd_adversarial_duplicates_large

    subroutine test_vicinity_vectors_basic_2d()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 6_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: radius, tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points), expected_mask(n_points)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        points(:, 4) = [2.0_real64, 0.0_real64]
        points(:, 5) = [0.0_real64, 2.0_real64]
        points(:, 6) = [3.0_real64, 3.0_real64]

        query_point = [0.0_real64, 0.0_real64]
        radius = 1.0_real64
        dimension_order = [1_int32, 2_int32]
        expected_mask = [.true., .true., .true., .false., .false., .false.]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_basic_2d: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, radius, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_basic_2d: vicinity_vectors_alloc")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(all(vicinity_mask .eqv. expected_mask)), &
                         "test_vicinity_vectors_basic_2d: expected mask")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, radius, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_basic_2d: vicinity_vectors_count_alloc")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, 3_int32, &
                              "test_vicinity_vectors_basic_2d: expected count")

    end subroutine test_vicinity_vectors_basic_2d

    !> Test that the expert routines, given a dirty caller-owned stack, match the plain ones.
    subroutine test_vicinity_vectors_expert_matches_plain()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 5_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: radius, tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        integer(int32) :: tmp_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        integer(int32) :: plain_count, expert_count, ierr
        logical(c_bool) :: plain_mask(n_points), expert_mask(n_points)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        points(:, 4) = [1.0_real64, 1.0_real64]
        points(:, 5) = [3.0_real64, 3.0_real64]

        query_point = [0.5_real64, 0.5_real64]
        radius = 0.75_real64
        dimension_order = [2_int32, 1_int32]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_expert_matches_plain: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, radius, &
                              dimension_order, kd_indices, plain_mask, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_expert_matches_plain: plain mask")
        if (.not. is_ok(ierr)) return

        tmp_stack = -1_int32
        call vicinity_vectors_expert(query_point, points, n_dimensions, n_points, radius, &
                                     dimension_order, kd_indices, tmp_stack, expert_mask, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_expert_matches_plain: expert mask")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(all(expert_mask .eqv. plain_mask)), &
                         "test_vicinity_vectors_expert_matches_plain: masks agree")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, radius, &
                                    dimension_order, kd_indices, plain_count, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_expert_matches_plain: plain count")
        if (.not. is_ok(ierr)) return

        tmp_stack = -1_int32
        call vicinity_vectors_count_expert(query_point, points, n_dimensions, n_points, radius, &
                                           dimension_order, kd_indices, tmp_stack, expert_count, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_expert_matches_plain: expert count")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(expert_count, plain_count, &
                              "test_vicinity_vectors_expert_matches_plain: counts agree")
        call assert_equal_int(expert_count, count(expert_mask, kind=int32), &
                              "test_vicinity_vectors_expert_matches_plain: mask and count agree")

    end subroutine test_vicinity_vectors_expert_matches_plain

    !> Test zero-radius search with duplicate points.
    subroutine test_vicinity_vectors_zero_radius_duplicates()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 5_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points), expected_mask(n_points)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [0.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 0.0_real64]
        points(:, 4) = [1.0_real64, 0.0_real64]
        points(:, 5) = [0.0_real64, 1.0_real64]

        query_point = [0.0_real64, 0.0_real64]
        dimension_order = [1_int32, 2_int32]
        expected_mask = [.true., .true., .true., .false., .false.]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_zero_radius_duplicates: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, 0.0_real64, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_zero_radius_duplicates: mask call")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(all(vicinity_mask .eqv. expected_mask)), &
                         "test_vicinity_vectors_zero_radius_duplicates: expected mask")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, 0.0_real64, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_zero_radius_duplicates: count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, 3_int32, &
                              "test_vicinity_vectors_zero_radius_duplicates: duplicate count")

    end subroutine test_vicinity_vectors_zero_radius_duplicates

    !> Test inclusion of points exactly on the radius boundary.
    subroutine test_vicinity_vectors_boundary_inclusive()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 5_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points), expected_mask(n_points)

        points(:, 1) = [1.0_real64, 0.0_real64]
        points(:, 2) = [-1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        points(:, 4) = [0.0_real64, -1.0_real64]
        points(:, 5) = [1.001_real64, 0.0_real64]

        query_point = [0.0_real64, 0.0_real64]
        dimension_order = [1_int32, 2_int32]
        expected_mask = [.true., .true., .true., .true., .false.]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_boundary_inclusive: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, 1.0_real64, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_boundary_inclusive: mask call")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(all(vicinity_mask .eqv. expected_mask)), &
                         "test_vicinity_vectors_boundary_inclusive: expected mask")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, 1.0_real64, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_boundary_inclusive: count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, 4_int32, &
                              "test_vicinity_vectors_boundary_inclusive: expected count")

    end subroutine test_vicinity_vectors_boundary_inclusive

    !> Test that a point whose computed distance equals the radius stays inside, even when
    !| squaring that radius rounds below the point's squared distance.
    subroutine test_vicinity_vectors_rounded_boundary()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 4_int32
        real(real64), parameter :: radius = 0.6082762530298219_real64
            !! sqrt(0.1**2 + 0.6**2) in real64, the distance from the origin to point 1
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: tmp_value_buffer(n_points), squared_distance
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr, i_dim
        logical(c_bool) :: vicinity_mask(n_points), expected_mask(n_points)

        points(:, 1) = [0.1_real64, 0.6_real64]
        points(:, 2) = [0.0_real64, 0.0_real64]
        points(:, 3) = [0.1_real64, 0.61_real64]
        points(:, 4) = [1.0_real64, 1.0_real64]

        query_point = [0.0_real64, 0.0_real64]
        dimension_order = [1_int32, 2_int32]
        expected_mask = [.true., .true., .false., .false.]

        ! The fixture only means something if point 1 sits exactly on the radius while
        ! radius**2 rounds below its squared distance.
        squared_distance = 0.0_real64
        do i_dim = 1_int32, n_dimensions
            squared_distance = squared_distance + (query_point(i_dim) - points(i_dim, 1))**2
        end do
        call assert_true(sqrt(squared_distance) == radius, &
                         "test_vicinity_vectors_rounded_boundary: point 1 lies on the radius")
        call assert_true(radius*radius < squared_distance, &
                         "test_vicinity_vectors_rounded_boundary: radius**2 rounds below")

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_rounded_boundary: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, radius, &
                              dimension_order, kd_indices, vicinity_mask, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_rounded_boundary: mask call")
        if (.not. is_ok(ierr)) return
        call assert_true(logical(all(vicinity_mask .eqv. expected_mask)), &
                         "test_vicinity_vectors_rounded_boundary: boundary point inside")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, radius, &
                                    dimension_order, kd_indices, neighbor_count, ierr)
        call assert_true(is_ok(ierr), "test_vicinity_vectors_rounded_boundary: count call")
        if (.not. is_ok(ierr)) return
        call assert_equal_int(neighbor_count, 2_int32, &
                              "test_vicinity_vectors_rounded_boundary: boundary point counted")

    end subroutine test_vicinity_vectors_rounded_boundary

    !> Test a vicinity search with no matching points.
    subroutine test_vicinity_vectors_no_matches()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 4_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        points(:, 4) = [1.0_real64, 1.0_real64]

        query_point = [100.0_real64, 100.0_real64]
        dimension_order = [1_int32, 2_int32]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_no_matches: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, 0.5_real64, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_no_matches: mask call")
        if (.not. is_ok(ierr)) return

        call assert_false(logical(any(vicinity_mask)), &
                          "test_vicinity_vectors_no_matches: mask is empty")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, 0.5_real64, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_no_matches: count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, 0_int32, &
                              "test_vicinity_vectors_no_matches: zero neighbors")

    end subroutine test_vicinity_vectors_no_matches

    !> Test a vicinity search containing all reference points.
    subroutine test_vicinity_vectors_all_matches()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 5_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points)

        points(:, 1) = [-2.0_real64, -2.0_real64]
        points(:, 2) = [-1.0_real64, 1.0_real64]
        points(:, 3) = [0.0_real64, 0.0_real64]
        points(:, 4) = [1.0_real64, -1.0_real64]
        points(:, 5) = [2.0_real64, 2.0_real64]

        query_point = [0.0_real64, 0.0_real64]
        dimension_order = [1_int32, 2_int32]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_all_matches: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, 10.0_real64, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_all_matches: mask call")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(all(vicinity_mask)), &
                         "test_vicinity_vectors_all_matches: all points selected")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, 10.0_real64, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_all_matches: count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, n_points, &
                              "test_vicinity_vectors_all_matches: all points counted")

    end subroutine test_vicinity_vectors_all_matches

    !> Test vicinity searches using a single-point K-D tree.
    subroutine test_vicinity_vectors_single_point()

        integer(int32), parameter :: n_dimensions = 2_int32, n_points = 1_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points)

        points(:, 1) = [2.0_real64, -1.0_real64]
        dimension_order = [1_int32, 2_int32]

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_single_point: build K-D index")
        if (.not. is_ok(ierr)) return

        query_point = [2.0_real64, -1.0_real64]

        call vicinity_vectors(query_point, points, n_dimensions, n_points, 0.0_real64, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_single_point: exact mask call")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(vicinity_mask(1)), &
                         "test_vicinity_vectors_single_point: point selected")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, 0.0_real64, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_single_point: exact count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, 1_int32, &
                              "test_vicinity_vectors_single_point: one neighbor")

        query_point = [10.0_real64, 10.0_real64]

        call vicinity_vectors(query_point, points, n_dimensions, n_points, 0.0_real64, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_single_point: distant mask call")
        if (.not. is_ok(ierr)) return

        call assert_false(logical(vicinity_mask(1)), &
                          "test_vicinity_vectors_single_point: distant point excluded")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, 0.0_real64, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_single_point: distant count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, 0_int32, &
                              "test_vicinity_vectors_single_point: distant count")

    end subroutine test_vicinity_vectors_single_point

    !> Test K-D vicinity search against direct brute-force evaluation.
    subroutine test_vicinity_vectors_large_1d_bruteforce()

        integer(int32), parameter :: n_dimensions = 1_int32, n_points = 201_int32
        real(real64) :: points(n_dimensions, n_points), query_point(n_dimensions)
        real(real64) :: radius, tmp_value_buffer(n_points)
        integer(int32) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32) :: tmp_workspace(n_points), tmp_permutation(n_points)
        integer(int32) :: tmp_recursion_stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        integer(int32) :: neighbor_count, expected_count, i_point, ierr
        logical(c_bool) :: vicinity_mask(n_points), expected_mask(n_points)

        do i_point = 1_int32, n_points
            points(1, i_point) = real(i_point - 1_int32, real64)
        end do

        query_point = [73.25_real64]
        radius = 10.25_real64
        dimension_order = [1_int32]

        do i_point = 1_int32, n_points
            expected_mask(i_point) = &
                abs(points(1, i_point) - query_point(1)) <= radius
        end do

        expected_count = count(expected_mask, kind=int32)

        call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, dimension_order, &
                                   tmp_workspace, tmp_value_buffer, tmp_permutation, &
                                   tmp_recursion_stack, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_large_1d_bruteforce: build K-D index")
        if (.not. is_ok(ierr)) return

        call vicinity_vectors(query_point, points, n_dimensions, n_points, radius, &
                              dimension_order, kd_indices, vicinity_mask, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_large_1d_bruteforce: mask call")
        if (.not. is_ok(ierr)) return

        call assert_true(logical(all(vicinity_mask .eqv. expected_mask)), &
                         "test_vicinity_vectors_large_1d_bruteforce: brute-force mask")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, radius, &
                                    dimension_order, kd_indices, neighbor_count, ierr)

        call assert_true(is_ok(ierr), &
                         "test_vicinity_vectors_large_1d_bruteforce: count call")
        if (.not. is_ok(ierr)) return

        call assert_equal_int(neighbor_count, expected_count, &
                              "test_vicinity_vectors_large_1d_bruteforce: brute-force count")

    end subroutine test_vicinity_vectors_large_1d_bruteforce

    !> Call both generated vicinity routines and check that each reports `expected_code`
    !| against the argument at `expected_pos` (1 query_point, 2 points, 3 n_dimensions,
    !| 4 n_points, 5 r, 6 dimension_order, 7 kd_indices).
    subroutine check_vicinity_rejects(query_point, points, n_dimensions, n_points, r, &
                                      dimension_order, kd_indices, expected_code, expected_pos, label)

        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: query_point(n_dimensions), points(n_dimensions, n_points), r
        integer(int32), intent(in) :: dimension_order(n_dimensions), kd_indices(n_points)
        integer(int32), intent(in) :: expected_code, expected_pos
        character(len=*), intent(in) :: label

        integer(int32) :: neighbor_count, ierr
        logical(c_bool) :: vicinity_mask(n_points)

        call vicinity_vectors(query_point, points, n_dimensions, n_points, r, &
                              dimension_order, kd_indices, vicinity_mask, ierr)
        call assert_equal_int(get_err_code(ierr), expected_code, label//": mask error code")
        call assert_equal_int(get_err_arg_pos(ierr), expected_pos, label//": mask error argument")

        call vicinity_vectors_count(query_point, points, n_dimensions, n_points, r, &
                                    dimension_order, kd_indices, neighbor_count, ierr)
        call assert_equal_int(get_err_code(ierr), expected_code, label//": count error code")
        call assert_equal_int(get_err_arg_pos(ierr), expected_pos, label//": count error argument")

    end subroutine check_vicinity_rejects

    !> Test rejection of a negative radius.
    subroutine test_vicinity_vectors_negative_radius()

        real(real64) :: points(1, 3)

        points(1, :) = [0.0_real64, 1.0_real64, 2.0_real64]
        call check_vicinity_rejects([0.0_real64], points, 1_int32, 3_int32, -1.0_real64, &
                                    [1_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_INVALID_INPUT, 5_int32, "test_vicinity_vectors_negative_radius")

    end subroutine test_vicinity_vectors_negative_radius

    !> Test rejection of a NaN or infinite radius.
    subroutine test_vicinity_vectors_nonfinite_radius()

        real(real64) :: points(1, 3)

        points(1, :) = [0.0_real64, 1.0_real64, 2.0_real64]
        call check_vicinity_rejects([0.0_real64], points, 1_int32, 3_int32, &
                                    ieee_value(0.0_real64, ieee_quiet_nan), &
                                    [1_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_NAN_INF, 5_int32, "test_vicinity_vectors_nonfinite_radius: NaN")
        call check_vicinity_rejects([0.0_real64], points, 1_int32, 3_int32, &
                                    ieee_value(0.0_real64, ieee_positive_inf), &
                                    [1_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_NAN_INF, 5_int32, "test_vicinity_vectors_nonfinite_radius: infinity")

    end subroutine test_vicinity_vectors_nonfinite_radius

    !> Test rejection of a non-finite query point coordinate.
    subroutine test_vicinity_vectors_nonfinite_query_point()

        real(real64) :: points(2, 3), query_point(2)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        query_point = [0.0_real64, ieee_value(0.0_real64, ieee_quiet_nan)]
        call check_vicinity_rejects(query_point, points, 2_int32, 3_int32, 1.0_real64, &
                                    [1_int32, 2_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_NAN_INF, 1_int32, "test_vicinity_vectors_nonfinite_query_point")

    end subroutine test_vicinity_vectors_nonfinite_query_point

    !> Test rejection of a non-finite point coordinate.
    subroutine test_vicinity_vectors_nonfinite_points()

        real(real64) :: points(2, 3)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, ieee_value(0.0_real64, ieee_negative_inf)]
        points(:, 3) = [0.0_real64, 1.0_real64]
        call check_vicinity_rejects([0.0_real64, 0.0_real64], points, 2_int32, 3_int32, 1.0_real64, &
                                    [1_int32, 2_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_NAN_INF, 2_int32, "test_vicinity_vectors_nonfinite_points")

    end subroutine test_vicinity_vectors_nonfinite_points

    !> Test rejection of a dimension-order value below one.
    subroutine test_vicinity_vectors_dimension_order_low()

        real(real64) :: points(2, 3)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        call check_vicinity_rejects([0.0_real64, 0.0_real64], points, 2_int32, 3_int32, 1.0_real64, &
                                    [0_int32, 2_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_INVALID_INPUT, 6_int32, "test_vicinity_vectors_dimension_order_low")

    end subroutine test_vicinity_vectors_dimension_order_low

    !> Test rejection of a dimension-order value above n_dimensions.
    subroutine test_vicinity_vectors_dimension_order_high()

        real(real64) :: points(2, 3)

        points(:, 1) = [0.0_real64, 0.0_real64]
        points(:, 2) = [1.0_real64, 0.0_real64]
        points(:, 3) = [0.0_real64, 1.0_real64]
        call check_vicinity_rejects([0.0_real64, 0.0_real64], points, 2_int32, 3_int32, 1.0_real64, &
                                    [1_int32, 3_int32], [1_int32, 2_int32, 3_int32], &
                                    ERR_INVALID_INPUT, 6_int32, "test_vicinity_vectors_dimension_order_high")

    end subroutine test_vicinity_vectors_dimension_order_high

    !> Test rejection of a K-D index below one.
    subroutine test_vicinity_vectors_kd_index_low()

        real(real64) :: points(1, 3)

        points(1, :) = [0.0_real64, 1.0_real64, 2.0_real64]
        call check_vicinity_rejects([0.0_real64], points, 1_int32, 3_int32, 1.0_real64, &
                                    [1_int32], [1_int32, 0_int32, 3_int32], &
                                    ERR_INVALID_INPUT, 7_int32, "test_vicinity_vectors_kd_index_low")

    end subroutine test_vicinity_vectors_kd_index_low

    !> Test rejection of a K-D index above n_points.
    subroutine test_vicinity_vectors_kd_index_high()

        real(real64) :: points(1, 3)

        points(1, :) = [0.0_real64, 1.0_real64, 2.0_real64]
        call check_vicinity_rejects([0.0_real64], points, 1_int32, 3_int32, 1.0_real64, &
                                    [1_int32], [1_int32, 4_int32, 3_int32], &
                                    ERR_INVALID_INPUT, 7_int32, "test_vicinity_vectors_kd_index_high")

    end subroutine test_vicinity_vectors_kd_index_high

    !> Test rejection of an empty reference-point collection.
    subroutine test_vicinity_vectors_zero_points()

        real(real64) :: points(1, 0)
        integer(int32) :: kd_indices(0)

        call check_vicinity_rejects([0.0_real64], points, 1_int32, 0_int32, 1.0_real64, &
                                    [1_int32], kd_indices, &
                                    ERR_EMPTY_INPUT, 4_int32, "test_vicinity_vectors_zero_points")

    end subroutine test_vicinity_vectors_zero_points

    !> Test rejection of a zero-dimensional coordinate space.
    subroutine test_vicinity_vectors_zero_dimensions()

        real(real64) :: points(0, 1), query_point(0)
        integer(int32) :: dimension_order(0)

        call check_vicinity_rejects(query_point, points, 0_int32, 1_int32, 1.0_real64, &
                                    dimension_order, [1_int32], &
                                    ERR_EMPTY_INPUT, 3_int32, "test_vicinity_vectors_zero_dimensions")

    end subroutine test_vicinity_vectors_zero_dimensions

end module mod_test_kd_tree

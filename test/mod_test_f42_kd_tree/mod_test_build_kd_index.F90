!> The `build_kd_index` cases, both tiers. The index is the k-d tree stored implicitly: the node of
!| `kd_indices(left:right)` is the entry at `mid = left + (right - left)/2`, it splits on axis
!| `dimension_order(mod(depth, d) + 1)`, every entry left of it is `<=` it on that axis and every
!| entry right of it `>=`. Where every axis holds distinct coordinates, that rule fixes every
!| position, and the cases pin the index exactly, derived by hand; elsewhere they check that it is
!| a permutation that keeps the invariant. Every case runs the plain tier and the expert tier,
!| whose work arrays are handed in holding garbage. Arguments are numbered as the wrappers'
!| dummies: points 1, n_dimensions 2, n_points 3, kd_indices 4, dimension_order 5.
!|
!| Not pinned: the order of points with equal coordinates (any order that keeps the invariant is
!| a valid tree), and `kd_indices` after a refusal (undocumented).
module mod_test_build_kd_index
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_kd_tree, only: build_kd_index, build_kd_index_expert
    use f42_kd_tree_impl, only: KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_kd_tree_fixtures, only: N_SHAPES, SHAPE_ORGAN_PIPE, N_SIZES, SIZES, N_DIMENSION_COUNTS, &
                                             DIMENSION_COUNTS, N_ORDERS, fill_shape, make_order, set_name, &
                                             check_kd_invariant, set_coordinate, UNWRITTEN_INT, UNWRITTEN_REAL, N_NON_FINITE, &
                                             NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_build_kd_index

    integer(int32), parameter :: ARG_POINTS = 1, ARG_N_DIMENSIONS = 2, ARG_N_POINTS = 3, ARG_DIMENSION_ORDER = 5

    !> The two tiers, as `build_through` takes them.
    integer(int32), parameter :: PLAIN = 1, EXPERT = 2
    character(*), parameter :: TIER_NAMES(2) = [" (plain) ", " (expert)"]

contains

    !> Every case of `build_kd_index` and `build_kd_index_expert`.
    function get_all_tests_build_kd_index() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(11))
        all_tests(1) = test_case("test_build_kd_index_values", test_build_kd_index_values)
        all_tests(2) = test_case("test_build_kd_index_one_dimension", test_build_kd_index_one_dimension)
        all_tests(3) = test_case("test_build_kd_index_single_point", test_build_kd_index_single_point)
        all_tests(4) = test_case("test_build_kd_index_two_points", test_build_kd_index_two_points)
        all_tests(5) = test_case("test_build_kd_index_extremes", test_build_kd_index_extremes)
        all_tests(6) = test_case("test_build_kd_index_invariant", test_build_kd_index_invariant)
        all_tests(7) = test_case("test_build_kd_index_fallback", test_build_kd_index_fallback)
        all_tests(8) = test_case("test_build_kd_index_expert_reuses_workspace", &
                                 test_build_kd_index_expert_reuses_workspace)
        all_tests(9) = test_case("test_build_kd_index_rejects_dimensions", test_build_kd_index_rejects_dimensions)
        all_tests(10) = test_case("test_build_kd_index_rejects_nan_and_inf", test_build_kd_index_rejects_nan_and_inf)
        all_tests(11) = test_case("test_build_kd_index_dimension_order_bounds", &
                                  test_build_kd_index_dimension_order_bounds)
    end function get_all_tests_build_kd_index

    !> Builds through `tier`; the expert tier gets work arrays and a stack holding garbage, so a
    !| build that read them before writing would show.
    subroutine build_through(tier, points, n_dimensions, n_points, order, kd_indices, ierr)
        integer(int32), intent(in) :: tier, n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, *)
        integer(int32), intent(in) :: order(*)
        integer(int32), intent(out) :: kd_indices(*), ierr
        integer(int32) :: workspace(max(n_points, 1)), permutation(max(n_points, 1))
        integer(int32) :: stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        real(real64) :: value_buffer(max(n_points, 1))

        if (tier == PLAIN) then
            call build_kd_index(points, n_dimensions, n_points, kd_indices, order, ierr)
        else
            workspace = UNWRITTEN_INT
            permutation = UNWRITTEN_INT
            stack = UNWRITTEN_INT
            value_buffer = UNWRITTEN_REAL
            call build_kd_index_expert(points, n_dimensions, n_points, kd_indices, order, workspace, value_buffer, &
                                       permutation, stack, ierr)
        end if
    end subroutine build_through

    !> Builds through both tiers and checks ierr OK and every entry against `expected`, exactly.
    subroutine check_index(points, order, expected, msg)
        real(real64), contiguous, intent(in) :: points(:, :)
        integer(int32), contiguous, intent(in) :: order(:), expected(:)
        character(*), intent(in) :: msg
        integer(int32) :: kd_indices(size(points, 2)), ierr, tier, n_dimensions, n_points

        n_dimensions = size(points, 1, kind=int32)
        n_points = size(points, 2, kind=int32)
        do tier = PLAIN, EXPERT
            kd_indices = UNWRITTEN_INT
            call build_through(tier, points, n_dimensions, n_points, order, kd_indices, ierr)
            call assert_err(ierr, ERR_OK, msg//trim(TIER_NAMES(tier))//": ierr")
            call assert_equal_array_int(kd_indices, expected, n_points, msg//trim(TIER_NAMES(tier)))
        end do
    end subroutine check_index

    !> Builds through both tiers and checks ierr OK, a permutation of 1..n, the invariant, and that
    !| the two tiers agree.
    subroutine check_valid_tree(points, n_dimensions, n_points, order, msg)
        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, n_points)
        integer(int32), intent(in) :: order(n_dimensions)
        character(*), intent(in) :: msg
        integer(int32) :: kd_indices(n_points, 2), ierr, tier

        do tier = PLAIN, EXPERT
            kd_indices(:, tier) = UNWRITTEN_INT
            call build_through(tier, points, n_dimensions, n_points, order, kd_indices(:, tier), ierr)
            call assert_err(ierr, ERR_OK, msg//trim(TIER_NAMES(tier))//": ierr")
            call assert_permutation(kd_indices(:, tier), n_points, msg//trim(TIER_NAMES(tier))//": a permutation")
            call check_kd_invariant(points, n_dimensions, n_points, kd_indices(:, tier), order, &
                                    msg//trim(TIER_NAMES(tier)))
        end do
        call assert_equal_array_int(kd_indices(:, EXPERT), kd_indices(:, PLAIN), n_points, msg//": expert == plain")
    end subroutine check_valid_tree

    !> Seven 2-D points, every x and every y distinct: P1 (5, 1), P2 (2, 6), P3 (7, 4), P4 (1, 3),
    !| P5 (6, 7), P6 (3, 2), P7 (4, 5).
    !|
    !| Order [1, 2]. The root, entries 1..7, splits on x at entry 4: the 4th smallest x of
    !| 1 (P4), 2 (P2), 3 (P6), 4 (P7), 5 (P1), 6 (P5), 7 (P3) is P7; P4, P2, P6 go left, P1, P5, P3
    !| right. The left node, entries 1..3, splits on y at entry 2: y 2 (P6), 3 (P4), 6 (P2) gives
    !| P6, P4, P2. The right one: y 1 (P1), 4 (P3), 7 (P5) gives P1, P3, P5. So [6, 4, 2, 7, 1, 3, 5].
    !|
    !| Order [2, 1]. The root splits on y: 1 (P1), 2 (P6), 3 (P4), 4 (P3), 5 (P7), 6 (P2), 7 (P5): P3
    !| at entry 4. Left, on x: 1 (P4), 3 (P6), 5 (P1); right, on x: 2 (P2), 4 (P7), 6 (P5). So
    !| [4, 6, 1, 3, 2, 7, 5].
    subroutine test_build_kd_index_values()
        real(real64) :: points(2, 7)
        integer(int32) :: order(2), expected(7)

        points = reshape([5.0_real64, 1.0_real64, 2.0_real64, 6.0_real64, 7.0_real64, 4.0_real64, 1.0_real64, &
                          3.0_real64, 6.0_real64, 7.0_real64, 3.0_real64, 2.0_real64, 4.0_real64, 5.0_real64], [2, 7])
        order = [1, 2]
        expected = [6, 4, 2, 7, 1, 3, 5]
        call check_index(points, order, expected, "test_build_kd_index_values: order [1, 2]")
        order = [2, 1]
        expected = [4, 6, 1, 3, 2, 7, 5]
        call check_index(points, order, expected, "test_build_kd_index_values: order [2, 1]")
    end subroutine test_build_kd_index_values

    !> In one dimension the implicit tree of distinct values is the sorted order: every node sits
    !| between the smaller values on its left and the larger on its right. [3, 1, 4, 2, 5, 7, 6, 9, 8,
    !| 10] sorts as positions [2, 4, 1, 3, 5, 7, 6, 9, 8, 10].
    subroutine test_build_kd_index_one_dimension()
        real(real64) :: points(1, 10)
        integer(int32) :: order(1), expected(10)

        points(1, :) = [3.0_real64, 1.0_real64, 4.0_real64, 2.0_real64, 5.0_real64, 7.0_real64, 6.0_real64, &
                        9.0_real64, 8.0_real64, 10.0_real64]
        order = [1]
        expected = [2, 4, 1, 3, 5, 7, 6, 9, 8, 10]
        call check_index(points, order, expected, "test_build_kd_index_one_dimension")
    end subroutine test_build_kd_index_one_dimension

    !> One point: [1], n_points 1 and n_dimensions 1, their last valid values.
    subroutine test_build_kd_index_single_point()
        real(real64) :: points(1, 1)
        integer(int32) :: order(1), expected(1)

        points = 42.0_real64
        order = [1]
        expected = [1]
        call check_index(points, order, expected, "test_build_kd_index_single_point")
    end subroutine test_build_kd_index_single_point

    !> Two points, 5 and 3: entries 1..2 have their node at entry 1 + (2 - 1)/2 = 1, the smaller
    !| value, and the larger goes right: [2, 1].
    subroutine test_build_kd_index_two_points()
        real(real64) :: points(1, 2)
        integer(int32) :: order(1), expected(2)

        points(1, :) = [5.0_real64, 3.0_real64]
        order = [1]
        expected = [2, 1]
        call check_index(points, order, expected, "test_build_kd_index_two_points")
    end subroutine test_build_kd_index_two_points

    !> The largest and smallest finite magnitudes split like any other values: [huge, -huge, 0,
    !| tiny, -tiny] sorts as -huge (position 2), -tiny (5), 0 (3), tiny (4), huge (1).
    subroutine test_build_kd_index_extremes()
        real(real64) :: points(1, 5)
        integer(int32) :: order(1), expected(5)

        points(1, :) = [huge(1.0_real64), -huge(1.0_real64), 0.0_real64, tiny(1.0_real64), -tiny(1.0_real64)]
        order = [1]
        expected = [2, 5, 3, 4, 1]
        call check_index(points, order, expected, "test_build_kd_index_extremes")
    end subroutine test_build_kd_index_extremes

    !> Every data shape of the fixtures, every point count, dimension count and dimension order:
    !| a permutation that keeps the invariant, the same through both tiers. Covers ties, all points
    !| equal (any order is a valid tree), sorted and reverse-sorted input, and magnitudes from
    !| 1e-300 to 1e300.
    subroutine test_build_kd_index_invariant()
        real(real64), allocatable :: points(:, :)
        integer(int32), allocatable :: order(:)
        integer(int32) :: i_shape, i_size, i_dims, i_order, n_dimensions, n_points

        do i_shape = 1, N_SHAPES
            do i_dims = 1, N_DIMENSION_COUNTS
                n_dimensions = DIMENSION_COUNTS(i_dims)
                allocate (order(n_dimensions))
                do i_size = 1, N_SIZES
                    n_points = SIZES(i_size)
                    allocate (points(n_dimensions, n_points))
                    call fill_shape(i_shape, n_dimensions, n_points, points)
                    do i_order = 1, N_ORDERS
                        call make_order(i_order, n_dimensions, order)
                        call check_valid_tree(points, n_dimensions, n_points, order, "test_build_kd_index_invariant: " &
                                              //set_name(i_shape, n_dimensions, n_points, i_order))
                    end do
                    deallocate (points)
                end do
                deallocate (order)
            end do
        end do
    end subroutine test_build_kd_index_invariant

    !> 4096 points whose first coordinate is the organ pipe 1, 2, ..., 2048, 2048, ..., 1: the
    !| quickselect's middle-index pivots split it badly, it spends its round budget, and hands a
    !| window to the heapsort fallback (an instrumented copy of the module counted one call in one
    !| dimension, seven in two). The tree keeps the invariant through it.
    subroutine test_build_kd_index_fallback()
        integer(int32), parameter :: N_POINTS = 4096
        real(real64), allocatable :: points(:, :)
        integer(int32), allocatable :: order(:)
        integer(int32) :: n_dimensions

        do n_dimensions = 1, 2
            allocate (points(n_dimensions, N_POINTS), order(n_dimensions))
            call fill_shape(SHAPE_ORGAN_PIPE, n_dimensions, N_POINTS, points)
            call make_order(1_int32, n_dimensions, order)
            call check_valid_tree(points, n_dimensions, N_POINTS, order, "test_build_kd_index_fallback: d "// &
                                  n_dimensions)
            deallocate (points, order)
        end do
    end subroutine test_build_kd_index_fallback

    !> The expert tier allocates nothing: the same work arrays serve two builds of different data,
    !| and each gives its own exact index (test_build_kd_index_values' points, then
    !| test_build_kd_index_one_dimension's first seven values).
    subroutine test_build_kd_index_expert_reuses_workspace()
        real(real64) :: points(2, 7), line(1, 7), value_buffer(7)
        integer(int32) :: order(2), line_order(1), kd_indices(7), expected(7), workspace(7), permutation(7), ierr
        integer(int32) :: stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        points = reshape([5.0_real64, 1.0_real64, 2.0_real64, 6.0_real64, 7.0_real64, 4.0_real64, 1.0_real64, &
                          3.0_real64, 6.0_real64, 7.0_real64, 3.0_real64, 2.0_real64, 4.0_real64, 5.0_real64], [2, 7])
        order = [1, 2]
        kd_indices = UNWRITTEN_INT
        call build_kd_index_expert(points, 2_int32, 7_int32, kd_indices, order, workspace, value_buffer, permutation, &
                                   stack, ierr)
        call assert_err(ierr, ERR_OK, "test_build_kd_index_expert_reuses_workspace: first build ierr")
        expected = [6, 4, 2, 7, 1, 3, 5]
        call assert_equal_array_int(kd_indices, expected, 7_int32, "test_build_kd_index_expert_reuses_workspace: first")

        ! 3, 1, 4, 2, 5, 7, 6 sorts as positions 2, 4, 1, 3, 5, 7, 6
        line(1, :) = [3.0_real64, 1.0_real64, 4.0_real64, 2.0_real64, 5.0_real64, 7.0_real64, 6.0_real64]
        kd_indices = UNWRITTEN_INT
        line_order = [1]
        call build_kd_index_expert(line, 1_int32, 7_int32, kd_indices, line_order, workspace, value_buffer, permutation, &
                                   stack, ierr)
        call assert_err(ierr, ERR_OK, "test_build_kd_index_expert_reuses_workspace: second build ierr")
        expected = [2, 4, 1, 3, 5, 7, 6]
        call assert_equal_array_int(kd_indices, expected, 7_int32, "test_build_kd_index_expert_reuses_workspace: second")
    end subroutine test_build_kd_index_expert_reuses_workspace

    !> n_dimensions and n_points are refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT),
    !| naming the one at fault, through both tiers; 1, their last valid value, is
    !| test_build_kd_index_single_point.
    subroutine test_build_kd_index_rejects_dimensions()
        real(real64) :: points(2, 3)
        integer(int32) :: order(2), kd_indices(3), ierr, tier

        points = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
        order = [1, 2]
        do tier = PLAIN, EXPERT
            call build_through(tier, points, 0_int32, 3_int32, order, kd_indices, ierr)
            call assert_err(ierr, ERR_EMPTY_INPUT, "test_build_kd_index_rejects_dimensions: n_dimensions 0"// &
                            trim(TIER_NAMES(tier)), ARG_N_DIMENSIONS)
            call build_through(tier, points, -1_int32, 3_int32, order, kd_indices, ierr)
            call assert_err(ierr, ERR_INVALID_INPUT, "test_build_kd_index_rejects_dimensions: n_dimensions -1"// &
                            trim(TIER_NAMES(tier)), ARG_N_DIMENSIONS)
            call build_through(tier, points, 2_int32, 0_int32, order, kd_indices, ierr)
            call assert_err(ierr, ERR_EMPTY_INPUT, "test_build_kd_index_rejects_dimensions: n_points 0"// &
                            trim(TIER_NAMES(tier)), ARG_N_POINTS)
            call build_through(tier, points, 2_int32, -1_int32, order, kd_indices, ierr)
            call assert_err(ierr, ERR_INVALID_INPUT, "test_build_kd_index_rejects_dimensions: n_points -1"// &
                            trim(TIER_NAMES(tier)), ARG_N_POINTS)
        end do
    end subroutine test_build_kd_index_rejects_dimensions

    !> NaN, +Inf and -Inf are refused (ERR_NAN_INF), naming points, in the first and in the last
    !| coordinate, so the whole array is checked, through both tiers.
    subroutine test_build_kd_index_rejects_nan_and_inf()
        real(real64) :: points(2, 3)
        integer(int32) :: order(2), kd_indices(3), ierr, i_value, position, tier

        order = [1, 2]
        do tier = PLAIN, EXPERT
            do i_value = 1, N_NON_FINITE
                do position = 1, 6, 5
                    points = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
                    call set_coordinate(points, position, non_finite_value(i_value))
                    call build_through(tier, points, 2_int32, 3_int32, order, kd_indices, ierr)
                    call assert_err(ierr, ERR_NAN_INF, "test_build_kd_index_rejects_nan_and_inf: "// &
                                    trim(NON_FINITE_NAMES(i_value))//", coordinate "//position//trim(TIER_NAMES(tier)), &
                                    ARG_POINTS)
                end do
            end do
        end do
    end subroutine test_build_kd_index_rejects_nan_and_inf

    !> A dimension_order entry is refused (ERR_INVALID_INPUT, naming it) at 0 and at d + 1, in the
    !| first and the last entry; 1 and d are accepted (every split on one axis is a valid, if poorly
    !| pruning, tree).
    subroutine test_build_kd_index_dimension_order_bounds()
        real(real64) :: points(2, 3)
        integer(int32) :: order(2), kd_indices(3), ierr, tier, position, bad_value

        points = reshape([1.0_real64, 6.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 2.0_real64], [2, 3])
        do tier = PLAIN, EXPERT
            do position = 1, 2
                do bad_value = 0, 3, 3
                    order = [1, 2]
                    order(position) = bad_value
                    call build_through(tier, points, 2_int32, 3_int32, order, kd_indices, ierr)
                    call assert_err(ierr, ERR_INVALID_INPUT, "test_build_kd_index_dimension_order_bounds: entry "// &
                                    position//" = "//bad_value//trim(TIER_NAMES(tier)), ARG_DIMENSION_ORDER)
                end do
            end do
        end do
        order = [1, 1]
        call check_valid_tree(points, 2_int32, 3_int32, order, "test_build_kd_index_dimension_order_bounds: [1, 1]")
        order = [2, 2]
        call check_valid_tree(points, 2_int32, 3_int32, order, "test_build_kd_index_dimension_order_bounds: [2, 2]")
    end subroutine test_build_kd_index_dimension_order_bounds
end module mod_test_build_kd_index

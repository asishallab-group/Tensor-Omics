!> The `kd_knn_query` cases, both tiers: the k points nearest to a query, with their distances,
!| measured as `f42_vector_impl`'s `distance` measures them. The order of the k results is not
!| documented (a max-heap's), so the cases compare the distances as a sorted list and the
!| neighbours as a set; where the k-th distance is tied, any of the tied points may be returned,
!| and the cases check only that each returned neighbour carries its own distance. Every case runs
!| the plain tier and the expert tier, whose stack is handed in holding garbage. Arguments are
!| numbered as the wrappers' dummies: points 1, n_dimensions 2, n_points 3, kd_indices 4,
!| dimension_order 5, query_point 6, k_neighbors 7.
!|
!| Not pinned: the order of the results, which of several tied points comes back, the outputs
!| after a refusal (undocumented), and what an index that is no k-d tree of the points, or was
!| built with another dimension order, gives (the contract asks for the index the build made).
module mod_test_kd_knn_query
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_kd_tree, only: kd_knn_query, kd_knn_query_expert
    use f42_kd_tree_impl, only: KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH
    use f42_vector_impl, only: distance
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_kd_tree_fixtures, only: N_PYTHAGOREAN, PYTHAGOREAN_POINTS, PYTHAGOREAN_DISTANCES, ORIGIN_2D, &
                                             N_SHAPES, N_SIZES, SIZES, N_DIMENSION_COUNTS, DIMENSION_COUNTS, N_ORDERS, &
                                             N_QUERIES, fill_shape, make_order, make_query, set_name, build, set_coordinate, &
                                             brute_sorted_distances, sort_reals, sort_ints, UNWRITTEN_INT, &
                                             UNWRITTEN_REAL, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_kd_knn_query, check_knn

    integer(int32), parameter :: ARG_POINTS = 1, ARG_N_DIMENSIONS = 2, ARG_N_POINTS = 3, ARG_KD_INDICES = 4, &
                                 ARG_DIMENSION_ORDER = 5, ARG_QUERY_POINT = 6, ARG_K_NEIGHBORS = 7

    !> The two tiers, as `knn_through` takes them.
    integer(int32), parameter :: PLAIN = 1, EXPERT = 2
    character(*), parameter :: TIER_NAMES(2) = [" (plain) ", " (expert)"]

contains

    !> Every case of `kd_knn_query` and `kd_knn_query_expert`.
    function get_all_tests_kd_knn_query() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(7))
        all_tests(1) = test_case("test_kd_knn_query_values", test_kd_knn_query_values)
        all_tests(2) = test_case("test_kd_knn_query_query_on_duplicates", test_kd_knn_query_query_on_duplicates)
        all_tests(3) = test_case("test_kd_knn_query_single_point", test_kd_knn_query_single_point)
        all_tests(4) = test_case("test_kd_knn_query_brute_force", test_kd_knn_query_brute_force)
        all_tests(5) = test_case("test_kd_knn_query_extremes", test_kd_knn_query_extremes)
        all_tests(6) = test_case("test_kd_knn_query_rejects_dimensions_and_k", test_kd_knn_query_rejects_dimensions_and_k)
        all_tests(7) = test_case("test_kd_knn_query_rejects_bad_inputs", test_kd_knn_query_rejects_bad_inputs)
    end function get_all_tests_kd_knn_query

    !> Queries through `tier`; the expert tier gets a stack holding garbage.
    subroutine knn_through(tier, points, n_dimensions, n_points, kd_indices, order, query, k, neighbors, distances, ierr)
        integer(int32), intent(in) :: tier, n_dimensions, n_points, k
        real(real64), intent(in) :: points(n_dimensions, *), query(*)
        integer(int32), intent(in) :: kd_indices(*), order(*)
        integer(int32), intent(out) :: neighbors(*), ierr
        real(real64), intent(out) :: distances(*)
        integer(int32) :: stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)

        if (tier == PLAIN) then
            call kd_knn_query(points, n_dimensions, n_points, kd_indices, order, query, k, neighbors, distances, ierr)
        else
            stack = UNWRITTEN_INT
            call kd_knn_query_expert(points, n_dimensions, n_points, kd_indices, order, query, k, stack, neighbors, &
                                     distances, ierr)
        end if
    end subroutine knn_through

    !> Queries the k nearest neighbours through both tiers and checks: ierr OK; k distinct
    !| neighbours, each an index of a point; each reported distance exactly the `distance` of that
    !| neighbour from the query; and the reported distances, sorted, exactly
    !| `expected_sorted_distances(1:k)`. Together that is "k nearest", whatever the ties. Returns the
    !| plain tier's neighbours and distances.
    subroutine check_knn(points, n_dimensions, n_points, kd_indices, order, query, k, expected_sorted_distances, msg, &
                         neighbors, distances)
        integer(int32), intent(in) :: n_dimensions, n_points, k
        real(real64), intent(in) :: points(n_dimensions, n_points), query(n_dimensions), expected_sorted_distances(k)
        integer(int32), intent(in) :: kd_indices(n_points), order(n_dimensions)
        character(*), intent(in) :: msg
        integer(int32), intent(out) :: neighbors(k)
        real(real64), intent(out) :: distances(k)
        integer(int32) :: tier_neighbors(k), ierr, tier, i
        real(real64) :: tier_distances(k), sorted_distances(k)

        do tier = EXPERT, PLAIN, -1
            tier_neighbors = UNWRITTEN_INT
            tier_distances = UNWRITTEN_REAL
            call knn_through(tier, points, n_dimensions, n_points, kd_indices, order, query, k, tier_neighbors, &
                             tier_distances, ierr)
            call assert_err(ierr, ERR_OK, msg//trim(TIER_NAMES(tier))//": ierr")
            call assert_unique_int(tier_neighbors, k, msg//trim(TIER_NAMES(tier))//": distinct neighbours")
            do i = 1, k
                call assert_in_range_int(tier_neighbors(i), 1_int32, n_points, &
                                         msg//trim(TIER_NAMES(tier))//": neighbour "//i//" in range")
                ! the guard only keeps a failing index from reading out of bounds
                if (tier_neighbors(i) >= 1 .and. tier_neighbors(i) <= n_points) then
                    call assert_equal_real(tier_distances(i), distance(query, points(:, tier_neighbors(i))), &
                                           0.0_real64, msg//trim(TIER_NAMES(tier))//": distance of neighbour "//i)
                end if
            end do
            sorted_distances = tier_distances
            call sort_reals(sorted_distances, k)
            call assert_equal_array_real(sorted_distances, expected_sorted_distances, k, 0.0_real64, &
                                         msg//trim(TIER_NAMES(tier))//": the k smallest distances")
        end do
        neighbors = tier_neighbors
        distances = tier_distances
    end subroutine check_knn

    !> PYTHAGOREAN from the origin, every k from 1 to 9 (= n_points, the last valid value): the
    !| distances sorted are 0, 1, 2, 5, 5, 10, 13, 13, 17 up to k. Where the k-th distance is not
    !| tied, the neighbours are one set: k = 1 {1}, 2 {1, 8}, 3 {1, 8, 9}, 5 {1, 8, 9, 2, 3}, 6 adds
    !| 4, 8 adds 5 and 6, 9 is every point. At k = 4 one of the two points at 5 comes back, at k = 7
    !| one of the two at 13: check_knn's distance checks cover those.
    subroutine test_kd_knn_query_values()
        !> The points in order of distance, ties in index order.
        integer(int32), parameter :: NEAREST_FIRST(N_PYTHAGOREAN) = [1, 8, 9, 2, 3, 4, 5, 6, 7]
        real(real64) :: points(2, N_PYTHAGOREAN), query(2), expected_distances(N_PYTHAGOREAN), &
                        distances(N_PYTHAGOREAN)
        integer(int32) :: order(2), kd_indices(N_PYTHAGOREAN), neighbors(N_PYTHAGOREAN), expected_set(N_PYTHAGOREAN), k
        character(:), allocatable :: msg

        points = PYTHAGOREAN_POINTS
        query = ORIGIN_2D
        order = [1, 2]
        expected_distances = PYTHAGOREAN_DISTANCES
        call sort_reals(expected_distances, N_PYTHAGOREAN)
        call build(points, 2_int32, N_PYTHAGOREAN, order, kd_indices, "test_kd_knn_query_values")
        do k = 1, N_PYTHAGOREAN
            msg = "test_kd_knn_query_values: k "//k
            call check_knn(points, 2_int32, N_PYTHAGOREAN, kd_indices, order, query, k, expected_distances(1:k), msg, &
                           neighbors(1:k), distances(1:k))
            if (k == 4 .or. k == 7) cycle
            expected_set = NEAREST_FIRST
            call sort_ints(expected_set, k)
            call sort_ints(neighbors, k)
            call assert_equal_array_int(neighbors, expected_set, k, msg//": the neighbours")
        end do
    end subroutine test_kd_knn_query_values

    !> Three copies of the query point (0.5, 0.5) and two other points: k = 3 gives the three
    !| copies, at distances 0, 0, 0.
    subroutine test_kd_knn_query_query_on_duplicates()
        real(real64) :: points(2, 5), query(2), expected_distances(3), distances(3)
        integer(int32) :: order(2), kd_indices(5), neighbors(3), expected_set(3)

        points = reshape([2.0_real64, 0.0_real64, 0.5_real64, 0.5_real64, 0.0_real64, 2.0_real64, 0.5_real64, &
                          0.5_real64, 0.5_real64, 0.5_real64], [2, 5])
        query = [0.5_real64, 0.5_real64]
        order = [1, 2]
        expected_distances = 0.0_real64
        call build(points, 2_int32, 5_int32, order, kd_indices, "test_kd_knn_query_query_on_duplicates")
        call check_knn(points, 2_int32, 5_int32, kd_indices, order, query, 3_int32, expected_distances, &
                       "test_kd_knn_query_query_on_duplicates", neighbors, distances)
        call sort_ints(neighbors, 3_int32)
        expected_set = [2, 4, 5]
        call assert_equal_array_int(neighbors, expected_set, 3_int32, "test_kd_knn_query_query_on_duplicates: the copies")
    end subroutine test_kd_knn_query_query_on_duplicates

    !> One point, (2, -1), k = 1 (its last valid value): that point, at distance 5 from (5, 3).
    subroutine test_kd_knn_query_single_point()
        real(real64) :: points(2, 1), query(2), expected_distances(1), distances(1)
        integer(int32) :: order(2), kd_indices(1), neighbors(1)

        points(:, 1) = [2.0_real64, -1.0_real64]
        query = [5.0_real64, 3.0_real64]
        order = [1, 2]
        expected_distances = [5.0_real64]
        call build(points, 2_int32, 1_int32, order, kd_indices, "test_kd_knn_query_single_point")
        call check_knn(points, 2_int32, 1_int32, kd_indices, order, query, 1_int32, expected_distances, &
                       "test_kd_knn_query_single_point", neighbors, distances)
        call assert_equal_int(neighbors(1), 1_int32, "test_kd_knn_query_single_point: the neighbour")
    end subroutine test_kd_knn_query_single_point

    !> Every data shape, point count, dimension count and dimension order of the fixtures, queries on
    !| and off data points, k in {1, 2, n/2, n}: check_knn against the brute-force oracle. The
    !| near-axis and extreme shapes put points where a pruning bound that disagreed with `distance`
    !| by one rounding would drop a neighbour.
    subroutine test_kd_knn_query_brute_force()
        real(real64), allocatable :: points(:, :), query(:), oracle(:), distances(:)
        integer(int32), allocatable :: order(:), kd_indices(:), neighbors(:)
        integer(int32) :: i_shape, i_size, i_dims, i_order, n_dimensions, n_points, i_query, i_k, k, ks(4)
        character(:), allocatable :: name

        do i_shape = 1, N_SHAPES
            do i_dims = 1, N_DIMENSION_COUNTS
                n_dimensions = DIMENSION_COUNTS(i_dims)
                allocate (order(n_dimensions), query(n_dimensions))
                do i_size = 1, N_SIZES
                    n_points = SIZES(i_size)
                    allocate (points(n_dimensions, n_points), kd_indices(n_points), oracle(n_points), &
                              neighbors(n_points), distances(n_points))
                    call fill_shape(i_shape, n_dimensions, n_points, points)
                    ks(1) = 1
                    ks(2) = min(2_int32, n_points)
                    ks(3) = max(1_int32, n_points/2)
                    ks(4) = n_points
                    do i_order = 1, N_ORDERS
                        name = "test_kd_knn_query_brute_force: "//set_name(i_shape, n_dimensions, n_points, i_order)
                        call make_order(i_order, n_dimensions, order)
                        call build(points, n_dimensions, n_points, order, kd_indices, name)
                        do i_query = 1, N_QUERIES
                            call make_query(i_shape, n_dimensions, n_points, points, i_query, query)
                            call brute_sorted_distances(points, n_dimensions, n_points, query, oracle)
                            do i_k = 1, 4
                                k = ks(i_k)
                                call check_knn(points, n_dimensions, n_points, kd_indices, order, query, k, oracle(1:k), &
                                               name//", query "//i_query//", k "//k, neighbors(1:k), distances(1:k))
                            end do
                        end do
                    end do
                    deallocate (points, kd_indices, oracle, neighbors, distances)
                end do
                deallocate (order, query)
            end do
        end do
    end subroutine test_kd_knn_query_brute_force

    !> Coordinates whose squared differences overflow or underflow are measured right (#223's k-d
    !| row). On a line, from 0: 2e154, 1e155 and 3e155, in all six input orders, and in 1-D and 2-D
    !| (the second coordinate 0): the nearest is the point at 2e154, at distance 2e154 exactly
    !| (its square, 4e308, overflows: summed squares made every distance +Inf and kept whichever
    !| point the traversal met first). And 1e-170 and 3e-170, whose squares underflow to 0: the
    !| nearest is 1e-170 at 1e-170, and k = 2 gives 1e-170 and 3e-170. Each distance is a single
    !| coordinate's magnitude, which `distance` returns exactly.
    subroutine test_kd_knn_query_extremes()
        integer(int32), parameter :: PERMUTATIONS(3, 6) = reshape([1, 2, 3, 1, 3, 2, 2, 1, 3, 2, 3, 1, 3, 1, 2, 3, 2, 1], &
                                                                  [3, 6])
        real(real64), parameter :: LARGE(3) = [2.0e154_real64, 1.0e155_real64, 3.0e155_real64]
        real(real64) :: line(1, 3), plane(2, 3), small(2, 2), query(2), expected_distances(2), distances(2)
        integer(int32) :: order(2), kd_indices(3), small_indices(2), neighbors(2), i_perm, i_point, nearest
        character(:), allocatable :: msg

        query = 0.0_real64
        order = [1, 2]
        expected_distances(1) = 2.0e154_real64
        do i_perm = 1, 6
            plane = 0.0_real64
            do i_point = 1, 3
                line(1, i_point) = LARGE(PERMUTATIONS(i_point, i_perm))
                plane(1, i_point) = LARGE(PERMUTATIONS(i_point, i_perm))
            end do
            nearest = findloc(PERMUTATIONS(:, i_perm), 1, dim=1)
            msg = "test_kd_knn_query_extremes: 2e154 is point "//nearest//", d 1"
            call build(line, 1_int32, 3_int32, order, kd_indices, msg)
            call check_knn(line, 1_int32, 3_int32, kd_indices, order, query, 1_int32, expected_distances(1:1), msg, &
                           neighbors(1:1), distances(1:1))
            call assert_equal_int(neighbors(1), nearest, msg//": the neighbour")
            msg = "test_kd_knn_query_extremes: 2e154 is point "//nearest//", d 2"
            call build(plane, 2_int32, 3_int32, order, kd_indices, msg)
            call check_knn(plane, 2_int32, 3_int32, kd_indices, order, query, 1_int32, expected_distances(1:1), msg, &
                           neighbors(1:1), distances(1:1))
            call assert_equal_int(neighbors(1), nearest, msg//": the neighbour")
        end do

        small = reshape([3.0e-170_real64, 0.0_real64, 1.0e-170_real64, 0.0_real64], [2, 2])
        call build(small, 2_int32, 2_int32, order, small_indices, "test_kd_knn_query_extremes: tiny")
        expected_distances = [1.0e-170_real64, 3.0e-170_real64]
        call check_knn(small, 2_int32, 2_int32, small_indices, order, query, 1_int32, expected_distances(1:1), &
                       "test_kd_knn_query_extremes: tiny, k 1", neighbors(1:1), distances(1:1))
        call assert_equal_int(neighbors(1), 2_int32, "test_kd_knn_query_extremes: tiny, k 1: the neighbour")
        call check_knn(small, 2_int32, 2_int32, small_indices, order, query, 2_int32, expected_distances, &
                       "test_kd_knn_query_extremes: tiny, k 2", neighbors, distances)
    end subroutine test_kd_knn_query_extremes

    !> Checks that both tiers refuse with `code`, naming argument `arg_pos`.
    subroutine check_refused(points, n_dimensions, n_points, kd_indices, order, query, k, code, arg_pos, msg)
        integer(int32), intent(in) :: n_dimensions, n_points, k, code, arg_pos
        real(real64), intent(in) :: points(*), query(*)
        integer(int32), intent(in) :: kd_indices(*), order(*)
        character(*), intent(in) :: msg
        integer(int32) :: neighbors(max(k, 1)), ierr, tier
        real(real64) :: distances(max(k, 1))

        do tier = PLAIN, EXPERT
            call knn_through(tier, points, n_dimensions, n_points, kd_indices, order, query, k, neighbors, distances, ierr)
            call assert_err(ierr, code, msg//trim(TIER_NAMES(tier)), arg_pos)
        end do
    end subroutine check_refused

    !> n_dimensions and n_points are refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT);
    !| k_neighbors at 0 and at n_points + 1 (ERR_INVALID_INPUT), each naming itself. The last valid
    !| values, d = n = k = 1 and k = n, are test_kd_knn_query_single_point and
    !| test_kd_knn_query_values.
    subroutine test_kd_knn_query_rejects_dimensions_and_k()
        real(real64) :: points(2, 3), query(2)
        integer(int32) :: order(2), kd_indices(3)

        points = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
        query = [0.0_real64, 0.0_real64]
        order = [1, 2]
        kd_indices = [1, 2, 3]
        call check_refused(points, 0_int32, 3_int32, kd_indices, order, query, 1_int32, ERR_EMPTY_INPUT, &
                           ARG_N_DIMENSIONS, "test_kd_knn_query_rejects_dimensions_and_k: n_dimensions 0")
        call check_refused(points, -1_int32, 3_int32, kd_indices, order, query, 1_int32, ERR_INVALID_INPUT, &
                           ARG_N_DIMENSIONS, "test_kd_knn_query_rejects_dimensions_and_k: n_dimensions -1")
        call check_refused(points, 2_int32, 0_int32, kd_indices, order, query, 1_int32, ERR_EMPTY_INPUT, &
                           ARG_N_POINTS, "test_kd_knn_query_rejects_dimensions_and_k: n_points 0")
        call check_refused(points, 2_int32, -1_int32, kd_indices, order, query, 1_int32, ERR_INVALID_INPUT, &
                           ARG_N_POINTS, "test_kd_knn_query_rejects_dimensions_and_k: n_points -1")
        call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 0_int32, ERR_INVALID_INPUT, &
                           ARG_K_NEIGHBORS, "test_kd_knn_query_rejects_dimensions_and_k: k 0")
        call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 4_int32, ERR_INVALID_INPUT, &
                           ARG_K_NEIGHBORS, "test_kd_knn_query_rejects_dimensions_and_k: k n + 1")
    end subroutine test_kd_knn_query_rejects_dimensions_and_k

    !> Each input refused on its own, naming itself: a kd_indices entry 0 or n + 1, first or last
    !| (ERR_INVALID_INPUT); a dimension_order entry 0 or d + 1 (ERR_INVALID_INPUT); NaN, +Inf, -Inf
    !| in query_point or in points, first or last coordinate (ERR_NAN_INF). The valid neighbours of
    !| these bounds (1 and n, 1 and d, any finite value) are test_kd_knn_query_values.
    subroutine test_kd_knn_query_rejects_bad_inputs()
        real(real64) :: points(2, 3), query(2)
        integer(int32) :: order(2), kd_indices(3), position, bad_value, i_value

        do position = 1, 3, 2
            do bad_value = 0, 4, 4
                call reset()
                kd_indices(position) = bad_value
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1_int32, ERR_INVALID_INPUT, &
                                   ARG_KD_INDICES, "test_kd_knn_query_rejects_bad_inputs: kd_indices("//position// &
                                   ") = "//bad_value)
            end do
        end do
        do position = 1, 2
            do bad_value = 0, 3, 3
                call reset()
                order(position) = bad_value
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1_int32, ERR_INVALID_INPUT, &
                                   ARG_DIMENSION_ORDER, "test_kd_knn_query_rejects_bad_inputs: dimension_order("// &
                                   position//") = "//bad_value)
            end do
        end do
        do i_value = 1, N_NON_FINITE
            do position = 1, 2
                call reset()
                query(position) = non_finite_value(i_value)
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1_int32, ERR_NAN_INF, &
                                   ARG_QUERY_POINT, "test_kd_knn_query_rejects_bad_inputs: query_point("//position// &
                                   ") = "//trim(NON_FINITE_NAMES(i_value)))
            end do
            do position = 1, 6, 5
                call reset()
                call set_coordinate(points, position, non_finite_value(i_value))
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1_int32, ERR_NAN_INF, &
                                   ARG_POINTS, "test_kd_knn_query_rejects_bad_inputs: points, coordinate "//position// &
                                   " = "//trim(NON_FINITE_NAMES(i_value)))
            end do
        end do

    contains

        !> Valid inputs: the index the build makes of three points on a line (1-D order by x).
        subroutine reset()
            points = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
            query = [0.0_real64, 0.0_real64]
            order = [1, 2]
            kd_indices = [1, 2, 3]
        end subroutine reset
    end subroutine test_kd_knn_query_rejects_bad_inputs
end module mod_test_kd_knn_query

!> The cases of the three range queries, `kd_range_query_mask`, `kd_range_query_list` and
!| `kd_range_query_count`, both tiers each: the points whose `distance` from a query is at most
!| `radius`, as a mask, as a list of indices, as a count. One contract with three output shapes,
!| so one checker runs all six entry points and holds each to one expected mask: the mask exactly,
!| the list as n_found distinct indices of exactly the masked points, the count. The expert tiers
!| get a stack holding garbage. Arguments are numbered as the wrappers' dummies: points 1,
!| n_dimensions 2, n_points 3, kd_indices 4, dimension_order 5, query_point 6, radius 7.
!|
!| Not pinned: the order of the list, `neighbors` past `n_found`, the outputs after a refusal
!| (undocumented), and what an index that is no k-d tree of the points, or was built with another
!| dimension order, gives (the contract asks for the index the build made).
module mod_test_kd_range_query
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_kd_tree, only: kd_knn_query, kd_range_query_mask, kd_range_query_mask_expert, kd_range_query_list, &
                           kd_range_query_list_expert, kd_range_query_count, kd_range_query_count_expert
    use f42_kd_tree_impl, only: KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH
    use f42_vector_impl, only: distance
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_kd_tree_fixtures, only: N_PYTHAGOREAN, PYTHAGOREAN_POINTS, PYTHAGOREAN_DISTANCES, ORIGIN_2D, &
                                             N_SHAPES, N_SIZES, SIZES, N_DIMENSION_COUNTS, DIMENSION_COUNTS, N_ORDERS, &
                                             N_QUERIES, fill_shape, make_order, make_query, set_name, build, set_coordinate, &
                                             brute_within, UNWRITTEN_INT, N_NON_FINITE, NON_FINITE_NAMES, &
                                             non_finite_value
    implicit none
    private
    public :: get_all_tests_kd_range_query

    integer(int32), parameter :: ARG_POINTS = 1, ARG_N_DIMENSIONS = 2, ARG_N_POINTS = 3, ARG_KD_INDICES = 4, &
                                 ARG_DIMENSION_ORDER = 5, ARG_QUERY_POINT = 6, ARG_RADIUS = 7

    !> The six entry points, as `range_through` takes them.
    integer(int32), parameter :: N_ENTRY_POINTS = 6, MASK_PLAIN = 1, MASK_EXPERT = 2, LIST_PLAIN = 3, LIST_EXPERT = 4, &
                                 COUNT_PLAIN = 5, COUNT_EXPERT = 6
    character(*), parameter :: ENTRY_NAMES(N_ENTRY_POINTS) = [" (mask, plain)  ", " (mask, expert) ", &
                                                              " (list, plain)  ", " (list, expert) ", &
                                                              " (count, plain) ", " (count, expert)"]

contains

    !> Every case of the three range queries and their expert tiers.
    function get_all_tests_kd_range_query() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(13))
        all_tests(1) = test_case("test_kd_range_query_values", test_kd_range_query_values)
        all_tests(2) = test_case("test_kd_range_query_knn_distance_as_radius", test_kd_range_query_knn_distance_as_radius)
        all_tests(3) = test_case("test_kd_range_query_rounded_boundary", test_kd_range_query_rounded_boundary)
        all_tests(4) = test_case("test_kd_range_query_zero_radius", test_kd_range_query_zero_radius)
        all_tests(5) = test_case("test_kd_range_query_no_match", test_kd_range_query_no_match)
        all_tests(6) = test_case("test_kd_range_query_all_match", test_kd_range_query_all_match)
        all_tests(7) = test_case("test_kd_range_query_single_point", test_kd_range_query_single_point)
        all_tests(8) = test_case("test_kd_range_query_one_dimension", test_kd_range_query_one_dimension)
        all_tests(9) = test_case("test_kd_range_query_brute_force", test_kd_range_query_brute_force)
        all_tests(10) = test_case("test_kd_range_query_extremes", test_kd_range_query_extremes)
        all_tests(11) = test_case("test_kd_range_query_rejects_dimensions_and_radius", &
                                  test_kd_range_query_rejects_dimensions_and_radius)
        all_tests(12) = test_case("test_kd_range_query_rejects_bad_inputs", test_kd_range_query_rejects_bad_inputs)
        all_tests(13) = test_case("test_kd_range_query_expert_reuses_stack", test_kd_range_query_expert_reuses_stack)
    end function get_all_tests_kd_range_query

    !> Queries through entry point `entry`, which writes `in_radius_mask` (mask), `neighbors` and
    !| `n_found` (list) or `n_found` alone (count); the expert tiers get `stack` as it is.
    subroutine range_through(entry, points, n_dimensions, n_points, kd_indices, order, query, radius, stack, &
                             in_radius_mask, neighbors, n_found, ierr)
        integer(int32), intent(in) :: entry, n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, *), query(*), radius
        integer(int32), intent(in) :: kd_indices(*), order(*)
        integer(int32), intent(inout) :: stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH)
        logical(c_bool), intent(inout) :: in_radius_mask(*)
        integer(int32), intent(inout) :: neighbors(*), n_found
        integer(int32), intent(out) :: ierr

        select case (entry)
        case (MASK_PLAIN)
            call kd_range_query_mask(points, n_dimensions, n_points, kd_indices, order, query, radius, in_radius_mask, ierr)
        case (MASK_EXPERT)
            call kd_range_query_mask_expert(points, n_dimensions, n_points, kd_indices, order, query, radius, stack, &
                                            in_radius_mask, ierr)
        case (LIST_PLAIN)
            call kd_range_query_list(points, n_dimensions, n_points, kd_indices, order, query, radius, neighbors, &
                                     n_found, ierr)
        case (LIST_EXPERT)
            call kd_range_query_list_expert(points, n_dimensions, n_points, kd_indices, order, query, radius, stack, &
                                            neighbors, n_found, ierr)
        case (COUNT_PLAIN)
            call kd_range_query_count(points, n_dimensions, n_points, kd_indices, order, query, radius, n_found, ierr)
        case default
            call kd_range_query_count_expert(points, n_dimensions, n_points, kd_indices, order, query, radius, stack, &
                                             n_found, ierr)
        end select
    end subroutine range_through

    !> Runs all six entry points and checks each against `expected`: ierr OK; the mask equal to it
    !| (the mask starts as its negation, so an entry left unwritten shows); the list n_found =
    !| count(expected) distinct indices, each of a point `expected` holds; the count.
    subroutine check_range(points, n_dimensions, n_points, kd_indices, order, query, radius, expected, msg)
        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, n_points), query(n_dimensions), radius
        integer(int32), intent(in) :: kd_indices(n_points), order(n_dimensions)
        logical(c_bool), intent(in) :: expected(n_points)
        character(*), intent(in) :: msg
        integer(int32) :: stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbors(n_points), n_found, ierr, &
                          entry, n_expected, i
        logical(c_bool) :: in_radius_mask(n_points)

        n_expected = count(expected, kind=int32)
        do entry = 1, N_ENTRY_POINTS
            stack = UNWRITTEN_INT
            in_radius_mask = .not. expected
            neighbors = UNWRITTEN_INT
            n_found = UNWRITTEN_INT
            call range_through(entry, points, n_dimensions, n_points, kd_indices, order, query, radius, stack, &
                               in_radius_mask, neighbors, n_found, ierr)
            call assert_err(ierr, ERR_OK, msg//trim(ENTRY_NAMES(entry))//": ierr")
            select case (entry)
            case (MASK_PLAIN, MASK_EXPERT)
                call assert_equal_array_logical(in_radius_mask, expected, n_points, msg//trim(ENTRY_NAMES(entry)))
            case (LIST_PLAIN, LIST_EXPERT)
                call assert_equal_int(n_found, n_expected, msg//trim(ENTRY_NAMES(entry))//": n_found")
                if (n_found < 0 .or. n_found > n_points) cycle ! the checks below would read out of bounds
                call assert_unique_int(neighbors, n_found, msg//trim(ENTRY_NAMES(entry))//": distinct indices")
                do i = 1, n_found
                    call assert_in_range_int(neighbors(i), 1_int32, n_points, &
                                             msg//trim(ENTRY_NAMES(entry))//": index "//i//" in range")
                    ! the guard only keeps a failing index from reading out of bounds
                    if (neighbors(i) >= 1 .and. neighbors(i) <= n_points) then
                        call assert_true(expected(neighbors(i)), msg//trim(ENTRY_NAMES(entry))//": index "//i// &
                                         " = point "//neighbors(i)//" is within the radius")
                    end if
                end do
            case default
                call assert_equal_int(n_found, n_expected, msg//trim(ENTRY_NAMES(entry))//": neighbor_count")
            end select
        end do
    end subroutine check_range

    !> PYTHAGOREAN from the origin; a point at exactly the radius is inside. Radius 0: point 1;
    !| 1: points 1, 8; 4.9: 1, 8, 9; 5: also the two at 5, points 2 and 3; 5.1 the same; 13: also 4
    !| (10) and the two at 13, points 5 and 6; 16.9 the same; 17: every point.
    subroutine test_kd_range_query_values()
        real(real64) :: points(2, N_PYTHAGOREAN), query(2), radii(8)
        integer(int32) :: order(2), kd_indices(N_PYTHAGOREAN), i_radius
        logical(c_bool) :: expected(N_PYTHAGOREAN, 8)

        points = PYTHAGOREAN_POINTS
        query = ORIGIN_2D
        order = [1, 2]
        radii = [0.0_real64, 1.0_real64, 4.9_real64, 5.0_real64, 5.1_real64, 13.0_real64, 16.9_real64, 17.0_real64]
        expected = .false.
        expected([1], 1) = .true.
        expected([1, 8], 2) = .true.
        expected([1, 8, 9], 3) = .true.
        expected([1, 8, 9, 2, 3], 4) = .true.
        expected(:, 5) = expected(:, 4)
        expected([1, 8, 9, 2, 3, 4, 5, 6], 6) = .true.
        expected(:, 7) = expected(:, 6)
        expected(:, 8) = .true.
        call build(points, 2_int32, N_PYTHAGOREAN, order, kd_indices, "test_kd_range_query_values")
        do i_radius = 1, 8
            call check_range(points, 2_int32, N_PYTHAGOREAN, kd_indices, order, query, radii(i_radius), &
                             expected(:, i_radius), "test_kd_range_query_values: radius "//radii(i_radius))
        end do
    end subroutine test_kd_range_query_values

    !> A distance kd_knn_query reports, used as the radius, keeps that neighbour inside (F2). The
    !| points (0, 0) and (3, 2) from the origin: knn's k = 2 distances are 0 and sqrt(13), and with
    !| the larger as the radius all six entry points find both points. (Comparing squared distances,
    !| 13 against the radius squared, which rounds below 13, found only one.) Then over every data
    !| shape of the fixtures: with the radius set to the largest of the k distances knn reports,
    !| every one of the k neighbours knn returned is in the mask, and the six entry points equal the
    !| brute-force oracle.
    subroutine test_kd_range_query_knn_distance_as_radius()
        real(real64), allocatable :: points(:, :), query(:), distances(:)
        integer(int32), allocatable :: order(:), kd_indices(:), neighbors(:)
        logical(c_bool), allocatable :: expected(:), in_radius_mask(:)
        real(real64) :: pair(2, 2), pair_distances(2), radius
        integer(int32) :: pair_indices(2), pair_order(2), pair_neighbors(2), i_shape, i_size, i_dims, i_order, &
                          n_dimensions, n_points, i_query, k, i, ierr
        logical(c_bool) :: both(2)
        character(:), allocatable :: name

        pair = reshape([0.0_real64, 0.0_real64, 3.0_real64, 2.0_real64], [2, 2])
        pair_order = [1, 2]
        call build(pair, 2_int32, 2_int32, pair_order, pair_indices, "test_kd_range_query_knn_distance_as_radius: pair")
        call kd_knn_query(pair, 2_int32, 2_int32, pair_indices, pair_order, ORIGIN_2D, 2_int32, pair_neighbors, &
                          pair_distances, ierr)
        call assert_err(ierr, ERR_OK, "test_kd_range_query_knn_distance_as_radius: pair, knn ierr")
        radius = maxval(pair_distances)
        both = .true.
        call check_range(pair, 2_int32, 2_int32, pair_indices, pair_order, ORIGIN_2D, radius, both, &
                         "test_kd_range_query_knn_distance_as_radius: pair, radius "//radius)

        do i_shape = 1, N_SHAPES
            do i_dims = 1, N_DIMENSION_COUNTS
                n_dimensions = DIMENSION_COUNTS(i_dims)
                allocate (order(n_dimensions), query(n_dimensions))
                do i_size = 1, N_SIZES
                    n_points = SIZES(i_size)
                    allocate (points(n_dimensions, n_points), kd_indices(n_points), neighbors(n_points), &
                              distances(n_points), expected(n_points), in_radius_mask(n_points))
                    call fill_shape(i_shape, n_dimensions, n_points, points)
                    do i_order = 1, N_ORDERS
                        name = "test_kd_range_query_knn_distance_as_radius: "// &
                               set_name(i_shape, n_dimensions, n_points, i_order)
                        call make_order(i_order, n_dimensions, order)
                        call build(points, n_dimensions, n_points, order, kd_indices, name)
                        do i_query = 1, N_QUERIES
                            call make_query(i_shape, n_dimensions, n_points, points, i_query, query)
                            do k = 1, min(n_points, 3_int32)
                                call kd_knn_query(points, n_dimensions, n_points, kd_indices, order, query, k, &
                                                  neighbors, distances, ierr)
                                call assert_err(ierr, ERR_OK, name//": knn ierr")
                                radius = maxval(distances(1:k))
                                call kd_range_query_mask(points, n_dimensions, n_points, kd_indices, order, query, &
                                                         radius, in_radius_mask, ierr)
                                call assert_err(ierr, ERR_OK, name//": mask ierr")
                                do i = 1, k
                                    call assert_in_range_int(neighbors(i), 1_int32, n_points, name//", query "// &
                                                             i_query//", k "//k//": neighbour "//i//" in range")
                                    ! the guard only keeps a failing index from reading out of bounds
                                    if (neighbors(i) >= 1 .and. neighbors(i) <= n_points) then
                                        call assert_true(in_radius_mask(neighbors(i)), name//", query "//i_query// &
                                                         ", k "//k//": neighbour "//neighbors(i)//" inside")
                                    end if
                                end do
                                call brute_within(points, n_dimensions, n_points, query, radius, expected)
                                call check_range(points, n_dimensions, n_points, kd_indices, order, query, radius, &
                                                 expected, name//", query "//i_query//", k "//k)
                            end do
                        end do
                    end do
                    deallocate (points, kd_indices, neighbors, distances, expected, in_radius_mask)
                end do
                deallocate (order, query)
            end do
        end do
    end subroutine test_kd_range_query_knn_distance_as_radius

    !> #236's rounding fixture: (0.1, 0.6) is at distance 0.6082762530298219 from the origin, and
    !| that radius squared rounds below the point's squared distance, so a squared comparison drops
    !| it. The case first checks that the fixture is on that edge, then that the point is inside, as
    !| is (0, 0), while (0.1, 0.61) and (1, 1) are outside.
    subroutine test_kd_range_query_rounded_boundary()
        !> sqrt(0.1**2 + 0.6**2) in real64, the distance from the origin to point 1
        real(real64), parameter :: RADIUS = 0.6082762530298219_real64
        real(real64) :: points(2, 4), query(2)
        integer(int32) :: order(2), kd_indices(4)
        logical(c_bool) :: expected(4)

        points = reshape([0.1_real64, 0.6_real64, 0.0_real64, 0.0_real64, 0.1_real64, 0.61_real64, 1.0_real64, &
                          1.0_real64], [2, 4])
        query = ORIGIN_2D
        order = [1, 2]
        call assert_equal_real(distance(query, points(:, 1)), RADIUS, 0.0_real64, &
                               "test_kd_range_query_rounded_boundary: point 1 lies on the radius")
        call assert_true(RADIUS*RADIUS < 0.1_real64**2 + 0.6_real64**2, "test_kd_range_query_rounded_boundary: "// &
                         "the radius squared rounds below")
        expected = [.true., .true., .false., .false.]
        call build(points, 2_int32, 4_int32, order, kd_indices, "test_kd_range_query_rounded_boundary")
        call check_range(points, 2_int32, 4_int32, kd_indices, order, query, RADIUS, expected, &
                         "test_kd_range_query_rounded_boundary")
    end subroutine test_kd_range_query_rounded_boundary

    !> Radius 0 finds exact duplicates of the query only: three copies of (0, 0) among (1, 0) and
    !| (0, 1). A radius of -0.0 is 0 (it passes DM_MIN(0)) and finds the same.
    subroutine test_kd_range_query_zero_radius()
        real(real64) :: points(2, 5), query(2)
        integer(int32) :: order(2), kd_indices(5)
        logical(c_bool) :: expected(5)

        points = reshape([0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, &
                          1.0_real64, 0.0_real64, 0.0_real64], [2, 5])
        query = ORIGIN_2D
        order = [1, 2]
        expected = [.true., .false., .true., .false., .true.]
        call build(points, 2_int32, 5_int32, order, kd_indices, "test_kd_range_query_zero_radius")
        call check_range(points, 2_int32, 5_int32, kd_indices, order, query, 0.0_real64, expected, &
                         "test_kd_range_query_zero_radius: 0")
        call check_range(points, 2_int32, 5_int32, kd_indices, order, query, -0.0_real64, expected, &
                         "test_kd_range_query_zero_radius: -0")
    end subroutine test_kd_range_query_zero_radius

    !> The unit square's corners from (100, 100), radius 0.5: nothing (the mask all false, an empty
    !| list, a count of 0).
    subroutine test_kd_range_query_no_match()
        real(real64) :: points(2, 4), query(2)
        integer(int32) :: order(2), kd_indices(4)
        logical(c_bool) :: expected(4)

        points = reshape([0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, &
                          1.0_real64], [2, 4])
        query = [100.0_real64, 100.0_real64]
        order = [1, 2]
        expected = .false.
        call build(points, 2_int32, 4_int32, order, kd_indices, "test_kd_range_query_no_match")
        call check_range(points, 2_int32, 4_int32, kd_indices, order, query, 0.5_real64, expected, &
                         "test_kd_range_query_no_match")
    end subroutine test_kd_range_query_no_match

    !> Every point within radius 10 of the origin (the farthest, (2, 2), is at 2.83), and within
    !| radius huge.
    subroutine test_kd_range_query_all_match()
        real(real64) :: points(2, 5), query(2)
        integer(int32) :: order(2), kd_indices(5)
        logical(c_bool) :: expected(5)

        points = reshape([-2.0_real64, -2.0_real64, -1.0_real64, 1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, &
                          -1.0_real64, 2.0_real64, 2.0_real64], [2, 5])
        query = ORIGIN_2D
        order = [1, 2]
        expected = .true.
        call build(points, 2_int32, 5_int32, order, kd_indices, "test_kd_range_query_all_match")
        call check_range(points, 2_int32, 5_int32, kd_indices, order, query, 10.0_real64, expected, &
                         "test_kd_range_query_all_match: radius 10")
        call check_range(points, 2_int32, 5_int32, kd_indices, order, query, huge(1.0_real64), expected, &
                         "test_kd_range_query_all_match: radius huge")
    end subroutine test_kd_range_query_all_match

    !> One point, (2, -1) (n_points 1, its last valid value): radius 0 from the point itself finds
    !| it, radius 0 from (10, 10) does not, radius 5 from (5, 3) finds it on the boundary.
    subroutine test_kd_range_query_single_point()
        real(real64) :: points(2, 1), query(2)
        integer(int32) :: order(2), kd_indices(1)
        logical(c_bool) :: expected(1)

        points(:, 1) = [2.0_real64, -1.0_real64]
        order = [1, 2]
        call build(points, 2_int32, 1_int32, order, kd_indices, "test_kd_range_query_single_point")
        query = [2.0_real64, -1.0_real64]
        expected = .true.
        call check_range(points, 2_int32, 1_int32, kd_indices, order, query, 0.0_real64, expected, &
                         "test_kd_range_query_single_point: on the point")
        query = [10.0_real64, 10.0_real64]
        expected = .false.
        call check_range(points, 2_int32, 1_int32, kd_indices, order, query, 0.0_real64, expected, &
                         "test_kd_range_query_single_point: away")
        query = [5.0_real64, 3.0_real64]
        expected = .true.
        call check_range(points, 2_int32, 1_int32, kd_indices, order, query, 5.0_real64, expected, &
                         "test_kd_range_query_single_point: on the boundary")
    end subroutine test_kd_range_query_single_point

    !> The whole numbers 0 to 200 on a line, from 73.25 with radius 10.25 (#236's case): exactly
    !| 63 to 83, both ends inside (73.25 - 10.25 = 63 and 73.25 + 10.25 = 83.5, so 83 is the last).
    subroutine test_kd_range_query_one_dimension()
        integer(int32), parameter :: N_POINTS = 201
        real(real64) :: points(1, N_POINTS), query(1)
        integer(int32) :: order(1), kd_indices(N_POINTS), i_point
        logical(c_bool) :: expected(N_POINTS)

        do i_point = 1, N_POINTS
            points(1, i_point) = real(i_point - 1, real64)
            expected(i_point) = i_point - 1 >= 63 .and. i_point - 1 <= 83
        end do
        query = [73.25_real64]
        order = [1]
        call build(points, 1_int32, N_POINTS, order, kd_indices, "test_kd_range_query_one_dimension")
        call check_range(points, 1_int32, N_POINTS, kd_indices, order, query, 10.25_real64, expected, &
                         "test_kd_range_query_one_dimension")
    end subroutine test_kd_range_query_one_dimension

    !> Every data shape, point count, dimension count and dimension order of the fixtures, queries
    !| on and off data points, radii 0, 0.5, 1 and 100, and the distances of three data points from
    !| the query, which put a point exactly on the radius: the six entry points against the
    !| brute-force oracle. The near-axis and extreme shapes put points where a pruning bound that
    !| disagreed with `distance` by one rounding would drop a point on the boundary.
    subroutine test_kd_range_query_brute_force()
        real(real64), allocatable :: points(:, :), query(:)
        integer(int32), allocatable :: order(:), kd_indices(:)
        logical(c_bool), allocatable :: expected(:)
        real(real64) :: radii(7)
        integer(int32) :: i_shape, i_size, i_dims, i_order, n_dimensions, n_points, i_query, i_radius
        character(:), allocatable :: name

        do i_shape = 1, N_SHAPES
            do i_dims = 1, N_DIMENSION_COUNTS
                n_dimensions = DIMENSION_COUNTS(i_dims)
                allocate (order(n_dimensions), query(n_dimensions))
                do i_size = 1, N_SIZES
                    n_points = SIZES(i_size)
                    allocate (points(n_dimensions, n_points), kd_indices(n_points), expected(n_points))
                    call fill_shape(i_shape, n_dimensions, n_points, points)
                    do i_order = 1, N_ORDERS
                        name = "test_kd_range_query_brute_force: "//set_name(i_shape, n_dimensions, n_points, i_order)
                        call make_order(i_order, n_dimensions, order)
                        call build(points, n_dimensions, n_points, order, kd_indices, name)
                        do i_query = 1, N_QUERIES
                            call make_query(i_shape, n_dimensions, n_points, points, i_query, query)
                            radii(1:4) = [0.0_real64, 0.5_real64, 1.0_real64, 100.0_real64]
                            radii(5) = distance(query, points(:, 1))
                            radii(6) = distance(query, points(:, 1 + n_points/2))
                            radii(7) = distance(query, points(:, n_points))
                            do i_radius = 1, 7
                                call brute_within(points, n_dimensions, n_points, query, radii(i_radius), expected)
                                call check_range(points, n_dimensions, n_points, kd_indices, order, query, &
                                                 radii(i_radius), expected, name//", query "//i_query//", radius "// &
                                                 radii(i_radius))
                            end do
                        end do
                    end do
                    deallocate (points, kd_indices, expected)
                end do
                deallocate (order, query)
            end do
        end do
    end subroutine test_kd_range_query_brute_force

    !> Coordinates whose squared differences overflow or underflow are measured right (#223's k-d
    !| row). From 0 on a line: 2e154 and 1e155, radius 5e154, finds only 2e154 (squared, both
    !| distances and the radius overflowed to +Inf, and both were inside); 1e-170 and 3e-170,
    !| radius 2e-170, finds only 1e-170 (squared, all three underflowed to 0, and both were inside).
    subroutine test_kd_range_query_extremes()
        real(real64) :: points(1, 2), query(1)
        integer(int32) :: order(1), kd_indices(2)
        logical(c_bool) :: expected(2)

        query = [0.0_real64]
        order = [1]
        expected = [.true., .false.]
        points(1, :) = [2.0e154_real64, 1.0e155_real64]
        call build(points, 1_int32, 2_int32, order, kd_indices, "test_kd_range_query_extremes: large")
        call check_range(points, 1_int32, 2_int32, kd_indices, order, query, 5.0e154_real64, expected, &
                         "test_kd_range_query_extremes: large")
        points(1, :) = [1.0e-170_real64, 3.0e-170_real64]
        call build(points, 1_int32, 2_int32, order, kd_indices, "test_kd_range_query_extremes: tiny")
        call check_range(points, 1_int32, 2_int32, kd_indices, order, query, 2.0e-170_real64, expected, &
                         "test_kd_range_query_extremes: tiny")
    end subroutine test_kd_range_query_extremes

    !> Checks that all six entry points refuse with `code`, naming argument `arg_pos`.
    subroutine check_refused(points, n_dimensions, n_points, kd_indices, order, query, radius, code, arg_pos, msg)
        integer(int32), intent(in) :: n_dimensions, n_points, code, arg_pos
        real(real64), intent(in) :: points(*), query(*), radius
        integer(int32), intent(in) :: kd_indices(*), order(*)
        character(*), intent(in) :: msg
        integer(int32) :: stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), neighbors(max(n_points, 1)), n_found, &
                          ierr, entry
        logical(c_bool) :: in_radius_mask(max(n_points, 1))

        do entry = 1, N_ENTRY_POINTS
            call range_through(entry, points, n_dimensions, n_points, kd_indices, order, query, radius, stack, &
                               in_radius_mask, neighbors, n_found, ierr)
            call assert_err(ierr, code, msg//trim(ENTRY_NAMES(entry)), arg_pos)
        end do
    end subroutine check_refused

    !> n_dimensions and n_points are refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT);
    !| radius at -1 and at -tiny, the negative normal number nearest 0 (ERR_INVALID_INPUT), and at NaN and
    !| +Inf (ERR_NAN_INF); each naming itself, in all six entry points. The last valid values, d = n
    !| = 1 and radius 0, are test_kd_range_query_single_point and test_kd_range_query_zero_radius.
    subroutine test_kd_range_query_rejects_dimensions_and_radius()
        real(real64) :: points(2, 3), query(2)
        integer(int32) :: order(2), kd_indices(3), i_value

        points = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
        query = ORIGIN_2D
        order = [1, 2]
        kd_indices = [1, 2, 3]
        call check_refused(points, 0_int32, 3_int32, kd_indices, order, query, 1.0_real64, ERR_EMPTY_INPUT, &
                           ARG_N_DIMENSIONS, "test_kd_range_query_rejects_dimensions_and_radius: n_dimensions 0")
        call check_refused(points, -1_int32, 3_int32, kd_indices, order, query, 1.0_real64, ERR_INVALID_INPUT, &
                           ARG_N_DIMENSIONS, "test_kd_range_query_rejects_dimensions_and_radius: n_dimensions -1")
        call check_refused(points, 2_int32, 0_int32, kd_indices, order, query, 1.0_real64, ERR_EMPTY_INPUT, &
                           ARG_N_POINTS, "test_kd_range_query_rejects_dimensions_and_radius: n_points 0")
        call check_refused(points, 2_int32, -1_int32, kd_indices, order, query, 1.0_real64, ERR_INVALID_INPUT, &
                           ARG_N_POINTS, "test_kd_range_query_rejects_dimensions_and_radius: n_points -1")
        call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, -1.0_real64, ERR_INVALID_INPUT, &
                           ARG_RADIUS, "test_kd_range_query_rejects_dimensions_and_radius: radius -1")
        call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, -tiny(1.0_real64), ERR_INVALID_INPUT, &
                           ARG_RADIUS, "test_kd_range_query_rejects_dimensions_and_radius: radius -tiny")
        do i_value = 1, 2
            call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, non_finite_value(i_value), &
                               ERR_NAN_INF, ARG_RADIUS, "test_kd_range_query_rejects_dimensions_and_radius: radius "// &
                               trim(NON_FINITE_NAMES(i_value)))
        end do
    end subroutine test_kd_range_query_rejects_dimensions_and_radius

    !> Each input refused on its own, naming itself, in all six entry points: a kd_indices entry 0
    !| or n + 1, first or last (ERR_INVALID_INPUT); a dimension_order entry 0 or d + 1
    !| (ERR_INVALID_INPUT); NaN, +Inf, -Inf in query_point or in points, first or last coordinate
    !| (ERR_NAN_INF).
    subroutine test_kd_range_query_rejects_bad_inputs()
        real(real64) :: points(2, 3), query(2)
        integer(int32) :: order(2), kd_indices(3), position, bad_value, i_value

        do position = 1, 3, 2
            do bad_value = 0, 4, 4
                call reset()
                kd_indices(position) = bad_value
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1.0_real64, ERR_INVALID_INPUT, &
                                   ARG_KD_INDICES, "test_kd_range_query_rejects_bad_inputs: kd_indices("//position// &
                                   ") = "//bad_value)
            end do
        end do
        do position = 1, 2
            do bad_value = 0, 3, 3
                call reset()
                order(position) = bad_value
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1.0_real64, ERR_INVALID_INPUT, &
                                   ARG_DIMENSION_ORDER, "test_kd_range_query_rejects_bad_inputs: dimension_order("// &
                                   position//") = "//bad_value)
            end do
        end do
        do i_value = 1, N_NON_FINITE
            do position = 1, 2
                call reset()
                query(position) = non_finite_value(i_value)
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1.0_real64, ERR_NAN_INF, &
                                   ARG_QUERY_POINT, "test_kd_range_query_rejects_bad_inputs: query_point("//position// &
                                   ") = "//trim(NON_FINITE_NAMES(i_value)))
            end do
            do position = 1, 6, 5
                call reset()
                call set_coordinate(points, position, non_finite_value(i_value))
                call check_refused(points, 2_int32, 3_int32, kd_indices, order, query, 1.0_real64, ERR_NAN_INF, &
                                   ARG_POINTS, "test_kd_range_query_rejects_bad_inputs: points, coordinate "// &
                                   position//" = "//trim(NON_FINITE_NAMES(i_value)))
            end do
        end do

    contains

        !> Valid inputs: three points and the index the build makes of them.
        subroutine reset()
            points = reshape([1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, 5.0_real64, 6.0_real64], [2, 3])
            query = ORIGIN_2D
            order = [1, 2]
            kd_indices = [1, 2, 3]
        end subroutine reset
    end subroutine test_kd_range_query_rejects_bad_inputs

    !> The expert tiers allocate nothing: one stack serves PYTHAGOREAN queries at radius 5 and then
    !| at 13, through the mask, list and count, and every answer is right (#236's "dirty stack" case).
    subroutine test_kd_range_query_expert_reuses_stack()
        real(real64) :: points(2, N_PYTHAGOREAN), query(2), radius
        integer(int32) :: order(2), kd_indices(N_PYTHAGOREAN), stack(KD_STACK_ENTRY_SIZE, KD_TRAVERSAL_STACK_DEPTH), &
                          neighbors(N_PYTHAGOREAN), n_found, ierr, i_radius, entry
        logical(c_bool) :: in_radius_mask(N_PYTHAGOREAN), expected(N_PYTHAGOREAN)

        points = PYTHAGOREAN_POINTS
        query = ORIGIN_2D
        order = [1, 2]
        call build(points, 2_int32, N_PYTHAGOREAN, order, kd_indices, "test_kd_range_query_expert_reuses_stack")
        stack = UNWRITTEN_INT
        do i_radius = 1, 2
            radius = merge(5.0_real64, 13.0_real64, i_radius == 1)
            expected = PYTHAGOREAN_DISTANCES <= radius
            do entry = MASK_EXPERT, COUNT_EXPERT, 2
                in_radius_mask = .not. expected
                n_found = UNWRITTEN_INT
                call range_through(entry, points, 2_int32, N_PYTHAGOREAN, kd_indices, order, query, radius, stack, &
                                   in_radius_mask, neighbors, n_found, ierr)
                call assert_err(ierr, ERR_OK, "test_kd_range_query_expert_reuses_stack: radius "//radius// &
                                trim(ENTRY_NAMES(entry))//": ierr")
                if (entry == MASK_EXPERT) then
                    call assert_equal_array_logical(in_radius_mask, expected, N_PYTHAGOREAN, &
                                                    "test_kd_range_query_expert_reuses_stack: radius "//radius)
                else
                    call assert_equal_int(n_found, count(expected, kind=int32), &
                                          "test_kd_range_query_expert_reuses_stack: radius "//radius// &
                                          trim(ENTRY_NAMES(entry)))
                end if
            end do
        end do
    end subroutine test_kd_range_query_expert_reuses_stack
end module mod_test_kd_range_query

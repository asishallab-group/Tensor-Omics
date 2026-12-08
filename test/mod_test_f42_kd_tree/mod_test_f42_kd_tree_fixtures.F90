!> What the children of the `f42_kd_tree` suite share: the hand-workable point sets, the
!| generated data shapes the brute-force cases sweep, the brute-force oracles, the k-d invariant
!| checker, the values an output holds before a call, and the three non-finite values every
!| procedure has to refuse.
!|
!| The oracles measure with `f42_vector_impl`'s `distance`, the metric the queries use: the
!| brute-force cases test the tree and its pruning, not the metric. The metric itself is pinned
!| by the hand-derived `PYTHAGOREAN` distances and by the rounding and extreme fixtures of the
!| children.
module mod_test_f42_kd_tree_fixtures
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_kd_tree, only: build_kd_index
    use f42_vector_impl, only: distance
    use tox_errors, only: ERR_OK
    implicit none
    private
    public :: N_PYTHAGOREAN, PYTHAGOREAN_POINTS, PYTHAGOREAN_DISTANCES, ORIGIN_2D
    public :: N_SHAPES, SHAPE_NAMES, SHAPE_ORGAN_PIPE, N_SIZES, SIZES, N_DIMENSION_COUNTS, DIMENSION_COUNTS
    public :: N_ORDERS, ORDER_NAMES, N_QUERIES, fill_shape, make_order, make_query, set_name
    public :: build, check_kd_invariant, set_coordinate, brute_within, brute_sorted_distances, sort_reals, sort_ints
    public :: UNWRITTEN_INT, UNWRITTEN_REAL, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value

    !> How many points `PYTHAGOREAN_POINTS` holds.
    integer(int32), parameter :: N_PYTHAGOREAN = 9
    !> Nine 2-D points with whole-number distances from the origin, so every knn and range result
    !| can be read off by hand, and a radius equal to a distance sits exactly on a point: (0, 0) at
    !| 0, (3, 4) and (-4, -3) at 5 (a tie), (6, 8) at 10, (5, 12) and (-12, 5) at 13 (a tie),
    !| (8, 15) at 17, (1, 0) at 1, (0, -2) at 2. Every square sum is a perfect square, so the
    !| distances are exact in floating point.
    real(real64), parameter :: PYTHAGOREAN_POINTS(2, N_PYTHAGOREAN) = reshape([ &
                               0.0_real64, 0.0_real64, 3.0_real64, 4.0_real64, -4.0_real64, -3.0_real64, &
                               6.0_real64, 8.0_real64, 5.0_real64, 12.0_real64, -12.0_real64, 5.0_real64, &
                               8.0_real64, 15.0_real64, 1.0_real64, 0.0_real64, 0.0_real64, -2.0_real64], &
                               [2, N_PYTHAGOREAN])
    !> The distance of each `PYTHAGOREAN_POINTS` point from the origin, in point order.
    real(real64), parameter :: PYTHAGOREAN_DISTANCES(N_PYTHAGOREAN) = [0.0_real64, 5.0_real64, 5.0_real64, &
                                                                       10.0_real64, 13.0_real64, 13.0_real64, &
                                                                       17.0_real64, 1.0_real64, 2.0_real64]
    !> The query point of the `PYTHAGOREAN` cases.
    real(real64), parameter :: ORIGIN_2D(2) = [0.0_real64, 0.0_real64]

    !> The data shapes `fill_shape` generates (the design's probe p02, plus two for the pruning):
    !| uniform; an integer grid with ties and duplicates; all points equal; sorted along every
    !| axis; reverse sorted; one axis constant; points on the axes with tiny or no off-axis
    !| components, whose distances round to their axis differences (what pruning compares);
    !| magnitudes from 1e-300 to 1e300, whose squares would overflow or underflow unscaled; and
    !| the organ pipe that sends the build's quickselect to its heapsort fallback.
    integer(int32), parameter :: N_SHAPES = 9, SHAPE_UNIFORM = 1, SHAPE_GRID = 2, SHAPE_ALL_EQUAL = 3, &
                                 SHAPE_SORTED = 4, SHAPE_REVERSE = 5, SHAPE_CONSTANT_AXIS = 6, SHAPE_NEAR_AXIS = 7, &
                                 SHAPE_EXTREMES = 8, SHAPE_ORGAN_PIPE = 9
    character(*), parameter :: SHAPE_NAMES(N_SHAPES) = ["uniform      ", "grid         ", "all equal    ", &
                                                        "sorted       ", "reverse      ", "constant axis", &
                                                        "near axis    ", "extremes     ", "organ pipe   "]
    !> The point counts and dimension counts the brute-force cases sweep.
    integer(int32), parameter :: N_SIZES = 7, SIZES(N_SIZES) = [1, 2, 3, 5, 17, 64, 300]
    integer(int32), parameter :: N_DIMENSION_COUNTS = 4, DIMENSION_COUNTS(N_DIMENSION_COUNTS) = [1, 2, 3, 7]
    !> The dimension orders: 1, 2, ..., d; d, ..., 1; and every split on axis 1 (allowed, it only
    !| prunes worse).
    integer(int32), parameter :: N_ORDERS = 3
    character(*), parameter :: ORDER_NAMES(N_ORDERS) = ["identity", "reversed", "all 1   "]
    !> Queries per data set: the first `min(n, 4)` on data points, the rest off them.
    integer(int32), parameter :: N_QUERIES = 7

    !> What an integer output (an index, a count) holds before a call, so that a procedure that
    !| never writes it shows. No expected value in this suite equals it.
    integer(int32), parameter :: UNWRITTEN_INT = -777_int32
    !> What a real output holds before a call; no expected value equals it either.
    real(real64), parameter :: UNWRITTEN_REAL = -777.0_real64

    !> How many non-finite values `non_finite_value` hands out.
    integer(int32), parameter :: N_NON_FINITE = 3
    !> The names of the non-finite values, for the assertion messages.
    character(*), parameter :: NON_FINITE_NAMES(N_NON_FINITE) = ["NaN ", "+Inf", "-Inf"]

    !> The state of the generator, a Lehmer (MINSTD) sequence: deterministic on every compiler,
    !| unlike `random_number` after `random_seed()`. `fill_shape` reseeds it from the data set.
    integer(int64), save :: generator_state = 1_int64

contains

    !> The next number of the generator, in (0, 1). MINSTD: state*48271 mod (2**31 - 1); the
    !| product stays below 2**47, so int64 holds it.
    function next_uniform() result(value)
        real(real64) :: value

        generator_state = modulo(generator_state*48271_int64, 2147483647_int64)
        value = real(generator_state, real64)/2147483647.0_real64
    end function next_uniform

    !> Point `i_point` of shape `i_shape` with `n_dimensions` coordinates, in a set of `n_points`.
    !| Shapes that draw numbers take them from the generator.
    subroutine draw_point(i_shape, n_dimensions, n_points, i_point, point)
        integer(int32), intent(in) :: i_shape, n_dimensions, n_points, i_point
        real(real64), intent(out) :: point(n_dimensions)
        !> The decimal exponents `SHAPE_EXTREMES` scales a point by.
        integer(int32), parameter :: EXTREME_EXPONENTS(6) = [-300, -170, -1, 0, 160, 300]
        integer(int32) :: i_dim, main_axis
        real(real64) :: magnitude

        main_axis = 1 + mod(i_point, n_dimensions)
        magnitude = 10.0_real64**EXTREME_EXPONENTS(1 + int(6.0_real64*next_uniform()))
        do i_dim = 1, n_dimensions
            select case (i_shape)
            case (SHAPE_UNIFORM)
                point(i_dim) = 10.0_real64*next_uniform() - 5.0_real64
            case (SHAPE_GRID)
                point(i_dim) = real(int(5.0_real64*next_uniform()), real64)
            case (SHAPE_ALL_EQUAL)
                point(i_dim) = 1.5_real64
            case (SHAPE_SORTED)
                point(i_dim) = real(i_point, real64) + 0.1_real64*real(i_dim, real64)
            case (SHAPE_REVERSE)
                point(i_dim) = real(n_points - i_point, real64)
            case (SHAPE_CONSTANT_AXIS)
                point(i_dim) = 0.0_real64
                if (i_dim /= 1) point(i_dim) = next_uniform()
            case (SHAPE_NEAR_AXIS)
                ! one whole-number coordinate in -2..2; the others zero or a few ulps of it, so a
                ! point's distance from another on the same axis rounds to their axis difference
                if (i_dim == main_axis) then
                    point(i_dim) = real(int(5.0_real64*next_uniform()) - 2, real64)
                else if (next_uniform() < 0.3_real64) then
                    point(i_dim) = 0.0_real64
                else
                    point(i_dim) = (next_uniform() - 0.5_real64)*1.0e-15_real64
                end if
            case (SHAPE_EXTREMES)
                point(i_dim) = (2.0_real64*next_uniform() - 1.0_real64)*magnitude
            case default ! SHAPE_ORGAN_PIPE: 1, 2, ..., n/2, ..., 2, 1 on axis 1
                point(i_dim) = next_uniform()
                if (i_dim == 1) point(i_dim) = real(min(i_point, n_points + 1 - i_point), real64)
            end select
        end do
    end subroutine draw_point

    !> Fills `points` with `n_points` points of shape `i_shape`, the generator reseeded from the
    !| shape and the sizes, so every data set is the same in every run and on every compiler.
    subroutine fill_shape(i_shape, n_dimensions, n_points, points)
        integer(int32), intent(in) :: i_shape, n_dimensions, n_points
        real(real64), intent(out) :: points(n_dimensions, n_points)
        integer(int32) :: i_point

        generator_state = 1_int64 + modulo(int(i_shape, int64)*7919_int64 + int(n_dimensions, int64)*104729_int64 &
                                           + int(n_points, int64)*1299709_int64, 2147483646_int64)
        do i_point = 1, n_points
            call draw_point(i_shape, n_dimensions, n_points, i_point, points(:, i_point))
        end do
    end subroutine fill_shape

    !> Query `i_query` of a data set of shape `i_shape`: on data point 1, 8, 15, ... (mod n) for the
    !| first `min(n_points, 4)`; after that off the data, drawn from the shape where it draws
    !| numbers (so near-axis queries are near the axes, extreme ones extreme), else uniform in
    !| [-6, 6).
    subroutine make_query(i_shape, n_dimensions, n_points, points, i_query, query)
        integer(int32), intent(in) :: i_shape, n_dimensions, n_points, i_query
        real(real64), intent(in) :: points(n_dimensions, n_points)
        real(real64), intent(out) :: query(n_dimensions)
        integer(int32) :: i_dim

        if (i_query <= min(n_points, 4_int32)) then
            query = points(:, 1 + mod(7*(i_query - 1), n_points))
        else if (i_shape == SHAPE_NEAR_AXIS .or. i_shape == SHAPE_EXTREMES .or. i_shape == SHAPE_GRID) then
            call draw_point(i_shape, n_dimensions, n_points, n_points + i_query, query)
        else
            do i_dim = 1, n_dimensions
                query(i_dim) = 12.0_real64*next_uniform() - 6.0_real64
            end do
        end if
    end subroutine make_query

    !> Dimension order `i_order` for `n_dimensions` axes; see `ORDER_NAMES`.
    subroutine make_order(i_order, n_dimensions, order)
        integer(int32), intent(in) :: i_order, n_dimensions
        integer(int32), intent(out) :: order(n_dimensions)
        integer(int32) :: i_dim

        do i_dim = 1, n_dimensions
            select case (i_order)
            case (1)
                order(i_dim) = i_dim
            case (2)
                order(i_dim) = n_dimensions + 1 - i_dim
            case default
                order(i_dim) = 1
            end select
        end do
    end subroutine make_order

    !> The name of a data set, for the assertion messages.
    function set_name(i_shape, n_dimensions, n_points, i_order) result(name)
        integer(int32), intent(in) :: i_shape, n_dimensions, n_points, i_order
        character(:), allocatable :: name

        name = trim(SHAPE_NAMES(i_shape))//", d "//n_dimensions//", n "//n_points//", order "//trim(ORDER_NAMES(i_order))
    end function set_name

    !> Builds the index of `points` through the plain tier and asserts ierr OK.
    subroutine build(points, n_dimensions, n_points, order, kd_indices, msg)
        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, n_points)
        integer(int32), intent(in) :: order(n_dimensions)
        integer(int32), intent(out) :: kd_indices(n_points)
        character(*), intent(in) :: msg
        integer(int32) :: ierr

        kd_indices = UNWRITTEN_INT
        call build_kd_index(points, n_dimensions, n_points, kd_indices, order, ierr)
        call assert_err(ierr, ERR_OK, msg//": build ierr")
    end subroutine build

    !> Asserts the k-d invariant of `kd_indices` over every node of the implicit tree: the node of
    !| `kd_indices(left:right)` sits at `mid = left + (right - left)/2` and splits on axis
    !| `order(mod(depth, d) + 1)`; every point left of it is `<=` it on that axis, every point right
    !| `>=`. Reports the number of violations, so one assertion covers the whole tree. Entries out
    !| of range count as violations and are not read.
    subroutine check_kd_invariant(points, n_dimensions, n_points, kd_indices, order, msg)
        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, n_points)
        integer(int32), intent(in) :: kd_indices(n_points), order(n_dimensions)
        character(*), intent(in) :: msg
        integer(int32) :: n_violations, i_entry

        n_violations = 0
        do i_entry = 1, n_points
            if (kd_indices(i_entry) < 1 .or. kd_indices(i_entry) > n_points) n_violations = n_violations + 1
        end do
        if (n_violations == 0) call count_violations(1_int32, n_points, 0_int32)
        call assert_equal_int(n_violations, 0_int32, msg//": k-d invariant violations")

    contains

        recursive subroutine count_violations(left, right, depth)
            integer(int32), intent(in) :: left, right, depth
            integer(int32) :: mid, axis, i_entry

            if (right <= left) return
            axis = order(mod(depth, n_dimensions) + 1)
            mid = left + (right - left)/2
            do i_entry = left, mid - 1
                if (points(axis, kd_indices(i_entry)) > points(axis, kd_indices(mid))) n_violations = n_violations + 1
            end do
            do i_entry = mid + 1, right
                if (points(axis, kd_indices(i_entry)) < points(axis, kd_indices(mid))) n_violations = n_violations + 1
            end do
            call count_violations(left, mid - 1, depth + 1)
            call count_violations(mid + 1, right, depth + 1)
        end subroutine count_violations
    end subroutine check_kd_invariant

    !> The brute-force range oracle: `.true.` for every point whose `distance` from `query` is at
    !| most `radius`.
    subroutine brute_within(points, n_dimensions, n_points, query, radius, within)
        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, n_points), query(n_dimensions), radius
        logical(c_bool), intent(out) :: within(n_points)
        integer(int32) :: i_point

        do i_point = 1, n_points
            within(i_point) = distance(query, points(:, i_point)) <= radius
        end do
    end subroutine brute_within

    !> The brute-force knn oracle: the `distance` of every point from `query`, ascending. The k
    !| nearest neighbours' distances are its first k entries, whatever the ties.
    subroutine brute_sorted_distances(points, n_dimensions, n_points, query, sorted_distances)
        integer(int32), intent(in) :: n_dimensions, n_points
        real(real64), intent(in) :: points(n_dimensions, n_points), query(n_dimensions)
        real(real64), intent(out) :: sorted_distances(n_points)
        integer(int32) :: i_point

        do i_point = 1, n_points
            sorted_distances(i_point) = distance(query, points(:, i_point))
        end do
        call sort_reals(sorted_distances, n_points)
    end subroutine brute_sorted_distances

    !> Sorts the first `n` reals ascending, in place (insertion sort: the oracle has to be simple,
    !| not fast).
    subroutine sort_reals(values, n)
        integer(int32), intent(in) :: n
        real(real64), intent(inout) :: values(n)
        integer(int32) :: i, j
        real(real64) :: value

        do i = 2, n
            value = values(i)
            j = i - 1
            do while (j >= 1)
                if (values(j) <= value) exit
                values(j + 1) = values(j)
                j = j - 1
            end do
            values(j + 1) = value
        end do
    end subroutine sort_reals

    !> Sorts the first `n` integers ascending, in place.
    subroutine sort_ints(values, n)
        integer(int32), intent(in) :: n
        integer(int32), intent(inout) :: values(n)
        integer(int32) :: i, j, value

        do i = 2, n
            value = values(i)
            j = i - 1
            do while (j >= 1)
                if (values(j) <= value) exit
                values(j + 1) = values(j)
                j = j - 1
            end do
            values(j + 1) = value
        end do
    end subroutine sort_ints

    !> Sets coordinate `position` of `points`, counted in storage order (column-major), to `value`:
    !| position 1 is the first coordinate of the first point, size(points) the last of the last.
    subroutine set_coordinate(points, position, value)
        real(real64), intent(inout) :: points(:, :)
        integer(int32), intent(in) :: position
        real(real64), intent(in) :: value
        integer(int32) :: n_dimensions

        n_dimensions = size(points, 1, kind=int32)
        points(1 + modulo(position - 1, n_dimensions), 1 + (position - 1 - modulo(position - 1, n_dimensions))/ &
               n_dimensions) = value
    end subroutine set_coordinate

    !> The `i_value`-th non-finite value: NaN, +Inf, -Inf.
    function non_finite_value(i_value) result(value)
        integer(int32), intent(in) :: i_value
        real(real64) :: value

        select case (i_value)
        case (1)
            value = ieee_value(1.0_real64, ieee_quiet_nan)
        case (2)
            value = ieee_value(1.0_real64, ieee_positive_inf)
        case default
            value = ieee_value(1.0_real64, ieee_negative_inf)
        end select
    end function non_finite_value
end module mod_test_f42_kd_tree_fixtures

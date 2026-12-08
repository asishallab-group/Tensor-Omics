!> The `build_sorted_index` cases. The index is an argsort: 1-based positions into `values` such
!| that `values(sorted_indices)` ascends. Where the values are distinct the index is unique, and the
!| cases pin it exactly, read off by hand; where values are equal, only which positions hold them is
!| pinned, never their order (heapsort does not keep it), and -0.0 and 0.0 count as one value.
!| Arguments are numbered as the wrapper's dummies: values 1, n_values 2.
!|
!| Not pinned: `sorted_indices` after a refusal (undocumented), and the order of equal values.
module mod_test_build_sorted_index
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_sorted_index, only: build_sorted_index
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_sorted_index_fixtures, only: N_TEN, TEN_VALUES, TEN_INDEX, UNWRITTEN_INT, N_NON_FINITE, &
                                                  NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_build_sorted_index

    integer(int32), parameter :: ARG_VALUES = 1, ARG_N_VALUES = 2

contains

    !> Every case of `build_sorted_index`.
    function get_all_tests_build_sorted_index() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(11))
        all_tests(1) = test_case("test_build_sorted_index_values", test_build_sorted_index_values)
        all_tests(2) = test_case("test_build_sorted_index_hundred_values", test_build_sorted_index_hundred_values)
        all_tests(3) = test_case("test_build_sorted_index_single_value", test_build_sorted_index_single_value)
        all_tests(4) = test_case("test_build_sorted_index_ascending", test_build_sorted_index_ascending)
        all_tests(5) = test_case("test_build_sorted_index_descending", test_build_sorted_index_descending)
        all_tests(6) = test_case("test_build_sorted_index_ties", test_build_sorted_index_ties)
        all_tests(7) = test_case("test_build_sorted_index_all_equal", test_build_sorted_index_all_equal)
        all_tests(8) = test_case("test_build_sorted_index_signed_zeros", test_build_sorted_index_signed_zeros)
        all_tests(9) = test_case("test_build_sorted_index_extremes", test_build_sorted_index_extremes)
        all_tests(10) = test_case("test_build_sorted_index_dimensions", test_build_sorted_index_dimensions)
        all_tests(11) = test_case("test_build_sorted_index_rejects_nan_and_inf", &
                                  test_build_sorted_index_rejects_nan_and_inf)
    end function get_all_tests_build_sorted_index

    !> Builds the index of `values` and checks ierr OK and every entry against `expected`, exactly.
    !| For distinct values only: the index is then unique.
    subroutine check_index(values, expected, msg)
        real(real64), contiguous, intent(in) :: values(:)
        integer(int32), contiguous, intent(in) :: expected(:)
        character(*), intent(in) :: msg
        integer(int32) :: sorted_indices(size(values)), ierr

        sorted_indices = UNWRITTEN_INT
        call build_sorted_index(values, size(values, kind=int32), sorted_indices, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_array_int(sorted_indices, expected, size(values, kind=int32), msg)
    end subroutine check_index

    !> Builds the index of `values` and checks ierr OK, that it is a permutation of 1..n, and that
    !| `values(sorted_indices(k))` is `expected_values(k)`, the values in ascending order, for every
    !| k. Together these pin which positions hold each value without pinning the order of equal ones:
    !| with equal values, any index passing this is one the documentation allows.
    subroutine check_index_by_value(values, expected_values, msg)
        real(real64), contiguous, intent(in) :: values(:), expected_values(:)
        character(*), intent(in) :: msg
        integer(int32) :: sorted_indices(size(values)), ierr, k

        sorted_indices = UNWRITTEN_INT
        call build_sorted_index(values, size(values, kind=int32), sorted_indices, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_permutation(sorted_indices, size(values, kind=int32), msg//": a permutation")
        do k = 1, size(values)
            ! a permutation's entries are in range; this guard only keeps a failing one from reading out of bounds
            if (sorted_indices(k) >= 1 .and. sorted_indices(k) <= size(values)) then
                call assert_equal_real(values(sorted_indices(k)), expected_values(k), 0.0_real64, &
                                       msg//": the value at rank "//k)
            end if
        end do
    end subroutine check_index_by_value

    !> [3, 1, 4, 2, 5, 7, 6, 9, 8, 10] holds 1 at position 2, 2 at 4, 3 at 1, 4 at 3, 5 at 5, 6 at 7,
    !| 7 at 6, 8 at 9, 9 at 8 and 10 at 10: the index is those positions, [2, 4, 1, 3, 5, 7, 6, 9, 8, 10].
    subroutine test_build_sorted_index_values()
        real(real64) :: values(N_TEN)
        integer(int32) :: expected(N_TEN)

        values = TEN_VALUES
        expected = TEN_INDEX
        call check_index(values, expected, "test_build_sorted_index_values")
    end subroutine test_build_sorted_index_values

    !> 100 distinct values in [0, 1) (the old suite's), against the order Python's `sorted()` gives
    !| them, worked out independently of this library. The values are distinct, so the order is unique.
    subroutine test_build_sorted_index_hundred_values()
        real(real64) :: values(100)
        integer(int32) :: expected(100)

        values = [ &
            .7553780843536994_real64, .3521157186151643_real64, .8386715726401098_real64, .4632533650736017_real64, &
            .2106637605030177_real64, .1456505080593249_real64, .6452301046087202_real64, .9192324923978923_real64, &
            .8201528711770617_real64, .1893330822201963_real64, .3848617084851692_real64, .2708002789961279_real64, &
            .8344516576865629_real64, .4391079346296249_real64, .1328552697285532_real64, .2627126874078891_real64, &
            .7119541072827280_real64, .2808800497440635E-01_real64, .1830050086395000_real64, .4650572894745821_real64, &
            .8372880332961116_real64, .3196942043369664_real64, .5400293254770759E-02_real64, .9969762506629233_real64, &
            .2318563543762030E-01_real64, .9735861019020967_real64, .9475508553636347_real64, .2784847480576497_real64, &
            .5557827857516401_real64, .1384686002367318_real64, .9060128503530698_real64, .9320127662369427_real64, &
            .8995943728208159_real64, .7605201819186155E-01_real64, .1059943730987242_real64, .3127855474999036_real64, &
            .8654963791217601_real64, .6831660126657728_real64, .5772796995326747_real64, .2227835925000740_real64, &
            .1131337017828432_real64, .1835807126967049_real64, .2075011206965867_real64, .4369390728603207_real64, &
            .6447316495711857_real64, .9422622644772234_real64, .8429110262763843_real64, .9862119722310516_real64, &
            .9369999853172315_real64, .5891046589584525_real64, .6494055880231188_real64, .9662886085615155_real64, &
            .9711014840489356_real64, .5257859317081990_real64, .6882911596934989_real64, .5927138702853939_real64, &
            .5935388759015137_real64, .2790030691378096_real64, .7553594825815190_real64, .5091780658253159_real64, &
            .4399963740257965_real64, .9209253584400991E-01_real64, .2040092341326103_real64, .6148179509954169_real64, &
            .5084340270687314_real64, .8918018540382170_real64, .8530268340871098_real64, .8124369420377242_real64, &
            .1156591227422585_real64, .9123843589577203_real64, .6584092951215744_real64, .8168219441687045_real64, &
            .7420874098676381_real64, .8228361261734121_real64, .2948578228535660_real64, .3764548185275206_real64, &
            .9267980329589121_real64, .7806132786684322_real64, .9407241982228834_real64, .7712658739451300_real64, &
            .9638930987244980_real64, .5316412538241150_real64, .8397493657556793_real64, .5174919785870313_real64, &
            .8328148768233419_real64, .8417288831188118_real64, .7833064271048843_real64, .9183904365930627_real64, &
            .9040383956596534_real64, .2786629813194053_real64, .9063587859461516_real64, .4205534144989393_real64, &
            .7338328060581281_real64, .3022583251315897_real64, .7130571108357289_real64, .2954993695567572_real64, &
            .7061266927145262_real64, .2331531852567660_real64, .6652184420002460_real64, .5525761190657353_real64 &
        ]
        expected = [ &
             23,  25,  18,  34,  62,  35,  41,  69,  15,  30, &
              6,  19,  42,  10,  63,  43,   5,  40,  98,  16, &
             12,  28,  90,  58,  75,  96,  94,  36,  22,   2, &
             76,  11,  92,  44,  14,  61,   4,  20,  65,  60, &
             84,  54,  82, 100,  29,  39,  50,  56,  57,  64, &
             45,   7,  51,  71,  99,  38,  55,  97,  17,  95, &
             93,  73,  59,   1,  80,  78,  87,  68,  72,   9, &
             74,  85,  13,  21,   3,  83,  86,  47,  67,  37, &
             66,  33,  89,  31,  91,  70,  88,   8,  77,  32, &
             49,  79,  46,  27,  81,  52,  53,  26,  48,  24 &
        ]
        call check_index(values, expected, "test_build_sorted_index_hundred_values")
    end subroutine test_build_sorted_index_hundred_values

    !> [42] gives [1]: n_values 1, its last valid size.
    subroutine test_build_sorted_index_single_value()
        real(real64) :: values(1)
        integer(int32) :: expected(1)

        values = [42.0_real64]
        expected = [1]
        call check_index(values, expected, "test_build_sorted_index_single_value")
    end subroutine test_build_sorted_index_single_value

    !> 1000 values already ascending (value k at position k) give the identity, k at rank k.
    subroutine test_build_sorted_index_ascending()
        integer(int32), parameter :: N_VALUES = 1000
        real(real64) :: values(N_VALUES)
        integer(int32) :: expected(N_VALUES), k

        do k = 1, N_VALUES
            values(k) = real(k, real64)
            expected(k) = k
        end do
        call check_index(values, expected, "test_build_sorted_index_ascending")
    end subroutine test_build_sorted_index_ascending

    !> 1000 values descending (value 1001 - k at position k): the smallest, 1, is at position 1000,
    !| so rank k is position 1001 - k.
    subroutine test_build_sorted_index_descending()
        integer(int32), parameter :: N_VALUES = 1000
        real(real64) :: values(N_VALUES)
        integer(int32) :: expected(N_VALUES), k

        do k = 1, N_VALUES
            values(k) = real(N_VALUES + 1 - k, real64)
            expected(k) = N_VALUES + 1 - k
        end do
        call check_index(values, expected, "test_build_sorted_index_descending")
    end subroutine test_build_sorted_index_descending

    !> [2, 1, 2, 3, 2] ascends as 1, 2, 2, 2, 3: rank 1 is position 2, rank 5 is position 4, and
    !| ranks 2 to 4 are positions 1, 3 and 5 in some order.
    subroutine test_build_sorted_index_ties()
        real(real64) :: values(5), expected_values(5)

        values = [2.0_real64, 1.0_real64, 2.0_real64, 3.0_real64, 2.0_real64]
        expected_values = [1.0_real64, 2.0_real64, 2.0_real64, 2.0_real64, 3.0_real64]
        call check_index_by_value(values, expected_values, "test_build_sorted_index_ties")
    end subroutine test_build_sorted_index_ties

    !> Five equal values: every permutation of 1..5 ascends, and any one is allowed.
    subroutine test_build_sorted_index_all_equal()
        real(real64) :: values(5), expected_values(5)

        values = 7.0_real64
        expected_values = 7.0_real64
        call check_index_by_value(values, expected_values, "test_build_sorted_index_all_equal")
    end subroutine test_build_sorted_index_all_equal

    !> -0.0 and 0.0 are one value: [0, -0, 1] ascends as the two zeros, in either order, then 1 at
    !| position 3.
    subroutine test_build_sorted_index_signed_zeros()
        real(real64) :: values(3), expected_values(3)

        values = [0.0_real64, -0.0_real64, 1.0_real64]
        expected_values = [0.0_real64, 0.0_real64, 1.0_real64]
        call check_index_by_value(values, expected_values, "test_build_sorted_index_signed_zeros")
    end subroutine test_build_sorted_index_signed_zeros

    !> The largest and smallest finite magnitudes sort like any other values: [huge, -huge, 0, tiny,
    !| -tiny] ascends as -huge (position 2), -tiny (5), 0 (3), tiny (4), huge (1).
    subroutine test_build_sorted_index_extremes()
        real(real64) :: values(5)
        integer(int32) :: expected(5)

        values = [huge(1.0_real64), -huge(1.0_real64), 0.0_real64, tiny(1.0_real64), -tiny(1.0_real64)]
        expected = [2, 5, 3, 4, 1]
        call check_index(values, expected, "test_build_sorted_index_extremes")
    end subroutine test_build_sorted_index_extremes

    !> n_values is refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT), naming it; 1 is
    !| test_build_sorted_index_single_value.
    subroutine test_build_sorted_index_dimensions()
        real(real64) :: values(3)
        integer(int32) :: sorted_indices(3), ierr

        values = [3.0_real64, 1.0_real64, 2.0_real64]
        call build_sorted_index(values, 0_int32, sorted_indices, ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "test_build_sorted_index_dimensions: 0", ARG_N_VALUES)
        call build_sorted_index(values, -1_int32, sorted_indices, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_build_sorted_index_dimensions: -1", ARG_N_VALUES)
    end subroutine test_build_sorted_index_dimensions

    !> NaN, +Inf and -Inf are refused (ERR_NAN_INF), naming values, in the first and in the last
    !| element, so the whole array is checked.
    subroutine test_build_sorted_index_rejects_nan_and_inf()
        real(real64) :: values(3)
        integer(int32) :: sorted_indices(3), ierr, i_value, position

        do i_value = 1, N_NON_FINITE
            do position = 1, 3, 2
                values = [3.0_real64, 1.0_real64, 2.0_real64]
                values(position) = non_finite_value(i_value)
                call build_sorted_index(values, 3_int32, sorted_indices, ierr)
                call assert_err(ierr, ERR_NAN_INF, "test_build_sorted_index_rejects_nan_and_inf: "// &
                                trim(NON_FINITE_NAMES(i_value))//", element "//position, ARG_VALUES)
            end do
        end do
    end subroutine test_build_sorted_index_rejects_nan_and_inf
end module mod_test_build_sorted_index

#include <src/macros.h>

!> Unit test suite for f42_random_gsl.
module mod_test_random_gsl
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use f42_random_gsl
    use tox_errors
    use test_suite, only: test_case
    implicit none

contains

    !> Get array of all available tests.
    function get_all_tests_random_gsl() result(all_tests)
        type(test_case), allocatable :: all_tests(:)
        allocate (all_tests(20))

        all_tests(1) = test_case("test_create_rng_ok_and_reproducible", test_create_rng_ok_and_reproducible)
        all_tests(2) = test_case("test_reset_rng_restores_stream", test_reset_rng_restores_stream)
        all_tests(3) = test_case("test_uninitialized_rng_reports_pointer_null", test_uninitialized_rng_reports_pointer_null)
        all_tests(4) = test_case("test_destroyed_rng_reports_pointer_null", test_destroyed_rng_reports_pointer_null)
        all_tests(5) = test_case("test_random_uniform_range", test_random_uniform_range)
        all_tests(6) = test_case("test_random_hypergeom_rejects_negative_arguments", &
                                 test_random_hypergeom_rejects_negative_arguments)
        all_tests(7) = test_case("test_random_hypergeom_bounds", test_random_hypergeom_bounds)
        all_tests(8) = test_case("test_random_binomial_rejects_invalid_input", test_random_binomial_rejects_invalid_input)
        all_tests(9) = test_case("test_random_binomial_bounds", test_random_binomial_bounds)
        all_tests(10) = test_case("test_rand_range_bounds_and_rejects_nan", test_rand_range_bounds_and_rejects_nan)
        all_tests(11) = test_case("test_multinomial", test_multinomial)
        all_tests(12) = test_case("test_multiv_hypergeom", test_multiv_hypergeom)
        all_tests(13) = test_case("test_multiv_hypergeom_reduces_every_population", &
                                  test_multiv_hypergeom_reduces_every_population)
        all_tests(14) = test_case("test_multiv_hypergeom_sequential_draws_partition_pool", &
                                  test_multiv_hypergeom_sequential_draws_partition_pool)
        all_tests(15) = test_case("test_multinomial_more_draws_than_population", &
                                  test_multinomial_more_draws_than_population)
        all_tests(16) = test_case("test_draw_nothing_from_empty_population_succeeds", &
                                  test_draw_nothing_from_empty_population_succeeds)
        all_tests(17) = test_case("test_random_binomial_rejects_nan_and_inf", test_random_binomial_rejects_nan_and_inf)
        all_tests(18) = test_case("test_random_shuffle_permutation_and_reproducible", &
                                  test_random_shuffle_permutation_and_reproducible)
        all_tests(19) = test_case("test_random_shuffle_fewer_than_two_values_unchanged", &
                                  test_random_shuffle_fewer_than_two_values_unchanged)
        all_tests(20) = test_case("test_random_shuffle_orders_of_three_equally_frequent", &
                                  test_random_shuffle_orders_of_three_equally_frequent)
    end function get_all_tests_random_gsl

    !> A generator created with an explicit seed reproduces the exact same first draw as one
    !| created with the same seed independently, and `create_rng` reports success.
    subroutine test_create_rng_ok_and_reproducible()
        type(rng_t) :: rng1, rng2
        integer(int32) :: ierr

        rng1 = create_rng(seed=11_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_create_rng_ok_and_reproducible: default create_rng succeeds")

        rng2 = create_rng(seed=11_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_create_rng_ok_and_reproducible: explicit-seed create_rng succeeds")

        call assert_equal_real(random_uniform(rng1, ierr=ierr), random_uniform(rng2, ierr=ierr), 0.0_real64, &
            "test_create_rng_ok_and_reproducible: two generators seeded alike agree on their first draw")
    end subroutine test_create_rng_ok_and_reproducible

    !> Resetting a generator to the seed it was created with reproduces its first draw, every time.
    subroutine test_reset_rng_restores_stream()
        type(rng_t) :: rng
        integer(int32) :: ierr, i
        real(real64) :: first_draw

        rng = create_rng(seed=7_int32, ierr=ierr)
        first_draw = random_uniform(rng, ierr=ierr)

        do i = 1, 5
            call reset_rng(rng, seed=7_int32, ierr=ierr)
            call assert_err(ierr, ERR_OK, "test_reset_rng_restores_stream: reset_rng succeeds")
            call assert_equal_real(random_uniform(rng, ierr=ierr), first_draw, 0.0_real64, &
                "test_reset_rng_restores_stream: resetting to the same seed reproduces the first draw")
        end do
    end subroutine test_reset_rng_restores_stream

    !> A freshly-declared `rng_t` default-initializes to a null handle, and every procedure that
    !| takes one and an `ierr` rejects it with `ERR_POINTER_NULL` at argument 1 rather than
    !| dereferencing it (the two multivariate draws take no `ierr` and leave this to the caller).
    subroutine test_uninitialized_rng_reports_pointer_null()
        type(rng_t) :: rng
        integer(int32) :: ierr, n_drawn
        real(real64) :: r

        r = random_uniform(rng, ierr=ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "test_uninitialized_rng_reports_pointer_null: random_uniform", &
                        arg_pos=1_int32)
        call assert_equal_real(r, 0.0_real64, 0.0_real64, &
            "test_uninitialized_rng_reports_pointer_null: random_uniform result is zeroed")

        call reset_rng(rng, ierr=ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "test_uninitialized_rng_reports_pointer_null: reset_rng", &
                        arg_pos=1_int32)

        n_drawn = random_hypergeom(rng, 5_int32, 5_int32, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "test_uninitialized_rng_reports_pointer_null: random_hypergeom", &
                        arg_pos=1_int32)

        n_drawn = random_binomial(rng, 0.5_real64, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "test_uninitialized_rng_reports_pointer_null: random_binomial", &
                        arg_pos=1_int32)

        r = rand_range(rng, 0.0_real64, 1.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "test_uninitialized_rng_reports_pointer_null: rand_range", &
                        arg_pos=1_int32)
    end subroutine test_uninitialized_rng_reports_pointer_null

    !> A destroyed handle reverts to the same rejected state as one that was never created, and
    !| destroying it a second time must not crash (no double-free of the GSL handle).
    subroutine test_destroyed_rng_reports_pointer_null()
        type(rng_t) :: rng
        integer(int32) :: ierr
        real(real64) :: r

        rng = create_rng(ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_destroyed_rng_reports_pointer_null: create_rng succeeds")

        call destroy_rng(rng)
        r = random_uniform(rng, ierr=ierr)
        call assert_err(ierr, ERR_POINTER_NULL, "test_destroyed_rng_reports_pointer_null: use after destroy", &
                        arg_pos=1_int32)

        call destroy_rng(rng)  ! must be a no-op, not a double-free
    end subroutine test_destroyed_rng_reports_pointer_null

    subroutine test_random_uniform_range()
        type(rng_t) :: rng
        integer(int32) :: ierr, i
        real(real64) :: r

        rng = create_rng(ierr=ierr)
        do i = 1, 200
            r = random_uniform(rng, ierr=ierr)
            call assert_err(ierr, ERR_OK, "test_random_uniform_range: succeeds")
            call assert_true(r >= 0.0_real64 .and. r < 1.0_real64, "test_random_uniform_range: value in [0, 1)")
        end do
    end subroutine test_random_uniform_range

    subroutine test_random_hypergeom_rejects_negative_arguments()
        type(rng_t) :: rng
        integer(int32) :: ierr, n_drawn

        rng = create_rng(ierr=ierr)

        n_drawn = random_hypergeom(rng, -1_int32, 5_int32, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_random_hypergeom_rejects_negative_arguments: n_population1 < 0", &
                        arg_pos=2_int32)
        call assert_equal_int(n_drawn, 0_int32, "test_random_hypergeom_rejects_negative_arguments: result is zeroed")

        n_drawn = random_hypergeom(rng, 5_int32, -1_int32, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_random_hypergeom_rejects_negative_arguments: n_population2 < 0", &
                        arg_pos=3_int32)

        n_drawn = random_hypergeom(rng, 5_int32, 5_int32, -1_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_random_hypergeom_rejects_negative_arguments: n_samples < 0", &
                        arg_pos=4_int32)

        n_drawn = random_hypergeom(rng, 5_int32, 5_int32, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_random_hypergeom_rejects_negative_arguments: valid input succeeds")
    end subroutine test_random_hypergeom_rejects_negative_arguments

    subroutine test_random_hypergeom_bounds()
        type(rng_t) :: rng
        integer(int32) :: ierr, n_drawn, i

        rng = create_rng(ierr=ierr)
        do i = 1, 100
            n_drawn = random_hypergeom(rng, 10_int32, 5_int32, 8_int32, ierr=ierr)
            call assert_err(ierr, ERR_OK, "test_random_hypergeom_bounds: succeeds")
            call assert_true(n_drawn >= max(0_int32, 8_int32 - 5_int32), &
                "test_random_hypergeom_bounds: at least max(0, n_samples - n_population2)")
            call assert_true(n_drawn <= min(8_int32, 10_int32), &
                "test_random_hypergeom_bounds: at most min(n_samples, n_population1)")
        end do
    end subroutine test_random_hypergeom_bounds

    !> `random_binomial` rejects `p` outside `[0, 1]` and a negative `n_samples` with `ERR_INVALID_INPUT` at the
    !| offending argument position and a zeroed result; valid input succeeds.
    subroutine test_random_binomial_rejects_invalid_input()
        type(rng_t) :: rng
        integer(int32) :: ierr, n_drawn

        rng = create_rng(ierr=ierr)

        n_drawn = random_binomial(rng, -0.1_real64, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_random_binomial_rejects_invalid_input: p < 0", arg_pos=2_int32)
        call assert_equal_int(n_drawn, 0_int32, "test_random_binomial_rejects_invalid_input: result is zeroed")

        n_drawn = random_binomial(rng, 1.1_real64, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_random_binomial_rejects_invalid_input: p > 1", arg_pos=2_int32)

        n_drawn = random_binomial(rng, 0.5_real64, -1_int32, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_random_binomial_rejects_invalid_input: n_samples < 0", &
                        arg_pos=3_int32)

        n_drawn = random_binomial(rng, 0.5_real64, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, "test_random_binomial_rejects_invalid_input: valid input succeeds")
    end subroutine test_random_binomial_rejects_invalid_input

    !> Every `random_binomial` draw with `p = 0.5` and 20 samples lies in `[0, 20]`.
    subroutine test_random_binomial_bounds()
        type(rng_t) :: rng
        integer(int32) :: ierr, n_drawn, i

        rng = create_rng(ierr=ierr)
        do i = 1, 100
            n_drawn = random_binomial(rng, 0.5_real64, 20_int32, ierr=ierr)
            call assert_err(ierr, ERR_OK, "test_random_binomial_bounds: succeeds")
            call assert_true(n_drawn >= 0_int32 .and. n_drawn <= 20_int32, &
                "test_random_binomial_bounds: value in [0, n_samples]")
        end do
    end subroutine test_random_binomial_bounds

    !> `rand_range` draws in `[min, max)`, returns `min` for `min == max`, and rejects a NaN or infinite
    !| bound with `ERR_NAN_INF` at the position of the offending argument and a zeroed result.
    subroutine test_rand_range_bounds_and_rejects_nan()
        type(rng_t) :: rng
        integer(int32) :: ierr, i
        real(real64) :: r, nan, inf

        nan = ieee_value(1.0_real64, ieee_quiet_nan)
        inf = ieee_value(1.0_real64, ieee_positive_inf)
        rng = create_rng(ierr=ierr)

        do i = 1, 100
            r = rand_range(rng, 2.0_real64, 5.0_real64, ierr=ierr)
            call assert_err(ierr, ERR_OK, "test_rand_range_bounds_and_rejects_nan: succeeds")
            call assert_true(r >= 2.0_real64 .and. r < 5.0_real64, "test_rand_range_bounds_and_rejects_nan: in [min, max)")
        end do

        r = rand_range(rng, 3.0_real64, 3.0_real64, ierr=ierr)
        call assert_equal_real(r, 3.0_real64, 0.0_real64, "test_rand_range_bounds_and_rejects_nan: min == max returns min")

        r = rand_range(rng, nan, 5.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_rand_range_bounds_and_rejects_nan: NaN min is rejected", arg_pos=2_int32)

        r = rand_range(rng, 2.0_real64, nan, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_rand_range_bounds_and_rejects_nan: NaN max is rejected", arg_pos=3_int32)
        call assert_equal_real(r, 0.0_real64, 0.0_real64, "test_rand_range_bounds_and_rejects_nan: result is zeroed")

        r = rand_range(rng, -inf, 5.0_real64, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_rand_range_bounds_and_rejects_nan: -Inf min is rejected", arg_pos=2_int32)

        r = rand_range(rng, 2.0_real64, inf, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_rand_range_bounds_and_rejects_nan: Inf max is rejected", arg_pos=3_int32)
        call assert_equal_real(r, 0.0_real64, 0.0_real64, "test_rand_range_bounds_and_rejects_nan: result is zeroed (Inf)")
    end subroutine test_rand_range_bounds_and_rejects_nan

    !> `random_binomial` rejects a NaN or infinite `p` with `ERR_NAN_INF` at argument position 2 and
    !| returns zero draws; a finite out-of-range `p` is covered by the invalid-input test.
    subroutine test_random_binomial_rejects_nan_and_inf()
        type(rng_t) :: rng
        integer(int32) :: ierr, n_drawn
        real(real64) :: nan, inf

        nan = ieee_value(1.0_real64, ieee_quiet_nan)
        inf = ieee_value(1.0_real64, ieee_positive_inf)
        rng = create_rng(ierr=ierr)

        n_drawn = random_binomial(rng, nan, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_random_binomial_rejects_nan_and_inf: NaN p", arg_pos=2_int32)
        call assert_equal_int(n_drawn, 0_int32, "test_random_binomial_rejects_nan_and_inf: NaN p result is zeroed")

        n_drawn = random_binomial(rng, inf, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_random_binomial_rejects_nan_and_inf: Inf p", arg_pos=2_int32)
        call assert_equal_int(n_drawn, 0_int32, "test_random_binomial_rejects_nan_and_inf: Inf p result is zeroed")

        n_drawn = random_binomial(rng, -inf, 3_int32, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "test_random_binomial_rejects_nan_and_inf: -Inf p", arg_pos=2_int32)
        call assert_equal_int(n_drawn, 0_int32, "test_random_binomial_rejects_nan_and_inf: -Inf p result is zeroed")
    end subroutine test_random_binomial_rejects_nan_and_inf

    subroutine test_multinomial()
        integer(int32), parameter :: n_pop = 4
        integer(int32) :: pop(n_pop), drawn(n_pop), drawn2(n_pop)
        integer(int32) :: total_pop, n_to_draw, i, iter, count_big, ierr
        type(rng_t) :: rng, rng1, rng2

        ! ============================================================
        ! BASIC TEST
        ! ============================================================
        pop = [3, 5, 2, 4]
        total_pop = sum(pop)
        n_to_draw = 12

        rng = create_rng(ierr=ierr)
        call random_multinomial(rng, n_pop, pop, total_pop, n_to_draw, drawn)
        call assert_equal_int(sum(drawn), n_to_draw, "test_multinomial: basic sum(drawn) == n_to_draw")
        do i = 1, n_pop
            call assert_true(drawn(i) >= 0, "test_multinomial: basic no negative draws")
        end do

        ! ============================================================
        ! EDGE CASE: ZERO DRAWS
        ! ============================================================
        pop = [1, 2, 3, 4]
        call random_multinomial(rng, n_pop, pop, sum(pop), 0_int32, drawn)
        call assert_equal_int(sum(drawn), 0, "test_multinomial: zero draws sum == 0")

        ! ============================================================
        ! EDGE CASE: FULL DRAW
        ! ============================================================
        ! Unlike random_multiv_hypergeom (sampling *without* replacement, so drawing every
        ! remaining element forces an exact match), random_multinomial draws *with* replacement
        ! via a sequence of independent binomial splits -- n_to_draw == total_population does
        ! not make the outcome deterministic, only sum(drawn) == n_to_draw and non-negativity.
        pop = [4, 5, 6, 7]
        call random_multinomial(rng, n_pop, pop, sum(pop), sum(pop), drawn)
        call assert_equal_int(sum(drawn), sum(pop), "test_multinomial: full draw: sum(drawn) == n_to_draw")
        do i = 1, n_pop
            call assert_true(drawn(i) >= 0, "test_multinomial: full draw: no negative draws")
        end do

        ! ============================================================
        ! EDGE CASE: SINGLE POPULATION
        ! ============================================================
        call random_multinomial(rng, 1_int32, [10_int32], 10_int32, 7_int32, drawn(1:1))
        call assert_equal_int(drawn(1), 7, "test_multinomial: single population gets everything")

        ! ============================================================
        ! REPRODUCIBILITY
        ! ============================================================
        pop = [4, 3, 3, 2]
        rng1 = create_rng(seed=17_int32, ierr=ierr)
        rng2 = create_rng(seed=17_int32, ierr=ierr)

        call random_multinomial(rng1, n_pop, pop, sum(pop), 12_int32, drawn)
        call random_multinomial(rng2, n_pop, pop, sum(pop), 12_int32, drawn2)
        call assert_equal_array_int(drawn, drawn2, n_pop, "test_multinomial: reproducibility with the same seed")

        ! ============================================================
        ! STATISTICAL SANITY CHECK: the largest subpopulation should dominate often
        ! ============================================================
        pop = [3, 10, 2, 5]
        count_big = 0
        do iter = 1, 200
            call random_multinomial(rng, n_pop, pop, sum(pop), 20_int32, drawn)
            if (drawn(2) >= max(drawn(1), drawn(3), drawn(4))) count_big = count_big + 1
        end do
        call assert_true(count_big > 80, "test_multinomial: statistical sanity check")

        ! ============================================================
        ! LARGE POPULATION
        ! ============================================================
        pop = [1000000, 2000000, 3000000, 4000000]
        total_pop = sum(pop)
        n_to_draw = 5000000
        call random_multinomial(rng, n_pop, pop, total_pop, n_to_draw, drawn)
        call assert_equal_int(sum(drawn), n_to_draw, "test_multinomial: large sum correct")
        do i = 1, n_pop
            call assert_true(drawn(i) >= 0, "test_multinomial: large no negative draws")
        end do
    end subroutine test_multinomial

    subroutine test_multiv_hypergeom()
        integer(int32), parameter :: n_pop = 5
        integer(int32) :: pop(n_pop), drawn(n_pop), drawn2(n_pop), original_pop(n_pop)
        integer(int32) :: total_pop, n_to_draw, i, ierr
        type(rng_t) :: rng, rng1, rng2

        ! ============================================================
        ! BASIC TEST
        ! ============================================================
        pop = [10, 5, 8, 7, 6]
        total_pop = sum(pop)
        n_to_draw = 15

        rng = create_rng(ierr=ierr)
        call random_multiv_hypergeom(rng, n_pop, pop, total_pop, n_to_draw, drawn)
        call assert_equal_int(sum(drawn), n_to_draw, "test_multiv_hypergeom: basic sum(drawn) == n_to_draw")
        do i = 1, n_pop
            call assert_true(drawn(i) >= 0, "test_multiv_hypergeom: basic no negative draws")
        end do

        ! ============================================================
        ! EDGE CASE: ZERO DRAWS
        ! ============================================================
        pop = [5, 7, 9, 3, 1]
        call random_multiv_hypergeom(rng, n_pop, pop, sum(pop), 0_int32, drawn)
        call assert_equal_int(sum(drawn), 0, "test_multiv_hypergeom: zero draws sum == 0")

        ! ============================================================
        ! EDGE CASE: FULL DRAW
        ! ============================================================
        pop = [3, 4, 5, 6, 7]
        original_pop = pop
        call random_multiv_hypergeom(rng, n_pop, pop, sum(pop), sum(pop), drawn)
        call assert_equal_array_int(drawn, original_pop, n_pop, "test_multiv_hypergeom: full draw returns the population")

        ! ============================================================
        ! EDGE CASE: SINGLE POPULATION
        ! ============================================================
        pop(1:1) = [12]
        call random_multiv_hypergeom(rng, 1_int32, pop(1:1), 12_int32, 7_int32, drawn(1:1))
        call assert_equal_int(drawn(1), 7, "test_multiv_hypergeom: single population gets everything")

        ! ============================================================
        ! REPRODUCIBILITY
        ! ============================================================
        pop = [6, 4, 10, 3, 2]
        original_pop = pop
        rng1 = create_rng(seed=99_int32, ierr=ierr)
        rng2 = create_rng(seed=99_int32, ierr=ierr)

        call random_multiv_hypergeom(rng1, n_pop, pop, sum(pop), 8_int32, drawn)
        pop = original_pop
        call random_multiv_hypergeom(rng2, n_pop, pop, sum(pop), 8_int32, drawn2)
        call assert_equal_array_int(drawn, drawn2, n_pop, "test_multiv_hypergeom: reproducibility with the same seed")

        ! ============================================================
        ! LARGE POPULATION
        ! ============================================================
        pop = [1000000, 2000000, 1500000, 500000, 250000]
        original_pop = pop
        total_pop = sum(pop)
        n_to_draw = 1000000
        call random_multiv_hypergeom(rng, n_pop, pop, total_pop, n_to_draw, drawn)
        call assert_equal_int(sum(drawn), n_to_draw, "test_multiv_hypergeom: large sum correct")
        do i = 1, n_pop
            call assert_true(drawn(i) >= 0, "test_multiv_hypergeom: large no negative draws")
            call assert_true(drawn(i) <= original_pop(i), "test_multiv_hypergeom: large cannot exceed subpopulation")
        end do
    end subroutine test_multiv_hypergeom

    !> `population_sizes` is documented as the remaining pool after the draw, so every element --
    !| the last one included -- must come back reduced by exactly what was drawn from it. The last
    !| element used to be returned unchanged (the draw loop only runs over `1..n_populations-1`
    !| and the last population just receives the remaining draws), which left an inflated pool
    !| for any caller drawing from it again.
    subroutine test_multiv_hypergeom_reduces_every_population()
        integer(int32), parameter :: n_pop = 4
        integer(int32) :: pop(n_pop), original_pop(n_pop), drawn(n_pop), ierr, i
        type(rng_t) :: rng

        pop = [10, 20, 15, 5]
        original_pop = pop
        rng = create_rng(ierr=ierr)

        call random_multiv_hypergeom(rng, n_pop, pop, sum(original_pop), 25_int32, drawn)

        ! Guard against a vacuous pass: the last element is only tested meaningfully if
        ! something was actually drawn from it.
        call assert_true(drawn(n_pop) > 0_int32, &
            "test_multiv_hypergeom_reduces_every_population: "// &
            "fixture draws a nonzero amount from the last subpopulation")

        do i = 1, n_pop
            call assert_equal_int(pop(i), original_pop(i) - drawn(i), &
                "test_multiv_hypergeom_reduces_every_population: "// &
                "population_sizes(i) is reduced by drawn(i) for every element, the last one included")
        end do
    end subroutine test_multiv_hypergeom_reduces_every_population

    !> Drawing repeatedly from one pool until it is used up -- passing the pool's current
    !| `sum(population_sizes)` as `total_population` each time, as a sampler without replacement
    !| that splits one pool among several draws would do -- must partition the pool exactly: the
    !| draws summed per population equal the original pool, the pool ends all zero, and no pool
    !| entry ever goes negative along the way. The last population is deliberately the largest,
    !| so a pool that fails to shrink there shows up in every later draw.
    subroutine test_multiv_hypergeom_sequential_draws_partition_pool()
        integer(int32), parameter :: n_pop = 5, n_draws = 4
        integer(int32) :: pool(n_pop), original_pool(n_pop), drawn(n_pop), drawn_total(n_pop)
        integer(int32) :: draw_sizes(n_draws), ierr, i_draw
        type(rng_t) :: rng
        character(len=*), parameter :: name = "test_multiv_hypergeom_sequential_draws_partition_pool: "

        pool = [6_int32, 3_int32, 8_int32, 4_int32, 19_int32]
        original_pool = pool
        draw_sizes = [9_int32, 12_int32, 7_int32, 12_int32]
        call assert_equal_int(sum(draw_sizes), sum(original_pool), name//"fixture draw sizes sum to the pool total")

        rng = create_rng(seed=2024_int32, ierr=ierr)
        drawn_total = 0_int32
        do i_draw = 1, n_draws
            call random_multiv_hypergeom(rng, n_pop, pool, sum(pool), draw_sizes(i_draw), drawn)
            call assert_equal_int(sum(drawn), draw_sizes(i_draw), name//"every draw has the requested size")
            call assert_true(all(pool >= 0_int32), name//"no pool entry ever goes negative")
            drawn_total = drawn_total + drawn
        end do

        call assert_equal_array_int(drawn_total, original_pool, n_pop, &
                                    name//"draws summed per population equal the original pool")
        call assert_equal_array_int(pool, [0_int32, 0_int32, 0_int32, 0_int32, 0_int32], n_pop, name//"the pool ends all zero")
    end subroutine test_multiv_hypergeom_sequential_draws_partition_pool

    !> Drawing with replacement may exceed a non-empty population: 5 draws from a population of 1
    !| (beside an empty one) sum to `n_to_draw` and all land in the non-empty population.
    subroutine test_multinomial_more_draws_than_population()
        integer(int32), parameter :: n_pop = 2
        integer(int32) :: pop(n_pop), drawn(n_pop), ierr
        type(rng_t) :: rng
        character(len=*), parameter :: name = "test_multinomial_more_draws_than_population: "

        rng = create_rng(seed=5_int32, ierr=ierr)

        pop = [1_int32, 0_int32]
        call random_multinomial(rng, n_pop, pop, 1_int32, 5_int32, drawn)
        call assert_equal_int(sum(drawn), 5_int32, name//"the draws sum to n_to_draw")
        call assert_equal_array_int(drawn, [5_int32, 0_int32], n_pop, name//"every draw lands in the non-empty population")
    end subroutine test_multinomial_more_draws_than_population

    !> Drawing nothing from an empty population is well defined for both routines: `drawn` comes
    !| back all zero.
    subroutine test_draw_nothing_from_empty_population_succeeds()
        integer(int32), parameter :: n_pop = 2
        integer(int32) :: pop(n_pop), drawn(n_pop), ierr
        type(rng_t) :: rng
        character(len=*), parameter :: name = "test_draw_nothing_from_empty_population_succeeds: "

        rng = create_rng(seed=5_int32, ierr=ierr)

        pop = [0_int32, 0_int32]
        drawn = -1_int32
        call random_multinomial(rng, n_pop, pop, 0_int32, 0_int32, drawn)
        call assert_equal_array_int(drawn, [0_int32, 0_int32], n_pop, name//"random_multinomial: drawn is all zero")

        pop = [0_int32, 0_int32]
        drawn = -1_int32
        call random_multiv_hypergeom(rng, n_pop, pop, 0_int32, 0_int32, drawn)
        call assert_equal_array_int(drawn, [0_int32, 0_int32], n_pop, name//"random_multiv_hypergeom: drawn is all zero")
    end subroutine test_draw_nothing_from_empty_population_succeeds

    !> random_shuffle rearranges the values it is given (here `100 + 1..n`, so not just indices)
    !| into a permutation of them; a generator seeded alike gives the identical order, another seed
    !| another order, and successive shuffles from one generator differ.
    subroutine test_random_shuffle_permutation_and_reproducible()
        integer(int32), parameter :: n = 10_int32, offset = 100_int32
        integer(int32) :: values(n), again(n), other_seed(n), next_draw(n), i, ierr
        type(rng_t) :: rng1, rng2, rng3
        character(len=*), parameter :: name = "test_random_shuffle_permutation_and_reproducible: "

        rng1 = create_rng(seed=13_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, name//"create_rng")
        rng2 = create_rng(seed=13_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, name//"create_rng 2")
        rng3 = create_rng(seed=14_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, name//"create_rng 3")
        do i = 1, n
            values(i) = offset + i
        end do
        again = values
        other_seed = values
        call random_shuffle(rng1, n, values)
        call assert_permutation(values - offset, n, name//"a permutation of the values given")
        call random_shuffle(rng2, n, again)
        call assert_equal_array_int(again, values, n, name//"same seed, same order")
        call random_shuffle(rng3, n, other_seed)
        call assert_permutation(other_seed - offset, n, name//"other seed: a permutation")
        call assert_true(any(other_seed /= values), name//"other seed, other order")
        next_draw = values
        call random_shuffle(rng1, n, next_draw)
        call assert_permutation(next_draw - offset, n, name//"next draw: a permutation")
        call assert_true(any(next_draw /= values), name//"the next draw from the same generator differs")
        call destroy_rng(rng1)
        call destroy_rng(rng2)
        call destroy_rng(rng3)
    end subroutine test_random_shuffle_permutation_and_reproducible

    !> Zero values and one value are left as they are (GSL is not called for them).
    subroutine test_random_shuffle_fewer_than_two_values_unchanged()
        integer(int32) :: none(0), one(1), ierr
        type(rng_t) :: rng
        character(len=*), parameter :: name = "test_random_shuffle_fewer_than_two_values_unchanged: "

        rng = create_rng(seed=15_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, name//"create_rng")
        call random_shuffle(rng, 0_int32, none)
        call assert_equal_int(size(none, kind=int32), 0_int32, name//"zero values")
        one = 7_int32
        call random_shuffle(rng, 1_int32, one)
        call assert_equal_int(one(1), 7_int32, name//"one value unchanged")
        call destroy_rng(rng)
    end subroutine test_random_shuffle_fewer_than_two_values_unchanged

    !> Over many shuffles of `[1, 2, 3]` from one seeded generator, each of the 3! = 6 orders occurs
    !| about equally often. With 60000 shuffles each order is expected 10000 times, with a binomial
    !| standard deviation of `sqrt(60000 * 1/6 * 5/6)`, about 91. The tolerance of 500 (about 5.5
    !| standard deviations) leaves a fair shuffle essentially no chance to fail, while the two
    !| classic mistakes fail clearly: swapping with any position of the whole array gives the
    !| frequencies 4/27 and 5/27 (about 8889 and 11111), and never swapping an element with itself
    !| (Sattolo's cycles) gives only 2 of the 6 orders.
    subroutine test_random_shuffle_orders_of_three_equally_frequent()
        integer(int32), parameter :: n_shuffles = 60000_int32, tolerance = 500_int32, n_orders = 6_int32
        integer(int32), parameter :: orders(3, n_orders) = reshape([1, 2, 3, 1, 3, 2, 2, 1, 3, 2, 3, 1, 3, 1, 2, 3, 2, 1], &
                                                                   [3, n_orders])
        integer(int32) :: values(3), order_count(n_orders), i_shuffle, i_order, ierr, expected
        logical(c_bool) :: matched
        type(rng_t) :: rng
        character(len=*), parameter :: name = "test_random_shuffle_orders_of_three_equally_frequent: "

        rng = create_rng(seed=16_int32, ierr=ierr)
        call assert_err(ierr, ERR_OK, name//"create_rng")
        order_count = 0_int32
        do i_shuffle = 1, n_shuffles
            values = [1_int32, 2_int32, 3_int32]
            call random_shuffle(rng, 3_int32, values)
            matched = .false.
            do i_order = 1, n_orders
                if (values(1) == orders(1, i_order) .and. values(2) == orders(2, i_order) .and. &
                    values(3) == orders(3, i_order)) then
                    order_count(i_order) = order_count(i_order) + 1_int32
                    matched = .true.
                    exit
                end if
            end do
            call assert_true(matched, name//"every result is one of the 6 orders")
        end do
        call destroy_rng(rng)

        expected = n_shuffles/n_orders
        do i_order = 1, n_orders
            call assert_in_range_int(order_count(i_order), expected - tolerance, expected + tolerance, &
                                     name//"order "//i_order//" occurs about n_shuffles/6 times (got "// &
                                     order_count(i_order)//")")
        end do
    end subroutine test_random_shuffle_orders_of_three_equally_frequent

end module mod_test_random_gsl

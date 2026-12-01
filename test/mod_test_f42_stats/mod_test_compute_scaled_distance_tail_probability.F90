!> The `compute_scaled_distance_tail_probability` cases, both tiers: each distance d in `rdi`
!| gets T(d) = (#{D >= d} + c)/(|D| + c) against the distribution D in `sorted_rdi`, which is
!| given in any order. Every expected value is a count over a small D, done by hand, divided by
!| |D| + c; the division rounds correctly, so the comparisons are exact. Arguments are numbered as
!| the wrappers' dummies: n_genes 1, rdi 2, sorted_rdi 3, then c_const 5 in the plain tier,
!| sorted_rdi_perm 4 and c_const 6 in the expert one.
!|
!| Not pinned: `tail_probability` after a refusal, and what the expert tier returns for a
!| permutation that does not sort `sorted_rdi` (both undocumented).
module mod_test_compute_scaled_distance_tail_probability
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_stats, only: compute_scaled_distance_tail_probability, compute_scaled_distance_tail_probability_expert
    use f42_math_impl, only: below
    use tox_errors
    use test_suite, only: test_case
    use mod_test_f42_stats_fixtures, only: UNWRITTEN_REAL, N_NON_FINITE, NON_FINITE_NAMES, non_finite_value
    implicit none
    private
    public :: get_all_tests_compute_scaled_distance_tail_probability

    integer(int32), parameter :: ARG_N_GENES = 1, ARG_RDI = 2, ARG_SORTED_RDI = 3, ARG_C_CONST_PLAIN = 5, &
                                 ARG_PERM = 4, ARG_C_CONST_EXPERT = 6

contains

    !> Every case of `compute_scaled_distance_tail_probability` and its expert tier.
    function get_all_tests_compute_scaled_distance_tail_probability() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(10))
        all_tests(1) = test_case("test_tail_probability_values", test_tail_probability_values)
        all_tests(2) = test_case("test_tail_probability_ties", test_tail_probability_ties)
        all_tests(3) = test_case("test_tail_probability_distances_off_the_distribution", &
                                 test_tail_probability_distances_off_the_distribution)
        all_tests(4) = test_case("test_tail_probability_zero_c", test_tail_probability_zero_c)
        all_tests(5) = test_case("test_tail_probability_negative_distance", test_tail_probability_negative_distance)
        all_tests(6) = test_case("test_tail_probability_expert", test_tail_probability_expert)
        all_tests(7) = test_case("test_tail_probability_dimensions", test_tail_probability_dimensions)
        all_tests(8) = test_case("test_tail_probability_rejects_nan_and_inf", test_tail_probability_rejects_nan_and_inf)
        all_tests(9) = test_case("test_tail_probability_expert_perm_bounds", test_tail_probability_expert_perm_bounds)
        all_tests(10) = test_case("test_tail_probability_c_const_bound", test_tail_probability_c_const_bound)
    end function get_all_tests_compute_scaled_distance_tail_probability

    !> Calls the plain tier, which sorts the distribution for itself, and checks ierr OK and each
    !| tail probability, exactly.
    subroutine check_tail(rdi, sorted_rdi, c_const, expected, msg)
        real(real64), contiguous, intent(in) :: rdi(:), sorted_rdi(:), expected(:)
        real(real64), intent(in) :: c_const
        character(*), intent(in) :: msg
        real(real64) :: tail_probability(size(rdi))
        integer(int32) :: ierr

        tail_probability = UNWRITTEN_REAL
        call compute_scaled_distance_tail_probability(size(rdi, kind=int32), rdi, sorted_rdi, tail_probability, &
                                                      c_const, ierr)
        call assert_err(ierr, ERR_OK, msg//": ierr")
        call assert_equal_array_real(tail_probability, expected, size(expected, kind=int32), 0.0_real64, msg)
    end subroutine check_tail

    !> Calls both tiers and checks that each refuses with `code`, naming argument `arg_pos_plain`
    !| in the plain tier and `arg_pos_expert` in the expert one. The expert tier gets the identity
    !| permutation, which is in range for any n_genes >= 1.
    subroutine check_refused(n_genes, rdi, sorted_rdi, c_const, code, arg_pos_plain, arg_pos_expert, msg)
        integer(int32), intent(in) :: n_genes, code, arg_pos_plain, arg_pos_expert
        real(real64), contiguous, intent(in) :: rdi(:), sorted_rdi(:)
        real(real64), intent(in) :: c_const
        character(*), intent(in) :: msg
        real(real64) :: tail_probability(size(rdi))
        integer(int32) :: sorted_rdi_perm(size(rdi)), ierr, i_gene

        do i_gene = 1, size(rdi)
            sorted_rdi_perm(i_gene) = i_gene
        end do
        call compute_scaled_distance_tail_probability(n_genes, rdi, sorted_rdi, tail_probability, c_const, ierr)
        call assert_err(ierr, code, msg//" (plain)", arg_pos_plain)
        call compute_scaled_distance_tail_probability_expert(n_genes, rdi, sorted_rdi, sorted_rdi_perm, &
                                                             tail_probability, c_const, ierr)
        call assert_err(ierr, code, msg//" (expert)", arg_pos_expert)
    end subroutine check_refused

    !> D = [4, 1, 3, 2], scored against itself with c = 1, so |D| + c = 5: 4 has one value of D
    !| at or above it, 1 has all four, 3 has two, 2 has three, giving 2/5, 5/5, 3/5 and 4/5.
    subroutine test_tail_probability_values()
        real(real64) :: distribution(4), expected(4)

        distribution = [4.0_real64, 1.0_real64, 3.0_real64, 2.0_real64]
        expected = [2.0_real64/5.0_real64, 1.0_real64, 3.0_real64/5.0_real64, 4.0_real64/5.0_real64]
        call check_tail(distribution, distribution, 1.0_real64, expected, "test_tail_probability_values")
    end subroutine test_tail_probability_values

    !> Equal values count each (>=): in D = [1, 2, 2, 3] a distance of 2 has three values at or
    !| above it, so (3 + 1)/5 for both twos, 2/5 for 3 and 5/5 for 1.
    subroutine test_tail_probability_ties()
        real(real64) :: distribution(4), rdi(4), expected(4)

        distribution = [1.0_real64, 2.0_real64, 2.0_real64, 3.0_real64]
        rdi = [2.0_real64, 2.0_real64, 3.0_real64, 1.0_real64]
        expected = [4.0_real64/5.0_real64, 4.0_real64/5.0_real64, 2.0_real64/5.0_real64, 1.0_real64]
        call check_tail(rdi, distribution, 1.0_real64, expected, "test_tail_probability_ties")
    end subroutine test_tail_probability_ties

    !> The distances need not come from D. Against D = [5, 1, 7, 3] (1, 3, 5, 7 sorted), c = 1:
    !| 4 has two values above it, 3/5; 3 counts itself, three values, 4/5; the next double above 3
    !| no longer does, 3/5; 8 is above every value, so only c remains, 1/5. Then 0 lies below
    !| every value, 5/5; 7 is the maximum, 2/5; 1 is the minimum, 5/5; just below 1, 5/5.
    subroutine test_tail_probability_distances_off_the_distribution()
        real(real64) :: distribution(4), rdi(4), expected(4)

        distribution = [5.0_real64, 1.0_real64, 7.0_real64, 3.0_real64]

        rdi = [4.0_real64, 3.0_real64, nearest(3.0_real64, 1.0_real64), 8.0_real64]
        expected = [3.0_real64/5.0_real64, 4.0_real64/5.0_real64, 3.0_real64/5.0_real64, 1.0_real64/5.0_real64]
        call check_tail(rdi, distribution, 1.0_real64, expected, &
                        "test_tail_probability_distances_off_the_distribution: 4, 3, 3+, 8")

        rdi = [0.0_real64, 7.0_real64, 1.0_real64, nearest(1.0_real64, -1.0_real64)]
        expected = [1.0_real64, 2.0_real64/5.0_real64, 1.0_real64, 1.0_real64]
        call check_tail(rdi, distribution, 1.0_real64, expected, &
                        "test_tail_probability_distances_off_the_distribution: 0, 7, 1, 1-")
    end subroutine test_tail_probability_distances_off_the_distribution

    !> c = 0 is the plain fraction of D at or above d, with |D| = 4 as the denominator: against
    !| D = [5, 1, 7, 3], 8 gets 0/4, 0 gets 4/4, 7 gets 1/4 and 3 gets 3/4, in both tiers.
    subroutine test_tail_probability_zero_c()
        real(real64) :: distribution(4), rdi(4), expected(4), tail_probability(4)
        integer(int32) :: sorted_rdi_perm(4), ierr

        distribution = [5.0_real64, 1.0_real64, 7.0_real64, 3.0_real64]
        rdi = [8.0_real64, 0.0_real64, 7.0_real64, 3.0_real64]
        expected = [0.0_real64, 1.0_real64, 0.25_real64, 0.75_real64]
        call check_tail(rdi, distribution, 0.0_real64, expected, "test_tail_probability_zero_c")

        sorted_rdi_perm = [2, 4, 1, 3]
        tail_probability = UNWRITTEN_REAL
        call compute_scaled_distance_tail_probability_expert(4_int32, rdi, distribution, sorted_rdi_perm, &
                                                             tail_probability, 0.0_real64, ierr)
        call assert_err(ierr, ERR_OK, "test_tail_probability_zero_c: expert, ierr")
        call assert_equal_array_real(tail_probability, expected, 4, 0.0_real64, "test_tail_probability_zero_c: expert")
    end subroutine test_tail_probability_zero_c

    !> A negative distance gets 1 whatever D holds: -1 and -tiny against D = [1, 2, 3, 4]; beside
    !| them 0 has all four values above it, 5/5, and 2 has three, 4/5.
    subroutine test_tail_probability_negative_distance()
        real(real64) :: distribution(4), rdi(4), expected(4)

        distribution = [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64]
        rdi = [-1.0_real64, 0.0_real64, 0.0_real64, 2.0_real64]
        rdi(2) = below(0.0_real64)
        expected = [1.0_real64, 1.0_real64, 1.0_real64, 4.0_real64/5.0_real64]
        call check_tail(rdi, distribution, 1.0_real64, expected, "test_tail_probability_negative_distance")
    end subroutine test_tail_probability_negative_distance

    !> The expert tier takes the permutation as given: D = [4, 1, 3, 2] sorted by [2, 4, 3, 1]
    !| gives test_tail_probability_values' 2/5, 1, 3/5, 4/5.
    subroutine test_tail_probability_expert()
        real(real64) :: distribution(4), expected(4), tail_probability(4)
        integer(int32) :: sorted_rdi_perm(4), ierr

        distribution = [4.0_real64, 1.0_real64, 3.0_real64, 2.0_real64]
        sorted_rdi_perm = [2, 4, 3, 1]
        expected = [2.0_real64/5.0_real64, 1.0_real64, 3.0_real64/5.0_real64, 4.0_real64/5.0_real64]
        tail_probability = UNWRITTEN_REAL
        call compute_scaled_distance_tail_probability_expert(4_int32, distribution, distribution, sorted_rdi_perm, &
                                                             tail_probability, 1.0_real64, ierr)
        call assert_err(ierr, ERR_OK, "test_tail_probability_expert: ierr")
        call assert_equal_array_real(tail_probability, expected, 4, 0.0_real64, "test_tail_probability_expert")
    end subroutine test_tail_probability_expert

    !> n_genes is refused at 0 (ERR_EMPTY_INPUT) and -1 (ERR_INVALID_INPUT) by both tiers, naming
    !| it; 1 is accepted: a single distance, its own D, has itself at or above it, (1 + 1)/2.
    subroutine test_tail_probability_dimensions()
        real(real64) :: distribution(1), expected(1)

        distribution = [3.0_real64]
        call check_refused(0_int32, distribution, distribution, 1.0_real64, ERR_EMPTY_INPUT, ARG_N_GENES, ARG_N_GENES, &
                           "test_tail_probability_dimensions: 0")
        call check_refused(-1_int32, distribution, distribution, 1.0_real64, ERR_INVALID_INPUT, ARG_N_GENES, &
                           ARG_N_GENES, "test_tail_probability_dimensions: -1")
        expected = [1.0_real64]
        call check_tail(distribution, distribution, 1.0_real64, expected, "test_tail_probability_dimensions: 1")
    end subroutine test_tail_probability_dimensions

    !> NaN, +Inf and -Inf are refused by both tiers (ERR_NAN_INF) in rdi and sorted_rdi, in the
    !| first and in the last element, and in c_const, each naming its argument.
    subroutine test_tail_probability_rejects_nan_and_inf()
        real(real64) :: rdi(3), sorted_rdi(3)
        integer(int32) :: i_value, position
        character(len=80) :: what

        do i_value = 1, N_NON_FINITE
            what = "test_tail_probability_rejects_nan_and_inf: "//trim(NON_FINITE_NAMES(i_value))//" in"
            do position = 1, 3, 2
                call reset()
                rdi(position) = non_finite_value(i_value)
                call check_refused(3_int32, rdi, sorted_rdi, 1.0_real64, ERR_NAN_INF, ARG_RDI, ARG_RDI, &
                                   trim(what)//" rdi, element "//position)
                call reset()
                sorted_rdi(position) = non_finite_value(i_value)
                call check_refused(3_int32, rdi, sorted_rdi, 1.0_real64, ERR_NAN_INF, ARG_SORTED_RDI, ARG_SORTED_RDI, &
                                   trim(what)//" sorted_rdi, element "//position)
            end do
            call reset()
            call check_refused(3_int32, rdi, sorted_rdi, non_finite_value(i_value), ERR_NAN_INF, ARG_C_CONST_PLAIN, &
                               ARG_C_CONST_EXPERT, trim(what)//" c_const")
        end do

    contains

        subroutine reset()
            rdi = [1.0_real64, 2.0_real64, 3.0_real64]
            sorted_rdi = [1.0_real64, 2.0_real64, 3.0_real64]
        end subroutine reset
    end subroutine test_tail_probability_rejects_nan_and_inf

    !> Every entry of sorted_rdi_perm lies in [1, n_genes]: 0 and n_genes + 1 are refused, naming
    !| it. [3, 1, 2] sorts D = [2, 3, 1] and holds 1 and n_genes: accepted, with T(2) = 3/4,
    !| T(3) = 2/4 and T(1) = 4/4 at c = 1.
    subroutine test_tail_probability_expert_perm_bounds()
        real(real64) :: distribution(3), expected(3), tail_probability(3)
        integer(int32) :: sorted_rdi_perm(3), ierr

        distribution = [2.0_real64, 3.0_real64, 1.0_real64]
        expected = [0.75_real64, 0.5_real64, 1.0_real64]

        sorted_rdi_perm = [3, 1, 2]
        tail_probability = UNWRITTEN_REAL
        call compute_scaled_distance_tail_probability_expert(3_int32, distribution, distribution, sorted_rdi_perm, &
                                                             tail_probability, 1.0_real64, ierr)
        call assert_err(ierr, ERR_OK, "test_tail_probability_expert_perm_bounds: 1 and n_genes, ierr")
        call assert_equal_array_real(tail_probability, expected, 3, 0.0_real64, &
                                     "test_tail_probability_expert_perm_bounds: 1 and n_genes")

        sorted_rdi_perm = [0, 1, 2]
        call compute_scaled_distance_tail_probability_expert(3_int32, distribution, distribution, sorted_rdi_perm, &
                                                             tail_probability, 1.0_real64, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_tail_probability_expert_perm_bounds: 0", ARG_PERM)
        sorted_rdi_perm = [3, 1, 4]
        call compute_scaled_distance_tail_probability_expert(3_int32, distribution, distribution, sorted_rdi_perm, &
                                                             tail_probability, 1.0_real64, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_tail_probability_expert_perm_bounds: n_genes + 1", ARG_PERM)
    end subroutine test_tail_probability_expert_perm_bounds

    !> c_const is a pseudo-count and lies in [0, ...): -tiny is refused by both tiers
    !| (ERR_INVALID_INPUT), naming it; 0, the last valid value, is accepted by both
    !| (test_tail_probability_zero_c). (A negative c used to be taken: with n = 4 and c = -3.5 the
    !| "probabilities" came out as 1, -1, -3, -5.)
    subroutine test_tail_probability_c_const_bound()
        real(real64) :: distribution(4), rdi(4)

        distribution = [5.0_real64, 1.0_real64, 7.0_real64, 3.0_real64]
        rdi = [8.0_real64, 0.0_real64, 7.0_real64, 3.0_real64]
        call check_refused(4_int32, rdi, distribution, below(0.0_real64), ERR_INVALID_INPUT, ARG_C_CONST_PLAIN, &
                           ARG_C_CONST_EXPERT, "test_tail_probability_c_const_bound: -tiny")
    end subroutine test_tail_probability_c_const_bound
end module mod_test_compute_scaled_distance_tail_probability

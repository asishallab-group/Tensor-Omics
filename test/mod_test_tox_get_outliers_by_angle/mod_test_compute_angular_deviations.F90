!> The `compute_angular_deviations` cases: the angle of each gene to its family's direction in
!| exact geometry (parallel, orthogonal, antipodal, 60 degrees, huge components), every sentinel,
!| and every input check.
module mod_test_compute_angular_deviations
    use asserts
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use f42_math_impl, only: PI
    use tox_get_outliers_by_angle, only: compute_angular_deviations
    use tox_errors
    use test_suite, only: test_case
    use mod_test_tox_get_outliers_by_angle_fixtures, only: TOL_ULP, NAN_VALUE, INF_VALUE, UNWRITTEN, &
                                                          ANGULAR_DEVIATIONS_SENTINEL
    implicit none
    private
    public :: get_all_tests_compute_angular_deviations

contains

    !> Every case of `compute_angular_deviations`.
    function get_all_tests_compute_angular_deviations() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(2))
        all_tests(1) = test_case("test_angular_deviations_exact", test_angular_deviations_exact)
        all_tests(2) = test_case("test_validation_compute_angular_deviations", &
                                 test_validation_compute_angular_deviations)
    end function get_all_tests_compute_angular_deviations

    !> Angles of exact geometry: parallel 0, orthogonal pi/2, antipodal pi, cos = 1/2 gives pi/3.
    subroutine test_angular_deviations_exact()
        integer(int32), parameter :: n_axes = 2, n_genes = 9, n_families = 3
        real(real64) :: expression_vectors(n_axes, n_genes), family_directions(n_axes, n_families)
        integer(int32) :: gene_to_fam(n_genes), ierr
        real(real64) :: angular_deviations(n_genes)

        ! family 1 points along e1, family 2 has no direction (zero vector), family 3 is e1 at
        ! half length -- the angle does not depend on it
        family_directions = reshape([1.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, 0.5_real64, 0.0_real64], &
                                    [n_axes, n_families])
        ! gene 1 (2,0): cos 1, angle 0          gene 2 (0,3): cos 0, angle pi/2
        ! gene 3 (-1,0): cos -1, angle pi       gene 4 (1, sqrt 3): cos 1/2, angle pi/3
        ! gene 5 zero vector: sentinel         gene 6 no family: sentinel
        ! gene 7 in family 2 without direction: sentinel
        ! gene 8 (0,1) against the half-length e1: pi/2
        ! gene 9 (1e300, 1e300): pi/4, although its squared length overflows
        expression_vectors = reshape([2.0_real64, 0.0_real64, 0.0_real64, 3.0_real64, -1.0_real64, 0.0_real64, &
                                      1.0_real64, sqrt(3.0_real64), 0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64, &
                                      1.0_real64, 1.0_real64, 0.0_real64, 1.0_real64, 1.0e300_real64, 1.0e300_real64], &
                                     [n_axes, n_genes])
        gene_to_fam = [1, 1, 1, 1, 1, 0, 2, 3, 1]
        angular_deviations = UNWRITTEN

        call compute_angular_deviations(n_axes, n_genes, n_families, expression_vectors, family_directions, gene_to_fam, &
                                        angular_deviations, ierr=ierr)

        call assert_err(ierr, ERR_OK, "angular deviations exact: ierr")
        call assert_equal_real(angular_deviations(1), 0.0_real64, 0.0_real64, "angular deviations: parallel is 0")
        call assert_equal_real(angular_deviations(2), PI/2, TOL_ULP, "angular deviations: orthogonal is pi/2")
        call assert_equal_real(angular_deviations(3), PI, TOL_ULP, "angular deviations: antipodal is pi")
        call assert_equal_real(angular_deviations(4), PI/3, TOL_ULP, "angular deviations: cos 1/2 is pi/3")
        call assert_equal_real(angular_deviations(5), ANGULAR_DEVIATIONS_SENTINEL, 0.0_real64, &
                               "angular deviations: zero vector is the sentinel")
        call assert_equal_real(angular_deviations(6), ANGULAR_DEVIATIONS_SENTINEL, 0.0_real64, &
                               "angular deviations: no family is the sentinel")
        call assert_equal_real(angular_deviations(7), ANGULAR_DEVIATIONS_SENTINEL, 0.0_real64, &
                               "angular deviations: family without direction is the sentinel")
        call assert_equal_real(angular_deviations(8), PI/2, TOL_ULP, &
                               "angular deviations: independent of the direction's length")
        call assert_equal_real(angular_deviations(9), PI/4, TOL_ULP, "angular deviations: no overflow for huge values")
    end subroutine test_angular_deviations_exact

    subroutine test_validation_compute_angular_deviations()
        integer(int32), parameter :: fam_above_n_families(2) = [2, 1], fam_below_1(2) = [-3, 1]
        real(real64) :: expression_vectors(2, 2), directions(2, 1), bad_directions(2, 1), bad(2, 2), deviations(2)
        integer(int32) :: gene_to_fam(2), ierr

        expression_vectors = reshape([1.0_real64, 0.0_real64, 0.0_real64, 1.0_real64], [2, 2])
        directions = reshape([-1.0_real64, 1.0_real64], [2, 1])
        gene_to_fam = [1, 0]

        call compute_angular_deviations(2, 2, 1, expression_vectors, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_OK, "angular deviations: valid input, bounds -1 and 1 included")
        call compute_angular_deviations(0, 2, 1, expression_vectors, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "angular deviations: n_axes 0", 1)
        call compute_angular_deviations(2, 0, 1, expression_vectors, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "angular deviations: n_genes 0", 2)
        call compute_angular_deviations(2, 2, 0, expression_vectors, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_EMPTY_INPUT, "angular deviations: n_families 0", 3)
        bad = expression_vectors
        bad(1, 1) = NAN_VALUE
        call compute_angular_deviations(2, 2, 1, bad, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "angular deviations: NaN expression", 4)
        bad(1, 1) = INF_VALUE
        call compute_angular_deviations(2, 2, 1, bad, directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "angular deviations: infinite expression", 4)
        bad_directions = reshape([1.5_real64, 0.0_real64], [2, 1])
        call compute_angular_deviations(2, 2, 1, expression_vectors, bad_directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "angular deviations: direction above 1", 5)
        bad_directions = reshape([0.0_real64, -1.5_real64], [2, 1])
        call compute_angular_deviations(2, 2, 1, expression_vectors, bad_directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "angular deviations: direction below -1", 5)
        bad_directions = reshape([0.0_real64, NAN_VALUE], [2, 1])
        call compute_angular_deviations(2, 2, 1, expression_vectors, bad_directions, gene_to_fam, deviations, ierr=ierr)
        call assert_err(ierr, ERR_NAN_INF, "angular deviations: NaN direction", 5)
        call compute_angular_deviations(2, 2, 1, expression_vectors, directions, fam_above_n_families, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "angular deviations: gene_to_fam above n_families", 6)
        call compute_angular_deviations(2, 2, 1, expression_vectors, directions, fam_below_1, deviations, ierr=ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "angular deviations: gene_to_fam below 1", 6)
    end subroutine test_validation_compute_angular_deviations
end module mod_test_compute_angular_deviations

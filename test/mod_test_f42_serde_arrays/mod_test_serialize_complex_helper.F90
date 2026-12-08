!> The `serialize_complex_helper` cases, and through them its five `serialize_complex_<n>d` wrappers:
!| each file compared byte for byte with the image the fixtures spell out.
module mod_test_serialize_complex_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use test_suite, only: test_case
    use scratch_directory
    use file_contents, only: assert_file_equals, assert_no_file
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_serialize_complex
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_serialize_complex_helper

contains

    !> Every case of `serialize_complex_helper`.
    function get_all_tests_serialize_complex_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(9))
        all_tests(1) = test_case("test_serialize_complex_ranks_1_to_5", test_serialize_complex_ranks_1_to_5)
        all_tests(2) = test_case("test_serialize_complex_helper_rank_0", test_serialize_complex_helper_rank_0)
        all_tests(3) = test_case("test_serialize_complex_helper_rank_15", test_serialize_complex_helper_rank_15)
        all_tests(4) = test_case("test_serialize_complex_empty", test_serialize_complex_empty)
        all_tests(5) = test_case("test_serialize_complex_special_values", test_serialize_complex_special_values)
        all_tests(6) = test_case("test_serialize_complex_unwritable_path", test_serialize_complex_unwritable_path)
        all_tests(7) = test_case("test_serialize_complex_negative_n", test_serialize_complex_negative_n)
        all_tests(8) = test_case("test_serialize_complex_shape_must_hold_n", test_serialize_complex_shape_must_hold_n)
        all_tests(9) = test_case("test_serialize_complex_helper_rank_16_refused", test_serialize_complex_helper_rank_16_refused)
    end function get_all_tests_serialize_complex_helper

    !> Each wrapper writes the header and then the elements in column-major order.
    subroutine test_serialize_complex_ranks_1_to_5()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call serialize_complex_1d(COMPLEX_RANK_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_ranks_1_to_5: rank 1")
        call assert_file_equals(filename, complex_ranks_image(1), "test_serialize_complex_ranks_1_to_5: rank 1")
        call serialize_complex_2d(COMPLEX_RANK_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_ranks_1_to_5: rank 2")
        call assert_file_equals(filename, complex_ranks_image(2), "test_serialize_complex_ranks_1_to_5: rank 2")
        call serialize_complex_3d(COMPLEX_RANK_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_ranks_1_to_5: rank 3")
        call assert_file_equals(filename, complex_ranks_image(3), "test_serialize_complex_ranks_1_to_5: rank 3")
        call serialize_complex_4d(COMPLEX_RANK_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_ranks_1_to_5: rank 4")
        call assert_file_equals(filename, complex_ranks_image(4), "test_serialize_complex_ranks_1_to_5: rank 4")
        call serialize_complex_5d(COMPLEX_RANK_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_ranks_1_to_5: rank 5")
        call assert_file_equals(filename, complex_ranks_image(5), "test_serialize_complex_ranks_1_to_5: rank 5")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_ranks_1_to_5

    !> No extents and one element: a scalar, with 0 dimensions in the header.
    subroutine test_serialize_complex_helper_rank_0()
        complex(real64), parameter :: SCALAR(1) = [(0.25_real64, -0.5_real64)]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: no_extents(0), ierr

        call create_scratch_directory(scratch, "serialize_complex_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call serialize_complex_helper(SCALAR, 1, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_helper_rank_0")
        call assert_file_equals(filename, header_bytes(COMPLEX_CODE, no_extents)//real64_bytes(0.25_real64)//real64_bytes(-0.5_real64), &
                                "test_serialize_complex_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_helper_rank_0

    !> Fortran's maximum rank, the most the format holds, is written like any other.
    subroutine test_serialize_complex_helper_rank_15()
        complex(real64), parameter :: VALUES(6) = [(1.5_real64, -1.0_real64), (2.5_real64, -2.0_real64), &
                                                    (3.5_real64, -3.0_real64), (4.5_real64, -4.0_real64), &
                                                    (5.5_real64, -5.0_real64), (6.5_real64, -6.0_real64)]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call serialize_complex_helper(VALUES, 6, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_helper_rank_15")
        call assert_file_equals(filename, header_bytes(COMPLEX_CODE, SHAPE_RANK_15)//real64_bytes(1.5_real64) &
                                //real64_bytes(-1.0_real64)//real64_bytes(2.5_real64)//real64_bytes(-2.0_real64) &
                                //real64_bytes(3.5_real64)//real64_bytes(-3.0_real64)//real64_bytes(4.5_real64) &
                                //real64_bytes(-4.0_real64)//real64_bytes(5.5_real64)//real64_bytes(-5.0_real64) &
                                //real64_bytes(6.5_real64)//real64_bytes(-6.0_real64), "test_serialize_complex_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_helper_rank_15

    !> An empty array is a header with no elements: a 1-d one of length 0, and a 0x3 one.
    subroutine test_serialize_complex_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_empty")
        filename = scratch_file(scratch, "empty.bin")
        call serialize_complex_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_empty: length 0")
        call assert_file_equals(filename, header_bytes(COMPLEX_CODE, SHAPE_EMPTY_1D), "test_serialize_complex_empty: length 0")
        call serialize_complex_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_empty: 0x3")
        call assert_file_equals(filename, header_bytes(COMPLEX_CODE, SHAPE_EMPTY_2D), "test_serialize_complex_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_empty

    !> A file stores values, it does not judge them: the special reals of the fixtures, paired as
    !| real and imaginary parts, are written bit for bit (the analyses refuse NaN and Inf, not the
    !| storage).
    subroutine test_serialize_complex_special_values()
        integer(int32), parameter :: SHAPE_SPECIAL(1) = [N_SPECIAL_REALS/2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, expected
        real(real64) :: parts(N_SPECIAL_REALS)
        complex(real64) :: values(N_SPECIAL_REALS/2)
        integer(int32) :: ierr, i_value

        call create_scratch_directory(scratch, "serialize_complex_special_values")
        filename = scratch_file(scratch, "special.bin")
        call special_reals(parts)
        do i_value = 1, N_SPECIAL_REALS/2
            values(i_value) = cmplx(parts(2*i_value - 1), parts(2*i_value), real64)
        end do
        call serialize_complex_1d(values, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_special_values")
        expected = header_bytes(COMPLEX_CODE, SHAPE_SPECIAL)
        do i_value = 1, N_SPECIAL_REALS
            expected = expected//int64_bytes(SPECIAL_REAL_BITS(i_value))
        end do
        call assert_file_equals(filename, expected, "test_serialize_complex_special_values")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_special_values

    !> A path in a missing directory is refused, creates nothing, and closes no unit it never opened.
    subroutine test_serialize_complex_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/out.bin"
        call clear_stack()
        call serialize_complex_1d(COMPLEX_RANK_1, filename, ierr)
        call check_error_unit_connected("test_serialize_complex_unwritable_path")
        call assert_err(ierr, ERR_FILE_OPEN, "test_serialize_complex_unwritable_path")
        call assert_no_file(filename, "test_serialize_complex_unwritable_path")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_unwritable_path

    !> A negative number of elements is refused, naming it (argument 2), before a file is created.
    subroutine test_serialize_complex_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_negative_n")
        filename = scratch_file(scratch, "negative_n.bin")
        values = (1.5_real64, -1.0_real64)
        call serialize_complex_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_complex_negative_n", 2)
        call assert_no_file(filename, "test_serialize_complex_negative_n")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument 3), or
    !| the header would contradict the elements after it: 3x3 for two elements, and -1x-2, whose
    !| product is two, are refused before a file is created; 2x0 for no elements is an empty array.
    subroutine test_serialize_complex_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        complex(real64), parameter :: VALUES(2) = [(1.5_real64, -1.0_real64), (2.5_real64, -2.0_real64)]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call serialize_complex_helper(VALUES, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_serialize_complex_shape_must_hold_n: 3x3 for two", 3)
        call assert_no_file(filename, "test_serialize_complex_shape_must_hold_n: 3x3 for two")
        call serialize_complex_helper(VALUES, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_complex_shape_must_hold_n: -1x-2", 3)
        call assert_no_file(filename, "test_serialize_complex_shape_must_hold_n: -1x-2")
        call serialize_complex_helper(VALUES, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_complex_shape_must_hold_n: 2x0 for none")
        call assert_file_equals(filename, header_bytes(COMPLEX_CODE, TWO_BY_ZERO), "test_serialize_complex_shape_must_hold_n: 2x0 for none")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_shape_must_hold_n

    !> One dimension more than Fortran's maximum, which the format holds, is refused, naming the
    !| extents (argument 3), before a file is created: no reader could read it back.
    subroutine test_serialize_complex_helper_rank_16_refused()
        complex(real64), parameter :: VALUES(1) = [(0.5_real64, -1.0_real64)]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_complex_helper_rank_16_refused")
        filename = scratch_file(scratch, "rank_16.bin")
        call serialize_complex_helper(VALUES, 1, SHAPE_RANK_16, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_complex_helper_rank_16_refused", 3)
        call assert_no_file(filename, "test_serialize_complex_helper_rank_16_refused")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_complex_helper_rank_16_refused
end module mod_test_serialize_complex_helper

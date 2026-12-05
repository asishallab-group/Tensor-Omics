!> The `deserialize_complex_helper` cases, and through them its five `deserialize_complex_<n>d` wrappers:
!| each reads a file whose bytes the case spells out, and every element is compared by its bits.
module mod_test_deserialize_complex_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_TYPE_MISMATCH, ERR_DIM_MISMATCH, ERR_READ_DATA, &
                          ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_deserialize_complex
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_deserialize_complex_helper

contains

    !> Every case of `deserialize_complex_helper`.
    function get_all_tests_deserialize_complex_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(11))
        all_tests(1) = test_case("test_deserialize_complex_ranks_1_to_5", test_deserialize_complex_ranks_1_to_5)
        all_tests(2) = test_case("test_deserialize_complex_helper_rank_0", test_deserialize_complex_helper_rank_0)
        all_tests(3) = test_case("test_deserialize_complex_helper_rank_15", test_deserialize_complex_helper_rank_15)
        all_tests(4) = test_case("test_deserialize_complex_empty", test_deserialize_complex_empty)
        all_tests(5) = test_case("test_deserialize_complex_type_mismatch", test_deserialize_complex_type_mismatch)
        all_tests(6) = test_case("test_deserialize_complex_shape_mismatch", test_deserialize_complex_shape_mismatch)
        all_tests(7) = test_case("test_deserialize_complex_short_payload", test_deserialize_complex_short_payload)
        all_tests(8) = test_case("test_deserialize_complex_missing_file", test_deserialize_complex_missing_file)
        all_tests(9) = test_case("test_deserialize_complex_special_values", test_deserialize_complex_special_values)
        all_tests(10) = test_case("test_deserialize_complex_negative_n", test_deserialize_complex_negative_n)
        all_tests(11) = test_case("test_deserialize_complex_shape_must_hold_n", test_deserialize_complex_shape_must_hold_n)
    end function get_all_tests_deserialize_complex_helper

    !> Each wrapper reads the elements of a file in column-major order.
    subroutine test_deserialize_complex_ranks_1_to_5()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: rank_1(3), rank_2(2, 3), rank_3(2, 1, 2), rank_4(2, 1, 1, 2), rank_5(1, 2, 1, 1, 2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call write_scratch_file(filename, complex_ranks_image(1))
        call deserialize_complex_1d(rank_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_ranks_1_to_5: rank 1")
        call assert_same_bits_complex(rank_1, COMPLEX_RANK_1, size(rank_1), "test_deserialize_complex_ranks_1_to_5: rank 1")
        call write_scratch_file(filename, complex_ranks_image(2))
        call deserialize_complex_2d(rank_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_ranks_1_to_5: rank 2")
        call assert_same_bits_complex(rank_2, COMPLEX_RANK_2, size(rank_2), "test_deserialize_complex_ranks_1_to_5: rank 2")
        call write_scratch_file(filename, complex_ranks_image(3))
        call deserialize_complex_3d(rank_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_ranks_1_to_5: rank 3")
        call assert_same_bits_complex(rank_3, COMPLEX_RANK_3, size(rank_3), "test_deserialize_complex_ranks_1_to_5: rank 3")
        call write_scratch_file(filename, complex_ranks_image(4))
        call deserialize_complex_4d(rank_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_ranks_1_to_5: rank 4")
        call assert_same_bits_complex(rank_4, COMPLEX_RANK_4, size(rank_4), "test_deserialize_complex_ranks_1_to_5: rank 4")
        call write_scratch_file(filename, complex_ranks_image(5))
        call deserialize_complex_5d(rank_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_ranks_1_to_5: rank 5")
        call assert_same_bits_complex(rank_5, COMPLEX_RANK_5, size(rank_5), "test_deserialize_complex_ranks_1_to_5: rank 5")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_ranks_1_to_5

    !> A file with 0 dimensions holds one element, read with no extents.
    subroutine test_deserialize_complex_helper_rank_0()
        complex(real64), parameter :: EXPECTED(1) = [(0.25_real64, -0.5_real64)]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: scalar(1)
        integer(int32) :: no_extents(0), ierr

        call create_scratch_directory(scratch, "deserialize_complex_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, no_extents)//real64_bytes(0.25_real64) &
                                //real64_bytes(-0.5_real64))
        call deserialize_complex_helper(scalar, 1, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_helper_rank_0")
        call assert_same_bits_complex(scalar, EXPECTED, 1, "test_deserialize_complex_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_helper_rank_0

    !> A file of Fortran's maximum rank is read like any other.
    subroutine test_deserialize_complex_helper_rank_15()
        complex(real64), parameter :: EXPECTED(6) = [(1.5_real64, -1.0_real64), (2.5_real64, -2.0_real64), &
                                                      (3.5_real64, -3.0_real64), (4.5_real64, -4.0_real64), &
                                                      (5.5_real64, -5.0_real64), (6.5_real64, -6.0_real64)]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: values(6)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, SHAPE_RANK_15)//real64_bytes(1.5_real64) &
                                //real64_bytes(-1.0_real64)//real64_bytes(2.5_real64)//real64_bytes(-2.0_real64) &
                                //real64_bytes(3.5_real64)//real64_bytes(-3.0_real64)//real64_bytes(4.5_real64) &
                                //real64_bytes(-4.0_real64)//real64_bytes(5.5_real64)//real64_bytes(-5.0_real64) &
                                //real64_bytes(6.5_real64)//real64_bytes(-6.0_real64))
        call deserialize_complex_helper(values, 6, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_helper_rank_15")
        call assert_same_bits_complex(values, EXPECTED, 6, "test_deserialize_complex_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_helper_rank_15

    !> A header with no elements reads into an empty array: length 0, and 0x3.
    subroutine test_deserialize_complex_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_empty")
        filename = scratch_file(scratch, "empty.bin")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, SHAPE_EMPTY_1D))
        call deserialize_complex_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_empty: length 0")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, SHAPE_EMPTY_2D))
        call deserialize_complex_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_empty

    !> A file of every other type is refused: integer, real, logical, and strings of length 16.
    subroutine test_deserialize_complex_type_mismatch()
        integer(int32), parameter :: OTHER_CODES(4) = [INTEGER_CODE, REAL_CODE, LOGICAL_CODE, 16]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: values(2)
        integer(int32) :: ierr, i_code

        call create_scratch_directory(scratch, "deserialize_complex_type_mismatch")
        filename = scratch_file(scratch, "other_type.bin")
        do i_code = 1, size(OTHER_CODES, kind=int32)
            call write_scratch_file(filename, other_type_file(OTHER_CODES(i_code)))
            call deserialize_complex_1d(values, filename, ierr)
            call assert_err(ierr, ERR_TYPE_MISMATCH, "test_deserialize_complex_type_mismatch: type code "//OTHER_CODES(i_code))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_type_mismatch

    !> A 2x3 file is refused by 2x4, 3x3, 2x3x1 and 2 arrays, and read by a 2x3 one.
    subroutine test_deserialize_complex_shape_mismatch()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: more_columns(2, 4), more_rows(3, 3), more_dims(2, 3, 1), fewer_dims(2), same_shape(2, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_shape_mismatch")
        filename = scratch_file(scratch, "two_by_three.bin")
        call write_scratch_file(filename, complex_ranks_image(2))
        call deserialize_complex_2d(more_columns, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_complex_shape_mismatch: 2x3 into 2x4")
        call deserialize_complex_2d(more_rows, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_complex_shape_mismatch: 2x3 into 3x3")
        call deserialize_complex_3d(more_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_complex_shape_mismatch: 2x3 into 2x3x1")
        call deserialize_complex_1d(fewer_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_complex_shape_mismatch: 2x3 into 2")
        call deserialize_complex_2d(same_shape, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_shape_mismatch: 2x3 into 2x3")
        call assert_same_bits_complex(same_shape, COMPLEX_RANK_2, size(same_shape), "test_deserialize_complex_shape_mismatch: values")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_shape_mismatch

    !> A file one element short is refused.
    subroutine test_deserialize_complex_short_payload()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: values(3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_short_payload")
        filename = scratch_file(scratch, "short.bin")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, SHAPE_RANK_1)//real64_bytes(1.5_real64) &
                                //real64_bytes(-1.0_real64)//real64_bytes(-2.5_real64)//real64_bytes(2.0_real64))
        call deserialize_complex_1d(values, filename, ierr)
        call assert_err(ierr, ERR_READ_DATA, "test_deserialize_complex_short_payload")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_short_payload

    !> A missing file is refused, and no unit it never opened is closed.
    subroutine test_deserialize_complex_missing_file()
        type(scratch_directory_type) :: scratch
        complex(real64) :: values(3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_missing_file")
        call clear_stack()
        call deserialize_complex_1d(values, scratch%path//"/missing.bin", ierr)
        call check_error_unit_connected("test_deserialize_complex_missing_file")
        call assert_err(ierr, ERR_FILE_OPEN, "test_deserialize_complex_missing_file")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_missing_file

    !> The special reals of the fixtures, paired as real and imaginary parts, are read bit for bit.
    subroutine test_deserialize_complex_special_values()
        integer(int32), parameter :: SHAPE_SPECIAL(1) = [N_SPECIAL_REALS/2]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, image
        real(real64) :: parts(N_SPECIAL_REALS)
        complex(real64) :: values(N_SPECIAL_REALS/2), expected(N_SPECIAL_REALS/2)
        integer(int32) :: ierr, i_value

        call create_scratch_directory(scratch, "deserialize_complex_special_values")
        filename = scratch_file(scratch, "special.bin")
        image = header_bytes(COMPLEX_CODE, SHAPE_SPECIAL)
        do i_value = 1, N_SPECIAL_REALS
            image = image//int64_bytes(SPECIAL_REAL_BITS(i_value))
        end do
        call write_scratch_file(filename, image)
        call deserialize_complex_1d(values, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_special_values")
        call special_reals(parts)
        do i_value = 1, N_SPECIAL_REALS/2
            expected(i_value) = cmplx(parts(2*i_value - 1), parts(2*i_value), real64)
            call assert_same_bits_complex(values(i_value:i_value), expected(i_value:i_value), 1, &
                                          "test_deserialize_complex_special_values: " &
                                          //trim(SPECIAL_REAL_NAMES(2*i_value - 1))//" and " &
                                          //trim(SPECIAL_REAL_NAMES(2*i_value)))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_special_values

    !> A negative number of elements is refused, naming it (argument 2).
    subroutine test_deserialize_complex_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_negative_n")
        filename = scratch_file(scratch, "one.bin")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, SHAPE_ONE)//complex_bytes((1.5_real64, -1.0_real64)))
        call deserialize_complex_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_complex_negative_n", 2)
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument
    !| 3): asked for 3x3 with room for two, a 3x3 file is refused instead of read in part;
    !| -1x-2, whose product is two, is refused too; 2x0 with room for none reads a 2x0 file.
    subroutine test_deserialize_complex_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        complex(real64) :: values(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_complex_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, THREE_BY_THREE)//zero_bytes(9*16))
        call deserialize_complex_helper(values, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_deserialize_complex_shape_must_hold_n: 3x3 into two", 3)
        call deserialize_complex_helper(values, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_complex_shape_must_hold_n: -1x-2", 3)
        call write_scratch_file(filename, header_bytes(COMPLEX_CODE, TWO_BY_ZERO))
        call deserialize_complex_helper(values, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_complex_shape_must_hold_n: 2x0 into none")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_complex_shape_must_hold_n
end module mod_test_deserialize_complex_helper

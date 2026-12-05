!> The `deserialize_logical_helper` cases, and through them its five `deserialize_logical_<n>d` wrappers:
!| each reads a file whose bytes the case spells out, and every flag is tested with `if` alone.
module mod_test_deserialize_logical_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use test_suite, only: test_case
    use scratch_directory
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_TYPE_MISMATCH, ERR_DIM_MISMATCH, ERR_READ_DATA, &
                          ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_deserialize_logical
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_deserialize_logical_helper

contains

    !> Every case of `deserialize_logical_helper`.
    function get_all_tests_deserialize_logical_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(12))
        all_tests(1) = test_case("test_deserialize_logical_ranks_1_to_5", test_deserialize_logical_ranks_1_to_5)
        all_tests(2) = test_case("test_deserialize_logical_helper_rank_0", test_deserialize_logical_helper_rank_0)
        all_tests(3) = test_case("test_deserialize_logical_helper_rank_15", test_deserialize_logical_helper_rank_15)
        all_tests(4) = test_case("test_deserialize_logical_empty", test_deserialize_logical_empty)
        all_tests(5) = test_case("test_deserialize_logical_type_mismatch", test_deserialize_logical_type_mismatch)
        all_tests(6) = test_case("test_deserialize_logical_shape_mismatch", test_deserialize_logical_shape_mismatch)
        all_tests(7) = test_case("test_deserialize_logical_short_payload", test_deserialize_logical_short_payload)
        all_tests(8) = test_case("test_deserialize_logical_missing_file", test_deserialize_logical_missing_file)
        all_tests(9) = test_case("test_deserialize_logical_negative_n", test_deserialize_logical_negative_n)
        all_tests(10) = test_case("test_deserialize_logical_shape_must_hold_n", test_deserialize_logical_shape_must_hold_n)
        all_tests(11) = test_case("test_deserialize_logical_nonzero_bytes", test_deserialize_logical_nonzero_bytes)
        all_tests(12) = test_case("test_deserialize_logical_chunk_boundaries", test_deserialize_logical_chunk_boundaries)
    end function get_all_tests_deserialize_logical_helper

    !> Each wrapper reads the elements of a file in column-major order.
    subroutine test_deserialize_logical_ranks_1_to_5()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: rank_1(3), rank_2(2, 3), rank_3(2, 1, 2), rank_4(2, 1, 1, 2), rank_5(1, 2, 1, 1, 2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call write_scratch_file(filename, logical_ranks_image(1))
        call deserialize_logical_1d(rank_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_ranks_1_to_5: rank 1")
        call assert_same_flags(rank_1, LOGICAL_RANK_1, size(rank_1), "test_deserialize_logical_ranks_1_to_5: rank 1")
        call write_scratch_file(filename, logical_ranks_image(2))
        call deserialize_logical_2d(rank_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_ranks_1_to_5: rank 2")
        call assert_same_flags(rank_2, LOGICAL_RANK_2, size(rank_2), "test_deserialize_logical_ranks_1_to_5: rank 2")
        call write_scratch_file(filename, logical_ranks_image(3))
        call deserialize_logical_3d(rank_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_ranks_1_to_5: rank 3")
        call assert_same_flags(rank_3, LOGICAL_RANK_3, size(rank_3), "test_deserialize_logical_ranks_1_to_5: rank 3")
        call write_scratch_file(filename, logical_ranks_image(4))
        call deserialize_logical_4d(rank_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_ranks_1_to_5: rank 4")
        call assert_same_flags(rank_4, LOGICAL_RANK_4, size(rank_4), "test_deserialize_logical_ranks_1_to_5: rank 4")
        call write_scratch_file(filename, logical_ranks_image(5))
        call deserialize_logical_5d(rank_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_ranks_1_to_5: rank 5")
        call assert_same_flags(rank_5, LOGICAL_RANK_5, size(rank_5), "test_deserialize_logical_ranks_1_to_5: rank 5")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_ranks_1_to_5

    !> A file with 0 dimensions holds one element, read with no extents.
    subroutine test_deserialize_logical_helper_rank_0()
        logical(c_bool), parameter :: EXPECTED(1) = [.true._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: scalar(1)
        integer(int32) :: no_extents(0), ierr

        call create_scratch_directory(scratch, "deserialize_logical_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, no_extents)//achar(1))
        call deserialize_logical_helper(scalar, 1, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_helper_rank_0")
        call assert_same_flags(scalar, EXPECTED, 1, "test_deserialize_logical_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_helper_rank_0

    !> A file of Fortran's maximum rank is read like any other.
    subroutine test_deserialize_logical_helper_rank_15()
        logical(c_bool), parameter :: EXPECTED(6) = [.true._c_bool, .false._c_bool, .false._c_bool, .true._c_bool, &
                                                      .true._c_bool, .false._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(6)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, SHAPE_RANK_15)//achar(1)//achar(0)//achar(0) &
                                //achar(1)//achar(1)//achar(0))
        call deserialize_logical_helper(values, 6, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_helper_rank_15")
        call assert_same_flags(values, EXPECTED, 6, "test_deserialize_logical_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_helper_rank_15

    !> A header with no elements reads into an empty array: length 0, and 0x3.
    subroutine test_deserialize_logical_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_empty")
        filename = scratch_file(scratch, "empty.bin")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, SHAPE_EMPTY_1D))
        call deserialize_logical_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_empty: length 0")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, SHAPE_EMPTY_2D))
        call deserialize_logical_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_empty

    !> A file of every other type is refused: integer, real, complex, and strings of length 1.
    subroutine test_deserialize_logical_type_mismatch()
        integer(int32), parameter :: OTHER_CODES(4) = [INTEGER_CODE, REAL_CODE, COMPLEX_CODE, 1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(2)
        integer(int32) :: ierr, i_code

        call create_scratch_directory(scratch, "deserialize_logical_type_mismatch")
        filename = scratch_file(scratch, "other_type.bin")
        do i_code = 1, size(OTHER_CODES, kind=int32)
            call write_scratch_file(filename, other_type_file(OTHER_CODES(i_code)))
            call deserialize_logical_1d(values, filename, ierr)
            call assert_err(ierr, ERR_TYPE_MISMATCH, "test_deserialize_logical_type_mismatch: type code "//OTHER_CODES(i_code))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_type_mismatch

    !> A 2x3 file is refused by 2x4, 3x3, 2x3x1 and 2 arrays, and read by a 2x3 one.
    subroutine test_deserialize_logical_shape_mismatch()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: more_columns(2, 4), more_rows(3, 3), more_dims(2, 3, 1), fewer_dims(2), same_shape(2, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_shape_mismatch")
        filename = scratch_file(scratch, "two_by_three.bin")
        call write_scratch_file(filename, logical_ranks_image(2))
        call deserialize_logical_2d(more_columns, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_logical_shape_mismatch: 2x3 into 2x4")
        call deserialize_logical_2d(more_rows, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_logical_shape_mismatch: 2x3 into 3x3")
        call deserialize_logical_3d(more_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_logical_shape_mismatch: 2x3 into 2x3x1")
        call deserialize_logical_1d(fewer_dims, filename, ierr)
        call assert_err(ierr, ERR_DIM_MISMATCH, "test_deserialize_logical_shape_mismatch: 2x3 into 2")
        call deserialize_logical_2d(same_shape, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_shape_mismatch: 2x3 into 2x3")
        call assert_same_flags(same_shape, LOGICAL_RANK_2, size(same_shape), "test_deserialize_logical_shape_mismatch: values")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_shape_mismatch

    !> A file one element short is refused.
    subroutine test_deserialize_logical_short_payload()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_short_payload")
        filename = scratch_file(scratch, "short.bin")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, SHAPE_RANK_1)//achar(1)//achar(0))
        call deserialize_logical_1d(values, filename, ierr)
        call assert_err(ierr, ERR_READ_DATA, "test_deserialize_logical_short_payload")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_short_payload

    !> A missing file is refused, and no unit it never opened is closed.
    subroutine test_deserialize_logical_missing_file()
        type(scratch_directory_type) :: scratch
        logical(c_bool) :: values(3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_missing_file")
        call clear_stack()
        call deserialize_logical_1d(values, scratch%path//"/missing.bin", ierr)
        call check_error_unit_connected("test_deserialize_logical_missing_file")
        call assert_err(ierr, ERR_FILE_OPEN, "test_deserialize_logical_missing_file")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_missing_file

    !> A negative number of elements is refused, naming it (argument 2).
    subroutine test_deserialize_logical_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_negative_n")
        filename = scratch_file(scratch, "one.bin")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, SHAPE_ONE)//achar(1))
        call deserialize_logical_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_logical_negative_n", 2)
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument
    !| 3): asked for 3x3 with room for two, a 3x3 file is refused instead of read in part;
    !| -1x-2, whose product is two, is refused too; 2x0 with room for none reads a 2x0 file.
    subroutine test_deserialize_logical_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(2)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "deserialize_logical_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, THREE_BY_THREE)//zero_bytes(9*1))
        call deserialize_logical_helper(values, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_deserialize_logical_shape_must_hold_n: 3x3 into two", 3)
        call deserialize_logical_helper(values, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_deserialize_logical_shape_must_hold_n: -1x-2", 3)
        call write_scratch_file(filename, header_bytes(LOGICAL_CODE, TWO_BY_ZERO))
        call deserialize_logical_helper(values, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_shape_must_hold_n: 2x0 into none")
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_shape_must_hold_n

    !> Any nonzero byte is a true flag and 00 a false one, whoever wrote the file: a read flag is
    !| this build's own true, so `if`, `.not.` and `.eqv.` agree on it (`.not.` of a stored 02 or
    !| FF is true under gfortran, and ifx's `.eqv. .true.` of 02 is false, if the byte is kept).
    subroutine test_deserialize_logical_nonzero_bytes()
        integer(int32), parameter :: N_FLAGS = 6
        integer(int32), parameter :: SHAPE_FLAGS(1) = [N_FLAGS]
        integer(int32), parameter :: BYTES(N_FLAGS) = [0, 1, 2, 127, 128, 255]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, image
        logical(c_bool) :: flags(N_FLAGS)
        integer(int32) :: ierr, i_flag
        logical :: set

        call create_scratch_directory(scratch, "deserialize_logical_nonzero_bytes")
        filename = scratch_file(scratch, "bytes.bin")
        image = header_bytes(LOGICAL_CODE, SHAPE_FLAGS)
        do i_flag = 1, N_FLAGS
            image = image//byte_char(BYTES(i_flag))
        end do
        call write_scratch_file(filename, image)
        call deserialize_logical_1d(flags, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_deserialize_logical_nonzero_bytes")
        do i_flag = 1, N_FLAGS
            set = .false.
            if (flags(i_flag)) set = .true.
            call assert_true(set .eqv. BYTES(i_flag) /= 0, "test_deserialize_logical_nonzero_bytes: if, byte "//BYTES(i_flag))
            call assert_true((.not. flags(i_flag)) .eqv. BYTES(i_flag) == 0, "test_deserialize_logical_nonzero_bytes: .not., byte "//BYTES(i_flag))
            call assert_true((flags(i_flag) .eqv. .true._c_bool) .eqv. BYTES(i_flag) /= 0, &
                             "test_deserialize_logical_nonzero_bytes: .eqv. .true., byte "//BYTES(i_flag))
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_nonzero_bytes

    !> The bytes are converted 4096 at a time: 4096 flags fill one chunk, 4097 start a second, and
    !| 8192 fill two; every third flag is true, so a flag dropped or repeated at a boundary shows.
    subroutine test_deserialize_logical_chunk_boundaries()
        integer(int32), parameter :: COUNTS(3) = [4096, 4097, 8192]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, image
        logical(c_bool) :: flags(8192), expected(8192)
        integer(int32) :: extents(1), ierr, i_count, i_flag

        call create_scratch_directory(scratch, "deserialize_logical_chunk_boundaries")
        filename = scratch_file(scratch, "chunks.bin")
        do i_flag = 1, size(expected, kind=int32)
            expected(i_flag) = mod(i_flag, 3) == 0
        end do
        do i_count = 1, size(COUNTS, kind=int32)
            extents(1) = COUNTS(i_count)
            image = header_bytes(LOGICAL_CODE, extents)
            do i_flag = 1, COUNTS(i_count)
                image = image//flag_byte(expected(i_flag))
            end do
            call write_scratch_file(filename, image)
            call deserialize_logical_helper(flags, COUNTS(i_count), extents, filename, ierr)
            call assert_err(ierr, ERR_OK, "test_deserialize_logical_chunk_boundaries: "//COUNTS(i_count)//" flags")
            call assert_same_flags(flags, expected, COUNTS(i_count), "test_deserialize_logical_chunk_boundaries: "//COUNTS(i_count)//" flags")
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_deserialize_logical_chunk_boundaries
end module mod_test_deserialize_logical_helper

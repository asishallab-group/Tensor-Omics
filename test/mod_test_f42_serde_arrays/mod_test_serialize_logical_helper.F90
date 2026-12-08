!> The `serialize_logical_helper` cases, and through them its five `serialize_logical_<n>d` wrappers:
!| each file compared byte for byte with the image the fixtures spell out, so a true flag must be
!| written as 01 whatever bytes the compiler holds it in.
module mod_test_serialize_logical_helper
    use asserts
    use, intrinsic :: iso_fortran_env, only: int8, int32
    use, intrinsic :: iso_c_binding, only: c_bool
    use test_suite, only: test_case
    use scratch_directory
    use file_contents, only: assert_file_equals, assert_no_file
    use tox_errors, only: ERR_OK, ERR_FILE_OPEN, ERR_INVALID_INPUT, ERR_SIZE_MISMATCH
    use f42_serde_arrays_serialize_logical
    use mod_test_f42_serde_arrays_fixtures
    implicit none
    private
    public :: get_all_tests_serialize_logical_helper

contains

    !> Every case of `serialize_logical_helper`.
    function get_all_tests_serialize_logical_helper() result(all_tests)
        type(test_case), allocatable :: all_tests(:)

        allocate (all_tests(10))
        all_tests(1) = test_case("test_serialize_logical_ranks_1_to_5", test_serialize_logical_ranks_1_to_5)
        all_tests(2) = test_case("test_serialize_logical_helper_rank_0", test_serialize_logical_helper_rank_0)
        all_tests(3) = test_case("test_serialize_logical_helper_rank_15", test_serialize_logical_helper_rank_15)
        all_tests(4) = test_case("test_serialize_logical_empty", test_serialize_logical_empty)
        all_tests(5) = test_case("test_serialize_logical_flag_bytes", test_serialize_logical_flag_bytes)
        all_tests(6) = test_case("test_serialize_logical_unwritable_path", test_serialize_logical_unwritable_path)
        all_tests(7) = test_case("test_serialize_logical_negative_n", test_serialize_logical_negative_n)
        all_tests(8) = test_case("test_serialize_logical_shape_must_hold_n", test_serialize_logical_shape_must_hold_n)
        all_tests(9) = test_case("test_serialize_logical_helper_rank_16_refused", test_serialize_logical_helper_rank_16_refused)
        all_tests(10) = test_case("test_serialize_logical_chunk_boundaries", test_serialize_logical_chunk_boundaries)
    end function get_all_tests_serialize_logical_helper

    !> Each wrapper writes the header and then the elements in column-major order.
    subroutine test_serialize_logical_ranks_1_to_5()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_ranks_1_to_5")
        filename = scratch_file(scratch, "ranks.bin")

        call serialize_logical_1d(LOGICAL_RANK_1, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_ranks_1_to_5: rank 1")
        call assert_file_equals(filename, logical_ranks_image(1), "test_serialize_logical_ranks_1_to_5: rank 1")
        call serialize_logical_2d(LOGICAL_RANK_2, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_ranks_1_to_5: rank 2")
        call assert_file_equals(filename, logical_ranks_image(2), "test_serialize_logical_ranks_1_to_5: rank 2")
        call serialize_logical_3d(LOGICAL_RANK_3, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_ranks_1_to_5: rank 3")
        call assert_file_equals(filename, logical_ranks_image(3), "test_serialize_logical_ranks_1_to_5: rank 3")
        call serialize_logical_4d(LOGICAL_RANK_4, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_ranks_1_to_5: rank 4")
        call assert_file_equals(filename, logical_ranks_image(4), "test_serialize_logical_ranks_1_to_5: rank 4")
        call serialize_logical_5d(LOGICAL_RANK_5, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_ranks_1_to_5: rank 5")
        call assert_file_equals(filename, logical_ranks_image(5), "test_serialize_logical_ranks_1_to_5: rank 5")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_ranks_1_to_5

    !> No extents and one element: a scalar, with 0 dimensions in the header.
    subroutine test_serialize_logical_helper_rank_0()
        logical(c_bool), parameter :: SCALAR(1) = [.true._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: no_extents(0), ierr

        call create_scratch_directory(scratch, "serialize_logical_helper_rank_0")
        filename = scratch_file(scratch, "rank_0.bin")
        call serialize_logical_helper(SCALAR, 1, no_extents, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_helper_rank_0")
        call assert_file_equals(filename, header_bytes(LOGICAL_CODE, no_extents)//achar(1), &
                                "test_serialize_logical_helper_rank_0")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_helper_rank_0

    !> Fortran's maximum rank, the most the format holds, is written like any other.
    subroutine test_serialize_logical_helper_rank_15()
        logical(c_bool), parameter :: VALUES(6) = [.true._c_bool, .false._c_bool, .false._c_bool, .true._c_bool, &
                                                    .true._c_bool, .false._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_helper_rank_15")
        filename = scratch_file(scratch, "rank_15.bin")
        call serialize_logical_helper(VALUES, 6, SHAPE_RANK_15, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_helper_rank_15")
        call assert_file_equals(filename, header_bytes(LOGICAL_CODE, SHAPE_RANK_15)//achar(1)//achar(0)//achar(0) &
                                //achar(1)//achar(1)//achar(0), "test_serialize_logical_helper_rank_15")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_helper_rank_15

    !> An empty array is a header with no elements: a 1-d one of length 0, and a 0x3 one.
    subroutine test_serialize_logical_empty()
        integer(int32), parameter :: SHAPE_EMPTY_1D(1) = [0], SHAPE_EMPTY_2D(2) = [0, 3]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: empty_1d(0), empty_2d(0, 3)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_empty")
        filename = scratch_file(scratch, "empty.bin")
        call serialize_logical_1d(empty_1d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_empty: length 0")
        call assert_file_equals(filename, header_bytes(LOGICAL_CODE, SHAPE_EMPTY_1D), "test_serialize_logical_empty: length 0")
        call serialize_logical_2d(empty_2d, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_empty: 0x3")
        call assert_file_equals(filename, header_bytes(LOGICAL_CODE, SHAPE_EMPTY_2D), "test_serialize_logical_empty: 0x3")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_empty

    !> A true flag is written as 01 and a false one as 00: a computed true, the literal, a flag C
    !| wrote as 01, whatever byte the compiler itself holds a true in (gfortran 01, ifx and
    !| nvfortran FF), and flags another tool stored as 02, 80 and FF. Those must not be copied
    !| (gfortran -O2 copies the byte an `if` tests) nor taken as false (ifx and nvfortran test the
    !| low bit).
    subroutine test_serialize_logical_flag_bytes()
        integer(int32), parameter :: SHAPE_FLAGS(1) = [7]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: flags(7)
        ! volatile: bytes the compiler cannot see, so it cannot fold them into its own true or false
        integer(int8), volatile :: stored(4)
        integer(int32) :: ierr, i_stored

        call create_scratch_directory(scratch, "serialize_logical_flag_bytes")
        filename = scratch_file(scratch, "flags.bin")
        flags(1) = size(flags) > 2
        flags(2) = .true._c_bool
        flags(3) = .false._c_bool
        stored(1) = 1_int8
        stored(2) = 2_int8
        stored(3) = ibset(0_int8, 7)
        stored(4) = -1_int8
        do i_stored = 1, 4
            flags(3 + i_stored) = transfer(stored(i_stored), flags(3 + i_stored))
        end do
        call serialize_logical_1d(flags, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_flag_bytes")
        call assert_file_equals(filename, header_bytes(LOGICAL_CODE, SHAPE_FLAGS)//achar(1)//achar(1)//achar(0)//achar(1) &
                                //achar(1)//achar(1)//achar(1), "test_serialize_logical_flag_bytes")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_flag_bytes

    !> A path in a missing directory is refused, creates nothing, and closes no unit it never opened.
    subroutine test_serialize_logical_unwritable_path()
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_unwritable_path")
        ! not recorded: neither the directory nor the file may come into being
        filename = scratch%path//"/no_such_directory/out.bin"
        call clear_stack()
        call serialize_logical_1d(LOGICAL_RANK_1, filename, ierr)
        call check_error_unit_connected("test_serialize_logical_unwritable_path")
        call assert_err(ierr, ERR_FILE_OPEN, "test_serialize_logical_unwritable_path")
        call assert_no_file(filename, "test_serialize_logical_unwritable_path")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_unwritable_path

    !> A negative number of elements is refused, naming it (argument 2), before a file is created.
    subroutine test_serialize_logical_negative_n()
        integer(int32), parameter :: SHAPE_ONE(1) = [1]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        logical(c_bool) :: values(1)
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_negative_n")
        filename = scratch_file(scratch, "negative_n.bin")
        values = .true._c_bool
        call serialize_logical_helper(values, -1, SHAPE_ONE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_logical_negative_n", 2)
        call assert_no_file(filename, "test_serialize_logical_negative_n")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_negative_n

    !> The extents must describe exactly the n elements, and none may be negative (argument 3), or
    !| the header would contradict the elements after it: 3x3 for two elements, and -1x-2, whose
    !| product is two, are refused before a file is created; 2x0 for no elements is an empty array.
    subroutine test_serialize_logical_shape_must_hold_n()
        integer(int32), parameter :: THREE_BY_THREE(2) = [3, 3], NEGATIVE(2) = [-1, -2], TWO_BY_ZERO(2) = [2, 0]
        logical(c_bool), parameter :: VALUES(2) = [.true._c_bool, .false._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_shape_must_hold_n")
        filename = scratch_file(scratch, "shape.bin")
        call serialize_logical_helper(VALUES, 2, THREE_BY_THREE, filename, ierr)
        call assert_err(ierr, ERR_SIZE_MISMATCH, "test_serialize_logical_shape_must_hold_n: 3x3 for two", 3)
        call assert_no_file(filename, "test_serialize_logical_shape_must_hold_n: 3x3 for two")
        call serialize_logical_helper(VALUES, 2, NEGATIVE, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_logical_shape_must_hold_n: -1x-2", 3)
        call assert_no_file(filename, "test_serialize_logical_shape_must_hold_n: -1x-2")
        call serialize_logical_helper(VALUES, 0, TWO_BY_ZERO, filename, ierr)
        call assert_err(ierr, ERR_OK, "test_serialize_logical_shape_must_hold_n: 2x0 for none")
        call assert_file_equals(filename, header_bytes(LOGICAL_CODE, TWO_BY_ZERO), "test_serialize_logical_shape_must_hold_n: 2x0 for none")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_shape_must_hold_n

    !> One dimension more than Fortran's maximum, which the format holds, is refused, naming the
    !| extents (argument 3), before a file is created: no reader could read it back.
    subroutine test_serialize_logical_helper_rank_16_refused()
        logical(c_bool), parameter :: VALUES(1) = [.true._c_bool]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename
        integer(int32) :: ierr

        call create_scratch_directory(scratch, "serialize_logical_helper_rank_16_refused")
        filename = scratch_file(scratch, "rank_16.bin")
        call serialize_logical_helper(VALUES, 1, SHAPE_RANK_16, filename, ierr)
        call assert_err(ierr, ERR_INVALID_INPUT, "test_serialize_logical_helper_rank_16_refused", 3)
        call assert_no_file(filename, "test_serialize_logical_helper_rank_16_refused")
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_helper_rank_16_refused

    !> The flags are converted 4096 at a time: 4096 flags fill one chunk, 4097 start a second, and
    !| 8192 fill two; every third flag is true, so a flag dropped or repeated at a boundary shows.
    subroutine test_serialize_logical_chunk_boundaries()
        integer(int32), parameter :: COUNTS(3) = [4096, 4097, 8192]
        type(scratch_directory_type) :: scratch
        character(len=:), allocatable :: filename, expected
        logical(c_bool) :: flags(8192)
        integer(int32) :: extents(1), ierr, i_count, i_flag

        call create_scratch_directory(scratch, "serialize_logical_chunk_boundaries")
        filename = scratch_file(scratch, "chunks.bin")
        do i_flag = 1, size(flags, kind=int32)
            flags(i_flag) = mod(i_flag, 3) == 0
        end do
        do i_count = 1, size(COUNTS, kind=int32)
            extents(1) = COUNTS(i_count)
            call serialize_logical_helper(flags, COUNTS(i_count), extents, filename, ierr)
            call assert_err(ierr, ERR_OK, "test_serialize_logical_chunk_boundaries: "//COUNTS(i_count)//" flags")
            expected = header_bytes(LOGICAL_CODE, extents)
            do i_flag = 1, COUNTS(i_count)
                expected = expected//flag_byte(logical(mod(i_flag, 3) == 0, c_bool))
            end do
            call assert_file_equals(filename, expected, "test_serialize_logical_chunk_boundaries: "//COUNTS(i_count)//" flags")
        end do
        call remove_scratch_directory(scratch)
    end subroutine test_serialize_logical_chunk_boundaries
end module mod_test_serialize_logical_helper

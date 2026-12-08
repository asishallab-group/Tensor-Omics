#include <src/macros.h>

!> Module for serializing logical arrays into files
module f42_serde_arrays_serialize_logical
    use f42_safeguard
    use, intrinsic :: iso_fortran_env, only: int8, int32, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_serde_arrays_utils, only: write_file_header, close_array_file, LOGICAL_TYPE_CODE, validate_array_shape, MAX_ARRAY_RANK
    use tox_errors, only: set_ok, is_err, validate_in_range_int
    M_IMPLICIT_NONE

    private
    public :: serialize_logical_1d, serialize_logical_2d, serialize_logical_3d, &
              serialize_logical_4d, serialize_logical_5d, serialize_logical_helper

    integer(int32), parameter :: FLAGS_PER_CHUNK = 4096
        !! Flags converted to bytes per write

contains
    !> M_EXPORT_C
    !| summary: Subroutine to serialize a flat logical array into a file
    !| AUTHOR_AARON_SCHROEDER
    subroutine serialize_logical_helper(arr, n_elements, arr_shape, filename, ierr)
        integer(int32), intent(in) :: n_elements
            !! Number of elements in `arr`
        logical(c_bool), dimension(n_elements), intent(in) :: arr
            !! Array to be serialized
        integer(int32), dimension(:), intent(in) :: arr_shape
            !! Extents of `arr`, one per dimension, at most 15; their product is the number of elements
        character(len=*), intent(in) :: filename
            !! Name of the file to write to
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: unit, io_status, n_chunks, i_chunk, chunk_start, chunk_size, i_flag
        integer(int8) :: chunk(FLAGS_PER_CHUNK)

        call set_ok(ierr)

        call validate_in_range_int(n_elements, ierr, min=0_int32, arg_pos=2_int32)
        call validate_array_shape(n_elements, arr_shape, 3_int32, ierr, max_rank=MAX_ARRAY_RANK)
        if (is_err(ierr)) return

        call write_file_header(filename, unit, LOGICAL_TYPE_CODE, arr_shape, ierr)
        if (is_err(ierr)) return

        ! Each flag as the byte 01 or 00, whatever byte holds it (gfortran, C, numpy and R write a
        ! true as 01, ifx and nvfortran as FF, other tools any nonzero byte), one chunk at a time.
        ! The stored byte is tested, as the reader tests it: what `if` makes of a byte other than
        ! 00 and 01 depends on the compiler (ifx and nvfortran test the low bit; gfortran -O2
        ! copies the byte).
        io_status = 0
        n_chunks = n_elements/FLAGS_PER_CHUNK
        if (mod(n_elements, FLAGS_PER_CHUNK) > 0) n_chunks = n_chunks + 1
        do i_chunk = 1, n_chunks
            chunk_start = (i_chunk - 1)*FLAGS_PER_CHUNK
            chunk_size = min(FLAGS_PER_CHUNK, n_elements - chunk_start)
            do i_flag = 1, chunk_size
                chunk(i_flag) = 0_int8
                if (transfer(arr(chunk_start + i_flag), 0_int8) /= 0_int8) chunk(i_flag) = 1_int8
            end do
            write (unit, iostat=io_status) chunk(1:chunk_size)
            if (io_status /= 0) exit
        end do
        call close_array_file(filename, unit, io_status, ierr)
    end subroutine serialize_logical_helper

    !> AUTHOR_AARON_SCHROEDER
    !| Directly serialize a 1D logical array into a file
    subroutine serialize_logical_1d(arr, filename, ierr)
        logical(c_bool), dimension(:), contiguous, intent(in) :: arr
            !! Array to be serialized
        character(len=*), intent(in)  :: filename
            !! Name of the file to write to
        integer(int32), intent(out)   :: ierr
            !! Error code

        call serialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine serialize_logical_1d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly serialize a 2D logical array into a file
    subroutine serialize_logical_2d(arr, filename, ierr)
        logical(c_bool), dimension(:, :), contiguous, intent(in) :: arr
            !! Array to be serialized
        character(len=*), intent(in)  :: filename
            !! Name of the file to write to
        integer(int32), intent(out)   :: ierr
            !! Error code

        call serialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine serialize_logical_2d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly serialize a 3D logical array into a file
    subroutine serialize_logical_3d(arr, filename, ierr)
        logical(c_bool), dimension(:, :, :), contiguous, intent(in) :: arr
            !! Array to be serialized
        character(len=*), intent(in)  :: filename
            !! Name of the file to write to
        integer(int32), intent(out)   :: ierr
            !! Error code

        call serialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine serialize_logical_3d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly serialize a 4D logical array into a file
    subroutine serialize_logical_4d(arr, filename, ierr)
        logical(c_bool), dimension(:, :, :, :), contiguous, intent(in) :: arr
            !! Array to be serialized
        character(len=*), intent(in)  :: filename
            !! Name of the file to write to
        integer(int32), intent(out)   :: ierr
            !! Error code

        call serialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine serialize_logical_4d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly serialize a 5D logical array into a file
    subroutine serialize_logical_5d(arr, filename, ierr)
        logical(c_bool), dimension(:, :, :, :, :), contiguous, intent(in) :: arr
            !! Array to be serialized
        character(len=*), intent(in)  :: filename
            !! Name of the file to write to
        integer(int32), intent(out)   :: ierr
            !! Error code

        call serialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine serialize_logical_5d

end module f42_serde_arrays_serialize_logical

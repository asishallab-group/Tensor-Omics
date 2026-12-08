#include <src/macros.h>

!> Module for deserializing logical arrays from files
module f42_serde_arrays_deserialize_logical
    use f42_safeguard
    use, intrinsic :: iso_fortran_env, only: int8, int32, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_serde_arrays_utils, only: check_file_header, LOGICAL_TYPE_CODE, validate_array_shape
    use tox_errors, only: set_ok, is_err, validate_in_range_int, ERR_READ_DATA, set_err
    M_IMPLICIT_NONE

    private
    public :: deserialize_logical_1d, deserialize_logical_2d, &
              deserialize_logical_3d, deserialize_logical_4d, deserialize_logical_5d, deserialize_logical_helper

    integer(int32), parameter :: FLAGS_PER_CHUNK = 4096
        !! Bytes converted to flags per read

contains

    !> M_EXPORT_C
    !| summary: Deserialize a flat logical array from a file
    !| AUTHOR_AARON_SCHROEDER
    subroutine deserialize_logical_helper(arr, n_elements, arr_shape, filename, ierr)
        integer(int32), intent(in) :: n_elements
            !! Size of `arr`
        logical(c_bool), dimension(n_elements), intent(out) :: arr
            !! Pre-allocated array to read the data into
        integer(int32), dimension(:), intent(in) :: arr_shape
            !! Extents of `arr`, one per dimension; their product is the number of elements
            !! DM_OUTPUT_FROM(dims_out, get_array_metadata, f42_serde_arrays_utils, AUTO)
            !!
            !! | Producer input    | Supplied by |
            !! |-------------------|-------------|
            !! | dims_out_capacity | 15_int32    |
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: unit, io_status, n_chunks, i_chunk, chunk_start, chunk_size, i_flag
        integer(int8) :: chunk(FLAGS_PER_CHUNK)

        call set_ok(ierr)

        call validate_in_range_int(n_elements, ierr, min=0_int32, arg_pos=2_int32)
        call validate_array_shape(n_elements, arr_shape, 3_int32, ierr)
        if (is_err(ierr)) return

        call check_file_header(filename, LOGICAL_TYPE_CODE, arr_shape, unit, ierr)
        if (is_err(ierr)) return

        ! Any nonzero byte is true, whoever wrote it: each flag becomes this build's own true or
        ! false, so `.not.` and `.eqv.` work on it too (kept as read, a 02 is `.not.`-true under
        ! gfortran and false under ifx), one chunk at a time.
        io_status = 0
        n_chunks = n_elements/FLAGS_PER_CHUNK
        if (mod(n_elements, FLAGS_PER_CHUNK) > 0) n_chunks = n_chunks + 1
        do i_chunk = 1, n_chunks
            chunk_start = (i_chunk - 1)*FLAGS_PER_CHUNK
            chunk_size = min(FLAGS_PER_CHUNK, n_elements - chunk_start)
            read (unit, iostat=io_status) chunk(1:chunk_size)
            if (io_status /= 0) exit
            do i_flag = 1, chunk_size
                arr(chunk_start + i_flag) = chunk(i_flag) /= 0_int8
            end do
        end do
        if (io_status /= 0) call set_err(ierr, ERR_READ_DATA)

        ! the elements are read, or the error is set: a failing close has nothing to add
        close (unit, iostat=io_status)
    end subroutine deserialize_logical_helper

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 1D logical array from a file
    subroutine deserialize_logical_1d(arr, filename, ierr)
        logical(c_bool), dimension(:), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_logical_1d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 2D logical array from a file
    subroutine deserialize_logical_2d(arr, filename, ierr)
        logical(c_bool), dimension(:, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_logical_2d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 3D logical array from a file
    subroutine deserialize_logical_3d(arr, filename, ierr)
        logical(c_bool), dimension(:, :, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_logical_3d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 4D logical array from a file
    subroutine deserialize_logical_4d(arr, filename, ierr)
        logical(c_bool), dimension(:, :, :, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_logical_4d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 5D logical array from a file
    subroutine deserialize_logical_5d(arr, filename, ierr)
        logical(c_bool), dimension(:, :, :, :, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_logical_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_logical_5d

end module f42_serde_arrays_deserialize_logical

#include <src/macros.h>

!> Module for deserializing complex arrays from files
module f42_serde_arrays_deserialize_complex
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use f42_serde_arrays_utils, only: check_file_header, COMPLEX_TYPE_CODE, validate_array_shape
    use tox_errors, only: set_ok, is_err, validate_in_range_int, ERR_READ_DATA, set_err
    M_IMPLICIT_NONE

    private
    public :: deserialize_complex_1d, deserialize_complex_2d, &
              deserialize_complex_3d, deserialize_complex_4d, deserialize_complex_5d, deserialize_complex_helper

contains

    !> M_EXPORT_C
    !| summary: Deserialize a flat complex array from a file
    !| AUTHOR_AARON_SCHROEDER
    subroutine deserialize_complex_helper(arr, n_elements, arr_shape, filename, ierr)
        integer(int32), intent(in) :: n_elements
            !! Size of `arr`
        complex(real64), dimension(n_elements), intent(out) :: arr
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

        integer(int32) :: unit, io_status

        call set_ok(ierr)

        call validate_in_range_int(n_elements, ierr, min=0_int32, arg_pos=2_int32)
        call validate_array_shape(n_elements, arr_shape, 3_int32, ierr)
        if (is_err(ierr)) return

        call check_file_header(filename, COMPLEX_TYPE_CODE, arr_shape, unit, ierr)
        if (is_err(ierr)) return

        ! Read the entire array as a contiguous block
        read (unit, iostat=io_status) arr
        if (io_status /= 0) call set_err(ierr, ERR_READ_DATA)

        ! the elements are read, or the error is set: a failing close has nothing to add
        close (unit, iostat=io_status)
    end subroutine deserialize_complex_helper

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 1D complex array from a file
    subroutine deserialize_complex_1d(arr, filename, ierr)
        complex(real64), dimension(:), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_complex_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_complex_1d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 2D complex array from a file
    subroutine deserialize_complex_2d(arr, filename, ierr)
        complex(real64), dimension(:, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_complex_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_complex_2d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 3D complex array from a file
    subroutine deserialize_complex_3d(arr, filename, ierr)
        complex(real64), dimension(:, :, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_complex_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_complex_3d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 4D complex array from a file
    subroutine deserialize_complex_4d(arr, filename, ierr)
        complex(real64), dimension(:, :, :, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_complex_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_complex_4d

    !> AUTHOR_AARON_SCHROEDER
    !| Directly deserialize a 5D complex array from a file
    subroutine deserialize_complex_5d(arr, filename, ierr)
        complex(real64), dimension(:, :, :, :, :), contiguous, intent(out) :: arr
            !! Pre-allocated array to read the data into
        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ierr
            !! Error code

        call deserialize_complex_helper(arr, size(arr, kind=int32), shape(arr, kind=int32), filename, ierr)
    end subroutine deserialize_complex_5d

end module f42_serde_arrays_deserialize_complex

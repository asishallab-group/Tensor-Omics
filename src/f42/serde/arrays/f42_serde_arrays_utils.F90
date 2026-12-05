#include <src/macros.h>
#include <src/f42/serde/macros.h>

!> Module for array utilities.
!|
!| Defines the shared on-disk binary layout used by all typed array
!| serialize/deserialize modules (int/real/complex/logical/char) and the
!| header read/write/validate helpers that implement it. The file header is
!| a fixed sequence of unformatted stream records, written and read in this
!| order: magic number ([[f42_serde_arrays_utils(module):ARRAY_FILE_MAGIC(variable)]]),
!| type code, number of dimensions `ndim`, then `ndim` dimension sizes. The
!| raw array payload follows immediately after the header, written as one
!| contiguous block by the type-specific serializers.
!|
!| The header does NOT record the width of an element, so the payload is only
!| readable by a build that agrees with the writer on the storage size of the
!| type code. Logical arrays changed width once: they are now written as
!| `logical(c_bool)`, one byte per element, where earlier builds wrote the
!| default logical kind at four. A logical `.bin` file written before that
!| change therefore decodes to garbage here rather than failing, and one
!| written here does the same there. No other type code has moved.
module f42_serde_arrays_utils
    use f42_safeguard
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_bool
    use f42_serde_utils
    use f42_array_checks_impl, only: all_equal
    use tox_errors
    M_IMPLICIT_NONE

    public :: get_array_metadata, read_file_header_helper, write_file_header, close_array_file, validate_array_shape
    private :: file_mismatch

    integer(int32), parameter :: ARRAY_FILE_MAGIC = int(z'46413230', int32) ! 'FA20' in hex
        !! Magic number for array files
    integer(int32), parameter :: MAX_ARRAY_RANK = 15
        !! The most dimensions a file holds: Fortran's maximum rank
contains

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Refuses extents that do not describe exactly `n_elements` elements: a negative extent with
    !| ERR_INVALID_INPUT, and extents whose product is not `n_elements` with ERR_SIZE_MISMATCH,
    !| both naming `shape_position`, the caller's position of the extents. The product is counted
    !| in int64, so extents whose int32 product would wrap around to `n_elements` are refused too.
    !| With `max_rank`, more extents than that are refused with ERR_INVALID_INPUT as well. Keeps an
    !| error `ierr` already holds.
    pure subroutine validate_array_shape(n_elements, arr_shape, shape_position, ierr, max_rank)
        integer(int32), intent(in) :: n_elements
            !! Number of elements the extents must describe
        integer(int32), dimension(:), intent(in) :: arr_shape
            !! Extents, one per dimension
        integer(int32), intent(in) :: shape_position
            !! Position of `arr_shape` in the caller's arguments
        integer(int32), intent(inout) :: ierr
            !! Error code
        integer(int32), intent(in), optional :: max_rank
            !! The most extents allowed

        integer(int64) :: n_described
        integer(int32) :: i_dim

        if (present(max_rank)) then
            if (size(arr_shape) > max_rank) then
                call set_err_once(ierr, ERR_INVALID_INPUT, shape_position)
                return
            end if
        end if

        do i_dim = 1, size(arr_shape, kind=int32)
            if (arr_shape(i_dim) < 0) then
                call set_err_once(ierr, ERR_INVALID_INPUT, shape_position)
                return
            end if
        end do

        n_described = 1
        do i_dim = 1, size(arr_shape, kind=int32)
            n_described = n_described*arr_shape(i_dim)
            ! held just past any int32 count, so the next extent cannot overflow it; a later
            ! extent of 0 still brings it down to 0
            n_described = min(n_described, int(huge(n_elements), int64) + 1_int64)
        end do
        if (n_described /= n_elements) call set_err_once(ierr, ERR_SIZE_MISMATCH, shape_position)
    end subroutine validate_array_shape

    !> AUTHOR_AARON_SCHROEDER
    !| Opens `filename`, replacing what was there, and writes the header of an array file. On
    !| success the unit is left open after the header, for the caller to write the elements and
    !| finish the file with [[f42_serde_arrays_utils(module):close_array_file(subroutine)]]; on
    !| failure `unit` is -1 and no file is left.
    subroutine write_file_header(filename, unit, type_code, ndim, dims, ierr)
        character(len=*), intent(in) :: filename
            !! filename to write to
        integer(int32), intent(in) :: type_code
            !! type code of the array
            !!
            !! |    Type   |           Code          |
            !! |-----------|-------------------------|
            !! |  integer  |   M_INTEGER_TYPE_CODE  |
            !! |    real   |   M_REAL_TYPE_CODE     |
            !! |  complex  |   M_COMPLEX_TYPE_CODE  |
            !! |  logical  |   M_LOGICAL_TYPE_CODE  |
            !! | character |      string length      |
            !!
        integer(int32), intent(in) :: ndim
            !! number of dimensions
        integer(int32), intent(in) :: dims(ndim)
            !! dimensions of the array
        integer(int32), intent(inout) :: ierr
            !! error code
        integer(int32), intent(out) :: unit
            !! Fortran unit number for the file

        integer(int32) :: io_status

        call set_ok(ierr)

        open (newunit=unit, file=filename, form='unformatted', access='stream', status='replace', iostat=io_status)
        if (io_status /= 0) then
            call set_err(ierr, ERR_FILE_OPEN)
            unit = -1
            return
        end if

        write (unit, iostat=io_status) ARRAY_FILE_MAGIC
        if (io_status /= 0) then
            call discard(ERR_WRITE_MAGIC)
            return
        end if
        write (unit, iostat=io_status) type_code
        if (io_status /= 0) then
            call discard(ERR_WRITE_TYPE)
            return
        end if
        write (unit, iostat=io_status) ndim
        if (io_status /= 0) then
            call discard(ERR_WRITE_NDIMS)
            return
        end if
        write (unit, iostat=io_status) dims
        if (io_status /= 0) call discard(ERR_WRITE_DIMS)

    contains

        !> Sets `error` and deletes the file begun.
        subroutine discard(error)
            integer(int32), intent(in) :: error

            call set_err(ierr, error)
            close (unit, status='delete', iostat=io_status)
            unit = -1
        end subroutine discard
    end subroutine write_file_header

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Finishes an array file that [[f42_serde_arrays_utils(module):write_file_header(subroutine)]]
    !| began: `write_status` is the `iostat` of writing its elements. Flushes and closes the unit.
    !| If the elements' write, the flush or the close failed, the file is deleted and `ierr` is
    !| ERR_WRITE_DATA, so no partial file is left. A compiler reports a failed write only once it
    !| tries to write: gfortran 16 even reports none for elements that fit its buffer, at the
    !| flush or the close.
    subroutine close_array_file(filename, unit, write_status, ierr)
        character(len=*), intent(in) :: filename
            !! The file `unit` writes
        integer(int32), intent(in) :: unit
            !! Its unit, which this closes
        integer(int32), intent(in) :: write_status
            !! The `iostat` of writing the elements
        integer(int32), intent(inout) :: ierr
            !! Error code

        integer(int32) :: io_status, other_unit
        logical :: connected

        io_status = write_status
        if (io_status == 0) flush (unit, iostat=io_status)
        if (io_status /= 0) then
            call set_err(ierr, ERR_WRITE_DATA)
            close (unit, status='delete', iostat=io_status)
            return
        end if

        close (unit, iostat=io_status)
        if (io_status == 0) return
        call set_err(ierr, ERR_WRITE_DATA)
        ! after a failed close the unit may still be connected or not
        inquire (unit=unit, opened=connected)
        if (connected) then
            close (unit, status='delete', iostat=io_status)
        else
            open (newunit=other_unit, file=filename, status='old', iostat=io_status)
            if (io_status == 0) close (other_unit, status='delete', iostat=io_status)
        end if
    end subroutine close_array_file

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Opens `filename`, reads its header via [[f42_serde_arrays_utils(module):read_file_header_helper(subroutine)]],
    !| and validates the stored type code and shape against the caller's expectations. On any
    !| mismatch the unit is closed and an error is set; on success the unit is left open (positioned
    !| right after the header, ready for the caller to read the payload) and it is the caller's
    !| responsibility to close it.
    subroutine check_file_header(filename, expected_type_code, expected_shape, unit, ierr)
        character(len=*), intent(in) :: filename
            !! filename to read from
        integer(int32), intent(in) :: expected_type_code
            !! Expected type code in header
            !!
            !! |    Type   |           Code          |
            !! |-----------|-------------------------|
            !! |  integer  |   M_INTEGER_TYPE_CODE  |
            !! |    real   |   M_REAL_TYPE_CODE     |
            !! |  complex  |   M_COMPLEX_TYPE_CODE  |
            !! |  logical  |   M_LOGICAL_TYPE_CODE  |
            !! | character |  expected string length |
            !!
        integer(int32), dimension(:), intent(in) :: expected_shape
            !! Expected shape in header
        integer(int32), intent(out) :: unit
            !! Fortran unit number for the file
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: type_code, ndim
        integer(int32), dimension(:), allocatable :: dims

        call set_ok(ierr)
        ! open file and read header
        call read_file_header_helper(filename, unit, type_code, ndim, dims, ierr)
        if (is_err(ierr)) return

        call validate_type_code(type_code, expected_type_code, unit, ierr)
        ! `dims` holds the file's `ndim` extents, so a rank that differs is a size that differs
        if (.not. all_equal(expected_shape, dims)) call set_err_once(ierr, ERR_DIM_MISMATCH)
        if (is_err(ierr)) then
            close(unit)
        end if
    end subroutine check_file_header

    !> AUTHOR_AARON_SCHROEDER
    !| Opens unit and reads file header with all metadata from given file
    subroutine read_file_header_helper(filename, unit, type_code, ndims, dims, ierr)
        character(len=*), intent(in) :: filename
            !! filename to read from
        integer(int32), intent(out) :: unit
            !! Fortran unit number for the file
        integer(int32), intent(out) :: type_code
            !! type code of the array
            !!
            !! |    Type   |           Code          |
            !! |-----------|-------------------------|
            !! |  integer  |   M_INTEGER_TYPE_CODE  |
            !! |    real   |   M_REAL_TYPE_CODE     |
            !! |  complex  |   M_COMPLEX_TYPE_CODE  |
            !! |  logical  |   M_LOGICAL_TYPE_CODE  |
            !! | character |      string length      |
            !!
        integer(int32), intent(out) :: ndims
            !! number of dimensions
        integer(int32), intent(out) :: ierr
            !! error code
        integer(int32), allocatable, intent(out) :: dims(:)
            !! dimensions of the array

        integer(int32) :: magic, header_error

        call set_ok(ierr)

        unit = -1  ! see M_CHECK_IO_ERR
        open (newunit=unit, file=filename, form='unformatted', access='stream', status='old', iostat=ierr)
        M_CHECK_IO_ERR(ERR_FILE_OPEN)

        read (unit, iostat=ierr) magic
        M_CHECK_IO_ERR(ERR_READ_MAGIC)

        ! Compare against the expected magic by storing the difference straight into ierr: this is
        ! zero (== ERR_OK) only when the header matches, so the M_CHECK_IO_ERR check below (which
        ! tests is_err(ierr)) doubles as the magic-number comparison without a separate if-block.
        ierr = magic - ARRAY_FILE_MAGIC
        M_CHECK_IO_ERR(ERR_INVALID_FORMAT)

        read (unit, iostat=ierr) type_code
        M_CHECK_IO_ERR(ERR_READ_TYPE)

        read (unit, iostat=ierr) ndims
        M_CHECK_IO_ERR(ERR_READ_NDIMS)

        ! no writer writes more than MAX_ARRAY_RANK dimensions; a corrupt or foreign file could hold
        ! any number here, so it is refused before dims(ndims) is allocated
        if (ndims < 0 .or. ndims > MAX_ARRAY_RANK) then
            call set_err(ierr, ERR_INVALID_FORMAT)
            close (unit)
            unit = -1
            return
        end if

        M_ALLOCATE(dims(ndims))
        read (unit, iostat=ierr) dims
        M_CHECK_IO_ERR(ERR_READ_DIMS)

        ! refused before any caller sizes an array by the header
        header_error = file_mismatch(unit, type_code, dims)
        if (header_error /= ERR_OK) then
            call set_err(ierr, header_error)
            close (unit)
            unit = -1
        end if
    end subroutine read_file_header_helper

    !> AUTHOR_FRANZ_ERIC_SILL
    !| Whether the header just read describes the file it heads: ERR_INVALID_FORMAT for a type code
    !| that names no type, a negative extent, more elements than an int32 counts, or bytes after
    !| the last element; ERR_READ_DATA for a file that ends before its last element; ERR_OK
    !| otherwise. The file's size comes from `inquire`; where it cannot be known (-1, a pipe) only
    !| the header itself is checked, and a short file shows when its elements are read.
    function file_mismatch(unit, type_code, dims) result(error)
        integer(int32), intent(in) :: unit
            !! Unit the header was read from
        integer(int32), intent(in) :: type_code
            !! Type code of the header
        integer(int32), dimension(:), intent(in) :: dims
            !! Extents of the header
        integer(int32) :: error
            !! The error code, without an argument

        integer(int64) :: element_size, n_elements, file_size
        integer(int32) :: i_dim

        error = ERR_INVALID_FORMAT
        select case (type_code)
        case (INTEGER_TYPE_CODE)
            element_size = storage_size(0_int32)/8
        case (REAL_TYPE_CODE)
            element_size = storage_size(0.0_real64)/8
        case (LOGICAL_TYPE_CODE)
            element_size = storage_size(.false._c_bool)/8
        case (COMPLEX_TYPE_CODE)
            element_size = storage_size((0.0_real64, 0.0_real64))/8
        case (0:)
            element_size = type_code
        case default
            return
        end select

        n_elements = 1
        do i_dim = 1, size(dims, kind=int32)
            if (dims(i_dim) < 0) return
            ! held just past any int32 count, so the next extent cannot overflow it; a later
            ! extent of 0 still brings it down to 0
            n_elements = min(n_elements*dims(i_dim), int(huge(i_dim), int64) + 1_int64)
        end do
        if (n_elements > huge(i_dim)) return

        error = ERR_OK
        inquire (unit=unit, size=file_size)
        if (file_size < 0) return
        ! the header is 3 + ndims int32 words
        file_size = file_size - storage_size(0_int32)/8*(3 + size(dims, kind=int64))
        if (file_size > n_elements*element_size) error = ERR_INVALID_FORMAT
        if (file_size < n_elements*element_size) error = ERR_READ_DATA
    end function file_mismatch

    !> M_EXPORT_C
    !| summary: Get the metadata of an array file
    !| AUTHOR_AARON_SCHROEDER
    subroutine get_array_metadata(filename, dims_out, dims_out_capacity, ndims, type_code, ierr)

        character(len=*), intent(in) :: filename
            !! Name of the file
        integer(int32), intent(out) :: ndims
            !! number of dimensions
        integer(int32), intent(in) :: dims_out_capacity
            !! Capacity of the dims_out array
        integer(int32), intent(out) :: dims_out(dims_out_capacity)
            !! Array to store output dimensions
            !! DM_RESULT_SIZE_IS(ndims)
        integer(int32), intent(out) :: type_code
            !! Type code of the serialized array
            !!
            !!
            !! |    Type   |           Code          |
            !! |-----------|-------------------------|
            !! |  integer  |   M_INTEGER_TYPE_CODE  |
            !! |    real   |   M_REAL_TYPE_CODE     |
            !! |  complex  |   M_COMPLEX_TYPE_CODE  |
            !! |  logical  |   M_LOGICAL_TYPE_CODE  |
            !! | character |      string length      |
            !!
        integer(int32), intent(out) :: ierr
            !! Error code

        integer(int32) :: unit
        integer(int32), allocatable :: dims(:)

        call read_file_header_helper(filename, unit, type_code, ndims, dims, ierr)
        if (unit /= -1) close (unit)
        if (is_err(ierr)) return

        if (size(dims) > dims_out_capacity) then
            call set_err_once(ierr, ERR_DIM_MISMATCH, 3_int32)
            return
        end if

        dims_out = 1
        dims_out(1:ndims) = dims
    end subroutine get_array_metadata
end module f42_serde_arrays_utils

#ifndef NO_C_BINDING
#include <src/macros.h>

!> summary: C-wrappers for [[f42_serde_arrays_utils(module)]]
!| The file format every typed serde array procedure writes and reads, and what they share:
!| the header's writer and readers, and `get_array_metadata`.
!|
!| A file is an unformatted stream, with no record markers: a header of int32 words, then the
!| elements. The header holds, in this order, the magic number
!| [[f42_serde_arrays_utils(module):ARRAY_FILE_MAGIC(variable)]] (1178677808, hex 46413230); the
!| type code (-1 integer, -2 real, -3 logical, -4 complex, and for strings of length L the length
!| L, 0 or more); the number of dimensions, 0 to
!| [[f42_serde_arrays_utils(module):MAX_ARRAY_RANK(variable)]] (15, Fortran's maximum rank; 0 is
!| a scalar, one element); and one extent per dimension, none negative. The elements follow in
!| column-major order (the first index varies fastest), with nothing between them and nothing
!| after the last. An integer is an int32 (4 bytes), a real a real64 (8), a logical one byte (01
!| for true, 00 for false), a complex two real64 (16: the real part, then the imaginary part),
!| and a string its L bytes.
!|
!| The header records no element width: the type code implies it. Words and elements are in the
!| byte order of the machine that wrote them, so a file moves only between machines of the same
!| byte order; on another, its magic number reads differently and the file is refused.
!|
!| Values are stored bit for bit, NaN with its payload, the infinities and -0.0 included: a file
!| stores data, and the analyses that take the data refuse NaN and Inf themselves.
!|
!| A writer refuses extents that do not describe exactly its elements, and more than 15
!| dimensions, before it creates the file; a write that fails leaves no partial file (where the
!| compiler reports the failure: gfortran does not for a file small enough to stay in its buffer).
!|
!| A reader refuses a file its header cannot describe, before anything is sized by the header:
!| a wrong magic number, an unknown type code, more than 15 dimensions, a negative extent, more
!| elements than an int32 counts, and bytes after the last element are ERR_INVALID_FORMAT; a file
!| that ends early is ERR_READ_MAGIC, ERR_READ_TYPE, ERR_READ_NDIMS, ERR_READ_DIMS or
!| ERR_READ_DATA, by the part it lacks. A deserializer also refuses a file of another type
!| (ERR_TYPE_MISMATCH; strings of another length are another type) or of other extents
!| (ERR_DIM_MISMATCH). Any nonzero byte reads as a true logical, whoever wrote it. Logical files
!| of builds before the one-byte `logical(c_bool)` held four bytes per flag; their size does not
!| match their header, so they are refused rather than decoded to garbage.
!|
!| A reader needs a regular file: it compares the file's size with its header, and a pipe (FIFO)
!| reports no usable size (0 under gfortran and ifx, 72 under nvfortran), so it is refused.
module f42_serde_arrays_utils_c
    use f42_safeguard
    use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_f_pointer, c_int, c_loc
    use tox_errors, only: set_ok, set_err, ERR_POINTER_NULL, ERR_EMPTY_INPUT
    M_IMPLICIT_NONE
    private

    public :: get_array_metadata_c

contains

    !> summary: C-wrapper for [[f42_serde_arrays_utils(module):get_array_metadata(subroutine)]]
    subroutine get_array_metadata_c(&
            filename,&
            filename_strlen,&
            dims_out,&
            dims_out_capacity,&
            ndims,&
            type_code,&
            ierr&
        ) bind(C, name="get_array_metadata_c")
        use f42_serde_arrays_utils, only: get_array_metadata

        integer(c_int), intent(in), target :: filename_strlen
            !! length of the strings in `filename`
        integer(c_int), intent(in), target :: dims_out_capacity
            !! Capacity of `dims_out`: at least the file's number of dimensions (15 holds any file)
        character(len=1, kind=c_char), dimension(filename_strlen), intent(in), target :: filename
            !! Name of the file
        integer(c_int), dimension(dims_out_capacity), intent(out), target :: dims_out
            !! Array to store output dimensions
            !! The first `ndims` elements will hold the results.
        integer(c_int), intent(out), target :: ndims
            !! number of dimensions
        integer(c_int), intent(out), target :: type_code
            !! Type code of the serialized array
            !!
            !!
            !! | Type      | Code          |
            !! |-----------|---------------|
            !! | integer   | -1_int32      |
            !! | real      | -2_int32      |
            !! | complex   | -4_int32      |
            !! | logical   | -3_int32      |
            !! | character | string length |
        integer(c_int), intent(out), target :: ierr
            !! Error code
        character(len=filename_strlen), pointer :: filename_f

        M_CHECK_IERR_NON_NULL
        call set_ok(ierr)
        M_CHECK_NON_NULL(filename_strlen)
        M_CHECK_NON_NULL(dims_out_capacity)
        M_CHECK_NON_NULL(ndims)
        M_CHECK_NON_NULL(type_code)
        M_CHECK_ARRAY_NON_NULL(filename, filename_strlen)
        M_CHECK_ARRAY_NON_NULL(dims_out, dims_out_capacity)

        M_CHECK_CHARACTER_VIEW(filename, filename_strlen)
        call c_f_pointer(c_loc(filename), filename_f)

        call get_array_metadata(&
            filename = filename_f,&
            dims_out = dims_out,&
            dims_out_capacity = dims_out_capacity,&
            ndims = ndims,&
            type_code = type_code,&
            ierr = ierr&
        )
    end subroutine get_array_metadata_c

end module f42_serde_arrays_utils_c
#endif

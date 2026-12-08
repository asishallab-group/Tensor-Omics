#include <authors.h>
#include <src/f42/serde/macros.h>
#include <src/macros.h>

!> AUTHOR_FRANZ_ERIC_SILL
!| Module for de-/serialization utilities.
module f42_serde_utils
    use, intrinsic :: iso_fortran_env, only: int32
    M_IMPLICIT_NONE

    integer(int32), parameter :: INTEGER_TYPE_CODE = M_INTEGER_TYPE_CODE
        !! Type code of an integer (int32) array file; a string array's type code is its length
    integer(int32), parameter :: REAL_TYPE_CODE = M_REAL_TYPE_CODE
        !! Type code of a real (real64) array file; a string array's type code is its length
    integer(int32), parameter :: LOGICAL_TYPE_CODE = M_LOGICAL_TYPE_CODE
        !! Type code of a logical (one byte) array file; a string array's type code is its length
    integer(int32), parameter :: COMPLEX_TYPE_CODE = M_COMPLEX_TYPE_CODE
        !! Type code of a complex (two real64) array file; a string array's type code is its length
end module f42_serde_utils
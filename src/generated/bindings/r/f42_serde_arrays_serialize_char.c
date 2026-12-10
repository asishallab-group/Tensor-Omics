// Generated. Do not edit.
#if defined(R_BINDING)
#if !defined(C_BINDING)
#error "the R binding needs the C binding: add the c-binding feature"
#endif
#include <R.h>
#include <Rinternals.h>
#include "tox_marshal.h"
// tox_marshal.h 217910824620d3a1 -- its hash, so that fpm, which only hashes this file, recompiles it when the header changes

// the Fortran C-ABI symbols this module calls
void serialize_char_helper_c(const char*, const int*, const int*, const int*, const int*, const char*, const int*, int*);

SEXP serialize_char_helper_call(SEXP arr, SEXP filename) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    SEXP arr_shape = PROTECT(tox_shape_of(arr)); _nprot++;
    int arr_strlen = tox_max_strlen(arr);
    int n_strings = (int) Rf_length(arr);
    int n_arr_shape_elements = (int) Rf_length(arr_shape);
    int filename_strlen = tox_max_strlen(filename);

    // convert what Fortran cannot take from R directly
    char* _c_arr = tox_char_in(arr, arr_strlen, "arr");
    char* _c_filename = tox_char_in(filename, filename_strlen, "filename");

    // outputs and work space
    int ierr = 0;

    serialize_char_helper_c(
        _c_arr,
        &arr_strlen,
        &n_strings,
        INTEGER(arr_shape),
        &n_arr_shape_elements,
        _c_filename,
        &filename_strlen,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 1)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 1)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

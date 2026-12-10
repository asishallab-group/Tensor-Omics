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
void deserialize_char_helper_c(char*, const int*, const int*, const int*, const int*, const char*, const int*, int*);

SEXP deserialize_char_helper_call(SEXP strlen, SEXP arr_shape, SEXP filename) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_strings = tox_int_extent("arr", tox_prod(arr_shape));
    int n_arr_shape_elements = (int) Rf_length(arr_shape);
    int filename_strlen = tox_max_strlen(filename);

    // scalar inputs, pulled from their length-1 vectors
    int _v_strlen = Rf_asInteger(strlen);

    // convert what Fortran cannot take from R directly
    char* _c_filename = tox_char_in(filename, filename_strlen, "filename");

    // outputs and work space
    R_xlen_t _n_arr = tox_count("arr", tox_prod(arr_shape));
    char* _c_arr = tox_char_alloc("arr", _v_strlen, _n_arr);
    int ierr = 0;

    deserialize_char_helper_c(
        _c_arr,
        &n_strings,
        &_v_strlen,
        INTEGER(arr_shape),
        &n_arr_shape_elements,
        _c_filename,
        &filename_strlen,
        &ierr
    );

    // convert the outputs back, unless the library reports an error
    SEXP arr = R_NilValue;
    if (!tox_failed(ierr)) {
        arr = PROTECT(tox_char_out(_c_arr, _v_strlen, _n_arr)); _nprot++;
        Rf_setAttrib(arr, R_DimSymbol, arr_shape);
    }

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, arr);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("arr"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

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
void sorted_index_value_at_c(const double*, const int*, const int*, double*, int*);
void sorted_index_value_at_expert_c(const double*, const int*, const int*, const int*, double*, int*);
void build_sorted_index_c(const double*, const int*, int*, int*);
void sorted_index_range_query_c(const double*, const int*, const double*, const double*, int*, int*, int*);
void sorted_index_range_query_expert_c(const double*, const int*, const int*, const double*, const double*, int*, int*, int*);

SEXP sorted_index_value_at_call(SEXP values, SEXP position) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // scalar inputs, pulled from their length-1 vectors
    int _v_position = Rf_asInteger(position);

    // outputs and work space
    double sorted_value = 0;
    int ierr = 0;

    sorted_index_value_at_c(
        REAL(values),
        &n_values,
        &_v_position,
        &sorted_value,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarReal(sorted_value));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("sorted_value"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP sorted_index_value_at_expert_call(SEXP values, SEXP values_perm, SEXP position) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // scalar inputs, pulled from their length-1 vectors
    int _v_position = Rf_asInteger(position);

    // convert what Fortran cannot take from R directly
    const int* _c_values_perm = tox_int_in(values_perm, "values_perm");

    // outputs and work space
    double sorted_value = 0;
    int ierr = 0;

    sorted_index_value_at_expert_c(
        REAL(values),
        _c_values_perm,
        &n_values,
        &_v_position,
        &sorted_value,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarReal(sorted_value));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("sorted_value"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP build_sorted_index_call(SEXP values) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // outputs and work space
    R_xlen_t _n_sorted_indices = tox_count("sorted_indices", (double) n_values);
    SEXP sorted_indices = PROTECT(Rf_allocVector(INTSXP, _n_sorted_indices)); _nprot++;
    int ierr = 0;

    build_sorted_index_c(
        REAL(values),
        &n_values,
        INTEGER(sorted_indices),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, sorted_indices);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("sorted_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP sorted_index_range_query_call(SEXP values, SEXP lower_bound, SEXP upper_bound) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // scalar inputs, pulled from their length-1 vectors
    double _v_lower_bound = Rf_asReal(lower_bound);
    double _v_upper_bound = Rf_asReal(upper_bound);

    // outputs and work space
    R_xlen_t _n_output_indices = tox_count("output_indices", (double) n_values);
    SEXP output_indices = PROTECT(Rf_allocVector(INTSXP, _n_output_indices)); _nprot++;
    int n_matches = 0;
    int ierr = 0;

    sorted_index_range_query_c(
        REAL(values),
        &n_values,
        &_v_lower_bound,
        &_v_upper_bound,
        INTEGER(output_indices),
        &n_matches,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, output_indices);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(n_matches));
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("output_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("n_matches"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP sorted_index_range_query_expert_call(SEXP values, SEXP values_perm, SEXP lower_bound, SEXP upper_bound) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // scalar inputs, pulled from their length-1 vectors
    double _v_lower_bound = Rf_asReal(lower_bound);
    double _v_upper_bound = Rf_asReal(upper_bound);

    // convert what Fortran cannot take from R directly
    const int* _c_values_perm = tox_int_in(values_perm, "values_perm");

    // outputs and work space
    R_xlen_t _n_output_indices = tox_count("output_indices", (double) n_values);
    SEXP output_indices = PROTECT(Rf_allocVector(INTSXP, _n_output_indices)); _nprot++;
    int n_matches = 0;
    int ierr = 0;

    sorted_index_range_query_expert_c(
        REAL(values),
        _c_values_perm,
        &n_values,
        &_v_lower_bound,
        &_v_upper_bound,
        INTEGER(output_indices),
        &n_matches,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, output_indices);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(n_matches));
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("output_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("n_matches"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

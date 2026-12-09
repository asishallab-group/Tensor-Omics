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
void loess_smooth_2d_c(const int*, const int*, const double*, const double*, const int*, const int*, const double*, const double*, const double*, double*, int*);
void compute_edf_c(const double*, const int*, double*, double*, int*, int*);
void compute_edf_expert_c(const double*, const int*, const int*, double*, double*, int*, int*);
void calc_quantile_c(const double*, const int*, const double*, double*, const int*, int*);
void calc_quantile_expert_c(const double*, const int*, const int*, const double*, double*, const int*, int*);
void compute_scaled_distance_tail_probability_c(const int*, const double*, const double*, double*, const double*, int*);
void compute_scaled_distance_tail_probability_expert_c(const int*, const double*, const double*, const int*, double*, const double*, int*);

SEXP loess_smooth_2d_call(SEXP x_ref, SEXP y_ref, SEXP indices_used, SEXP x_query, SEXP kernel_sigma, SEXP kernel_cutoff) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_total = (int) Rf_length(x_ref);
    int n_target = (int) Rf_length(x_query);
    int n_used = (int) Rf_length(indices_used);

    // scalar inputs, pulled from their length-1 vectors
    double _v_kernel_sigma = Rf_asReal(kernel_sigma);
    double _v_kernel_cutoff = Rf_asReal(kernel_cutoff);

    // convert what Fortran cannot take from R directly
    const int* _c_indices_used = tox_int_in(indices_used, "indices_used");

    // outputs and work space
    R_xlen_t _n_y_out = tox_count("y_out", (double) n_target);
    SEXP y_out = PROTECT(Rf_allocVector(REALSXP, _n_y_out)); _nprot++;
    int ierr = 0;

    loess_smooth_2d_c(
        &n_total,
        &n_target,
        REAL(x_ref),
        REAL(y_ref),
        _c_indices_used,
        &n_used,
        REAL(x_query),
        &_v_kernel_sigma,
        &_v_kernel_cutoff,
        REAL(y_out),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, y_out);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("y_out"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP compute_edf_call(SEXP values) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // outputs and work space
    R_xlen_t _n_unique_values = tox_count("unique_values", (double) n_values);
    SEXP unique_values = PROTECT(Rf_allocVector(REALSXP, _n_unique_values)); _nprot++;
    R_xlen_t _n_cdf_values = tox_count("cdf_values", (double) n_values);
    SEXP cdf_values = PROTECT(Rf_allocVector(REALSXP, _n_cdf_values)); _nprot++;
    int n_unique = 0;
    int ierr = 0;

    compute_edf_c(
        REAL(values),
        &n_values,
        REAL(unique_values),
        REAL(cdf_values),
        &n_unique,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 4)); _nprot++;
    SET_VECTOR_ELT(_out, 0, unique_values);
    SET_VECTOR_ELT(_out, 1, cdf_values);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(n_unique));
    SET_VECTOR_ELT(_out, 3, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 4)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("unique_values"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("cdf_values"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("n_unique"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP compute_edf_expert_call(SEXP values, SEXP values_perm) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_values = (int) Rf_length(values);

    // convert what Fortran cannot take from R directly
    const int* _c_values_perm = tox_int_in(values_perm, "values_perm");

    // outputs and work space
    R_xlen_t _n_unique_values = tox_count("unique_values", (double) n_values);
    SEXP unique_values = PROTECT(Rf_allocVector(REALSXP, _n_unique_values)); _nprot++;
    R_xlen_t _n_cdf_values = tox_count("cdf_values", (double) n_values);
    SEXP cdf_values = PROTECT(Rf_allocVector(REALSXP, _n_cdf_values)); _nprot++;
    int n_unique = 0;
    int ierr = 0;

    compute_edf_expert_c(
        REAL(values),
        &n_values,
        _c_values_perm,
        REAL(unique_values),
        REAL(cdf_values),
        &n_unique,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 4)); _nprot++;
    SET_VECTOR_ELT(_out, 0, unique_values);
    SET_VECTOR_ELT(_out, 1, cdf_values);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(n_unique));
    SET_VECTOR_ELT(_out, 3, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 4)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("unique_values"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("cdf_values"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("n_unique"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP calc_quantile_call(SEXP array, SEXP level, SEXP n_considered) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_array = (int) Rf_length(array);

    // scalar inputs, pulled from their length-1 vectors
    double _v_level = Rf_asReal(level);
    int _v_n_considered = Rf_asInteger(n_considered);

    // outputs and work space
    double value = 0;
    int ierr = 0;

    calc_quantile_c(
        REAL(array),
        &n_array,
        &_v_level,
        &value,
        &_v_n_considered,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarReal(value));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("value"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP calc_quantile_expert_call(SEXP array, SEXP array_perm, SEXP level, SEXP n_considered) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_array = (int) Rf_length(array);

    // scalar inputs, pulled from their length-1 vectors
    double _v_level = Rf_asReal(level);
    int _v_n_considered = Rf_asInteger(n_considered);

    // convert what Fortran cannot take from R directly
    const int* _c_array_perm = tox_int_in(array_perm, "array_perm");

    // outputs and work space
    double value = 0;
    int ierr = 0;

    calc_quantile_expert_c(
        REAL(array),
        &n_array,
        _c_array_perm,
        &_v_level,
        &value,
        &_v_n_considered,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarReal(value));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("value"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP compute_scaled_distance_tail_probability_call(SEXP rdi, SEXP sorted_rdi, SEXP c_const) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_genes = (int) Rf_length(rdi);

    // scalar inputs, pulled from their length-1 vectors
    double _v_c_const = Rf_asReal(c_const);

    // outputs and work space
    R_xlen_t _n_tail_probability = tox_count("tail_probability", (double) n_genes);
    SEXP tail_probability = PROTECT(Rf_allocVector(REALSXP, _n_tail_probability)); _nprot++;
    int ierr = 0;

    compute_scaled_distance_tail_probability_c(
        &n_genes,
        REAL(rdi),
        REAL(sorted_rdi),
        REAL(tail_probability),
        &_v_c_const,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, tail_probability);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("tail_probability"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP compute_scaled_distance_tail_probability_expert_call(SEXP rdi, SEXP sorted_rdi, SEXP sorted_rdi_perm, SEXP c_const) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_genes = (int) Rf_length(rdi);

    // scalar inputs, pulled from their length-1 vectors
    double _v_c_const = Rf_asReal(c_const);

    // convert what Fortran cannot take from R directly
    const int* _c_sorted_rdi_perm = tox_int_in(sorted_rdi_perm, "sorted_rdi_perm");

    // outputs and work space
    R_xlen_t _n_tail_probability = tox_count("tail_probability", (double) n_genes);
    SEXP tail_probability = PROTECT(Rf_allocVector(REALSXP, _n_tail_probability)); _nprot++;
    int ierr = 0;

    compute_scaled_distance_tail_probability_expert_c(
        &n_genes,
        REAL(rdi),
        REAL(sorted_rdi),
        _c_sorted_rdi_perm,
        REAL(tail_probability),
        &_v_c_const,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, tail_probability);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("tail_probability"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

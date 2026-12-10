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
void tox_loess_required_workspace_c(const int*, const int*, int*, int*, const unsigned char*, int*);
void loess_fit_plain_c(const int*, const double*, const double*, const double*, const double*, const double*, const int*, const int*, const unsigned char*, const unsigned char*, double*, int*);
void loess_fit_robust_c(const int*, const double*, const double*, const double*, const double*, const double*, const int*, const int*, const unsigned char*, const unsigned char*, const int*, double*, int*);

SEXP tox_loess_required_workspace_call(SEXP n_dim, SEXP max_neighborhood_size, SEXP save_factorization) {
    int _nprot = 0;
    // scalar inputs, pulled from their length-1 vectors
    int _v_n_dim = Rf_asInteger(n_dim);
    int _v_max_neighborhood_size = Rf_asInteger(max_neighborhood_size);
    unsigned char _v_save_factorization = (Rf_asLogical(save_factorization) == TRUE) ? 1 : 0;

    // outputs and work space
    int int_workspace_size = 0;
    int real_workspace_size = 0;
    int ierr = 0;

    tox_loess_required_workspace_c(
        &_v_n_dim,
        &_v_max_neighborhood_size,
        &int_workspace_size,
        &real_workspace_size,
        &_v_save_factorization,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(int_workspace_size));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(real_workspace_size));
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("int_workspace_size"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("real_workspace_size"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP loess_fit_plain_call(SEXP x, SEXP y, SEXP weights, SEXP eval_points, SEXP span, SEXP degree, SEXP max_neighborhood_size, SEXP compute_influence, SEXP save_factorization) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n = (int) Rf_length(x);

    // scalar inputs, pulled from their length-1 vectors
    double _v_span = Rf_asReal(span);
    int _v_degree = Rf_asInteger(degree);
    int _v_max_neighborhood_size = Rf_asInteger(max_neighborhood_size);
    unsigned char _v_compute_influence = (Rf_asLogical(compute_influence) == TRUE) ? 1 : 0;
    unsigned char _v_save_factorization = (Rf_asLogical(save_factorization) == TRUE) ? 1 : 0;

    // outputs and work space
    R_xlen_t _n_fitted_values = tox_count("fitted_values", (double) n);
    SEXP fitted_values = PROTECT(Rf_allocVector(REALSXP, _n_fitted_values)); _nprot++;
    int ierr = 0;

    loess_fit_plain_c(
        &n,
        REAL(x),
        REAL(y),
        REAL(weights),
        REAL(eval_points),
        &_v_span,
        &_v_degree,
        &_v_max_neighborhood_size,
        &_v_compute_influence,
        &_v_save_factorization,
        REAL(fitted_values),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, fitted_values);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("fitted_values"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP loess_fit_robust_call(SEXP x, SEXP y, SEXP weights, SEXP eval_points, SEXP span, SEXP degree, SEXP max_neighborhood_size, SEXP compute_influence, SEXP save_factorization, SEXP n_iters) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n = (int) Rf_length(x);

    // scalar inputs, pulled from their length-1 vectors
    double _v_span = Rf_asReal(span);
    int _v_degree = Rf_asInteger(degree);
    int _v_max_neighborhood_size = Rf_asInteger(max_neighborhood_size);
    unsigned char _v_compute_influence = (Rf_asLogical(compute_influence) == TRUE) ? 1 : 0;
    unsigned char _v_save_factorization = (Rf_asLogical(save_factorization) == TRUE) ? 1 : 0;
    int _v_n_iters = Rf_asInteger(n_iters);

    // outputs and work space
    R_xlen_t _n_fitted_values = tox_count("fitted_values", (double) n);
    SEXP fitted_values = PROTECT(Rf_allocVector(REALSXP, _n_fitted_values)); _nprot++;
    int ierr = 0;

    loess_fit_robust_c(
        &n,
        REAL(x),
        REAL(y),
        REAL(weights),
        REAL(eval_points),
        &_v_span,
        &_v_degree,
        &_v_max_neighborhood_size,
        &_v_compute_influence,
        &_v_save_factorization,
        &_v_n_iters,
        REAL(fitted_values),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, fitted_values);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("fitted_values"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

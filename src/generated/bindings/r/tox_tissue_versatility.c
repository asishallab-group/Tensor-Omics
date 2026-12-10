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
void compute_tissue_versatility_c(const int*, const int*, const double*, const unsigned char*, const int*, const unsigned char*, const int*, double*, double*, int*);

SEXP compute_tissue_versatility_call(SEXP expression_vectors, SEXP vectors_selection_mask, SEXP axes_selection_mask) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_axes = INTEGER(Rf_getAttrib(expression_vectors, R_DimSymbol))[0];
    int n_vectors = INTEGER(Rf_getAttrib(expression_vectors, R_DimSymbol))[1];
    int n_selected_vectors = tox_sum_true(vectors_selection_mask);
    int n_selected_axes = tox_sum_true(axes_selection_mask);

    // convert what Fortran cannot take from R directly
    unsigned char* _c_vectors_selection_mask = tox_bool_in(vectors_selection_mask, "vectors_selection_mask");
    unsigned char* _c_axes_selection_mask = tox_bool_in(axes_selection_mask, "axes_selection_mask");

    // outputs and work space
    R_xlen_t _n_tissue_versatilities = tox_count("tissue_versatilities", (double) n_selected_vectors);
    SEXP tissue_versatilities = PROTECT(Rf_allocVector(REALSXP, _n_tissue_versatilities)); _nprot++;
    R_xlen_t _n_tissue_angles_deg = tox_count("tissue_angles_deg", (double) n_selected_vectors);
    SEXP tissue_angles_deg = PROTECT(Rf_allocVector(REALSXP, _n_tissue_angles_deg)); _nprot++;
    int ierr = 0;

    compute_tissue_versatility_c(
        &n_axes,
        &n_vectors,
        REAL(expression_vectors),
        _c_vectors_selection_mask,
        &n_selected_vectors,
        _c_axes_selection_mask,
        &n_selected_axes,
        REAL(tissue_versatilities),
        REAL(tissue_angles_deg),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, tissue_versatilities);
    SET_VECTOR_ELT(_out, 1, tissue_angles_deg);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("tissue_versatilities"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("tissue_angles_deg"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

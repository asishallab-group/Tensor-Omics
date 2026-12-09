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
void compute_shift_vector_field_c(const int*, const int*, const int*, const double*, const double*, const int*, double*, int*);

SEXP compute_shift_vector_field_call(SEXP expression_vectors, SEXP family_centroids, SEXP gene_to_fam) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_tissues = INTEGER(Rf_getAttrib(expression_vectors, R_DimSymbol))[0];
    int n_genes = INTEGER(Rf_getAttrib(expression_vectors, R_DimSymbol))[1];
    int n_families = INTEGER(Rf_getAttrib(family_centroids, R_DimSymbol))[1];

    // convert what Fortran cannot take from R directly
    const int* _c_gene_to_fam = tox_int_in(gene_to_fam, "gene_to_fam");

    // outputs and work space
    R_xlen_t _n_shift_vectors = tox_count("shift_vectors", (double) n_tissues * 2.0 * (double) n_genes);
    SEXP shift_vectors = PROTECT(Rf_allocVector(REALSXP, _n_shift_vectors)); _nprot++;
    { SEXP _dim_shift_vectors = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_shift_vectors)[0] = n_tissues; INTEGER(_dim_shift_vectors)[1] = 2; INTEGER(_dim_shift_vectors)[2] = n_genes; Rf_setAttrib(shift_vectors, R_DimSymbol, _dim_shift_vectors); UNPROTECT(1); }
    int ierr = 0;

    compute_shift_vector_field_c(
        &n_tissues,
        &n_genes,
        &n_families,
        REAL(expression_vectors),
        REAL(family_centroids),
        _c_gene_to_fam,
        REAL(shift_vectors),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, shift_vectors);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("shift_vectors"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

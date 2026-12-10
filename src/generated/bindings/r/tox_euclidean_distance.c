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
void euclidean_distance_c(const double*, const double*, const int*, double*, int*);
void distance_to_centroid_c(const int*, const int*, const double*, const double*, const int*, double*, const int*, int*);

SEXP euclidean_distance_call(SEXP vec1, SEXP vec2) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_elements = (int) Rf_length(vec1);

    // outputs and work space
    double result = 0;
    int ierr = 0;

    euclidean_distance_c(
        REAL(vec1),
        REAL(vec2),
        &n_elements,
        &result,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarReal(result));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("result"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP distance_to_centroid_call(SEXP genes, SEXP centroids, SEXP gene_to_fam) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_genes = INTEGER(Rf_getAttrib(genes, R_DimSymbol))[1];
    int n_families = INTEGER(Rf_getAttrib(centroids, R_DimSymbol))[1];
    int n_tissues = INTEGER(Rf_getAttrib(genes, R_DimSymbol))[0];

    // convert what Fortran cannot take from R directly
    const int* _c_gene_to_fam = tox_int_in(gene_to_fam, "gene_to_fam");

    // outputs and work space
    R_xlen_t _n_distances = tox_count("distances", (double) n_genes);
    SEXP distances = PROTECT(Rf_allocVector(REALSXP, _n_distances)); _nprot++;
    int ierr = 0;

    distance_to_centroid_c(
        &n_genes,
        &n_families,
        REAL(genes),
        REAL(centroids),
        _c_gene_to_fam,
        REAL(distances),
        &n_tissues,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, distances);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("distances"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

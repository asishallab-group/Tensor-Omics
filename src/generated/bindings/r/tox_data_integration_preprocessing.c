// Generated. Do not edit.
#if !defined(NO_R_BINDING) && !defined(NO_C_BINDING)
#include <R.h>
#include <Rinternals.h>
#include "tox_marshal.h"
// tox_marshal.h 25dda4e16d30637c -- its hash, so that fpm, which only hashes this file, recompiles it when the header changes

// the Fortran C-ABI symbols this module calls
void compute_gene_means_c(const int*, const int*, const double*, double*, int*);
void compute_residuals_c(const int*, const int*, const double*, const double*, double*, int*);
void pool_means_c(const double*, const int*, const int*, int*, double*, int*);
void pool_means_expert_c(const double*, const int*, const int*, const int*, int*, double*, int*);
void pool_study_means_c(const int*, const double*, const int*, const double*, const int*, int*, double*, int*);
void construct_neighborhoods_c(const int*, const double*, const int*, const double*, const int*, const double*, double*, int*, const int*, int*);
void construct_neighborhoods_ranged_c(const int*, const double*, const int*, const double*, const int*, int*, int*, int*);
void construct_neighborhoods_ranged_expert_c(const int*, const double*, const int*, const double*, const int*, const int*, int*, int*, int*);
void gather_pooled_neighborhood_residuals_c(const double*, const int*, const int*, const int*, const int*, const int*, double*, int*);
void construct_adaptive_neighborhoods_c(const int*, const int*, const int*, const double*, const double*, const int*, const int*, const int*, int*, double*, int*, int*, int*, double*, double*, int*, int*, const double*, const double*, const int*, const int*, int*);

SEXP compute_gene_means_call(SEXP expr) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_genes = INTEGER(Rf_getAttrib(expr, R_DimSymbol))[1];
    int n_reps = INTEGER(Rf_getAttrib(expr, R_DimSymbol))[0];

    // outputs and work space
    R_xlen_t _n_means = tox_count("means", (double) n_genes);
    SEXP means = PROTECT(Rf_allocVector(REALSXP, _n_means)); _nprot++;
    int ierr = 0;

    compute_gene_means_c(
        &n_genes,
        &n_reps,
        REAL(expr),
        REAL(means),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, means);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("means"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP compute_residuals_call(SEXP expr, SEXP means) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_genes = INTEGER(Rf_getAttrib(expr, R_DimSymbol))[1];
    int n_reps = INTEGER(Rf_getAttrib(expr, R_DimSymbol))[0];

    // outputs and work space
    R_xlen_t _n_resid = tox_count("resid", (double) n_reps * (double) n_genes);
    SEXP resid = PROTECT(Rf_allocVector(REALSXP, _n_resid)); _nprot++;
    { SEXP _dim_resid = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_resid)[0] = n_reps; INTEGER(_dim_resid)[1] = n_genes; Rf_setAttrib(resid, R_DimSymbol, _dim_resid); UNPROTECT(1); }
    int ierr = 0;

    compute_residuals_c(
        &n_genes,
        &n_reps,
        REAL(expr),
        REAL(means),
        REAL(resid),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, resid);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("resid"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP pool_means_call(SEXP pooled_means, SEXP n_points) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int pool_size = (int) Rf_length(pooled_means);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_points = Rf_asInteger(n_points);

    // outputs and work space
    int n_pool = 0;
    R_xlen_t _n_x_star = tox_count("x_star", (double) _v_n_points);
    SEXP x_star = PROTECT(Rf_allocVector(REALSXP, _n_x_star)); _nprot++;
    int ierr = 0;

    pool_means_c(
        REAL(pooled_means),
        &pool_size,
        &_v_n_points,
        &n_pool,
        REAL(x_star),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(n_pool));
    SET_VECTOR_ELT(_out, 1, x_star);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("n_pool"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("x_star"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP pool_means_expert_call(SEXP pooled_means, SEXP pooled_means_perm, SEXP n_points) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int pool_size = (int) Rf_length(pooled_means);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_points = Rf_asInteger(n_points);

    // convert what Fortran cannot take from R directly
    const int* _c_pooled_means_perm = tox_int_in(pooled_means_perm, "pooled_means_perm");

    // outputs and work space
    int n_pool = 0;
    R_xlen_t _n_x_star = tox_count("x_star", (double) _v_n_points);
    SEXP x_star = PROTECT(Rf_allocVector(REALSXP, _n_x_star)); _nprot++;
    int ierr = 0;

    pool_means_expert_c(
        REAL(pooled_means),
        _c_pooled_means_perm,
        &pool_size,
        &_v_n_points,
        &n_pool,
        REAL(x_star),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(n_pool));
    SET_VECTOR_ELT(_out, 1, x_star);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("n_pool"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("x_star"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP pool_study_means_call(SEXP mean_S1, SEXP mean_S2, SEXP n_points) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_genes_S1 = (int) Rf_length(mean_S1);
    int n_genes_S2 = (int) Rf_length(mean_S2);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_points = Rf_asInteger(n_points);

    // outputs and work space
    int n_pool = 0;
    R_xlen_t _n_x_star = tox_count("x_star", (double) _v_n_points);
    SEXP x_star = PROTECT(Rf_allocVector(REALSXP, _n_x_star)); _nprot++;
    int ierr = 0;

    pool_study_means_c(
        &n_genes_S1,
        REAL(mean_S1),
        &n_genes_S2,
        REAL(mean_S2),
        &_v_n_points,
        &n_pool,
        REAL(x_star),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(n_pool));
    SET_VECTOR_ELT(_out, 1, x_star);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("n_pool"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("x_star"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP construct_neighborhoods_call(SEXP x_star, SEXP mean_S, SEXP resid_S, SEXP n_neighbors) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_points = (int) Rf_length(x_star);
    int n_genes_S = (int) Rf_length(mean_S);
    int n_reps_S = INTEGER(Rf_getAttrib(resid_S, R_DimSymbol))[0];

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_neighbors = Rf_asInteger(n_neighbors);

    // outputs and work space
    R_xlen_t _n_neighborhood_residuals = tox_count("neighborhood_residuals", (double) n_reps_S * (double) _v_n_neighbors * (double) n_points);
    SEXP neighborhood_residuals = PROTECT(Rf_allocVector(REALSXP, _n_neighborhood_residuals)); _nprot++;
    { SEXP _dim_neighborhood_residuals = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_neighborhood_residuals)[0] = n_reps_S; INTEGER(_dim_neighborhood_residuals)[1] = _v_n_neighbors; INTEGER(_dim_neighborhood_residuals)[2] = n_points; Rf_setAttrib(neighborhood_residuals, R_DimSymbol, _dim_neighborhood_residuals); UNPROTECT(1); }
    R_xlen_t _n_neighborhood_indices = tox_count("neighborhood_indices", (double) _v_n_neighbors * (double) n_points);
    SEXP neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_indices)); _nprot++;
    { SEXP _dim_neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_neighborhood_indices)[0] = _v_n_neighbors; INTEGER(_dim_neighborhood_indices)[1] = n_points; Rf_setAttrib(neighborhood_indices, R_DimSymbol, _dim_neighborhood_indices); UNPROTECT(1); }
    int ierr = 0;

    construct_neighborhoods_c(
        &n_points,
        REAL(x_star),
        &n_genes_S,
        REAL(mean_S),
        &n_reps_S,
        REAL(resid_S),
        REAL(neighborhood_residuals),
        INTEGER(neighborhood_indices),
        &_v_n_neighbors,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, neighborhood_residuals);
    SET_VECTOR_ELT(_out, 1, neighborhood_indices);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("neighborhood_residuals"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("neighborhood_indices"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP construct_neighborhoods_ranged_call(SEXP x_star, SEXP mean_S, SEXP n_neighbors) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_points = (int) Rf_length(x_star);
    int n_genes_S = (int) Rf_length(mean_S);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_neighbors = Rf_asInteger(n_neighbors);

    // outputs and work space
    R_xlen_t _n_neighborhood_indices = tox_count("neighborhood_indices", (double) _v_n_neighbors * (double) n_points);
    SEXP neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_indices)); _nprot++;
    { SEXP _dim_neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_neighborhood_indices)[0] = _v_n_neighbors; INTEGER(_dim_neighborhood_indices)[1] = n_points; Rf_setAttrib(neighborhood_indices, R_DimSymbol, _dim_neighborhood_indices); UNPROTECT(1); }
    R_xlen_t _n_neighborhood_range = tox_count("neighborhood_range", 2.0 * (double) n_points);
    SEXP neighborhood_range = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_range)); _nprot++;
    { SEXP _dim_neighborhood_range = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_neighborhood_range)[0] = 2; INTEGER(_dim_neighborhood_range)[1] = n_points; Rf_setAttrib(neighborhood_range, R_DimSymbol, _dim_neighborhood_range); UNPROTECT(1); }
    int ierr = 0;

    construct_neighborhoods_ranged_c(
        &n_points,
        REAL(x_star),
        &n_genes_S,
        REAL(mean_S),
        &_v_n_neighbors,
        INTEGER(neighborhood_indices),
        INTEGER(neighborhood_range),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, neighborhood_indices);
    SET_VECTOR_ELT(_out, 1, neighborhood_range);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("neighborhood_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("neighborhood_range"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP construct_neighborhoods_ranged_expert_call(SEXP x_star, SEXP mean_S, SEXP mean_S_perm, SEXP n_neighbors) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_points = (int) Rf_length(x_star);
    int n_genes_S = (int) Rf_length(mean_S);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_neighbors = Rf_asInteger(n_neighbors);

    // convert what Fortran cannot take from R directly
    const int* _c_mean_S_perm = tox_int_in(mean_S_perm, "mean_S_perm");

    // outputs and work space
    R_xlen_t _n_neighborhood_indices = tox_count("neighborhood_indices", (double) _v_n_neighbors * (double) n_points);
    SEXP neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_indices)); _nprot++;
    { SEXP _dim_neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_neighborhood_indices)[0] = _v_n_neighbors; INTEGER(_dim_neighborhood_indices)[1] = n_points; Rf_setAttrib(neighborhood_indices, R_DimSymbol, _dim_neighborhood_indices); UNPROTECT(1); }
    R_xlen_t _n_neighborhood_range = tox_count("neighborhood_range", 2.0 * (double) n_points);
    SEXP neighborhood_range = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_range)); _nprot++;
    { SEXP _dim_neighborhood_range = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_neighborhood_range)[0] = 2; INTEGER(_dim_neighborhood_range)[1] = n_points; Rf_setAttrib(neighborhood_range, R_DimSymbol, _dim_neighborhood_range); UNPROTECT(1); }
    int ierr = 0;

    construct_neighborhoods_ranged_expert_c(
        &n_points,
        REAL(x_star),
        &n_genes_S,
        REAL(mean_S),
        _c_mean_S_perm,
        &_v_n_neighbors,
        INTEGER(neighborhood_indices),
        INTEGER(neighborhood_range),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, neighborhood_indices);
    SET_VECTOR_ELT(_out, 1, neighborhood_range);
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("neighborhood_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("neighborhood_range"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP gather_pooled_neighborhood_residuals_call(SEXP residuals, SEXP neighborhood_indices_point) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int max_n_reps_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[0];
    int max_n_genes_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[1];
    int n_neighbors = INTEGER(Rf_getAttrib(neighborhood_indices_point, R_DimSymbol))[0];
    int n_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[2];

    // convert what Fortran cannot take from R directly
    const int* _c_neighborhood_indices_point = tox_int_in(neighborhood_indices_point, "neighborhood_indices_point");

    // outputs and work space
    R_xlen_t _n_pooled_residuals = tox_count("pooled_residuals", tox_dmax(0.0, (double) max_n_reps_all_studies * (double) n_neighbors * (double) n_studies));
    SEXP pooled_residuals = PROTECT(Rf_allocVector(REALSXP, _n_pooled_residuals)); _nprot++;
    int ierr = 0;

    gather_pooled_neighborhood_residuals_c(
        REAL(residuals),
        &max_n_reps_all_studies,
        &max_n_genes_all_studies,
        &n_neighbors,
        &n_studies,
        _c_neighborhood_indices_point,
        REAL(pooled_residuals),
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, pooled_residuals);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("pooled_residuals"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP construct_adaptive_neighborhoods_call(SEXP gene_means, SEXP residuals, SEXP k_start, SEXP k_step, SEXP k_max, SEXP tau, SEXP mad_distance_factor, SEXP max_pooled_residuals, SEXP min_study_neighbors) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[1];
    int max_n_genes_all_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[0];
    int max_n_reps_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[0];

    // scalar inputs, pulled from their length-1 vectors
    int _v_k_start = Rf_asInteger(k_start);
    int _v_k_step = Rf_asInteger(k_step);
    int _v_k_max = Rf_asInteger(k_max);
    double _v_tau = Rf_asReal(tau);
    double _v_mad_distance_factor = Rf_asReal(mad_distance_factor);
    int _v_max_pooled_residuals = Rf_asInteger(max_pooled_residuals);
    int _v_min_study_neighbors = Rf_asInteger(min_study_neighbors);

    // outputs and work space
    int n_points = 0;
    R_xlen_t _n_x_star = tox_count("x_star", tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies));
    SEXP x_star = PROTECT(Rf_allocVector(REALSXP, _n_x_star)); _nprot++;
    R_xlen_t _n_pooled_neighborhood_range = tox_count("pooled_neighborhood_range", 2.0 * tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies));
    SEXP pooled_neighborhood_range = PROTECT(Rf_allocVector(INTSXP, _n_pooled_neighborhood_range)); _nprot++;
    { SEXP _dim_pooled_neighborhood_range = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_pooled_neighborhood_range)[0] = 2; INTEGER(_dim_pooled_neighborhood_range)[1] = tox_int_extent("pooled_neighborhood_range", tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies)); Rf_setAttrib(pooled_neighborhood_range, R_DimSymbol, _dim_pooled_neighborhood_range); UNPROTECT(1); }
    R_xlen_t _n_n_neighbors_per_point = tox_count("n_neighbors_per_point", (double) n_studies * tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies));
    SEXP n_neighbors_per_point = PROTECT(Rf_allocVector(INTSXP, _n_n_neighbors_per_point)); _nprot++;
    { SEXP _dim_n_neighbors_per_point = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_n_neighbors_per_point)[0] = n_studies; INTEGER(_dim_n_neighbors_per_point)[1] = tox_int_extent("n_neighbors_per_point", tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies)); Rf_setAttrib(n_neighbors_per_point, R_DimSymbol, _dim_n_neighbors_per_point); UNPROTECT(1); }
    R_xlen_t _n_stop_reason = tox_count("stop_reason", tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies));
    SEXP stop_reason = PROTECT(Rf_allocVector(INTSXP, _n_stop_reason)); _nprot++;
    R_xlen_t _n_neighborhood_dispersion = tox_count("neighborhood_dispersion", tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies));
    SEXP neighborhood_dispersion = PROTECT(Rf_allocVector(REALSXP, _n_neighborhood_dispersion)); _nprot++;
    R_xlen_t _n_neighborhood_mad = tox_count("neighborhood_mad", tox_dmax(0.0, (double) max_n_genes_all_studies * (double) n_studies));
    SEXP neighborhood_mad = PROTECT(Rf_allocVector(REALSXP, _n_neighborhood_mad)); _nprot++;
    int max_n_neighbors = 0;
    int construction_status = 0;
    int ierr = 0;

    construct_adaptive_neighborhoods_c(
        &n_studies,
        &max_n_genes_all_studies,
        &max_n_reps_all_studies,
        REAL(gene_means),
        REAL(residuals),
        &_v_k_start,
        &_v_k_step,
        &_v_k_max,
        &n_points,
        REAL(x_star),
        INTEGER(pooled_neighborhood_range),
        INTEGER(n_neighbors_per_point),
        INTEGER(stop_reason),
        REAL(neighborhood_dispersion),
        REAL(neighborhood_mad),
        &max_n_neighbors,
        &construction_status,
        &_v_tau,
        &_v_mad_distance_factor,
        &_v_max_pooled_residuals,
        &_v_min_study_neighbors,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 10)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(n_points));
    SET_VECTOR_ELT(_out, 1, x_star);
    SET_VECTOR_ELT(_out, 2, pooled_neighborhood_range);
    SET_VECTOR_ELT(_out, 3, n_neighbors_per_point);
    SET_VECTOR_ELT(_out, 4, stop_reason);
    SET_VECTOR_ELT(_out, 5, neighborhood_dispersion);
    SET_VECTOR_ELT(_out, 6, neighborhood_mad);
    SET_VECTOR_ELT(_out, 7, Rf_ScalarInteger(max_n_neighbors));
    SET_VECTOR_ELT(_out, 8, Rf_ScalarInteger(construction_status));
    SET_VECTOR_ELT(_out, 9, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 10)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("n_points"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("x_star"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("pooled_neighborhood_range"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("n_neighbors_per_point"));
    SET_STRING_ELT(_nms, 4, Rf_mkChar("stop_reason"));
    SET_STRING_ELT(_nms, 5, Rf_mkChar("neighborhood_dispersion"));
    SET_STRING_ELT(_nms, 6, Rf_mkChar("neighborhood_mad"));
    SET_STRING_ELT(_nms, 7, Rf_mkChar("max_n_neighbors"));
    SET_STRING_ELT(_nms, 8, Rf_mkChar("construction_status"));
    SET_STRING_ELT(_nms, 9, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

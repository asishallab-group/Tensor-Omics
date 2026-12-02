// Generated. Do not edit.
#if !defined(NO_R_BINDING) && !defined(NO_C_BINDING)
#include <R.h>
#include <Rinternals.h>
#include "tox_marshal.h"
// tox_marshal.h 25dda4e16d30637c -- its hash, so that fpm, which only hashes this file, recompiles it when the header changes

// the Fortran C-ABI symbols this module calls
void run_js_comp_test_c(const int*, const int*, const int*, const int*, const int*, const double*, const double*, const double*, int*, int*, int*, double*, double*, int*, unsigned char*, int*, int*, double*, int*, int*, int*, double*, int*, int*, double*, int*, int*, double*, double*, double*, double*, double*, const int*, const int*, const int*, const int*, const int*, const double*, const double*, const double*, const char*, int*);
void run_js_comp_test_expert_c(const int*, const int*, const int*, const int*, const int*, const double*, const int*, const double*, const double*, int*, int*, int*, double*, double*, int*, unsigned char*, int*, int*, double*, int*, int*, int*, double*, int*, int*, double*, int*, int*, double*, double*, double*, double*, double*, double*, double*, int*, int*, double*, int*, int*, int*, int*, int*, int*, int*, int*, double*, double*, double*, double*, const int*, const int*, const int*, const int*, const int*, const double*, const double*, const double*, const char*, int*);
void run_js_comp_test_adaptive_c(const int*, const int*, const int*, const int*, const double*, const double*, const int*, int*, int*, double*, double*, int*, unsigned char*, int*, int*, double*, int*, int*, int*, double*, int*, int*, double*, int*, int*, double*, double*, double*, double*, double*, const int*, const int*, const int*, const int*, const int*, const double*, const double*, const double*, const char*, int*);

SEXP run_js_comp_test_call(SEXP n_neighbors, SEXP gene_means, SEXP residuals, SEXP x_star, SEXP n_permutations, SEXP random_seed, SEXP min_residuals_per_bin, SEXP m_min, SEXP m_max, SEXP gamma_occupancy, SEXP lower_residual_range_quantile, SEXP upper_residual_range_quantile, SEXP bin_count_mode) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[1];
    int max_n_genes_all_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[0];
    int max_n_reps_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[0];
    int n_points = (int) Rf_length(x_star);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_neighbors = Rf_asInteger(n_neighbors);
    int _v_n_permutations = Rf_asInteger(n_permutations);
    int _v_random_seed = Rf_asInteger(random_seed);
    int _v_min_residuals_per_bin = Rf_asInteger(min_residuals_per_bin);
    int _v_m_min = Rf_asInteger(m_min);
    int _v_m_max = Rf_asInteger(m_max);
    double _v_gamma_occupancy = Rf_asReal(gamma_occupancy);
    double _v_lower_residual_range_quantile = Rf_asReal(lower_residual_range_quantile);
    double _v_upper_residual_range_quantile = Rf_asReal(upper_residual_range_quantile);

    // convert what Fortran cannot take from R directly
    char* _c_bin_count_mode = tox_char_in(bin_count_mode, 29, "bin_count_mode");

    // outputs and work space
    R_xlen_t _n_neighborhood_indices = tox_count("neighborhood_indices", (double) _v_n_neighbors * (double) n_points * (double) n_studies);
    SEXP neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_indices)); _nprot++;
    { SEXP _dim_neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_neighborhood_indices)[0] = _v_n_neighbors; INTEGER(_dim_neighborhood_indices)[1] = n_points; INTEGER(_dim_neighborhood_indices)[2] = n_studies; Rf_setAttrib(neighborhood_indices, R_DimSymbol, _dim_neighborhood_indices); UNPROTECT(1); }
    R_xlen_t _n_neighborhood_range = tox_count("neighborhood_range", 2.0 * (double) n_points * (double) n_studies);
    SEXP neighborhood_range = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_range)); _nprot++;
    { SEXP _dim_neighborhood_range = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_neighborhood_range)[0] = 2; INTEGER(_dim_neighborhood_range)[1] = n_points; INTEGER(_dim_neighborhood_range)[2] = n_studies; Rf_setAttrib(neighborhood_range, R_DimSymbol, _dim_neighborhood_range); UNPROTECT(1); }
    R_xlen_t _n_n_bins_per_point = tox_count("n_bins_per_point", (double) n_points);
    SEXP n_bins_per_point = PROTECT(Rf_allocVector(INTSXP, _n_n_bins_per_point)); _nprot++;
    R_xlen_t _n_shared_residual_range_low = tox_count("shared_residual_range_low", (double) n_points);
    SEXP shared_residual_range_low = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_low)); _nprot++;
    R_xlen_t _n_shared_residual_range_high = tox_count("shared_residual_range_high", (double) n_points);
    SEXP shared_residual_range_high = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_high)); _nprot++;
    int max_n_bins_per_point = 0;
    R_xlen_t _n_occupancy_failed = tox_count("occupancy_failed", (double) n_points);
    unsigned char* _c_occupancy_failed = tox_bool_alloc(_n_occupancy_failed);
    R_xlen_t _n_n_pooled_residuals = tox_count("n_pooled_residuals", (double) n_points);
    SEXP n_pooled_residuals = PROTECT(Rf_allocVector(INTSXP, _n_n_pooled_residuals)); _nprot++;
    R_xlen_t _n_min_bin_occupancy = tox_count("min_bin_occupancy", (double) n_points);
    SEXP min_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_min_bin_occupancy)); _nprot++;
    R_xlen_t _n_mean_bin_occupancy = tox_count("mean_bin_occupancy", (double) n_points);
    SEXP mean_bin_occupancy = PROTECT(Rf_allocVector(REALSXP, _n_mean_bin_occupancy)); _nprot++;
    R_xlen_t _n_max_bin_occupancy = tox_count("max_bin_occupancy", (double) n_points);
    SEXP max_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_max_bin_occupancy)); _nprot++;
    R_xlen_t _n_sturges_bins = tox_count("sturges_bins", (double) n_points);
    SEXP sturges_bins = PROTECT(Rf_allocVector(INTSXP, _n_sturges_bins)); _nprot++;
    R_xlen_t _n_fd_bins = tox_count("fd_bins", (double) n_points);
    SEXP fd_bins = PROTECT(Rf_allocVector(INTSXP, _n_fd_bins)); _nprot++;
    R_xlen_t _n_pmfs = tox_count("pmfs", (double) n_points * 256.0 * (double) n_studies);
    SEXP pmfs = PROTECT(Rf_allocVector(REALSXP, _n_pmfs)); _nprot++;
    { SEXP _dim_pmfs = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_pmfs)[0] = n_points; INTEGER(_dim_pmfs)[1] = 256; INTEGER(_dim_pmfs)[2] = n_studies; Rf_setAttrib(pmfs, R_DimSymbol, _dim_pmfs); UNPROTECT(1); }
    R_xlen_t _n_counts = tox_count("counts", (double) n_points * 256.0 * (double) n_studies);
    SEXP counts = PROTECT(Rf_allocVector(INTSXP, _n_counts)); _nprot++;
    { SEXP _dim_counts = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_counts)[0] = n_points; INTEGER(_dim_counts)[1] = 256; INTEGER(_dim_counts)[2] = n_studies; Rf_setAttrib(counts, R_DimSymbol, _dim_counts); UNPROTECT(1); }
    R_xlen_t _n_included_n_reps = tox_count("included_n_reps", (double) n_points * (double) n_studies);
    SEXP included_n_reps = PROTECT(Rf_allocVector(INTSXP, _n_included_n_reps)); _nprot++;
    { SEXP _dim_included_n_reps = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_included_n_reps)[0] = n_points; INTEGER(_dim_included_n_reps)[1] = n_studies; Rf_setAttrib(included_n_reps, R_DimSymbol, _dim_included_n_reps); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf = tox_count("mean_pmf", (double) n_points * 256.0);
    SEXP mean_pmf = PROTECT(Rf_allocVector(REALSXP, _n_mean_pmf)); _nprot++;
    { SEXP _dim_mean_pmf = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_mean_pmf)[0] = n_points; INTEGER(_dim_mean_pmf)[1] = 256; Rf_setAttrib(mean_pmf, R_DimSymbol, _dim_mean_pmf); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf_counts = tox_count("mean_pmf_counts", (double) n_points * 256.0);
    SEXP mean_pmf_counts = PROTECT(Rf_allocVector(INTSXP, _n_mean_pmf_counts)); _nprot++;
    { SEXP _dim_mean_pmf_counts = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_mean_pmf_counts)[0] = n_points; INTEGER(_dim_mean_pmf_counts)[1] = 256; Rf_setAttrib(mean_pmf_counts, R_DimSymbol, _dim_mean_pmf_counts); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf_included_n_reps = tox_count("mean_pmf_included_n_reps", (double) n_points);
    SEXP mean_pmf_included_n_reps = PROTECT(Rf_allocVector(INTSXP, _n_mean_pmf_included_n_reps)); _nprot++;
    R_xlen_t _n_js_divergences = tox_count("js_divergences", (double) n_points * (double) n_studies);
    SEXP js_divergences = PROTECT(Rf_allocVector(REALSXP, _n_js_divergences)); _nprot++;
    { SEXP _dim_js_divergences = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_js_divergences)[0] = n_points; INTEGER(_dim_js_divergences)[1] = n_studies; Rf_setAttrib(js_divergences, R_DimSymbol, _dim_js_divergences); UNPROTECT(1); }
    R_xlen_t _n_weights = tox_count("weights", (double) n_points * (double) n_studies);
    SEXP weights = PROTECT(Rf_allocVector(REALSXP, _n_weights)); _nprot++;
    { SEXP _dim_weights = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_weights)[0] = n_points; INTEGER(_dim_weights)[1] = n_studies; Rf_setAttrib(weights, R_DimSymbol, _dim_weights); UNPROTECT(1); }
    R_xlen_t _n_global_js_divergence = tox_count("global_js_divergence", (double) n_studies);
    SEXP global_js_divergence = PROTECT(Rf_allocVector(REALSXP, _n_global_js_divergence)); _nprot++;
    R_xlen_t _n_p_values = tox_count("p_values", (double) n_studies);
    SEXP p_values = PROTECT(Rf_allocVector(REALSXP, _n_p_values)); _nprot++;
    R_xlen_t _n_p_values_observed_consensus = tox_count("p_values_observed_consensus", (double) n_studies);
    SEXP p_values_observed_consensus = PROTECT(Rf_allocVector(REALSXP, _n_p_values_observed_consensus)); _nprot++;
    int ierr = 0;

    run_js_comp_test_c(
        &n_studies,
        &max_n_genes_all_studies,
        &max_n_reps_all_studies,
        &n_points,
        &_v_n_neighbors,
        REAL(gene_means),
        REAL(residuals),
        REAL(x_star),
        INTEGER(neighborhood_indices),
        INTEGER(neighborhood_range),
        INTEGER(n_bins_per_point),
        REAL(shared_residual_range_low),
        REAL(shared_residual_range_high),
        &max_n_bins_per_point,
        _c_occupancy_failed,
        INTEGER(n_pooled_residuals),
        INTEGER(min_bin_occupancy),
        REAL(mean_bin_occupancy),
        INTEGER(max_bin_occupancy),
        INTEGER(sturges_bins),
        INTEGER(fd_bins),
        REAL(pmfs),
        INTEGER(counts),
        INTEGER(included_n_reps),
        REAL(mean_pmf),
        INTEGER(mean_pmf_counts),
        INTEGER(mean_pmf_included_n_reps),
        REAL(js_divergences),
        REAL(weights),
        REAL(global_js_divergence),
        REAL(p_values),
        REAL(p_values_observed_consensus),
        &_v_n_permutations,
        &_v_random_seed,
        &_v_min_residuals_per_bin,
        &_v_m_min,
        &_v_m_max,
        &_v_gamma_occupancy,
        &_v_lower_residual_range_quantile,
        &_v_upper_residual_range_quantile,
        _c_bin_count_mode,
        &ierr
    );

    // convert the outputs back, unless the library reports an error
    SEXP occupancy_failed = R_NilValue;
    if (!tox_failed(ierr)) {
        occupancy_failed = PROTECT(tox_bool_out(_c_occupancy_failed, _n_occupancy_failed)); _nprot++;
    }

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 25)); _nprot++;
    SET_VECTOR_ELT(_out, 0, neighborhood_indices);
    SET_VECTOR_ELT(_out, 1, neighborhood_range);
    SET_VECTOR_ELT(_out, 2, n_bins_per_point);
    SET_VECTOR_ELT(_out, 3, shared_residual_range_low);
    SET_VECTOR_ELT(_out, 4, shared_residual_range_high);
    SET_VECTOR_ELT(_out, 5, Rf_ScalarInteger(max_n_bins_per_point));
    SET_VECTOR_ELT(_out, 6, occupancy_failed);
    SET_VECTOR_ELT(_out, 7, n_pooled_residuals);
    SET_VECTOR_ELT(_out, 8, min_bin_occupancy);
    SET_VECTOR_ELT(_out, 9, mean_bin_occupancy);
    SET_VECTOR_ELT(_out, 10, max_bin_occupancy);
    SET_VECTOR_ELT(_out, 11, sturges_bins);
    SET_VECTOR_ELT(_out, 12, fd_bins);
    SET_VECTOR_ELT(_out, 13, pmfs);
    SET_VECTOR_ELT(_out, 14, counts);
    SET_VECTOR_ELT(_out, 15, included_n_reps);
    SET_VECTOR_ELT(_out, 16, mean_pmf);
    SET_VECTOR_ELT(_out, 17, mean_pmf_counts);
    SET_VECTOR_ELT(_out, 18, mean_pmf_included_n_reps);
    SET_VECTOR_ELT(_out, 19, js_divergences);
    SET_VECTOR_ELT(_out, 20, weights);
    SET_VECTOR_ELT(_out, 21, global_js_divergence);
    SET_VECTOR_ELT(_out, 22, p_values);
    SET_VECTOR_ELT(_out, 23, p_values_observed_consensus);
    SET_VECTOR_ELT(_out, 24, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 25)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("neighborhood_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("neighborhood_range"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("n_bins_per_point"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("shared_residual_range_low"));
    SET_STRING_ELT(_nms, 4, Rf_mkChar("shared_residual_range_high"));
    SET_STRING_ELT(_nms, 5, Rf_mkChar("max_n_bins_per_point"));
    SET_STRING_ELT(_nms, 6, Rf_mkChar("occupancy_failed"));
    SET_STRING_ELT(_nms, 7, Rf_mkChar("n_pooled_residuals"));
    SET_STRING_ELT(_nms, 8, Rf_mkChar("min_bin_occupancy"));
    SET_STRING_ELT(_nms, 9, Rf_mkChar("mean_bin_occupancy"));
    SET_STRING_ELT(_nms, 10, Rf_mkChar("max_bin_occupancy"));
    SET_STRING_ELT(_nms, 11, Rf_mkChar("sturges_bins"));
    SET_STRING_ELT(_nms, 12, Rf_mkChar("fd_bins"));
    SET_STRING_ELT(_nms, 13, Rf_mkChar("pmfs"));
    SET_STRING_ELT(_nms, 14, Rf_mkChar("counts"));
    SET_STRING_ELT(_nms, 15, Rf_mkChar("included_n_reps"));
    SET_STRING_ELT(_nms, 16, Rf_mkChar("mean_pmf"));
    SET_STRING_ELT(_nms, 17, Rf_mkChar("mean_pmf_counts"));
    SET_STRING_ELT(_nms, 18, Rf_mkChar("mean_pmf_included_n_reps"));
    SET_STRING_ELT(_nms, 19, Rf_mkChar("js_divergences"));
    SET_STRING_ELT(_nms, 20, Rf_mkChar("weights"));
    SET_STRING_ELT(_nms, 21, Rf_mkChar("global_js_divergence"));
    SET_STRING_ELT(_nms, 22, Rf_mkChar("p_values"));
    SET_STRING_ELT(_nms, 23, Rf_mkChar("p_values_observed_consensus"));
    SET_STRING_ELT(_nms, 24, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP run_js_comp_test_expert_call(SEXP n_neighbors, SEXP gene_means, SEXP gene_means_perms, SEXP residuals, SEXP x_star, SEXP n_permutations, SEXP random_seed, SEXP min_residuals_per_bin, SEXP m_min, SEXP m_max, SEXP gamma_occupancy, SEXP lower_residual_range_quantile, SEXP upper_residual_range_quantile, SEXP bin_count_mode) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[1];
    int max_n_genes_all_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[0];
    int max_n_reps_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[0];
    int n_points = (int) Rf_length(x_star);

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_neighbors = Rf_asInteger(n_neighbors);
    int _v_n_permutations = Rf_asInteger(n_permutations);
    int _v_random_seed = Rf_asInteger(random_seed);
    int _v_min_residuals_per_bin = Rf_asInteger(min_residuals_per_bin);
    int _v_m_min = Rf_asInteger(m_min);
    int _v_m_max = Rf_asInteger(m_max);
    double _v_gamma_occupancy = Rf_asReal(gamma_occupancy);
    double _v_lower_residual_range_quantile = Rf_asReal(lower_residual_range_quantile);
    double _v_upper_residual_range_quantile = Rf_asReal(upper_residual_range_quantile);

    // convert what Fortran cannot take from R directly
    const int* _c_gene_means_perms = tox_int_in(gene_means_perms, "gene_means_perms");
    char* _c_bin_count_mode = tox_char_in(bin_count_mode, 29, "bin_count_mode");

    // outputs and work space
    R_xlen_t _n_neighborhood_indices = tox_count("neighborhood_indices", (double) _v_n_neighbors * (double) n_points * (double) n_studies);
    SEXP neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_indices)); _nprot++;
    { SEXP _dim_neighborhood_indices = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_neighborhood_indices)[0] = _v_n_neighbors; INTEGER(_dim_neighborhood_indices)[1] = n_points; INTEGER(_dim_neighborhood_indices)[2] = n_studies; Rf_setAttrib(neighborhood_indices, R_DimSymbol, _dim_neighborhood_indices); UNPROTECT(1); }
    R_xlen_t _n_neighborhood_range = tox_count("neighborhood_range", 2.0 * (double) n_points * (double) n_studies);
    SEXP neighborhood_range = PROTECT(Rf_allocVector(INTSXP, _n_neighborhood_range)); _nprot++;
    { SEXP _dim_neighborhood_range = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_neighborhood_range)[0] = 2; INTEGER(_dim_neighborhood_range)[1] = n_points; INTEGER(_dim_neighborhood_range)[2] = n_studies; Rf_setAttrib(neighborhood_range, R_DimSymbol, _dim_neighborhood_range); UNPROTECT(1); }
    R_xlen_t _n_n_bins_per_point = tox_count("n_bins_per_point", (double) n_points);
    SEXP n_bins_per_point = PROTECT(Rf_allocVector(INTSXP, _n_n_bins_per_point)); _nprot++;
    R_xlen_t _n_shared_residual_range_low = tox_count("shared_residual_range_low", (double) n_points);
    SEXP shared_residual_range_low = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_low)); _nprot++;
    R_xlen_t _n_shared_residual_range_high = tox_count("shared_residual_range_high", (double) n_points);
    SEXP shared_residual_range_high = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_high)); _nprot++;
    int max_n_bins_per_point = 0;
    R_xlen_t _n_occupancy_failed = tox_count("occupancy_failed", (double) n_points);
    unsigned char* _c_occupancy_failed = tox_bool_alloc(_n_occupancy_failed);
    R_xlen_t _n_n_pooled_residuals = tox_count("n_pooled_residuals", (double) n_points);
    SEXP n_pooled_residuals = PROTECT(Rf_allocVector(INTSXP, _n_n_pooled_residuals)); _nprot++;
    R_xlen_t _n_min_bin_occupancy = tox_count("min_bin_occupancy", (double) n_points);
    SEXP min_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_min_bin_occupancy)); _nprot++;
    R_xlen_t _n_mean_bin_occupancy = tox_count("mean_bin_occupancy", (double) n_points);
    SEXP mean_bin_occupancy = PROTECT(Rf_allocVector(REALSXP, _n_mean_bin_occupancy)); _nprot++;
    R_xlen_t _n_max_bin_occupancy = tox_count("max_bin_occupancy", (double) n_points);
    SEXP max_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_max_bin_occupancy)); _nprot++;
    R_xlen_t _n_sturges_bins = tox_count("sturges_bins", (double) n_points);
    SEXP sturges_bins = PROTECT(Rf_allocVector(INTSXP, _n_sturges_bins)); _nprot++;
    R_xlen_t _n_fd_bins = tox_count("fd_bins", (double) n_points);
    SEXP fd_bins = PROTECT(Rf_allocVector(INTSXP, _n_fd_bins)); _nprot++;
    R_xlen_t _n_pmfs = tox_count("pmfs", (double) n_points * 256.0 * (double) n_studies);
    SEXP pmfs = PROTECT(Rf_allocVector(REALSXP, _n_pmfs)); _nprot++;
    { SEXP _dim_pmfs = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_pmfs)[0] = n_points; INTEGER(_dim_pmfs)[1] = 256; INTEGER(_dim_pmfs)[2] = n_studies; Rf_setAttrib(pmfs, R_DimSymbol, _dim_pmfs); UNPROTECT(1); }
    R_xlen_t _n_counts = tox_count("counts", (double) n_points * 256.0 * (double) n_studies);
    SEXP counts = PROTECT(Rf_allocVector(INTSXP, _n_counts)); _nprot++;
    { SEXP _dim_counts = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_counts)[0] = n_points; INTEGER(_dim_counts)[1] = 256; INTEGER(_dim_counts)[2] = n_studies; Rf_setAttrib(counts, R_DimSymbol, _dim_counts); UNPROTECT(1); }
    R_xlen_t _n_included_n_reps = tox_count("included_n_reps", (double) n_points * (double) n_studies);
    SEXP included_n_reps = PROTECT(Rf_allocVector(INTSXP, _n_included_n_reps)); _nprot++;
    { SEXP _dim_included_n_reps = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_included_n_reps)[0] = n_points; INTEGER(_dim_included_n_reps)[1] = n_studies; Rf_setAttrib(included_n_reps, R_DimSymbol, _dim_included_n_reps); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf = tox_count("mean_pmf", (double) n_points * 256.0);
    SEXP mean_pmf = PROTECT(Rf_allocVector(REALSXP, _n_mean_pmf)); _nprot++;
    { SEXP _dim_mean_pmf = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_mean_pmf)[0] = n_points; INTEGER(_dim_mean_pmf)[1] = 256; Rf_setAttrib(mean_pmf, R_DimSymbol, _dim_mean_pmf); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf_counts = tox_count("mean_pmf_counts", (double) n_points * 256.0);
    SEXP mean_pmf_counts = PROTECT(Rf_allocVector(INTSXP, _n_mean_pmf_counts)); _nprot++;
    { SEXP _dim_mean_pmf_counts = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_mean_pmf_counts)[0] = n_points; INTEGER(_dim_mean_pmf_counts)[1] = 256; Rf_setAttrib(mean_pmf_counts, R_DimSymbol, _dim_mean_pmf_counts); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf_included_n_reps = tox_count("mean_pmf_included_n_reps", (double) n_points);
    SEXP mean_pmf_included_n_reps = PROTECT(Rf_allocVector(INTSXP, _n_mean_pmf_included_n_reps)); _nprot++;
    R_xlen_t _n_js_divergences = tox_count("js_divergences", (double) n_points * (double) n_studies);
    SEXP js_divergences = PROTECT(Rf_allocVector(REALSXP, _n_js_divergences)); _nprot++;
    { SEXP _dim_js_divergences = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_js_divergences)[0] = n_points; INTEGER(_dim_js_divergences)[1] = n_studies; Rf_setAttrib(js_divergences, R_DimSymbol, _dim_js_divergences); UNPROTECT(1); }
    R_xlen_t _n_weights = tox_count("weights", (double) n_points * (double) n_studies);
    SEXP weights = PROTECT(Rf_allocVector(REALSXP, _n_weights)); _nprot++;
    { SEXP _dim_weights = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_weights)[0] = n_points; INTEGER(_dim_weights)[1] = n_studies; Rf_setAttrib(weights, R_DimSymbol, _dim_weights); UNPROTECT(1); }
    R_xlen_t _n_global_js_divergence = tox_count("global_js_divergence", (double) n_studies);
    SEXP global_js_divergence = PROTECT(Rf_allocVector(REALSXP, _n_global_js_divergence)); _nprot++;
    R_xlen_t _n_p_values = tox_count("p_values", (double) n_studies);
    SEXP p_values = PROTECT(Rf_allocVector(REALSXP, _n_p_values)); _nprot++;
    R_xlen_t _n_p_values_observed_consensus = tox_count("p_values_observed_consensus", (double) n_studies);
    SEXP p_values_observed_consensus = PROTECT(Rf_allocVector(REALSXP, _n_p_values_observed_consensus)); _nprot++;
    R_xlen_t _n_tmp_neighborhood_residuals_gathered = tox_count("tmp_neighborhood_residuals_gathered", (double) max_n_reps_all_studies * (double) _v_n_neighbors * (double) n_points);
    double* tmp_neighborhood_residuals_gathered = (double*) R_alloc((size_t) _n_tmp_neighborhood_residuals_gathered, sizeof(double));
    R_xlen_t _n_tmp_permutation_mean_pmf = tox_count("tmp_permutation_mean_pmf", (double) n_points * 256.0);
    double* tmp_permutation_mean_pmf = (double*) R_alloc((size_t) _n_tmp_permutation_mean_pmf, sizeof(double));
    R_xlen_t _n_tmp_permutation_point_pool = tox_count("tmp_permutation_point_pool", 256.0);
    int* tmp_permutation_point_pool = (int*) R_alloc((size_t) _n_tmp_permutation_point_pool, sizeof(int));
    R_xlen_t _n_tmp_permutation_point_draw = tox_count("tmp_permutation_point_draw", 256.0);
    int* tmp_permutation_point_draw = (int*) R_alloc((size_t) _n_tmp_permutation_point_draw, sizeof(int));
    R_xlen_t _n_tmp_pooled_residuals = tox_count("tmp_pooled_residuals", tox_dmax(0.0, (double) max_n_reps_all_studies * (double) _v_n_neighbors * (double) n_studies));
    double* tmp_pooled_residuals = (double*) R_alloc((size_t) _n_tmp_pooled_residuals, sizeof(double));
    R_xlen_t _n_tmp_pooled_residuals_perm = tox_count("tmp_pooled_residuals_perm", tox_dmax(0.0, (double) max_n_reps_all_studies * (double) _v_n_neighbors * (double) n_studies));
    int* tmp_pooled_residuals_perm = (int*) R_alloc((size_t) _n_tmp_pooled_residuals_perm, sizeof(int));
    R_xlen_t _n_tmp_bin_counts_search = tox_count("tmp_bin_counts_search", 256.0);
    int* tmp_bin_counts_search = (int*) R_alloc((size_t) _n_tmp_bin_counts_search, sizeof(int));
    R_xlen_t _n_tmp_residual_to_study_perm = tox_count("tmp_residual_to_study_perm", tox_dmax(0.0, (double) max_n_reps_all_studies * (double) _v_n_neighbors * (double) n_studies));
    int* tmp_residual_to_study_perm = (int*) R_alloc((size_t) _n_tmp_residual_to_study_perm, sizeof(int));
    R_xlen_t _n_tmp_study_block_ends = tox_count("tmp_study_block_ends", (double) n_studies);
    int* tmp_study_block_ends = (int*) R_alloc((size_t) _n_tmp_study_block_ends, sizeof(int));
    R_xlen_t _n_tmp_study_block_sizes = tox_count("tmp_study_block_sizes", (double) n_studies);
    int* tmp_study_block_sizes = (int*) R_alloc((size_t) _n_tmp_study_block_sizes, sizeof(int));
    R_xlen_t _n_tmp_point_n_neighbors = tox_count("tmp_point_n_neighbors", (double) n_studies);
    int* tmp_point_n_neighbors = (int*) R_alloc((size_t) _n_tmp_point_n_neighbors, sizeof(int));
    R_xlen_t _n_tmp_permutation_mean_pmf_counts = tox_count("tmp_permutation_mean_pmf_counts", (double) n_points * 256.0);
    int* tmp_permutation_mean_pmf_counts = (int*) R_alloc((size_t) _n_tmp_permutation_mean_pmf_counts, sizeof(int));
    R_xlen_t _n_tmp_permutation_counts = tox_count("tmp_permutation_counts", (double) n_points * 256.0);
    int* tmp_permutation_counts = (int*) R_alloc((size_t) _n_tmp_permutation_counts, sizeof(int));
    R_xlen_t _n_tmp_permutation_pmfs = tox_count("tmp_permutation_pmfs", (double) n_points * 256.0 * (double) n_studies);
    double* tmp_permutation_pmfs = (double*) R_alloc((size_t) _n_tmp_permutation_pmfs, sizeof(double));
    R_xlen_t _n_tmp_permutation_js_divergences = tox_count("tmp_permutation_js_divergences", (double) n_points * (double) n_studies);
    double* tmp_permutation_js_divergences = (double*) R_alloc((size_t) _n_tmp_permutation_js_divergences, sizeof(double));
    R_xlen_t _n_tmp_permutation_weights = tox_count("tmp_permutation_weights", (double) n_points * (double) n_studies);
    double* tmp_permutation_weights = (double*) R_alloc((size_t) _n_tmp_permutation_weights, sizeof(double));
    R_xlen_t _n_tmp_permutation_global_js_divergence = tox_count("tmp_permutation_global_js_divergence", (double) n_studies);
    double* tmp_permutation_global_js_divergence = (double*) R_alloc((size_t) _n_tmp_permutation_global_js_divergence, sizeof(double));
    int ierr = 0;

    run_js_comp_test_expert_c(
        &n_studies,
        &max_n_genes_all_studies,
        &max_n_reps_all_studies,
        &n_points,
        &_v_n_neighbors,
        REAL(gene_means),
        _c_gene_means_perms,
        REAL(residuals),
        REAL(x_star),
        INTEGER(neighborhood_indices),
        INTEGER(neighborhood_range),
        INTEGER(n_bins_per_point),
        REAL(shared_residual_range_low),
        REAL(shared_residual_range_high),
        &max_n_bins_per_point,
        _c_occupancy_failed,
        INTEGER(n_pooled_residuals),
        INTEGER(min_bin_occupancy),
        REAL(mean_bin_occupancy),
        INTEGER(max_bin_occupancy),
        INTEGER(sturges_bins),
        INTEGER(fd_bins),
        REAL(pmfs),
        INTEGER(counts),
        INTEGER(included_n_reps),
        REAL(mean_pmf),
        INTEGER(mean_pmf_counts),
        INTEGER(mean_pmf_included_n_reps),
        REAL(js_divergences),
        REAL(weights),
        REAL(global_js_divergence),
        REAL(p_values),
        REAL(p_values_observed_consensus),
        tmp_neighborhood_residuals_gathered,
        tmp_permutation_mean_pmf,
        tmp_permutation_point_pool,
        tmp_permutation_point_draw,
        tmp_pooled_residuals,
        tmp_pooled_residuals_perm,
        tmp_bin_counts_search,
        tmp_residual_to_study_perm,
        tmp_study_block_ends,
        tmp_study_block_sizes,
        tmp_point_n_neighbors,
        tmp_permutation_mean_pmf_counts,
        tmp_permutation_counts,
        tmp_permutation_pmfs,
        tmp_permutation_js_divergences,
        tmp_permutation_weights,
        tmp_permutation_global_js_divergence,
        &_v_n_permutations,
        &_v_random_seed,
        &_v_min_residuals_per_bin,
        &_v_m_min,
        &_v_m_max,
        &_v_gamma_occupancy,
        &_v_lower_residual_range_quantile,
        &_v_upper_residual_range_quantile,
        _c_bin_count_mode,
        &ierr
    );

    // convert the outputs back, unless the library reports an error
    SEXP occupancy_failed = R_NilValue;
    if (!tox_failed(ierr)) {
        occupancy_failed = PROTECT(tox_bool_out(_c_occupancy_failed, _n_occupancy_failed)); _nprot++;
    }

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 25)); _nprot++;
    SET_VECTOR_ELT(_out, 0, neighborhood_indices);
    SET_VECTOR_ELT(_out, 1, neighborhood_range);
    SET_VECTOR_ELT(_out, 2, n_bins_per_point);
    SET_VECTOR_ELT(_out, 3, shared_residual_range_low);
    SET_VECTOR_ELT(_out, 4, shared_residual_range_high);
    SET_VECTOR_ELT(_out, 5, Rf_ScalarInteger(max_n_bins_per_point));
    SET_VECTOR_ELT(_out, 6, occupancy_failed);
    SET_VECTOR_ELT(_out, 7, n_pooled_residuals);
    SET_VECTOR_ELT(_out, 8, min_bin_occupancy);
    SET_VECTOR_ELT(_out, 9, mean_bin_occupancy);
    SET_VECTOR_ELT(_out, 10, max_bin_occupancy);
    SET_VECTOR_ELT(_out, 11, sturges_bins);
    SET_VECTOR_ELT(_out, 12, fd_bins);
    SET_VECTOR_ELT(_out, 13, pmfs);
    SET_VECTOR_ELT(_out, 14, counts);
    SET_VECTOR_ELT(_out, 15, included_n_reps);
    SET_VECTOR_ELT(_out, 16, mean_pmf);
    SET_VECTOR_ELT(_out, 17, mean_pmf_counts);
    SET_VECTOR_ELT(_out, 18, mean_pmf_included_n_reps);
    SET_VECTOR_ELT(_out, 19, js_divergences);
    SET_VECTOR_ELT(_out, 20, weights);
    SET_VECTOR_ELT(_out, 21, global_js_divergence);
    SET_VECTOR_ELT(_out, 22, p_values);
    SET_VECTOR_ELT(_out, 23, p_values_observed_consensus);
    SET_VECTOR_ELT(_out, 24, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 25)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("neighborhood_indices"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("neighborhood_range"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("n_bins_per_point"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("shared_residual_range_low"));
    SET_STRING_ELT(_nms, 4, Rf_mkChar("shared_residual_range_high"));
    SET_STRING_ELT(_nms, 5, Rf_mkChar("max_n_bins_per_point"));
    SET_STRING_ELT(_nms, 6, Rf_mkChar("occupancy_failed"));
    SET_STRING_ELT(_nms, 7, Rf_mkChar("n_pooled_residuals"));
    SET_STRING_ELT(_nms, 8, Rf_mkChar("min_bin_occupancy"));
    SET_STRING_ELT(_nms, 9, Rf_mkChar("mean_bin_occupancy"));
    SET_STRING_ELT(_nms, 10, Rf_mkChar("max_bin_occupancy"));
    SET_STRING_ELT(_nms, 11, Rf_mkChar("sturges_bins"));
    SET_STRING_ELT(_nms, 12, Rf_mkChar("fd_bins"));
    SET_STRING_ELT(_nms, 13, Rf_mkChar("pmfs"));
    SET_STRING_ELT(_nms, 14, Rf_mkChar("counts"));
    SET_STRING_ELT(_nms, 15, Rf_mkChar("included_n_reps"));
    SET_STRING_ELT(_nms, 16, Rf_mkChar("mean_pmf"));
    SET_STRING_ELT(_nms, 17, Rf_mkChar("mean_pmf_counts"));
    SET_STRING_ELT(_nms, 18, Rf_mkChar("mean_pmf_included_n_reps"));
    SET_STRING_ELT(_nms, 19, Rf_mkChar("js_divergences"));
    SET_STRING_ELT(_nms, 20, Rf_mkChar("weights"));
    SET_STRING_ELT(_nms, 21, Rf_mkChar("global_js_divergence"));
    SET_STRING_ELT(_nms, 22, Rf_mkChar("p_values"));
    SET_STRING_ELT(_nms, 23, Rf_mkChar("p_values_observed_consensus"));
    SET_STRING_ELT(_nms, 24, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP run_js_comp_test_adaptive_call(SEXP gene_means, SEXP residuals, SEXP pooled_neighborhood_range, SEXP n_permutations, SEXP random_seed, SEXP min_residuals_per_bin, SEXP m_min, SEXP m_max, SEXP gamma_occupancy, SEXP lower_residual_range_quantile, SEXP upper_residual_range_quantile, SEXP bin_count_mode) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[1];
    int max_n_genes_all_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[0];
    int max_n_reps_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[0];
    int n_points = INTEGER(Rf_getAttrib(pooled_neighborhood_range, R_DimSymbol))[1];

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_permutations = Rf_asInteger(n_permutations);
    int _v_random_seed = Rf_asInteger(random_seed);
    int _v_min_residuals_per_bin = Rf_asInteger(min_residuals_per_bin);
    int _v_m_min = Rf_asInteger(m_min);
    int _v_m_max = Rf_asInteger(m_max);
    double _v_gamma_occupancy = Rf_asReal(gamma_occupancy);
    double _v_lower_residual_range_quantile = Rf_asReal(lower_residual_range_quantile);
    double _v_upper_residual_range_quantile = Rf_asReal(upper_residual_range_quantile);

    // convert what Fortran cannot take from R directly
    const int* _c_pooled_neighborhood_range = tox_int_in(pooled_neighborhood_range, "pooled_neighborhood_range");
    char* _c_bin_count_mode = tox_char_in(bin_count_mode, 29, "bin_count_mode");

    // outputs and work space
    R_xlen_t _n_n_neighbors_per_point = tox_count("n_neighbors_per_point", (double) n_studies * (double) n_points);
    SEXP n_neighbors_per_point = PROTECT(Rf_allocVector(INTSXP, _n_n_neighbors_per_point)); _nprot++;
    { SEXP _dim_n_neighbors_per_point = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_n_neighbors_per_point)[0] = n_studies; INTEGER(_dim_n_neighbors_per_point)[1] = n_points; Rf_setAttrib(n_neighbors_per_point, R_DimSymbol, _dim_n_neighbors_per_point); UNPROTECT(1); }
    R_xlen_t _n_n_bins_per_point = tox_count("n_bins_per_point", (double) n_points);
    SEXP n_bins_per_point = PROTECT(Rf_allocVector(INTSXP, _n_n_bins_per_point)); _nprot++;
    R_xlen_t _n_shared_residual_range_low = tox_count("shared_residual_range_low", (double) n_points);
    SEXP shared_residual_range_low = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_low)); _nprot++;
    R_xlen_t _n_shared_residual_range_high = tox_count("shared_residual_range_high", (double) n_points);
    SEXP shared_residual_range_high = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_high)); _nprot++;
    int max_n_bins_per_point = 0;
    R_xlen_t _n_occupancy_failed = tox_count("occupancy_failed", (double) n_points);
    unsigned char* _c_occupancy_failed = tox_bool_alloc(_n_occupancy_failed);
    R_xlen_t _n_n_pooled_residuals = tox_count("n_pooled_residuals", (double) n_points);
    SEXP n_pooled_residuals = PROTECT(Rf_allocVector(INTSXP, _n_n_pooled_residuals)); _nprot++;
    R_xlen_t _n_min_bin_occupancy = tox_count("min_bin_occupancy", (double) n_points);
    SEXP min_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_min_bin_occupancy)); _nprot++;
    R_xlen_t _n_mean_bin_occupancy = tox_count("mean_bin_occupancy", (double) n_points);
    SEXP mean_bin_occupancy = PROTECT(Rf_allocVector(REALSXP, _n_mean_bin_occupancy)); _nprot++;
    R_xlen_t _n_max_bin_occupancy = tox_count("max_bin_occupancy", (double) n_points);
    SEXP max_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_max_bin_occupancy)); _nprot++;
    R_xlen_t _n_sturges_bins = tox_count("sturges_bins", (double) n_points);
    SEXP sturges_bins = PROTECT(Rf_allocVector(INTSXP, _n_sturges_bins)); _nprot++;
    R_xlen_t _n_fd_bins = tox_count("fd_bins", (double) n_points);
    SEXP fd_bins = PROTECT(Rf_allocVector(INTSXP, _n_fd_bins)); _nprot++;
    R_xlen_t _n_pmfs = tox_count("pmfs", (double) n_points * 256.0 * (double) n_studies);
    SEXP pmfs = PROTECT(Rf_allocVector(REALSXP, _n_pmfs)); _nprot++;
    { SEXP _dim_pmfs = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_pmfs)[0] = n_points; INTEGER(_dim_pmfs)[1] = 256; INTEGER(_dim_pmfs)[2] = n_studies; Rf_setAttrib(pmfs, R_DimSymbol, _dim_pmfs); UNPROTECT(1); }
    R_xlen_t _n_counts = tox_count("counts", (double) n_points * 256.0 * (double) n_studies);
    SEXP counts = PROTECT(Rf_allocVector(INTSXP, _n_counts)); _nprot++;
    { SEXP _dim_counts = PROTECT(Rf_allocVector(INTSXP, 3)); INTEGER(_dim_counts)[0] = n_points; INTEGER(_dim_counts)[1] = 256; INTEGER(_dim_counts)[2] = n_studies; Rf_setAttrib(counts, R_DimSymbol, _dim_counts); UNPROTECT(1); }
    R_xlen_t _n_included_n_reps = tox_count("included_n_reps", (double) n_points * (double) n_studies);
    SEXP included_n_reps = PROTECT(Rf_allocVector(INTSXP, _n_included_n_reps)); _nprot++;
    { SEXP _dim_included_n_reps = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_included_n_reps)[0] = n_points; INTEGER(_dim_included_n_reps)[1] = n_studies; Rf_setAttrib(included_n_reps, R_DimSymbol, _dim_included_n_reps); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf = tox_count("mean_pmf", (double) n_points * 256.0);
    SEXP mean_pmf = PROTECT(Rf_allocVector(REALSXP, _n_mean_pmf)); _nprot++;
    { SEXP _dim_mean_pmf = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_mean_pmf)[0] = n_points; INTEGER(_dim_mean_pmf)[1] = 256; Rf_setAttrib(mean_pmf, R_DimSymbol, _dim_mean_pmf); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf_counts = tox_count("mean_pmf_counts", (double) n_points * 256.0);
    SEXP mean_pmf_counts = PROTECT(Rf_allocVector(INTSXP, _n_mean_pmf_counts)); _nprot++;
    { SEXP _dim_mean_pmf_counts = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_mean_pmf_counts)[0] = n_points; INTEGER(_dim_mean_pmf_counts)[1] = 256; Rf_setAttrib(mean_pmf_counts, R_DimSymbol, _dim_mean_pmf_counts); UNPROTECT(1); }
    R_xlen_t _n_mean_pmf_included_n_reps = tox_count("mean_pmf_included_n_reps", (double) n_points);
    SEXP mean_pmf_included_n_reps = PROTECT(Rf_allocVector(INTSXP, _n_mean_pmf_included_n_reps)); _nprot++;
    R_xlen_t _n_js_divergences = tox_count("js_divergences", (double) n_points * (double) n_studies);
    SEXP js_divergences = PROTECT(Rf_allocVector(REALSXP, _n_js_divergences)); _nprot++;
    { SEXP _dim_js_divergences = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_js_divergences)[0] = n_points; INTEGER(_dim_js_divergences)[1] = n_studies; Rf_setAttrib(js_divergences, R_DimSymbol, _dim_js_divergences); UNPROTECT(1); }
    R_xlen_t _n_weights = tox_count("weights", (double) n_points * (double) n_studies);
    SEXP weights = PROTECT(Rf_allocVector(REALSXP, _n_weights)); _nprot++;
    { SEXP _dim_weights = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_weights)[0] = n_points; INTEGER(_dim_weights)[1] = n_studies; Rf_setAttrib(weights, R_DimSymbol, _dim_weights); UNPROTECT(1); }
    R_xlen_t _n_global_js_divergence = tox_count("global_js_divergence", (double) n_studies);
    SEXP global_js_divergence = PROTECT(Rf_allocVector(REALSXP, _n_global_js_divergence)); _nprot++;
    R_xlen_t _n_p_values = tox_count("p_values", (double) n_studies);
    SEXP p_values = PROTECT(Rf_allocVector(REALSXP, _n_p_values)); _nprot++;
    R_xlen_t _n_p_values_observed_consensus = tox_count("p_values_observed_consensus", (double) n_studies);
    SEXP p_values_observed_consensus = PROTECT(Rf_allocVector(REALSXP, _n_p_values_observed_consensus)); _nprot++;
    int ierr = 0;

    run_js_comp_test_adaptive_c(
        &n_studies,
        &max_n_genes_all_studies,
        &max_n_reps_all_studies,
        &n_points,
        REAL(gene_means),
        REAL(residuals),
        _c_pooled_neighborhood_range,
        INTEGER(n_neighbors_per_point),
        INTEGER(n_bins_per_point),
        REAL(shared_residual_range_low),
        REAL(shared_residual_range_high),
        &max_n_bins_per_point,
        _c_occupancy_failed,
        INTEGER(n_pooled_residuals),
        INTEGER(min_bin_occupancy),
        REAL(mean_bin_occupancy),
        INTEGER(max_bin_occupancy),
        INTEGER(sturges_bins),
        INTEGER(fd_bins),
        REAL(pmfs),
        INTEGER(counts),
        INTEGER(included_n_reps),
        REAL(mean_pmf),
        INTEGER(mean_pmf_counts),
        INTEGER(mean_pmf_included_n_reps),
        REAL(js_divergences),
        REAL(weights),
        REAL(global_js_divergence),
        REAL(p_values),
        REAL(p_values_observed_consensus),
        &_v_n_permutations,
        &_v_random_seed,
        &_v_min_residuals_per_bin,
        &_v_m_min,
        &_v_m_max,
        &_v_gamma_occupancy,
        &_v_lower_residual_range_quantile,
        &_v_upper_residual_range_quantile,
        _c_bin_count_mode,
        &ierr
    );

    // convert the outputs back, unless the library reports an error
    SEXP occupancy_failed = R_NilValue;
    if (!tox_failed(ierr)) {
        occupancy_failed = PROTECT(tox_bool_out(_c_occupancy_failed, _n_occupancy_failed)); _nprot++;
    }

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 24)); _nprot++;
    SET_VECTOR_ELT(_out, 0, n_neighbors_per_point);
    SET_VECTOR_ELT(_out, 1, n_bins_per_point);
    SET_VECTOR_ELT(_out, 2, shared_residual_range_low);
    SET_VECTOR_ELT(_out, 3, shared_residual_range_high);
    SET_VECTOR_ELT(_out, 4, Rf_ScalarInteger(max_n_bins_per_point));
    SET_VECTOR_ELT(_out, 5, occupancy_failed);
    SET_VECTOR_ELT(_out, 6, n_pooled_residuals);
    SET_VECTOR_ELT(_out, 7, min_bin_occupancy);
    SET_VECTOR_ELT(_out, 8, mean_bin_occupancy);
    SET_VECTOR_ELT(_out, 9, max_bin_occupancy);
    SET_VECTOR_ELT(_out, 10, sturges_bins);
    SET_VECTOR_ELT(_out, 11, fd_bins);
    SET_VECTOR_ELT(_out, 12, pmfs);
    SET_VECTOR_ELT(_out, 13, counts);
    SET_VECTOR_ELT(_out, 14, included_n_reps);
    SET_VECTOR_ELT(_out, 15, mean_pmf);
    SET_VECTOR_ELT(_out, 16, mean_pmf_counts);
    SET_VECTOR_ELT(_out, 17, mean_pmf_included_n_reps);
    SET_VECTOR_ELT(_out, 18, js_divergences);
    SET_VECTOR_ELT(_out, 19, weights);
    SET_VECTOR_ELT(_out, 20, global_js_divergence);
    SET_VECTOR_ELT(_out, 21, p_values);
    SET_VECTOR_ELT(_out, 22, p_values_observed_consensus);
    SET_VECTOR_ELT(_out, 23, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 24)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("n_neighbors_per_point"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("n_bins_per_point"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("shared_residual_range_low"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("shared_residual_range_high"));
    SET_STRING_ELT(_nms, 4, Rf_mkChar("max_n_bins_per_point"));
    SET_STRING_ELT(_nms, 5, Rf_mkChar("occupancy_failed"));
    SET_STRING_ELT(_nms, 6, Rf_mkChar("n_pooled_residuals"));
    SET_STRING_ELT(_nms, 7, Rf_mkChar("min_bin_occupancy"));
    SET_STRING_ELT(_nms, 8, Rf_mkChar("mean_bin_occupancy"));
    SET_STRING_ELT(_nms, 9, Rf_mkChar("max_bin_occupancy"));
    SET_STRING_ELT(_nms, 10, Rf_mkChar("sturges_bins"));
    SET_STRING_ELT(_nms, 11, Rf_mkChar("fd_bins"));
    SET_STRING_ELT(_nms, 12, Rf_mkChar("pmfs"));
    SET_STRING_ELT(_nms, 13, Rf_mkChar("counts"));
    SET_STRING_ELT(_nms, 14, Rf_mkChar("included_n_reps"));
    SET_STRING_ELT(_nms, 15, Rf_mkChar("mean_pmf"));
    SET_STRING_ELT(_nms, 16, Rf_mkChar("mean_pmf_counts"));
    SET_STRING_ELT(_nms, 17, Rf_mkChar("mean_pmf_included_n_reps"));
    SET_STRING_ELT(_nms, 18, Rf_mkChar("js_divergences"));
    SET_STRING_ELT(_nms, 19, Rf_mkChar("weights"));
    SET_STRING_ELT(_nms, 20, Rf_mkChar("global_js_divergence"));
    SET_STRING_ELT(_nms, 21, Rf_mkChar("p_values"));
    SET_STRING_ELT(_nms, 22, Rf_mkChar("p_values_observed_consensus"));
    SET_STRING_ELT(_nms, 23, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

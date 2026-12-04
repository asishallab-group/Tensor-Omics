// Generated. Do not edit.
#if !defined(NO_R_BINDING) && !defined(NO_C_BINDING)
#include <R.h>
#include <Rinternals.h>
#include "tox_marshal.h"
// tox_marshal.h 25dda4e16d30637c -- its hash, so that fpm, which only hashes this file, recompiles it when the header changes

// the Fortran C-ABI symbols this module calls
void calc_adaptive_js_comp_test_bounds_c(const int*, const int*, int*, int*);
void generate_adaptive_js_comp_test_candidates_c(const int*, const int*, int*, int*, int*);
void run_js_comp_test_adaptive_parameter_search_c(const int*, const int*, const int*, const double*, const double*, const int*, const char*, const int*, int*, int*, int*, int*, int*, double*, double*, double*, unsigned char*, int*, int*, int*, int*, int*, double*, double*, double*, double*, double*, double*, double*, double*, double*, int*, unsigned char*, int*, int*, double*, int*, int*, int*, double*, double*, int*, int*, int*, int*, const int*, const double*, const double*, const char*, const double*, const double*, const double*, const int*, const int*, const int*, const double*, const double*, const double*, const double*, const int*, const double*, const double*, const int*, const int*, const char*, const double*, const char*, int*);

SEXP calc_adaptive_js_comp_test_bounds_call(SEXP max_n_genes_all_studies, SEXP n_studies) {
    int _nprot = 0;
    // scalar inputs, pulled from their length-1 vectors
    int _v_max_n_genes_all_studies = Rf_asInteger(max_n_genes_all_studies);
    int _v_n_studies = Rf_asInteger(n_studies);

    // outputs and work space
    int max_n_points_candidate = 0;
    int ierr = 0;

    calc_adaptive_js_comp_test_bounds_c(
        &_v_max_n_genes_all_studies,
        &_v_n_studies,
        &max_n_points_candidate,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 2)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(max_n_points_candidate));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 2)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("max_n_points_candidate"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP generate_adaptive_js_comp_test_candidates_call(SEXP max_n_genes_all_studies, SEXP n_studies) {
    int _nprot = 0;
    // scalar inputs, pulled from their length-1 vectors
    int _v_max_n_genes_all_studies = Rf_asInteger(max_n_genes_all_studies);
    int _v_n_studies = Rf_asInteger(n_studies);

    // outputs and work space
    R_xlen_t _n_candidates_k_start_k_step_k_max = tox_count("candidates_k_start_k_step_k_max", 3.0 * 16.0);
    SEXP candidates_k_start_k_step_k_max = PROTECT(Rf_allocVector(INTSXP, _n_candidates_k_start_k_step_k_max)); _nprot++;
    { SEXP _dim_candidates_k_start_k_step_k_max = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_candidates_k_start_k_step_k_max)[0] = 3; INTEGER(_dim_candidates_k_start_k_step_k_max)[1] = 16; Rf_setAttrib(candidates_k_start_k_step_k_max, R_DimSymbol, _dim_candidates_k_start_k_step_k_max); UNPROTECT(1); }
    int n_candidates = 0;
    int ierr = 0;

    generate_adaptive_js_comp_test_candidates_c(
        &_v_max_n_genes_all_studies,
        &_v_n_studies,
        INTEGER(candidates_k_start_k_step_k_max),
        &n_candidates,
        &ierr
    );

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 3)); _nprot++;
    SET_VECTOR_ELT(_out, 0, candidates_k_start_k_step_k_max);
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(n_candidates));
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 3)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("candidates_k_start_k_step_k_max"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("n_candidates"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

SEXP run_js_comp_test_adaptive_parameter_search_call(SEXP gene_means, SEXP residuals, SEXP n_bootstraps, SEXP join_method, SEXP max_n_points_candidate, SEXP min_residuals_per_bin, SEXP min_neighbor_overlap, SEXP succeeding_ci_overlap, SEXP plateau_mode, SEXP delta_median_threshold, SEXP delta_max_threshold, SEXP delta_epsilon, SEXP delta_min_consecutive_transitions, SEXP m_min, SEXP m_max, SEXP gamma_occupancy, SEXP lower_residual_range_quantile, SEXP upper_residual_range_quantile, SEXP two_sided_bootstrapping_significance_level, SEXP random_seed, SEXP tau, SEXP mad_distance_factor, SEXP max_pooled_residuals, SEXP min_study_neighbors, SEXP bin_count_mode, SEXP delta_abs_tolerance, SEXP divergence_mode) {
    int _nprot = 0;
    // derived from the inputs, not asked of the caller
    int n_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[1];
    int max_n_genes_all_studies = INTEGER(Rf_getAttrib(gene_means, R_DimSymbol))[0];
    int max_n_reps_all_studies = INTEGER(Rf_getAttrib(residuals, R_DimSymbol))[0];

    // scalar inputs, pulled from their length-1 vectors
    int _v_n_bootstraps = Rf_asInteger(n_bootstraps);
    int _v_max_n_points_candidate = Rf_asInteger(max_n_points_candidate);
    int _v_min_residuals_per_bin = Rf_asInteger(min_residuals_per_bin);
    double _v_min_neighbor_overlap = Rf_asReal(min_neighbor_overlap);
    double _v_succeeding_ci_overlap = Rf_asReal(succeeding_ci_overlap);
    double _v_delta_median_threshold = Rf_asReal(delta_median_threshold);
    double _v_delta_max_threshold = Rf_asReal(delta_max_threshold);
    double _v_delta_epsilon = Rf_asReal(delta_epsilon);
    int _v_delta_min_consecutive_transitions = Rf_asInteger(delta_min_consecutive_transitions);
    int _v_m_min = Rf_asInteger(m_min);
    int _v_m_max = Rf_asInteger(m_max);
    double _v_gamma_occupancy = Rf_asReal(gamma_occupancy);
    double _v_lower_residual_range_quantile = Rf_asReal(lower_residual_range_quantile);
    double _v_upper_residual_range_quantile = Rf_asReal(upper_residual_range_quantile);
    double _v_two_sided_bootstrapping_significance_level = Rf_asReal(two_sided_bootstrapping_significance_level);
    int _v_random_seed = Rf_asInteger(random_seed);
    double _v_tau = Rf_asReal(tau);
    double _v_mad_distance_factor = Rf_asReal(mad_distance_factor);
    int _v_max_pooled_residuals = Rf_asInteger(max_pooled_residuals);
    int _v_min_study_neighbors = Rf_asInteger(min_study_neighbors);
    double _v_delta_abs_tolerance = Rf_asReal(delta_abs_tolerance);

    // convert what Fortran cannot take from R directly
    char* _c_join_method = tox_char_in(join_method, 11, "join_method");
    char* _c_plateau_mode = tox_char_in(plateau_mode, 19, "plateau_mode");
    char* _c_bin_count_mode = tox_char_in(bin_count_mode, 29, "bin_count_mode");
    char* _c_divergence_mode = tox_char_in(divergence_mode, 22, "divergence_mode");

    // outputs and work space
    int k_start = 0;
    int k_step = 0;
    int k_max = 0;
    int n_points = 0;
    R_xlen_t _n_n_bins_per_point = tox_count("n_bins_per_point", (double) _v_max_n_points_candidate);
    SEXP n_bins_per_point = PROTECT(Rf_allocVector(INTSXP, _n_n_bins_per_point)); _nprot++;
    R_xlen_t _n_shared_residual_range_low = tox_count("shared_residual_range_low", (double) _v_max_n_points_candidate);
    SEXP shared_residual_range_low = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_low)); _nprot++;
    R_xlen_t _n_shared_residual_range_high = tox_count("shared_residual_range_high", (double) _v_max_n_points_candidate);
    SEXP shared_residual_range_high = PROTECT(Rf_allocVector(REALSXP, _n_shared_residual_range_high)); _nprot++;
    R_xlen_t _n_best_candidate_confidence_interval = tox_count("best_candidate_confidence_interval", 2.0 * (double) n_studies);
    SEXP best_candidate_confidence_interval = PROTECT(Rf_allocVector(REALSXP, _n_best_candidate_confidence_interval)); _nprot++;
    { SEXP _dim_best_candidate_confidence_interval = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_best_candidate_confidence_interval)[0] = 2; INTEGER(_dim_best_candidate_confidence_interval)[1] = n_studies; Rf_setAttrib(best_candidate_confidence_interval, R_DimSymbol, _dim_best_candidate_confidence_interval); UNPROTECT(1); }
    unsigned char plateau_established = 0;
    int n_admissible_evaluated = 0;
    R_xlen_t _n_trace_k_start = tox_count("trace_k_start", 16.0);
    SEXP trace_k_start = PROTECT(Rf_allocVector(INTSXP, _n_trace_k_start)); _nprot++;
    R_xlen_t _n_trace_k_step = tox_count("trace_k_step", 16.0);
    SEXP trace_k_step = PROTECT(Rf_allocVector(INTSXP, _n_trace_k_step)); _nprot++;
    R_xlen_t _n_trace_k_max = tox_count("trace_k_max", 16.0);
    SEXP trace_k_max = PROTECT(Rf_allocVector(INTSXP, _n_trace_k_max)); _nprot++;
    R_xlen_t _n_trace_n_points = tox_count("trace_n_points", 16.0);
    SEXP trace_n_points = PROTECT(Rf_allocVector(INTSXP, _n_trace_n_points)); _nprot++;
    R_xlen_t _n_trace_global_js_divergence = tox_count("trace_global_js_divergence", (double) n_studies * 16.0);
    SEXP trace_global_js_divergence = PROTECT(Rf_allocVector(REALSXP, _n_trace_global_js_divergence)); _nprot++;
    { SEXP _dim_trace_global_js_divergence = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_global_js_divergence)[0] = n_studies; INTEGER(_dim_trace_global_js_divergence)[1] = 16; Rf_setAttrib(trace_global_js_divergence, R_DimSymbol, _dim_trace_global_js_divergence); UNPROTECT(1); }
    R_xlen_t _n_trace_ci_lower = tox_count("trace_ci_lower", (double) n_studies * 16.0);
    SEXP trace_ci_lower = PROTECT(Rf_allocVector(REALSXP, _n_trace_ci_lower)); _nprot++;
    { SEXP _dim_trace_ci_lower = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_ci_lower)[0] = n_studies; INTEGER(_dim_trace_ci_lower)[1] = 16; Rf_setAttrib(trace_ci_lower, R_DimSymbol, _dim_trace_ci_lower); UNPROTECT(1); }
    R_xlen_t _n_trace_ci_upper = tox_count("trace_ci_upper", (double) n_studies * 16.0);
    SEXP trace_ci_upper = PROTECT(Rf_allocVector(REALSXP, _n_trace_ci_upper)); _nprot++;
    { SEXP _dim_trace_ci_upper = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_ci_upper)[0] = n_studies; INTEGER(_dim_trace_ci_upper)[1] = 16; Rf_setAttrib(trace_ci_upper, R_DimSymbol, _dim_trace_ci_upper); UNPROTECT(1); }
    R_xlen_t _n_trace_ci_width = tox_count("trace_ci_width", (double) n_studies * 16.0);
    SEXP trace_ci_width = PROTECT(Rf_allocVector(REALSXP, _n_trace_ci_width)); _nprot++;
    { SEXP _dim_trace_ci_width = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_ci_width)[0] = n_studies; INTEGER(_dim_trace_ci_width)[1] = 16; Rf_setAttrib(trace_ci_width, R_DimSymbol, _dim_trace_ci_width); UNPROTECT(1); }
    R_xlen_t _n_trace_ci_width_relative = tox_count("trace_ci_width_relative", (double) n_studies * 16.0);
    SEXP trace_ci_width_relative = PROTECT(Rf_allocVector(REALSXP, _n_trace_ci_width_relative)); _nprot++;
    { SEXP _dim_trace_ci_width_relative = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_ci_width_relative)[0] = n_studies; INTEGER(_dim_trace_ci_width_relative)[1] = 16; Rf_setAttrib(trace_ci_width_relative, R_DimSymbol, _dim_trace_ci_width_relative); UNPROTECT(1); }
    R_xlen_t _n_trace_ci_overlap = tox_count("trace_ci_overlap", (double) n_studies * 16.0);
    SEXP trace_ci_overlap = PROTECT(Rf_allocVector(REALSXP, _n_trace_ci_overlap)); _nprot++;
    { SEXP _dim_trace_ci_overlap = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_ci_overlap)[0] = n_studies; INTEGER(_dim_trace_ci_overlap)[1] = 16; Rf_setAttrib(trace_ci_overlap, R_DimSymbol, _dim_trace_ci_overlap); UNPROTECT(1); }
    R_xlen_t _n_trace_delta = tox_count("trace_delta", (double) n_studies * 16.0);
    SEXP trace_delta = PROTECT(Rf_allocVector(REALSXP, _n_trace_delta)); _nprot++;
    { SEXP _dim_trace_delta = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_delta)[0] = n_studies; INTEGER(_dim_trace_delta)[1] = 16; Rf_setAttrib(trace_delta, R_DimSymbol, _dim_trace_delta); UNPROTECT(1); }
    R_xlen_t _n_trace_delta_median = tox_count("trace_delta_median", 16.0);
    SEXP trace_delta_median = PROTECT(Rf_allocVector(REALSXP, _n_trace_delta_median)); _nprot++;
    R_xlen_t _n_trace_delta_max = tox_count("trace_delta_max", 16.0);
    SEXP trace_delta_max = PROTECT(Rf_allocVector(REALSXP, _n_trace_delta_max)); _nprot++;
    R_xlen_t _n_trace_selected_n_bins = tox_count("trace_selected_n_bins", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_selected_n_bins = PROTECT(Rf_allocVector(INTSXP, _n_trace_selected_n_bins)); _nprot++;
    { SEXP _dim_trace_selected_n_bins = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_selected_n_bins)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_selected_n_bins)[1] = 16; Rf_setAttrib(trace_selected_n_bins, R_DimSymbol, _dim_trace_selected_n_bins); UNPROTECT(1); }
    R_xlen_t _n_trace_occupancy_failed = tox_count("trace_occupancy_failed", (double) _v_max_n_points_candidate * 16.0);
    unsigned char* _c_trace_occupancy_failed = tox_bool_alloc(_n_trace_occupancy_failed);
    R_xlen_t _n_trace_n_pooled_residuals = tox_count("trace_n_pooled_residuals", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_n_pooled_residuals = PROTECT(Rf_allocVector(INTSXP, _n_trace_n_pooled_residuals)); _nprot++;
    { SEXP _dim_trace_n_pooled_residuals = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_n_pooled_residuals)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_n_pooled_residuals)[1] = 16; Rf_setAttrib(trace_n_pooled_residuals, R_DimSymbol, _dim_trace_n_pooled_residuals); UNPROTECT(1); }
    R_xlen_t _n_trace_min_bin_occupancy = tox_count("trace_min_bin_occupancy", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_min_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_trace_min_bin_occupancy)); _nprot++;
    { SEXP _dim_trace_min_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_min_bin_occupancy)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_min_bin_occupancy)[1] = 16; Rf_setAttrib(trace_min_bin_occupancy, R_DimSymbol, _dim_trace_min_bin_occupancy); UNPROTECT(1); }
    R_xlen_t _n_trace_mean_bin_occupancy = tox_count("trace_mean_bin_occupancy", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_mean_bin_occupancy = PROTECT(Rf_allocVector(REALSXP, _n_trace_mean_bin_occupancy)); _nprot++;
    { SEXP _dim_trace_mean_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_mean_bin_occupancy)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_mean_bin_occupancy)[1] = 16; Rf_setAttrib(trace_mean_bin_occupancy, R_DimSymbol, _dim_trace_mean_bin_occupancy); UNPROTECT(1); }
    R_xlen_t _n_trace_max_bin_occupancy = tox_count("trace_max_bin_occupancy", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_max_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, _n_trace_max_bin_occupancy)); _nprot++;
    { SEXP _dim_trace_max_bin_occupancy = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_max_bin_occupancy)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_max_bin_occupancy)[1] = 16; Rf_setAttrib(trace_max_bin_occupancy, R_DimSymbol, _dim_trace_max_bin_occupancy); UNPROTECT(1); }
    R_xlen_t _n_trace_sturges_bins = tox_count("trace_sturges_bins", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_sturges_bins = PROTECT(Rf_allocVector(INTSXP, _n_trace_sturges_bins)); _nprot++;
    { SEXP _dim_trace_sturges_bins = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_sturges_bins)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_sturges_bins)[1] = 16; Rf_setAttrib(trace_sturges_bins, R_DimSymbol, _dim_trace_sturges_bins); UNPROTECT(1); }
    R_xlen_t _n_trace_fd_bins = tox_count("trace_fd_bins", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_fd_bins = PROTECT(Rf_allocVector(INTSXP, _n_trace_fd_bins)); _nprot++;
    { SEXP _dim_trace_fd_bins = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_fd_bins)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_fd_bins)[1] = 16; Rf_setAttrib(trace_fd_bins, R_DimSymbol, _dim_trace_fd_bins); UNPROTECT(1); }
    R_xlen_t _n_trace_shared_residual_range_low = tox_count("trace_shared_residual_range_low", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_shared_residual_range_low = PROTECT(Rf_allocVector(REALSXP, _n_trace_shared_residual_range_low)); _nprot++;
    { SEXP _dim_trace_shared_residual_range_low = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_shared_residual_range_low)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_shared_residual_range_low)[1] = 16; Rf_setAttrib(trace_shared_residual_range_low, R_DimSymbol, _dim_trace_shared_residual_range_low); UNPROTECT(1); }
    R_xlen_t _n_trace_shared_residual_range_high = tox_count("trace_shared_residual_range_high", (double) _v_max_n_points_candidate * 16.0);
    SEXP trace_shared_residual_range_high = PROTECT(Rf_allocVector(REALSXP, _n_trace_shared_residual_range_high)); _nprot++;
    { SEXP _dim_trace_shared_residual_range_high = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_shared_residual_range_high)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_shared_residual_range_high)[1] = 16; Rf_setAttrib(trace_shared_residual_range_high, R_DimSymbol, _dim_trace_shared_residual_range_high); UNPROTECT(1); }
    int n_candidates_tried = 0;
    R_xlen_t _n_candidate_k_start = tox_count("candidate_k_start", 16.0);
    SEXP candidate_k_start = PROTECT(Rf_allocVector(INTSXP, _n_candidate_k_start)); _nprot++;
    R_xlen_t _n_candidate_n_points = tox_count("candidate_n_points", 16.0);
    SEXP candidate_n_points = PROTECT(Rf_allocVector(INTSXP, _n_candidate_n_points)); _nprot++;
    R_xlen_t _n_candidate_status = tox_count("candidate_status", 16.0);
    SEXP candidate_status = PROTECT(Rf_allocVector(INTSXP, _n_candidate_status)); _nprot++;
    int ierr = 0;

    run_js_comp_test_adaptive_parameter_search_c(
        &n_studies,
        &max_n_genes_all_studies,
        &max_n_reps_all_studies,
        REAL(gene_means),
        REAL(residuals),
        &_v_n_bootstraps,
        _c_join_method,
        &_v_max_n_points_candidate,
        &k_start,
        &k_step,
        &k_max,
        &n_points,
        INTEGER(n_bins_per_point),
        REAL(shared_residual_range_low),
        REAL(shared_residual_range_high),
        REAL(best_candidate_confidence_interval),
        &plateau_established,
        &n_admissible_evaluated,
        INTEGER(trace_k_start),
        INTEGER(trace_k_step),
        INTEGER(trace_k_max),
        INTEGER(trace_n_points),
        REAL(trace_global_js_divergence),
        REAL(trace_ci_lower),
        REAL(trace_ci_upper),
        REAL(trace_ci_width),
        REAL(trace_ci_width_relative),
        REAL(trace_ci_overlap),
        REAL(trace_delta),
        REAL(trace_delta_median),
        REAL(trace_delta_max),
        INTEGER(trace_selected_n_bins),
        _c_trace_occupancy_failed,
        INTEGER(trace_n_pooled_residuals),
        INTEGER(trace_min_bin_occupancy),
        REAL(trace_mean_bin_occupancy),
        INTEGER(trace_max_bin_occupancy),
        INTEGER(trace_sturges_bins),
        INTEGER(trace_fd_bins),
        REAL(trace_shared_residual_range_low),
        REAL(trace_shared_residual_range_high),
        &n_candidates_tried,
        INTEGER(candidate_k_start),
        INTEGER(candidate_n_points),
        INTEGER(candidate_status),
        &_v_min_residuals_per_bin,
        &_v_min_neighbor_overlap,
        &_v_succeeding_ci_overlap,
        _c_plateau_mode,
        &_v_delta_median_threshold,
        &_v_delta_max_threshold,
        &_v_delta_epsilon,
        &_v_delta_min_consecutive_transitions,
        &_v_m_min,
        &_v_m_max,
        &_v_gamma_occupancy,
        &_v_lower_residual_range_quantile,
        &_v_upper_residual_range_quantile,
        &_v_two_sided_bootstrapping_significance_level,
        &_v_random_seed,
        &_v_tau,
        &_v_mad_distance_factor,
        &_v_max_pooled_residuals,
        &_v_min_study_neighbors,
        _c_bin_count_mode,
        &_v_delta_abs_tolerance,
        _c_divergence_mode,
        &ierr
    );

    // convert the outputs back, unless the library reports an error
    SEXP trace_occupancy_failed = R_NilValue;
    if (!tox_failed(ierr)) {
        trace_occupancy_failed = PROTECT(tox_bool_out(_c_trace_occupancy_failed, _n_trace_occupancy_failed)); _nprot++;
        { SEXP _dim_trace_occupancy_failed = PROTECT(Rf_allocVector(INTSXP, 2)); INTEGER(_dim_trace_occupancy_failed)[0] = _v_max_n_points_candidate; INTEGER(_dim_trace_occupancy_failed)[1] = 16; Rf_setAttrib(trace_occupancy_failed, R_DimSymbol, _dim_trace_occupancy_failed); UNPROTECT(1); }
    }

    SEXP _out = PROTECT(Rf_allocVector(VECSXP, 38)); _nprot++;
    SET_VECTOR_ELT(_out, 0, Rf_ScalarInteger(k_start));
    SET_VECTOR_ELT(_out, 1, Rf_ScalarInteger(k_step));
    SET_VECTOR_ELT(_out, 2, Rf_ScalarInteger(k_max));
    SET_VECTOR_ELT(_out, 3, Rf_ScalarInteger(n_points));
    SET_VECTOR_ELT(_out, 4, n_bins_per_point);
    SET_VECTOR_ELT(_out, 5, shared_residual_range_low);
    SET_VECTOR_ELT(_out, 6, shared_residual_range_high);
    SET_VECTOR_ELT(_out, 7, best_candidate_confidence_interval);
    SET_VECTOR_ELT(_out, 8, Rf_ScalarLogical(plateau_established != 0));
    SET_VECTOR_ELT(_out, 9, Rf_ScalarInteger(n_admissible_evaluated));
    SET_VECTOR_ELT(_out, 10, trace_k_start);
    SET_VECTOR_ELT(_out, 11, trace_k_step);
    SET_VECTOR_ELT(_out, 12, trace_k_max);
    SET_VECTOR_ELT(_out, 13, trace_n_points);
    SET_VECTOR_ELT(_out, 14, trace_global_js_divergence);
    SET_VECTOR_ELT(_out, 15, trace_ci_lower);
    SET_VECTOR_ELT(_out, 16, trace_ci_upper);
    SET_VECTOR_ELT(_out, 17, trace_ci_width);
    SET_VECTOR_ELT(_out, 18, trace_ci_width_relative);
    SET_VECTOR_ELT(_out, 19, trace_ci_overlap);
    SET_VECTOR_ELT(_out, 20, trace_delta);
    SET_VECTOR_ELT(_out, 21, trace_delta_median);
    SET_VECTOR_ELT(_out, 22, trace_delta_max);
    SET_VECTOR_ELT(_out, 23, trace_selected_n_bins);
    SET_VECTOR_ELT(_out, 24, trace_occupancy_failed);
    SET_VECTOR_ELT(_out, 25, trace_n_pooled_residuals);
    SET_VECTOR_ELT(_out, 26, trace_min_bin_occupancy);
    SET_VECTOR_ELT(_out, 27, trace_mean_bin_occupancy);
    SET_VECTOR_ELT(_out, 28, trace_max_bin_occupancy);
    SET_VECTOR_ELT(_out, 29, trace_sturges_bins);
    SET_VECTOR_ELT(_out, 30, trace_fd_bins);
    SET_VECTOR_ELT(_out, 31, trace_shared_residual_range_low);
    SET_VECTOR_ELT(_out, 32, trace_shared_residual_range_high);
    SET_VECTOR_ELT(_out, 33, Rf_ScalarInteger(n_candidates_tried));
    SET_VECTOR_ELT(_out, 34, candidate_k_start);
    SET_VECTOR_ELT(_out, 35, candidate_n_points);
    SET_VECTOR_ELT(_out, 36, candidate_status);
    SET_VECTOR_ELT(_out, 37, Rf_ScalarInteger(ierr));
    SEXP _nms = PROTECT(Rf_allocVector(STRSXP, 38)); _nprot++;
    SET_STRING_ELT(_nms, 0, Rf_mkChar("k_start"));
    SET_STRING_ELT(_nms, 1, Rf_mkChar("k_step"));
    SET_STRING_ELT(_nms, 2, Rf_mkChar("k_max"));
    SET_STRING_ELT(_nms, 3, Rf_mkChar("n_points"));
    SET_STRING_ELT(_nms, 4, Rf_mkChar("n_bins_per_point"));
    SET_STRING_ELT(_nms, 5, Rf_mkChar("shared_residual_range_low"));
    SET_STRING_ELT(_nms, 6, Rf_mkChar("shared_residual_range_high"));
    SET_STRING_ELT(_nms, 7, Rf_mkChar("best_candidate_confidence_interval"));
    SET_STRING_ELT(_nms, 8, Rf_mkChar("plateau_established"));
    SET_STRING_ELT(_nms, 9, Rf_mkChar("n_admissible_evaluated"));
    SET_STRING_ELT(_nms, 10, Rf_mkChar("trace_k_start"));
    SET_STRING_ELT(_nms, 11, Rf_mkChar("trace_k_step"));
    SET_STRING_ELT(_nms, 12, Rf_mkChar("trace_k_max"));
    SET_STRING_ELT(_nms, 13, Rf_mkChar("trace_n_points"));
    SET_STRING_ELT(_nms, 14, Rf_mkChar("trace_global_js_divergence"));
    SET_STRING_ELT(_nms, 15, Rf_mkChar("trace_ci_lower"));
    SET_STRING_ELT(_nms, 16, Rf_mkChar("trace_ci_upper"));
    SET_STRING_ELT(_nms, 17, Rf_mkChar("trace_ci_width"));
    SET_STRING_ELT(_nms, 18, Rf_mkChar("trace_ci_width_relative"));
    SET_STRING_ELT(_nms, 19, Rf_mkChar("trace_ci_overlap"));
    SET_STRING_ELT(_nms, 20, Rf_mkChar("trace_delta"));
    SET_STRING_ELT(_nms, 21, Rf_mkChar("trace_delta_median"));
    SET_STRING_ELT(_nms, 22, Rf_mkChar("trace_delta_max"));
    SET_STRING_ELT(_nms, 23, Rf_mkChar("trace_selected_n_bins"));
    SET_STRING_ELT(_nms, 24, Rf_mkChar("trace_occupancy_failed"));
    SET_STRING_ELT(_nms, 25, Rf_mkChar("trace_n_pooled_residuals"));
    SET_STRING_ELT(_nms, 26, Rf_mkChar("trace_min_bin_occupancy"));
    SET_STRING_ELT(_nms, 27, Rf_mkChar("trace_mean_bin_occupancy"));
    SET_STRING_ELT(_nms, 28, Rf_mkChar("trace_max_bin_occupancy"));
    SET_STRING_ELT(_nms, 29, Rf_mkChar("trace_sturges_bins"));
    SET_STRING_ELT(_nms, 30, Rf_mkChar("trace_fd_bins"));
    SET_STRING_ELT(_nms, 31, Rf_mkChar("trace_shared_residual_range_low"));
    SET_STRING_ELT(_nms, 32, Rf_mkChar("trace_shared_residual_range_high"));
    SET_STRING_ELT(_nms, 33, Rf_mkChar("n_candidates_tried"));
    SET_STRING_ELT(_nms, 34, Rf_mkChar("candidate_k_start"));
    SET_STRING_ELT(_nms, 35, Rf_mkChar("candidate_n_points"));
    SET_STRING_ELT(_nms, 36, Rf_mkChar("candidate_status"));
    SET_STRING_ELT(_nms, 37, Rf_mkChar("ierr"));
    Rf_setAttrib(_out, R_NamesSymbol, _nms);
    UNPROTECT(_nprot);
    return _out;
}

#endif  // R binding

# Generated. Do not edit.

#' Compute per-gene mean expression, ignoring NaN values
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::compute_gene_means}, whose argument names
#' are the ones an error message reports.
#'
#' @param expr a numeric matrix. Expression matrix
#'   NaN is permitted for this value.
#'   Infinite values are permitted for this value.
#' @return a numeric vector. Per-gene mean expression values
#' @export
compute_gene_means <- function(expr) {
    expr <- .tox_as_double_matrix(expr, "expr")
    .result <- .Call("compute_gene_means_call", expr)
    .arguments <- c("n_genes", "n_reps", "expr", "means", "ierr")
    .sources <- c("expr", "expr", NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    .result$means
}

#' Compute signed residuals (centering by mean)
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::compute_residuals}, whose argument names
#' are the ones an error message reports.
#'
#' @param expr a numeric matrix. Expression matrix
#'   NaN is permitted for this value.
#'   Infinite values are permitted for this value.
#' @param means a numeric vector. Per-gene mean expression values; NaN where every replicate of a gene was NaN
#'   NaN is permitted for this value.
#' @return a numeric matrix. Matrix of signed residuals
#' @export
compute_residuals <- function(expr, means) {
    expr <- .tox_as_double_matrix(expr, "expr")
    means <- .tox_as_double_vector(means, "means")
    if (length(means) != dim(expr)[2])
        .tox_shape_error("means", 1L, length(means), "'expr' implies n_genes == ", dim(expr)[2], "n_genes")

    .result <- .Call("compute_residuals_call", expr, means)
    .arguments <- c("n_genes", "n_reps", "expr", "means", "resid", "ierr")
    .sources <- c("expr", "expr", NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    .result$resid
}

#' Turn a sorted pool of per-gene mean expression values into reference points
#'
#' This takes the pool already built; `pool_study_means` pools the means of two studies
#' first, if that is what is at hand.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::pool_means}, whose argument names
#' are the ones an error message reports.
#'
#' This entry point seeds \code{pooled_means_perm} and sorts it by \code{pooled_means}.
#' Call \code{pool_means_expert} to do that yourself.
#'
#' @param pooled_means a numeric vector. Pooled means
#'   NaN is permitted for this value.
#' @param n_points a integer scalar. Number of reference points to define
#' @return a named list with elements:
#'   \item{n_pool}{a integer scalar. Total number of included (non-NaN) pooled mean-expression values}
#'   \item{x_star}{a numeric vector. Mean-expression reference points. If every pooled mean is NaN, every reference
#'     point is NaN, and `construct_neighborhoods_ranged` rejects such points.}
#' @export
pool_means <- function(pooled_means, n_points) {
    pooled_means <- .tox_as_double_vector(pooled_means, "pooled_means")
    n_points <- .tox_as_integer_scalar(n_points, "n_points")
    .tox_check_extent(n_points, "n_points")
    .result <- .Call("pool_means_call", pooled_means, n_points)
    .arguments <- c("pooled_means", "pool_size", "n_points", "n_pool", "x_star", "ierr")
    .sources <- c(NA_character_, "pooled_means", NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        n_pool = .result$n_pool,
        x_star = .result$x_star
    )
}

#' Turn a sorted pool of per-gene mean expression values into reference points
#'
#' This takes the pool already built; `pool_study_means` pools the means of two studies
#' first, if that is what is at hand.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::pool_means_expert}, whose argument names
#' are the ones an error message reports.
#'
#' The expert entry point: you supply \code{pooled_means_perm} yourself.
#' \code{pool_means} seeds \code{pooled_means_perm} and sorts it by \code{pooled_means}.
#'
#' @param pooled_means a numeric vector. Pooled means
#'   NaN is permitted for this value.
#' @param pooled_means_perm a integer vector. Sorting permutation for `pooled_means`
#'   The minimum valid value is `1`.
#'   The maximum valid value is `pool_size`.
#' @param n_points a integer scalar. Number of reference points to define
#' @return a named list with elements:
#'   \item{n_pool}{a integer scalar. Total number of included (non-NaN) pooled mean-expression values}
#'   \item{x_star}{a numeric vector. Mean-expression reference points. If every pooled mean is NaN, every reference
#'     point is NaN, and `construct_neighborhoods_ranged` rejects such points.}
#' @export
pool_means_expert <- function(pooled_means, pooled_means_perm, n_points) {
    pooled_means <- .tox_as_double_vector(pooled_means, "pooled_means")
    pooled_means_perm <- .tox_as_integer_vector(pooled_means_perm, "pooled_means_perm")
    n_points <- .tox_as_integer_scalar(n_points, "n_points")
    .tox_check_extent(n_points, "n_points")
    if (length(pooled_means_perm) != length(pooled_means))
        .tox_shape_error("pooled_means_perm", 1L, length(pooled_means_perm), "'pooled_means' implies pool_size == ", length(pooled_means), "pool_size")

    .result <- .Call("pool_means_expert_call", pooled_means, pooled_means_perm, n_points)
    .arguments <- c("pooled_means", "pooled_means_perm", "pool_size", "n_points", "n_pool", "x_star", "ierr")
    .sources <- c(NA_character_, NA_character_, "pooled_means", NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        n_pool = .result$n_pool,
        x_star = .result$x_star
    )
}

#' Pool the per-gene mean expression values of two studies into reference points
#'
#' Concatenates the two studies' means, sorts the pool, and turns it into reference
#' points exactly as `pool_means` does.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::pool_study_means}, whose argument names
#' are the ones an error message reports.
#'
#' @param mean_S1 a numeric vector. Per-gene mean expression values of study S1
#'   NaN is permitted for this value.
#' @param mean_S2 a numeric vector. Per-gene mean expression values of study S2
#'   NaN is permitted for this value.
#' @param n_points a integer scalar. Number of reference points to define
#' @return a named list with elements:
#'   \item{n_pool}{a integer scalar. Total number of included (non-NaN) pooled mean-expression values}
#'   \item{x_star}{a numeric vector. Mean-expression reference points. If every mean of both studies is NaN, every
#'     reference point is NaN, and `construct_neighborhoods_ranged` rejects such points.}
#' @export
pool_study_means <- function(mean_S1, mean_S2, n_points) {
    mean_S1 <- .tox_as_double_vector(mean_S1, "mean_S1")
    mean_S2 <- .tox_as_double_vector(mean_S2, "mean_S2")
    n_points <- .tox_as_integer_scalar(n_points, "n_points")
    .tox_check_extent(n_points, "n_points")
    .result <- .Call("pool_study_means_call", mean_S1, mean_S2, n_points)
    .arguments <- c("n_genes_S1", "mean_S1", "n_genes_S2", "mean_S2", "n_points", "n_pool", "x_star", "ierr")
    .sources <- c("mean_S1", NA_character_, "mean_S2", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        n_pool = .result$n_pool,
        x_star = .result$x_star
    )
}

#' Construct neighborhood-based residual sets (kNN)
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::construct_neighborhoods}, whose argument names
#' are the ones an error message reports.
#'
#' @param x_star a numeric vector. Mean-expression reference points
#'   NaN is permitted for this value.
#' @param mean_S a numeric vector. Per-gene mean expression values
#'   NaN is permitted for this value.
#' @param resid_S a numeric matrix. Matrix of signed residuals
#'   NaN is permitted for this value.
#' @param n_neighbors a integer scalar. Number of neighbors; a gene whose mean is NaN can never be a neighbor, so this
#'   cannot exceed the number of genes with a defined mean
#'   The minimum valid value is `1`.
#'   The maximum valid value is `count(.not. ieee_is_nan(mean_S), kind=int32)`.
#'   It is recommended to compute this with
#'   \code{\link{calc_neighborhood_size}}.
#' @return a named list with elements:
#'   \item{neighborhood_residuals}{a numeric array of rank 3. Collection of residual vectors for each neighborhood}
#'   \item{neighborhood_indices}{a integer matrix. Indices of selected neighborhood genes}
#' @export
construct_neighborhoods <- function(x_star, mean_S, resid_S, n_neighbors) {
    x_star <- .tox_as_double_vector(x_star, "x_star")
    mean_S <- .tox_as_double_vector(mean_S, "mean_S")
    resid_S <- .tox_as_double_matrix(resid_S, "resid_S")
    n_neighbors <- .tox_as_integer_scalar(n_neighbors, "n_neighbors")
    .tox_check_extent(n_neighbors, "n_neighbors")
    if (dim(resid_S)[2] != length(mean_S))
        .tox_shape_error("resid_S", 2L, dim(resid_S)[2], "'mean_S' implies n_genes_S == ", length(mean_S), "n_reps_S, n_genes_S")

    .result <- .Call("construct_neighborhoods_call", x_star, mean_S, resid_S, n_neighbors)
    .arguments <- c("n_points", "x_star", "n_genes_S", "mean_S", "n_reps_S", "resid_S", "neighborhood_residuals", "neighborhood_indices", "n_neighbors", "ierr")
    .sources <- c("x_star", NA_character_, "mean_S", NA_character_, "resid_S", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        neighborhood_residuals = .result$neighborhood_residuals,
        neighborhood_indices = .result$neighborhood_indices
    )
}

#' Construct neighborhood-based residual sets (kNN), with a `[min_idx, max_idx]` range per reference point
#'
#' Ported from 125-stabilize-jscomp's `construct_neighborhoods_helper`: a binary-search +
#' two-pointer kNN construction over a pre-sorted `mean_S`, distinct from
#' \code{\link{construct_neighborhoods}}'s
#' distance-sort algorithm above. In addition to the neighborhood gene indices, this also
#' reports each reference point's `[min_idx, max_idx]` neighborhood span (tie-extended, so
#' genes tied with the span's edge value are never split from it), which a candidate
#' admissibility gate elsewhere in the JSD-Comp-Test parameter search reasons about directly,
#' without needing the gathered residuals.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::construct_neighborhoods_ranged}, whose argument names
#' are the ones an error message reports.
#'
#' This entry point seeds \code{mean_S_perm} and sorts it by \code{mean_S}.
#' Call \code{construct_neighborhoods_ranged_expert} to do that yourself.
#'
#' @param x_star a numeric vector. Mean-expression reference points
#' @param mean_S a numeric vector. Per-gene mean expression values
#'   NaN is permitted for this value.
#' @param n_neighbors a integer scalar. Number of neighbors to select per reference point
#'   The minimum valid value is `1`.
#' @return a named list with elements:
#'   \item{neighborhood_indices}{a integer matrix. Indices of selected neighborhood genes per reference point.
#'
#'     All indices are in range `1<=idx<=max(n_neighbors, n_genes_S)`. So in case
#'     `n_genes_S` is lower than `n_neighbors`, remaining indices are filled with the
#'     ones from `n_genes_S+1...n_neighbors` (a documented, deliberately-preserved
#'     limitation, ported as-is from 125-stabilize-jscomp).}
#'   \item{neighborhood_range}{a integer matrix. For each reference point, the `[min_idx, max_idx]` of the included genes. The
#'     index is related to the permutation vector, so e.g. `mean_S(mean_S_perm(min_idx))`
#'     would be the min value. In case of duplicate means, `min_idx` points to the first
#'     appearance of the value and `max_idx` to the last, so even though their related
#'     mean value is the min/max in the neighborhood, the actual gene might not be
#'     included. If all mean values are NaN, the range is `[1, min(n_genes_S, n_neighbors)]`}
#' @export
construct_neighborhoods_ranged <- function(x_star, mean_S, n_neighbors) {
    x_star <- .tox_as_double_vector(x_star, "x_star")
    mean_S <- .tox_as_double_vector(mean_S, "mean_S")
    n_neighbors <- .tox_as_integer_scalar(n_neighbors, "n_neighbors")
    .tox_check_extent(n_neighbors, "n_neighbors")
    .result <- .Call("construct_neighborhoods_ranged_call", x_star, mean_S, n_neighbors)
    .arguments <- c("n_points", "x_star", "n_genes_S", "mean_S", "n_neighbors", "neighborhood_indices", "neighborhood_range", "ierr")
    .sources <- c("x_star", NA_character_, "mean_S", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        neighborhood_indices = .result$neighborhood_indices,
        neighborhood_range = .result$neighborhood_range
    )
}

#' Construct neighborhood-based residual sets (kNN), with a `[min_idx, max_idx]` range per reference point
#'
#' Ported from 125-stabilize-jscomp's `construct_neighborhoods_helper`: a binary-search +
#' two-pointer kNN construction over a pre-sorted `mean_S`, distinct from
#' \code{\link{construct_neighborhoods}}'s
#' distance-sort algorithm above. In addition to the neighborhood gene indices, this also
#' reports each reference point's `[min_idx, max_idx]` neighborhood span (tie-extended, so
#' genes tied with the span's edge value are never split from it), which a candidate
#' admissibility gate elsewhere in the JSD-Comp-Test parameter search reasons about directly,
#' without needing the gathered residuals.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::construct_neighborhoods_ranged_expert}, whose argument names
#' are the ones an error message reports.
#'
#' The expert entry point: you supply \code{mean_S_perm} yourself.
#' \code{construct_neighborhoods_ranged} seeds \code{mean_S_perm} and sorts it by \code{mean_S}.
#'
#' @param x_star a numeric vector. Mean-expression reference points
#' @param mean_S a numeric vector. Per-gene mean expression values
#'   NaN is permitted for this value.
#' @param mean_S_perm a integer vector. Sorting permutation for `mean_S`
#'   The minimum valid value is `1`.
#'   The maximum valid value is `n_genes_S`.
#' @param n_neighbors a integer scalar. Number of neighbors to select per reference point
#'   The minimum valid value is `1`.
#' @return a named list with elements:
#'   \item{neighborhood_indices}{a integer matrix. Indices of selected neighborhood genes per reference point.
#'
#'     All indices are in range `1<=idx<=max(n_neighbors, n_genes_S)`. So in case
#'     `n_genes_S` is lower than `n_neighbors`, remaining indices are filled with the
#'     ones from `n_genes_S+1...n_neighbors` (a documented, deliberately-preserved
#'     limitation, ported as-is from 125-stabilize-jscomp).}
#'   \item{neighborhood_range}{a integer matrix. For each reference point, the `[min_idx, max_idx]` of the included genes. The
#'     index is related to the permutation vector, so e.g. `mean_S(mean_S_perm(min_idx))`
#'     would be the min value. In case of duplicate means, `min_idx` points to the first
#'     appearance of the value and `max_idx` to the last, so even though their related
#'     mean value is the min/max in the neighborhood, the actual gene might not be
#'     included. If all mean values are NaN, the range is `[1, min(n_genes_S, n_neighbors)]`}
#' @export
construct_neighborhoods_ranged_expert <- function(x_star, mean_S, mean_S_perm, n_neighbors) {
    x_star <- .tox_as_double_vector(x_star, "x_star")
    mean_S <- .tox_as_double_vector(mean_S, "mean_S")
    mean_S_perm <- .tox_as_integer_vector(mean_S_perm, "mean_S_perm")
    n_neighbors <- .tox_as_integer_scalar(n_neighbors, "n_neighbors")
    .tox_check_extent(n_neighbors, "n_neighbors")
    if (length(mean_S_perm) != length(mean_S))
        .tox_shape_error("mean_S_perm", 1L, length(mean_S_perm), "'mean_S' implies n_genes_S == ", length(mean_S), "n_genes_S")

    .result <- .Call("construct_neighborhoods_ranged_expert_call", x_star, mean_S, mean_S_perm, n_neighbors)
    .arguments <- c("n_points", "x_star", "n_genes_S", "mean_S", "mean_S_perm", "n_neighbors", "neighborhood_indices", "neighborhood_range", "ierr")
    .sources <- c("x_star", NA_character_, "mean_S", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        neighborhood_indices = .result$neighborhood_indices,
        neighborhood_range = .result$neighborhood_range
    )
}

#' Pool one reference point's residuals across every neighbor and every study
#'
#' Gathers one reference point's residuals from every neighbor gene of every study into one flat
#' array, given that point's per-study neighbor gene indices (one column of the
#' `neighborhood_indices_all_studies(n_neighbors, n_points, n_studies)` of
#' \code{\link{construct_neighborhoods_ranged}}).
#' Study `s` fills pool block `(s - 1)*max_n_reps_all_studies*n_neighbors + 1` to
#' `s*max_n_reps_all_studies*n_neighbors`. This is the pooling
#' \code{\link{run_js_comp_test}} and
#' \code{\link{run_js_comp_test_parameter_search}}
#' feed to the bin-count search, so a caller can pass the same input to
#' \code{\link{determine_bin_count_occupancy_exhaustive}}
#' on real data.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::gather_pooled_neighborhood_residuals}, whose argument names
#' are the ones an error message reports.
#'
#' @param residuals a numeric array of rank 3. Matrix of signed residuals per study, NaN for a missing value
#'   NaN is permitted for this value.
#' @param neighborhood_indices_point a integer matrix. Gene indices of one reference point's neighborhood, per study
#'   The minimum valid value is `1`.
#'   The maximum valid value is `max_n_genes_all_studies`.
#' @return a numeric vector. This reference point's pooled residuals, laid out as a
#'   (max_n_reps_all_studies, n_neighbors, n_studies) array
#' @export
gather_pooled_neighborhood_residuals <- function(residuals, neighborhood_indices_point) {
    residuals <- .tox_as_double_array(residuals, "residuals", 3L)
    neighborhood_indices_point <- .tox_as_integer_matrix(neighborhood_indices_point, "neighborhood_indices_point")
    if (dim(neighborhood_indices_point)[2] != dim(residuals)[3])
        .tox_shape_error("neighborhood_indices_point", 2L, dim(neighborhood_indices_point)[2], "'residuals' implies n_studies == ", dim(residuals)[3], "n_neighbors, n_studies")

    .result <- .Call("gather_pooled_neighborhood_residuals_call", residuals, neighborhood_indices_point)
    .arguments <- c("residuals", "max_n_reps_all_studies", "max_n_genes_all_studies", "n_neighbors", "n_studies", "neighborhood_indices_point", "pooled_residuals", "ierr")
    .sources <- c(NA_character_, "residuals", "residuals", "neighborhood_indices_point", "residuals", NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    .result$pooled_residuals
}

#' Grow adaptive, dispersion-controlled neighborhoods over all studies' pooled gene means (Issue #217)
#'
#' Instead of one fixed neighbor count, each neighborhood grows while the mean absolute residual
#' of its pool stays stable, and the next reference point is placed beyond it; the number of
#' reference points emerges. `k_start`, `k_step` and `k_max` count pooled entries (one entry is
#' one gene of one study).
#'
#' **Pooling.** All studies' gene means are pooled into `N = max_n_genes_all_studies *
#' n_studies` entries (entry `(s - 1)*G + g` is gene `g` of study `s`) and sorted ascending; NaN
#' means take no part. A neighborhood is a contiguous run `a..b` of that order
#' (`pooled_neighborhood_range`, the input of
#' \code{\link{check_neighborhood_overlaps}}),
#' and its per-study counts `n_neighbors_per_point` add up to `b - a + 1`.
#'
#' **Growth** around the reference point `x_star` (the mean at the seed position): entries join
#' nearest first, ties to the lower mean; the dispersion `S` is the mean absolute non-NaN
#' residual of the pool.
#'
#' 1. The first `k_start` entries join unconditionally. With fewer than
#' \code{ADAPTIVE_MIN_VALID_RESIDUALS}
#' (`10`) non-NaN residuals the neighborhood stops with
#' \code{STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS}; with all residuals
#' zero, with \code{STAT_ADAPTIVE_STOP_ZERO_DISPERSION}.
#' 2. Then rounds of the next `min(k_step, k_max - count)` entries: a round with
#' `(S_new - S_old) / S_old > tau` is discarded and growth stops
#' (\code{STAT_ADAPTIVE_STOP_TAU});
#' otherwise it is committed. Growth also stops at `k_max` entries
#' (\code{STAT_ADAPTIVE_STOP_K_MAX},
#' checked first) or when no entry is left
#' (\code{STAT_ADAPTIVE_STOP_EXHAUSTED}).
#' 3. With `max_pooled_residuals > 0`, a round stages whole entries only while the pool's
#' non-NaN residuals stay within that cap (the `k_start` phase is not capped); a capped round
#' is still evaluated, and growth then stops with
#' \code{STAT_ADAPTIVE_STOP_RESIDUAL_CAP}.
#'
#' **Reference points.** The first seed is the smallest pooled mean. After a neighborhood ends at
#' sorted position `b`, the next seed is the first position after `b` whose mean is nearest
#' `mean(b) + mad_distance_factor * MAD` (ties to the lower mean), `MAD` being the raw median
#' absolute deviation of the neighborhood's pooled means. The construction ends with the
#' neighborhood that reaches the largest pooled mean.
#'
#' **Construction status.**
#' \code{STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS} when fewer than
#' `k_start` pooled means are non-NaN: nothing is built, `n_points` and `max_n_neighbors` are 0.
#' Otherwise the construction always completes, and reports, in this priority,
#' \code{STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS} if any
#' neighborhood stopped with too few residuals,
#' \code{STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD} if any
#' has fewer than `min_study_neighbors` entries of some study, else
#' \code{ERR_OK} (0).
#'
#' Outputs sized by `N` are filled only for their first `n_points` reference points.
#'
#' Generated from the Fortran procedure \code{tox_data_integration_preprocessing::construct_adaptive_neighborhoods}, whose argument names
#' are the ones an error message reports.
#'
#' @param gene_means a numeric matrix. Mean expression of every gene in every study, NaN for a missing gene
#'   NaN is permitted for this value.
#' @param residuals a numeric array of rank 3. Signed residuals of every replicate of every gene in every study, NaN for a missing value
#'   NaN is permitted for this value.
#' @param k_start a integer scalar. Pooled entries every neighborhood takes unconditionally
#'   The minimum valid value is `1`.
#' @param k_step a integer scalar. Pooled entries staged per adaptive growth round
#'   The minimum valid value is `1`.
#' @param k_max a integer scalar. Largest number of pooled entries in one neighborhood
#'   The minimum valid value is `k_start`.
#' @param tau a numeric scalar. Largest relative dispersion increase a growth round may cause and still be committed
#'   The minimum valid value is `0.0`.
#'   The default value is `0.1`.
#' @param mad_distance_factor a numeric scalar. Multiple of a neighborhood's MAD that the next reference point's target lies beyond
#'   the neighborhood's largest mean
#'   The minimum valid value is `0.0`.
#'   The default value is `1.0`.
#' @param max_pooled_residuals a integer scalar. Cap on a neighborhood's non-NaN residuals in the growth rounds; 0 for no cap
#'   The minimum valid value is `0`.
#'   The default value is `0`.
#' @param min_study_neighbors a integer scalar. Fewest entries of each study every neighborhood must have for the construction
#'   status to stay ok
#'   The minimum valid value is `1`.
#'   The default value is `1`.
#' @return a named list with elements:
#'   \item{x_star}{a numeric vector. Reference point of each neighborhood: the pooled mean at its seed position
#'     The first `n_points` elements will hold the results.}
#'   \item{pooled_neighborhood_range}{a integer matrix. For each neighborhood, its first and last position in the ascending order of the
#'     pooled means
#'     The first `n_points` elements will hold the results.}
#'   \item{n_neighbors_per_point}{a integer matrix. For each neighborhood, how many of its pooled entries belong to each study
#'     The first `n_points` elements will hold the results.}
#'   \item{stop_reason}{a integer vector. Why each neighborhood stopped growing:
#'     \code{STAT_ADAPTIVE_STOP_TAU} tau exceeded,
#'     \code{STAT_ADAPTIVE_STOP_K_MAX} `k_max` reached,
#'     \code{STAT_ADAPTIVE_STOP_RESIDUAL_CAP} residual cap reached,
#'     \code{STAT_ADAPTIVE_STOP_EXHAUSTED} pool exhausted,
#'     \code{STAT_ADAPTIVE_STOP_ZERO_DISPERSION} zero dispersion,
#'     \code{STAT_ADAPTIVE_STOP_TOO_FEW_RESIDUALS} too few residuals
#'     The first `n_points` elements will hold the results.}
#'   \item{neighborhood_dispersion}{a numeric vector. Mean absolute non-NaN residual of each final neighborhood; NaN without any
#'     The first `n_points` elements will hold the results.}
#'   \item{neighborhood_mad}{a numeric vector. Raw median absolute deviation of each final neighborhood's pooled means
#'     The first `n_points` elements will hold the results.}
#'   \item{max_n_neighbors}{a integer scalar. Largest number of entries one study has in one neighborhood; 0 without a neighborhood}
#'   \item{construction_status}{a integer scalar. Overall outcome: \code{ERR_OK} (0) ok,
#'     \code{STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_MEANS} too few means,
#'     \code{STAT_ADAPTIVE_CONSTRUCTION_EMPTY_STUDY_NEIGHBORHOOD} a study
#'     neighborhood below `min_study_neighbors`,
#'     \code{STAT_ADAPTIVE_CONSTRUCTION_TOO_FEW_RESIDUALS} a neighborhood
#'     with too few residuals}
#' @export
construct_adaptive_neighborhoods <- function(gene_means, residuals, k_start, k_step, k_max, tau = 0.1, mad_distance_factor = 1.0, max_pooled_residuals = 0L, min_study_neighbors = 1L) {
    gene_means <- .tox_as_double_matrix(gene_means, "gene_means")
    residuals <- .tox_as_double_array(residuals, "residuals", 3L)
    k_start <- .tox_as_integer_scalar(k_start, "k_start")
    k_step <- .tox_as_integer_scalar(k_step, "k_step")
    k_max <- .tox_as_integer_scalar(k_max, "k_max")
    tau <- .tox_as_double_scalar(tau, "tau")
    mad_distance_factor <- .tox_as_double_scalar(mad_distance_factor, "mad_distance_factor")
    max_pooled_residuals <- .tox_as_integer_scalar(max_pooled_residuals, "max_pooled_residuals")
    min_study_neighbors <- .tox_as_integer_scalar(min_study_neighbors, "min_study_neighbors")
    if (dim(residuals)[2] != dim(gene_means)[1])
        .tox_shape_error("residuals", 2L, dim(residuals)[2], "'gene_means' implies max_n_genes_all_studies == ", dim(gene_means)[1], "max_n_reps_all_studies, max_n_genes_all_studies, n_studies")
    if (dim(residuals)[3] != dim(gene_means)[2])
        .tox_shape_error("residuals", 3L, dim(residuals)[3], "'gene_means' implies n_studies == ", dim(gene_means)[2], "max_n_reps_all_studies, max_n_genes_all_studies, n_studies")

    .result <- .Call("construct_adaptive_neighborhoods_call", gene_means, residuals, k_start, k_step, k_max, tau, mad_distance_factor, max_pooled_residuals, min_study_neighbors)
    .arguments <- c("n_studies", "max_n_genes_all_studies", "max_n_reps_all_studies", "gene_means", "residuals", "k_start", "k_step", "k_max", "n_points", "x_star", "pooled_neighborhood_range", "n_neighbors_per_point", "stop_reason", "neighborhood_dispersion", "neighborhood_mad", "max_n_neighbors", "construction_status", "tau", "mad_distance_factor", "max_pooled_residuals", "min_study_neighbors", "ierr")
    .sources <- c("gene_means", "gene_means", "residuals", NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_, NA_character_)
    .status <- check_err_code(.result$ierr, .arguments, .sources)

    list(
        x_star = utils::head(.result$x_star, .result$n_points),
        pooled_neighborhood_range = .result$pooled_neighborhood_range[, seq_len(.result$n_points), drop = FALSE],
        n_neighbors_per_point = .result$n_neighbors_per_point[, seq_len(.result$n_points), drop = FALSE],
        stop_reason = utils::head(.result$stop_reason, .result$n_points),
        neighborhood_dispersion = utils::head(.result$neighborhood_dispersion, .result$n_points),
        neighborhood_mad = utils::head(.result$neighborhood_mad, .result$n_points),
        max_n_neighbors = .result$max_n_neighbors,
        construction_status = .result$construction_status
    )
}

#' @name runDeconvolution
#' @rdname runDeconvolution
#' @title Run Deconvolution using NNLS model
#'
#' @aliases runDeconvolution
#'
#' @description This function takes in the mixture data, the trained model & the
#'   topic profiles and returns the proportion of each cell type within each
#'    mixture
#'
#' @param x mixture dataset: a numeric matrix, \code{dgCMatrix},
#'   \code{DelayedMatrix}, or a \code{SummarizedExperiment} such as a
#'   \code{SpatialExperiment}.
#' @param mod the \code{\link{SPOTlightModel}} returned by \code{trainNMF()},
#'   or its \code{mod} element (the NMF model).
#' @param ref object of class matrix containing the topic profiles for each cell
#'  type as obtained from trainNMF. Rows represent cell types and columns
#'  represent topics. Named topics are matched to the model by name. Not
#'  needed when \code{mod} is a \code{SPOTlightModel}, whose topic profiles
#'  are used by default.
#' @param assay.type name of the assay of \code{x} to use when it is a
#'   \code{SummarizedExperiment}. By default "counts".
#' @param slot Deprecated; use \code{assay.type}.
#' @param scale logical specifying whether to scale the mixture counts of
#'   each gene to unit variance across the mixtures passed, or the named
#'   numeric vector of gene standard deviations returned as \code{scale} by
#'   an earlier call. Passing it makes the estimates of a mixture independent
#'   of the other mixtures deconvolved with it, e.g. when processing a
#'   dataset in batches.
#' @param name \code{NULL} (default) to return a list, or a string to store
#'   the results in \code{x} (a \code{SingleCellExperiment} or
#'   \code{SpatialExperiment}) and return it: the proportions as
#'   \code{reducedDim(x, name)}, the residuals as
#'   \code{colData(x)[[paste0(name, "_res_ss")]]} and the gene scaling in
#'   \code{metadata(x)[[name]]$scale}.
#' @inheritParams SPOTlight
#'
#' @return When \code{name} is given, \code{x} with the results stored in
#'   it (see \code{name}). Otherwise a list with a matrix of cell type
#'   proportions (\code{mat}, mixtures by cell types; proportions below
#'   \code{min_prop} are set to 0 and the rest rescaled to sum to 1) and one
#'   relative residual sum of squares per mixture (\code{res_ss}). The latter divides the squared topic reconstruction
#'   error by the sum of squared observed topic coefficients, and is
#'   \code{NaN} when all observed topic coefficients are zero. The third
#'   element, \code{scale}, holds the gene standard deviations used to
#'   scale the mixtures (\code{NULL} when \code{scale = FALSE}); pass it as
#'   \code{scale} to deconvolve further mixtures on the same scale.
#'
#' @author Marc Elosua Bayes, Zach DeBruine, and Helena L Crowell
#'
#' @examples
#' set.seed(321)
#' # mock up some single-cell, mixture & marker data
#' sce <- mockSC(ng = 200, nc = 10, nt = 3)
#' spe <- mockSP(sce)
#' mgs <- getMGS(sce)
#'
#' res <- trainNMF(
#'     x = sce,
#'     y = rownames(spe),
#'     groups = sce$type,
#'     mgs = mgs,
#'     weight_id = "weight",
#'     group_id = "type",
#'     gene_id = "gene")
#' # Run deconvolution
#' decon <- runDeconvolution(
#'     x = spe,
#'     mod = res[["mod"]],
#'     ref = res[["topic"]])
#' # Or pass the whole model, and store the results in the object
#' spe <- runDeconvolution(spe, res, name = "SPOTlight", verbose = FALSE)
#' head(SingleCellExperiment::reducedDim(spe, "SPOTlight"))
NULL

#' @rdname runDeconvolution
#' @importFrom Matrix colSums
#' @export
runDeconvolution <- function(
    x,
    mod,
    ref = NULL,
    scale = TRUE,
    min_prop = 0.01,
    verbose = TRUE,
    assay.type = "counts",
    L1_nnls_topics = 0,
    L2_nnls_topics = 0,
    L1_nnls_prop = 0,
    L2_nnls_prop = 0,
    threads = 0,
    name = NULL,
    ...,
    slot) {
    if (!missing(slot))
        assay.type <- .deprecated_arg("slot", "assay.type", slot)

    # A whole model carries its own topic profiles
    if (is(mod, "SPOTlightModel")) {
        if (is.null(ref))
            ref <- mod$topic
        mod <- mod$mod
    }
    if (is.null(ref))
        stop("'ref' is needed unless 'mod' is a SPOTlightModel.",
            call. = FALSE)

    # Class checks
    stopifnot(
        # Check x inputs
        is.matrix(x) || is(x, "DelayedMatrix") || is(x, "dgCMatrix") ||
            is(x, "SummarizedExperiment"),
        # Check mod inputs
        is.list(mod),
        # check ref
        is.matrix(ref),
        # Check assay name
        is.character(assay.type), length(assay.type) == 1,
        # Check scale (a flag or a stored gene scaling) and verbose
        (is.logical(scale) && length(scale) == 1 && !is.na(scale)) ||
            (is.numeric(scale) && !is.null(names(scale)) &&
                all(is.finite(scale) & scale > 0)),
        is.logical(verbose), length(verbose) == 1,
        # Check min_prop numeric
        is.numeric(min_prop), length(min_prop) == 1,
        min_prop >= 0, min_prop <= 1
    )
    .check_penalty(L1_nnls_topics, "L1_nnls_topics")
    .check_penalty(L2_nnls_topics, "L2_nnls_topics")
    .check_penalty(L1_nnls_prop, "L1_nnls_prop")
    .check_penalty(L2_nnls_prop, "L2_nnls_prop")
    .check_count(threads, "threads")

    if (!is.null(name) && !(is.character(name) && length(name) == 1 &&
        is(x, "SingleCellExperiment")))
        stop("'name' must be a single string, and 'x' a ",
            "SingleCellExperiment or SpatialExperiment to store results in.",
            call. = FALSE)
    obj <- x

    # Extract expression matrix
    if (!is.matrix(x))
        x <- .extract_counts(x, assay.type)

    # Get topic profiles for mixtures
    mat <- .pred_hp(
        x = x, mod = mod, scale = scale, verbose = verbose,
        L1_nnls = L1_nnls_topics, L2_nnls = L2_nnls_topics, threads = threads)
    
    if (verbose) message("Deconvoluting mixture data...")
    if (ncol(ref) != nrow(mat)) {
        msg <- paste(
            "'ref' has %d columns but the model has %d topics. 'ref' must",
            "have one column per model topic, as returned by trainNMF().")
        stop(sprintf(msg, ncol(ref), nrow(mat)))
    }
    topics <- rownames(mat)
    if (!is.null(topics) && !is.null(colnames(ref))) {
        if (anyNA(topics) || anyNA(colnames(ref)) || anyDuplicated(topics) ||
            anyDuplicated(colnames(ref)) || !setequal(colnames(ref), topics)) {
            msg <- paste(
                "The column names of 'ref' must uniquely match the model",
                "topics (%s). Rename the columns to rownames(mod$h), or",
                "remove them with colnames(ref) <- NULL to match topics by",
                "position.")
            stop(sprintf(msg, toString(topics)))
        }
        ref <- ref[, topics, drop = FALSE]
    }

    # Scale each topic to unit sum and keep an all-zero topic at zero.
    # run_nmf() scales every row of h to unit sum across cells, so the raw
    # topic profiles depend on how many cells of each type the reference
    # has. Rescaling each topic removes that dependence: in simulation it is
    # the most accurate option, and without it the error with unbalanced
    # references grows about four-fold (see the regression test in
    # test-runDeconvolution.R).
    totals <- colSums(ref)
    totals[totals == 0] <- 1
    ref_scale <- sweep(ref, 2L, totals, "/")
    pred <- predict_nmf(
        A_ = as(mat, "dgCMatrix"),
        w = ref_scale,
        L1 = L1_nnls_prop,
        L2 = L2_nnls_prop,
        threads = threads)
    rownames(pred) <- rownames(ref_scale)
    colnames(pred) <- colnames(mat)

    # Proportions within each spot
    res <- prop.table(pred, 2)
    res <- .threshold_props(res, min_prop)

    # Reconstruct the topic signal with the raw (unnormalized) NNLS fit.
    residuals <- mat - crossprod(ref_scale, pred)
    err <- colSums(residuals^2) / colSums(mat^2)

    out <- list("mat" = t(res), "res_ss" = err, "scale" = attr(mat, "scale"))
    if (!is.null(name))
        return(.store_results(obj, out, name))
    return(out)
}


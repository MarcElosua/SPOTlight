#' @name SPOTlight
#' @title Deconvolution of mixture using single-cell data
#'
#' @description This is the backbone function which takes in single cell
#'   expression data to deconvolute spatial transcriptomics spots.
#'
#' @param x,y single-cell and mixture dataset, respectively: a numeric
#'   matrix, \code{dgCMatrix}, \code{DelayedMatrix}, or a
#'   \code{SummarizedExperiment} such as a \code{SingleCellExperiment} or
#'   \code{SpatialExperiment}.
#' @param groups character vector or factor of group labels (e.g. cell
#'   types) for the cells in \code{x}. When \code{x} is a
#'   \code{SingleCellExperiment}, defaults to \code{colLabels(x)}.
#' @param mgs \code{data.frame} or \code{DataFrame} of marker genes.
#'   Must contain columns holding gene identifiers, group labels and
#'   the weight a feature has in a given group (e.g., an AUC or
#'   -log10(p-value)). Every group needs at least one marker, and weights
#'   must be non-negative because they seed the non-negative factorization.
#' @param hvg character vector containing hvg to include in the model.
#'   By default NULL.
#' @param gene_id,group_id,weight_id character specifying the column
#'   in \code{mgs} containing gene identifiers, group labels and weights,
#'   respectively.
#' @param scale logical specifying whether to scale single-cell counts to unit
#'   variance. This gives the user the option to normalize the data beforehand
#'   as you see fit (CPM, FPKM, ...) when passing a matrix or specifying the
#'   assay to use (see \code{assay.type.sc}).
#' @param n_top integer scalar specifying the number of markers to select per
#'  group. By default NULL uses all the marker genes to initialize the model.
#' @param assay.type.sc,assay.type.sp name of the assay to use when
#'   \code{x} or \code{y}, respectively, is a \code{SummarizedExperiment}.
#'   By default "counts".
#' @param slot_sc,slot_sp Deprecated; use \code{assay.type.sc} and
#'   \code{assay.type.sp}.
#' @param L1_nmf LASSO penalty in [0, 1) for NMF. It is subtracted from the
#'   right-hand side of each least-squares update, so larger values make
#'   each factor sparser. By default 0.
#' @param L2_nmf penalty in [0, 1) for NMF. The diagonal of the Gram matrix
#'   is multiplied by \code{1 - L2_nmf} (as in RcppML), which increases the
#'   angle between factors and so their distinctness. This is not a ridge
#'   penalty. By default 0.
#' @param tol tolerance of the NMF model at convergence, the Pearson
#'   correlation distance between models across consecutive iterations
#'   (1e-5 is publication quality).
#' @param maxit maximum number of NMF iterations for fitting. A warning is
#'   given if the model has not converged (see \code{tol}) by then.
#' @param threads number of OpenMP threads to use, default 0 (all available
#'   threads).
#' @param verbose logical. Should information on progress be reported?
#' @param min_prop scalar in [0,1] setting the minimum contribution
#'   expected from a cell type in \code{x} to observations in \code{y}.
#'   Smaller proportions are set to 0 and the rest rescaled to sum to 1; the
#'   largest proportion of each mixture is always kept. By default 0.01;
#'   in simulation 0.05 removed almost all spurious cell types without loss
#'   of accuracy. Use 0 to keep every proportion.
#' @param L1_nnls_topics,L1_nnls_prop LASSO penalty in [0, 1) for the NNLS
#'   steps that compute the topic profile of each mixture and the cell type
#'   proportions, respectively. Larger values remove "noisy" contributions
#'   more aggressively. By default 0.
#' @param L2_nnls_topics,L2_nnls_prop penalty in [0, 1) for the same NNLS
#'   steps. As for \code{L2_nmf}, the Gram diagonal is multiplied by
#'   \code{1 - L2}, so larger values favour distinct contributions. This is
#'   not a ridge penalty. By default 0.
#' @param ... additional parameters.
#'
#' @param name \code{NULL} (default) to return a list, or a string to store
#'   the results in \code{y} and return it, as in \code{runDeconvolution()};
#'   the trained \code{\link{SPOTlightModel}} is kept in
#'   \code{metadata(y)[[name]]$model}.
#'
#' @return a list with the cell type proportions (\code{mat}, mixtures by
#'   cell types), the relative residuals (\code{res_ss}) and the NMF model
#'   (\code{NMF}); or, when \code{name} is given, \code{y} with the results
#'   stored in it.
#'
#' @author Marc Elosua Bayes, Zach DeBruine, and Helena L Crowell
#'
#' @details SPOTlight uses a Non-Negative Matrix Factorization (NMF) to learn
#'   which genes are important for each cell type. To drive the factorization
#'   and give more importance to cell type marker genes, the basis matrix is
#'   initialized with the marker weights, one topic per cell type, and the
#'   factorization is then fitted to the single-cell expression data. Once
#'   the model has learnt the topic profile of each cell type, non-negative
#'   least squares (NNLS) gives the topic contributions to each spot. Lastly,
#'   NNLS is used again to obtain the proportion of each cell type in each
#'   spot, by fitting the single-cell topic profiles to the topic
#'   contributions of the spot.
#'
#' @examples
#' library(scater)
#' library(scran)
#' 
#' # Use Mock data
#' # Refer to the vignette for a full workflow
#' sce <- mockSC(ng = 200, nc = 10, nt = 3)
#' spe <- mockSP(sce)
#' # getMGS() is a simple helper for mock data. For real data, select
#' # markers with e.g. scran::scoreMarkers(); see the vignette.
#' mgs <- getMGS(sce)
#' 
#' res <- SPOTlight(
#'     x = counts(sce),
#'     y = counts(spe),
#'     groups = as.character(sce$type),
#'     mgs = mgs,
#'     hvg = NULL,
#'     weight_id = "weight",
#'     group_id = "type",
#'     gene_id = "gene")
NULL

#' @rdname SPOTlight
#' @export
#' @useDynLib SPOTlight, .registration = TRUE
#' 
SPOTlight <- function(
    x,
    y,
    groups = NULL,
    mgs,
    n_top = NULL,
    gene_id = "gene",
    group_id = "cluster",
    weight_id = "weight",
    hvg = NULL,
    scale = TRUE,
    min_prop = 0.01,
    verbose = TRUE,
    assay.type.sc = "counts",
    assay.type.sp = "counts",
    L1_nmf = 0,
    L2_nmf = 0,
    maxit = 100,
    threads = 0,
    tol = 1e-5,
    L1_nnls_topics = 0,
    L2_nnls_topics = 0,
    L1_nnls_prop = 0,
    L2_nnls_prop = 0,
    name = NULL,
    ...,
    slot_sc,
    slot_sp) {
    if (!missing(slot_sc))
        assay.type.sc <- .deprecated_arg("slot_sc", "assay.type.sc", slot_sc)
    if (!missing(slot_sp))
        assay.type.sp <- .deprecated_arg("slot_sp", "assay.type.sp", slot_sp)
    
    # train NMF model
    mod_ls <- trainNMF(
        x = x,
        y = rownames(y),
        groups = groups,
        mgs = mgs,
        n_top = n_top,
        gene_id = gene_id, 
        group_id = group_id, 
        weight_id = weight_id, 
        hvg = hvg, 
        scale = scale,
        verbose = verbose,
        assay.type = assay.type.sc,
        L1_nmf = L1_nmf,
        L2_nmf = L2_nmf,
        tol = tol,
        threads = threads,
        maxit = maxit,
        ...)
    
    # perform deconvolution
    res <- runDeconvolution(
        x = y,
        mod = mod_ls[["mod"]], 
        ref = mod_ls[["topic"]], 
        scale = scale, 
        min_prop = min_prop, 
        verbose = verbose,
        assay.type = assay.type.sp,
        L1_nnls_topics = L1_nnls_topics,
        L2_nnls_topics = L2_nnls_topics,
        L1_nnls_prop = L1_nnls_prop,
        L2_nnls_prop = L2_nnls_prop,
        threads = threads)
    
    # store the results (and the model) in y
    if (!is.null(name)) {
        if (!(is.character(name) && length(name) == 1 &&
            is(y, "SingleCellExperiment")))
            stop("'name' must be a single string, and 'y' a ",
                "SingleCellExperiment or SpatialExperiment to store ",
                "results in.", call. = FALSE)
        return(.store_results(y, res, name, model = mod_ls))
    }

    # return list of NMF model & deconvolution matrix
    list(
        "mat" = res[["mat"]],
        "res_ss" = res[["res_ss"]],
        "NMF" = mod_ls[["mod"]])
    
}

#' @name trainNMF
#' @rdname trainNMF
#' @title train NMF model
#'
#' @aliases trainNMF
#'
#' @description This is the training function used by SPOTLight. This function
#'   takes in single cell expression data, trains the model and learns topic
#'    profiles for each cell type
#' 
#' @param y Null if you want to train the model with all the genes in the SC
#'    data or a character vector with the rownames of the mixture dataset to 
#'    subset the gene set used to the intersection between them.
#' @param x single-cell dataset: a numeric matrix, \code{dgCMatrix},
#'   \code{DelayedMatrix}, or a \code{SummarizedExperiment} such as a
#'   \code{SingleCellExperiment}.
#' @param assay.type name of the assay of \code{x} to use when it is a
#'   \code{SummarizedExperiment}. By default "counts".
#' @param slot_sc Deprecated; use \code{assay.type}.

#' @inheritParams SPOTlight
#'
#' @return a \code{\link{SPOTlightModel}}: a list where the first element
#'   (\code{mod}) is a list with the NMF model information and the second
#'   (\code{topic}) is a matrix containing the topic profiles learnt per
#'   cell type. Topic k (\code{topic_k}) is seeded with the
#'   markers of the k-th cell type in sorted order, i.e. the k-th row of the
#'   topic profile matrix. The model also holds the number of iterations
#'   run (\code{iter}) and the tolerance reached (\code{tol}); a warning is
#'   given when \code{tol} was not reached within \code{maxit}.
#'
#' @author Marc Elosua Bayes & Helena L Crowell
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
#' # Get NMF model
#' res[["mod"]]
#' # Get topic profiles
#' res[["topic"]]
NULL

#' @rdname trainNMF

# Key here to load t & Matrix so sparse matrices can be transposed
#' @importFrom Matrix Matrix t
#' @export
trainNMF <- function(
    x,
    y = NULL,
    groups = NULL,
    mgs,
    n_top = NULL,
    gene_id = "gene",
    group_id = "cluster",
    weight_id = "weight",
    hvg = NULL,
    scale = TRUE,
    verbose = TRUE,
    L1_nmf = 0,
    L2_nmf = 0,
    tol = 1e-05,
    maxit = 100,
    threads = 0,
    assay.type = "counts",
    ...,
    slot_sc) {
    if (!missing(slot_sc))
        assay.type <- .deprecated_arg("slot_sc", "assay.type", slot_sc)
    
    if (is.null(n_top))
        n_top <- max(table(mgs[[group_id]]))
    ids <- c(gene_id, group_id, weight_id)
    
    # convert mgs to dataframe if it is not already
    if (!is.data.frame(mgs)) {
      # check.names=FALSE to ensure the ids specified by the user are unchanged
      mgs <- data.frame(mgs, check.names = FALSE)
    }
    
    stopifnot(
        is.numeric(x) || is(x, "dgCMatrix") ||
            is(x, "SummarizedExperiment") || is(x, "DelayedMatrix"),
        is.character(assay.type), length(assay.type) == 1,
        (is.vector(y) & is.character(y)) | is.null(y),
        is.character(ids), length(ids) == 3, ids %in% names(mgs),
        is.null(groups) | length(groups) == ncol(x),
        is.logical(scale), length(scale) == 1,
        is.logical(verbose), length(verbose) == 1,
        is.numeric(tol), length(tol) == 1)
    .check_penalty(L1_nmf, "L1_nmf")
    .check_penalty(L2_nmf, "L2_nmf")
    .check_count(maxit, "maxit", lower = 1)
    .check_count(threads, "threads")
    
    # Set groups if x is SCE or SE and groups is NULL 
    if (is.null(groups))
        groups <- .set_groups_if_null(x)

    groups <- as.character(groups)

    # Check mgs is a dataframe or conver it to a df
    if (!is.data.frame(mgs)) {
        if (is(mgs, "tibble") || is(mgs, "list")) {
            mgs <- as.data.frame(mgs)
        } else stop("'mgs' should be a 'data.frame'")
    }
    
    # Stop if at least one of the groups doesn't have marker genes
    .check_markers(mgs, groups, group_id, weight_id)

    # Extract expression matrices for x and y
    if (!is.matrix(x) & !is(x, "dgCMatrix"))
        x <- .extract_counts(x, assay.type)
    
    # Make sure matrix is sparse
    # convert matrix to dgCMatrix, 
    # if it is already then nothing is done
    x <- as(x, "dgCMatrix")
    
    # Set y no rownames X if NULL
    if (is.null(y))
        y <- rownames(x)
    
    # select genes in mgs or hvg
    if (!is.null(hvg)) {
        # Select union of genes between markers and HVG
        mod_genes <- union(unique(mgs[[gene_id]]), hvg)
    } else {
        # Select genes from the marker genes only
        mod_genes <- unique(mgs[[gene_id]])
    }

    # Select intersection between interest and present in x (sce) & y (spe)
    mod_genes <- intersect(mod_genes, intersect(rownames(x), y))
    
    # drop features that are undetected in single-cell and/or mixture data
    x <- .filter(x[mod_genes, , drop = FALSE], y)
    
    mgs <- mgs[mgs[[gene_id]] %in% rownames(x), ]
    lost <- setdiff(unique(groups), mgs[[group_id]])
    if (length(lost)) {
        msg <- paste(
            "No marker genes left for %s after keeping genes detected in",
            "both datasets; their topics are seeded without markers.")
        warning(sprintf(msg, toString(sQuote(lost, FALSE))), call. = FALSE)
    }

    # scale to unit variance (optional)
    if (scale) {
        if (verbose) message("Scaling count matrix")
        x <- .scale_uv(x)
    }

    # capture start time
    t0 <- Sys.time()

    # set model rank to number of groups
    rank <- length(unique(groups))

    # Get seeding matrices
    if (verbose) message("Seeding NMF model...")
    hw <- .init_nmf(x, groups, mgs, n_top, gene_id, group_id, weight_id)
    # w_init <- .init_nmf(x, groups, mgs, n_top, gene_id, group_id, weight_id)
    
    if (verbose) message("Training NMF model...") 
    
    # call to C++ routine
    mod <- run_nmf(x, t(x), tol, maxit, verbose, L1_nmf, L2_nmf, threads, t(hw$W))
    if (mod$tol > tol) {
        msg <- "The NMF did not converge in maxit = %d iterations (%s)."
        hint <- sprintf("tolerance %.2e > tol = %.0e; increase 'maxit'",
            mod$tol, tol)
        warning(sprintf(msg, maxit, hint), call. = FALSE)
    }
    
    # Change nmfX to topic_X
    colnames(mod$w) <- paste0("topic_", seq_len(ncol(mod$w)))
    rownames(mod$h) <- paste0("topic_", seq_len(nrow(mod$h)))
    rownames(mod$w) <- rownames(x)
    colnames(mod$h) <- colnames(x)

    
    # capture stop time
    t1 <- Sys.time()

    # print runtimes
    if (verbose) {
        dt <- round(difftime(t1, t0, units = "mins"), 2)
        message("Time for training: ", dt, "min")
    }

    # Extract NMFfit to list for consistency with RcppML
    # mod <- .extract_nmf(mod, hw$W)
    
    # get topic profiles per cell type
    topic <- .topic_profiles(mod, groups)

    params <- list(
        n_top = n_top, scale = scale, hvg = length(hvg),
        L1_nmf = L1_nmf, L2_nmf = L2_nmf, tol = tol, maxit = maxit,
        n_cells = table(groups))
    return(.SPOTlightModel(mod, topic, params))
}

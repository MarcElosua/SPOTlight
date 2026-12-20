#' @importFrom methods as is
#' @importFrom sparseMatrixStats rowSds
.scale_uv <- function(x) {
    # Scale by gene (each row by its sd) for unit variance
    x / .gene_sds(x)
}

# Standard deviation of each gene (row), named by gene
.gene_sds <- function(x) {
    if (ncol(x) < 2)
        stop("Scaling to unit variance needs at least 2 columns (cells or ",
            "spots); got ", ncol(x), ". Use scale = FALSE, or pass the ",
            "'scale' returned by an earlier runDeconvolution() call.")
    sds <- rowSds(x, na.rm = TRUE)
    # A gene with the same value everywhere has sd 0: leave it unscaled
    # rather than dividing by 0.
    sds[sds == 0] <- 1
    names(sds) <- rownames(x)
    sds
}

# Set proportions below 'min_prop' to 0 and rescale each column (mixture) to
# sum to 1. The largest proportion of a mixture is always kept, so a high
# threshold cannot empty a mixture. Columns that are all NaN (no signal)
# stay NaN.
.threshold_props <- function(x, min_prop) {
    if (min_prop <= 0)
        return(x)
    drop <- !is.na(x) & x < min_prop
    top <- cbind(max.col(t(replace(x, is.na(x), -Inf)), "first"),
        seq_len(ncol(x)))
    drop[top] <- FALSE
    x[drop] <- 0
    prop.table(x, 2)
}

# Check that every group has markers and that the weights can seed a
# non-negative factorization
.check_markers <- function(mgs, groups, group_id, weight_id) {
    miss <- setdiff(unique(groups), mgs[[group_id]])
    if (length(miss)) {
        msg <- "No marker genes in 'mgs' for %d group(s): %s."
        stop(sprintf(msg, length(miss), toString(sQuote(miss, FALSE))),
            call. = FALSE)
    }
    w <- mgs[[weight_id]]
    if (!is.numeric(w) || anyNA(w) || any(w < 0)) {
        msg <- paste(
            "Marker weights (column '%s' of 'mgs') must be non-negative",
            "numbers without NAs, as they seed the non-negative factorization.",
            "Use e.g. an AUC or -log10(p-value), not a log fold-change.")
        stop(sprintf(msg, weight_id), call. = FALSE)
    }
    invisible(TRUE)
}

# Store deconvolution results in a SingleCellExperiment (or subclass):
# proportions as a reducedDim, residuals in colData, scaling in metadata
#' @importFrom SingleCellExperiment reducedDim<-
.store_results <- function(x, res, name, model = NULL) {
    .test_installed(c("SummarizedExperiment", "S4Vectors"))
    mat <- res$mat[colnames(x), , drop = FALSE]
    reducedDim(x, name) <- mat
    x[[paste0(name, "_res_ss")]] <- unname(res$res_ss[colnames(x)])
    md <- S4Vectors::metadata(x)
    md[[name]] <- list(scale = res$scale, model = model)
    S4Vectors::metadata(x) <- md
    x
}

# Map a deprecated argument onto its replacement, with a warning
.deprecated_arg <- function(old, new, value) {
    warning(sprintf("'%s' is deprecated; use '%s' instead.", old, new),
        call. = FALSE)
    value
}

# Check that x is a single whole number >= lower
.check_count <- function(x, name, lower = 0) {
    ok <- is.numeric(x) && length(x) == 1 && !is.na(x) &&
        x == round(x) && x >= lower && x <= .Machine$integer.max
    if (!ok)
        stop(sprintf("'%s' must be a single whole number >= %d; got %s.",
            name, lower, paste(format(x), collapse = ", ")), call. = FALSE)
    invisible(TRUE)
}

# Check that a penalty passed to the NMF or NNLS solver lies in [0, 1).
# The C++ solvers multiply the Gram diagonal by (1 - L2), so L2 = 1 would
# divide by zero.
.check_penalty <- function(x, name) {
    ok <- is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 0 && x < 1
    if (!ok)
        stop(sprintf("'%s' must be a single number in [0, 1); got %s.",
            name, paste(format(x), collapse = ", ")), call. = FALSE)
    invisible(TRUE)
}

#' @importFrom Matrix Matrix
.init_nmf <- function(x,
    groups,
    mgs,
    n_top = NULL,
    gene_id = "gene",
    group_id = "cluster",
    weight_id = "weight") {
    # check validity of input arguments
    if (is.null(n_top)) {
        n_top <- max(table(mgs[[group_id]]))
    }
    stopifnot(
        is.character(gene_id), length(gene_id) == 1,
        is.character(group_id), length(group_id) == 1,
        is.character(weight_id), length(weight_id) == 1,
        c(gene_id, group_id, weight_id) %in% names(mgs),
        is.numeric(n_top), length(n_top) == 1, round(n_top) == n_top)

    ng <- nrow(x)
    nc <- ncol(x)
    # Same order as split(), used by .topic_profiles(): topic k is seeded
    # with the k-th cell type in sorted order.
    names(ks) <- ks <- levels(factor(groups))

    # subset 'n_top' features
    mgs <- split(mgs, mgs[[group_id]])
    mgs <- lapply(mgs, function(df) {
        o <- order(df[[weight_id]], decreasing = TRUE)
        n <- ifelse(nrow(df) < n_top, nrow(df), n_top)
        df[o, ][seq_len(n), ]
    })

    # W is of dimension (#groups)x(#features) with W(i,j)
    # equal to weight if j is marker for i, and ~0 otherwise
    W <- vapply(ks, function(k) {
        w <- numeric(ng) + 1e-12
        names(w) <- rownames(x)
        ws <- mgs[[k]][[weight_id]]
        w[mgs[[k]][[gene_id]]] <- ws
        return(w)
    }, numeric(ng))
    
    # H is of dimension (#groups)x(#samples) with H(i,j)
    # equal to 1 if j is in i, and ~0 otherwise
    cs <- split(seq_len(nc), groups)
    H <- t(vapply(ks, function(k) {
        h <- numeric(nc) + 1e-12
        h[cs[[k]]] <- 1
        return(h)
    }, numeric(nc)))
    
    tp <- paste0("topic_", seq_len(length(ks)))
    dimnames(W) <- list(rownames(x), tp)
    dimnames(H) <- list(tp, colnames(x))
    return(list("W" = W, "H" = H))
}

#' Filter features from expression matrix
#'
#' Remove undetected features and optionally keep only shared features
#' between the expression matrix and a reference set of features.
#'
#' @param x Expression matrix to filter
#' @param y Vector of feature names to keep (optional)
#'
#' @return Filtered expression matrix
#'
#' @details This function:
#' \itemize{
#' \item Removes features with zero expression across all samples
#' \item Optionally filters to keep only features present in both datasets
#' \item Ensures a minimum of 10 features remain after filtering
#' }
#'
#' @importFrom Matrix Matrix rowSums
.filter <- function(x, y) {
    # remove undetected features
    .fil <- function(.) {
        i <- rowSums(.) > 0
        .[i, , drop = FALSE]
    }
    x <- .fil(x)
    
    # keep only shared features
    if (!is.null(y))
        x <- x[intersect(rownames(x), y), , drop = FALSE]
    
    if (nrow(x) < 10) {
        stop(
            "Insufficient number of features shared",
            " between single-cell and mixture dataset.")
    }
    return(x)
}


#' @importFrom sparseMatrixStats colMedians
.topic_profiles <- function(mod, groups) {
    # Treat mod differently if it comes from NMF or RcppML
    df <- data.frame(t(mod$h))
    dfs <- split(df, groups)
    res <- vapply(
        dfs, function(df)
            colMedians(as.matrix(df)),
        numeric(ncol(df))
    )
    rownames(res) <- paste0("topic_", seq_len(nrow(res)))
    return(t(res))
}


#' @importFrom sparseMatrixStats rowSums2
.pred_hp <- function(
        x, mod, scale = TRUE, verbose = TRUE,
        L1_nnls = 0, L2_nnls = 0, threads = 0
    ) {
    W <- mod$w
    if (is.numeric(scale)) {
        # Reuse a stored gene scaling: same genes and same scale for every
        # batch of mixtures, so a mixture's estimate does not depend on the
        # other mixtures passed with it.
        gi <- intersect(names(scale), rownames(W))
        miss <- setdiff(gi, rownames(x))
        if (length(miss))
            stop(sprintf("%d gene(s) of 'scale' are missing from 'x', e.g. %s.",
                length(miss), sQuote(miss[1], FALSE)))
        sds <- scale[gi]
    } else {
        # remove all genes that are all 0s
        g0 <- rowSums2(x) > 0
        # Return a warning about genes being removed
        if (!all(g0) & verbose)
            message("Removing genes in mixture matrix that are all 0s")
        x <- x[g0, , drop = FALSE]
        # Subset to shared genes between SP and SC
        if (verbose)
            message("Keep intersection of genes between W and mixture matrix")
        gi <- intersect(rownames(W), rownames(x))
        sds <- NULL
    }
    x <- x[gi, , drop = FALSE]
    W <- W[gi, , drop = FALSE]
    
    # Check there are enough shared features
    if (nrow(x) < 10) {
        stop(
            "Insufficient number of features, <10, shared",
            " between trained model and mixture dataset.")
    }
    if (isTRUE(scale))
        sds <- .gene_sds(x)
    if (!is.null(sds))
        x <- x / sds
    
    # NNLS projection of each mixture onto the topics
    y <- predict_nmf(as(x, "dgCMatrix"), t(W), L1_nnls, L2_nnls, threads)
    
    # Assign names
    rownames(y) <- rownames(mod$h)
    colnames(y) <- colnames(x)
    # Keep the gene scaling used, so later batches can reuse it
    attr(y, "scale") <- sds
    return(y)
}

# Test if a package is installed
# x is a stringr or vector of strings of packages names
# to test if they are installed
.test_installed <- function(x) {
    # Check which packages aren't installed
    t <- vapply(x, function(i)
        isFALSE(requireNamespace(i, quietly = TRUE)), numeric(1))
    x <- x[t == 1]

    if (length(x) > 0) {
        x <- paste(x, collapse = ", ")
        stop("Please install package/s: ", x)
    }
}

# Helper function to substitute the S4 method.
# This function takes in an object of class accepted in SPOTlight, it
# extracts the count/expression matrix specified and returns a matrix
.extract_counts <- function(x, assay.type = "counts") {
    # Iterate over all the accepted classes and return expression matrix

    # Extract count matrix from object (SummarizedExperiment and subclasses,
    # e.g. SingleCellExperiment and SpatialExperiment)
    if (is(x, "SummarizedExperiment")) {
        .test_installed(c("SummarizedExperiment"))
        an <- SummarizedExperiment::assayNames(x)
        if (!assay.type %in% an)
            stop(sprintf("Assay '%s' not found; available assays: %s.",
                assay.type, if (length(an)) toString(an) else "none"),
                call. = FALSE)
        if (is.null(colnames(x)))
            stop("'x' needs column names (cell or spot IDs).", call. = FALSE)
        x <- SummarizedExperiment::assay(x, assay.type)
    }
    
    # Process expression matrix
    if (is(x, "DelayedMatrix")) {
        # Convert to matrix
        rn <- rownames(x)
        cn <- colnames(x)
        x <- Matrix(x, sparse = TRUE, nrow = nrow(x), ncol = ncol(x))
        rownames(x) <- rn
        colnames(x) <- cn
    } else if (is(x, "dgCMatrix") | is.matrix(x)) {
        x
    } else {
        stop("Couldn't extract counts. 'x' must be a SummarizedExperiment ",
            "(e.g. SingleCellExperiment, SpatialExperiment), matrix, ",
            "DelayedMatrix or dgCMatrix.")
    }
    return(x)
    
}

# Take an array representing an image and plot it with ggplot2
#' @import ggplot2
#' @importFrom grid rasterGrob unit
.plot_image <- function(x) {
    # Check necessary packages are installed and if not STOP
    .test_installed(c("grid", "ggplot2"))
    
    x <- grid::rasterGrob(x,
        interpolate = FALSE,
        width = grid::unit(1, "npc"),
        height = grid::unit(1, "npc"))
    
    ggplot() +
        annotation_custom(
            grob = x,
            xmin = 0,
            xmax = ncol(x$raster),
            ymin = 0,
            ymax = nrow(x$raster)) + 
        coord_fixed(
            xlim = c(0, ncol(x$raster)),
            ylim = c(0, nrow(x$raster))) + 
        theme_void()
        # theme_classic()
}

# Extract image and convert it to array from allowed classes
.extract_image <- function(x, slice = NULL, image_id = NULL) {
    # Iterate over all the accepted classes and convert the image to array
    if (is.character(x)) {
        .test_installed(c("jpeg", "png"))
        
        # Check if the file exists
        stopifnot(file.exists(x))
        
        # Check the file is in the right format
        typ <- c("jpg", "jpeg", "png")
        pat <- paste0(".", typ, "$")
        idx <- vapply(pat, grepl, x = x, logical(1), ignore.case = TRUE)
        if (!any(idx)) {
            stop("'x' should be of file type JPG, JPEG or PNG")
        }
        
        # Read file
        x <- switch(typ[idx],
            png = png::readPNG(x),
            jpeg::readJPEG(x))
        
    } else if (is(x, "SpatialExperiment")) {

        .test_installed(c("SpatialExperiment"))
        
        # Stop if there are no images or the sample/image doesn't exist
        if (is.null(SpatialExperiment::getImg(x)))
            stop("'x' has no images.")
        sel <- .select_image(x, slice, image_id)

        # Convert to raster
        x <- SpatialExperiment::imgRaster(
            x, sample_id = sel$slice, image_id = sel$image_id)
        x <- as.matrix(x)
    } else {
        stop("Couldn't extract image, See ?plotImage for valid image inputs.")
    }
    return(x)
}

# When assigning cells to groups in trainNMF and SPOTlight if groups is set to
# NULL use the cell identities/labels. If it is not a Seurat or SCE return error
#' @importFrom SingleCellExperiment colLabels
.set_groups_if_null <- function(x) {

    ## SCE ##
    if (is(x, "SingleCellExperiment")) {
        # Extract idents
        idents <- SingleCellExperiment::colLabels(x)
        if (is.null(idents)) {
            stop("SingleCellExperiment::colLabels(x) is NULL")
        } else {
            warning("Grouping cells into celltypes
                    by SingleCellExperiment::colLabels(x)")
            groups <- as.character(idents)
        }
    ## other ##
    } else {
        stop("Parameter groups needs to be defined.")
    }
    groups
}

set.seed(321)
# mock up some single-cell, mixture & marker data
sce <- mockSC(ng = 200, nc = 10, nt = 3)
spe <- mockSP(sce)
mgs <- getMGS(sce)
# Create SpatialExperiment
spe1 <- SpatialExperiment::SpatialExperiment(
    assay = list(counts = SingleCellExperiment::counts(spe)),
    colData = SummarizedExperiment::colData(spe))

# Function to run the checks
.checks <- function(res, sce) {
    mtr <- res[[1]]
    rss <- res[[2]]
    mod <- res[[3]]
    expect_type(res, "list")
    expect_true(is.matrix(mtr))
    expect_type(rss, "double")
    expect_type(mod, "list")
    expect_identical(ncol(mtr), length(unique(sce$type)))
    expect_identical(sort(colnames(mtr)), sort(unique(as.character(sce$type))))
    expect_identical(nrow(mtr), length(rss))
    expect_identical(sort(rownames(mtr)), sort(names(rss)))
}

# .checks <- function(res, sce) {
#     mod <- res[[1]]
#     mtr <- res[[2]]
#     expect_type(res, "list")
#     expect_true(is.matrix(mtr))
#     expect_type(mod, "list")
#     expect_identical(ncol(mtr), length(unique(sce$type)))
#     expect_identical(nrow(mtr), ncol(mod$w))
#     expect_identical(nrow(mtr), nrow(mod$h))
# }

# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ----  Check SPOTlight x, y inputs  -------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# .SPOTlight with SCE ----
test_that("SPOTlight x SCE rcpp", {
    res <- SPOTlight(
        x = sce,
        y = as.matrix(counts(spe)),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    
    .checks(res, sce)
})

# .SPOTlight with SPE ----
test_that("SPOTlight x SCE spatial rcpp", {
    res <- SPOTlight(
        x = as.matrix(counts(sce)),
        y = spe,
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )

    .checks(res, sce)
})

# .SPOTlight with SPE ----
test_that("SPOTlight x SCE spatial rcpp", {
    res <- SPOTlight(
        x = as.matrix(counts(sce)),
        y = spe1,
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    
    .checks(res, sce)
})

# .SPOTlight with sparse matrix sc ----
test_that("SPOTlight x dgCMatrix SC rcpp", {
    res <- SPOTlight(
        x = Matrix::Matrix(counts(sce), sparse = TRUE),
        y = as.matrix(counts(spe)),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    .checks(res, sce)
})

# .SPOTlight with sparse matrix sp ----
test_that("SPOTlight x dgCMatrix SP rcpp", {
    res <- SPOTlight(
        x = as.matrix(counts(sce)),
        y = Matrix::Matrix(counts(spe), sparse = TRUE),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )

    .checks(res, sce)
})

# .SPOTlight with sparse matrix sc ----
test_that("SPOTlight x DelayedMatrix SC rcpp", {
    res <- SPOTlight(
        x = DelayedArray::DelayedArray(counts(sce)),
        y = as.matrix(counts(spe)),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    .checks(res, sce)
})

# .SPOTlight with sparse matrix sp ----
test_that("SPOTlight x DelayedMatrix SP rcpp", {
    res <- SPOTlight(
        x = as.matrix(counts(sce)),
        y = DelayedArray::DelayedArray(counts(sce)),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )

    .checks(res, sce)
})

# .SPOTlight with matrices in both ----
test_that("SPOTlight x matrices rcpp", {
    res <- SPOTlight(
        x = as.matrix(counts(sce)),
        y = as.matrix(counts(spe)),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )

    .checks(res, sce)
})

# .SPOTlight with matrices in both and HVG----
test_that("SPOTlight x hvg rcpp", {
    res <- SPOTlight(
        x = as.matrix(counts(sce)),
        y = as.matrix(counts(spe)),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene",
        hvg = row.names(sce)[seq_len(50)]
    )

    .checks(res, sce)
})


# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ----  Check SPOTlight x, y inputs with NMF  ----------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# .SPOTlight with SCE ----
# test_that("SPOTlight x SCE NMF", {
#     res <- SPOTlight(
#         x = sce,
#         y = as.matrix(counts(spe)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with SPE ----
# test_that("SPOTlight x SCE spatial NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = spe,
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with SPE ----
# test_that("SPOTlight x SCE spatial NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = spe1,
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with Seurat SC ----
# test_that("SPOTlight x SEC NMF", {
#     res <- SPOTlight(
#         x = sec,
#         y = as.matrix(counts(spe)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with Seurat SP ----
# test_that("SPOTlight x SEP NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = spe,
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with sparse matrix sc ----
# test_that("SPOTlight x dgCMatrix SC NMF", {
#     res <- SPOTlight(
#         x = Matrix::Matrix(counts(sce), sparse = TRUE),
#         y = as.matrix(counts(spe)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     .checks(res, sce)
# })
# 
# # .SPOTlight with sparse matrix sp ----
# test_that("SPOTlight x dgCMatrix SP NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = Matrix::Matrix(counts(spe), sparse = TRUE),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with sparse matrix sc ----
# test_that("SPOTlight x DelayedMatrix SC NMF", {
#     res <- SPOTlight(
#         x = DelayedArray::DelayedArray(counts(sce)),
#         y = as.matrix(counts(spe)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     .checks(res, sce)
# })
# 
# # .SPOTlight with sparse matrix sp ----
# test_that("SPOTlight x DelayedMatrix SP NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = DelayedArray::DelayedArray(counts(sce)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with matrices in both ----
# test_that("SPOTlight x matrices NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = as.matrix(counts(spe)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene"
#     )
#     
#     .checks(res, sce)
# })
# 
# # .SPOTlight with matrices in both and HVG----
# test_that("SPOTlight x hvg NMF", {
#     res <- SPOTlight(
#         x = as.matrix(counts(sce)),
#         y = as.matrix(counts(spe)),
#         groups = sce$type,
#         pnmf = "NMF",
#         mgs = mgs,
#         weight_id = "weight",
#         group_id = "type",
#         gene_id = "gene",
#         hvg = row.names(sce)[seq_len(50)]
#     )
#     
#     .checks(res, sce)
# })
# 

# ------------------------------------------------------------------------------
# ----  SummarizedExperiment input and assay.type  -----------------------------
# ------------------------------------------------------------------------------
test_that("SPOTlight() accepts any SummarizedExperiment and assay.type", {
    args <- list(groups = sce$type, mgs = mgs, weight_id = "weight",
        group_id = "type", gene_id = "gene", verbose = FALSE)
    ref <- do.call(SPOTlight, c(list(x = sce, y = spe), args))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(raw = counts(spe)))
    sc2 <- sce
    SummarizedExperiment::assay(sc2, "raw") <- counts(sce)
    res <- do.call(SPOTlight, c(list(x = sc2, y = se,
        assay.type.sc = "raw", assay.type.sp = "raw"), args))
    expect_equal(res$mat, ref$mat)
    expect_error(
        do.call(SPOTlight, c(list(x = sce, y = se), args)),
        "Assay 'counts' not found; available assays: raw")
})

test_that("slot arguments are deprecated but still work", {
    args <- list(groups = sce$type, mgs = mgs, weight_id = "weight",
        group_id = "type", gene_id = "gene", verbose = FALSE)
    ref <- do.call(SPOTlight, c(list(x = sce, y = spe), args))
    expect_warning(
        res <- do.call(SPOTlight, c(list(x = sce, y = spe,
            slot_sc = "counts"), args)),
        "'slot_sc' is deprecated; use 'assay.type.sc' instead.", fixed = TRUE)
    expect_equal(res$mat, ref$mat)
    expect_warning(do.call(SPOTlight, c(list(x = sce, y = spe,
        slot_sp = "counts"), args)), "slot_sp", fixed = TRUE)
    mod <- do.call(trainNMF, c(list(x = sce, y = rownames(spe)), args))
    expect_warning(do.call(trainNMF, c(list(x = sce, y = rownames(spe),
        slot_sc = "counts"), args)), "slot_sc", fixed = TRUE)
    expect_warning(
        runDeconvolution(spe, mod$mod, mod$topic, slot = "counts",
            verbose = FALSE),
        "'slot' is deprecated; use 'assay.type' instead.", fixed = TRUE)
})

# ------------------------------------------------------------------------------
# ----  Storing results in the object  -----------------------------------------
# ------------------------------------------------------------------------------
test_that("results can be stored in the mixture object", {
    args <- list(groups = sce$type, mgs = mgs, weight_id = "weight",
        group_id = "type", gene_id = "gene", verbose = FALSE)
    ref <- do.call(SPOTlight, c(list(x = sce, y = spe), args))
    out <- do.call(SPOTlight, c(list(x = sce, y = spe, name = "SPOTlight"),
        args))
    expect_s4_class(out, "SingleCellExperiment")
    expect_identical(colnames(out), colnames(spe))
    expect_equal(SingleCellExperiment::reducedDim(out, "SPOTlight"),
        ref$mat[colnames(spe), ])
    expect_equal(out$SPOTlight_res_ss, unname(ref$res_ss[colnames(spe)]))
    md <- S4Vectors::metadata(out)$SPOTlight
    expect_s4_class(md$model, "SPOTlightModel")
    expect_true(is.numeric(md$scale))
    # existing metadata is kept
    expect_identical(S4Vectors::metadata(out)$props,
        S4Vectors::metadata(spe)$props)
    # runDeconvolution() stores the same, under any name
    dec <- runDeconvolution(spe, md$model, name = "decon", verbose = FALSE)
    expect_equal(SingleCellExperiment::reducedDim(dec, "decon"),
        SingleCellExperiment::reducedDim(out, "SPOTlight"))
    expect_error(
        runDeconvolution(counts(spe), md$model, name = "x", verbose = FALSE),
        "'name' must be a single string")
    expect_error(
        do.call(SPOTlight, c(list(x = sce, y = counts(spe), name = "x"),
            args)),
        "'name' must be a single string")
})

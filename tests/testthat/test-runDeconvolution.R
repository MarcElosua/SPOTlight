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
.checks <- function(decon, sce, spe) {
    mtr <- decon[[1]]
    rss <- decon[[2]]
    expect_is(decon, "list")
    expect_is(mtr, "matrix")
    expect_is(rss, "numeric")
    expect_identical(ncol(mtr), length(unique(sce$type)))
    expect_identical(sort(colnames(mtr)), sort(unique(as.character(sce$type))))
    expect_identical(nrow(mtr), length(rss))
    expect_identical(sort(rownames(mtr)), sort(names(rss)))
    
    dif <- rowSums((mtr - S4Vectors::metadata(spe)$props)^2)
    median_ss <- median(dif)
    mean_ss <- mean(dif)
    expect_true(mean_ss < 0.1 & median_ss < 0.1)
}

# Train NMF
res <- trainNMF(
    x = as.matrix(counts(sce)),
    y = rownames(spe),
    groups = sce$type,
    mgs = mgs,
    weight_id = "weight",
    group_id = "type",
    gene_id = "gene"
)
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ----  Check runDeconvolution x, y inputs  ------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# runDeconvolution with SCE ----
test_that("runDeconvolution x SCE", {
    decon <- runDeconvolution(
        x = spe,
        mod = res[["mod"]],
        ref = res[["topic"]]
    )
    
    .checks(decon, sce, spe)
})

test_that("runDeconvolution x SPE", {
    decon <- runDeconvolution(
        x = spe1,
        mod = res[["mod"]],
        ref = res[["topic"]]
    )
    
    .checks(decon, sce, spe)
})


# runDeconvolution with sparse matrix sp ----
test_that("runDeconvolution x dgCMatrix SP", {
    decon <- runDeconvolution(
        x = Matrix::Matrix(counts(spe), sparse = TRUE),
        mod = res[["mod"]],
        ref = res[["topic"]]
    )
    
    .checks(decon, sce, spe)
})

# runDeconvolution with sparse matrix sp ----
test_that("runDeconvolution x DelayedMatrix SP", {
    decon <- runDeconvolution(
        x = DelayedArray::DelayedArray(counts(spe)),
        mod = res[["mod"]],
        ref = res[["topic"]]
    )
    
    .checks(decon, sce, spe)
})

# runDeconvolution with matrices in both ----
test_that("runDeconvolution x matrices", {
    decon <- runDeconvolution(
        x = as.matrix(counts(spe)),
        mod = res[["mod"]],
        ref = res[["topic"]]
    )
    
    .checks(decon, sce, spe)
})


# ------------------------------------------------------------------------------
# ----  Edge cases  ------------------------------------------------------------
# ------------------------------------------------------------------------------
test_that("runDeconvolution handles a single mixture", {
    one <- as.matrix(counts(spe))[, 1, drop = FALSE]
    # Unit-variance scaling is undefined for one column: clear error
    expect_error(
        runDeconvolution(one, res[["mod"]], res[["topic"]], verbose = FALSE),
        "at least 2 columns")
    decon <- runDeconvolution(
        one, res[["mod"]], res[["topic"]], scale = FALSE, verbose = FALSE)
    expect_identical(dim(decon$mat), c(1L, length(unique(sce$type))))
    expect_identical(rownames(decon$mat), colnames(one))
    expect_equal(sum(decon$mat), 1)
})

test_that(".scale_uv() leaves constant genes finite", {
    x <- matrix(c(1, 1, 1, 0, 2, 4), nrow = 2, byrow = TRUE,
        dimnames = list(c("g1", "g2"), c("a", "b", "c")))
    y <- .scale_uv(x)
    expect_true(all(is.finite(y)))
    expect_identical(y["g1", ], x["g1", ])
    expect_equal(stats::sd(y["g2", ]), 1)
})

test_that("NNLS penalties outside [0, 1) are rejected", {
    run <- function(...) runDeconvolution(
        spe, res[["mod"]], res[["topic"]], verbose = FALSE, ...)
    for (arg in c("L1_nnls_topics", "L2_nnls_topics",
        "L1_nnls_prop", "L2_nnls_prop")) {
        for (bad in list(1, -0.1, NA_real_, c(0.1, 0.2), "0.1")) {
            args <- stats::setNames(list(bad), arg)
            expect_error(do.call(run, args), arg, fixed = TRUE)
        }
    }
    # Values inside the range give finite proportions
    decon <- run(L2_nnls_prop = 0.5, L1_nnls_topics = 0.1)
    expect_true(all(is.finite(decon$mat)))
})

test_that("predict_nmf() rejects penalties outside [0, 1)", {
    a <- as(as.matrix(counts(spe))[rownames(res$mod$w), ], "dgCMatrix")
    expect_error(predict_nmf(a, t(res$mod$w), 0, 1, 1), "[0, 1)", fixed = TRUE)
})

test_that("runDeconvolution() applies min_prop", {
    run <- function(m) runDeconvolution(
        spe, res[["mod"]], res[["topic"]], min_prop = m, verbose = FALSE)
    m0 <- run(0)$mat
    m1 <- run(0.2)$mat
    # small proportions are zeroed, rows still sum to 1
    expect_true(any(m0 > 0 & m0 < 0.2))
    expect_true(all(m1 == 0 | m1 >= 0.2))
    expect_equal(unname(rowSums(m1)), rep(1, nrow(m1)))
    # proportions that are kept keep their ratios
    i <- which(m1[1, ] > 0)
    expect_equal(m1[1, i] / sum(m1[1, i]), m0[1, i] / sum(m0[1, i]))
    # residuals do not depend on the threshold
    expect_equal(run(0)$res_ss, run(0.2)$res_ss)
    # a threshold above every proportion keeps the largest one
    m9 <- run(0.99)$mat
    expect_true(all(rowSums(m9 == 1) == 1))
    expect_identical(max.col(m9), max.col(m0))
})

test_that(".threshold_props() keeps NaN mixtures and is a no-op at 0", {
    x <- cbind(a = c(0.6, 0.3, 0.1), b = NaN, c = c(0.02, 0.48, 0.5))
    expect_identical(.threshold_props(x, 0), x)
    y <- .threshold_props(x, 0.05)
    expect_true(all(is.nan(y[, "b"])))
    expect_equal(y[, "c"], c(0, 0.48, 0.5) / 0.98)
    expect_equal(y[, "a"], x[, "a"])
})

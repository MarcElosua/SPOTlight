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
    expect_type(decon, "list")
    expect_true(is.matrix(mtr))
    expect_type(rss, "double")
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

# ------------------------------------------------------------------------------
# ----  Accuracy with an unbalanced reference  ---------------------------------
# ------------------------------------------------------------------------------
# The reference topic profiles are scaled to unit sum per topic in
# runDeconvolution(). This test locks that in: with 15 to 200 cells per type,
# leaving the profiles unscaled roughly triples the error.
.sim_ref <- function(ng, ncs) {
    y <- do.call(cbind, lapply(ncs, function(n) {
        mu <- 2^stats::runif(ng, 2, 10)
        matrix(stats::rnbinom(ng * n, mu = mu, size = 1 / (0.5 + 100 / mu)),
            nrow = ng)
    }))
    dimnames(y) <- list(paste0("gene", seq_len(ng)),
        paste0("cell", seq_len(ncol(y))))
    sc <- SingleCellExperiment::SingleCellExperiment(list(counts = y))
    sc$type <- rep(paste0("type", seq_along(ncs)), ncs)
    sc
}
.sim_spots <- function(sc, ns) {
    types <- sort(unique(sc$type))
    sim <- replicate(ns, {
        ty <- sample(types, sample(2:8, 1), replace = TRUE)
        cs <- vapply(ty, function(t) sample(which(sc$type == t), 1), 1L)
        list(rowSums(counts(sc)[, cs, drop = FALSE]),
            c(table(factor(ty, types))) / length(ty))
    })
    y <- do.call(cbind, sim[1, ])
    colnames(y) <- paste0("spot", seq_len(ns))
    list(y = y, props = do.call(rbind, sim[2, ]))
}

test_that("deconvolution stays accurate with an unbalanced reference", {
    rmse <- vapply(1:3, function(seed) {
        set.seed(seed)
        sc <- .sim_ref(200, c(15, 50, 100, 200))
        sp <- .sim_spots(sc, 100)
        fit <- trainNMF(sc, rownames(sp$y), groups = sc$type,
            mgs = getMGS(sc), group_id = "type", verbose = FALSE)
        dec <- runDeconvolution(
            sp$y, fit$mod, fit$topic, min_prop = 0, verbose = FALSE)
        truth <- sp$props[, colnames(dec$mat)]
        # the same fit without the per-topic scaling of the reference
        mat <- .pred_hp(sp$y, fit$mod, verbose = FALSE)
        p <- predict_nmf(as(mat, "dgCMatrix"), fit$topic, 0, 0, 0)
        raw <- t(prop.table(p, 2))
        c(current = sqrt(mean((dec$mat - truth)^2)),
            unscaled = sqrt(mean((raw - truth)^2)))
    }, numeric(2))
    expect_true(all(rmse["current", ] < 0.1))
    expect_lt(mean(rmse["current", ]), 0.08)
    expect_true(all(rmse["current", ] < rmse["unscaled", ] / 2))
})

test_that("a stored gene scaling makes batches independent", {
    y <- as.matrix(counts(spe))
    full <- runDeconvolution(y, res$mod, res$topic, verbose = FALSE)
    expect_true(is.numeric(full$scale) && !is.null(names(full$scale)))
    expect_true(all(names(full$scale) %in% rownames(res$mod$w)))
    # The same spots in two batches, each scaled by the full-data scaling
    i <- seq_len(10)
    b1 <- runDeconvolution(y[, i], res$mod, res$topic,
        scale = full$scale, verbose = FALSE)
    b2 <- runDeconvolution(y[, -i], res$mod, res$topic,
        scale = full$scale, verbose = FALSE)
    expect_equal(rbind(b1$mat, b2$mat), full$mat)
    expect_equal(c(b1$res_ss, b2$res_ss), full$res_ss)
    expect_identical(b1$scale, full$scale)
    # A single spot works with a stored scaling
    one <- runDeconvolution(y[, 1, drop = FALSE], res$mod, res$topic,
        scale = full$scale, verbose = FALSE)
    expect_equal(one$mat, full$mat[1, , drop = FALSE])
    # Without it, the estimate depends on the batch
    alone <- runDeconvolution(y[, i], res$mod, res$topic, verbose = FALSE)
    expect_false(isTRUE(all.equal(alone$mat, full$mat[i, ])))
    # scale = FALSE returns no scaling; bad scalings are rejected
    expect_null(runDeconvolution(y, res$mod, res$topic, scale = FALSE,
        verbose = FALSE)$scale)
    expect_error(runDeconvolution(y, res$mod, res$topic,
        scale = unname(full$scale), verbose = FALSE))
    g <- names(full$scale)[1]
    expect_error(runDeconvolution(y[rownames(y) != g, ], res$mod, res$topic,
        scale = full$scale, verbose = FALSE), "missing from 'x'")
})

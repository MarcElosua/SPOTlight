library(SPOTlight)
library(SingleCellExperiment)
# library(RcppML)
set.seed(321)
# mock up some single-cell, mixture & marker data
sce <- mockSC(ng = 200, nc = 10, nt = 3)
spe <- mockSP(sce)
mgs <- getMGS(sce)

# Function to run the checks
.checks <- function(decon, sce) {
    mtr <- decon[[1]]
    rss <- decon[[2]]
    expect_type(decon, "list")
    expect_true(is.matrix(mtr))
    expect_type(rss, "double")
    expect_identical(ncol(mtr), length(unique(sce$type)))
    expect_identical(nrow(mtr), length(rss))
}

###############################
#### Run SPOTlight wrapper ####
###############################
set.seed(687)
res1 <- SPOTlight(
    x = counts(sce),
    y = counts(spe),
    groups = sce$type,
    mgs = mgs,
    weight_id = "weight",
    group_id = "type",
    gene_id = "gene",
    pnmf = "NMF"
)

################################
#### Run SPOTlight by steps ####
################################
set.seed(687)
# Train NMF
mod_ls <- trainNMF(
    x = counts(sce),
    y = rownames(spe),
    groups = sce$type,
    mgs = mgs,
    weight_id = "weight",
    group_id = "type",
    gene_id = "gene"
)

res2 <- runDeconvolution(
    x = spe,
    mod = mod_ls[["mod"]],
    ref = mod_ls[["topic"]]
)

# NMF ----
test_that("SPOTlight vs SPOTlight-steps", {

    # basis and coef should be the same between SPOTlight and SPOTlight-steps
    expect_true(all(res1[["NMF"]]$w == mod_ls[["mod"]]$w))
    expect_true(all(res1[["NMF"]]$h == res2[["NMF"]]$h))

    # Deconvolution results are the same
    # expect_true(all(res1[["mat"]] == res2[["mat"]]))
    expect_true(mean(abs(res1[["mat"]] - res2[["mat"]])) < 0.01)

    # actually check the estimates are legit
    # (MSE < 0.1 compared to simulated truth)
    sim <- S4Vectors::metadata(spe)[[1]]
    mse <- mean((res2[["mat"]] - sim)^2)
    expect_true(mse < 0.01)

})


test_that("SPOTlight() passes scale to both steps", {
    args <- list(
        groups = sce$type, mgs = mgs, weight_id = "weight",
        group_id = "type", gene_id = "gene", verbose = FALSE)
    fit <- do.call(SPOTlight, c(
        list(x = counts(sce), y = counts(spe), scale = FALSE), args))
    mod <- do.call(trainNMF, c(
        list(x = counts(sce), y = rownames(spe), scale = FALSE), args))
    dec <- runDeconvolution(
        spe, mod$mod, mod$topic, scale = FALSE, verbose = FALSE)
    expect_equal(fit$NMF$w, mod$mod$w)
    expect_equal(fit$mat, dec$mat)
    # and the scaled model is a different fit
    scaled <- do.call(trainNMF, c(
        list(x = counts(sce), y = rownames(spe), scale = TRUE), args))
    expect_false(isTRUE(all.equal(fit$NMF$w, scaled$mod$w)))
})

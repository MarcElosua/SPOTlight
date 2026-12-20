set.seed(321)
# mock up some single-cell, mixture & marker data
sce <- mockSC(ng = 200, nc = 10, nt = 3)
spe <- mockSP(sce)
mgs <- getMGS(sce)

.checks <- function(res, sce) {
    mod <- res[[1]]
    mtr <- res[[2]]
    expect_type(res, "list")
    expect_true(is.matrix(mtr))
    expect_type(mod, "list")
    expect_identical(ncol(mtr), length(unique(sce$type)))
    expect_identical(nrow(mtr), ncol(mod$w))
    expect_identical(nrow(mtr), nrow(mod$h))
    }

# Unit test to verify that the topic with max weight in each cell aligns with type
.check_topic_alignment <- function(mod_h, topic) {
    cell_pos <- c(1, 11, 21)
    type_names <- rownames(topic)[1:3]   # types 1 to 3
    
    for (i in seq_along(cell_pos)) {
        cell <- cell_pos[i]
        type <- type_names[i]
        expect_equal(which.max(mod_h[, cell]), which.max(topic[type, ]))
    }
}
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ----  Check RCPP trainNMF x, y inputs  -------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# trainNMF with SCE ----
test_that("rcpp trainNMF x SCE", {
    set.seed(321)
    res <- trainNMF(
        x = sce,
        y = rownames(spe),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    
    .checks(res, sce)
    .check_topic_alignment(res$mod$h, res$topic)
})


# trainNMF with sparse matrix sc ----
test_that("rcpp trainNMF x dgCMatrix SC", {
    set.seed(321)
    res <- trainNMF(
        x = Matrix::Matrix(counts(sce), sparse = TRUE),
        y = rownames(spe),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    .checks(res, sce)
    .check_topic_alignment(res$mod$h, res$topic)
})

# trainNMF with sparse matrix sc ----
test_that("rcpp trainNMF x DelayedMatrix SC", {
    set.seed(321)
    res <- trainNMF(
        x = DelayedArray::DelayedArray(counts(sce)),
        y = rownames(spe),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    .checks(res, sce)
    .check_topic_alignment(res$mod$h, res$topic)
})

# trainNMF with matrices in both ----
test_that("rcpp trainNMF x matrices", {
    set.seed(321)
    res <- trainNMF(
        x = as.matrix(counts(sce)),
        y = rownames(spe),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene"
    )
    
    .checks(res, sce)
    .check_topic_alignment(res$mod$h, res$topic)
})

# trainNMF with matrices in both and HVG----
test_that("rcpp trainNMF x hvg", {
    set.seed(321)
    res <- trainNMF(
        x = as.matrix(counts(sce)),
        y = rownames(spe),
        groups = sce$type,
        mgs = mgs,
        weight_id = "weight",
        group_id = "type",
        gene_id = "gene",
        hvg = row.names(sce)[seq_len(50)]
    )
    
    .checks(res, sce)
    .check_topic_alignment(res$mod$h, res$topic)
})


# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ----  Check NMF::nmf trainNMF x, y inputs  -------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# trainNMF with SCE ----
# test_that("NMF trainNMF x SCE", {
#     res <- trainNMF(
#         x = sce,
#         y = rownames(spe),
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
# # trainNMF with SPE ----
# test_that("NMF trainNMF x SEC", {
#     res <- trainNMF(
#         x = sec,
#         y = rownames(spe),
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
# # trainNMF with sparse matrix sc ----
# test_that("NMF trainNMF x dgCMatrix SC", {
#     res <- trainNMF(
#         x = Matrix::Matrix(counts(sce), sparse = TRUE),
#         y = rownames(spe),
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
# # trainNMF with sparse matrix sc ----
# test_that("NMF trainNMF x DelayedMatrix SC", {
#     res <- trainNMF(
#         x = DelayedArray::DelayedArray(counts(sce)),
#         y = rownames(spe),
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
# # trainNMF with matrices in both ----
# test_that("NMF trainNMF x matrices", {
#     res <- trainNMF(
#         x = as.matrix(counts(sce)),
#         y = rownames(spe),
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
# # trainNMF with matrices in both and HVG----
# test_that("NMF trainNMF x hvg", {
#     res <- trainNMF(
#         x = as.matrix(counts(sce)),
#         y = rownames(spe),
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

test_that("NMF penalties outside [0, 1) are rejected", {
    for (arg in c("L1_nmf", "L2_nmf")) {
        args <- list(
            x = counts(sce), y = rownames(spe), groups = sce$type,
            mgs = mgs, weight_id = "weight", group_id = "type",
            gene_id = "gene", verbose = FALSE)
        args[[arg]] <- 1
        expect_error(do.call(trainNMF, args), arg, fixed = TRUE)
    }
})

test_that("topic k is the topic seeded with the k-th cell type", {
    set.seed(11)
    sc <- mockSC(ng = 300, nc = 30, nt = 5)
    # labels in non-sorted order of appearance
    lab <- c(type1 = "e", type2 = "c", type3 = "a", type4 = "d", type5 = "b")
    sc$type <- unname(lab[as.character(sc$type)])
    mk <- getMGS(sc)
    fit <- trainNMF(sc, groups = sc$type, mgs = mk, group_id = "type",
        verbose = FALSE)
    topic <- fit$topic
    expect_identical(rownames(topic), sort(unique(sc$type)))
    # each cell type loads most on its own topic
    expect_identical(unname(max.col(topic)), seq_len(nrow(topic)))
    # and the basis of topic k is largest on the markers of type k
    for (k in seq_len(nrow(topic))) {
        g <- mk$gene[mk$type == rownames(topic)[k]]
        g <- intersect(g, rownames(fit$mod$w))
        best <- max.col(fit$mod$w[g, , drop = FALSE])
        expect_true(mean(best == k) > 0.5)
    }
})

test_that("trainNMF() reports iterations and warns without convergence", {
    args <- list(
        x = counts(sce), y = rownames(spe), groups = sce$type,
        mgs = mgs, weight_id = "weight", group_id = "type",
        gene_id = "gene", verbose = FALSE)
    fit <- do.call(trainNMF, args)
    expect_true(fit$mod$iter >= 1 && fit$mod$iter <= 100)
    expect_true(fit$mod$tol <= 1e-5)
    expect_warning(
        fit1 <- do.call(trainNMF, c(args, list(maxit = 1, tol = 1e-12))),
        "did not converge")
    expect_identical(fit1$mod$iter, 1L)
    # maxit above 65535 no longer wraps around (it was a uint16_t)
    expect_silent(do.call(trainNMF, c(args, list(maxit = 70000))))
    for (bad in list(0, 1.5, -1, NA))
        expect_error(do.call(trainNMF, c(args, list(maxit = bad))), "maxit")
    expect_error(do.call(trainNMF, c(args, list(threads = -1))), "threads")
})

test_that("threads = 0 and threads = 1 give the same model", {
    args <- list(
        x = counts(sce), y = rownames(spe), groups = sce$type,
        mgs = mgs, weight_id = "weight", group_id = "type",
        gene_id = "gene", verbose = FALSE)
    f0 <- do.call(trainNMF, c(args, list(threads = 0)))
    f1 <- do.call(trainNMF, c(args, list(threads = 1)))
    expect_equal(f0$mod$w, f1$mod$w)
})

test_that("trainNMF() checks markers and weights", {
    args <- list(
        x = counts(sce), y = rownames(spe), groups = sce$type,
        weight_id = "weight", group_id = "type", gene_id = "gene",
        verbose = FALSE)
    one <- as.character(sce$type[1])
    expect_error(
        do.call(trainNMF, c(args, list(mgs = mgs[mgs$type != one, ]))),
        sprintf("No marker genes in 'mgs' for 1 group(s): '%s'", one),
        fixed = TRUE)
    neg <- mgs
    neg$weight[1] <- -1
    expect_error(do.call(trainNMF, c(args, list(mgs = neg))), "non-negative")
    na <- mgs
    na$weight[1] <- NA
    expect_error(do.call(trainNMF, c(args, list(mgs = na))), "non-negative")
    # Markers that are all absent from the mixture: warning naming the type
    gone <- mgs$gene[mgs$type == one]
    keep <- setdiff(rownames(spe), gone)
    expect_warning(
        do.call(trainNMF, c(modifyList(args, list(y = keep)), list(mgs = mgs))),
        sprintf("No marker genes left for '%s'", one), fixed = TRUE)
})

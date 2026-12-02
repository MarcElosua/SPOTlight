test_that("mockSP retains the type of each sampled cell", {
    types <- rep(c("C", "A", "B"), each = 6)
    markers <- diag(3)[, match(types, c("A", "B", "C"))]
    rownames(markers) <- c("A", "B", "C")
    reference <- SingleCellExperiment::SingleCellExperiment(list(counts = markers))

    for (labels in list(types, factor(types, levels = c("C", "B", "A", "D")))) {
        reference$type <- labels
        set.seed(1)
        mixtures <- mockSP(reference, ns = 12)
        observed <- S4Vectors::metadata(mixtures)$props
        expected <- t(prop.table(SummarizedExperiment::assay(mixtures), 2))
        expect_equal(observed[, colnames(expected)], expected)
        if (is.factor(labels)) {
            expect_identical(colnames(observed), levels(labels))
            expect_true(all(observed[, "D"] == 0))
        }
    }
})

test_that("deconvolution fractions and residuals follow their named axes", {
    types <- c("A", "B", "C")
    topics <- paste0("topic_", 1:3)
    basis <- kronecker(diag(3), matrix(0.25, 4, 1))
    dimnames(basis) <- list(paste0("gene", 1:12), topics)
    model <- list(w = basis, h = matrix(0, 3, 1, dimnames = list(topics, NULL)))
    reference <- rbind(A = c(.70, .10, .30), B = c(.20, .65, .20),
                       C = c(.10, .25, .50))
    colnames(reference) <- topics
    fractions <- c(A = .6, B = .3, C = .1)
    target <- cbind(exact = drop(crossprod(reference, fractions)),
                    outside = c(1, 0, .1), zero = c(0, 0, 0))
    counts <- basis %*% target
    # This point projects onto type A alone, with a non-unit NNLS coefficient.
    outside <- target[, "outside"]
    axis <- reference["A", ]
    fitted <- axis * sum(outside * axis) / sum(axis^2)
    relative_rss <- sum((outside - fitted)^2) / sum(outside^2)

    for (profiles in list(reference, reference[c("C", "A", "B"), c(2, 3, 1)])) {
        result <- runDeconvolution(counts, model, profiles, scale = FALSE,
                                   verbose = FALSE, threads = 1)
        expect_equal(result$mat["exact", types], fractions, tolerance = 1e-7)
        expect_equal(result$mat["outside", types], c(A = 1, B = 0, C = 0),
                     tolerance = 1e-7)
        expect_equal(result$res_ss, c(exact = 0, outside = relative_rss, zero = NaN),
                     tolerance = 1e-7)
    }
    partial <- reference[, -1, drop = FALSE]
    expect_error(runDeconvolution(counts, model, partial, verbose = FALSE,
                                  scale = FALSE, threads = 1), "topic")
    duplicate <- reference
    colnames(duplicate)[2] <- topics[1]
    expect_error(runDeconvolution(counts, model, duplicate, verbose = FALSE,
                                  scale = FALSE, threads = 1), "topic")
    unnamed <- reference
    colnames(unnamed) <- NULL
    positional <- runDeconvolution(counts, model, unnamed, scale = FALSE,
                                   verbose = FALSE, threads = 1)
    expect_equal(positional$mat["exact", types], fractions, tolerance = 1e-7)
})

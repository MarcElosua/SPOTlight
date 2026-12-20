set.seed(321)
sce <- mockSC(ng = 200, nc = 10, nt = 3)
spe <- mockSP(sce)
mgs <- getMGS(sce)
fit <- trainNMF(sce, rownames(spe), groups = sce$type, mgs = mgs,
    group_id = "type", verbose = FALSE)

test_that("trainNMF() returns a valid SPOTlightModel", {
    expect_s4_class(fit, "SPOTlightModel")
    expect_true(validObject(fit))
    # still usable as the old list
    expect_true(is.list(fit))
    expect_identical(names(fit), c("mod", "topic"))
    expect_identical(fit$mod, fit[["mod"]])
    expect_true(is.matrix(fit$topic))
    expect_identical(fit@version, as.character(packageVersion("SPOTlight")))
    expect_identical(c(fit@params$n_cells), c(table(sce$type)))
    expect_identical(fit@params$tol, 1e-5)
})

test_that("show() summarises the model", {
    out <- capture.output(fit)
    expect_match(out[1], "SPOTlightModel: NMF of \\d+ genes x 30 cells, 3 topics")
    expect_match(out[2], "type1 (10)", fixed = TRUE)
    expect_match(out[3], "^converged in \\d+ iterations")
    expect_true(any(grepl("elements: mod (w, d, h, iter, tol), topic",
        out, fixed = TRUE)))
})

test_that("runDeconvolution() and plotTopicProfiles() take the model", {
    a <- runDeconvolution(spe, fit, verbose = FALSE)
    b <- runDeconvolution(spe, fit$mod, fit$topic, verbose = FALSE)
    expect_identical(a, b)
    expect_error(runDeconvolution(spe, fit$mod, verbose = FALSE),
        "'ref' is needed")
    p1 <- plotTopicProfiles(fit, sce$type)
    p2 <- plotTopicProfiles(fit$mod, sce$type)
    expect_identical(p1$data, p2$data)
})

test_that("invalid models are rejected", {
    bad <- fit
    bad@.Data[[2]] <- fit$topic[, -1]
    expect_error(validObject(bad), "one column per topic")
    expect_error(
        new("SPOTlightModel", list(mod = fit$mod)),
        "needs the elements 'mod' and 'topic'")
})

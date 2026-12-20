set.seed(321)
spe <- .mock_spe(c("s1", "s2"))
props <- .mock_props(spe)
res_ss <- stats::setNames(stats::runif(ncol(spe)), colnames(spe))

test_that("plotSpatialProportions() draws one panel per cell type", {
    p <- plotSpatialProportions(spe, props, img = TRUE, slice = "s2")
    expect_true(is_ggplot(p))
    d <- p$layers[[2]]$data
    keep <- colnames(spe)[spe$sample_id == "s2"]
    expect_identical(nrow(d), length(keep) * ncol(props))
    expect_identical(levels(d$cell_type), colnames(props))
    # values are the proportions of each spot and type
    i <- match(paste(d$spot, d$cell_type),
        paste(rep(rownames(props), 3), rep(colnames(props), each = nrow(props))))
    expect_equal(d$proportion, c(props)[i])
    # spots land on the tissue of s2's image
    img <- .extract_image(spe, slice = "s2")
    one <- d[d$cell_type == "type1", ]
    px <- as.matrix(img)[cbind(round(nrow(img) - one$coord_y_i),
        round(one$coord_x))]
    tis <- spe$in_tissue[match(one$spot, colnames(spe))]
    expect_true(all(px[tis] == "#FF0000") && all(px[!tis] == "#FFFFFF"))
    # a subset of cell types, and proportions stored in the object
    p2 <- plotSpatialProportions(spe, props, cell_types = "type2")
    expect_identical(levels(p2$layers[[1]]$data$cell_type), "type2")
    SingleCellExperiment::reducedDim(spe, "SPOTlight") <- props
    p3 <- plotSpatialProportions(spe)
    expect_identical(p3$layers[[1]]$data,
        plotSpatialProportions(spe, props)$layers[[1]]$data)
})

test_that("plotSpatialResiduals() colours spots by res_ss", {
    p <- plotSpatialResiduals(spe, res_ss)
    expect_true(is_ggplot(p))
    d <- p$layers[[1]]$data
    expect_identical(d$spot, colnames(spe)[spe$sample_id == "s1"])
    expect_equal(d$res_ss, unname(res_ss[d$spot]))
    # stored in colData by runDeconvolution(name = "SPOTlight")
    spe$SPOTlight_res_ss <- unname(res_ss)
    expect_identical(plotSpatialResiduals(spe)$layers[[1]]$data, d)
    expect_error(plotSpatialResiduals(spe, "nope"), "'nope' not found")
    expect_error(plotSpatialResiduals(spe, unname(res_ss)))
})

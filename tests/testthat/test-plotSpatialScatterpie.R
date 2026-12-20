set.seed(321)
# Coordinates
x <- matrix(nrow = 10, data = c(seq_len(10), 10:1))
rownames(x) <- paste0("spot", seq_len(nrow(x)))
colnames(x) <- c("coord_x", "coord_y")
# Proportions
y <- replicate(m <- 5, runif(10, 0, 1))
y <- y / rowSums(y)
rownames(y) <- paste0("spot", seq_len(nrow(y)))
colnames(y) <- paste0("type", seq_len(ncol(y)))
# image
img <- paste0(system.file(package = "SPOTlight"), "/extdata/SPOTlight.png")

# plotSpatialScatterpie() ----
test_that("plotSpatialScatterpie with matrix and bad colnames", {
    plt <- plotSpatialScatterpie(
        x = x,
        y = y
    )
    expect_true(is_ggplot(plt))
})

colnames(x) <- c("imagecol", "imagerow")
# plotSpatialScatterpie() ----
test_that("plotSpatialScatterpie with matrix and bad colnames", {
    plt <- plotSpatialScatterpie(
        x = x,
        y = y
    )
    expect_true(is_ggplot(plt))
})

# plotSpatialScatterpie() ----
test_that("plotSpatialScatterpie - image", {
    plt <- plotSpatialScatterpie(
        x = x,
        y = y,
        img = img
    )
    expect_true(is_ggplot(plt))
})

# plotSpatialScatterpie() ----
test_that("plotSpatialScatterpie - type subset", {
    plt <- plotSpatialScatterpie(
        x = x,
        y = y,
        cell_types = colnames(y)[seq_len(3)]
    )
    expect_true(is_ggplot(plt))
})

# plotSpatialScatterpie() ----
test_that("plotSpatialScatterpie - alpha", {
    plt <- plotSpatialScatterpie(
        x = x,
        y = y,
        scatterpie_alpha = 0.5
    )

    expect_true(is_ggplot(plt))
    expect_lt(plt$layers[[1]]$aes_params$alpha, 1)
})

# plotSpatialScatterpie() ----
test_that("plotSpatialScatterpie - pie_scale", {
    plt <- plotSpatialScatterpie(
        x = x,
        y = y,
        pie_scale = 0.1
    )
    expect_true(is_ggplot(plt))
})

# SpatialExperiment input ----
# Fixtures from helper-spe.R: tissue is a red rectangle on a white image
spe <- .mock_spe("s1")
spe_y <- .mock_props(spe)

test_that("plotSpatialScatterpie - SPE with image", {
    plt <- plotSpatialScatterpie(x = spe, y = spe_y, img = TRUE)
    expect_true(is_ggplot(plt))
    # The first layer is the image
    expect_true(is(plt$layers[[1]]$geom, "GeomCustomAnn"))
    expect_identical(nrow(.spot_df(plt, 2)), ncol(spe))
})

test_that("plotSpatialScatterpie - spots land on the tissue", {
    plt <- plotSpatialScatterpie(x = spe, y = spe_y, img = TRUE)
    img <- .extract_image(spe)
    px <- .pixel_under_spots(plt, img)[colnames(spe)]
    # Every in-tissue spot is on red pixels and every other spot on white
    expect_true(all(px[spe$in_tissue] == "#FF0000"))
    expect_true(all(px[!spe$in_tissue] == "#FFFFFF"))
})

test_that("plotSpatialScatterpie - matrix coordinates are x then y", {
    xy <- cbind(a = c(1, 2, 3), b = c(10, 20, 30))
    rownames(xy) <- paste0("spot", 1:3)
    props <- .mock_props(matrix(0, 1, 3, dimnames = list(NULL, rownames(xy))))
    df <- .spot_df(plotSpatialScatterpie(xy, props))
    expect_identical(df$coord_x, c(1, 2, 3))
    expect_identical(df$coord_y_i, c(10, 20, 30))
    # Columns named coord_x/coord_y are used by name, in any order
    xy2 <- xy[, 2:1]
    colnames(xy2) <- c("coord_y", "coord_x")
    df2 <- .spot_df(plotSpatialScatterpie(xy2, props))
    expect_identical(df2$coord_x, df$coord_x)
    # Negative coordinates are kept, not folded
    xy3 <- xy
    xy3[, 2] <- -xy3[, 2]
    df3 <- .spot_df(plotSpatialScatterpie(xy3, props))
    expect_identical(df3$coord_y_i, -c(10, 20, 30))
})

test_that("plotSpatialScatterpie - multi-sample objects", {
    spe2 <- .mock_spe(c("s1", "s2"))
    y2 <- .mock_props(spe2)
    for (s in c("s1", "s2")) {
        plt <- plotSpatialScatterpie(spe2, y2, img = TRUE, slice = s)
        df <- .spot_df(plt, 2)
        keep <- spe2$sample_id == s
        # Only the spots of that sample, on that sample's tissue
        expect_setequal(df$spot, colnames(spe2)[keep])
        img <- .extract_image(spe2, slice = s)
        px <- .pixel_under_spots(plt, img)[colnames(spe2)[keep]]
        expect_true(all(px[spe2$in_tissue[keep]] == "#FF0000"))
        expect_true(all(px[!spe2$in_tissue[keep]] == "#FFFFFF"))
    }
    # Default: the first sample only
    df <- .spot_df(plotSpatialScatterpie(spe2, y2))
    expect_setequal(df$spot, colnames(spe2)[spe2$sample_id == "s1"])
    expect_error(plotSpatialScatterpie(spe2, y2, slice = "s3"), "sample IDs")
})

test_that("plotSpatialScatterpie - several images per sample", {
    spe3 <- .mock_spe("s1", hires = TRUE)
    y3 <- .mock_props(spe3)
    for (id in c("lowres", "hires")) {
        plt <- plotSpatialScatterpie(spe3, y3, img = TRUE, image_id = id)
        img <- .extract_image(spe3, image_id = id)
        expect_equal(max(plt$coordinates$limits$y), nrow(img))
        px <- .pixel_under_spots(plt, img)[colnames(spe3)]
        expect_true(all(px[spe3$in_tissue] == "#FF0000"))
        expect_true(all(px[!spe3$in_tissue] == "#FFFFFF"))
    }
    expect_error(
        plotSpatialScatterpie(spe3, y3, img = TRUE, image_id = "fullres"),
        "image_id")
})

test_that("plotSpatialScatterpie - SPE without image keeps orientation", {
    df <- .spot_df(plotSpatialScatterpie(spe, spe_y))
    xy <- SpatialExperiment::spatialCoords(spe)[df$spot, ]
    expect_equal(df$coord_x, unname(xy[, 1]) * 0.5)
    expect_equal(df$coord_y_i, -unname(xy[, 2]) * 0.5)
})

test_that("plotSpatialScatterpie - y can hold extra spots, not fewer", {
    big <- rbind(spe_y, extra = c(1, 0, 0))
    expect_silent(plotSpatialScatterpie(spe, big))
    expect_error(plotSpatialScatterpie(spe, spe_y[-1, ]), "no row in 'y'")
})

test_that("plotSpatialScatterpie - proportions stored in the object", {
    s <- .mock_spe("s1")
    props <- .mock_props(s)
    SingleCellExperiment::reducedDim(s, "SPOTlight") <- props
    SingleCellExperiment::reducedDim(s, "other") <- props[, 3:1]
    a <- .spot_df(plotSpatialScatterpie(s))
    b <- .spot_df(plotSpatialScatterpie(s, props))
    expect_identical(a, b)
    c2 <- plotSpatialScatterpie(s, "other")
    expect_identical(levels(c2$layers[[1]]$data$type), colnames(props)[3:1])
    expect_error(plotSpatialScatterpie(s, "missing"), "'missing' not found")
    expect_error(plotSpatialScatterpie(SpatialExperiment::spatialCoords(s)),
        "name of a reducedDim")
})

test_that("plotSpatialScatterpie - colour-blind-safe default colours", {
    p <- plotSpatialScatterpie(spe, spe_y)
    sc <- p$scales$get_scales("fill")
    expect_identical(unname(sc$palette(3)), .spotlight_palette(3))
    expect_identical(.spotlight_palette(2), c("#E69F00", "#56B4E9"))
    expect_length(unique(.spotlight_palette(12)), 12)
    # user colours, named or in cell type order
    cols <- c(type1 = "red", type2 = "green", type3 = "blue")
    p2 <- plotSpatialScatterpie(spe, spe_y, colors = rev(cols))
    expect_identical(p2$scales$get_scales("fill")$palette(3)[names(cols)],
        cols)
    p3 <- plotSpatialScatterpie(spe, spe_y, colors = unname(cols))
    expect_identical(p3$scales$get_scales("fill")$palette(3)[names(cols)],
        cols)
    expect_error(plotSpatialScatterpie(spe, spe_y, colors = cols[1:2]))
    expect_error(plotSpatialScatterpie(spe, spe_y,
        colors = c(a = "red", b = "green", c = "blue")), "every cell type")
})

test_that("default colours stay distinct for many cell types", {
    for (n in c(9, 17, 34, 40)) {
        pal <- .spotlight_palette(n)
        expect_length(pal, n)
        expect_length(unique(toupper(pal)), n)
    }
    # no near-white or near-black colours among the first 34
    rgb <- grDevices::col2rgb(.spotlight_palette(34))
    lum <- colSums(rgb * c(0.299, 0.587, 0.114))
    expect_true(all(lum > 40 & lum < 235))
})

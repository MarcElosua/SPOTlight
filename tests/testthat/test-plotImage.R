set.seed(321)
# x_path <- paste0(system.file(package = "SPOTlight"), "/extdata/image.png")
# x_path <- "../../inst/extdata/SPOTlight.png"
x_path <- paste0(system.file(package = "SPOTlight"), "/extdata/SPOTlight.png")

# plotImage() ----
test_that("plotImage path", {
    # image
    x <- x_path
    plt <- plotImage(x = x)
    expect_true(is_ggplot(plt))
})


# plotImage() ----
test_that("plotImage array", {
    # image
    x <- png::readPNG(x_path)
    plt <- plotImage(x = x)
    expect_true(is_ggplot(plt))
})
# Can't run this on Bioconductor since it doesn't accept github packages
# test_that("plotImage Seurat", {
#     # if (!"SeuratData" %in% installed.packages()) {
#     #       devtools::install_github("satijalab/seurat-data")
#       # }
#     # image
#     if (!"stxBrain.SeuratData" %in% suppressWarnings(SeuratData::InstalledData()$Dataset))
#         suppressWarnings(SeuratData::InstallData(ds = "stxBrain.SeuratData"))
# 
#     x <- suppressWarnings(SeuratData::LoadData(
#         ds = "stxBrain",
#         type = "anterior1"))
# 
#     plt <- plotImage(x = x)
#     expect_equal(class(plt)[1], "gg")
# })

test_that("plotImage SPE", {
    spe <- .mock_spe(c("s1", "s2"), hires = TRUE)
    plt <- plotImage(x = spe)
    expect_true(is_ggplot(plt))
    # Default is the first image: s1 lowres, 30 x 50
    expect_equal(plt$coordinates$limits$y, c(0, 30))
    expect_equal(plt$coordinates$limits$x, c(0, 50))
    # slice and image_id select the image
    plt <- plotImage(x = spe, slice = "s2", image_id = "hires")
    expect_equal(plt$coordinates$limits$y, c(0, 60))
    img <- plt$layers[[1]]$geom_params$grob$raster
    # s2's tissue is in the bottom-right
    expect_identical(as.character(img[50, 80]), "#FF0000")
    expect_identical(as.character(img[1, 1]), "#FFFFFF")
    expect_error(plotImage(x = spe, slice = "s3"), "sample IDs")
})

test_that("plotImage returns the plot visibly", {
    expect_true(withVisible(plotImage(x_path))$visible)
})

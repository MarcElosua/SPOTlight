#' @rdname plotSpatialScatterpie
#' @name plotSpatialScatterpie
#' @title Spatial scatterpie
#'
#' @description This function takes in the coordinates of the spots and the
#'   proportions of the cell types within each spot. It returns a plot where
#'   each spot is a piechart showing proportions of the cell type composition.
#'
#' @param x Object containing the spots coordinates, it can be an object of
#'   class SpatialExperiment, dataframe or matrix. For the latter two
#'   rownames should have the spot barcodes to match y. The first two columns
#'   are taken as the x and y coordinates, in that order, unless the columns
#'   are named \code{coord_x} and \code{coord_y}. For a SpatialExperiment,
#'   \code{spatialCoords(x)} is used (x = image column, y = image row) and
#'   scaled by the scale factor of the image selected with \code{slice} and
#'   \code{image_id}.
#' @param y Matrix or dataframe containing the deconvoluted spots. rownames
#'   need to be the spot barcodes to match to x. It can contain more spots
#'   than \code{x}, e.g. all samples of a multi-sample object. For a
#'   SpatialExperiment \code{x}, \code{y} can also be the name of the
#'   \code{reducedDim} holding the proportions; by default "SPOTlight",
#'   as stored by \code{runDeconvolution(name = "SPOTlight")}.
#' @param img Logical TRUE or FALSE indicating whether to plot the image or not.
#'   Objects of classes accepted by \code{plotImage} can also be passed and
#'   that image will be used. By default FALSE.
#' @param slice Character string indicating which sample to plot when
#'   \code{x} is a SpatialExperiment. Only the spots of that sample are
#'   drawn. By default the sample of the first image (or the first sample
#'   when there are no images).
#' @param cell_types Vector of cell type names to plot. By default uses the
#'   column names of y.
#' @param scatterpie_alpha Numeric scalar to set the alpha of the pie charts.
#'   By default 1.
#' @param pie_scale Numeric scalar to set the size of the pie charts.
#'   By default 0.4.
#' @param degrees From SpatialExperiment rotateImg. For clockwise (degrees > 0)
#'  and counter-clockwise (degrees < 0) rotation. Only the image is rotated,
#'  not the spots. By default NULL.
#' @param axis From SpatialExperiment mirrorImg. When a SpatialExperiment object
#'   is passed as the image return the mirror image. For horizontal (axis = "h")
#'    and vertical (axis = "v") mirroring. Only the image is mirrored, not the
#'    spots. By default NULL.
#' @param image_id Character string indicating which image of \code{slice} to
#'   use when \code{x} is a SpatialExperiment with more than one image per
#'   sample (e.g. "lowres" and "hires"). By default the first image of the
#'   sample.
#' @param colors character vector of colours for the cell types, named by
#'   cell type or in the order of \code{cell_types}. By default a
#'   colour-blind-safe palette (Okabe-Ito) for up to 8 cell types; beyond
#'   that, the Polychrome palette, which keeps up to 34 colours distinct.
#' @param ... additional parameters to geom_scatterpie
#' @return \code{ggplot} object
#'
#' @details When an image is drawn, spot coordinates are in image pixels with
#'   the origin at the top-left corner, as in \code{spatialCoords()}; they are
#'   flipped vertically to overlay the image. Without an image, coordinates
#'   from a SpatialExperiment are flipped the same way so the tissue keeps its
#'   orientation, and coordinates from a matrix or dataframe are drawn as is.
#'
#'   If the spots look transposed relative to the image, the object probably
#'   stores the pixel row in the first column of \code{spatialCoords()}, as
#'   some objects built with older software do (e.g. from TENxVisiumData).
#'   Swap the two columns so that x (the pixel column) comes first.
#'
#' @author Marc Elosua Bayes & Helena L Crowell
#'
#' @examples
#' set.seed(321)
#'
#' # Coordinates
#' x <- replicate(2, rnorm(100))
#' rownames(x) <- paste0("spot", seq_len(nrow(x)))
#' colnames(x) <- c("imagecol", "imagerow")
#'
#' # Proportions
#' y <- replicate(m <- 5, runif(nrow(x), 0, 1))
#' y <- prop.table(y, 1)
#'
#' rownames(y) <- paste0("spot", seq_len(nrow(y)))
#' colnames(y) <- paste0("type", seq_len(ncol(y)))
#'
#' (plt <- plotSpatialScatterpie(x = x, y = y))
NULL

#' @rdname plotSpatialScatterpie
#' @import ggplot2
#' @export
plotSpatialScatterpie <- function(
    x,
    y = NULL,
    cell_types = colnames(y),
    img = FALSE,
    slice = NULL,
    scatterpie_alpha = 1,
    pie_scale = 0.4,
    degrees = NULL,
    axis = NULL,
    image_id = NULL,
    colors = NULL,
    ...) {
    # Check necessary packages are installed and if not STOP
    .test_installed("scatterpie")

    y <- .resolve_props(x, y)

    # Class checks
    stopifnot(
        # Check x inputs
        is.matrix(x) || is.data.frame(x) || is(x, "SpatialExperiment"),
        # Check y inputs
        is.matrix(y) || is.data.frame(y),
        # cell_types needs to be a character with max length = ncol(y)
        is.character(cell_types), length(cell_types) <= ncol(y),
        all(cell_types %in% colnames(y)),
        # Check plotting parameters are numeric
        is.numeric(scatterpie_alpha),
        is.numeric(pie_scale),
        is.null(colors) || (is.character(colors) &&
            length(colors) >= length(cell_types))
    )
    if (is.null(colors))
        colors <- .spotlight_palette(length(cell_types))
    if (is.null(names(colors)))
        names(colors) <- cell_types[seq_along(colors)]
    if (!all(cell_types %in% names(colors)))
        stop("'colors' needs a colour for every cell type in 'cell_types'.",
            call. = FALSE)

    # Base plot (with or without the image) and spot coordinates
    base <- .spatial_base(x, img, slice, image_id, degrees, axis)
    df <- .spot_data(base$coords, y)

    # Plot
    base$p + scatterpie::geom_scatterpie(
        data = df,
        aes(
            x = .data[["coord_x"]],
            y = .data[["coord_y_i"]]
        ),
        cols = cell_types,
        color = NA,
        alpha = scatterpie_alpha,
        pie_scale = pie_scale,
        ...) +
        scale_fill_manual(values = colors, breaks = cell_types) +
        theme_void() +
        theme(legend.key.size = unit(0.5, "lines"))
    }

# Proportions given as a matrix or data frame, or stored in 'x' as a
# reducedDim by runDeconvolution(name = ...); by default "SPOTlight"
.resolve_props <- function(x, y) {
    if (is.null(y))
        y <- "SPOTlight"
    if (is.character(y) && length(y) == 1) {
        if (!is(x, "SingleCellExperiment") ||
            !y %in% SingleCellExperiment::reducedDimNames(x)) {
            msg <- paste(
                "'y' must be a matrix of proportions, or the name of a",
                "reducedDim of 'x' holding them ('%s' not found).")
            stop(sprintf(msg, y), call. = FALSE)
        }
        y <- SingleCellExperiment::reducedDim(x, y)
    }
    y
}

# Base layer (an empty plot or the image) and the spot coordinates to draw
# on it: a matrix with columns coord_x, coord_y and coord_y_i (the y to
# plot) and spot barcodes as rownames. For a SpatialExperiment only the
# spots of 'slice' are kept and coordinates are scaled to the image.
.spatial_base <- function(x, img = FALSE, slice = NULL, image_id = NULL,
    degrees = NULL, axis = NULL) {
    stopifnot(
        is.matrix(x) || is.data.frame(x) || is(x, "SpatialExperiment"),
        is.null(slice) || (is.character(slice) && length(slice) == 1),
        is.null(image_id) || (is.character(image_id) && length(image_id) == 1),
        is.null(degrees) || is.numeric(degrees),
        is.null(axis) || axis %in% c("h", "v"))

    # For a SpatialExperiment keep only the spots of one sample and find
    # the image (and so the scale factor) to use for it
    is_spe <- is(x, "SpatialExperiment")
    sf <- 1
    if (is_spe) {
        .test_installed("SpatialExperiment")
        sel <- .select_image(x, slice, image_id)
        slice <- sel$slice
        image_id <- sel$image_id
        sf <- sel$scale_factor
        x <- x[, x$sample_id == slice]
    }

    # If image is passed add it as the base layer, if not, no image
    # Need to use isFALSE bc img can have many different inputs
    if (isFALSE(img)) {
        p <- ggplot() +
            coord_fixed()
        ymax <- NULL
    } else {
        # Extract image from SE objects when img is TRUE; otherwise an
        # acceptable class for plotImage has been passed
        if (is_spe && isTRUE(img)) {
            img <- .extract_image(x, slice, image_id)
            img <- .rotate_mirror(img, degrees, axis)
        }
        p <- plotImage(x = img)
        ymax <- max(p$coordinates$limits$y)
    }

    # Extract coordinate matrix from x and name its columns
    if (is_spe) {
        x <- as.matrix(SpatialExperiment::spatialCoords(x))[, c(1, 2)] * sf
    } else {
        x <- as.matrix(x)
    }
    x <- .x_cnames(x)

    # Image rows grow downwards: flip them to overlay the image (or, for a
    # SpatialExperiment without image, to keep the tissue orientation)
    yi <- if (!is.null(ymax)) {
        ymax - x[, "coord_y"]
    } else if (is_spe) {
        -x[, "coord_y"]
    } else {
        x[, "coord_y"]
    }
    list(p = p, coords = cbind(x, coord_y_i = yi))
}

# One row per spot of 'coords' with its values from 'y' (matched by
# barcode; y may hold more spots than coords)
.spot_data <- function(coords, y) {
    if (is.null(rownames(coords)) || is.null(rownames(y)))
        stop("'x' and 'y' need rownames (spot barcodes) to be matched.")
    if (anyDuplicated(rownames(coords)) || anyDuplicated(rownames(y)))
        stop("Spot barcodes (rownames of 'x' and 'y') must be unique.")
    miss <- setdiff(rownames(coords), rownames(y))
    if (length(miss))
        stop(sprintf("%d spot(s) in 'x' have no row in 'y', e.g. '%s'.",
            length(miss), miss[1]))
    data.frame(
        spot = rownames(coords),
        coord_x = coords[, "coord_x"],
        coord_y = coords[, "coord_y"],
        coord_y_i = coords[, "coord_y_i"],
        as.data.frame(y)[rownames(coords), , drop = FALSE],
        check.names = FALSE,
        row.names = NULL)
}

# Name the coordinate columns coord_x and coord_y. Columns already named so
# are used by name; otherwise the first two columns are x and y, in that order.
.x_cnames <- function(x) {
    cnames <- c("coord_x", "coord_y")
    if (ncol(x) < 2)
        stop("'x' needs two coordinate columns (x and y).")
    if (all(cnames %in% colnames(x))) {
        x <- x[, cnames, drop = FALSE]
    } else {
        x <- x[, c(1, 2), drop = FALSE]
        colnames(x) <- cnames
    }
    x
}

# Choose the sample and image of a SpatialExperiment to plot and return
# them with the image's scale factor (1 when the object has no images).
.select_image <- function(x, slice = NULL, image_id = NULL) {
    samples <- unique(x$sample_id)
    img_df <- SpatialExperiment::imgData(x)
    has_img <- !is.null(img_df) && nrow(img_df) > 0
    if (is.null(slice))
        slice <- if (has_img) img_df$sample_id[1] else samples[1]
    if (!slice %in% samples)
        stop(sprintf("'slice' must be one of the sample IDs: %s.",
            paste(samples, collapse = ", ")))
    if (!has_img) {
        if (!is.null(image_id))
            stop("'image_id' was given but 'x' has no images.")
        return(list(slice = slice, image_id = NULL, scale_factor = 1))
    }
    rows <- which(img_df$sample_id == slice)
    if (!length(rows))
        stop(sprintf("Sample '%s' has no image.", slice))
    if (is.null(image_id))
        image_id <- img_df$image_id[rows[1]]
    row <- rows[img_df$image_id[rows] == image_id]
    if (!length(row))
        stop(sprintf("'image_id' must be one of the images of '%s': %s.",
            slice, paste(img_df$image_id[rows], collapse = ", ")))
    list(slice = slice, image_id = image_id,
        scale_factor = img_df$scaleFactor[row[1]])
}

# Rotate and/or mirror an image array (degrees, axis as in SpatialExperiment)
.rotate_mirror <- function(img, degrees = NULL, axis = NULL) {
    if (is.null(degrees) && is.null(axis))
        return(img)
    .test_installed("grDevices")
    img <- SpatialExperiment::SpatialImage(grDevices::as.raster(img))
    img <- as(img, "LoadedSpatialImage")
    if (!is.null(degrees))
        img <- SpatialExperiment::rotateImg(img, degrees = degrees)
    if (!is.null(axis))
        img <- SpatialExperiment::mirrorImg(img, axis = axis)
    as.matrix(grDevices::as.raster(img))
}

# Default colours for n categories: Okabe-Ito (colour-blind safe, without
# black) for up to 8; beyond that no palette is colour-blind safe, so use
# Polychrome, designed to keep up to 36 colours distinct (its near-black and
# near-white are dropped, as they vanish on dark or light tissue).
#' @importFrom grDevices palette.colors hcl.colors
.spotlight_palette <- function(n) {
    okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
        "#0072B2", "#D55E00", "#CC79A7", "#999999")
    if (n <= length(okabe_ito))
        return(okabe_ito[seq_len(n)])
    if (n <= 34)
        return(unname(palette.colors(n + 2, "Polychrome 36"))[-c(1, 2)])
    hcl.colors(n, "Dark 3")
}

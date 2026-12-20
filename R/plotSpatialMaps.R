#' @rdname plotSpatialMaps
#' @name plotSpatialMaps
#' @title Spatial maps of proportions and residuals
#'
#' @description \code{plotSpatialProportions()} draws one panel per cell type
#'   with each spot coloured by the proportion of that cell type. It reads
#'   better than \code{\link{plotSpatialScatterpie}} when there are many cell
#'   types or spots, where pies overlap.
#'
#'   \code{plotSpatialResiduals()} colours each spot by its relative residual
#'   (\code{res_ss} from \code{runDeconvolution()}, between 0 and 1): the
#'   share of the spot's topic signal the reference does not explain. High
#'   values point to cell types missing from the reference or poor quality
#'   spots.
#'
#' @param x spot coordinates: a SpatialExperiment, or a matrix or data frame
#'   with spot barcodes as rownames and the x and y coordinates as the first
#'   two columns (or columns named \code{coord_x} and \code{coord_y}). See
#'   \code{\link{plotSpatialScatterpie}}.
#' @param y matrix or data frame of proportions (spots by cell types,
#'   rownames are spot barcodes), or the name of a \code{reducedDim} of
#'   \code{x} holding them; by default "SPOTlight", as stored by
#'   \code{runDeconvolution(name = "SPOTlight")}.
#' @param res_ss named numeric vector of relative residuals (names are spot
#'   barcodes), or the name of a \code{colData} column of \code{x} holding
#'   them; by default "SPOTlight_res_ss".
#' @param cell_types character vector of cell types to draw. By default all
#'   columns of \code{y}.
#' @param img,slice,image_id,degrees,axis as in
#'   \code{\link{plotSpatialScatterpie}}: whether (or which) image to draw
#'   underneath, and the sample and image to use for a SpatialExperiment.
#' @param point_size size of the spot points. By default 1.
#' @param ncol number of facet columns. By default chosen by
#'   \code{facet_wrap()}.
#'
#' @return a \code{ggplot} object. Its data has one row per spot (and cell
#'   type for \code{plotSpatialProportions()}).
#'
#' @author Marc Elosua Bayes
#'
#' @examples
#' set.seed(321)
#' xy <- cbind(rep(1:10, 10), rep(1:10, each = 10))
#' rownames(xy) <- paste0("spot", seq_len(nrow(xy)))
#' props <- prop.table(matrix(runif(300), ncol = 3), 1)
#' dimnames(props) <- list(rownames(xy), paste0("type", 1:3))
#' plotSpatialProportions(xy, props, point_size = 3)
#'
#' res_ss <- setNames(runif(nrow(xy), 0, 0.3), rownames(xy))
#' plotSpatialResiduals(xy, res_ss, point_size = 3)
NULL

#' @rdname plotSpatialMaps
#' @import ggplot2
#' @export
plotSpatialProportions <- function(
    x,
    y = NULL,
    cell_types = colnames(y),
    img = FALSE,
    slice = NULL,
    image_id = NULL,
    point_size = 1,
    ncol = NULL,
    degrees = NULL,
    axis = NULL) {
    y <- .resolve_props(x, y)
    stopifnot(
        is.matrix(y) || is.data.frame(y),
        is.character(cell_types), all(cell_types %in% colnames(y)),
        is.numeric(point_size), length(point_size) == 1,
        is.null(ncol) || (is.numeric(ncol) && length(ncol) == 1))

    base <- .spatial_base(x, img, slice, image_id, degrees, axis)
    df <- .spot_data(base$coords, as.data.frame(y)[, cell_types, drop = FALSE])
    long <- data.frame(
        spot = rep(df$spot, length(cell_types)),
        coord_x = rep(df$coord_x, length(cell_types)),
        coord_y_i = rep(df$coord_y_i, length(cell_types)),
        cell_type = factor(rep(cell_types, each = nrow(df)), cell_types),
        proportion = unlist(df[cell_types], use.names = FALSE))

    base$p +
        geom_point(
            data = long,
            aes(.data$coord_x, .data$coord_y_i, colour = .data$proportion),
            size = point_size) +
        facet_wrap(~cell_type, ncol = ncol) +
        scale_colour_viridis_c("Proportion", limits = c(0, 1)) +
        theme_void() +
        theme(legend.key.size = unit(0.5, "lines"))
}

#' @rdname plotSpatialMaps
#' @import ggplot2
#' @export
plotSpatialResiduals <- function(
    x,
    res_ss = NULL,
    img = FALSE,
    slice = NULL,
    image_id = NULL,
    point_size = 1,
    degrees = NULL,
    axis = NULL) {
    if (is.null(res_ss))
        res_ss <- "SPOTlight_res_ss"
    if (is.character(res_ss) && length(res_ss) == 1) {
        if (!is(x, "SummarizedExperiment") ||
            !res_ss %in% names(SummarizedExperiment::colData(x))) {
            msg <- paste(
                "'res_ss' must be a named numeric vector, or the name of a",
                "colData column of 'x' holding it ('%s' not found).")
            stop(sprintf(msg, res_ss), call. = FALSE)
        }
        res_ss <- stats::setNames(x[[res_ss]], colnames(x))
    }
    stopifnot(
        is.numeric(res_ss), !is.null(names(res_ss)),
        is.numeric(point_size), length(point_size) == 1)

    base <- .spatial_base(x, img, slice, image_id, degrees, axis)
    df <- .spot_data(base$coords, data.frame(res_ss = res_ss,
        row.names = names(res_ss)))

    base$p +
        geom_point(
            data = df,
            aes(.data$coord_x, .data$coord_y_i, colour = .data$res_ss),
            size = point_size) +
        scale_colour_viridis_c("Relative\nresidual", limits = c(0, NA),
            option = "magma", direction = -1) +
        theme_void() +
        theme(legend.key.size = unit(0.5, "lines"))
}

#' @rdname plotImage
#' @name plotImage
#' @title Plot JP(E)G/PNG/Raster/RGB images
#'
#' @description This function takes in an image-related object - path to
#'   JP(E)G/PNG file, raster object, RGBarray. It returns a ggplot object with
#'   the selected image.
#'
#' @param x A variety of objects can be passed: character string corresponding
#'   to an image file path, valid file types are JPG, JPEG and PNG. It can also
#'   take as input objects of class raster and RGB arrays. It can also take
#'   a SpatialExperiment from which the image will be extracted.
#' @param slice Character string indicating which sample's image to use when
#'   a SpatialExperiment is passed. By default the first image.
#' @param image_id Character string indicating which image of \code{slice}
#'   to use when a SpatialExperiment holds several (e.g. "lowres" and
#'   "hires"). By default the first image of the sample.
#' @return \code{ggplot} object
#'
#' @author Marc Elosua Bayes & Helena L Crowell
#'
#' @examples
#' # Filename
#' path <- file.path(
#'   system.file(package = "SPOTlight"), 
#'   "extdata/SPOTlight.png")
#' plotImage(x = path)
#' # array
#' png_img <- png::readPNG(path)
#' plotImage(png_img)
#' # SpatialExperiment
NULL
#' @export
plotImage <- function(x, slice = NULL, image_id = NULL) {
    # check validity of input arguments
    stopifnot(
        # Check for valid x classes
        is.matrix(x) || is.character(x) || is.array(x) ||
            is(x, "SpatialExperiment"),
        # Check for valid slice and image classes
        is.null(slice) || is.character(slice),
        is.null(image_id) || is.character(image_id))
    
    if (!is.array(x))
        x <- .extract_image(x, slice, image_id)
        
    # Plot image
    .plot_image(x)
}

# Small SpatialExperiment fixtures for the plotting tests, built from
# scratch so the tests do not depend on other packages' example data.
#
# Each sample has a 30 x 50 (rows x columns) "lowres" image, white with a
# red tissue rectangle, and optionally a 60 x 100 "hires" copy. Spot
# coordinates are in full-resolution pixels (scale factors 0.5 and 1).
# The image is not square and the tissue sits off-centre, so a transposed
# or flipped layout puts spots on the wrong colour.
.mock_image <- function(nr, nc, tissue_rows, tissue_cols) {
    img <- matrix("#FFFFFF", nr, nc)
    img[tissue_rows, tissue_cols] <- "#FF0000"
    as.raster(img)
}

.mock_spe <- function(samples = "s1", hires = FALSE) {
    # Tissue in the top-left for the first sample, bottom-right otherwise
    tissue <- list(
        list(rows = 2:14, cols = 2:24),
        list(rows = 17:29, cols = 27:49))
    one <- function(k) {
        sid <- samples[k]
        tis <- tissue[[min(k, 2)]]
        # lowres spot centres on a regular grid
        grid <- expand.grid(col = seq(3, 48, by = 5), row = seq(3, 28, by = 5))
        in_tissue <- grid$row %in% tis$rows & grid$col %in% tis$cols
        sf <- c(lowres = 0.5, hires = 1)
        coords <- cbind(
            pxl_col_in_fullres = grid$col / sf[["lowres"]],
            pxl_row_in_fullres = grid$row / sf[["lowres"]])
        bc <- sprintf("%s_spot%02d", sid, seq_len(nrow(grid)))
        rownames(coords) <- bc
        ids <- if (hires) c("lowres", "hires") else "lowres"
        imgs <- lapply(ids, function(id) {
            f <- if (id == "hires") 2 else 1
            r <- .mock_image(30 * f, 50 * f,
                seq(min(tis$rows) * f - (f - 1), max(tis$rows) * f),
                seq(min(tis$cols) * f - (f - 1), max(tis$cols) * f))
            SpatialExperiment::SpatialImage(r)
        })
        img_df <- S4Vectors::DataFrame(
            sample_id = sid, image_id = ids,
            data = I(imgs), scaleFactor = unname(sf[ids]))
        list(coords = coords, img_df = img_df, bc = bc, sid = sid,
            in_tissue = in_tissue)
    }
    parts <- lapply(seq_along(samples), one)
    get <- function(f) lapply(parts, `[[`, f)
    coords <- do.call(rbind, get("coords"))
    bc <- unlist(get("bc"))
    counts <- matrix(stats::rpois(20 * length(bc), 5), 20,
        dimnames = list(paste0("gene", seq_len(20)), bc))
    SpatialExperiment::SpatialExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(
            in_tissue = unlist(get("in_tissue")),
            sample_id = rep(unlist(get("sid")), lengths(get("bc"))),
            row.names = bc),
        spatialCoords = coords,
        imgData = do.call(rbind, get("img_df")))
}

# Proportions for every spot of an object, with rows named by barcode
.mock_props <- function(spe, k = 3) {
    y <- matrix(stats::runif(ncol(spe) * k), ncol = k)
    y <- y / rowSums(y)
    dimnames(y) <- list(colnames(spe), paste0("type", seq_len(k)))
    y
}

# One row per spot of a scatterpie layer (the layer data is long format,
# one row per spot and cell type), in the order spots were drawn
.spot_df <- function(plt, layer = length(plt$layers)) {
    df <- as.data.frame(plt$layers[[layer]]$data)
    df[!duplicated(df$spot), ]
}

# Colour of the image pixel under each plotted pie centre
.pixel_under_spots <- function(plt, img) {
    df <- .spot_df(plt, 2)
    nr <- nrow(img)
    col <- round(df$coord_x)
    row <- round(nr - df$coord_y_i)
    stats::setNames(as.matrix(img)[cbind(row, col)], df$spot)
}

# helper to record base R plot
# plotNetwork() ----
# record base R plot
. <- \(.) {
    pdf(NULL)
    dev.control(displaylist = "enable")
    set.seed(1)
    .
    . <- recordPlot()
    invisible(dev.off())
    return(.)
}

# mock up some data
set.seed(321)
x <- replicate(m <- 10, rnorm(n <- 100, runif(1, -1, 1)))
# Add columns to check characteristics of interest
x[, 8] <- 1
x[, 9] <- 1
x[, 10] <- -1

test_that("plotInteractions(), which = 'heatmap', metric = default", {
    p <- plotInteractions(x, "heatmap")
    expect_s3_class(p, "ggplot")
    expect_true(all(c(p$data$pi, p$data$pj) >= 0, na.rm = TRUE))
    expect_true(all(c(p$data$pi, p$data$pj) <= 1, na.rm = TRUE))
    expect_true(is.integer(p$data$n))
    expect_true(nrow(p$data) == m * (m - 1) / 2)
})

test_that("plotInteractions(), which = 'heatmap', metric = 'jaccard'", {
    p <- plotInteractions(x, "heatmap", "jaccard")
    expect_s3_class(p, "ggplot")
    expect_true(all(c(p$data$pi, p$data$pj) >= 0, na.rm = TRUE))
    expect_true(all(c(p$data$pi, p$data$pj) <= 1, na.rm = TRUE))
    expect_true(is.integer(p$data$n))
    expect_true(nrow(p$data) == m * (m - 1) / 2)
})

test_that("plotInteractions(), which = 'heatmap', tunning", {
    p <- plotInteractions(x, "heatmap") +
        scale_fill_gradient(low = "#FFFF00", high = "#FF0000")

    # Same base checks
    expect_s3_class(p, "ggplot")
    expect_true(all(c(p$data$pi, p$data$pj) >= 0, na.rm = TRUE))
    expect_true(all(c(p$data$pi, p$data$pj) <= 1, na.rm = TRUE))
    expect_true(is.integer(p$data$n))
    expect_true(nrow(p$data) == m * (m - 1) / 2)

    # Color checks
    g <- ggplot_build(p)
    d1 <- g$data[[1]]
    d2 <- g$data[[2]]
    # Access through tiles coordinates
    # min <- d1[d1$x == max(d1$x) & d1$y == max(d1$y), "fill"]
    # expect_equal(min, "#FFFF00")
    expect_true("#FFFF00" %in% d1$fill)
    # max <- d1[d1$x == 7 & d1$y == 1, "fill"]
    # expect_equal(max, "#FF0000")
    expect_true("#FF0000" %in% d1$fill)
    # na <- d2[d2$x == 2 & d2$y == 1, "fill"]
    # expect_equal(na, "grey50")
    expect_true("grey50" %in% d2$fill)
})


test_that("plotInteractions(), which = 'network', metric = 'default'", {
    p <- .(plotInteractions(x, "network"))
    expect_s3_class(p, "recordedplot")
    p[[1]][[6]][[2]]$col
})

test_that("plotInteractions(), which = 'network', metric = 'jaccard'", {
    p <- .(plotInteractions(x, "network", "jaccard"))
    expect_s3_class(p, "recordedplot")
    p[[1]][[6]][[2]]$col
})

test_that("plotInteractions(), which = 'network', tunning", {
    p <- .(plotInteractions(
        x,
        which = "network",
        edge.color = "cyan",
        vertex.color = "pink",
        vertex.label.font = 2,
        vertex.label.color = "maroon"
    ))
    expect_s3_class(p, "recordedplot")
    # Test edge color
    expect_equal(p[[1]][[6]][[2]]$col, "cyan")
    # Vertex label color and font
    # expect_equal(p[[1]][[10]][[2]][[9]], "maroon")
    # expect_equal(p[[1]][[10]][[2]][[10]], 2)
    # Vertex color
    # expect_equal(p[[1]][[8]][[2]][[7]], "pink")
})

test_that("plotInteractions() uses min_prop for presence and co-occurrence", {
    # A and B both above 0.1 in two spots; A just above 0 in two more
    y <- rbind(
        c(A = 0.5, B = 0.5, C = 0),
        c(A = 0.4, B = 0.6, C = 0),
        c(A = 0.05, B = 0, C = 0.95),
        c(A = 0.05, B = 0, C = 0.95))
    df <- plotInteractions(y, "heatmap", min_prop = 0.1)$data
    ab <- df[df$from == "A" & df$to == "B", ]
    expect_identical(ab$n, 2L)
    expect_equal(c(ab$pi, ab$pj, ab$jaccard), c(1, 1, 1))
    # With min_prop = 0, A is present in all four spots
    df0 <- plotInteractions(y, "heatmap", min_prop = 0)$data
    ab0 <- df0[df0$from == "A" & df0$to == "B", ]
    expect_equal(c(ab0$pi, ab0$pj), c(0.5, 1))
})

test_that("plotInteractions() network edge widths are proportional", {
    df <- data.frame(n = c(0L, 1L, 2L, 4L), jaccard = c(0, 0.1, 0.2, NA))
    expect_equal(.edge_width(df, "prop"), c(0, 1.25, 2.5, 5))
    expect_equal(.edge_width(df, "jaccard"), c(0, 2.5, 5, 0))
    expect_equal(.edge_width(df["n"] * 0L, "prop"), c(0, 0, 0, 0))
    # A user-supplied edge.width is passed through
    expect_silent(.(plotInteractions(x, "network", edge.width = 1)))
})

test_that("plotInteractions() heatmap legend names the metric", {
    p <- plotInteractions(x, "heatmap", "jaccard")
    expect_identical(p$labels$fill, "Jaccard index")
    expect_identical(plotInteractions(x)$labels$fill, "Proportion")
})

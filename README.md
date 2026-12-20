# Welcome to `SPOTlight` <img src="inst/extdata/SPOTlight.png" width="200" align="right"/>

`SPOTlight` is available from [Bioconductor](https://bioconductor.org/packages/SPOTlight). The [vignette](https://bioconductor.org/packages/release/bioc/vignettes/SPOTlight/inst/doc/SPOTlight_kidney.html) walks through a full analysis, and [NEWS](NEWS) lists the changes in each version. Versions before the Bioconductor release are in the [spotlight-0.1.7 branch](https://github.com/MarcElosua/SPOTlight/tree/spotlight-0.1.7), with their [vignette](https://marcelosua.github.io/SPOTlight/).

`SPOTlight` deconvolutes mixtures of cells, such as spatial transcriptomics spots, using a single-cell reference. Originally developed for 10x Visium, it can be used for any technology that outputs mixtures of cells. It works with Bioconductor's `SingleCellExperiment` and `SpatialExperiment` classes, and provides plots to assess the results. Briefly, `SPOTlight` learns a topic profile for each cell type with a seeded non-negative matrix factorization (NMF), then finds the cell type proportions that best explain each mixture with non-negative least squares (NNLS).

<img src="vignettes/schematic.png" width="600"/>

## Installation

``` r
install.packages("BiocManager")
BiocManager::install("SPOTlight")
# Or the devel version
BiocManager::install("SPOTlight", version = "devel")
```

Alternatively, install the development version from GitHub:

``` r
BiocManager::install("MarcElosua/SPOTlight", ref = "devel")
```

## Usage

``` r
library(SPOTlight)
# sce: SingleCellExperiment with cell type labels in sce$type
# spe: SpatialExperiment with the spots to deconvolute
# mgs: marker genes, e.g. from scran::scoreMarkers()
mod <- trainNMF(sce, rownames(spe), groups = sce$type, mgs = mgs,
    group_id = "cluster", gene_id = "gene", weight_id = "mean.AUC")
res <- runDeconvolution(spe, mod$mod, mod$topic)
head(res$mat)
plotSpatialScatterpie(spe, res$mat, img = TRUE)
```

### References

-   Elosua-Bayes M, Nieto P, Mereu E, Gut I, Heyn H (2021): *SPOTlight: seeded NMF regression to deconvolute spatial transcriptomics spots with single-cell transcriptomes*. **Nucleic Acids Res** 49(9):e50. <doi:10.1093/nar/gkab043>.

------------------------------------------------------------------------

### Contributors

SPOTlight was originally developed by [Marc Elosua Bayes](https://github.com/MarcElosua/) and has received substantial additional contributions from [Helena L. Crowell](https://github.com/HelenaLC) and [Zach DeBruine](https://github.com/zdebruine).

### Issues - Ideas?

`SPOTlight` is still under active development. We greatly welcome (and highly encourage!) all feedback, bug reports and suggestions for improvement [here](https://github.com/MarcElosua/SPOTlight/issues). **Please make sure to raise issues with a [reproducible example](https://www.tidyverse.org/help/) and the output of your `sessionInfo()`.**

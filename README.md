# Welcome to `SPOTlight` <img src="inst/extdata/SPOTlight.png" width="200" align="right"/>

<!-- badges: start -->
[![Bioconductor release build](https://bioconductor.org/shields/build/release/bioc/SPOTlight.svg)](https://bioconductor.org/checkResults/release/bioc-LATEST/SPOTlight/)
[![Bioconductor devel build](https://bioconductor.org/shields/build/devel/bioc/SPOTlight.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/SPOTlight/)
[![Years in Bioconductor](https://bioconductor.org/shields/years-in-bioc/SPOTlight.svg)](https://bioconductor.org/packages/SPOTlight)
[![Downloads](https://bioconductor.org/shields/downloads/release/SPOTlight.svg)](https://bioconductor.org/packages/stats/bioc/SPOTlight/)
[![R-CMD-check-bioc](https://github.com/MarcElosua/SPOTlight/actions/workflows/check-bioc.yml/badge.svg)](https://github.com/MarcElosua/SPOTlight/actions/workflows/check-bioc.yml)
<!-- badges: end -->

`SPOTlight` deconvolutes mixtures of cells, such as spatial transcriptomics spots, using a single-cell reference. It estimates the proportion of each cell type in each spot. Originally developed for 10x Visium, it can be used for any technology that outputs mixtures of cells, and it works with Bioconductor's `SingleCellExperiment` and `SpatialExperiment` classes.

<img src="man/figures/README-scatterpie.png" width="800" alt="Cell type proportions of each Visium spot drawn as pie charts on a mouse kidney section"/>

*Mouse kidney section (10x Visium), each spot drawn as a pie of its estimated cell type composition. From the [vignette](https://bioconductor.org/packages/release/bioc/vignettes/SPOTlight/inst/doc/SPOTlight_kidney.html).*

## How it works

`SPOTlight` learns a topic profile for each cell type with a non-negative matrix factorization (NMF) of the single-cell data, seeded with each cell type's marker genes. It then projects each spot onto those topics and finds, with non-negative least squares (NNLS), the cell type proportions that best explain the spot.

<img src="vignettes/schematic.png" width="600" alt="Schematic of the SPOTlight workflow"/>

## Installation

``` r
install.packages("BiocManager")
BiocManager::install("SPOTlight")
# Or the Bioconductor devel version
BiocManager::install("SPOTlight", version = "devel")
# Or the development version from GitHub
BiocManager::install("MarcElosua/SPOTlight", ref = "devel")
```

## Quick start

This runs in seconds on simulated data; the [vignette](https://bioconductor.org/packages/release/bioc/vignettes/SPOTlight/inst/doc/SPOTlight_kidney.html) walks through a full analysis of a mouse kidney section.

``` r
library(SPOTlight)
set.seed(123)
sce <- mockSC(ng = 200, nc = 50, nt = 3)  # single-cell reference with labels
spe <- mockSP(sce)                        # mixtures with known proportions
mgs <- getMGS(sce)                        # marker genes (for real data, use scran::scoreMarkers())

# Train the model once, then deconvolute one or more datasets with it
mod <- trainNMF(sce, rownames(spe), groups = sce$type, mgs = mgs,
    group_id = "type", gene_id = "gene", weight_id = "weight")
res <- runDeconvolution(spe, mod$mod, mod$topic)
head(res$mat)     # proportions: spots x cell types
head(res$res_ss)  # share of each spot's signal the reference does not explain
```

`SPOTlight()` runs both steps at once.

## Visualization

| Function | Shows |
| --- | --- |
| `plotSpatialScatterpie()` | Each spot as a pie of its cell type proportions, optionally on the tissue image |
| `plotSpatialProportions()` | One map per cell type, spots coloured by its proportion (devel, from 1.19.5) |
| `plotSpatialResiduals()` | The residual of each spot on the tissue (devel, from 1.19.5) |
| `plotTopicProfiles()` | How well the NMF topics separate the cell types |
| `plotCorrelationMatrix()` | Correlation between cell type proportions across spots |
| `plotInteractions()` | How often cell types co-occur in the same spots |
| `plotImage()` | The tissue image of a `SpatialExperiment` or an image file |

<img src="man/figures/README-proportions.png" width="800" alt="Maps of the proportions of four kidney cell types across the section"/>

## What's new

See [NEWS](NEWS) for the changes in each version. Versions before the Bioconductor release are in the [spotlight-0.1.7 branch](https://github.com/MarcElosua/SPOTlight/tree/spotlight-0.1.7), with their [vignette](https://marcelosua.github.io/SPOTlight/).

## Citation

If you use `SPOTlight`, please cite (`citation("SPOTlight")` in R):

-   Elosua-Bayes M, Nieto P, Mereu E, Gut I, Heyn H (2021): *SPOTlight: seeded NMF regression to deconvolute spatial transcriptomics spots with single-cell transcriptomes*. **Nucleic Acids Res** 49(9):e50. [doi:10.1093/nar/gkab043](https://doi.org/10.1093/nar/gkab043).

------------------------------------------------------------------------

### Contributors

SPOTlight was originally developed by [Marc Elosua Bayes](https://github.com/MarcElosua/) and has received substantial additional contributions from [Helena L. Crowell](https://github.com/HelenaLC) and [Zach DeBruine](https://github.com/zdebruine).

### Issues - Ideas?

`SPOTlight` is still under active development. We greatly welcome (and highly encourage!) all feedback, bug reports and suggestions for improvement [here](https://github.com/MarcElosua/SPOTlight/issues). **Please make sure to raise issues with a [reproducible example](https://www.tidyverse.org/help/) and the output of your `sessionInfo()`.**

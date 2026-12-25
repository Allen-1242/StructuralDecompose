
# StructuralDecompose <img src='man/figures/logo.png' align="right" height="139" />

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/StructuralDecompose)](https://CRAN.R-project.org/package=StructuralDecompose)
[![GitHub version](https://img.shields.io/github/r-package/v/Allen-1242/StructuralDecompose?label=GitHub)](https://github.com/Allen-1242/StructuralDecompose)
[![Total CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/StructuralDecompose)](https://CRAN.R-project.org/package=StructuralDecompose)
<!-- badges: end -->

**Note:** Website documentation is still under
construction.

Published write up, will be coming soon to the R Journal : https://arxiv.org/pdf/2510.04974

**StructuralDecompose** is an algorithm suited to the decomposition of a
time series into its component terms of trend, seasonality, and
residuals. It is well suited to decompose a series in the presence of
significant level shifts.

The algorithm outputs the decomposed trend, seasonality, residuals, as
well as anomalies detected.

A Python version is available at [PyStructuralDecompose](https://github.com/Allen-1242/PyStructuralDecompose).

## Installation

The `StructuralDecompose` package is now available on CRAN.

You can install it like so:

| Type        | Source | Command                                                               |
|-------------|--------|-----------------------------------------------------------------------|
| Release     | CRAN   | `install.packages("StructuralDecompose")`                             |
| Development | GitHub | `devtools::install_github("Allen-1242/StructuralDecompose")` |

Once installed, load the package using:

``` r
library(StructuralDecompose)
```

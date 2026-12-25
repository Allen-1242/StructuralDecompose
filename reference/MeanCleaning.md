# Mean level checks

Mean level checks

## Usage

``` r
MeanCleaning(timeseries, mean_level = 0.25, breaks, window = 4)
```

## Arguments

- timeseries:

  Given time series

- mean_level:

  Minimum relative mean distance between the points on either side of a
  breakpoint for it to be retained

- breaks:

  Breakpoints returned

- window:

  Number of points on each side of a breakpoint used to compute the
  local means

## Value

The cleaned set of breakpoints

## Examples

``` r
MeanCleaning(timeseries = StructuralDecompose::Nile_dataset[,1], breaks = c(1,4,5))
#> [1]   0 100

MeanCleaning(timeseries = runif(n = 50, min = 1, max = 10), breaks = c(1,4,5))
#> [1]  0 50
```

# Minimum level length checks

Minimum level length checks

## Usage

``` r
LevelCheck(timeseries, breaks, level_length = 10, max_iter = 1e+05)
```

## Arguments

- timeseries:

  Given time series

- breaks:

  Breakpoints returned

- level_length:

  Minimum number of points required for a level

- max_iter:

  Maximum number of merge iterations, used as an infinite loop guard

## Value

The cleaned set of breakpoints

## Examples

``` r
LevelCheck(timeseries = StructuralDecompose::Nile_dataset[,1], breaks = c(1,4,5))
#> [1]   0 100

LevelCheck(timeseries = runif(n = 50, min = 1, max = 10), breaks = c(1,4,5))
#> [1]  0 50
```

# Median level checks

Median level checks

## Usage

``` r
MedianCleaning(
  timeseries,
  median_level = 0.1,
  breaks,
  frequency = 52,
  max_iter = 10000
)
```

## Arguments

- timeseries:

  Given time series

- median_level:

  Maximum relative median distance between two adjacent levels for them
  to be merged

- breaks:

  Breaks identified

- frequency:

  Time series frequency, defaults to 52 points

- max_iter:

  Maximum number of merge iterations, used as an infinite loop guard

## Value

The cleaned set of breakpoints

## Examples

``` r
MedianCleaning(timeseries = StructuralDecompose::Nile_dataset[,1], breaks = c(1,4,5))
#> [1] 1 5

MedianCleaning(timeseries = runif(n = 50, min = 1, max = 10), breaks = c(1,4,5))
#> [1] 1 4 5
```

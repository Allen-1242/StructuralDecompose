# Seasonal breakpoint pruning

Removes breakpoints that recur at approximately the seasonal frequency,
since these are likely seasonal artefacts rather than structural level
shifts. The first and last entries of `breaks` are treated as series
boundaries and are always retained.

## Usage

``` r
SeasonalBreaks(breaks, frequency, tolerance = 0.1, min_repetitions = 3)
```

## Arguments

- breaks:

  Numeric vector of candidate breakpoints, including the series
  boundaries (0 and the series length)

- frequency:

  Time series frequency

- tolerance:

  Relative tolerance around `frequency` when matching seasonal spacing

- min_repetitions:

  Minimum number of linked breakpoints required to classify a group as
  seasonal

## Value

Numeric vector of breakpoints with seasonal repeats removed

## Examples

``` r
SeasonalBreaks(breaks = c(0, 52, 104, 156, 200), frequency = 52)
#> [1]   0 200
SeasonalBreaks(breaks = c(0, 30, 75, 200), frequency = 52)
#> [1]   0  30  75 200
```

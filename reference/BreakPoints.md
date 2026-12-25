# Generation of breakpoints

Generation of breakpoints

## Usage

``` r
BreakPoints(
  timeseries,
  frequency = 52,
  break_algorithm = "strucchange",
  break_level = 0.05
)
```

## Arguments

- timeseries:

  Given time series

- frequency:

  Time series frequency, defaults to 52 points

- break_algorithm:

  Breakpoint algorithm to be used. One of 'strucchange', 'changepoint'
  or 'segmented'. Defaults to 'strucchange'

- break_level:

  Additional parameter for the breakpoint algorithm. For 'strucchange'
  this is the minimal segment size h, as a fraction of the series
  length. Short series need a larger value. Defaults to 0.05

## Value

A numeric vector of breakpoints, always including 0 and the series
length

## Examples

``` r
BreakPoints(timeseries = seq(100), frequency = 52, break_level = 0.05)
#>  [1]   0   5  11  17  22  28  33  38  43  48  53  59  64  69  74  79  84  89  94
#> [20] 100
BreakPoints(timeseries = StructuralDecompose::Nile_dataset[,1],
            frequency = 52, break_level = 0.1)
#> [1]   0  28 100
```

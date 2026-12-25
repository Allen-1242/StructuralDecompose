# Changelog

## StructuralDecompose (development version)

- The default `break_level` is 0.05 again. With 0.01, no breakpoints
  were found in series shorter than 200 points.
- [`BreakPoints()`](../reference/BreakPoints.md) now warns when
  ‘strucchange’ cannot look for breakpoints, instead of silently
  returning none.

## StructuralDecompose 0.1.1

CRAN release: 2023-02-13

- Changed CRAN version to 0.1.1

- Fixed spelling in Description file by enclosing package names in
  single quotes

## StructuralDecompose 0.1.0.9000

- Updated examples for all functions

- Moved from print() to warnings() for all console output

- Updated the description file with <Authors@R> syntax

- Extended the description paragraph

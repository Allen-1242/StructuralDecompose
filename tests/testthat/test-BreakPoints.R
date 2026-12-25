test_that("the default settings find the level shift in the Nile data", {
  nile <- StructuralDecompose::Nile_dataset[, 1]

  expect_equal(BreakPoints(nile), c(0, 28, 100))
  expect_equal(StructuralDecompose(nile)$breakpoints, c(0, 28, 100))
})

test_that("a series too short for break_level gives a warning", {
  short <- rep(c(10, 30), each = 15) + sin(1:30)

  expect_warning(breaks <- BreakPoints(short), "larger break_level")
  expect_equal(breaks, c(0, 30))
  expect_equal(BreakPoints(short, break_level = 0.2), c(0, 15, 30))
})

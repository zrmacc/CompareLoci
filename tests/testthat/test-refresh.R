test_that("coordinates are one-based inclusive integers", {
  for (s in c(0, 1.5, 4)) {
    expect_error(DF2GR(data.frame(chr = 1, start = s, end = 3)), "coordinates")
  }
  x <- data.frame(chr = 1, start = 1, end = 3)
  expect_equal(OverlapIndices(x, transform(x, start = 3))$right_idx, 1L)
})

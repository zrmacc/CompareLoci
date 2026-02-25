suppressPackageStartupMessages({
  library(dplyr)
  library(testthat)
})

# -----------------------------------------------------------------------------
# OverlapIndices
# -----------------------------------------------------------------------------

test_that("OverlapIndices returns correct index pairs for 1:1 and many:many", {
  left <- data.frame(
    chr = c(1, 1, 1),
    start = c(1, 100, 1000),
    end = c(10, 110, 1010)
  )
  right <- data.frame(
    chr = c(1, 1, 1),
    start = c(5, 105, 1011),
    end = c(15, 108, 1015)
  )
  obs <- OverlapIndices(left, right)
  exp <- data.frame(left_idx = c(1L, 2L), right_idx = c(1L, 2L))
  expect_equal(obs, exp)
})

test_that("OverlapIndices handles one left overlapping multiple right", {
  left <- data.frame(
    chr = c(1, 2),
    start = c(1, 1),
    end = c(1000, 1000)
  )
  right <- data.frame(
    chr = c(0, 1, 1),
    start = c(1, 10, 100),
    end = c(1, 20, 200)
  )
  obs <- suppressWarnings(OverlapIndices(left, right))
  exp <- data.frame(left_idx = c(1L, 1L), right_idx = c(2L, 3L))
  expect_equal(obs, exp)
})

test_that("OverlapIndices returns empty data frame when no overlaps", {
  left <- data.frame(chr = 1, start = 1, end = 10)
  right <- data.frame(
    chr = c(1, 2),
    start = c(20, 1),
    end = c(30, 10)
  )
  obs <- OverlapIndices(left, right)
  exp <- data.frame(left_idx = integer(), right_idx = integer())
  expect_equal(obs, exp)
})

test_that("OverlapIndices handles empty left or right", {
  empty_df <- data.frame(chr = integer(), start = integer(), end = integer())
  one <- data.frame(chr = 1, start = 1, end = 10)

  obs_left_empty <- OverlapIndices(empty_df, one)
  expect_equal(nrow(obs_left_empty), 0)
  expect_named(obs_left_empty, c("left_idx", "right_idx"))

  obs_right_empty <- OverlapIndices(one, empty_df)
  expect_equal(nrow(obs_right_empty), 0)
  expect_named(obs_right_empty, c("left_idx", "right_idx"))
})

test_that("OverlapIndices accepts custom column names", {
  left <- data.frame(CHR = 1, START = 1, END = 100)
  right <- data.frame(CHR = 1, START = 50, END = 150)
  obs <- OverlapIndices(
    left, right,
    left_chr_name = "CHR", left_start_name = "START", left_end_name = "END",
    right_chr_name = "CHR", right_start_name = "START", right_end_name = "END"
  )
  expect_equal(obs, data.frame(left_idx = 1L, right_idx = 1L))
})

# -----------------------------------------------------------------------------
# FindOverlaps
# -----------------------------------------------------------------------------

test_that("FindOverlaps returns one row per left locus with overlap info", {
  left <- data.frame(
    chr = c(1, 1, 1),
    start = c(1, 100, 1000),
    end = c(10, 110, 1010)
  )
  right <- data.frame(
    chr = c(1, 1, 1),
    start = c(5, 105, 1011),
    end = c(15, 108, 1015)
  )
  obs <- FindOverlaps(left, right)
  exp <- data.frame(
    left_idx = c(1, 2, 3),
    left_chr = c(1, 1, 1),
    left_start = c(1, 100, 1000),
    left_end = c(10, 110, 1010),
    right_idx = c(1, 2, NA),
    right_chr = c(1, 1, NA),
    right_start = c(5, 105, NA),
    right_end = c(15, 108, NA),
    any_overlaps = c(TRUE, TRUE, FALSE)
  )
  expect_equal(obs, exp)
})

test_that("FindOverlaps gives multiple rows when one left overlaps multiple right", {
  left <- data.frame(chr = 1, start = 1, end = 200)
  right <- data.frame(
    chr = c(1, 1),
    start = c(10, 100),
    end = c(20, 110)
  )
  obs <- FindOverlaps(left, right)
  expect_equal(nrow(obs), 2)
  expect_equal(obs$left_idx, c(1, 1))
  expect_equal(obs$right_idx, c(1, 2))
  expect_true(all(obs$any_overlaps))
})

test_that("FindOverlaps is asymmetric (reversing arguments changes result)", {
  left <- data.frame(
    chr = c(1, 1, 1),
    start = c(1, 100, 1000),
    end = c(10, 110, 1010)
  )
  right <- data.frame(
    chr = c(1, 1, 1),
    start = c(5, 105, 1011),
    end = c(15, 108, 1015)
  )
  obs_rev <- FindOverlaps(right, left)
  exp <- data.frame(
    left_idx = c(1, 2, 3),
    left_chr = c(1, 1, 1),
    left_start = c(5, 105, 1011),
    left_end = c(15, 108, 1015),
    right_idx = c(1, 2, NA),
    right_chr = c(1, 1, NA),
    right_start = c(1, 100, NA),
    right_end = c(10, 110, NA),
    any_overlaps = c(TRUE, TRUE, FALSE)
  )
  expect_equal(obs_rev, exp)
})

test_that("FindOverlaps with no overlaps returns NAs for right columns", {
  left <- data.frame(chr = 1, start = 1, end = 10)
  right <- data.frame(
    chr = c(1, 2),
    start = c(20, 1),
    end = c(30, 10)
  )
  obs <- FindOverlaps(left, right)
  expect_equal(nrow(obs), 1)
  expect_equal(obs$left_idx, 1)
  expect_true(is.na(obs$right_idx))
  expect_false(obs$any_overlaps)
})

test_that("FindOverlaps with empty left returns zero-row data frame with expected columns", {
  empty <- data.frame(chr = integer(), start = integer(), end = integer())
  right <- data.frame(chr = 1, start = 1, end = 10)
  obs <- FindOverlaps(empty, right)
  expect_equal(nrow(obs), 0)
  expect_true(all(c("left_idx", "left_chr", "left_start", "left_end",
                    "right_idx", "right_chr", "right_start", "right_end",
                    "any_overlaps") %in% names(obs)))
})

test_that("FindOverlaps accepts custom column names", {
  left <- data.frame(seq = 1, from = 1, to = 100)
  right <- data.frame(seq = 1, from = 50, to = 150)
  obs <- FindOverlaps(
    left, right,
    left_chr_name = "seq", left_start_name = "from", left_end_name = "to",
    right_chr_name = "seq", right_start_name = "from", right_end_name = "to"
  )
  expect_equal(obs$left_idx, 1)
  expect_equal(obs$any_overlaps, TRUE)
})

test_that("FindOverlaps errors on non-data-frame inputs", {
  left <- data.frame(chr = 1, start = 1, end = 10)
  expect_error(FindOverlaps(1, left), "must be data frames")
  expect_error(FindOverlaps(left, 1:5), "must be data frames")
})

# -----------------------------------------------------------------------------
# CalcOverlapStats
# -----------------------------------------------------------------------------

test_that("CalcOverlapStats returns overlap S4 object with correct slots", {
  left <- data.frame(
    chr = c(1, 1, 1),
    start = c(1, 200, 400),
    end = c(100, 300, 500)
  )
  right <- data.frame(
    chr = c(1, 1, 1),
    start = c(20, 50, 440),
    end = c(25, 55, 450)
  )
  out <- CalcOverlapStats(left, right)

  expect_s4_class(out, "overlap")
  expect_identical(out@n_left, 3L)
  expect_identical(out@n_right, 3L)
  expect_equal(out@left_overlapping, c(1, 3))
  expect_equal(out@right_overlapped, c(1, 2, 3))
  # One row per left locus (left 1 overlaps two right -> 2 rows; left 2 and 3 -> 1 each)
  expect_identical(nrow(out@overlaps), 4L)
  expect_identical(nrow(out@left), 3L)
  expect_identical(nrow(out@right), 3L)
  expect_equal(out@left$chr, left$chr)
  expect_equal(out@left$start, left$start)
  expect_equal(out@left$end, left$end)
})

test_that("CalcOverlapStats with empty left or right gives sensible slots", {
  empty <- data.frame(chr = integer(), start = integer(), end = integer())
  one <- data.frame(chr = 1, start = 1, end = 10)

  out_left_empty <- CalcOverlapStats(empty, one)
  expect_s4_class(out_left_empty, "overlap")
  expect_equal(out_left_empty@n_left, 0)
  expect_equal(out_left_empty@n_right, 1)
  expect_equal(out_left_empty@left_overlapping, integer(0))
  expect_equal(out_left_empty@right_overlapped, integer(0))

  out_right_empty <- CalcOverlapStats(one, empty)
  expect_equal(out_right_empty@n_left, 1)
  expect_equal(out_right_empty@n_right, 0)
  expect_equal(out_right_empty@left_overlapping, integer(0))
  expect_equal(out_right_empty@right_overlapped, integer(0))
})

test_that("CalcOverlapStats accepts custom column names", {
  left <- data.frame(Chr = 1, Start = 1, End = 100)
  right <- data.frame(Chr = 1, Start = 50, End = 150)
  out <- CalcOverlapStats(
    left, right,
    left_chr_name = "Chr", left_start_name = "Start", left_end_name = "End",
    right_chr_name = "Chr", right_start_name = "Start", right_end_name = "End"
  )
  expect_s4_class(out, "overlap")
  expect_equal(out@left_overlapping, 1)
  expect_equal(out@right_overlapped, 1)
})

test_that("overlap object prints and shows without error", {
  left <- data.frame(chr = 1, start = 1, end = 100)
  right <- data.frame(chr = 1, start = 50, end = 150)
  out <- CalcOverlapStats(left, right)
  expect_no_error(print(out))
  expect_no_error(show(out))
})

suppressPackageStartupMessages({
  library(dplyr)
  library(testthat)
})

# -----------------------------------------------------------------------------
# DF2GR
# -----------------------------------------------------------------------------

test_that("DF2GR returns GRanges with correct coordinates and metadata", {
  data <- data.frame(
    chr = c(1, 2, 3),
    start = c(101, 201, 301),
    end = c(110, 220, 330),
    covar = c(1.1, 2.2, 3.3)
  )
  gr <- DF2GR(data)
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 3)
  expect_equal(as.character(GenomicRanges::seqnames(gr)), c("1", "2", "3"))
  expect_equal(GenomicRanges::start(gr), c(101, 201, 301))
  expect_equal(GenomicRanges::end(gr), c(110, 220, 330))
  expect_equal(GenomicRanges::mcols(gr)$covar, c(1.1, 2.2, 3.3))
})

test_that("DF2GR accepts custom column names", {
  data <- data.frame(
    CHR = c(1, 2),
    START = c(10, 20),
    END = c(15, 25)
  )
  gr <- DF2GR(
    data,
    chr_name = "CHR",
    start_name = "START",
    end_name = "END"
  )
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 2)
  expect_equal(GenomicRanges::start(gr), c(10, 20))
})

test_that("DF2GR handles empty data frame", {
  empty <- data.frame(
    chr = integer(),
    start = integer(),
    end = integer()
  )
  gr <- DF2GR(empty)
  expect_s4_class(gr, "GRanges")
  expect_equal(length(gr), 0)
})

test_that("DF2GR errors on non-data-frame input", {
  gr <- GenomicRanges::GRanges("1", IRanges::IRanges(1, 10))
  expect_error(DF2GR(gr), "not a data frame")
})

# -----------------------------------------------------------------------------
# GR2DF
# -----------------------------------------------------------------------------

test_that("GR2DF returns data frame with default column names", {
  data <- data.frame(
    chr = c(1, 2, 3),
    start = c(101, 201, 301),
    end = c(110, 220, 330),
    covar = c(1.1, 2.2, 3.3)
  )
  gr <- DF2GR(data)
  df <- GR2DF(gr)
  expect_s3_class(df, "data.frame")
  expect_true(all(c("chr", "start", "end", "covar") %in% names(df)))
  expect_equal(as.character(df$chr), c("1", "2", "3"))
  expect_equal(df$start, c(101, 201, 301))
  expect_equal(df$end, c(110, 220, 330))
  expect_equal(df$covar, c(1.1, 2.2, 3.3))
})

test_that("GR2DF accepts custom column names", {
  data <- data.frame(
    chr = c(1, 2, 3),
    start = c(101, 201, 301),
    end = c(110, 220, 330),
    covar = c(1.1, 2.2, 3.3)
  )
  gr <- DF2GR(data)
  df <- GR2DF(
    gr,
    chr_name = "CHR",
    start_name = "START",
    end_name = "END"
  )
  expect_true(all(c("CHR", "START", "END", "covar") %in% names(df)))
  expect_equal(df$START, c(101, 201, 301))
})

test_that("GR2DF handles empty GRanges", {
  empty_gr <- GenomicRanges::GRanges()
  df <- GR2DF(empty_gr)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 0)
  expect_true(all(c("chr", "start", "end") %in% names(df)))
})

test_that("GR2DF errors on non-GRanges input", {
  expect_error(GR2DF(data.frame(x = 1)), "not a GRanges")
})

# -----------------------------------------------------------------------------
# Round-trip
# -----------------------------------------------------------------------------

test_that("DF2GR and GR2DF round-trip preserves data", {
  data <- data.frame(
    chr = c(1, 2, 2),
    start = c(100, 200, 300),
    end = c(150, 250, 350),
    score = c(1, 2, 3)
  )
  gr <- DF2GR(data)
  back <- GR2DF(gr)
  expect_equal(as.character(back$chr), as.character(data$chr))
  expect_equal(back$start, data$start)
  expect_equal(back$end, data$end)
  expect_equal(back$score, data$score)
})

test_that("GR2DF then DF2GR round-trip with custom names preserves structure", {
  gr <- GenomicRanges::GRanges(
    seqnames = S4Vectors::Rle(c("1", "2")),
    ranges = IRanges::IRanges(start = c(1, 10), end = c(5, 20))
  )
  df <- GR2DF(gr, chr_name = "seq", start_name = "from", end_name = "to")
  gr2 <- DF2GR(df, chr_name = "seq", start_name = "from", end_name = "to")
  expect_equal(GenomicRanges::seqnames(gr2), GenomicRanges::seqnames(gr))
  expect_equal(GenomicRanges::start(gr2), GenomicRanges::start(gr))
  expect_equal(GenomicRanges::end(gr2), GenomicRanges::end(gr))
})

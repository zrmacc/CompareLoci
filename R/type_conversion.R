#' Convert a data frame to a GRanges object
#'
#' Builds a \code{\link[GenomicRanges]{GRanges}} object from a data frame with
#' chromosome and start/end columns. All other columns are preserved as
#' metadata (\code{mcols}). Useful for using \pkg{GenomicRanges} utilities
#' (e.g. \code{findOverlaps}, \code{reduce}) on table-based locus data.
#'
#' @param data A data frame with at least chromosome and start/end columns.
#' @param chr_name Name of the column containing chromosome (or sequence) IDs.
#' @param start_name Name of the column containing the start coordinate (1-based).
#' @param end_name Name of the column containing the end coordinate (inclusive).
#' @return A \code{\link[GenomicRanges]{GRanges}} object. \code{mcols} contain
#'   any columns from \code{data} other than the three coordinate columns.
#' @seealso \code{\link{GR2DF}} for the reverse conversion; \code{\link{OverlapIndices}}
#'   uses \code{DF2GR} internally.
#' @importFrom dplyr all_of "%>%"
#' @export
#' @examples
#' df <- data.frame(chr = c(1, 2), start = c(100, 200), end = c(150, 250), score = 1:2)
#' gr <- DF2GR(df)
#' gr
#' GenomicRanges::mcols(gr)
DF2GR <- function(
  data,
  chr_name = "chr",
  start_name = "start",
  end_name = "end"
) {

  if (!methods::is(data, "data.frame")) {
    stop("Input is not a data frame.")
  }
  
  # Rename.
  cols <- c(chr_name, start_name, end_name)
  if (!identical(cols, c("chr", "start", "end")) ||
      !all(cols %in% names(data)) || anyDuplicated(names(data))) {
    data <- data %>% dplyr::rename(
      chr = all_of(chr_name), start = all_of(start_name), end = all_of(end_name)
    )
  }
  valid <- function(x) is.numeric(x) && all(is.finite(x) & x >= 1 &
    x == floor(x) & x <= .Machine$integer.max)
  if (!valid(data$start) || !valid(data$end) || any(data$end < data$start))
    stop("Expected positive integer coordinates with start <= end.")
  out <- GenomicRanges::GRanges(
    seqnames = S4Vectors::Rle(data$chr),
    ranges = IRanges::IRanges(
      start = data$start,
      end = data$end
    )
  )
  
  # Meta-data columns.
  meta_data_columns <- colnames(data)
  meta_data_columns <- setdiff(
    meta_data_columns,
    c("chr", "start", "end")
  )
  meta_data <- if (identical(class(data), "data.frame")) {
    data[meta_data_columns]
  } else {
    data %>% dplyr::select(all_of(meta_data_columns))
  }
  GenomicRanges::mcols(out) <- meta_data
  
  return(out)
}


#' Convert a GRanges object to a data frame
#'
#' Converts a \code{\link[GenomicRanges]{GRanges}} object to a data frame with
#' configurable column names for sequence, start, and end. The \code{width} and
#' \code{strand} columns from \code{as.data.frame(gr)} are dropped; all
#' metadata columns (\code{mcols}) are kept.
#'
#' @param gr A \code{\link[GenomicRanges]{GRanges}} object.
#' @param chr_name Name to use for the sequence/chromosome column (default
#'   \code{"chr"}).
#' @param start_name Name to use for the start coordinate column (default
#'   \code{"start"}).
#' @param end_name Name to use for the end coordinate column (default
#'   \code{"end"}).
#' @return A data frame with columns \code{chr_name}, \code{start_name},
#'   \code{end_name}, plus any metadata columns. \code{seqnames} is converted
#'   to a factor (or character, depending on \code{as.data.frame}).
#' @seealso \code{\link{DF2GR}} for the reverse conversion.
#' @importFrom dplyr "%>%"
#' @importFrom methods is
#' @importFrom rlang ":="
#' @export
#' @examples
#' gr <- GenomicRanges::GRanges(c("1", "2"), IRanges::IRanges(c(1, 10), c(5, 20)))
#' GR2DF(gr)
#' GR2DF(gr, chr_name = "seq", start_name = "from", end_name = "to")
GR2DF <- function(
  gr,
  chr_name = "chr",
  start_name = "start",
  end_name = "end"
) {

  if (!methods::is(gr, "GRanges")) {
    stop("Input is not a GRanges object.")
  }
  
  width <- NULL
  strand <- NULL
  seqnames <- NULL
  start <- NULL
  end <- NULL
  
  out <- as.data.frame(gr) %>%
    dplyr::select(-width, -strand) %>%
    dplyr::rename(
      !!chr_name := seqnames,
      !!start_name := start,
      !!end_name := end
    )
  return(out)
}

#' Overlap indices between two sets of loci
#'
#' Returns the index pairs of loci that overlap: each row corresponds to one
#' overlapping pair (one locus from \code{left}, one from \code{right}).
#' Uses \code{\link[GenomicRanges]{findOverlaps}} from the \pkg{GenomicRanges}
#' package; any overlap (including abutting) is counted.
#'
#' @param left Data frame containing the first set of loci (chromosome and
#'   start/end columns).
#' @param right Data frame containing the second set of loci.
#' @param left_chr_name Name of the chromosome column in \code{left}.
#' @param left_start_name Name of the start position column in \code{left}.
#' @param left_end_name Name of the end position column in \code{left}.
#' @param right_chr_name Name of the chromosome column in \code{right}.
#' @param right_start_name Name of the start position column in \code{right}.
#' @param right_end_name Name of the end position column in \code{right}.
#' @return A data frame with columns \code{left_idx} (row index in \code{left})
#'   and \code{right_idx} (row index in \code{right}). One row per overlapping
#'   pair; a locus may appear in multiple rows if it overlaps several others.
#' @seealso \code{\link{FindOverlaps}} for a table keyed by left locus;
#'   \code{\link{CalcOverlapStats}} for summary counts; \code{\link{DF2GR}} for
#'   the data-frame-to-GRanges conversion used internally.
#' @export
#' @examples
#' left <- data.frame(chr = c(1, 1), start = c(1, 100), end = c(50, 150))
#' right <- data.frame(chr = c(1, 1), start = c(25, 120), end = c(30, 130))
#' OverlapIndices(left, right)
OverlapIndices <- function(
    left,
    right,
    left_chr_name = "chr",
    left_start_name = "start",
    left_end_name = "end",
    right_chr_name = "chr",
    right_start_name = "start",
    right_end_name = "end"
) {
  gr1 <- DF2GR(left, left_chr_name, left_start_name, left_end_name)
  gr2 <- DF2GR(right, right_chr_name, right_start_name, right_end_name)
  indices <- as.data.frame(GenomicRanges::findOverlaps(gr1, gr2))
  colnames(indices) <- c("left_idx", "right_idx")
  return(indices)
}


# -----------------------------------------------------------------------------


#' Find overlaps with one row per left locus
#'
#' For each locus in \code{left}, reports whether it overlaps any locus in
#' \code{right} and, if so, the coordinates of one overlapping right locus.
#' When a left locus overlaps multiple right loci, it appears in multiple rows.
#' The result is asymmetric: \code{FindOverlaps(left, right)} is keyed by
#' \code{left}; \code{FindOverlaps(right, left)} is keyed by \code{right}.
#'
#' @param left Data frame containing the first set of loci.
#' @param right Data frame containing the second set of loci.
#' @param left_chr_name Name of the chromosome column in \code{left}.
#' @param left_start_name Name of the start position column in \code{left}.
#' @param left_end_name Name of the end position column in \code{left}.
#' @param right_chr_name Name of the chromosome column in \code{right}.
#' @param right_start_name Name of the start position column in \code{right}.
#' @param right_end_name Name of the end position column in \code{right}.
#' @return A data frame with one row per (left locus, overlapping right locus)
#'   pair. Columns include \code{left_idx}, \code{left_chr}, \code{left_start},
#'   \code{left_end}, \code{right_idx}, \code{right_chr}, \code{right_start},
#'   \code{right_end}, and \code{any_overlaps}. Left loci with no overlap have
#'   \code{NA} in the right columns and \code{any_overlaps = FALSE}.
#' @seealso \code{\link{OverlapIndices}} for index pairs only;
#'   \code{\link{CalcOverlapStats}} for an \code{\linkS4class{overlap}} object.
#' @importFrom dplyr all_of "%>%"
#' @export
#' @examples
#' left <- data.frame(chr = c(1, 1), start = c(1, 100), end = c(50, 150))
#' right <- data.frame(chr = c(1, 1), start = c(25, 120), end = c(30, 130))
#' FindOverlaps(left, right)
FindOverlaps <- function(
    left,
    right,
    left_chr_name = "chr",
    left_start_name = "start",
    left_end_name = "end",
    right_chr_name = "chr",
    right_start_name = "start",
    right_end_name = "end"
) {
  if (!methods::is(left, "data.frame") || !methods::is(right, "data.frame")) {
    stop("'left' and 'right' must be data frames.")
  }
  
  # Rename chr, start, end.
  left <- left %>%
    dplyr::rename(
      chr = all_of(left_chr_name),
      start = all_of(left_start_name),
      end = all_of(left_end_name)
    )
  right <- right %>%
    dplyr::rename(
      chr = all_of(right_chr_name),
      start = all_of(right_start_name),
      end = all_of(right_end_name)
    )
  
  # Overlaps.
  overlap_indices <- OverlapIndices(left, right)
  
  # Prefix right.
  right$idx <- seq_len(nrow(right))
  colnames(right) <- paste0("right_", colnames(right))
  
  # Inner join overlaps with right.
  overlap_indices <- overlap_indices %>%
    dplyr::inner_join(right, by = "right_idx")
  
  # Prefix left.
  left$idx <- seq_len(nrow(left))
  colnames(left) <- paste0("left_", colnames(left))
  
  # Left join left loci with overlaps.
  right_idx <- NULL
  out <- left %>%
    dplyr::left_join(overlap_indices, by = "left_idx") %>%
    dplyr::mutate(
      any_overlaps = !is.na(right_idx)
    ) %>%
    dplyr::relocate(
      "left_idx", "left_chr", "left_start", "left_end",
      "right_idx", "right_chr", "right_start", "right_end"
    )
  return(out)
}


# -----------------------------------------------------------------------------


#' Calculate overlap statistics
#'
#' Builds an \code{\linkS4class{overlap}} object summarizing how many loci in
#' \code{left} overlap at least one locus in \code{right}, and how many loci in
#' \code{right} are overlapped by at least one in \code{left}. The object also
#' stores the full overlap table and the input locus tables (with standardized
#' column names). Use \code{show()} or \code{print()} to display the summary.
#'
#' @param left Data frame containing the first set of loci.
#' @param right Data frame containing the second set of loci.
#' @param left_chr_name Name of the chromosome column in \code{left}.
#' @param left_start_name Name of the start position column in \code{left}.
#' @param left_end_name Name of the end position column in \code{left}.
#' @param right_chr_name Name of the chromosome column in \code{right}.
#' @param right_start_name Name of the start position column in \code{right}.
#' @param right_end_name Name of the end position column in \code{right}.
#' @return An S4 object of class \code{\linkS4class{overlap}} with slots
#'   \code{left}, \code{right}, \code{overlaps}, \code{left_overlapping},
#'   \code{right_overlapped}, \code{n_left}, \code{n_right}.
#' @seealso \code{\linkS4class{overlap}} for slot details; \code{\link{FindOverlaps}};
#'   \code{\link{OverlapIndices}}.
#' @importFrom dplyr all_of "%>%"
#' @export
#' @examples
#' left <- data.frame(chr = c(1, 1), start = c(1, 100), end = c(50, 150))
#' right <- data.frame(chr = c(1, 1), start = c(25, 120), end = c(30, 130))
#' stats <- CalcOverlapStats(left, right)
#' show(stats)
#' stats@left_overlapping
#' stats@right_overlapped
CalcOverlapStats <- function(
    left,
    right,
    left_chr_name = "chr",
    left_start_name = "start",
    left_end_name = "end",
    right_chr_name = "chr",
    right_start_name = "start",
    right_end_name = "end"
) {
  
  # Rename chr, start, end.
  left <- left %>%
    dplyr::rename(
      chr = all_of(left_chr_name),
      start = all_of(left_start_name),
      end = all_of(left_end_name)
    )
  right <- right %>%
    dplyr::rename(
      chr = all_of(right_chr_name),
      start = all_of(right_start_name),
      end = all_of(right_end_name)
    )
  
  # Find overlaps.
  overlaps <- FindOverlaps(left, right)
  n_left <- nrow(left)
  n_right <- nrow(right)
  
  # Number of loci on the right overlapped by a locus on the left.
  right_overlapped <- setdiff(unique(overlaps$right_idx), NA)
  
  # Number of loci on the left that overlap at least 1 locus on the right.
  left_overlapping <- unique(overlaps$left_idx[overlaps$any_overlaps])
  
  out <- methods::new(
    Class = "overlap",
    left = left,
    right = right,
    overlaps = overlaps,
    left_overlapping = left_overlapping,
    right_overlapped = right_overlapped,
    n_left = n_left,
    n_right = n_right
  )
  return(out)
}
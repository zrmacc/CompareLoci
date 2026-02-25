#' S4 class for overlap statistics
#'
#' Returned by \code{\link{CalcOverlapStats}}. Stores the input locus tables,
#' the full overlap table from \code{\link{FindOverlaps}}, and summary indices
#' and counts.
#'
#' @slot left Data frame of left loci (with standardized \code{chr}, \code{start},
#'   \code{end} column names).
#' @slot right Data frame of right loci (standardized column names).
#' @slot overlaps Data frame returned by \code{FindOverlaps(left, right)}:
#'   one row per left locus (or per left-right pair when a left locus has
#'   multiple overlaps), with \code{any_overlaps} and right-locus columns.
#' @slot left_overlapping Integer vector of row indices in \code{left} that
#'   overlap at least one locus in \code{right}.
#' @slot right_overlapped Integer vector of row indices in \code{right} that
#'   are overlapped by at least one locus in \code{left}.
#' @slot n_left Number of rows in \code{left}.
#' @slot n_right Number of rows in \code{right}.
#' @seealso \code{\link{CalcOverlapStats}}, \code{\link{FindOverlaps}},
#'   \code{\link{print.overlap}}.
#' @exportClass overlap

setClass(
  Class = "overlap",
  representation = representation(
    left = "data.frame",
    right = "data.frame",
    overlaps = "data.frame",
    left_overlapping = "vector",
    right_overlapped = "vector",
    n_left = "integer",
    n_right = "integer"
  )
)


#' Print Method for Overlap Object.
#'
#' Print method for objects of class \code{overlap}.
#'
#' @param x An object of class \code{overlap}.
#' @param ... Unused.
#' @export

print.overlap <- function(x, ...) {
  n_left_overlapping <- length(x@left_overlapping)
  n_left <- x@n_left
  pct_left <- signif(n_left_overlapping / n_left * 100, digits = 3)
  cat("Loci on the left overlapping at least 1 locus on the right:\n")
  cat("  ", n_left_overlapping, " of ", n_left, " (", pct_left, "%)\n\n", sep = "")

  n_right_overlapped <- length(x@right_overlapped)
  n_right <- x@n_right
  pct_right <- signif(n_right_overlapped / n_right * 100, digits = 3)
  cat("Loci on the right overlapped by at least 1 locus on the left:\n")
  cat("  ", n_right_overlapped, " of ", n_right, " (", pct_right, "%)\n", sep = "")
}


#' Show Method for Overlap Object
#'
#' @param object An object of class \code{overlap}.
#' @rdname overlap-method
#' @importFrom methods show

setMethod(
  f = "show",
  signature = c(object = "overlap"),
  definition = function(object) {
    print.overlap(x = object)
  }
)

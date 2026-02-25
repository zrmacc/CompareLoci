#' CompareLoci: Compare Two Sets of Loci
#'
#' Compare two sets of genomic loci (e.g. peaks, regions, SNPs) and compute
#' overlap statistics. Loci are represented as data frames with chromosome and
#' start/end coordinates; the package uses \pkg{GenomicRanges} for efficient
#' interval overlap detection.
#'
#' @section Main functions:
#'
#' \describe{
#'   \item{\code{\link{OverlapIndices}}}{Return a data frame of index pairs
#'     \code{(left_idx, right_idx)} for each overlapping pair of loci.}
#'   \item{\code{\link{FindOverlaps}}}{Return a table with one row per left
#'     locus, annotated with overlapping right locus (if any) and an
#'     \code{any_overlaps} flag.}
#'   \item{\code{\link{CalcOverlapStats}}}{Return an \code{\linkS4class{overlap}}
#'     object with counts and indices of overlapping loci, plus the full overlap
#'     table.}
#' }
#'
#' @section Data frame \eqn{\leftrightarrow}{<->} GRanges:
#'
#' \describe{
#'   \item{\code{\link{DF2GR}}}{Convert a data frame (chr, start, end + optional
#'     metadata) to a \code{\link[GenomicRanges]{GRanges}} object.}
#'   \item{\code{\link{GR2DF}}}{Convert a \code{GRanges} object back to a data
#'     frame with configurable column names.}
#' }
#'
#' Column names for chromosome and coordinates are configurable via the
#' \code{*_chr_name}, \code{*_start_name}, and \code{*_end_name} arguments in
#' overlap functions, and \code{chr_name}, \code{start_name}, \code{end_name} in
#' \code{DF2GR} and \code{GR2DF}.
#'
#' @section References:
#'
#' Lawrence, M., Huber, W., Pagès, H., Aboyoun, P., Carlson, M., Gentleman, R.,
#' ... & Carey, V. J. (2013). Software for computing and annotating genomic
#' ranges. \emph{PLoS computational biology}, 9(8), e1003118.
#'
#' @docType package
#' @name CompareLoci-package
#' @aliases CompareLoci
NULL

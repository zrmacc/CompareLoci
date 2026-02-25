# CompareLoci

Compare two sets of genomic loci (e.g. peaks, regions, SNPs) and compute overlap statistics. Loci are represented as data frames with chromosome and start/end coordinates; the package uses [GenomicRanges](https://bioconductor.org/packages/GenomicRanges/) for interval overlap detection.

## Installation


``` r
devtools::install_github("zrmacc/CompareLoci")
```

## Main functions

| Function | Description |
|----------|-------------|
| `OverlapIndices(left, right)` | Index pairs `(left_idx, right_idx)` for each overlapping pair. |
| `FindOverlaps(left, right)` | One row per left locus (or per overlap); columns include coordinates and `any_overlaps`. |
| `CalcOverlapStats(left, right)` | An `overlap` object with counts, indices, and the full overlap table. |
| `DF2GR(data)` | Convert a data frame (chr, start, end + metadata) to a `GRanges` object. |
| `GR2DF(gr)` | Convert a `GRanges` object to a data frame (configurable column names). |

Chromosome and coordinate column names are configurable. See `?CompareLoci` or the function help pages for details.

## Example


``` r
library(CompareLoci)

left <- data.frame(
  chr = c(1, 1, 1),
  start = c(1, 200, 400),
  end = c(100, 300, 500)
)

right <- data.frame(
  chr = c(1, 1, 1, 1),
  start = c(20, 50, 150, 440),
  end = c(25, 75, 180, 450)
)

overlap_stats <- CalcOverlapStats(left, right)
show(overlap_stats)
```

```
## Loci on the left overlapping at least 1 locus on the right:
##   2 of 3 (66.7%)
## 
## Loci on the right overlapped by at least 1 locus on the left:
##   3 of 4 (75%)
```


``` r
overlap_stats@left_overlapping
overlap_stats@right_overlapped
```

```
## [1] 1 3
## [1] 1 2 4
```

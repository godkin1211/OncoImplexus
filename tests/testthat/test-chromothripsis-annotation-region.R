# Regression / documentation test for a behavior discovered while
# investigating a TP53 driver-gene question: classify_chromothripsis()
# (R/scoring_functions.R) is inherently a per-chromosome classifier -- its
# output data.frame never has start/end columns, by design (chromothripsis
# is chromosome-scale shattering, not a single sub-region).
#
# annotate_chromoanagenesis() (R/gene_annotation_utils.R) handles this by
# falling back to the entire chromosome (1 - 500e6) as the "impacted
# region" whenever start/end are absent from the classification table.
# That means EVERY gene anywhere on a "High confidence" chromothripsis
# chromosome gets reported as impacted, even one far from any real
# breakpoint -- this is semantically defensible (chromothripsis affects
# the whole chromosome) but worth locking down explicitly, since it's easy
# to mistake the driver-gene table for breakpoint-level precision (which
# chromoplexy and chromoanasynthesis annotations in the same function
# actually provide, from real coordinates).
#
# This test does not assert that behavior is wrong -- it documents and
# pins down the current, intentional fallback so future refactors notice
# if they change it silently.

skip_if_not_installed("GenomicRanges")
skip_if_not_installed("IRanges")
skip_if_not_installed("S4Vectors")

make_gene_granges <- function() {
  GenomicRanges::GRanges(
    seqnames = c("1", "1"),
    ranges = IRanges::IRanges(
      start = c(1000000, 450000000),
      end   = c(1001000, 450001000)
    ),
    symbol = c("GENE_NEAR_REAL_BREAKPOINT", "GENE_FAR_FROM_ANY_REAL_EVENT")
  )
}

test_that("missing start/end on a High confidence chromothripsis call falls back to the whole chromosome", {
  cls_df <- data.frame(
    chrom = "1",
    classification = "High confidence",
    stringsAsFactors = FALSE
  )
  # No start/end columns at all -- matches classify_chromothripsis()'s real output shape.
  expect_false(any(c("start", "end") %in% colnames(cls_df)))

  result <- structure(
    list(chromothripsis = list(
      n_high_confidence = 1, n_low_confidence = 0,
      classification = cls_df
    )),
    class = "chromoanagenesis"
  )

  annot <- annotate_chromoanagenesis(result, make_gene_granges())

  # Both genes are "impacted" even though one is 450Mb from the other,
  # because the fallback region spans the entire chromosome.
  expect_setequal(annot$all_impacted_genes$Gene,
                   c("GENE_NEAR_REAL_BREAKPOINT", "GENE_FAR_FROM_ANY_REAL_EVENT"))
  expect_true(all(annot$all_impacted_genes$Region == "1:1-500000000"))
  expect_true(all(annot$all_impacted_genes$Mechanism == "Chromothripsis"))
  expect_true(all(annot$all_impacted_genes$Impact_Type == "Region_Overlap"))
})

test_that("real start/end on a chromothripsis classification row is honored instead of the whole-chromosome fallback", {
  cls_df <- data.frame(
    chrom = "1",
    start = 900000,
    end = 1100000,
    classification = "High confidence",
    stringsAsFactors = FALSE
  )

  result <- structure(
    list(chromothripsis = list(
      n_high_confidence = 1, n_low_confidence = 0,
      classification = cls_df
    )),
    class = "chromoanagenesis"
  )

  annot <- annotate_chromoanagenesis(result, make_gene_granges())

  # Only the gene inside [5e6, 6e6] should be flagged -- the far-away gene
  # at 450Mb must NOT appear once real coordinates are available.
  expect_equal(annot$all_impacted_genes$Gene, "GENE_NEAR_REAL_BREAKPOINT")
  expect_equal(annot$all_impacted_genes$Region, "1:900000-1100000")
})

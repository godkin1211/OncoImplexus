# annotate_chromoanagenesis() (R/gene_annotation_utils.R) uses the
# start/end columns of the chromothripsis classification table as the
# impacted region, and falls back to the entire chromosome (1 - 500e6) only
# when those columns are absent.
#
# Before 1.5.0, classify_chromothripsis() dropped the start/end that
# statistical_criteria() computes for each SV cluster, so the fallback was
# always taken and every gene on a "High confidence" chromosome was reported
# as impacted (this surfaced while checking a TP53 driver-gene hit). The
# tests below pin both paths, and the pipeline-level test guards that the
# real coordinates keep flowing through classify_chromothripsis().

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

test_that("classify_chromothripsis() keeps the SV-cluster start/end from chromSummary", {
  chrom_summary <- data.frame(
    chrom = "1", start = 900000, end = 1100000,
    clusterSize = 12, clusterSize_including_TRA = 12, number_TRA = 0,
    max_number_oscillating_CN_segments_2_states = 8,
    max_number_oscillating_CN_segments_3_states = 8,
    pval_fragment_joins = 0.5, inter_pval_fragment_joins = NA,
    pval_exp_cluster = 1e-6, chr_breakpoint_enrichment = 1e-6,
    stringsAsFactors = FALSE
  )
  out <- classify_chromothripsis(methods::new("chromoth", chromSummary = chrom_summary))

  expect_true(all(c("start", "end") %in% colnames(out)))
  expect_equal(out$start[out$chrom == "1"], 900000)
  expect_equal(out$end[out$chrom == "1"], 1100000)
})

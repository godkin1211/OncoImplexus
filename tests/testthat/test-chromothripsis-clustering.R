# Regression tests for cluster.SV()'s graph construction.
#
# cluster.SV() used to build an n_intra x n_intra dense adjacency matrix
# (matrix(0, nrow = n_intra, ncol = n_intra)) purely to construct a graphNEL
# for connComp() clustering. For SV-dense somatic tumor samples this is
# O(n_intra^2) memory and crashed real sarcoma WGS samples with
# "vector memory limit reached" (n_intra counted ALL intra-chromosomal SVs
# genome-wide, not per-chromosome). The fix builds the graph directly from
# the overlap edge list via graph::ftM2graphNEL(), which is O(edges) memory.
# These tests lock down that the fix produces the same clustering as the
# original dense-matrix approach would have.

make_sv_df <- function(chrom1, pos1, chrom2, pos2) {
  data.frame(
    chrom1 = chrom1, pos1 = pos1,
    chrom2 = chrom2, pos2 = pos2,
    stringsAsFactors = FALSE
  )
}

test_that("cluster.SV groups overlapping intra-chromosomal SVs into one component", {
  # Two pairs of overlapping SVs on chrom "1", far apart from each other.
  sv_df <- make_sv_df(
    chrom1 = c("1", "1", "1", "1"),
    pos1   = c(1000, 1500, 5000, 5500),
    chrom2 = c("1", "1", "1", "1"),
    pos2   = c(2000, 2500, 6000, 6500)
  )

  res <- cluster.SV(sv_df, min.Size = 1, chromNames = c("1", "2"))

  expect_equal(res$num.chromth, 2)
  cluster_sizes <- sort(sapply(res$connComp, length))
  expect_equal(cluster_sizes, c(2, 2))
  expect_equal(res$maxSVs, 2)
  expect_true(all(res$SV$chromothEvent == 1))
})

test_that("cluster.SV handles SVs with zero pairwise overlaps (empty edge list)", {
  # Three mutually non-overlapping SVs on chrom "1" -- exercises the
  # nrow(ovlp.chr) == 0 branch that builds an empty graphNEL directly.
  sv_df <- make_sv_df(
    chrom1 = c("1", "1", "1"),
    pos1   = c(1000, 5000, 9000),
    chrom2 = c("1", "1", "1"),
    pos2   = c(2000, 6000, 10000)
  )

  res <- cluster.SV(sv_df, min.Size = 1, chromNames = c("1"))

  expect_equal(res$num.chromth, 3)
  expect_equal(sort(sapply(res$connComp, length)), c(1, 1, 1))
  expect_equal(res$maxSVs, 1)
})

test_that("cluster.SV's min.Size filters out small clusters without changing bigger ones", {
  sv_df <- make_sv_df(
    chrom1 = c("1", "1", "1", "1", "1"),
    pos1   = c(1000, 1500, 2000, 2500, 9000),
    chrom2 = c("1", "1", "1", "1", "1"),
    pos2   = c(1600, 2100, 2600, 3100, 10000)
  )
  # SVs 1-4 form one overlapping chain (size 4); SV 5 is an isolated singleton.

  res_min1 <- cluster.SV(sv_df, min.Size = 1, chromNames = c("1"))
  expect_equal(res_min1$num.chromth, 2)

  res_min2 <- cluster.SV(sv_df, min.Size = 2, chromNames = c("1"))
  expect_equal(res_min2$num.chromth, 1)
  expect_equal(res_min2$maxSVs, 4)
  # The singleton (5th SV) must not be flagged as part of a chromothripsis event.
  expect_equal(res_min2$SV$chromothEvent[5], 0)
})

test_that("cluster.SV returns an empty result when there are no intra-chromosomal SVs", {
  sv_df <- make_sv_df(
    chrom1 = c("1", "2"),
    pos1   = c(1000, 2000),
    chrom2 = c("2", "1"), # all inter-chromosomal
    pos2   = c(1000, 2000)
  )

  res <- cluster.SV(sv_df, min.Size = 1, chromNames = c("1", "2"))

  expect_equal(res$num.chromth, 0)
  expect_null(res$graph)
  expect_equal(length(res$connComp), 0)
})

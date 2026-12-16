# The germline pre-filter must remove repeat-region artifacts without removing
# balanced breaks (the two sides of one double-strand break).

tra <- function(chrom1, pos1, strand1, chrom2, pos2, strand2, id) {
    SVs(chrom1 = chrom1, pos1 = pos1, chrom2 = chrom2, pos2 = pos2,
        strand1 = strand1, strand2 = strand2,
        SVtype = rep("TRA", length(id)), sv_id = id)
}

test_that("a reciprocal translocation is kept", {
    sv <- tra(c("8", "9"), c(1e7, 2e7), c("+", "+"),
              c("9", "8"), c(2e7 + 1, 1e7 + 1), c("-", "-"), c("a", "b"))
    r <- flag_locally_clustered_breakpoints(sv)
    expect_length(r$flagged_sv_ids, 0)
    expect_equal(r$balanced_breaks, 2)
    # The old behaviour removed both junctions.
    old <- flag_locally_clustered_breakpoints(sv, keep_balanced_breaks = FALSE)
    expect_setequal(old$flagged_sv_ids, c("a", "b"))
})

test_that("a bridge-less chromoplexy chain is kept", {
    sim <- suppressWarnings(simulate_chromoanagenesis(
        n_chromothripsis = 0, n_chromoplexy = 1, n_chromoanasynthesis = 0,
        n_background = 0, decoys = character(0), cp_chromosomes = c(5, 5),
        cp_deletion_bridge_prob = 0, seed = 3))
    r <- flag_locally_clustered_breakpoints(sim$sv)
    expect_length(r$flagged_sv_ids, 0)
    expect_equal(r$balanced_breaks, 5)
})

test_that("repeat-region artifacts are still removed", {
    # Same junction called twice (same orientation).
    dup <- tra(c("3", "3"), c(5e7, 5e7 + 150), c("+", "+"),
               c("7", "11"), c(3e7, 4e7), c("-", "+"), c("d1", "d2"))
    expect_setequal(flag_locally_clustered_breakpoints(dup)$flagged_sv_ids, c("d1", "d2"))
    # Three calls piled up at one locus, even with mixed orientation.
    pile <- tra(rep("3", 3), 5e7 + c(0, 100, 200), c("+", "-", "+"),
                c("7", "11", "12"), c(3e7, 4e7, 5e7), c("-", "+", "-"),
                c("p1", "p2", "p3"))
    expect_setequal(flag_locally_clustered_breakpoints(pile)$flagged_sv_ids,
                    c("p1", "p2", "p3"))
})

test_that("germline_mode keeps a reciprocal translocation in the analysis", {
    sim <- suppressWarnings(simulate_chromoanagenesis(
        n_chromothripsis = 0, n_chromoplexy = 0, n_chromoanasynthesis = 0,
        n_background = 20, decoys = c("reciprocal_translocation", "repeat_artifact"),
        seed = 5))
    res <- suppressWarnings(suppressMessages(detect_chromoanagenesis(
        sim$sv, sim$cnv, genome = "hg38", germline_mode = TRUE, verbose = FALSE)))
    m <- sim$decoys$members
    recip <- m$sv_id[m$mechanism == "reciprocal_translocation"]
    artifact <- m$sv_id[m$mechanism == "repeat_artifact"]
    expect_false(any(recip %in% res$germline_qc$flagged_sv_ids))
    expect_true(all(artifact %in% res$germline_qc$flagged_sv_ids))
})

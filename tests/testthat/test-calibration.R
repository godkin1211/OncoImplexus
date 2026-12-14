# Regression tests for statistical changes motivated by the simulation
# benchmark (inst/benchmark/run_simulation_benchmark.R).

# Background translocations spread over many chromosomes, far from anything.
background_tra <- function(n, seed = 1) {
    set.seed(seed)
    chroms <- as.character(1:22)
    data.frame(chrom1 = sample(chroms, n, TRUE), pos1 = round(runif(n, 6e7, 9e7)),
               chrom2 = "X", pos2 = round(runif(n, 1e7, 1.5e8)),
               stringsAsFactors = FALSE)
}

test_that("BH adjustment within the sample family matches p.adjust", {
    set.seed(42)
    for (i in 1:50) {
        fam <- sort(runif(sample(1:60, 1))^3)
        x <- runif(1)^4
        expect_equal(bh_adjust_in_family(x, fam), tail(p.adjust(c(fam, x), "BH"), 1))
    }
})

test_that("one tight pair cannot make a chain with a chance-level link significant", {
    # Balanced t(8;9) (junctions 1 bp apart on each chromosome) plus an
    # unrelated t(8;13) whose chr8 breakpoint is 1.2 Mb away. Under the old
    # test the 1 bp link alone made the 3-chromosome chain "significant".
    inter <- rbind(
        data.frame(chrom1 = c("9", "8", "8"), pos1 = c(107001652, 46570538, 47791916),
                   chrom2 = c("8", "9", "13"), pos2 = c(46570539, 107001653, 25611605)),
        background_tra(12))
    chain <- list(nodes = c("13:25611605", "8:47791916", "8:46570539",
                            "9:107001652", "9:107001653", "8:46570538"))
    res <- calculate_chain_significance(chain, inter, get_genome_size("hg38"))
    expect_length(res$pvalues_per_edge, 2)  # the two same-chromosome links
    expect_false(res$is_significant)
    expect_gt(res$fdr, 0.01)
})

test_that("a chain of tight links is significant", {
    # Three translocations chained 5-10 kb apart on chromosomes 2, 5 and 11.
    inter <- rbind(
        data.frame(chrom1 = c("2", "5", "11"), pos1 = c(5e7, 8e7, 3e7),
                   chrom2 = c("5", "11", "2"), pos2 = c(8e7 + 5000, 3e7 + 8000, 5e7 + 10000)),
        background_tra(12))
    chain <- list(nodes = c("2:5e+07", "5:80005000", "5:8e+07", "11:30008000",
                            "11:3e+07", "2:50010000"))
    res <- calculate_chain_significance(chain, inter, get_genome_size("hg38"))
    expect_length(res$pvalues_per_edge, 2)
    expect_true(res$is_significant)
})

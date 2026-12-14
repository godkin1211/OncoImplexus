test_that("simulate_chromoanagenesis returns consistent SVs, CN and truth", {
    sim <- simulate_chromoanagenesis(n_chromothripsis = 1, n_chromoplexy = 1,
                                     n_chromoanasynthesis = 1, n_background = 20,
                                     seed = 7)
    expect_s4_class(sim$sv, "SVs")
    expect_s4_class(sim$cnv, "CNVsegs")
    expect_setequal(sim$truth$events$mechanism,
                    c("chromothripsis", "chromoplexy", "chromoanasynthesis"))
    expect_true(all(sim$truth$members$sv_id %in% sim$sv@sv_id))
    expect_true(all(sim$decoys$members$sv_id %in% sim$sv@sv_id))
    expect_length(intersect(sim$truth$members$sv_id, sim$decoys$members$sv_id), 0)

    m <- sim$truth$members
    # No zero-length junctions (reference-adjacent fragments are not SVs).
    expect_false(any(m$chrom1 == m$chrom2 & m$pos1 == m$pos2))
    cp <- m[m$mechanism == "chromoplexy", ]
    expect_true(all(cp$SVtype == "TRA"))
    expect_gte(length(unique(c(cp$chrom1, cp$chrom2))), 3)
    expect_true(all(m$SVtype[m$mechanism == "chromoanasynthesis"] != "TRA"))

    again <- simulate_chromoanagenesis(n_chromothripsis = 1, n_chromoplexy = 1,
                                       n_chromoanasynthesis = 1, n_background = 20,
                                       seed = 7)
    expect_identical(again$sv@pos1, sim$sv@pos1)
})

test_that("chromosomal breakpoint enrichment counts intrachromosomal SVs", {
    # Regression: ShatterSeek 1.1 counted only translocations, so a purely
    # intrachromosomal chromothripsis got NA and could never pass this test.
    sim <- simulate_chromoanagenesis(n_chromothripsis = 1, n_chromoplexy = 0,
                                     n_chromoanasynthesis = 0, n_background = 40,
                                     decoys = character(0), ct_fragments = c(20, 20),
                                     seed = 11)
    ct_chrom <- sim$truth$events$chromosomes
    ct <- suppressWarnings(detect_chromothripsis(
        SV.sample = sim$sv, seg.sample = sim$cnv, genome = "hg38"))
    row <- ct@chromSummary[ct@chromSummary$chrom == ct_chrom, ]
    expect_equal(row$number_TRA, 0)
    expect_false(is.na(row$chr_breakpoint_enrichment))
    expect_lt(row$chr_breakpoint_enrichment, 0.05)
})

test_that("benchmark_events scores perfect calls and missed events", {
    sim <- simulate_chromoanagenesis(n_chromothripsis = 1, n_chromoplexy = 1,
                                     n_chromoanasynthesis = 1, n_background = 10,
                                     seed = 3)
    perfect <- benchmark_events(sim$truth, sim$truth, sim$decoys)
    expect_equal(perfect$by_mechanism$recall, c(1, 1, 1))
    expect_equal(perfect$by_mechanism$precision, c(1, 1, 1))
    expect_equal(nrow(perfect$decoy_calls), 0)

    # Drop the chromoplexy call and relabel a decoy as a chromothripsis call.
    calls <- sim$truth
    keep <- calls$events$mechanism != "chromoplexy"
    calls$events <- calls$events[keep, ]
    calls$members <- calls$members[calls$members$event_id %in% calls$events$event_id, ]
    decoy <- sim$decoys$events[1, ]
    decoy$mechanism <- "chromothripsis"
    calls$events <- rbind(calls$events, decoy)
    dm <- sim$decoys$members[sim$decoys$members$event_id == decoy$event_id, ]
    dm$mechanism <- "chromothripsis"
    calls$members <- rbind(calls$members, dm)

    b <- benchmark_events(calls, sim$truth, sim$decoys)
    bm <- b$by_mechanism
    expect_equal(bm$recall[bm$mechanism == "chromoplexy"], 0)
    expect_equal(bm$precision[bm$mechanism == "chromothripsis"], 0.5)
    expect_equal(nrow(b$decoy_calls), 1)
})

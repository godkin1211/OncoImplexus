# extract_events() / export_events_vcf(): event-level output with SV
# membership, written as a multi-record VCF that Verix can regroup by
# INFO/EVENT (verix bench -f multi multi -l EVENT EVENT).

sv_rows <- function(chrom1, pos1, chrom2, pos2, strand1, strand2, SVtype, sv_id) {
  data.frame(chrom1 = chrom1, pos1 = pos1, chrom2 = chrom2, pos2 = pos2,
             strand1 = strand1, strand2 = strand2, SVtype = SVtype,
             sv_id = sv_id, stringsAsFactors = FALSE)
}

make_fake_result <- function() {
  types <- c("DEL", "DUP", "h2hINV", "t2tINV", "DEL", "DUP")
  s1 <- c("+", "-", "+", "-", "+", "-")
  s2 <- c("-", "+", "+", "-", "-", "+")
  a <- sv_rows("3", seq(1.0e6, 1.5e6, length.out = 6), "3", seq(1.5e6, 2.0e6, length.out = 6),
               s1, s2, types, paste0("a", 1:6))
  b <- sv_rows("5", seq(5.0e6, 5.5e6, length.out = 6), "5", seq(5.5e6, 6.0e6, length.out = 6),
               s1, s2, types, paste0("b", 1:6))
  # Interleaved with cluster a but in a different (smaller) component.
  c <- sv_rows("3", c(1.45e6, 1.55e6), "3", c(1.52e6, 1.65e6), "+", "-", "DEL", c("c1", "c2"))
  intra <- rbind(a, b, c)
  intra$chromothEvent <- 0

  inter <- rbind(
    sv_rows("3", 1.2e6, "7", 9.0e6, "+", "-", "TRA", "t1"),   # inside cluster a
    sv_rows("3", 50e6, "7", 9.5e6, "+", "+", "TRA", "t2"),    # outside any cluster
    sv_rows("3", 1.8e6, "5", 5.5e6, "-", "-", "TRA", "t3")    # links clusters a and b
  )
  inter$chromothEvent <- 0

  det <- methods::new("chromoth",
    chromSummary = data.frame(chrom = c("3", "5"), start = c(1.0e6, 5.0e6), end = c(2.0e6, 6.0e6),
                              clusterSize = c(6, 6), stringsAsFactors = FALSE),
    detail = list(SV = intra, SVinter = inter,
                  connComp = list(as.character(1:6), as.character(7:12), c("13", "14")))
  )
  ct_class <- data.frame(chrom = c("3", "5"), start = c(1.0e6, 5.0e6), end = c(2.0e6, 6.0e6),
                         classification = c("High confidence", "Low confidence"),
                         confidence_score = c(0.9, 0.5), stringsAsFactors = FALSE)

  cs_summary <- data.frame(region_id = 4, chrom = "7", start = 8.9e6, end = 9.1e6,
                           classification = "Possible chromoanasynthesis",
                           complexity_score = 0.3, stringsAsFactors = FALSE)

  list(
    res = list(
      chromothripsis = list(classification = ct_class, detection_output = det),
      chromoplexy = NULL,
      chromoanasynthesis = list(summary = cs_summary, total_regions = 1)
    ),
    sv = rbind(intra[, 1:8], inter[, 1:8])
  )
}

test_that("chromothripsis membership replays statistical_criteria()", {
  fx <- make_fake_result()
  ev <- extract_events(fx$res, SV.sample = fx$sv, sample_id = "S1")

  m3 <- ev$members[ev$members$event_id == "CT_3", ]
  # Equal-size components are merged then filtered to the chromosome, so the
  # chr5 component does not leak in; the interleaved smaller component (c*)
  # and the out-of-cluster translocation (t2) are excluded.
  expect_setequal(m3$sv_id, c(paste0("a", 1:6), "t1", "t3"))
  expect_setequal(ev$members$sv_id[ev$members$event_id == "CT_5"], c(paste0("b", 1:6), "t3"))

  row <- ev$events[ev$events$event_id == "CT_3", ]
  expect_equal(row$n_svs, 8L)
  expect_equal(row$n_tra, 2L)
  expect_equal(c(row$start, row$end), c(1.0e6, 2.0e6))
  expect_equal(row$sample_id, "S1")
})

test_that("chromoanasynthesis members are SVs with a breakpoint in the region", {
  fx <- make_fake_result()
  ev <- extract_events(fx$res, SV.sample = fx$sv)
  expect_setequal(ev$members$sv_id[ev$members$event_id == "CS_4"], "t1")

  # Without SV.sample the event is still reported, just with no members.
  ev2 <- extract_events(fx$res)
  expect_true("CS_4" %in% ev2$events$event_id)
  expect_equal(ev2$events$n_svs[ev2$events$event_id == "CS_4"], 0L)
})

test_that("level = 'likely' keeps only high-confidence calls", {
  fx <- make_fake_result()
  ev <- extract_events(fx$res, SV.sample = fx$sv, level = "likely")
  expect_equal(ev$events$event_id, "CT_3")
})

test_that("empty results give zero-row tables and a header-only VCF", {
  ev <- extract_events(list(chromothripsis = NULL, chromoplexy = NULL, chromoanasynthesis = NULL))
  expect_equal(nrow(ev$events), 0)
  expect_equal(nrow(ev$members), 0)
  f <- tempfile(fileext = ".vcf")
  export_events_vcf(ev, f)
  lines <- readLines(f)
  expect_true(any(startsWith(lines, "#CHROM")))
  expect_false(any(!startsWith(lines, "#")))
})

test_that("VCF records encode symbolic intra SVs and BND orientation", {
  fx <- make_fake_result()
  f <- tempfile(fileext = ".vcf")
  rec <- export_events_vcf(fx$res, f, overlap = "keep", SV.sample = fx$sv)
  body <- grep("^#", readLines(f), invert = TRUE, value = TRUE)
  expect_equal(length(body), nrow(rec))

  get <- function(id) strsplit(body[grepl(paste0("\t", id, "\t"), body)], "\t")[[1]]
  del <- get("CT_3_a1")
  expect_equal(del[5], "<DEL>")
  expect_match(del[8], "SVTYPE=DEL;END=1500000;SVLEN=500000;EVENT=CT_3;")
  expect_equal(get("CT_3_a3")[5], "<INV>")

  # ShatterSeek strand convention -> VCF 4.2 bracket notation.
  expect_equal(get("CT_3_t1")[5], "N[7:9000000[")   # +/-
  expect_equal(get("CT_3_t3")[5], "[5:5500000[N")   # -/-
  expect_match(get("CT_3_t1")[8], "SVTYPE=BND;CHR2=7;END=9000000;EVENT=CT_3;MECHANISM=chromothripsis;EVENT_CLASS=High_confidence")
})

test_that("bnd_alt covers all four junction orientations", {
  expect_equal(bnd_alt("2", "100", c("+", "+", "-", "-"), c("-", "+", "+", "-")),
               c("N[2:100[", "N]2:100]", "]2:100]N", "[2:100[N"))
})

test_that("overlap = 'merge' unions events that share an SV", {
  fx <- make_fake_result()
  ev <- extract_events(fx$res, SV.sample = fx$sv)
  mg <- merge_overlapping_events(ev)
  # t3 links CT_3 and CT_5; t1 links CT_3 and CS_4.
  expect_equal(mg$events$event_id, "CT_3+CT_5+CS_4")
  expect_equal(mg$events$mechanism, "chromothripsis,chromoanasynthesis")
  expect_false(anyDuplicated(mg$members$sv_id) > 0)
  expect_equal(mg$events$n_svs, 14L)

  f <- tempfile(fileext = ".vcf")
  export_events_vcf(ev, f)
  body <- grep("^#", readLines(f), invert = TRUE, value = TRUE)
  expect_equal(length(body), 14)
  expect_true(all(grepl("EVENT=CT_3\\+CT_5\\+CS_4;MECHANISM=chromothripsis\\+chromoanasynthesis;", body)))
})

test_that("records are sorted by chromosome then position", {
  fx <- make_fake_result()
  f <- tempfile(fileext = ".vcf")
  rec <- export_events_vcf(fx$res, f, SV.sample = fx$sv)
  expect_equal(unique(rec$CHROM), c("3", "5"))
  expect_false(is.unsorted(rec$POS[rec$CHROM == "3"]))
})

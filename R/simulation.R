#' @include chromothripsis_detection.R event_export.R
NULL

# ---------------------------------------------------------------------------
# Simulated truth sets for benchmarking.
#
# Events are planted from published mechanistic models, not from the
# thresholds this package uses to call them, so the benchmark measures the
# detectors instead of restating their rules:
#   * chromothripsis      Korbel & Campbell, Cell 2013 (shattering of one
#                         region, random loss and random order/orientation of
#                         the retained fragments; CN oscillates between 2 states)
#   * chromoplexy         Baca et al., Cell 2013 (closed chain of balanced
#                         translocations across >= 3 chromosomes, frequent
#                         small deletions at the junctions)
#   * chromoanasynthesis  Liu et al., Cell 2011 (FoSTeS/MMBIR: nested templated
#                         duplications giving step-wise CN gains)
# Decoys are rearrangements that should not be called: a two-chromosome
# reciprocal translocation, a small cluster of deletions, and a single focal
# amplification.
# ---------------------------------------------------------------------------

sim_chrom_lengths <- function(genome) {
    sizes <- if (genome == "hg38") chromSizes_hg38 else chromSizes
    chrom <- sub("^chr", "", as.character(sizes$V1))
    keep <- chrom %in% c(as.character(1:22), "X")
    stats::setNames(as.numeric(sizes$V2[keep]), chrom[keep])
}

# ShatterSeek strand convention: "+" means the retained sequence lies to the
# left of the breakpoint, "-" means it lies to the right.
sim_svtype <- function(chrom1, chrom2, strand1, strand2) {
    type <- ifelse(strand1 == "+" & strand2 == "-", "DEL",
            ifelse(strand1 == "-" & strand2 == "+", "DUP",
            ifelse(strand1 == "+", "h2hINV", "t2tINV")))
    ifelse(chrom1 == chrom2, type, "TRA")
}

sim_sv_table <- function(chrom1, pos1, strand1, chrom2, pos2, strand2) {
    pos1 <- round(pos1)
    pos2 <- round(pos2)
    # Intra-chromosomal SVs are stored with pos1 < pos2 (as SVs() does).
    swap <- chrom1 == chrom2 & pos1 > pos2
    if (any(swap)) {
        tmp <- pos1[swap]; pos1[swap] <- pos2[swap]; pos2[swap] <- tmp
        tmp <- strand1[swap]; strand1[swap] <- strand2[swap]; strand2[swap] <- tmp
    }
    data.frame(chrom1 = chrom1, pos1 = pos1, chrom2 = chrom2, pos2 = pos2,
               strand1 = strand1, strand2 = strand2,
               SVtype = sim_svtype(chrom1, chrom2, strand1, strand2),
               stringsAsFactors = FALSE)
}

# Reserve a free interval of the given width on one of `chroms`; NULL if none.
sim_place <- function(state, width, chroms = names(state$lengths), pad = 2e6) {
    for (try in seq_len(200)) {
        chrom <- sample(chroms, 1)
        len <- state$lengths[[chrom]]
        if (len < width + 2 * pad) next
        start <- stats::runif(1, pad, len - width - pad)
        occ <- state$occupied[state$occupied$chrom == chrom, , drop = FALSE]
        if (any(start - pad < occ$end & start + width + pad > occ$start)) next
        return(list(chrom = chrom, start = start, end = start + width))
    }
    NULL
}

sim_reserve <- function(state, chrom, start, end) {
    state$occupied <- rbind(state$occupied,
                            data.frame(chrom = chrom, start = start, end = end,
                                       stringsAsFactors = FALSE))
    state
}

sim_chromothripsis <- function(state, n_fragments, region_size, retain_fraction) {
    loc <- sim_place(state, region_size)
    if (is.null(loc)) return(NULL)
    bps <- sort(stats::runif(n_fragments - 1, loc$start, loc$end))
    frag <- data.frame(start = c(loc$start, bps), end = c(bps, loc$end))
    n_keep <- max(3, round(n_fragments * retain_fraction))
    kept <- sample(seq_len(n_fragments), n_keep)          # random order
    fwd <- stats::runif(n_keep) < 0.5                      # random orientation
    # Junction i joins the exit of kept[i] to the entry of kept[i + 1].
    a <- kept[-n_keep]; b <- kept[-1]
    fa <- fwd[-n_keep]; fb <- fwd[-1]
    # Fragments rejoined in reference order and orientation (a then a + 1 both
    # forward, or a + 1 then a both reversed) restore the reference sequence:
    # no rearrangement, so no SV.
    ref <- (fa & fb & b == a + 1) | (!fa & !fb & a == b + 1)
    a <- a[!ref]; b <- b[!ref]; fa <- fa[!ref]; fb <- fb[!ref]
    if (length(a) == 0) return(NULL)
    sv <- sim_sv_table(
        chrom1 = rep(loc$chrom, length(a)),
        pos1 = ifelse(fa, frag$end[a], frag$start[a]),
        strand1 = ifelse(fa, "+", "-"),
        chrom2 = rep(loc$chrom, length(a)),
        pos2 = ifelse(fb, frag$start[b], frag$end[b]),
        strand2 = ifelse(fb, "-", "+"))
    lost <- setdiff(seq_len(n_fragments), kept)
    cn <- data.frame(chrom = loc$chrom, start = frag$start[lost],
                     end = frag$end[lost], delta = -1)
    list(sv = sv, cn = cn, chrom = loc$chrom, start = loc$start, end = loc$end,
         state = sim_reserve(state, loc$chrom, loc$start, loc$end))
}

sim_chromoplexy <- function(state, n_chromosomes, deletion_bridge_prob,
                            max_bridge_size = 20000) {
    used <- unique(state$occupied$chrom)
    pool <- setdiff(names(state$lengths), used)
    if (length(pool) < n_chromosomes) pool <- names(state$lengths)
    chroms <- sample(pool, n_chromosomes)
    left <- right <- numeric(n_chromosomes)
    cn <- NULL
    for (i in seq_len(n_chromosomes)) {
        loc <- sim_place(state, 0, chroms = chroms[i], pad = 5e6)
        if (is.null(loc)) return(NULL)
        left[i] <- loc$start
        right[i] <- loc$start + 1
        if (stats::runif(1) < deletion_bridge_prob) {
            right[i] <- loc$start + stats::runif(1, 1000, max_bridge_size)
            cn <- rbind(cn, data.frame(chrom = chroms[i], start = left[i],
                                       end = right[i], delta = -1))
        }
        state <- sim_reserve(state, chroms[i], left[i], right[i])
    }
    # Closed chain: the left arm of chromosome i joins the right arm of i + 1.
    nxt <- c(seq_len(n_chromosomes)[-1], 1)
    sv <- sim_sv_table(chrom1 = chroms, pos1 = left, strand1 = "+",
                       chrom2 = chroms[nxt], pos2 = right[nxt], strand2 = "-")
    list(sv = sv, cn = cn, chrom = chroms, start = left, end = right,
         state = state)
}

sim_chromoanasynthesis <- function(state, n_duplications, region_size,
                                   inverted_fraction) {
    loc <- sim_place(state, region_size)
    if (is.null(loc)) return(NULL)
    # Nested/overlapping templated duplications: each adds one copy of its span,
    # so overlaps produce step-wise CN levels.
    width <- stats::runif(n_duplications, 0.1, 0.6) * region_size
    start <- loc$start + stats::runif(n_duplications) * (region_size - width)
    end <- start + width
    inverted <- stats::runif(n_duplications) < inverted_fraction
    s1 <- ifelse(inverted, sample(c("+", "-"), n_duplications, TRUE), "-")
    s2 <- ifelse(inverted, s1, "+")
    sv <- sim_sv_table(chrom1 = rep(loc$chrom, n_duplications), pos1 = start,
                       strand1 = s1, chrom2 = rep(loc$chrom, n_duplications),
                       pos2 = end, strand2 = s2)
    cn <- data.frame(chrom = loc$chrom, start = start, end = end, delta = 1)
    list(sv = sv, cn = cn, chrom = loc$chrom, start = loc$start, end = loc$end,
         state = sim_reserve(state, loc$chrom, loc$start, loc$end))
}

sim_decoy <- function(state, type) {
    if (type == "reciprocal_translocation") {
        ev <- sim_chromoplexy(state, 2, deletion_bridge_prob = 0)
        if (is.null(ev)) return(NULL)
        # A two-chromosome cycle is a reciprocal translocation.
        return(ev)
    }
    if (type == "deletion_cluster") {
        loc <- sim_place(state, 2e6)
        if (is.null(loc)) return(NULL)
        n <- sample(3:4, 1)
        s <- sort(stats::runif(n, loc$start, loc$end - 50000))
        e <- s + stats::runif(n, 5000, 40000)
        sv <- sim_sv_table(rep(loc$chrom, n), s, "+", rep(loc$chrom, n), e, "-")
        cn <- data.frame(chrom = loc$chrom, start = s, end = e, delta = -1)
    } else if (type == "focal_amplification") {
        loc <- sim_place(state, 1e6)
        if (is.null(loc)) return(NULL)
        s <- loc$start + 2e5
        e <- s + stats::runif(1, 1e5, 5e5)
        sv <- sim_sv_table(loc$chrom, s, "-", loc$chrom, e, "+")
        cn <- data.frame(chrom = loc$chrom, start = s, end = e, delta = 4)
    } else if (type == "repeat_artifact") {
        # Alignment ambiguity in a repeat: 2-5 interchromosomal calls whose
        # breakends pile up within a few hundred bp with the same orientation,
        # each pointing to an unrelated partner locus.
        loc <- sim_place(state, 1000)
        if (is.null(loc)) return(NULL)
        n <- sample(2:5, 1)
        partners <- sample(setdiff(names(state$lengths), loc$chrom), n, TRUE)
        sv <- sim_sv_table(chrom1 = rep(loc$chrom, n),
                           pos1 = loc$start + sort(stats::runif(n, 0, 300)),
                           strand1 = sample(c("+", "-"), 1),
                           chrom2 = partners,
                           pos2 = stats::runif(n, 1e6, state$lengths[partners] - 2e6),
                           strand2 = sample(c("+", "-"), n, TRUE))
        cn <- NULL
    } else {
        stop("unknown decoy type: ", type)
    }
    list(sv = sv, cn = cn, chrom = loc$chrom, start = loc$start, end = loc$end,
         state = sim_reserve(state, loc$chrom, loc$start, loc$end))
}

sim_background <- function(lengths, n) {
    if (n == 0) return(list(sv = NULL, cn = NULL))
    chroms <- names(lengths)
    w <- lengths / sum(lengths)
    is_tra <- stats::runif(n) < 0.05
    c1 <- sample(chroms, n, TRUE, prob = w)
    c2 <- ifelse(is_tra, sample(chroms, n, TRUE, prob = w), c1)
    is_tra <- is_tra & c1 != c2
    p1 <- stats::runif(n, 1e6, lengths[c1] - 2e6)
    size <- 10^stats::runif(n, 3, 5)                     # 1 kb - 100 kb
    p2 <- ifelse(is_tra, stats::runif(n, 1e6, lengths[c2] - 2e6), p1 + size)
    strand_pair <- sample(c("+-", "-+", "++", "--"), n, TRUE,
                          prob = c(0.5, 0.3, 0.1, 0.1))
    sv <- sim_sv_table(c1, p1, substr(strand_pair, 1, 1),
                       c2, p2, substr(strand_pair, 2, 2))
    cn_sv <- sv[sv$SVtype %in% c("DEL", "DUP"), , drop = FALSE]
    cn <- if (nrow(cn_sv) > 0) {
        data.frame(chrom = cn_sv$chrom1, start = cn_sv$pos1, end = cn_sv$pos2,
                   delta = ifelse(cn_sv$SVtype == "DEL", -1, 1))
    } else NULL
    list(sv = sv, cn = cn)
}

# Piecewise-constant CN segments from a baseline of 2 plus interval deltas.
sim_cn_segments <- function(lengths, deltas) {
    out <- vector("list", length(lengths))
    for (k in seq_along(lengths)) {
        chrom <- names(lengths)[k]
        d <- deltas[deltas$chrom == chrom, , drop = FALSE]
        cuts <- sort(unique(round(c(1, lengths[[k]], d$start, d$end))))
        s <- cuts[-length(cuts)]
        e <- cuts[-1]
        mid <- (s + e) / 2
        cn <- 2 + vapply(mid, function(m) sum(d$delta[d$start <= m & d$end > m]),
                         numeric(1))
        cn <- pmax(cn, 0)
        # Merge neighbouring segments with equal CN.
        run <- cumsum(c(TRUE, diff(cn) != 0))
        out[[k]] <- data.frame(chrom = chrom,
                               start = tapply(s, run, min),
                               end = tapply(e, run, max),
                               total_cn = tapply(cn, run, `[`, 1),
                               stringsAsFactors = FALSE)
    }
    do.call(rbind, out)
}

#' Simulate a sample with planted chromoanagenesis events
#'
#' Builds SV and CN data containing known chromothripsis, chromoplexy and
#' chromoanasynthesis events, decoys that should not be called, and background
#' SVs. Events follow published mechanistic models (Korbel & Campbell 2013;
#' Baca et al. 2013; Liu et al. 2011) rather than this package's calling
#' thresholds. The returned \code{truth} has the same layout as
#' \code{\link{extract_events}}, so it can be scored with
#' \code{\link{benchmark_events}} or written with
#' \code{\link{export_events_vcf}} for Verix.
#'
#' @param n_chromothripsis,n_chromoplexy,n_chromoanasynthesis Number of events
#'   of each mechanism to plant.
#' @param n_background Number of background SVs.
#' @param decoys Decoy events to plant; any of
#'   \code{"reciprocal_translocation"}, \code{"deletion_cluster"},
#'   \code{"focal_amplification"}, \code{"repeat_artifact"} (2-5 same-orientation
#'   interchromosomal calls piled up at one repeat locus).
#' @param ct_fragments Range (min, max) of fragments per chromothripsis event.
#' @param ct_region_size Range of chromothripsis region sizes (bp).
#' @param ct_retain_fraction Fraction of fragments retained.
#' @param cp_chromosomes Range of chromosomes per chromoplexy chain.
#' @param cp_deletion_bridge_prob Probability of a deletion bridge at each
#'   chromoplexy junction.
#' @param cs_duplications Range of templated duplications per
#'   chromoanasynthesis event.
#' @param cs_region_size Range of chromoanasynthesis region sizes (bp).
#' @param cs_inverted_fraction Fraction of inverted duplications.
#' @param genome \code{"hg19"} or \code{"hg38"}.
#' @param sample_id Sample identifier used in \code{truth}.
#' @param seed Optional random seed.
#' @return A list with \code{sv} (\code{SVs}), \code{cnv} (\code{CNVsegs}),
#'   \code{truth} (list of \code{events} and \code{members}) and \code{decoys}
#'   (same layout, for rearrangements that should not be called).
#' @export
simulate_chromoanagenesis <- function(n_chromothripsis = 1,
                                      n_chromoplexy = 1,
                                      n_chromoanasynthesis = 1,
                                      n_background = 50,
                                      decoys = c("reciprocal_translocation",
                                                 "deletion_cluster",
                                                 "focal_amplification"),
                                      ct_fragments = c(10, 30),
                                      ct_region_size = c(10e6, 40e6),
                                      ct_retain_fraction = 0.6,
                                      cp_chromosomes = c(3, 6),
                                      cp_deletion_bridge_prob = 0.5,
                                      cs_duplications = c(4, 10),
                                      cs_region_size = c(1e6, 5e6),
                                      cs_inverted_fraction = 0.2,
                                      genome = "hg38",
                                      sample_id = "SIM",
                                      seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    rint <- function(r) if (r[1] == r[2]) r[1] else sample(r[1]:r[2], 1)
    runi <- function(r) stats::runif(1, r[1], r[2])
    lengths <- sim_chrom_lengths(genome)
    state <- list(lengths = lengths,
                  occupied = data.frame(chrom = character(0), start = numeric(0),
                                        end = numeric(0), stringsAsFactors = FALSE))

    planted <- list()
    add <- function(ev, id, mechanism, is_decoy = FALSE) {
        if (is.null(ev)) {
            warning("no free genomic space for ", id, "; skipped", call. = FALSE)
            return(invisible(NULL))
        }
        state <<- ev$state
        ev$id <- id
        ev$mechanism <- mechanism
        ev$is_decoy <- is_decoy
        planted[[length(planted) + 1]] <<- ev
    }
    for (i in seq_len(n_chromothripsis)) {
        add(sim_chromothripsis(state, rint(ct_fragments), runi(ct_region_size),
                               ct_retain_fraction),
            sprintf("TRUE_CT_%d", i), "chromothripsis")
    }
    for (i in seq_len(n_chromoplexy)) {
        add(sim_chromoplexy(state, rint(cp_chromosomes), cp_deletion_bridge_prob),
            sprintf("TRUE_CP_%d", i), "chromoplexy")
    }
    for (i in seq_len(n_chromoanasynthesis)) {
        add(sim_chromoanasynthesis(state, rint(cs_duplications),
                                   runi(cs_region_size), cs_inverted_fraction),
            sprintf("TRUE_CS_%d", i), "chromoanasynthesis")
    }
    decoy_ids <- make.unique(sprintf("DECOY_%s", decoys), sep = "_")
    for (i in seq_along(decoys)) add(sim_decoy(state, decoys[i]), decoy_ids[i], decoys[i], TRUE)

    bg <- sim_background(lengths, n_background)

    sv_parts <- lapply(planted, function(ev) {
        cbind(ev$sv, event_id = ev$id, stringsAsFactors = FALSE)
    })
    if (!is.null(bg$sv)) sv_parts <- c(sv_parts, list(cbind(bg$sv, event_id = NA_character_)))
    sv_all <- do.call(rbind, sv_parts)
    sv_all$sv_id <- sprintf("sim%04d", seq_len(nrow(sv_all)))

    cn_deltas <- do.call(rbind, c(lapply(planted, `[[`, "cn"), list(bg$cn)))
    if (is.null(cn_deltas)) {
        cn_deltas <- data.frame(chrom = character(0), start = numeric(0),
                                end = numeric(0), delta = numeric(0))
    }
    seg <- sim_cn_segments(lengths, cn_deltas)

    sv <- SVs(chrom1 = sv_all$chrom1, pos1 = sv_all$pos1,
              chrom2 = sv_all$chrom2, pos2 = sv_all$pos2,
              SVtype = sv_all$SVtype, strand1 = sv_all$strand1,
              strand2 = sv_all$strand2, sv_id = sv_all$sv_id)
    cnv <- CNVsegs(chrom = seg$chrom, start = seg$start, end = seg$end,
                   total_cn = seg$total_cn)

    tables <- function(evs) {
        if (length(evs) == 0) {
            return(list(events = empty_event_table(), members = empty_member_table()))
        }
        events <- do.call(rbind, lapply(evs, function(ev) {
            mem <- sv_all[sv_all$event_id %in% ev$id, , drop = FALSE]
            data.frame(sample_id = sample_id, event_id = ev$id,
                       mechanism = ev$mechanism, classification = "simulated",
                       chromosomes = paste(unique(ev$chrom), collapse = ","),
                       start = if (length(ev$chrom) == 1) round(ev$start) else NA_real_,
                       end = if (length(ev$chrom) == 1) round(ev$end) else NA_real_,
                       n_svs = nrow(mem), n_tra = sum(mem$SVtype == "TRA"),
                       score = NA_real_, score_name = NA_character_,
                       source_id = ev$id, stringsAsFactors = FALSE)
        }))
        mem <- sv_all[sv_all$event_id %in% events$event_id, , drop = FALSE]
        members <- data.frame(event_id = mem$event_id,
                              mechanism = events$mechanism[match(mem$event_id, events$event_id)],
                              sv_id = mem$sv_id, chrom1 = mem$chrom1, pos1 = mem$pos1,
                              chrom2 = mem$chrom2, pos2 = mem$pos2,
                              strand1 = mem$strand1, strand2 = mem$strand2,
                              SVtype = mem$SVtype, stringsAsFactors = FALSE)
        list(events = events, members = members)
    }
    is_decoy <- vapply(planted, `[[`, logical(1), "is_decoy")
    list(sv = sv, cnv = cnv,
         truth = tables(planted[!is_decoy]),
         decoys = tables(planted[is_decoy]))
}

#' Score called events against a truth set
#'
#' Matches called events to planted events by shared member SVs
#' (\code{sv_id}). A truth event counts as detected when one called event
#' contains at least \code{min_overlap} of its SVs; a called event is a true
#' positive when at least \code{min_overlap} of its SVs come from one truth
#' event. Called events that mostly consist of decoy SVs are counted as decoy
#' calls.
#'
#' @param calls Output of \code{\link{extract_events}}.
#' @param truth \code{truth} element of \code{\link{simulate_chromoanagenesis}}
#'   (or any list with \code{events} and \code{members} in the same layout).
#' @param decoys Optional \code{decoys} element, to report decoy calls.
#' @param min_overlap Minimum fraction of shared SVs for a match.
#' @return A list with \code{by_mechanism} (recall, precision and mechanism
#'   accuracy per mechanism), \code{confusion} (truth by called mechanism for
#'   detected events), \code{truth_matches} and \code{call_matches} (one row
#'   per truth / called event) and \code{decoy_calls}.
#' @export
benchmark_events <- function(calls, truth, decoys = NULL, min_overlap = 0.5) {
    best_match <- function(from, to) {
        # For each event in `from`, the `to` event sharing most of its SVs.
        res <- lapply(split(from$sv_id, from$event_id), function(ids) {
            hit <- to$event_id[to$sv_id %in% ids]
            if (length(hit) == 0) return(c(NA_character_, "0"))
            tab <- sort(table(hit), decreasing = TRUE)
            c(names(tab)[1], as.character(tab[[1]] / length(unique(ids))))
        })
        data.frame(event_id = names(res),
                   match = vapply(res, `[`, character(1), 1),
                   fraction = as.numeric(vapply(res, `[`, character(1), 2)),
                   stringsAsFactors = FALSE)
    }
    cm <- calls$members
    tm <- truth$members
    mech_of <- function(events, id) events$mechanism[match(id, events$event_id)]

    tr <- best_match(tm, cm)
    tr$mechanism <- mech_of(truth$events, tr$event_id)
    tr$detected <- tr$fraction >= min_overlap
    tr$called_mechanism <- ifelse(tr$detected, mech_of(calls$events, tr$match), NA)
    # A merged call may carry several mechanisms ("chromothripsis,chromoplexy").
    tr$mechanism_correct <- tr$detected &
        mapply(function(m, called) !is.na(called) && m %in% strsplit(called, ",")[[1]],
               tr$mechanism, tr$called_mechanism)

    all_truth <- tm
    if (!is.null(decoys)) all_truth <- rbind(tm, decoys$members)
    cl <- best_match(cm, all_truth)
    cl$mechanism <- mech_of(calls$events, cl$event_id)
    cl$true_positive <- cl$fraction >= min_overlap & !is.na(cl$match) &
        cl$match %in% truth$events$event_id
    cl$decoy_call <- cl$fraction >= min_overlap & !is.na(cl$match) &
        !is.null(decoys) & cl$match %in% decoys$events$event_id

    mechs <- c("chromothripsis", "chromoplexy", "chromoanasynthesis")
    by_mech <- do.call(rbind, lapply(mechs, function(m) {
        t <- tr[tr$mechanism == m, , drop = FALSE]
        c_ <- cl[!is.na(cl$mechanism) &
                 vapply(strsplit(cl$mechanism, ","), function(x) m %in% x, logical(1)), , drop = FALSE]
        tp_c <- sum(c_$true_positive & mech_of(truth$events, c_$match) == m, na.rm = TRUE)
        data.frame(mechanism = m,
                   n_truth = nrow(t),
                   detected = sum(t$detected),
                   mechanism_correct = sum(t$mechanism_correct),
                   recall = if (nrow(t)) sum(t$mechanism_correct) / nrow(t) else NA_real_,
                   n_calls = nrow(c_),
                   correct_calls = tp_c,
                   precision = if (nrow(c_)) tp_c / nrow(c_) else NA_real_,
                   stringsAsFactors = FALSE)
    }))
    det <- tr[tr$detected, , drop = FALSE]
    confusion <- if (nrow(det)) table(truth = det$mechanism, called = det$called_mechanism) else table(truth = character(0), called = character(0))
    list(by_mechanism = by_mech, confusion = confusion,
         truth_matches = tr, call_matches = cl,
         decoy_calls = cl[cl$decoy_call, , drop = FALSE])
}

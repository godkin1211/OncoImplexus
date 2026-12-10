#' Event-level tables and VCF export
#'
#' Turns a \code{detect_chromoanagenesis()} result into one row per called
#' event (across chromothripsis, chromoplexy and chromoanasynthesis) plus a
#' long table recording which SVs make up each event. The membership table is
#' what lets results be compared at the breakpoint level against truth sets or
#' other callers, e.g. with Verix (\code{verix bench -f multi multi -l EVENT EVENT}).
#'
#' Membership rules mirror the detectors:
#' \itemize{
#'   \item Chromothripsis: intra-chromosomal SVs of the connected component(s)
#'     selected in \code{statistical_criteria()} for the chromosome, plus
#'     translocations with a breakpoint inside the cluster bounds (so counts
#'     match \code{clusterSize} and \code{number_TRA}).
#'   \item Chromoplexy: chains of the requested classes collapsed into
#'     connected components by \code{collapse_chromoplexy_chains()}; members
#'     are the union of the chains' SVs.
#'   \item Chromoanasynthesis: SVs from \code{SV.sample} with either breakpoint
#'     inside the CN-gradient region (same rule as the HTML report).
#' }
#'
#' @param result Output of \code{detect_chromoanagenesis()}.
#' @param SV.sample The SVs object used for detection. Needed for
#'   chromoanasynthesis membership; without it those events get no members.
#' @param sample_id Sample identifier stored in the \code{sample_id} column.
#' @param level \code{"possible"} (default) keeps chromothripsis High+Low
#'   confidence and Likely+Possible chromoplexy/chromoanasynthesis;
#'   \code{"likely"} keeps only High confidence / Likely calls.
#'
#' @return A list with \code{events} (one row per event) and \code{members}
#'   (one row per event-SV pair; an SV can belong to events of several
#'   mechanisms).
#' @export
#' @examples
#' \dontrun{
#' res <- detect_chromoanagenesis(sv, cnv, genome = "hg38")
#' ev <- extract_events(res, SV.sample = sv, sample_id = "S1")
#' head(ev$events)
#' }
extract_events <- function(result, SV.sample = NULL, sample_id = NA_character_,
                           level = c("possible", "likely")) {
    level <- match.arg(level)
    classes <- if (level == "likely") {
        list(ct = "High confidence", cp = "Likely chromoplexy",
             cs = "Likely chromoanasynthesis")
    } else {
        list(ct = c("High confidence", "Low confidence"),
             cp = c("Likely chromoplexy", "Possible chromoplexy"),
             cs = c("Likely chromoanasynthesis", "Possible chromoanasynthesis"))
    }

    sv_df <- NULL
    if (!is.null(SV.sample)) {
        sv_df <- if (is.data.frame(SV.sample)) SV.sample else methods::as(SV.sample, "data.frame")
    }

    parts <- list(
        event_ct_part(result$chromothripsis, classes$ct),
        event_cp_part(result$chromoplexy, classes$cp),
        event_cs_part(result$chromoanasynthesis, classes$cs, sv_df)
    )
    events <- do.call(rbind, c(list(empty_event_table()), lapply(parts, `[[`, "events")))
    members <- do.call(rbind, c(list(empty_member_table()), lapply(parts, `[[`, "members")))

    if (nrow(events) > 0) {
        n_by_event <- table(factor(members$event_id, levels = events$event_id))
        tra_by_event <- table(factor(members$event_id[members$chrom1 != members$chrom2],
                                     levels = events$event_id))
        events$n_svs <- as.integer(n_by_event[events$event_id])
        events$n_tra <- as.integer(tra_by_event[events$event_id])
        events$sample_id <- as.character(sample_id)
    }
    rownames(events) <- NULL
    rownames(members) <- NULL
    list(events = events, members = members)
}

#' Export called events as a multi-record VCF
#'
#' Writes one VCF record per event member SV, tagged with
#' \code{INFO/EVENT=<event_id>} so that downstream tools can regroup records
#' into events. Intra-chromosomal DEL/DUP/INV are written as symbolic alleles
#' with \code{END}; translocations and other SVs as a single BND record whose
#' ALT bracket notation encodes the mate position and the junction
#' orientation derived from \code{strand1}/\code{strand2}.
#'
#' For benchmarking with Verix:
#' \preformatted{verix bench -q query.vcf -t truth.vcf -f multi multi -l EVENT EVENT -o out/}
#'
#' Events from different detectors can share SVs (e.g. two chromothripsis
#' chromosomes joined by translocations, or a chromoanasynthesis region inside
#' a chromothripsis cluster). Verix assumes each breakpoint belongs to one
#' event per callset, so by default (\code{overlap = "merge"}) events sharing
#' any SV are merged into one event named by joining the source ids with
#' "+" (e.g. \code{CT_21+CT_X}), and each SV is written once. Use
#' \code{overlap = "keep"} to write every event-SV pair as is.
#'
#' @param events Output of \code{extract_events()}, or a
#'   \code{detect_chromoanagenesis()} result (then \code{...} is passed to
#'   \code{extract_events()}).
#' @param file Output path. A \code{.gz} suffix writes gzip-compressed output
#'   (plain gzip, not bgzip).
#' @param chr_prefix Add a "chr" prefix to chromosome names.
#' @param overlap \code{"merge"} (default) or \code{"keep"}; see Details.
#' @param ... Passed to \code{extract_events()} when \code{events} is a raw result.
#'
#' @return Invisibly, the data.frame of written records.
#' @export
export_events_vcf <- function(events, file, chr_prefix = FALSE,
                              overlap = c("merge", "keep"), ...) {
    overlap <- match.arg(overlap)
    if (!all(c("events", "members") %in% names(events))) {
        events <- extract_events(events, ...)
    }
    if (overlap == "merge") events <- merge_overlapping_events(events)
    m <- events$members
    ev <- events$events
    chr <- function(x) if (chr_prefix) paste0("chr", sub("^chr", "", x)) else sub("^chr", "", x)
    fmt_pos <- function(x) sprintf("%.0f", as.numeric(x))

    rec <- data.frame(
        CHROM = chr(m$chrom1), POS = as.numeric(m$pos1),
        ID = paste(m$event_id, m$sv_id, sep = "_"),
        stringsAsFactors = FALSE
    )
    svtype_in <- toupper(as.character(m$SVtype))
    intra <- m$chrom1 == m$chrom2
    symbolic <- intra & svtype_in %in% c("DEL", "DUP", "INV", "H2HINV", "T2TINV")
    svtype <- ifelse(symbolic, ifelse(grepl("INV$", svtype_in), "INV", svtype_in), "BND")

    # Put the lower coordinate in POS for symbolic intra-chromosomal records.
    swap <- symbolic & as.numeric(m$pos2) < as.numeric(m$pos1)
    rec$POS[swap] <- as.numeric(m$pos2[swap])
    end <- ifelse(swap, as.numeric(m$pos1), as.numeric(m$pos2))

    rec$ALT <- if (nrow(rec) == 0) character(0) else ifelse(symbolic, paste0("<", svtype, ">"),
                      bnd_alt(chr(m$chrom2), fmt_pos(m$pos2), m$strand1, m$strand2))
    mech <- gsub(",", "+", ev$mechanism[match(m$event_id, ev$event_id)])
    cls <- gsub("[ ;=]", "_", gsub(",", "+", ev$classification[match(m$event_id, ev$event_id)]))
    info <- paste0("SVTYPE=", svtype,
                   ifelse(symbolic, paste0(";END=", fmt_pos(end),
                                           ";SVLEN=", fmt_pos(end - rec$POS)), ""),
                   ifelse(symbolic, "", paste0(";CHR2=", chr(m$chrom2), ";END=", fmt_pos(m$pos2))),
                   ";EVENT=", m$event_id, ";MECHANISM=", mech, ";EVENT_CLASS=", cls,
                   ";SV_ID=", m$sv_id)
    rec$INFO <- if (nrow(rec) > 0) info else character(0)

    o <- order(chrom_sort_key(rec$CHROM), rec$POS, rec$ID)
    rec <- rec[o, , drop = FALSE]

    contigs <- unique(rec$CHROM[order(chrom_sort_key(rec$CHROM))])
    header <- c(
        "##fileformat=VCFv4.2",
        sprintf("##source=OncoImplexus_v%s", tryCatch(as.character(utils::packageVersion("OncoImplexus")),
                                                    error = function(e) "dev")),
        sprintf("##contig=<ID=%s>", contigs),
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=DUP,Description="Duplication">',
        '##ALT=<ID=INV,Description="Inversion">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position (mate position for BND)">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the SV">',
        '##INFO=<ID=CHR2,Number=1,Type=String,Description="Mate chromosome for BND">',
        '##INFO=<ID=EVENT,Number=1,Type=String,Description="Complex event this SV belongs to">',
        '##INFO=<ID=MECHANISM,Number=1,Type=String,Description="chromothripsis, chromoplexy or chromoanasynthesis">',
        '##INFO=<ID=EVENT_CLASS,Number=1,Type=String,Description="Event classification">',
        '##INFO=<ID=SV_ID,Number=1,Type=String,Description="sv_id in the input SVs object">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    )
    body <- if (nrow(rec) > 0) {
        paste(rec$CHROM, fmt_pos(rec$POS), rec$ID, "N", rec$ALT, ".", "PASS", rec$INFO, sep = "\t")
    } else character(0)

    con <- if (grepl("\\.gz$", file)) gzfile(file, "w") else file(file, "w")
    on.exit(close(con))
    writeLines(c(header, body), con)
    invisible(rec)
}

# ---------------------------------------------------------------------------
# internals
# ---------------------------------------------------------------------------

member_cols <- c("event_id", "mechanism", "sv_id", "chrom1", "pos1",
                 "chrom2", "pos2", "strand1", "strand2", "SVtype")

empty_member_table <- function() {
    data.frame(event_id = character(0), mechanism = character(0), sv_id = character(0),
               chrom1 = character(0), pos1 = numeric(0), chrom2 = character(0),
               pos2 = numeric(0), strand1 = character(0), strand2 = character(0),
               SVtype = character(0), stringsAsFactors = FALSE)
}

empty_event_table <- function() {
    data.frame(sample_id = character(0), event_id = character(0), mechanism = character(0),
               classification = character(0), chromosomes = character(0),
               start = numeric(0), end = numeric(0), n_svs = integer(0), n_tra = integer(0),
               score = numeric(0), score_name = character(0), source_id = character(0),
               stringsAsFactors = FALSE)
}

as_members <- function(sv, event_id, mechanism) {
    if (is.null(sv) || nrow(sv) == 0) return(empty_member_table())
    if (!"sv_id" %in% colnames(sv)) sv$sv_id <- NA_character_
    out <- data.frame(
        event_id = event_id, mechanism = mechanism, sv_id = as.character(sv$sv_id),
        chrom1 = as.character(sv$chrom1), pos1 = as.numeric(sv$pos1),
        chrom2 = as.character(sv$chrom2), pos2 = as.numeric(sv$pos2),
        strand1 = as.character(sv$strand1), strand2 = as.character(sv$strand2),
        SVtype = as.character(sv$SVtype), stringsAsFactors = FALSE
    )
    out[!duplicated(out[, c("sv_id", "chrom1", "pos1", "chrom2", "pos2")]), , drop = FALSE]
}

event_row <- function(event_id, mechanism, classification, chromosomes, start, end,
                      score, score_name, source_id) {
    data.frame(sample_id = NA_character_, event_id = event_id, mechanism = mechanism,
               classification = classification, chromosomes = chromosomes,
               start = as.numeric(start), end = as.numeric(end),
               n_svs = NA_integer_, n_tra = NA_integer_,
               score = as.numeric(score), score_name = score_name,
               source_id = as.character(source_id), stringsAsFactors = FALSE)
}

event_ct_part <- function(ct, keep_classes) {
    none <- list(events = NULL, members = NULL)
    if (is.null(ct) || is.null(ct$classification) || nrow(ct$classification) == 0) return(none)
    cls <- ct$classification[ct$classification$classification %in% keep_classes, , drop = FALSE]
    if (nrow(cls) == 0) return(none)

    det <- ct$detection_output
    has_detail <- isS4(det) && methods::.hasSlot(det, "detail") && !is.null(det@detail$SV)
    events <- list(); members <- list()
    for (i in seq_len(nrow(cls))) {
        chrom <- as.character(cls$chrom[i])
        eid <- paste0("CT_", chrom)
        start <- if ("start" %in% colnames(cls)) cls$start[i] else NA
        end <- if ("end" %in% colnames(cls)) cls$end[i] else NA
        if (has_detail) {
            mem <- chromothripsis_event_svs(det, chrom)
            members[[length(members) + 1]] <- as_members(mem, eid, "chromothripsis")
            if (is.na(start) && nrow(mem) > 0) {
                intra <- mem[mem$chrom1 == chrom & mem$chrom2 == chrom, , drop = FALSE]
                start <- min(c(intra$pos1, intra$pos2)); end <- max(c(intra$pos1, intra$pos2))
            }
        }
        events[[i]] <- event_row(eid, "chromothripsis", cls$classification[i], chrom,
                                 start, end, cls$confidence_score[i], "confidence_score", chrom)
    }
    list(events = do.call(rbind, events), members = do.call(rbind, members))
}

# Replays the SV selection of statistical_criteria() (R/function_criteria.R)
# for one candidate chromosome.
chromothripsis_event_svs <- function(det, chrom) {
    cs <- det@chromSummary
    size <- cs$clusterSize[cs$chrom == chrom]
    sv <- det@detail$SV
    if (length(size) == 0 || is.na(size[1]) || size[1] == 0 || is.null(sv) || nrow(sv) == 0) {
        return(sv[0, , drop = FALSE])
    }
    cluster_sizes <- vapply(det@detail$connComp, length, integer(1))
    idx <- which(cluster_sizes == size[1])
    now <- sv[as.numeric(unlist(det@detail$connComp[idx])), , drop = FALSE]
    now <- now[now$chrom1 == chrom, , drop = FALSE]
    if (nrow(now) == 0) return(now)

    inter <- det@detail$SVinter
    if (!is.null(inter) && nrow(inter) > 0) {
        # Strict cluster bounds, as used for number_TRA / clusterSize_including_TRA.
        lo <- min(c(now$pos1, now$pos2))
        hi <- max(c(now$pos1, now$pos2))
        hit <- (inter$chrom1 == chrom & inter$pos1 >= lo & inter$pos1 <= hi) |
            (inter$chrom2 == chrom & inter$pos2 >= lo & inter$pos2 <= hi)
        cols <- intersect(colnames(now), colnames(inter))
        now <- rbind(now[, cols, drop = FALSE], inter[which(hit), cols, drop = FALSE])
    }
    now
}

event_cp_part <- function(cp, keep_classes) {
    none <- list(events = NULL, members = NULL)
    if (is.null(cp) || is.null(cp$summary) || nrow(cp$summary) == 0 ||
        !any(cp$summary$classification %in% keep_classes)) {
        return(none)
    }
    collapsed <- collapse_chromoplexy_chains(cp, classifications = keep_classes)
    es <- collapsed$event_summary
    if (is.null(es) || nrow(es) == 0) return(none)

    detail_ids <- vapply(cp$chain_details, function(x) {
        if (!is.null(x$summary$chain_id)) as.integer(x$summary$chain_id[1]) else NA_integer_
    }, integer(1))
    c2e <- collapsed$chain_to_event
    rank_cls <- c("Likely chromoplexy", "Possible chromoplexy")

    events <- list(); members <- list()
    for (i in seq_len(nrow(es))) {
        eid <- sub("^CE", "CP_", es$collapsed_event_id[i])
        chain_ids <- c2e$chain_id[c2e$collapsed_event_id == es$collapsed_event_id[i]]
        dets <- cp$chain_details[detail_ids %in% chain_ids]
        sv <- do.call(rbind, lapply(dets, `[[`, "SVs"))
        members[[i]] <- as_members(sv, eid, "chromoplexy")
        chain_cls <- cp$summary$classification[match(chain_ids, cp$summary$chain_id)]
        best <- rank_cls[min(match(chain_cls, rank_cls), na.rm = TRUE)]
        events[[i]] <- event_row(eid, "chromoplexy", best, es$chromosomes_involved[i],
                                 NA, NA, es$event_qc_score[i], "event_qc_score",
                                 paste0("chains:", es$chain_ids[i]))
    }
    list(events = do.call(rbind, events), members = do.call(rbind, members))
}

event_cs_part <- function(cs, keep_classes, sv_df) {
    none <- list(events = NULL, members = NULL)
    if (is.null(cs) || is.null(cs$summary) || nrow(cs$summary) == 0) return(none)
    s <- cs$summary[cs$summary$classification %in% keep_classes, , drop = FALSE]
    if (nrow(s) == 0) return(none)

    events <- list(); members <- list()
    for (i in seq_len(nrow(s))) {
        rid <- if ("region_id" %in% colnames(s)) s$region_id[i] else i
        eid <- paste0("CS_", rid)
        if (!is.null(sv_df) && nrow(sv_df) > 0) {
            hit <- (sv_df$chrom1 == s$chrom[i] & sv_df$pos1 >= s$start[i] & sv_df$pos1 <= s$end[i]) |
                (sv_df$chrom2 == s$chrom[i] & sv_df$pos2 >= s$start[i] & sv_df$pos2 <= s$end[i])
            members[[length(members) + 1]] <- as_members(sv_df[which(hit), , drop = FALSE],
                                                         eid, "chromoanasynthesis")
        }
        score <- if ("complexity_score" %in% colnames(s)) s$complexity_score[i] else NA
        events[[i]] <- event_row(eid, "chromoanasynthesis", s$classification[i],
                                 as.character(s$chrom[i]), s$start[i], s$end[i],
                                 score, "complexity_score", paste0("region:", rid))
    }
    list(events = do.call(rbind, events), members = do.call(rbind, members))
}

# Union events that share at least one SV (same sv_id and coordinates) into
# connected components. Returns the same list(events, members) shape with
# merged ids ("CT_21+CT_X"), concatenated mechanism/classification, and each
# SV listed once per merged event.
merge_overlapping_events <- function(events) {
    ev <- events$events
    m <- events$members
    if (nrow(ev) < 2 || nrow(m) == 0) return(events)

    ids <- ev$event_id
    parent <- stats::setNames(ids, ids)
    find <- function(x) {
        while (parent[[x]] != x) x <- parent[[x]]
        x
    }
    sv_key <- paste(m$sv_id, m$chrom1, m$pos1, m$chrom2, m$pos2)
    by_sv <- split(m$event_id, sv_key)
    for (grp in by_sv) {
        grp <- unique(grp)
        if (length(grp) < 2) next
        r1 <- find(grp[1])
        for (e in grp[-1]) {
            r2 <- find(e)
            if (r1 != r2) parent[[r2]] <- r1
        }
    }
    root <- vapply(ids, find, character(1))
    if (!anyDuplicated(root)) return(events)

    order_ids <- function(x) x[order(match(x, ids))]
    new_id <- vapply(root, function(r) paste(order_ids(ids[root == r]), collapse = "+"), character(1))
    names(new_id) <- ids

    merged <- do.call(rbind, lapply(unique(new_id), function(nid) {
        rows <- ev[new_id == nid, , drop = FALSE]
        if (nrow(rows) == 1) {
            rows$event_id <- nid
            return(rows)
        }
        out <- rows[1, , drop = FALSE]
        out$event_id <- nid
        out$mechanism <- paste(unique(rows$mechanism), collapse = ",")
        out$classification <- paste(unique(rows$classification), collapse = ",")
        chroms <- unique(unlist(strsplit(rows$chromosomes, ",", fixed = TRUE)))
        out$chromosomes <- paste(chroms, collapse = ",")
        out$start <- NA_real_
        out$end <- NA_real_
        out$score <- NA_real_
        out$score_name <- NA_character_
        out$source_id <- paste(rows$event_id, collapse = "+")
        out
    }))

    m$event_id <- unname(new_id[m$event_id])
    m$mechanism <- merged$mechanism[match(m$event_id, merged$event_id)]
    m <- m[!duplicated(paste(m$event_id, paste(m$sv_id, m$chrom1, m$pos1, m$chrom2, m$pos2))), , drop = FALSE]
    n_by <- table(factor(m$event_id, levels = merged$event_id))
    tra_by <- table(factor(m$event_id[m$chrom1 != m$chrom2], levels = merged$event_id))
    merged$n_svs <- as.integer(n_by[merged$event_id])
    merged$n_tra <- as.integer(tra_by[merged$event_id])
    rownames(merged) <- NULL
    rownames(m) <- NULL
    list(events = merged, members = m)
}

# VCF 4.2 BND ALT. Strand convention (ShatterSeek): "+" at a breakend keeps the
# sequence to its left (joined on its 3' side), "-" keeps the sequence to its
# right. DEL = +/-, DUP = -/+, h2hINV = +/+, t2tINV = -/-.
bnd_alt <- function(chrom2, pos2, strand1, strand2) {
    mate <- paste0(chrom2, ":", pos2)
    ifelse(strand1 == "+" & strand2 == "-", paste0("N[", mate, "["),
    ifelse(strand1 == "+" & strand2 == "+", paste0("N]", mate, "]"),
    ifelse(strand1 == "-" & strand2 == "+", paste0("]", mate, "]N"),
    ifelse(strand1 == "-" & strand2 == "-", paste0("[", mate, "[N"),
           paste0("N[", mate, "[")))))
}

chrom_sort_key <- function(chrom) {
    x <- sub("^chr", "", chrom)
    num <- suppressWarnings(as.numeric(x))
    ifelse(!is.na(num), num, ifelse(x == "X", 23, ifelse(x == "Y", 24, ifelse(x %in% c("M", "MT"), 25, 26))))
}

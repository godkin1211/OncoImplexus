#!/usr/bin/env Rscript
# Simulation benchmark for OncoImplexus.
#
# Plants known events with simulate_chromoanagenesis(), runs
# detect_chromoanagenesis(), and scores the calls with benchmark_events().
#
#   Rscript run_simulation_benchmark.R [out_dir] [n_replicates] [verix_path] [scenarios]
#
# scenarios is an optional comma-separated subset (e.g. "germline,germline_no_bridges");
# pass "" as verix_path to skip Verix.
#
# Writes to out_dir:
#   metrics.csv        recall / precision per scenario, level and mechanism
#   confusion.csv      truth x called mechanism counts for detected events
#   calls.csv          every called event with its score and whether it was a
#                      true positive (for score calibration)
#   truth.csv          every planted event, detected or not, with the
#                      classification the detector gave it
#   decoys.csv         decoy calls
#   germline_filter.csv  germline scenarios: interchromosomal SVs removed by
#                      the germline pre-filter, by origin (event / decoy /
#                      background)
#   verix/             Verix outputs for the first replicate of each scenario
#                      (only when a verix executable is given or on PATH)

suppressMessages({
    if (requireNamespace("OncoImplexus", quietly = TRUE) &&
        !file.exists("DESCRIPTION")) {
        library(OncoImplexus)
    } else {
        pkgload::load_all(".", quiet = TRUE)
    }
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "benchmark_output"
n_rep <- if (length(args) >= 2) as.integer(args[2]) else 20
verix <- if (length(args) >= 3) args[3] else Sys.which("verix")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

germline_decoys <- c("reciprocal_translocation", "deletion_cluster",
                     "focal_amplification", rep("repeat_artifact", 3))

scenarios <- list(
    baseline = list(),
    small_events = list(ct_fragments = c(8, 12), cp_chromosomes = c(3, 3),
                        cs_duplications = c(3, 4)),
    busy_genome = list(n_background = 400),
    no_deletion_bridges = list(cp_deletion_bridge_prob = 0),
    # Germline: run with germline_mode = TRUE and add repeat-region artifacts
    # (piles of same-orientation interchromosomal calls) that its local-cluster
    # pre-filter is meant to remove.
    germline = list(.germline = TRUE, decoys = germline_decoys),
    germline_no_bridges = list(.germline = TRUE, decoys = germline_decoys,
                               cp_deletion_bridge_prob = 0)
)

metrics <- confusion <- calls_all <- truth_all <- decoys_all <- filter_all <- list()

only <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else names(scenarios)
stopifnot(all(only %in% names(scenarios)))

for (sc in intersect(names(scenarios), only)) {
    for (rep in seq_len(n_rep)) {
        germline <- isTRUE(scenarios[[sc]]$.germline)
        sim_args <- modifyList(list(n_chromothripsis = 2, n_chromoplexy = 2,
                                    n_chromoanasynthesis = 2, n_background = 60,
                                    genome = "hg38",
                                    sample_id = sprintf("%s_%02d", sc, rep),
                                    seed = 1000 * match(sc, names(scenarios)) + rep),
                               scenarios[[sc]][names(scenarios[[sc]]) != ".germline"])
        sim <- suppressWarnings(do.call(simulate_chromoanagenesis, sim_args))
        res <- suppressWarnings(suppressMessages(
            detect_chromoanagenesis(sim$sv, sim$cnv, genome = "hg38",
                                    germline_mode = germline, verbose = FALSE)))

        if (germline) {
            # What the germline pre-filter removed, by origin of the SV.
            flagged <- res$germline_qc$flagged_sv_ids
            origin <- rbind(
                data.frame(sv_id = sim$truth$members$sv_id,
                           origin = sim$truth$members$mechanism),
                data.frame(sv_id = sim$decoys$members$sv_id,
                           origin = paste0("decoy:", sim$decoys$members$mechanism)))
            origin <- origin[!duplicated(origin$sv_id), ]
            tra <- sim$sv@chrom1 != sim$sv@chrom2
            bg <- setdiff(sim$sv@sv_id[tra], origin$sv_id)
            origin <- rbind(origin, data.frame(sv_id = bg, origin = rep("background_tra", length(bg))))
            origin <- origin[origin$sv_id %in% sim$sv@sv_id[tra], ]
            filt <- aggregate(flagged ~ origin, FUN = sum,
                              data = data.frame(origin = origin$origin,
                                                flagged = origin$sv_id %in% flagged))
            filt$n_tra <- as.vector(table(origin$origin)[filt$origin])
            filter_all[[length(filter_all) + 1]] <- cbind(scenario = sc, replicate = rep, filt)
        }

        for (lvl in c("possible", "likely")) {
            ev <- extract_events(res, sim$sv, sample_id = sim_args$sample_id, level = lvl)
            b <- benchmark_events(ev, sim$truth, sim$decoys)
            tag <- data.frame(scenario = sc, replicate = rep, level = lvl)
            metrics[[length(metrics) + 1]] <- cbind(tag, b$by_mechanism)
            if (length(b$confusion)) {
                confusion[[length(confusion) + 1]] <- cbind(tag, as.data.frame(b$confusion))
            }
            if (nrow(b$decoy_calls)) {
                decoys_all[[length(decoys_all) + 1]] <- cbind(tag, b$decoy_calls)
            }
            if (lvl == "possible") {
                # Scores and classifications of every call / planted event.
                cm <- b$call_matches
                if (nrow(cm)) {
                    i <- match(cm$event_id, ev$events$event_id)
                    calls_all[[length(calls_all) + 1]] <- cbind(
                        tag, cm[, c("event_id", "mechanism", "match", "fraction",
                                    "true_positive", "decoy_call")],
                        classification = ev$events$classification[i],
                        score = ev$events$score[i],
                        score_name = ev$events$score_name[i],
                        n_svs = ev$events$n_svs[i])
                }
                tm <- b$truth_matches
                tm$n_svs <- sim$truth$events$n_svs[match(tm$event_id, sim$truth$events$event_id)]
                tm$called_classification <- ev$events$classification[match(tm$match, ev$events$event_id)]
                truth_all[[length(truth_all) + 1]] <- cbind(tag, tm)
            }
            if (rep == 1 && lvl == "possible" && nzchar(verix)) {
                vdir <- file.path(out_dir, "verix", sc)
                dir.create(vdir, showWarnings = FALSE, recursive = TRUE)
                export_events_vcf(ev, file.path(vdir, "query.vcf"))
                export_events_vcf(sim$truth, file.path(vdir, "truth.vcf"))
                system2(verix, c("bench", "-q", file.path(vdir, "query.vcf"),
                                 "-t", file.path(vdir, "truth.vcf"),
                                 "-f", "multi", "multi", "-l", "EVENT", "EVENT",
                                 "-o", file.path(vdir, "out")),
                        stdout = file.path(vdir, "verix.log"), stderr = file.path(vdir, "verix.log"))
            }
        }
        cat(sprintf("%s replicate %d done\n", sc, rep))
    }
}

bind <- function(x) if (length(x)) do.call(rbind, x) else data.frame()
metrics <- bind(metrics)
write.csv(metrics, file.path(out_dir, "metrics.csv"), row.names = FALSE)
write.csv(bind(confusion), file.path(out_dir, "confusion.csv"), row.names = FALSE)
write.csv(bind(calls_all), file.path(out_dir, "calls.csv"), row.names = FALSE)
write.csv(bind(truth_all), file.path(out_dir, "truth.csv"), row.names = FALSE)
write.csv(bind(decoys_all), file.path(out_dir, "decoys.csv"), row.names = FALSE)
filt <- bind(filter_all)
if (nrow(filt)) {
    filt <- aggregate(cbind(flagged, n_tra) ~ scenario + origin, data = filt, FUN = sum)
    filt$removed_fraction <- round(filt$flagged / filt$n_tra, 3)
    write.csv(filt, file.path(out_dir, "germline_filter.csv"), row.names = FALSE)
    cat("\nGermline pre-filter: interchromosomal SVs removed, by origin\n")
    print(filt, row.names = FALSE)
}

# Pooled summary: events summed over replicates, then ratios.
agg <- aggregate(cbind(n_truth, mechanism_correct, n_calls, correct_calls) ~
                     scenario + level + mechanism, data = metrics, FUN = sum)
agg$recall <- round(agg$mechanism_correct / agg$n_truth, 3)
agg$precision <- round(ifelse(agg$n_calls > 0, agg$correct_calls / agg$n_calls, NA), 3)
agg <- agg[order(agg$level, agg$scenario, agg$mechanism), ]
write.csv(agg, file.path(out_dir, "summary.csv"), row.names = FALSE)
print(agg, row.names = FALSE)

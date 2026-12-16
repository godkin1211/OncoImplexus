#' Comprehensive chromoanagenesis detection
#'
#' Performs integrated analysis to detect chromothripsis, chromoplexy, and
#' chromoanasynthesis from the same dataset, providing a complete view of complex
#' chromosomal rearrangements.
#'
#' @param SV.sample An instance of class SVs or data frame with SV data
#' @param CNV.sample Optional instance of class CNVsegs or data frame with CNV data.
#'   If NULL, only SV-only chromoplexy detection is run.
#' @param genome Reference genome ("hg19" or "hg38", default: "hg19")
#' @param detect_chromothripsis Detect chromothripsis events (default: TRUE)
#' @param detect_chromoplexy Detect chromoplexy events (default: TRUE)
#' @param detect_chromoanasynthesis Detect chromoanasynthesis events (default: TRUE)
#' @param min_chromothripsis_size Minimum SV cluster size for chromothripsis (default: 6).
#'   \code{classify_chromothripsis()} requires at least 6 intra-chromosomal SVs in a
#'   cluster to report anything other than "Not chromothripsis", so values below 6
#'   only let sub-threshold noise flow further into the pipeline without being able
#'   to change the final classification. 6 is also the floor of every sample-type
#'   recommendation in \code{inst/doc/PARAMETER_TUNING_GUIDE.md} (5-7 for panel
#'   sequencing, 7-8 for low-coverage WGS, 10 for high-quality WGS).
#' @param min_chromoplexy_chromosomes Minimum number of chromosomes involved in a chromoplexy chain
#' @param min_chromoanasynthesis_tandem_dups Minimum number of tandem duplications in a chromoanasynthesis region
#' @param max_path_search Maximum number of paths to search during chromoplexy detection
#' @param max_neighbors Maximum number of neighbors to consider for each node in the translocation graph
#' @param max_region_size Maximum genomic size for a chromoanasynthesis candidate region
#' @param gene_granges Optional GRanges object containing gene models for driver impact annotation
#' @param collapse_chromoplexy_chains Collapse redundant chromoplexy chain
#'   enumerations into event-level components (default: TRUE)
#' @param chromoplexy_collapse_classifications Chain classifications to include
#'   in collapsed chromoplexy events (default: likely chromoplexy only)
#' @param breakpoint_padding Padding in bp around chromoplexy breakpoints for
#'   gene impact annotation
#' @param germline_mode Logical (default: FALSE). Tunes the analysis for
#'   germline WGS rather than somatic/tumor samples. Somatic cohorts
#'   typically filter systematic mapping artifacts via matched-normal
#'   subtraction or a panel-of-normals; a standalone germline sample has no
#'   such step, so chromoplexy chain-finding (which has no built-in local
#'   density or population-recurrence gate) is more exposed to
#'   repeat-region/segmental-duplication noise. When TRUE, breakpoints that
#'   locally cluster within \code{germline_artifact_window} bp (see
#'   \code{\link{flag_locally_clustered_breakpoints}}) are removed before any
#'   detection runs; a single balanced break (two opposite-orientation
#'   breakends, as in a reciprocal translocation or a chromoplexy junction)
#'   is kept. In addition, \code{min_chromoplexy_chromosomes}/\code{max_neighbors}
#'   default to stricter values unless explicitly overridden. The removed
#'   breakpoint report is returned in \code{result$germline_qc}. It also sets
#'   \code{detect_chromoanasynthesis()}'s \code{require_topology_evidence = TRUE},
#'   so a hyper-segmented/noisy CN profile with no corroborating SV evidence
#'   (tandem duplication or linked SV chain) can no longer reach the
#'   "Possible chromoanasynthesis" tier on CN-gradient alone -- again because
#'   germline calls lack the matched-normal step that keeps CNV segmentation
#'   noise down in somatic pipelines. This does not replace cohort-level
#'   checks -- see \code{\link{flag_recurrent_chromoplexy_artifacts}} and
#'   \code{\link{flag_chromoanasynthesis_recurrence}} for flagging/classifying
#'   events that recur across unrelated samples once more than one is
#'   available.
#' @param germline_artifact_window Window in bp for the germline local-cluster
#'   pre-filter (default: 1000). Only used when \code{germline_mode = TRUE}.
#' @param germline_artifact_min_count Minimum number of distinct SVs in a
#'   local cluster before it is filtered out (default: 2). Only used when
#'   \code{germline_mode = TRUE}.
#' @param verbose Logical, whether to print detailed progress messages
#' @return A chromoanagenesis object containing detection results for all mechanisms
#' @details
#' This function provides a comprehensive analysis of chromoanagenesis events
#' by detecting chromothripsis, chromoplexy, and chromoanasynthesis in the same sample.
#'
#' Chromothripsis characteristics:
#' - Localized to one or few chromosomes
#' - Many clustered breakpoints
#' - Oscillating copy number patterns
#' - Random fragment joins
#'
#' Chromoplexy characteristics:
#' - Involves multiple chromosomes (3-8)
#' - Chained translocations
#' - Minimal copy number changes
#' - May form cycles
#'
#' Chromoanasynthesis characteristics:
#' - Replication-based mechanism (FoSTeS/MMBIR)
#' - Gradual copy number increases
#' - Tandem duplications and inversions
#' - Localized to specific regions
#'
#' The function returns integrated results allowing comparison and
#' classification of all complex rearrangement patterns.
#'
#' @examples
#' \dontrun{
#' library(ShatterSeek)
#' data(DO17373)
#'
#' # Prepare data
#' SV_data <- SVs(chrom1=SV_DO17373$chrom1, ...)
#' CN_data <- CNVsegs(chrom=SCNA_DO17373$chromosome, ...)
#'
#' # Run comprehensive analysis
#' results <- detect_chromoanagenesis(SV_data, CN_data)
#'
#' # View results
#' print(results)
#' summary(results)
#'
#' # Access specific results
#' results$chromothripsis
#' results$chromoplexy
#' }
#'
#' @export
detect_chromoanagenesis <- function(SV.sample,
                                   CNV.sample = NULL,
                                   genome = "hg19",
                                   detect_chromothripsis = TRUE,
                                   detect_chromoplexy = TRUE,
                                   detect_chromoanasynthesis = TRUE,
                                   gene_granges = NULL, # New parameter
                                   min_chromothripsis_size = 6,
                                   min_chromoplexy_chromosomes = 3,
                                   min_chromoanasynthesis_tandem_dups = 3,
                                   max_path_search = 50,
                                   max_region_size = 10e6,
                                   max_neighbors = 3,
                                   collapse_chromoplexy_chains = TRUE,
                                   chromoplexy_collapse_classifications = c("Likely chromoplexy"),
                                   breakpoint_padding = 1000,
                                   germline_mode = FALSE,
                                   germline_artifact_window = 1000,
                                   germline_artifact_min_count = 2,
                                   verbose = TRUE) {

    if (verbose) {
        cat("\n")
        cat(rep("=", 70), "\n", sep = "")
        cat("     COMPREHENSIVE CHROMOANAGENESIS ANALYSIS\n")
        cat(rep("=", 70), "\n\n", sep = "")
    }

    germline_qc <- NULL
    if (germline_mode) {
        # Cancer-tuned defaults are more permissive than germline noise
        # warrants; tighten them unless the caller explicitly overrode them.
        if (missing(min_chromoplexy_chromosomes)) min_chromoplexy_chromosomes <- 4
        if (missing(max_neighbors)) max_neighbors <- 2

        if (verbose) cat("Germline mode: pre-filtering locally clustered breakpoints...\n")
        germline_qc <- flag_locally_clustered_breakpoints(
            SV.sample, window = germline_artifact_window, min_count = germline_artifact_min_count
        )
        if (length(germline_qc$flagged_sv_ids) > 0) {
            keep <- !(SV.sample@sv_id %in% germline_qc$flagged_sv_ids)
            if (verbose) {
                cat(sprintf(
                    "  Removed %d/%d SVs at %d locally clustered loci (likely repeat/mapping artifacts).\n",
                    sum(!keep), length(keep), nrow(germline_qc$clusters)
                ))
            }
            SV.sample <- SVs(
                chrom1 = SV.sample@chrom1[keep], pos1 = SV.sample@pos1[keep],
                chrom2 = SV.sample@chrom2[keep], pos2 = SV.sample@pos2[keep],
                SVtype = SV.sample@SVtype[keep], strand1 = SV.sample@strand1[keep],
                strand2 = SV.sample@strand2[keep], sv_id = SV.sample@sv_id[keep]
            )
        } else if (verbose) {
            cat("  No locally clustered breakpoints found.\n")
        }
    }

    cnv_n <- if (is.null(CNV.sample)) {
        0
    } else if (is(CNV.sample, "CNVsegs")) {
        length(CNV.sample@chrom)
    } else {
        nrow(CNV.sample)
    }
    cnv_available <- !is.null(cnv_n) && cnv_n > 0

    if (!cnv_available) {
        CNV.sample <- NULL
        if (detect_chromothripsis || detect_chromoanasynthesis) {
            if (verbose) {
                cat("CNV data not provided. Running SV-only chromoplexy analysis.\n")
                cat("  Skipping chromothripsis and chromoanasynthesis modules.\n\n")
            }
        }
        detect_chromothripsis <- FALSE
        detect_chromoanasynthesis <- FALSE
    }

    results <- list(
        analysis_mode = if (cnv_available) "SV+CNV integrated" else "SV-only chromoplexy",
        limitations = if (cnv_available) character(0) else c(
            "CNV not provided: chromothripsis and chromoanasynthesis were not evaluated.",
            "Chromoplexy evidence does not include CN stability or deletion bridge support."
        ),
        germline_mode = germline_mode,
        germline_qc = germline_qc
    )

    # 1. Data quality check
    if (verbose) cat("Step 1: Checking data quality...\n")
    quality <- check_data_quality(SV.sample, CNV.sample, verbose = FALSE)

    if (quality$has_issues && verbose) {
        cat("  WARNING: Data quality issues detected.\n")
        cat(sprintf("  Number of warnings: %d\n", length(quality$warnings)))
    } else if (verbose) {
        cat("  Data quality: OK\n")
    }

    results$quality_check <- quality

    # 2. Detect chromothripsis
    if (detect_chromothripsis) {
        if (verbose) {
            cat("\nStep 2: Detecting chromothripsis...\n")
        }

        chromothripsis_result <- detect_chromothripsis(
            SV.sample = SV.sample,
            seg.sample = CNV.sample,
            min.Size = min_chromothripsis_size,
            genome = genome
        )

        # Calculate scores and classifications
        if (verbose) cat("  Calculating confidence scores...\n")
        chromothripsis_classification <- classify_chromothripsis(chromothripsis_result)

        results$chromothripsis <- list(
            detection_output = chromothripsis_result,
            classification = chromothripsis_classification,
            n_high_confidence = sum(chromothripsis_classification$classification == "High confidence"),
            n_low_confidence = sum(chromothripsis_classification$classification == "Low confidence")
        )

        if (verbose) {
            cat(sprintf("  Found %d high confidence and %d low confidence chromothripsis events.\n",
                       results$chromothripsis$n_high_confidence,
                       results$chromothripsis$n_low_confidence))
        }
    }

    # 3. Detect chromoplexy
    if (detect_chromoplexy) {
        if (verbose) {
            cat("\nStep 3: Detecting chromoplexy...\n")
        }

        chromoplexy_result <- detect_chromoplexy(
            SV.sample = SV.sample,
            CNV.sample = CNV.sample,
            min_chromosomes = min_chromoplexy_chromosomes,
            max_path_search = max_path_search, # Pass new parameter
            max_neighbors = max_neighbors, # Pass new parameter
            collapse_chains = collapse_chromoplexy_chains,
            collapse_classifications = chromoplexy_collapse_classifications,
            gene_granges = gene_granges,
            breakpoint_padding = breakpoint_padding,
            verbose = verbose
        )

        results$chromoplexy <- chromoplexy_result

        if (verbose) {
            cat(sprintf("  Found %d likely and %d possible chromoplexy events.\n",
                       chromoplexy_result$likely_chromoplexy,
                       chromoplexy_result$possible_chromoplexy))
        }
    }

    # 4. Detect chromoanasynthesis
    if (detect_chromoanasynthesis) {
        if (verbose) {
            cat("\nStep 4: Detecting chromoanasynthesis...\n")
        }

        chromoanasynthesis_result <- detect_chromoanasynthesis(
            SV.sample = SV.sample,
            CNV.sample = CNV.sample,
            min_tandem_dups = min_chromoanasynthesis_tandem_dups,
            max_region_size = max_region_size, # Pass new parameter
            require_topology_evidence = germline_mode
        )

        results$chromoanasynthesis <- chromoanasynthesis_result

        if (verbose) {
            cat(sprintf("  Found %d likely and %d possible chromoanasynthesis events.\n",
                       chromoanasynthesis_result$likely_chromoanasynthesis,
                       chromoanasynthesis_result$possible_chromoanasynthesis))
        }
    }

    # 4.5 Detect fusion genes
    if (!is.null(gene_granges)) {
        if (verbose) {
            cat("\nStep 4.5: Predicting fusion genes...\n")
        }
        
        # Robust call with existence check and try-catch
        if (exists("predict_fusion_genes")) {
            results$fusions <- tryCatch({
                predict_fusion_genes(
                    SV.sample = SV.sample,
                    gene_granges = gene_granges
                )
            }, error = function(e) {
                if (verbose) message("  Warning: Fusion prediction failed: ", e$message)
                NULL
            })
        } else {
            if (verbose) message("  Warning: predict_fusion_genes() not found. Skipping.")
            results$fusions <- NULL
        }
    }

    # 5. Integrated classification
    if (verbose) cat("\nStep 5: Integrated classification...\n")

    integrated_summary <- create_integrated_summary(results)
    results$integrated_summary <- integrated_summary

    if (verbose) {
        cat("\n")
        cat(rep("=", 70), "\n", sep = "")
        cat("ANALYSIS COMPLETE\n")
        cat(rep("=", 70), "\n\n", sep = "")
    }

    class(results) <- c("chromoanagenesis", "list")
    return(results)
}


#' Create integrated summary of chromoanagenesis results
#'
#' @param results Results list from detect_chromoanagenesis
#' @return Integrated summary data frame
#' @keywords internal
create_integrated_summary <- function(results) {

    summary <- list()

    # Chromothripsis summary
    if (!is.null(results$chromothripsis)) {
        summary$chromothripsis_high_confidence <- results$chromothripsis$n_high_confidence
        summary$chromothripsis_low_confidence <- results$chromothripsis$n_low_confidence

        ct_class <- results$chromothripsis$classification
        if (!is.null(ct_class) && all(c("classification", "chrom") %in% colnames(ct_class))) {
            high_conf_chroms <- ct_class[ct_class$classification == "High confidence", "chrom"]
            low_conf_chroms <- ct_class[ct_class$classification == "Low confidence", "chrom"]

            if (length(high_conf_chroms) > 0) {
                summary$chromothripsis_chromosomes <- paste(unique(high_conf_chroms), collapse = ", ")
                if (length(low_conf_chroms) > 0) {
                    summary$chromothripsis_chromosomes <- paste0(
                        summary$chromothripsis_chromosomes, " (high); ",
                        paste(unique(low_conf_chroms), collapse = ", "), " (low)"
                    )
                }
            } else if (length(low_conf_chroms) > 0) {
                summary$chromothripsis_chromosomes <- paste0(
                    paste(unique(low_conf_chroms), collapse = ", "), " (low confidence)"
                )
            } else {
                summary$chromothripsis_chromosomes <- "None"
            }
        } else {
            summary$chromothripsis_chromosomes <- "Analysis incomplete"
        }
    } else {
        summary$chromothripsis_high_confidence <- NA
        summary$chromothripsis_low_confidence <- NA
        summary$chromothripsis_chromosomes <- "Not analyzed"
    }

    # Chromoplexy summary
    if (!is.null(results$chromoplexy)) {
        summary$chromoplexy_likely <- results$chromoplexy$likely_chromoplexy
        summary$chromoplexy_possible <- results$chromoplexy$possible_chromoplexy
        summary$chromoplexy_chains <- results$chromoplexy$total_chains
        if (!is.null(results$chromoplexy$collapsed_events) &&
            !is.null(results$chromoplexy$collapsed_events$event_summary)) {
            cp_events <- results$chromoplexy$collapsed_events$event_summary
            summary$chromoplexy_collapsed_events <- nrow(cp_events)
            if (nrow(cp_events) > 0 && "driver_genes" %in% colnames(cp_events)) {
                drivers <- unique(unlist(strsplit(
                    paste(cp_events$driver_genes, collapse = ","),
                    ",",
                    fixed = TRUE
                )))
                drivers <- drivers[nzchar(drivers)]
                summary$chromoplexy_driver_genes <- if (length(drivers) > 0) {
                    paste(sort(drivers), collapse = ", ")
                } else {
                    "None"
                }
            } else {
                summary$chromoplexy_driver_genes <- "Not annotated"
            }
        } else {
            summary$chromoplexy_collapsed_events <- NA
            summary$chromoplexy_driver_genes <- "Not analyzed"
        }

        cp_sum <- results$chromoplexy$summary
        if (!is.null(cp_sum) && "classification" %in% colnames(cp_sum) && results$chromoplexy$likely_chromoplexy > 0) {
            likely_chains <- cp_sum[cp_sum$classification == "Likely chromoplexy", ]
            if (nrow(likely_chains) > 0) {
                chr_list <- unique(unlist(strsplit(as.character(likely_chains$chromosomes_involved), ",")))
                summary$chromoplexy_chromosomes <- paste(chr_list, collapse = ", ")
            } else {
                summary$chromoplexy_chromosomes <- "None"
            }
        } else {
            summary$chromoplexy_chromosomes <- "None"
        }
    } else {
        summary$chromoplexy_likely <- NA
        summary$chromoplexy_possible <- NA
        summary$chromoplexy_chains <- NA
        summary$chromoplexy_chromosomes <- "Not analyzed"
    }

    # Chromoanasynthesis summary
    if (!is.null(results$chromoanasynthesis)) {
        summary$chromoanasynthesis_likely <- results$chromoanasynthesis$likely_chromoanasynthesis
        summary$chromoanasynthesis_possible <- results$chromoanasynthesis$possible_chromoanasynthesis
        summary$chromoanasynthesis_regions <- results$chromoanasynthesis$total_regions

        if (results$chromoanasynthesis$likely_chromoanasynthesis > 0) {
            likely_regions <- results$chromoanasynthesis$summary[
                results$chromoanasynthesis$summary$classification == "Likely chromoanasynthesis",
            ]
            chr_list <- unique(likely_regions$chrom)
            summary$chromoanasynthesis_chromosomes <- paste(chr_list, collapse = ", ")
        } else {
            summary$chromoanasynthesis_chromosomes <- "None"
        }
    } else {
        summary$chromoanasynthesis_likely <- NA
        summary$chromoanasynthesis_possible <- NA
        summary$chromoanasynthesis_regions <- NA
        summary$chromoanasynthesis_chromosomes <- "Not analyzed"
    }

    # Overall assessment
    has_chromothripsis <- !is.null(results$chromothripsis) &&
                         (results$chromothripsis$n_high_confidence > 0 ||
                          results$chromothripsis$n_low_confidence > 0)
    has_chromoplexy <- !is.null(results$chromoplexy) &&
                      results$chromoplexy$likely_chromoplexy > 0
    has_chromoanasynthesis <- !is.null(results$chromoanasynthesis) &&
                          results$chromoanasynthesis$likely_chromoanasynthesis > 0

    # Create detailed classification
    mechanisms <- c()
    if (has_chromothripsis) mechanisms <- c(mechanisms, "chromothripsis")
    if (has_chromoplexy) mechanisms <- c(mechanisms, "chromoplexy")
    if (has_chromoanasynthesis) mechanisms <- c(mechanisms, "chromoanasynthesis")

    if (length(mechanisms) == 0) {
        summary$overall_classification <- "No chromoanagenesis detected"
    } else if (length(mechanisms) == 1) {
        summary$overall_classification <- paste(tools::toTitleCase(mechanisms[1]), "only")
    } else {
        summary$overall_classification <- paste("Multiple mechanisms:",
                                               paste(mechanisms, collapse = ", "))
    }

    return(as.data.frame(summary, stringsAsFactors = FALSE))
}


#' Print method for chromoanagenesis results
#'
#' @param x Chromoanagenesis result object
#' @param ... Additional arguments
#' @export
print.chromoanagenesis <- function(x, ...) {
    cat("\n")
    cat(rep("=", 70), "\n", sep = "")
    cat("         CHROMOANAGENESIS ANALYSIS SUMMARY\n")
    cat(rep("=", 70), "\n\n", sep = "")

    cat("Overall Classification:", x$integrated_summary$overall_classification, "\n\n")

    # Chromothripsis results
    if (!is.null(x$chromothripsis)) {
        cat("CHROMOTHRIPSIS:\n")
        cat(sprintf("  - High confidence: %d\n", x$chromothripsis$n_high_confidence))
        cat(sprintf("  - Low confidence:  %d\n", x$chromothripsis$n_low_confidence))
        cat(sprintf("  - Chromosomes:     %s\n",
                   x$integrated_summary$chromothripsis_chromosomes))
        cat("\n")
    }

    # Chromoplexy results
    if (!is.null(x$chromoplexy)) {
        cat("CHROMOPLEXY:\n")
        cat(sprintf("  - Likely events:   %d\n", x$chromoplexy$likely_chromoplexy))
        cat(sprintf("  - Possible events: %d\n", x$chromoplexy$possible_chromoplexy))
        cat(sprintf("  - Total chains:    %d\n", x$chromoplexy$total_chains))
        if ("chromoplexy_collapsed_events" %in% colnames(x$integrated_summary)) {
            cat(sprintf("  - Collapsed events: %d\n", x$integrated_summary$chromoplexy_collapsed_events))
        }
        cat(sprintf("  - Chromosomes:     %s\n",
                   x$integrated_summary$chromoplexy_chromosomes))
        cat("\n")
    }

    # Chromoanasynthesis results
    if (!is.null(x$chromoanasynthesis)) {
        cat("CHROMOANASYNTHESIS:\n")
        cat(sprintf("  - Likely events:   %d\n", x$chromoanasynthesis$likely_chromoanasynthesis))
        cat(sprintf("  - Possible events: %d\n", x$chromoanasynthesis$possible_chromoanasynthesis))
        cat(sprintf("  - Total regions:   %d\n", x$chromoanasynthesis$total_regions))
        cat(sprintf("  - Chromosomes:     %s\n",
                   x$integrated_summary$chromoanasynthesis_chromosomes))
        cat("\n")
    }

    # Germline mode QC
    if (isTRUE(x$germline_mode) && !is.null(x$germline_qc)) {
        n_flagged <- length(x$germline_qc$flagged_sv_ids)
        n_clusters <- if (!is.null(x$germline_qc$clusters)) nrow(x$germline_qc$clusters) else 0
        cat("GERMLINE MODE:\n")
        cat(sprintf("  - Locally clustered breakpoints removed: %d (at %d loci)\n", n_flagged, n_clusters))
        cat("\n")
    }

    # Data quality
    if (!is.null(x$quality_check) && x$quality_check$has_issues) {
        cat("DATA QUALITY WARNINGS:\n")
        for (w in x$quality_check$warnings) {
            cat(sprintf("  - %s\n", w))
        }
        cat("\n")
    }

    cat(rep("=", 70), "\n", sep = "")
    cat("\n")

    invisible(x)
}


#' Summary method for chromoanagenesis results
#'
#' @param object Chromoanagenesis result object
#' @param ... Additional arguments
#' @method summary chromoanagenesis
#' @export
summary.chromoanagenesis <- function(object, ...) {

    cat("\nIntegrated Summary Table:\n")
    print(object$integrated_summary)

    cat("\n")

    if (!is.null(object$chromothripsis)) {
        cat("Chromothripsis Details:\n")
        print(object$chromothripsis$classification[, c("chrom", "classification",
                                                       "confidence_score",
                                                       "clusterSize")])
        cat("\n")
    }

    if (!is.null(object$chromoplexy) && object$chromoplexy$total_chains > 0) {
        cat("Chromoplexy Details:\n")
        print(object$chromoplexy$summary[, c("chain_id", "n_chromosomes",
                                            "n_translocations", "classification")])
        cat("\n")
        if (!is.null(object$chromoplexy$collapsed_events) &&
            nrow(object$chromoplexy$collapsed_events$event_summary) > 0) {
            cat("Collapsed Chromoplexy Events:\n")
            show_cols <- intersect(c(
                "collapsed_event_id", "event_confidence", "event_qc_score",
                "n_chains", "representative_chain_id", "n_unique_svs",
                "n_breakpoints", "n_chromosomes", "driver_genes"
            ), colnames(object$chromoplexy$collapsed_events$event_summary))
            print(object$chromoplexy$collapsed_events$event_summary[, show_cols, drop = FALSE])
            cat("\n")
        }
    }

    if (!is.null(object$chromoanasynthesis) && object$chromoanasynthesis$total_regions > 0) {
        cat("Chromoanasynthesis Details:\n")
        # Identify available columns to show
        sum_cols <- colnames(object$chromoanasynthesis$summary)
        show_cols <- intersect(c("region_id", "chrom", "start", "end", "classification", "combined_score"), sum_cols)
        print(object$chromoanasynthesis$summary[, show_cols])
        cat("\n")
    }

    invisible(object)
}

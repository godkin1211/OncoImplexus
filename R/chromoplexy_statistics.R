################################################################################
# Statistical Significance Testing for Chromoplexy
# Based on ChainFinder methodology (Baca et al. 2013)
################################################################################

#' Calculate statistical significance for a chromoplexy chain
#'
#' Nearest-neighbour proximity test in the spirit of ChainFinder (Baca et al.
#' 2013). A chain alternates translocation edges (the SVs themselves) with
#' links between breakpoints on the same chromosome; only the links are
#' evidence that the translocations belong together. For a link of length
#' \eqn{d}, the null probability that some breakpoint of a sample with
#' breakpoint density \eqn{\rho} (all interchromosomal breakpoints, uniform
#' over the genome) falls within \eqn{d} on either side is
#' \eqn{1 - e^{-2 d \rho}}.
#'
#' Because the chain search examines the neighbourhood of every breakpoint,
#' each link is Benjamini-Hochberg adjusted within the family of
#' nearest-neighbour p-values of all interchromosomal breakpoints in the
#' sample (see \code{sample_nn_pvalues}), not within this chain's few links.
#' A chain is significant only if every link is (the weakest link decides):
#' one tight pair, such as the two junctions of a balanced translocation,
#' cannot carry a chain whose other links are no closer than chance.
#'
#' @param chain Chain object
#' @param inter_chr_SVs All inter-chromosomal SVs
#' @param genome_size Total genome size
#' @param fdr_threshold FDR threshold for significance
#' @return List with \code{pvalue} (Fisher combination of the link p-values,
#'   descriptive), \code{fdr} (the largest adjusted link p-value),
#'   \code{is_significant}, per-link raw and adjusted p-values, the mean link
#'   distance and the breakpoint density \code{mu} (per Mb).
#' @keywords internal
calculate_chain_significance <- function(chain,
                                            inter_chr_SVs,
                                            genome_size,
                                            fdr_threshold = 0.01) {

    n_breakpoints <- 2 * nrow(inter_chr_SVs)
    mu <- n_breakpoints / (genome_size / 1e6)  # breakpoints per Mb

    not_significant <- list(pvalue = 1.0, fdr = 1.0, is_significant = FALSE,
                            pvalues_per_edge = numeric(0),
                            adjusted_pvalues = numeric(0),
                            mean_distance = NA_real_, mu = mu)
    if (length(chain$nodes) < 2 || n_breakpoints == 0) return(not_significant)

    parts <- strsplit(chain$nodes, ":", fixed = TRUE)
    chrom <- vapply(parts, `[`, character(1), 1)
    pos <- as.numeric(vapply(parts, `[`, character(1), 2))
    n <- length(chain$nodes)
    same_chrom <- chrom[-n] == chrom[-1]
    if (!any(same_chrom)) return(not_significant)

    distances <- abs(pos[-1] - pos[-n])[same_chrom]
    pvalues <- vapply(distances, calculate_adjacency_pvalue, numeric(1),
                      mu = mu, genome_size = genome_size)
    adjusted <- bh_adjust_in_family(pvalues, sample_nn_pvalues(inter_chr_SVs, mu))
    weakest <- max(adjusted)

    fisher_stat <- -2 * sum(log(pvalues))
    chain_pvalue <- pchisq(fisher_stat, 2 * length(pvalues), lower.tail = FALSE)

    list(
        pvalue = chain_pvalue,
        fdr = weakest,
        is_significant = weakest < fdr_threshold,
        pvalues_per_edge = pvalues,
        adjusted_pvalues = adjusted,
        mean_distance = mean(distances),
        mu = mu
    )
}


.nn_pvalue_cache <- new.env(parent = emptyenv())

#' Nearest-neighbour p-values of all interchromosomal breakpoints
#'
#' For each breakpoint, the p-value (as in
#' \code{calculate_adjacency_pvalue}) of the distance to the nearest other
#' breakpoint on the same chromosome; 1 for a breakpoint alone on its
#' chromosome. This is the multiple-testing family for chain links. Sorted
#' ascending. The last result is cached, since every chain of a sample is
#' evaluated against the same SV table.
#'
#' @keywords internal
sample_nn_pvalues <- function(inter_chr_SVs, mu) {
    if (identical(.nn_pvalue_cache$key, list(inter_chr_SVs, mu))) {
        return(.nn_pvalue_cache$value)
    }
    bp <- data.frame(chrom = c(as.character(inter_chr_SVs$chrom1), as.character(inter_chr_SVs$chrom2)),
                     pos = c(inter_chr_SVs$pos1, inter_chr_SVs$pos2))
    nn <- unlist(lapply(split(bp$pos, bp$chrom), function(p) {
        if (length(p) < 2) return(Inf)
        p <- sort(p)
        gaps <- diff(p)
        pmin(c(Inf, gaps), c(gaps, Inf))
    }), use.names = FALSE)
    value <- sort(ifelse(is.finite(nn),
                         vapply(nn, calculate_adjacency_pvalue, numeric(1), mu = mu, genome_size = NA),
                         1))
    .nn_pvalue_cache$key <- list(inter_chr_SVs, mu)
    .nn_pvalue_cache$value <- value
    value
}


#' Benjamini-Hochberg adjustment of p-values within a larger family
#'
#' The BH-adjusted value each element of \code{p} would receive if it were
#' added to \code{family} (sorted ascending): with \eqn{N} tests in all and
#' \eqn{p} at rank \eqn{r}, \eqn{\min_{k \ge r} p_{(k)} N / k}.
#'
#' @keywords internal
bh_adjust_in_family <- function(p, family) {
    N <- length(family) + 1
    # Suffix minima of the family's own BH terms once p is inserted ahead of
    # them: family element j then sits at rank j + 1.
    fam_terms <- family * N / (seq_along(family) + 1)
    suffix_min <- rev(cummin(rev(c(fam_terms, Inf))))
    vapply(p, function(x) {
        r <- sum(family < x) + 1  # rank of x after insertion
        min(1, x * N / r, suffix_min[r])
    }, numeric(1))
}


#' Calculate p-value for breakpoint adjacency
#'
#' Probability that, among breakpoints scattered uniformly at density
#' \code{mu} per Mb, at least one falls within \code{distance} of a given
#' breakpoint on either side.
#'
#' @param distance Observed distance between breakpoints
#' @param mu Breakpoint density per Mb
#' @param genome_size Genome size (unused; kept for compatibility)
#' @return P-value
#' @keywords internal
calculate_adjacency_pvalue <- function(distance, mu, genome_size) {

    # Poisson process: P(at least one breakpoint in a 2 * distance window)
    window_size_mb <- 2 * distance / 1e6
    lambda <- mu * window_size_mb

    # Probability of observing another breakpoint within this distance
    # (this is the null model - independent breakpoints)
    pval <- 1 - exp(-lambda)

    # Ensure pval is in valid range
    pval <- max(pval, 1e-10)  # Avoid exactly 0
    pval <- min(pval, 1.0)

    return(pval)
}


#' Get genome size for reference genome
#'
#' @param genome Genome build ("hg19" or "hg38")
#' @return Total genome size in bp
#' @keywords internal
get_genome_size <- function(genome = "hg19") {

    if (genome == "hg38") {
        # hg38 genome size (excluding patches and alts)
        return(3088269832)
    } else {
        # hg19 genome size
        return(3137161264)
    }
}

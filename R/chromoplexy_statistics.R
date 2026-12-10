################################################################################
# Statistical Significance Testing for Chromoplexy
# Based on ChainFinder methodology (Baca et al. 2013)
################################################################################

#' Calculate statistical significance for a chromoplexy chain
#'
#' Implements nearest-neighbor testing similar to ChainFinder.
#' Tests whether breakpoints in the chain are closer than expected by chance.
#'
#' @param chain Chain object
#' @param inter_chr_SVs All inter-chromosomal SVs
#' @param genome_size Total genome size
#' @param fdr_threshold FDR threshold for significance
#' @return List with p-values and significance assessment
#' @keywords internal
calculate_chain_significance <- function(chain,
                                            inter_chr_SVs,
                                            genome_size,
                                            fdr_threshold = 0.01) {

    # Calculate local rearrangement rate (mu)
    mu <- estimate_local_rearrangement_rate( # Updated call
        chromosomes = chain$chromosomes,
        total_SVs = nrow(inter_chr_SVs),
        genome_size = genome_size
    )

    # Calculate p-values for each consecutive pair of breakpoints
    pvalues <- c()
    distances <- c()

    if (length(chain$nodes) < 2) {
        return(list(
            pvalue = 1.0,
            fdr = 1.0,
            is_significant = FALSE,
            mean_distance = NA,
            mu = mu
        ))
    }

    for (i in 1:(length(chain$nodes) - 1)) {
        node1 <- chain$nodes[i]
        node2 <- chain$nodes[i + 1]

        # Calculate genomic distance between consecutive breakpoints
        dist <- calculate_genomic_distance(node1, node2, genome_size) # Updated call
        distances <- c(distances, dist)

        # Calculate p-value for this pair
        pval <- calculate_adjacency_pvalue( # Updated call
            distance = dist,
            mu = mu,
            genome_size = genome_size
        )

        pvalues <- c(pvalues, pval)
    }

    # Apply FDR correction (Benjamini-Hochberg)
    if (length(pvalues) > 0) {
        adjusted_pvalues <- p.adjust(pvalues, method = "BH")
        min_fdr <- min(adjusted_pvalues)

        # Combine p-values using Fisher's method
        if (all(!is.na(pvalues)) && all(pvalues > 0)) {
            fisher_stat <- -2 * sum(log(pvalues))
            df <- 2 * length(pvalues)
            chain_pvalue <- pchisq(fisher_stat, df, lower.tail = FALSE)
        } else {
            chain_pvalue <- 1.0
        }
    } else {
        chain_pvalue <- 1.0
        min_fdr <- 1.0
    }

    # Determine significance
    is_significant <- (chain_pvalue < fdr_threshold) && (min_fdr < fdr_threshold)

    return(list(
        pvalue = chain_pvalue,
        fdr = min_fdr,
        is_significant = is_significant,
        pvalues_per_edge = pvalues,
        adjusted_pvalues = if (exists("adjusted_pvalues")) adjusted_pvalues else NULL,
        mean_distance = mean(distances, na.rm = TRUE),
        mu = mu
    ))
}


#' Estimate local rearrangement rate
#'
#' Calculates the expected rate of rearrangements per megabase
#' for the chromosomes involved in the chain.
#'
#' @param chromosomes Chromosomes in chain
#' @param total_SVs Total number of SVs in sample
#' @param genome_size Genome size
#' @return Local rearrangement rate (mu)
#' @keywords internal
estimate_local_rearrangement_rate <- function(chromosomes,
                                                 total_SVs,
                                                 genome_size) {

    # Simple estimate: total SVs / genome size (in Mb)
    # This is a conservative baseline rate

    genome_size_mb <- genome_size / 1e6
    mu <- total_SVs / genome_size_mb

    # Could be refined to use chromosome-specific rates
    # or local window-based rates for better accuracy

    return(mu)
}


#' Calculate genomic distance between two breakpoints
#'
#' For inter-chromosomal breakpoints, uses a normalized distance metric.
#'
#' @param node1 First node (format: "chrom:pos")
#' @param node2 Second node
#' @param genome_size Total genome size
#' @return Genomic distance
#' @keywords internal
calculate_genomic_distance <- function(node1, node2, genome_size) {

    # Parse nodes
    parts1 <- strsplit(node1, ":")[[1]]
    chrom1 <- parts1[1]
    pos1 <- as.numeric(parts1[2])

    parts2 <- strsplit(node2, ":")[[1]]
    chrom2 <- parts2[1]
    pos2 <- as.numeric(parts2[2])

    if (chrom1 == chrom2) {
        # Same chromosome: direct distance
        distance <- abs(pos2 - pos1)
    } else {
        # Different chromosomes: use normalized inter-chromosomal distance
        # This is a simplified metric; could use more sophisticated 3D genome models
        distance <- genome_size / 10  # Arbitrary but reasonable default
    }

    return(distance)
}


#' Calculate p-value for breakpoint adjacency
#'
#' Calculates the probability that two independent breakpoints would occur
#' within the observed distance by chance.
#'
#' @param distance Observed distance between breakpoints
#' @param mu Local rearrangement rate
#' @param genome_size Genome size
#' @return P-value
#' @keywords internal
calculate_adjacency_pvalue <- function(distance, mu, genome_size) {

    # Model: Poisson process for breakpoint occurrence
    # P(at least one breakpoint in window) = 1 - exp(-lambda)
    # where lambda = mu * window_size (in Mb)

    window_size_mb <- distance / 1e6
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

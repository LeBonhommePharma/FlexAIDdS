// ga_diversity.h — GA population diversity monitoring and entropy collapse mitigation
//
// Tracks Shannon entropy of allele frequency distributions across all gene
// dimensions. When population diversity drops below a critical threshold
// (entropy collapse), triggers catastrophic mutations to re-diversify.
//
// Integration: called from gaboom.cpp after the entropy convergence check.
//
// Copyright 2024-2026 Louis-Philippe Morency / NRGlab, Universite de Montreal
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <vector>
#include <cmath>
#include <algorithm>
#include <random>

// Requires gaboom.h to be included first (for chromosome, genlim types)
#include "gaboom.h"
#include "flexaid_exception.h"

namespace ga_diversity {

struct DiversityMetrics {
    double allele_entropy;     // mean normalized allele entropy (dimensionless)
    double min_gene_entropy;   // minimum normalized allele entropy
    bool   collapse_detected;  // true if allele_entropy < threshold
    double max_gene_entropy;   // maximum normalized allele entropy
};

// Compute the Shannon entropy of allele frequency distributions across all
// gene dimensions. For each gene, allele values are binned into n_bins
// and the Shannon entropy is computed from the resulting histogram.
//
// Returns a DiversityMetrics struct with the mean entropy, minimum per-gene
// entropy, and whether collapse was detected (entropy below threshold).
inline DiversityMetrics compute_diversity(
    const chromosome* pop,
    int num_chrom,
    int num_genes,
    const genlim* gene_lim,
    double collapse_threshold,
    int n_bins = 20)
{
    DiversityMetrics result = { 0.0, 1e30, false, 0.0 };
    if (num_chrom <= 0 || num_genes <= 0 || n_bins < 2) {
        result.collapse_detected = true;
        return result;
    }

    double total_entropy = 0.0;
    double max_possible = std::log(static_cast<double>(n_bins)); // max entropy

    std::vector<int> counts(n_bins);
    for (int g = 0; g < num_genes; ++g) {
        double gmin = gene_lim[g].min;
        double gmax = gene_lim[g].max;
        double range = gmax - gmin;
        if (range <= 0.0) range = 1.0; // degenerate gene

        // Bin the allele values
        std::fill(counts.begin(), counts.end(), 0);
        for (int c = 0; c < num_chrom; ++c) {
            double val = pop[c].genes[g].to_ic;
            const double position = (val - gmin) / range;
            if (!std::isfinite(position))
                return {1.0, 1.0, false, 1.0};
            const int bin = position <= 0 ? 0 : position >= 1 ? n_bins - 1
                : static_cast<int>(position * n_bins);
            counts[bin]++;
        }

        // Compute Shannon entropy for this gene
        double H = 0.0;
        double n = static_cast<double>(num_chrom);
        for (int b = 0; b < n_bins; ++b) {
            if (counts[b] > 0) {
                double p = static_cast<double>(counts[b]) / n;
                H -= p * std::log(p);
            }
        }

        // Normalize to [0, 1]
        double H_norm = (max_possible > 0.0) ? H / max_possible : 0.0;
        total_entropy += H_norm;
        result.max_gene_entropy = std::max(result.max_gene_entropy, H_norm);
        if (H_norm < result.min_gene_entropy)
            result.min_gene_entropy = H_norm;
    }

    result.allele_entropy = total_entropy / static_cast<double>(num_genes);
    result.collapse_detected = (result.allele_entropy < collapse_threshold);
    return result;
}

// The population is sorted best first. Count the affected tail once and
// clamp before narrowing, including out-of-range configuration values.
inline int rescue_count(int count, double fraction) {
    if (count <= 0 || !(fraction > 0)) return 0;
    return fraction >= 1 ? count : static_cast<int>(std::ceil(fraction * count));
}

// Sample legal IC bins and encode their centers on the same positive 31-bit
// grid as genetoic(). The upper endpoint is exclusive for periodic genes.
// genlim::nbin can be fractional, so also respect the physical IC bounds.
inline void catastrophic_mutation(chromosome* pop, int num_chrom, int num_genes,
                                  const genlim* limits, double fraction, std::mt19937& rng)
{
    const int start = num_chrom - rescue_count(num_chrom, fraction);
    constexpr double domain = static_cast<double>(MAX_RANDOM_VALUE) + 1;
    for (int c = start; c < num_chrom; ++c) {
        for (int g = 0; g < num_genes; ++g) {
            const auto& lim = limits[g];
            auto& locus = pop[c].genes[g];
            if (lim.min == lim.max && std::isfinite(lim.min)) {
                locus = {0, lim.min};
                continue;
            }
            if (!(lim.min < lim.max && lim.del > 0 && lim.bin > 0 &&
                  std::isfinite(lim.max - lim.min) && std::isfinite(lim.del) &&
                  std::isfinite(lim.bin) && lim.nbin >= 1 && lim.nbin <= domain))
                throw FlexAIDException("Invalid rescue gene limits", 2);
            int last = static_cast<int>(std::min(
                std::floor((lim.max - lim.min) / lim.del), std::ceil(lim.nbin) - 1));
            if (lim.min + last * lim.del > lim.max) --last;
            const int bin = std::uniform_int_distribution<int>(0, last)(rng);
            const double center = (bin + 0.5) * lim.bin;
            const auto code = static_cast<int32_t>(std::min(domain - 1, center * domain));
            // For very narrow or inconsistent bins never silently encode a
            // different phenotype from the one that will be evaluated.
            if (bin > 0 && code / domain <= bin * lim.bin)
                throw FlexAIDException("Unrepresentable rescue gene bin", 2);
            locus = {code, lim.min + bin * lim.del};
        }
        pop[c].status = 'r';
    }
}

// Replay only. This preserves both the old continuous draws and stale integer
// genes until the gated search change has passed the accuracy and parity gates.
inline void legacy_catastrophic_mutation(chromosome* pop, int num_chrom, int num_genes,
                                         const genlim* limits, double fraction, std::mt19937& rng)
{
    const int start = num_chrom - rescue_count(num_chrom, fraction);
    for (int c = start; c < num_chrom; ++c) {
        for (int g = 0; g < num_genes; ++g) {
            std::uniform_real_distribution<double> dist(limits[g].min, limits[g].max);
            pop[c].genes[g].to_ic = dist(rng);
        }
        pop[c].status = 'r';
    }
}

} // namespace ga_diversity

// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "gaboom.h"
#include "flexaid_exception.h"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <type_traits>

namespace flexaids {

// The producer and the allocation must agree about the number of live slots.
inline int offspring_count(const GB_Global& ga, const char* model) {
    const int population = ga.num_chrom;
    if (population <= 0) throw FlexAIDException("Invalid GA population", 2);
    const int available = std::numeric_limits<int>::max() - population;
    if (std::strcmp(model, "STEADY") == 0) {
        if (ga.ssnum < 0 || ga.ssnum > population || ga.ssnum > available)
            throw FlexAIDException("Invalid STEADY replacement count", 2);
        return ga.ssnum;
    }
    if (std::strcmp(model, "BOOM") == 0) {
        const double requested = ga.pbfrac * population;
        if (!std::isfinite(requested) || requested < 0.0 || requested > available)
            throw FlexAIDException("Invalid BOOM population expansion", 2);
        return static_cast<int>(requested);
    }
    return 0;
}

// GA, CMA-ES and regional docking all pass raw buffers to the same consumers.
// Each buffer owns one slab. Sorting may permute every genes pointer without
// changing ownership, and cleanup never needs the final survivor count.
struct GaChromosomeStorage {
    chromosome* population = nullptr;
    chromosome* snapshots = nullptr;
    genlim* limits = nullptr;

    GaChromosomeStorage() = default;
    GaChromosomeStorage(const GaChromosomeStorage&) = delete;
    GaChromosomeStorage& operator=(const GaChromosomeStorage&) = delete;
    ~GaChromosomeStorage() {
        std::free(snapshots);
        std::free(population);
        std::free(limits);
    }

    static int saved_per_generation(int population_size) {
        return static_cast<int>(population_size * SAVE_CHROM_FRACTION);
    }

    // The sort, deduplication and downstream consumers use signed int indices.
    // A population below 20 legitimately saves zero records.
    static int snapshot_capacity(int population_size, int generations) {
        if (population_size <= 0 || generations <= 0) return -1;
        const int saved = saved_per_generation(population_size);
        if (saved > std::numeric_limits<int>::max() / generations) return -1;
        return saved * generations;
    }

    static chromosome* allocate(int count, int gene_count) {
        static_assert(std::is_trivially_copyable_v<chromosome>);
        static_assert(std::is_trivially_copyable_v<gene>);
        static_assert(alignof(chromosome) >= alignof(gene));
        if (count <= 0 || gene_count <= 0) return nullptr;
        const auto width = static_cast<std::size_t>(gene_count);
        if (width > (SIZE_MAX - sizeof(chromosome)) / sizeof(gene)) return nullptr;
        const auto bytes = sizeof(chromosome) + width * sizeof(gene);
        if (static_cast<std::size_t>(count) > SIZE_MAX / bytes) return nullptr;
        auto* records = static_cast<chromosome*>(std::calloc(count, bytes));
        if (!records) return nullptr;
        auto* genes = reinterpret_cast<gene*>(records + count);
        for (int i = 0; i < count; ++i) {
            records[i].genes = genes + static_cast<std::size_t>(i) * width;
            records[i].status = ' ';
        }
        return records;
    }
};

} // namespace flexaids

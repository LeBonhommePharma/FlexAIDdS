// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "gaboom.h"
#include "flexaid_exception.h"
#include "new_search_arch.h"
#include <string>
#include <unordered_set>
#include <vector>

namespace flexaids {

// A digest alone cannot distinguish collisions. Match every decoded bin in
// the opt-in phenotype arm, including initialization and seeds. The classic
// arm retains its rounded signatures for fixed-seed replay.
class GaPhenotypeHistory {
    using Key = std::vector<int>;
    struct Hash {
        std::size_t operator()(const Key& key) const {
            std::size_t h = 0;
            for (int bin : key)
                h ^= std::hash<int>{}(bin) + 0x9e3779b9 + (h << 6) + (h >> 2);
            return h;
        }
    };
    std::unordered_set<Key, Hash> seen_;
public:
    bool insert(const gene* genes, int count, const genlim* limits) {
        Key key;
        key.reserve(count);
        for (int i = 0; i < count; ++i) {
            const auto& lim = limits[i];
            key.push_back(new_search::phenotype_bin_index(
                genes[i].to_ic, lim.min, lim.max, lim.nbin));
        }
        return seen_.insert(std::move(key)).second;
    }
    void clear() { seen_.clear(); }
};

// Count consecutive failed proposals for one slot. A long successful run
// never spends this budget. Exhaustion must not silently relax uniqueness.
class GaUniqueProposals {
    std::unordered_map<size_t, int>& legacy_;
    GaPhenotypeHistory* exact_;
    const genlim* limits_;
    const GB_Global& ga_;
    unsigned rejected_ = 0;
public:
    static constexpr unsigned max_rejections = 10000;
    GaUniqueProposals(std::unordered_map<size_t, int>& legacy, GaPhenotypeHistory* exact,
                      const genlim* limits, const GB_Global& ga)
        : legacy_(legacy), exact_(exact), limits_(limits), ga_(ga) {}

    bool accept(const gene* genes, int slot, const char* phase, bool seed = false) {
        const bool fresh = ga_.duplicates || (exact_
            ? exact_->insert(genes, ga_.num_genes, limits_)
            : legacy_.emplace(hash_genes(genes, ga_.num_genes), 1).second);
        if (fresh || seed) {
            rejected_ = 0;
            return true;
        }
        if (++rejected_ == max_rejections)
            throw FlexAIDException(std::string("GA uniqueness stalled during ") + phase +
                " at slot " + std::to_string(slot) + " after " +
                std::to_string(rejected_) + " rejected proposals", 2);
        return false;
    }
};

} // namespace flexaids

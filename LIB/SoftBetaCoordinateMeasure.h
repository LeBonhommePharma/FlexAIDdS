// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "EnvFlags.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace flexaids::soft_beta {

inline bool coordinate_measure_enabled() {
    // The historical ACF replay override takes precedence over a new arm.
    return flexaids::env_bool("FLEXAIDDS_SOFTBETA_COORDS") &&
           !flexaids::env_bool("FLEXAIDDS_ELECT_LEGACY_ACF");
}

// Identifier within a single mode of a single ligand. Use the fixed receptor
// frame, the engine's atom order and the PDB coordinate grid (0.001 A).
// No rigid fitting, atom reassignment or symmetry correction is implied.
// Distinct cells with identical CF count separately. Repeated observations
// of a cell contribute its minimum finite CF, independently of input order.
class CoordinateMeasure {
    using Key = std::vector<std::int64_t>;
    std::map<Key, double> scores_;
    Key head_;
    double head_score_ = 0;

    static Key key(int model, const float* xyz, std::size_t size) {
        if (!xyz || !size || size % 3 != 0)
            throw std::invalid_argument("Soft-beta requires complete Cartesian coordinates");
        Key result;
        result.reserve(size + 1);
        result.push_back(model);
        for (std::size_t i = 0; i < size; ++i) {
            const double scaled = static_cast<double>(xyz[i]) * 1000;
            if (!std::isfinite(scaled) ||
                std::abs(scaled) >= static_cast<double>(std::numeric_limits<std::int64_t>::max()))
                throw std::invalid_argument("Invalid soft-beta coordinate");
            result.push_back(std::llround(scaled));
        }
        return result;
    }

public:
    // Sidecars preserve the re-evaluated emitted head as the first record.
    // Do not reintroduce a stale stored CF for its coordinates.
    void set_emitted_head(int model, const float* xyz, std::size_t size, double cf) {
        if (!std::isfinite(cf)) throw std::invalid_argument("Invalid soft-beta head score");
        head_ = key(model, xyz, size);
        head_score_ = cf;
        scores_.erase(head_);
    }

    void add(int model, const float* xyz, std::size_t size, double cf) {
        if (!std::isfinite(cf)) return;
        auto id = key(model, xyz, size);
        if (id == head_) return;
        auto [it, inserted] = scores_.try_emplace(std::move(id), cf);
        if (!inserted) it->second = std::min(it->second, cf);
    }

    std::vector<double> energies() const {
        std::vector<double> result;
        result.reserve(scores_.size() + 1);
        if (!head_.empty()) result.push_back(head_score_);
        for (const auto& entry : scores_) result.push_back(entry.second);
        // Same reduction order under a common atom relabeling.
        std::sort(result.begin() + (head_.empty() ? 0 : 1), result.end());
        return result;
    }
};

}  // namespace flexaids::soft_beta

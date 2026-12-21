// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <cstddef>

namespace flexaids::density_peak {

// Matrix rows are stored only above the diagonal. The chromosome order
// changes during clustering, so callers cannot assume the first index is lower.
inline std::size_t pair_index(std::size_t i, std::size_t j, std::size_t count) {
    if (j < i) std::swap(i, j);
    return i * (2 * count - i - 1) / 2 + j - i - 1;
}

inline float cutoff_from_sorted(const float* distances, std::size_t count) {
    if (count == 0) return 0;
    std::size_t low = count / 100;
    std::size_t high = count / 50;
    for (;;) {
        const float cutoff = (distances[low] + distances[high]) * 0.5f;
        if (!(cutoff < 1.0f) || high == count - 1) return cutoff;
        // Preserve the original integer 1.5x expansion, except where it
        // stalls at 0 or 1 or would advance past the last available pair.
        low += low / 2;
        high = std::min(count - 1, high + std::max<std::size_t>(1, high / 2));
    }
}

}  // namespace flexaids::density_peak

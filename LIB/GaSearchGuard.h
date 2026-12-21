// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "ShannonThermoStack/ShannonThermoStack.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <limits>
#include <vector>

namespace flexaids {

// All values describe the sampled CF proxy. Even a terminal histogram is not
// a Boltzmann ensemble or an estimate of binding free energy.
class GaSearchGuard {
public:
    struct Sample {
        double best = 0, worst = 0, q10 = 0, q90 = 0, iqr = 0;
        double adaptive_h = 0, fixed_h = 0;
        int occupied_bins = 0;
        bool valid = false;
        double span() const { return worst - best; }
        double robust_span() const { return q90 - q10; }
    };

    GaSearchGuard(std::vector<double> initial, int window, double tolerance)
        : reference_(support(initial)), window_(std::max(2, window)),
          tolerance_(tolerance) {}

    // Every check must show low H, contracted support and per-gene collapse.
    // A failed check or an intervention breaks the trajectory. The reference
    // stays fixed at gen 0 so dilation cannot vanish under adaptive rebinning.
    bool observe(std::vector<double> values, double max_gene_h, double gene_threshold) {
        last_ = support(values);
        if (!last_.valid || !reference_.valid) {
            reset_history();
            return false;
        }
        last_.adaptive_h = shannon_thermo::compute_shannon_entropy(values);
        fixed_histogram(values);
        if (!(max_gene_h >= 0 && max_gene_h < gene_threshold) ||
            !(last_.adaptive_h <= shannon_thermo::kHSC_soft_nats) ||
            !(last_.fixed_h <= shannon_thermo::kHSC_soft_nats) ||
            !contracted(last_.iqr, reference_.iqr) ||
            !contracted(last_.robust_span(), reference_.robust_span()) ||
            last_.span() > reference_.span()) {
            reset_history();
            return false;
        }

        history_.push_back(last_);
        if (history_.size() > window_) history_.pop_front();
        if (history_.size() < window_) return false;
        const auto& first = history_.front();
        if (last_.iqr > first.iqr || last_.robust_span() > first.robust_span() ||
            last_.span() > first.span()) return false;

        // Compare extrema across the complete window, never just its endpoints.
        return stable(&Sample::adaptive_h, 1.0) && stable(&Sample::fixed_h, 1.0) &&
               stable(&Sample::iqr, reference_.iqr) &&
               stable(&Sample::best, reference_.robust_span()) &&
               stable(&Sample::worst, reference_.robust_span()) &&
               stable(&Sample::q10, reference_.robust_span()) &&
               stable(&Sample::q90, reference_.robust_span());
    }

    void reset_history() { history_.clear(); }
    const Sample& last() const { return last_; }
    const Sample& reference() const { return reference_; }

private:
    Sample reference_, last_;
    std::size_t window_;
    double tolerance_;
    std::deque<Sample> history_;

    static bool contracted(double width, double initial) {
        return width == 0.0 || width < initial;
    }

    static Sample support(std::vector<double>& values) {
        if (values.empty() || !std::all_of(values.begin(), values.end(),
                [](double x) { return std::isfinite(x); })) return {};
        std::sort(values.begin(), values.end());
        if (!std::isfinite(values.back() - values.front())) return {};
        auto quantile = [&](double p) {
            return values[static_cast<std::size_t>(p * (values.size() - 1))];
        };
        Sample sample;
        sample.best = values.front();
        sample.worst = values.back();
        sample.q10 = quantile(0.10);
        sample.q90 = quantile(0.90);
        sample.iqr = quantile(0.75) - quantile(0.25);
        sample.valid = true;
        return sample;
    }

    void fixed_histogram(const std::vector<double>& values) {
        // Two explicit overflow bins preserve shifts outside the initial grid.
        constexpr int bins = shannon_thermo::DEFAULT_HIST_BINS;
        std::array<std::size_t, bins + 2> counts{};
        for (double x : values) {
            int bin = 1;
            if (x < reference_.best) bin = 0;
            else if (x > reference_.worst) bin = bins + 1;
            else if (reference_.span() > 0) {
                const double u = (x - reference_.best) / reference_.span();
                bin = 1 + std::min(bins - 1, static_cast<int>(u * bins));
            }
            ++counts[bin];
        }
        for (auto count : counts) {
            if (!count) continue;
            ++last_.occupied_bins;
            const double probability = static_cast<double>(count) / values.size();
            last_.fixed_h -= probability * std::log(probability);
        }
    }

    bool stable(double Sample::*field, double scale) const {
        const auto [lo, hi] = std::minmax_element(history_.begin(), history_.end(),
            [field](const Sample& a, const Sample& b) { return a.*field < b.*field; });
        return (*hi).*field - (*lo).*field <= tolerance_ * scale;
    }
};

} // namespace flexaids

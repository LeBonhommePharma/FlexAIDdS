// MultiSiteGPF.cpp — Multi-site grand canonical partition function
//
// Copyright 2026 Le Bonhomme Pharma
// SPDX-License-Identifier: Apache-2.0

#include "MultiSiteGPF.h"

#include <cmath>
#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace target {

MultiSiteGPF::MultiSiteGPF(double temperature_K)
    : T_(temperature_K)
{
    if (!std::isfinite(temperature_K) || temperature_K <= 0.0)
        throw std::invalid_argument("MultiSiteGPF: temperature must be finite and > 0");
}

// ── Site management ────────────────────────────────────────────────────

int MultiSiteGPF::add_site(const std::string& site_name)
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    if (site_name_to_idx_.count(site_name))
        throw std::invalid_argument("Site '" + site_name + "' already registered");

    int idx = static_cast<int>(sites_.size());
    sites_.push_back(std::make_unique<GrandPartitionFunction>(T_));
    site_name_to_idx_[site_name] = idx;

    // Extend coupling matrix (N×N → (N+1)×(N+1))
    for (auto& row : coupling_) {
        row.push_back(1.0);  // default: independent
    }
    coupling_.push_back(std::vector<double>(idx + 1, 1.0));
    coupling_[idx][idx] = 1.0;  // self-coupling = 1

    return idx;
}

int MultiSiteGPF::num_sites() const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    return static_cast<int>(sites_.size());
}

int MultiSiteGPF::site_index(const std::string& name) const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    auto it = site_name_to_idx_.find(name);
    return (it != site_name_to_idx_.end()) ? it->second : -1;
}

GrandPartitionFunction& MultiSiteGPF::site(int idx)
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(idx);
    return *sites_[idx];
}

const GrandPartitionFunction& MultiSiteGPF::site(int idx) const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(idx);
    return *sites_[idx];
}

// ── Ligand registration ────────────────────────────────────────────────

void MultiSiteGPF::add_ligand(int site_idx, const std::string& ligand_name,
                               double log_Z, double concentration_M)
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(site_idx);
    sites_[site_idx]->add_ligand(ligand_name, log_Z, concentration_M);
}

void MultiSiteGPF::add_ligand(const std::string& site_name,
                               const std::string& ligand_name,
                               double log_Z, double concentration_M)
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    auto it = site_name_to_idx_.find(site_name);
    if (it == site_name_to_idx_.end())
        throw std::invalid_argument("Site '" + site_name + "' not found");
    sites_[it->second]->add_ligand(ligand_name, log_Z, concentration_M);
}

// ── Cooperativity ──────────────────────────────────────────────────────

void MultiSiteGPF::set_cooperativity(int site_a, int site_b, double omega)
{
    if (!std::isfinite(omega) || omega < 0.0)
        throw std::invalid_argument("Cooperativity factor must be finite and >= 0");
    if (site_a == site_b)
        throw std::invalid_argument("Self-cooperativity cannot be modified (must stay 1.0)");

    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(site_a);
    validate_site_idx(site_b);
    coupling_[site_a][site_b] = omega;
    coupling_[site_b][site_a] = omega;  // symmetric
}

double MultiSiteGPF::cooperativity(int site_a, int site_b) const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(site_a);
    validate_site_idx(site_b);
    return coupling_[site_a][site_b];
}

// ── Exact log-space helpers for coupled multi-site grand partition function ──
namespace {

constexpr double kNegInf = -std::numeric_limits<double>::infinity();
constexpr int kMaxExactCoupledComponentSites = 16;

double log_sum_exp_vec(const std::vector<double>& vals)
{
    double m = kNegInf;
    for (double v : vals) {
        if (v > m) m = v;
    }
    if (!std::isfinite(m)) return m;
    double acc = 0.0;
    for (double v : vals) {
        if (std::isfinite(v)) acc += std::exp(v - m);
    }
    return m + std::log(acc);
}

// Compute log(Σ_i z_i Z_i) directly from a pre-captured site snapshot.
double log_bound_sum_from_entries(
    const std::vector<std::pair<std::string, double>>& entries)
{
    if (entries.empty()) return kNegInf;
    std::vector<double> vals;
    vals.reserve(entries.size());
    for (const auto& [_, lzz] : entries) vals.push_back(lzz);
    return log_sum_exp_vec(vals);
}

struct CoupledMarginals {
    double log_xi_total = 0.0;
    std::vector<double> log_occ_prob; // ln(p_occupied(s)) for each site s
    std::vector<double> log_B;        // ln(Σ_i z_i Z_i) from the same snapshot
    std::vector<std::vector<std::pair<std::string, double>>> site_entries;
};

CoupledMarginals solve_exact_multisite(
    const std::vector<std::unique_ptr<GrandPartitionFunction>>& sites,
    const std::vector<std::vector<double>>& coupling)
{
    const int n = static_cast<int>(sites.size());
    CoupledMarginals out;
    out.log_occ_prob.assign(static_cast<std::size_t>(n), kNegInf);
    out.log_B.assign(static_cast<std::size_t>(n), kNegInf);
    out.site_entries.resize(static_cast<std::size_t>(n));
    if (n == 0) return out;

    for (int s = 0; s < n; ++s) {
        const auto idx = static_cast<std::size_t>(s);
        out.site_entries[idx] = sites[idx]->all_log_zZ();
        out.log_B[idx] = log_bound_sum_from_entries(out.site_entries[idx]);
    }
    const auto& log_B = out.log_B;

    // Partition sites into connected components of non-unit coupling (|ω - 1| > 1e-12).
    // Independent components factorize exactly in O(1); coupled components of size k <= 16
    // are enumerated exactly over all 2^k occupancy states in log space.
    std::vector<bool> visited(static_cast<std::size_t>(n), false);
    double total_log_xi = 0.0;

    for (int start = 0; start < n; ++start) {
        if (visited[static_cast<std::size_t>(start)]) continue;

        std::vector<int> comp;
        std::vector<int> stack = {start};
        visited[static_cast<std::size_t>(start)] = true;
        while (!stack.empty()) {
            int u = stack.back();
            stack.pop_back();
            comp.push_back(u);
            for (int v = 0; v < n; ++v) {
                if (u == v || visited[static_cast<std::size_t>(v)]) continue;
                if (std::abs(coupling[static_cast<std::size_t>(u)][static_cast<std::size_t>(v)] - 1.0) > 1e-12) {
                    visited[static_cast<std::size_t>(v)] = true;
                    stack.push_back(v);
                }
            }
        }

        if (comp.size() == 1) {
            const int s = comp[0];
            const double lb = log_B[static_cast<std::size_t>(s)];
            const double lxi = std::isfinite(lb) ? log_sum_exp_vec({0.0, lb}) : 0.0;
            total_log_xi += lxi;
            if (std::isfinite(lb)) {
                out.log_occ_prob[static_cast<std::size_t>(s)] = lb - lxi;
            }
            continue;
        }

        const int k = static_cast<int>(comp.size());
        if (k > kMaxExactCoupledComponentSites) {
            throw std::runtime_error(
                "MultiSiteGPF: coupled site component size exceeds exact enumeration limit (" +
                std::to_string(kMaxExactCoupledComponentSites) + ")");
        }

        const std::size_t n_masks = static_cast<std::size_t>(1u) << k;
        std::vector<double> mask_log_w;
        mask_log_w.reserve(n_masks);
        std::vector<std::vector<double>> occ_terms(static_cast<std::size_t>(k));

        // Precompute pairwise log(ω) and strict steric exclusion (ω == 0) once per component.
        const std::size_t kk = static_cast<std::size_t>(k) * static_cast<std::size_t>(k);
        std::vector<double> log_omega(kk, 0.0);
        std::vector<bool> forbidden(kk, false);
        for (int i = 0; i < k; ++i) {
            const std::size_t si = static_cast<std::size_t>(comp[static_cast<std::size_t>(i)]);
            for (int j = i + 1; j < k; ++j) {
                const std::size_t sj = static_cast<std::size_t>(comp[static_cast<std::size_t>(j)]);
                const double omega = coupling[si][sj];
                const std::size_t flat = static_cast<std::size_t>(i) * static_cast<std::size_t>(k)
                                       + static_cast<std::size_t>(j);
                if (omega == 0.0) {
                    forbidden[flat] = true;
                } else {
                    log_omega[flat] = std::log(omega);
                }
            }
        }

        for (std::size_t mask = 0; mask < n_masks; ++mask) {
            double lw = 0.0;
            bool possible = true;
            for (int i = 0; i < k && possible; ++i) {
                if (!(mask & (static_cast<std::size_t>(1u) << i))) continue;
                const double lb = log_B[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])];
                if (!std::isfinite(lb)) {
                    possible = false;
                    break;
                }
                lw += lb;
                const std::size_t row = static_cast<std::size_t>(i) * static_cast<std::size_t>(k);
                for (int j = i + 1; j < k; ++j) {
                    if (!(mask & (static_cast<std::size_t>(1u) << j))) continue;
                    const std::size_t flat = row + static_cast<std::size_t>(j);
                    if (forbidden[flat]) {
                        possible = false;
                        break;
                    }
                    lw += log_omega[flat];
                }
            }
            if (!possible) continue;
            mask_log_w.push_back(lw);
            for (int i = 0; i < k; ++i) {
                if (mask & (static_cast<std::size_t>(1u) << i)) {
                    occ_terms[static_cast<std::size_t>(i)].push_back(lw);
                }
            }
        }

        const double comp_log_xi = log_sum_exp_vec(mask_log_w);
        total_log_xi += comp_log_xi;
        for (int i = 0; i < k; ++i) {
            const auto& terms = occ_terms[static_cast<std::size_t>(i)];
            if (!terms.empty()) {
                out.log_occ_prob[static_cast<std::size_t>(comp[static_cast<std::size_t>(i)])] =
                    log_sum_exp_vec(terms) - comp_log_xi;
            }
        }
    }

    out.log_xi_total = total_log_xi;
    return out;
}

} // anonymous namespace

// ── Thermodynamic queries ──────────────────────────────────────────────

double MultiSiteGPF::log_Xi() const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    if (sites_.empty()) return 0.0;
    return solve_exact_multisite(sites_, coupling_).log_xi_total;
}

double MultiSiteGPF::empty_probability() const
{
    return std::exp(-log_Xi());
}

double MultiSiteGPF::binding_probability(int site_idx,
                                          const std::string& ligand_name) const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(site_idx);

    // Use a single consistent site-weight snapshot for both Ξ/occupancy and
    // the conditional ligand probability p(ligand i | site s occupied).
    const CoupledMarginals solved = solve_exact_multisite(sites_, coupling_);
    const auto s_idx = static_cast<std::size_t>(site_idx);

    bool found = false;
    double log_zZ_target = kNegInf;
    for (const auto& [name, lzz] : solved.site_entries[s_idx]) {
        if (name == ligand_name) {
            log_zZ_target = lzz;
            found = true;
            break;
        }
    }
    if (!found) {
        throw std::invalid_argument("Ligand '" + ligand_name + "' not registered");
    }

    const double log_occ = solved.log_occ_prob[s_idx];
    const double log_B   = solved.log_B[s_idx];
    if (!std::isfinite(log_occ) || !std::isfinite(log_B) || !std::isfinite(log_zZ_target)) {
        return 0.0;
    }

    return std::clamp(std::exp(log_occ + (log_zZ_target - log_B)), 0.0, 1.0);
}

double MultiSiteGPF::site_occupancy(int site_idx) const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(site_idx);
    const double log_occ =
        solve_exact_multisite(sites_, coupling_).log_occ_prob[static_cast<std::size_t>(site_idx)];
    if (!std::isfinite(log_occ)) return 0.0;
    return std::clamp(std::exp(log_occ), 0.0, 1.0);
}

double MultiSiteGPF::selectivity(int site_idx,
                                  const std::string& a,
                                  const std::string& b) const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    validate_site_idx(site_idx);
    return sites_[site_idx]->selectivity(a, b);
}

// ── Cross-site analysis ────────────────────────────────────────────────

std::vector<MultiSiteGPF::CrossSiteSelectivity>
MultiSiteGPF::cross_site_analysis() const
{
    std::lock_guard<std::mutex> lock(coupling_mtx_);
    const int n = static_cast<int>(sites_.size());
    if (n == 0) return {};

    // Solve the coupled multi-site system once for all ligands and sites.
    const CoupledMarginals solved = solve_exact_multisite(sites_, coupling_);

    // Collect per-ligand (site_idx, log_zZ) entries from the same snapshot.
    std::unordered_map<std::string, std::vector<std::pair<int, double>>> ligand_sites;
    for (int s = 0; s < n; ++s) {
        for (const auto& [name, lzz] : solved.site_entries[static_cast<std::size_t>(s)]) {
            ligand_sites[name].emplace_back(s, lzz);
        }
    }

    std::vector<CrossSiteSelectivity> results;
    results.reserve(ligand_sites.size());
    for (const auto& [ligand_name, site_list] : ligand_sites) {
        if (site_list.empty()) continue;
        CrossSiteSelectivity css;
        css.ligand_name = ligand_name;
        css.best_site_idx = -1;
        css.site_probabilities.assign(static_cast<std::size_t>(n), 0.0);

        double best_log_p = kNegInf;
        double second_best_log_p = kNegInf;
        double best_prob = -1.0;
        double second_best_prob = -1.0;

        for (const auto& [s, log_zZ] : site_list) {
            const auto s_idx = static_cast<std::size_t>(s);
            const double log_occ = solved.log_occ_prob[s_idx];
            const double log_B   = solved.log_B[s_idx];

            double log_p = kNegInf;
            double p = 0.0;
            if (std::isfinite(log_occ) && std::isfinite(log_B) && std::isfinite(log_zZ)) {
                log_p = log_occ + (log_zZ - log_B);
                p = std::clamp(std::exp(log_p), 0.0, 1.0);
            }
            css.site_probabilities[s_idx] = p;

            if (css.best_site_idx < 0 || log_p > best_log_p) {
                second_best_log_p = best_log_p;
                second_best_prob  = best_prob;
                best_log_p = log_p;
                best_prob  = p;
                css.best_site_idx = s;
            } else if (log_p > second_best_log_p) {
                second_best_log_p = log_p;
                second_best_prob  = p;
            }
        }

        // Compute selectivity vs next-best site in log-space when exp() underflows.
        if (site_list.size() < 2) {
            css.best_site_selectivity = 0.0;
        } else if (second_best_prob > 0.0) {
            css.best_site_selectivity = best_prob / second_best_prob;
        } else if (std::isfinite(best_log_p) && std::isfinite(second_best_log_p)) {
            const double log_ratio = best_log_p - second_best_log_p;
            css.best_site_selectivity = (log_ratio > 709.78)
                ? std::numeric_limits<double>::infinity()
                : std::exp(log_ratio);
        } else if (best_prob > 0.0 || std::isfinite(best_log_p)) {
            css.best_site_selectivity = std::numeric_limits<double>::infinity();
        } else {
            css.best_site_selectivity = 0.0;
        }

        results.push_back(std::move(css));
    }

    return results;
}

// ── Validation ─────────────────────────────────────────────────────────

void MultiSiteGPF::validate_site_idx(int idx) const
{
    if (idx < 0 || idx >= static_cast<int>(sites_.size()))
        throw std::invalid_argument("Site index " + std::to_string(idx)
                                    + " out of range [0, "
                                    + std::to_string(sites_.size()) + ")");
}

} // namespace target

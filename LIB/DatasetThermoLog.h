// Copyright 2026 Le Bonhomme Pharma. Licensed under Apache-2.0.
#ifndef FLEXAIDDS_DATASET_THERMO_LOG_H
#define FLEXAIDDS_DATASET_THERMO_LOG_H

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dataset {

// A child produces several *different* ensembles. Keep the post-rescore
// ledger together. The binding-population partition reported by [GRAND] is
// an independent observation and cannot be inferred from that ledger.
struct DatasetThermoLog {
    double free_energy = 0.0;
    double mean_energy = 0.0;
    double configurational_entropy = 0.0;
    bool have_free_energy = false;
    bool have_mean_energy = false;
    bool have_configurational_entropy = false;
    double temperature_K = 0.0;
    int sample_count = 0;
    std::optional<double> log_Z;          // [ENSEMBLE], post-rescore
    std::optional<double> binding_log_Z;  // [GRAND], BindingPopulation only
    std::optional<double> search_entropy;
    std::optional<double> fallback_dG;
    std::optional<double> protocol_temperature;
    std::optional<int> protocol_seed;
    std::string matrix_md5;
    bool malformed = false;
    // The optional diagnostic engine also belongs to the selected restart.
    std::vector<std::string> diagnostics;

    // Tags are whitespace-delimited. Reject ambiguous names, partial numbers
    // and non-finite data. Accept spaces after '=' for fixed-width outputs.
    static std::string_view field(std::string_view line, std::string_view tag) {
        if (tag.empty()) return {};
        std::string_view found;
        for (auto p = line.find(tag); p != line.npos; p = line.find(tag, p + tag.size())) {
            if (p && !std::isspace(static_cast<unsigned char>(line[p - 1]))) continue;
            if (!found.empty()) return {};
            const auto first = line.find_first_not_of(" \t", p + tag.size());
            if (first == line.npos) return {};
            found = line.substr(first, line.find_first_of(" \t\r\n", first) - first);
        }
        return found;
    }

    static std::optional<double> number(std::string_view text) {
        if (text.empty()) return std::nullopt;
        try {
            std::size_t used = 0;
            const double value = std::stod(std::string(text), &used);
            if (used == text.size() && std::isfinite(value)) return value;
        } catch (...) {}
        return std::nullopt;
    }

    static std::optional<double> numeric_field(std::string_view line, std::string_view tag) {
        return number(field(line, tag));
    }

    bool protocol_matches(double temperature, const std::string& md5, int seed) const {
        // Older engines lack the protocol witness. An explicit mismatch or
        // malformed witness is never allowed to masquerade as a legacy log.
        return !malformed && (!protocol_temperature ||
            (*protocol_temperature == temperature && protocol_seed == seed && !md5.empty() && matrix_md5 == md5));
    }

    bool registered_at(double temperature, double concentration) const {
        return !malformed && protocol_temperature == temperature &&
               binding_log_Z && grand_temperature == temperature &&
               grand_concentration == concentration;
    }

    bool coherent(double expected_temperature, double kB) const {
        if (malformed || !have_free_energy || !have_mean_energy ||
            !have_configurational_entropy || !(expected_temperature > 0)) return false;
        // Human-readable legacy diagnostics print F and mean to 4 places
        // and S to 6. The structured record retains full double precision.
        const double scale = std::max({1.0, std::abs(free_energy), std::abs(mean_energy)});
        const double tolerance = log_Z ? 1e-10 * scale
                                       : 1.01e-4 + 5.01e-7 * expected_temperature;
        if (std::abs(mean_energy - free_energy -
                     expected_temperature * configurational_entropy) > tolerance) return false;
        return !log_Z || (temperature_K == expected_temperature &&
            std::abs(free_energy + kB * temperature_K * *log_Z) <= tolerance);
    }

    void consume(const std::string& line) {
        const std::string_view text(line);
        if (text.starts_with("[ENSEMBLE] ")) {
            const auto t = numeric_field(text, "temperature_K=");
            const auto n = numeric_field(text, "n=");
            const auto f = numeric_field(text, "F=");
            const auto mean = numeric_field(text, "mean=");
            const auto s = numeric_field(text, "S=");
            const auto z = numeric_field(text, "log_Z=");
            if (log_Z || field(text, "stage=") != "post_rescore" ||
                field(text, "claim_validity=") != "proxy_only" ||
                !t || *t <= 0 || !n || *n < 1 || std::trunc(*n) != *n ||
                *n > std::numeric_limits<int>::max() || !f || !mean || !s || !z) {
                malformed = true;
                return;
            }
            temperature_K = *t;
            sample_count = static_cast<int>(*n);
            free_energy = *f;
            mean_energy = *mean;
            configurational_entropy = *s;
            log_Z = z;
            have_free_energy = have_mean_energy = have_configurational_entropy = true;
        } else if (text.starts_with("[RUN_PROTOCOL] ")) {
            const auto t = numeric_field(text, "temperature_K=");
            const auto md5 = field(text, "matrix_md5=");
            const auto seed = numeric_field(text, "seed=");
            if (protocol_temperature || !t || *t <= 0 || md5.size() != 32 ||
                !seed || *seed < 1 || *seed > std::numeric_limits<int>::max() || std::trunc(*seed) != *seed ||
                !std::all_of(md5.begin(), md5.end(), [](unsigned char c) { return std::isxdigit(c); })) {
                malformed = true;
                return;
            }
            protocol_temperature = t;
            protocol_seed = static_cast<int>(*seed);
            matrix_md5 = md5;
        } else if (text.starts_with("[GRAND] log_Z=")) {
            const auto z = numeric_field(text, "log_Z=");
            const auto t = numeric_field(text, "temperature_K=");
            const auto c = numeric_field(text, "conc=");
            const auto n = numeric_field(text, "n_modes=");
            if (binding_log_Z || !z || !t || *t <= 0 || !c || *c < 0 ||
                !n || *n < 1 || std::trunc(*n) != *n ||
                *n > std::numeric_limits<int>::max() || field(text, "ligand=") != "ga-ligand") {
                malformed = true;
                return;
            }
            binding_log_Z = z;
            grand_temperature = *t;
            grand_concentration = *c;
        } else if (text.starts_with("[THERMO]") || text.starts_with("[THERMO2]") ||
                   text.starts_with("[THERMO_SNAP")) {
            diagnostics.push_back(line);
        } else if (text.find("dG=") != text.npos || text.find("ΔG=") != text.npos) {
            if (const auto v = numeric_field(text, "dG=")) fallback_dG = v;
            else if (const auto v = numeric_field(text, "ΔG=")) fallback_dG = v;
        } else if (text.starts_with("H_final ") || text.starts_with("H_final=")) {
            search_entropy = after_equals(text);
        } else if (!log_Z) {
            // Only gaboom's own pre-rescore labels can contribute to a
            // legacy ledger. top.cpp's later "Mean CF" uses different states.
            if ((text.find("F-like proxy") != text.npos && text.find("F~") != text.npos) ||
                text.find("Helmholtz free energy") != text.npos) {
                if (const auto value = after_equals(text)) {
                    free_energy = *value;
                    have_free_energy = true;
                    have_mean_energy = have_configurational_entropy = false;
                }
            } else if (have_free_energy &&
                       (text.find("Mean CF proxy") != text.npos ||
                        (text.find("Mean energy") != text.npos && text.find("<E>") != text.npos))) {
                if (const auto value = after_equals(text)) {
                    mean_energy = *value;
                    have_mean_energy = true;
                }
            } else if (have_free_energy &&
                       (text.find("S-like diagnostic") != text.npos ||
                        text.find("Entropy (conf)") != text.npos)) {
                if (const auto value = after_equals(text)) {
                    configurational_entropy = *value;
                    have_configurational_entropy = true;
                }
            }
        }
    }

private:
    double grand_temperature = 0.0;
    double grand_concentration = 0.0;

    static std::optional<double> after_equals(std::string_view line) {
        const auto equals = line.find('=');
        if (equals == line.npos) return std::nullopt;
        const auto p = line.find_first_not_of(" \t", equals + 1);
        if (p == line.npos) return std::nullopt;
        return number(line.substr(p, line.find_first_of(" \t\r\n", p) - p));
    }
};

struct DockingResult;

// Assign all ensemble and search diagnostics from the same elected restart.
void apply_restart_thermo(DockingResult& result, const DatasetThermoLog& log,
                          int restart, int seed, double temperature, double concentration);

}  // namespace dataset

#endif  // FLEXAIDDS_DATASET_THERMO_LOG_H

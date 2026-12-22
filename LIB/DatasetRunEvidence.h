// Copyright 2026 Le Bonhomme Pharma. Licensed under Apache-2.0.
#pragma once

#include "DatasetRunner.h"
#include "DatasetThermoLog.h"
#include "json_value.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace dataset::evidence {

struct Budget {
    int dihedrals = 0;
    int ring_dof = 0;
    int population = 0;
    int generations = 0;
    double high_dof_scale = 1.0;
};

// Keep both existing scaling stages and their rounding order. A negative
// dihedral mode disables only the first stage, not the high-DoF multiplier.
inline Budget budget(int population, int generations, int dihedrals, int ring,
                     int mode, bool scale_high_dof) {
    if (population < 1 || generations < 1 || dihedrals < 0 || ring < 0)
        throw std::invalid_argument("Invalid GA budget or ligand degrees of freedom");
    const auto genes = 4LL + dihedrals + ring;
    const auto checked = [](double v) {
        if (!std::isfinite(v) || v > std::numeric_limits<int>::max() || v < 1)
            throw std::overflow_error("Effective GA budget exceeds integer range");
        return static_cast<int>(std::lround(v));
    };
    Budget b{dihedrals, ring, population, generations};
    if (mode > 0)
        b.population = checked(static_cast<double>(population) * std::max(1.0f, dihedrals / 4.0f));
    else if (mode == 0)
        b.generations = checked(static_cast<double>(generations) * ((genes + 3) / 4));
    if (scale_high_dof && genes >= 14) {
        b.high_dof_scale = genes / 7.0;
        b.population = checked(b.population * b.high_dof_scale);
    }
    return b;
}

inline std::optional<long> count(std::string_view token) {
    long value = 0;
    if (token.empty()) return std::nullopt;
    const auto end = token.data() + token.size();
    const auto parsed = std::from_chars(token.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end || value < 0) return std::nullopt;
    return value;
}

struct Attempt {
    int seed = 0;
    int observed_seed = 0;
    int exit = -1;
    int poses = 0;
    bool verified = false;
    double preparation_s = 0;
    double launch_to_reap_s = 0;
    std::optional<long> evaluations, clashed;
    bool eval_seen = false, stop_seen = false, stop_invalid = false;
    std::string reason;
    std::optional<long> completed, maximum, population, no_sec;

    void stdout_line(std::string_view line) {
        if (line.ends_with('\r')) line.remove_suffix(1);
        if (line.starts_with("[EVALS]")) {
            constexpr std::string_view prefix = "[EVALS] evals_actual=";
            evaluations = (!eval_seen && line.starts_with(prefix))
                ? count(line.substr(prefix.size())) : std::nullopt;
            eval_seen = true;
        }
        constexpr std::string_view key = "individuals clashed=";
        if (line.starts_with(key)) clashed = count(line.substr(key.size()));
    }

    void stderr_line(std::string_view line) {
        if (!line.starts_with("[GA-STOP]")) return;
        if (stop_seen) { stop_invalid = true; return; }
        stop_seen = true;
        const auto field = [&](std::string_view tag) { return DatasetThermoLog::field(line, tag); };
        reason = field("reason=");
        if (reason.empty() || reason.find_first_not_of("abcdefghijklmnopqrstuvwxyz_") != reason.npos) {
            reason.clear();
            stop_invalid = true;
        }
        completed = count(field("completed_generations="));
        maximum = count(field("max_generations="));
        population = count(field("population="));
        no_sec = count(field("NO_SEC="));
    }

    bool matches_config(const std::string& path, const Budget& expected) const {
        try {
            const auto cfg = json::parse_file(path);
            const auto& ga = cfg["ga"];
            const auto& ref = cfg["reference_ligand"];
            return ga["seed"].as_int() == seed &&
                ga["num_chromosomes"].as_int() == expected.population &&
                ga["num_generations"].as_int() == expected.generations &&
                ref["seed_fraction"].as_double(-1) == 0 &&
                !ref["pose_seed_enabled"].as_bool(true) && ref["file"].as_string("?").empty();
        } catch (...) {
            return false;
        }
    }

    bool matches_stop(const Budget& expected, bool expected_no_sec) const {
        if (!verified || exit != 0 || !stop_seen || stop_invalid || !completed ||
            maximum != expected.generations || population != expected.population ||
            *completed > expected.generations || no_sec != static_cast<long>(expected_no_sec))
            return false;
        if (reason == "max_generations") return *completed == expected.generations;
        return !expected_no_sec && (reason == "stagnation" || reason == "adaptive_plateau" ||
            reason == "entropy_ring" || reason == "entropy_soft" ||
            reason == "entropy_plateau" || reason == "entropy_guard");
    }
};

inline void summarize(DockingResult& result, const std::vector<Attempt>& attempts,
                      const Budget& expected, bool expected_no_sec) {
    result.restarts_expected = static_cast<int>(attempts.size());
    result.population_effective = expected.population;
    result.generations_effective = expected.generations;
    result.high_dof_scale = expected.high_dof_scale;
    result.ga_budget_verified = !attempts.empty();
    result.evals_covered = 0;
    result.evals_subtotal = 0;
    result.individuals_clashed = 0;
    bool all_clashes = true;
    for (const auto& attempt : attempts) {
        if (!attempt.matches_stop(expected, expected_no_sec)) result.ga_budget_verified = false;
        if (!attempt.verified || attempt.exit != 0 || !attempt.evaluations) continue;
        ++result.evals_covered;
        auto add = [](long& dest, long delta) {
            if (dest < 0 || delta > std::numeric_limits<long>::max() - dest) dest = -1;
            else dest += delta;
        };
        add(result.evals_subtotal, *attempt.evaluations);
        if (attempt.clashed) add(result.individuals_clashed, *attempt.clashed);
        else all_clashes = false;
    }
    result.evals_actual = !attempts.empty() && result.evals_covered == result.restarts_expected
        ? result.evals_subtotal : -1;
    result.individuals_total = result.evals_actual;
    if (!all_clashes || result.evals_actual < 0) result.individuals_clashed = -1;
    result.clash_rate = result.evals_actual > 0 && result.individuals_clashed >= 0
        ? std::min(1.0f, static_cast<float>(result.individuals_clashed) / result.evals_actual)
        : 0.0f;
}

inline std::string attempts_csv(const std::vector<Attempt>& attempts, const Budget& expected,
                                int scale_mode, bool high_dof_enabled) {
    std::ostringstream csv;
    csv << "restart,seed,observed_seed,protocol_verified,exit_code,num_poses,"
           "dihedrals,ring_dof,eval_scale_dihedral,budget_scale,high_dof_scale,"
           "population_effective,generations_effective,population_observed,"
           "max_generations_observed,completed_generations,NO_SEC,stop_reason,"
           "evals_actual,preparation_s,parent_launch_to_reap_s\n"
        << std::setprecision(std::numeric_limits<double>::max_digits10);
    auto number = [](const std::optional<long>& v) { return v ? std::to_string(*v) : "NA"; };
    for (size_t i = 0; i < attempts.size(); ++i) {
        const auto& a = attempts[i];
        csv << i << ',' << a.seed << ',' << (a.observed_seed ? std::to_string(a.observed_seed) : "NA")
            << ',' << a.verified << ',' << a.exit << ',' << a.poses << ',' << expected.dihedrals
            << ',' << expected.ring_dof << ',' << scale_mode << ',' << high_dof_enabled
            << ',' << expected.high_dof_scale << ',' << expected.population << ',' << expected.generations
            << ',' << number(a.population) << ',' << number(a.maximum) << ',' << number(a.completed)
            << ',' << number(a.no_sec) << ',' << (a.stop_invalid || a.reason.empty() ? "NA" : a.reason)
            << ',' << number(a.evaluations) << ',' << a.preparation_s << ',' << a.launch_to_reap_s << '\n';
    }
    return csv.str();
}

}  // namespace dataset::evidence

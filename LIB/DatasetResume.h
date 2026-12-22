// Copyright 2026 Le Bonhomme Pharma. Licensed under Apache-2.0.
#pragma once

#include "DatasetRunner.h"
#include "DatasetRunEvidence.h"
#include "PoseBust/PdbCoords.h"
#include "RunReceipt.h"
#include "flexed_receptor.h"
#include "json_value.h"
#include "shell_exec.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace dataset::resume {
namespace fs = std::filesystem;

inline bool has_coordinates(const std::string& path) {
    std::error_code ec;
    if (fs::is_symlink(path, ec) || ec || !fs::is_regular_file(path, ec)) return false;
    std::ifstream input(path);
    bool found = false;
    for (std::string line; std::getline(input, line); ) {
        if (!line.starts_with("ATOM  ") && !line.starts_with("HETATM")) continue;
        std::array<float, 3> xyz{};
        if (!flexaids::pdb_coords::parse_xyz_span(line, xyz)) return false;
        found = true;
    }
    return input.eof() && found;
}

[[noreturn]] inline void incompatible(const fs::path& path) {
    throw std::runtime_error("Unverified or incompatible benchmark evidence at " +
                             path.string() + ". Use a fresh output directory.");
}

inline std::string read(const fs::path& path) {
    if (fs::is_symlink(path) || !fs::is_regular_file(path)) incompatible(path);
    std::ifstream in(path, std::ios::binary);
    std::ostringstream contents;
    contents << in.rdbuf();
    if (!in || !contents) incompatible(path);
    return contents.str();
}

// The same argv-only SHA-256 provider used for the elected pose. Batch paths
// to avoid launching a process for each of hundreds of emitted heads.
inline std::vector<std::string> hashes(const std::vector<std::string>& paths) {
    std::vector<std::string> digests;
    for (size_t i = 0; i < paths.size(); ) {
        std::vector<std::string> argv{"openssl", "dgst", "-sha256", "-r"};
        const size_t stop = std::min(i + 32, paths.size());
        for (size_t j = i; j < stop; ++j) {
            if (!fs::is_regular_file(paths[j])) incompatible(paths[j]);
            argv.push_back(fs::absolute(paths[j]).string());
        }
        const auto result = flexaids::shell_exec::run_argv_capture(argv);
        if (!result.ok || result.exit_code != 0)
            throw std::runtime_error("Could not compute benchmark SHA-256 for " + paths[i]);
        std::istringstream lines(result.stdout_text);
        for (; i < stop; ++i) {
            std::string line;
            if (!std::getline(lines, line) || line.size() < 66 || line[64] != ' ' ||
                !std::all_of(line.begin(), line.begin() + 64,
                             [](unsigned char ch) { return std::isxdigit(ch); })) incompatible(paths[i]);
            digests.push_back(line.substr(0, 64));
        }
        if (lines.peek() != EOF) incompatible(paths[i - 1]);
    }
    return digests;
}

inline std::vector<std::string> prefixes(const fs::path& dir, const std::string& id, int attempts) {
    std::vector<std::string> out;
    for (int i = 0; i < attempts; ++i) {
        const fs::path sub = i == 0 ? dir : dir / ("r" + std::to_string(i));
        out.push_back((sub / id).string());
    }
    return out;
}

inline void append_files(std::ostream& out, const std::vector<std::string>& paths) {
    const auto digests = hashes(paths);
    for (size_t i = 0; i < paths.size(); ++i)
        out << digests[i] << ' ' << std::quoted(paths[i]) << '\n';
}

using SeedFunction = int (*)(const std::string&, int, std::uint64_t);

inline std::string observation_manifest(const std::vector<DatasetEntry>& entries,
                                        const DockingConfig& cfg,
                                        const flexaids::RunReceiptInput& receipt,
                                        SeedFunction seed, const std::vector<evidence::Budget>& budgets) {
    std::set<std::string> files;
    std::ostringstream out;
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "dataset-inputs-v1\n" << cfg.temperature << ' ' << cfg.grid_spacing << ' '
        << cfg.num_threads << ' ' << cfg.omp_threads_per_worker << ' ' << cfg.per_job_timeout_s
        << ' ' << cfg.force_rigid << ' ' << cfg.receptor_rotamer_prep << ' ' << cfg.use_gpu
        << ' ' << std::quoted(cfg.gpu_backend) << ' ' << std::quoted(cfg.clustering_algorithm) << '\n';
    // Additional scientific overrides read directly by the runner and child,
    // outside ProtocolConfig. Distinguish unset from a present literal zero.
    for (const char* key : {"FLEXAID_SEED", "FLEXAIDDS_NO_SEC", "FLEXAIDDS_MAX_RESULTS",
             "FLEXAIDDS_SAS_WEIGHT", "FLEXAIDDS_HBOND_RANK", "FLEXAIDDS_COARSE_GRID_STEP",
             "FLEXAIDDS_AUTOFLEX_METAL_SHRINK", "FLEXAIDDS_SCORED_ONLY",
             "FLEXAIDDS_RECEPTOR_STRAIN", "FLEXAIDDS_RECEPTOR_STRAIN_T", "FLEXAIDDS_AUTOFLEX_MAX",
             "FLEXAIDDS_WAL_CAP_MODE", "FLEXAIDDS_WAL_CAP_FLEX", "FLEXAIDDS_SOLVATION_REF",
             "FLEXAIDDS_CONTACT_PROFILE", "FLEXAIDDS_SCORE_NATIVE", "FLEXAIDDS_REMOVE_WATER",
             "FLEXAIDDS_KEEP_STRUCTURAL_WATERS", "FLEXAIDDS_STRUCTURAL_WATER_BFACTOR_MAX",
             "FLEXAIDDS_POOLED_ELECTION", "FLEXAIDDS_TENCOM_BASIS", "FLEXAIDDS_DSVIB",
             "FLEXAIDDS_PB_RECEPTOR", "FLEXAIDDS_WRITE_FLEXED_RECEPTOR",
             "FLEXAIDDS_BENCHMARK", "FLEXAIDDS_ADAPTIVE_GENERATIONS"}) {
        if (const char* value = std::getenv(key)) out << key << ' ' << std::quoted(value) << '\n';
    }
    std::set<std::string> ids;
    for (size_t i = 0; i < entries.size(); ++i) {
        const auto& e = entries[i];
        if (e.pdb_id.empty() || e.pdb_id.front() == '.' ||
            e.pdb_id.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")
                != std::string::npos || !ids.insert(receipt.executed_codes.at(i)).second)
            throw std::invalid_argument("Invalid or duplicate observation ID " + e.pdb_id);
        if (!std::isfinite(e.conc_M) || e.conc_M < 0)
            throw std::invalid_argument("Invalid concentration for " + e.pdb_id);
        const auto& budget = budgets.at(i);
        out << "budget " << budget.dihedrals << ' ' << budget.ring_dof << ' '
            << budget.high_dof_scale << ' ' << budget.population << ' ' << budget.generations << ' ';
        out << e.pdb_id << ' ' << std::quoted(e.source) << ' ' << e.conc_M << ' '
            << e.experimental_affinity << ' ' << e.experimental_dH << ' ' << e.experimental_TdS;
        for (const auto* file : {&e.receptor_path, &e.ligand_path, &e.rmsd_reference_path,
                                 &e.binding_site_path, &e.cleft_sphere_path}) {
            out << ' ' << std::quoted(*file);
            if (!file->empty() && fs::exists(*file)) files.insert(*file);
        }
        for (int ri = 0; ri < receipt.restarts; ++ri)
            out << " r" << ri << '=' << seed(e.pdb_id, ri, receipt.seed_base);
        out << '\n';
    }
    append_files(out, {files.begin(), files.end()});
    return out.str();
}

// A marker is committed last, only after all requested children succeeded,
// all heads were verified, and the row reached disk. It binds that row to
// the original run identity, ordered attempts and exact re-election inputs.
inline std::string checkpoint(const fs::path& dir, const std::string& id,
                              const std::string& run_hash, int attempts, double wall) {
    std::ostringstream out;
    out << "dataset-completed-v1 " << id << ' ' << run_hash << ' '
        << std::setprecision(std::numeric_limits<double>::max_digits10) << wall << '\n';
    std::vector<std::string> files{(dir / "result.csv").string(), (dir / "elected_pose.pdb").string(),
                                    (dir / "attempts.csv").string()};
    for (const auto& prefix : prefixes(dir, id, attempts)) {
        const auto sub = fs::path(prefix).parent_path();
        if (fs::is_symlink(sub)) incompatible(sub);
        for (const auto* file : {"stdout.log", "stderr.log", "dock_config.json"})
            files.push_back((sub / file).string());
        const auto heads = enumerate_emitted_cluster_heads(prefix);
        if (heads.empty()) incompatible(prefix);
        for (const auto& head : heads) {
            files.push_back(head.path);
            const auto members = fs::path(head.path).replace_extension(".mcf").string();
            const auto receptor = flexaids::flexed_receptor::companion_path(head.path);
            if (fs::exists(members)) files.push_back(members);
            if (fs::exists(receptor)) files.push_back(receptor);
        }
        for (const auto* ext : {"_INI.pdb", "_ligtopo.json", ".rrg", "_0.rrg"})
            if (fs::exists(prefix + ext)) files.push_back(prefix + ext);
    }
    for (const auto& file : files)
        if (fs::is_symlink(file)) incompatible(file);
    append_files(out, files);
    return out.str();
}

struct Run {
    std::string sha256;
    std::vector<std::optional<double>> cached_wall;
};

inline Run prepare(const std::vector<DatasetEntry>& entries, const DockingConfig& cfg,
                   flexaids::RunReceiptInput& receipt, SeedFunction seed,
                   const std::vector<evidence::Budget>& budgets) {
    const fs::path base(cfg.output_dir);
    const auto receipt_file = base / "RUN_RECEIPT.json";
    const auto manifest_file = base / "observation_manifest.txt";
    const auto codes_file = base / "executed_codes.txt";
    const bool prior = fs::exists(receipt_file);
    const auto manifest = observation_manifest(entries, cfg, receipt, seed, budgets);
    std::string codes;
    for (const auto& code : receipt.executed_codes) codes += code + "\n";
    if (receipt.binary_sha256.size() != 64 || receipt.runner_sha256.size() != 64 ||
        receipt.matrix_sha256.size() != 64 || receipt.matrix_md5.size() != 32)
        throw std::runtime_error("Cannot establish engine, runner or matrix identity for " + cfg.output_dir);

    if (prior) {
        if (read(codes_file) != codes || read(manifest_file) != manifest) incompatible(base);
    } else {
        if (fs::exists(codes_file) || fs::exists(manifest_file) || fs::exists(base / "provenance.json"))
            incompatible(base);
        for (const auto& e : entries) {
            const auto dir = base / e.pdb_id;
            if (fs::is_symlink(dir) || (fs::exists(dir) && !fs::is_empty(dir))) incompatible(dir);
        }
        fs::create_directories(base);
        if (!flexaids::publish_run_artifact(codes_file.string(), codes) ||
            !flexaids::publish_run_artifact(manifest_file.string(), manifest))
            throw std::runtime_error("Cannot publish benchmark input evidence in " + cfg.output_dir);
    }
    const auto proof = hashes({codes_file.string(), manifest_file.string()});
    receipt.executed_codes_file = codes_file.string();
    receipt.executed_codes_sha256 = proof[0];
    receipt.observation_manifest_sha256 = proof[1];
    if (prior) {
        const auto old = read(receipt_file);
        receipt.started_utc = json::parse(old)["started_utc"].as_string();
        if (receipt.started_utc.empty() || old != flexaids::build_run_receipt_json(receipt) + "\n")
            incompatible(receipt_file);
    } else if (!flexaids::write_run_receipt(cfg.output_dir, receipt)) {
        throw std::runtime_error("Cannot publish run receipt in " + cfg.output_dir);
    }

    Run run{hashes({receipt_file.string()}).front(), {}};
    run.cached_wall.resize(entries.size());
    std::vector<fs::path> retry;
    for (size_t i = 0; i < entries.size(); ++i) {
        const auto& id = entries[i].pdb_id;
        const auto dir = base / id;
        if (fs::is_symlink(dir)) incompatible(dir);
        if (!fs::exists(dir) || fs::is_empty(dir)) continue;
        const auto marker = dir / "completed.sha256";
        if (cfg.skip_completed && !receipt.protocol.ignore_cache && fs::exists(marker)) {
            const auto stored = read(marker);
            std::istringstream header(stored);
            std::string schema, code, hash;
            double wall;
            const auto row = read(dir / "result.csv");
            const auto first = row.find('\n');
            if (!(header >> schema >> code >> hash >> wall) || !std::isfinite(wall) || wall < 0 ||
                code != id || hash != run.sha256 || !row.starts_with("pdb_id,") ||
                first == row.npos || row.compare(first + 1, id.size() + 1, id + ",") != 0 ||
                stored != checkpoint(dir, id, run.sha256, receipt.restarts, wall))
                incompatible(marker);
            run.cached_wall[i] = wall;
        } else {
            retry.push_back(dir);
        }
    }
    // Only after the entire run is verified. Keep incomplete attempts away
    // from both the selector and downstream result.csv discovery.
    for (const auto& dir : retry) {
        const auto root = fs::absolute(base).lexically_normal();
        if (root.filename().empty()) incompatible(dir);
        auto backup = root.string() + ".previous-" + dir.filename().string();
        for (int n = 1; fs::exists(backup); ++n)
            backup = root.string() + ".previous-" + dir.filename().string() + "-" + std::to_string(n);
        fs::rename(dir, backup);
    }
    return run;
}

}  // namespace dataset::resume

// =============================================================================
// DatasetRunner.cpp — Benchmark dataset runner implementation for FlexAIDdS
//
// Full production-grade implementation:
//   - Hardcoded PDB code lists for all standard benchmarks
//   - PDB download via RCSB REST API using system curl
//   - Ligand extraction from PDB HETATM records → SDF output
//   - RMSD computation against crystal pose
//   - Pearson r, Spearman ρ, Kendall τ computed from scratch
//   - Markdown + CSV report generation
//   - Local caching in ~/.flexaidds/benchmarks/
//
// Copyright 2026 Le Bonhomme Pharma. Licensed under Apache-2.0.
// =============================================================================

#include "TuiColor.h"
#include "DatasetRunner.h"
// The PDB code lists this file used to hold as string literals. GENERATED from
// one declared canonical source per dataset by scripts/gen_dataset_codes.py, and
// diffed against those sources by tests/test_dataset_codes_codegen.py. It also
// carries each list's canonical source path + sha256, which the run receipt
// records so an executed roster can be CHECKED against its declared source.
#include "generated/dataset_codes.inc"
#include "json_value.h"   // ligand-topology sidecar reader
#include "DatasetRunnerStats.h"  // PoseRmsdOutcome / hungarian_rmsd declarations
#include "DatasetThermoLog.h"
#include "AsyncPipeline.h"
#include "BenchmarkRunner.h"
#include "ProtocolConfig.h"
#include "SoftBetaFreeEnergy.h"
#include "EnvFlags.h"       // flexaids::env_bool — one parser for FLEXAIDDS_* switches
#include "fs_safe.h"        // flexaids::fs_safe — non-throwing std::filesystem queries
#include "predicted_dg_contract.h"
// Receptor-frame provenance for the validator. Gates
// FLEXAIDDS_WRITE_FLEXED_RECEPTOR (engine writes the as-scored receptor) and
// FLEXAIDDS_PB_RECEPTOR=crystal|flexed|scored (which receptor PoseBusters is
// handed; "scored" is the as-scored WATER/composition frame, valid on a rigid arm).
// Header-only, no flexaid.h dependency, DEFAULT crystal = today's behaviour.
#include "flexed_receptor.h"
#include "pooled_election.h"  // FLEXAIDDS_POOLED_ELECTION — election OBJECTIVE
#include "shell_exec.h"
#include "RunReceipt.h"
#include "statmech.h"
#include "receptor_prep.h"
#include "tENCoM/tencm.h"   // tencm::TorsionalENM — ligand Cartesian ANM for H(ω)
#include "VibEntropy.h"     // vibentropy::compute_vib_entropy_collapse — Level-3 H(ω)
#include "PoseBust/Engine.h"   // NativePoseQC (diagnostic)
#include "PoseBust/BustCli.h"  // authoritative upstream bust
#include "PoseBust/Loaders.h"
#include "PoseBust/PdbCoords.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <random>
#include <cstdint>
#include <functional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <thread>

#ifndef _MSC_VER
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <fcntl.h>
#include <signal.h>
#include <cerrno>
#endif

#if defined(__APPLE__)
#include <mach-o/dyld.h>
#include <cstdint>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fs = std::filesystem;

namespace dataset {

// Preserve a broad, fixed candidate set before any post-docking validator or
// reranker runs. Candidate RMSD is diagnostic only and never affects retention.
constexpr int kBenchmarkPoseLimitDefault = 50;
constexpr int kBenchmarkPoseLimitMax     = 5000;

// ── EMITTED-POSE / ENUMERATION BUDGET: ONE RUNTIME SOURCE OF TRUTH ──────────
//
// WHY THIS IS A FUNCTION AND NOT A CONSTANT. The value has THREE consumers:
//   1. the generated dock_config.json  ("output": {"max_results": N})  -> what the
//      ENGINE writes to disk;
//   2. the CF/DP single-suffix probe loop in enumerate_emitted_cluster_heads()
//      -> what the HARNESS scores;
//   3. the FO dual-suffix branch of the same function.
// Gating only (1) would have the engine write N poses while the harness still
// enumerated 50, so every downstream pool ceiling and best_cluster_rmsd would be
// computed over 50 while every log, receipt and exit code looked clean.
//
// AND IT REPAIRS A LIVE CF/FO ASYMMETRY. Before this change consumer (2) was capped
// at 50 while consumer (3) was an UNBOUNDED std::filesystem::directory_iterator scan
// in unspecified order. So CF was capped twice (engine + harness) and FO once
// (engine only), and the two algorithms could not be compared on the emitted pool
// without that difference confounding the result. Both branches now share one budget
// and one deterministic order.
//
// DEFAULT IS 50: with FLEXAIDDS_MAX_RESULTS unset this reproduces every prior run
// bit-for-bit. Read once into a function-local static (thread-safe since C++11) so the
// value cannot drift between consumers inside a process.
inline int benchmark_pose_limit()
{
    static const int lim = [] {
        int v = kBenchmarkPoseLimitDefault;
        const char* e = std::getenv("FLEXAIDDS_MAX_RESULTS");
        if (e != nullptr && e[0] != '\0') {
            char* endp = nullptr;
            const long p = std::strtol(e, &endp, 10);
            const bool clean = (endp != nullptr && *endp == '\0');
            if (clean && p >= 1 && p <= kBenchmarkPoseLimitMax) {
                v = static_cast<int>(p);
                fprintf(stderr, "[MAXRES] budget=%d source=FLEXAIDDS_MAX_RESULTS "
                                "(default %d) applies_to=config_emit+cf_dp_enum+fo_enum\n",
                        v, kBenchmarkPoseLimitDefault);
            } else {
                fprintf(stderr, "[MAXRES] budget=%d source=default REJECTED_INPUT=\"%s\" "
                                "reason=%s allowed=[1,%d]\n",
                        v, e, clean ? "out_of_range" : "not_an_integer",
                        kBenchmarkPoseLimitMax);
            }
        } else {
            fprintf(stderr, "[MAXRES] budget=%d source=default "
                            "applies_to=config_emit+cf_dp_enum+fo_enum\n", v);
        }
        return v;
    }();
    return lim;
}

// ── Cluster-head enumeration (CF/DP single-suffix + FO dual-suffix) ─────────
// Engine emission (BindingMode.cpp / FastOPTICS_cluster.cpp):
//   CLUSTA CF/DP → <prefix>_<rank>.pdb
//   CLUSTA FO    → <prefix>_<minPts>_<rank>.pdb
// Election and BCR must both see FO dual-suffix heads; otherwise packaging
// reports empty election / best_cluster_rmsd=-1 on FO-only runs.
std::vector<EmittedClusterHead>
enumerate_emitted_cluster_heads(const std::string& out_prefix)
{
    std::vector<EmittedClusterHead> out;
    std::set<std::string> seen;
    auto try_add = [&](const std::string& path, int rank, int min_pts) {
        if (path.empty() || !fs::exists(path) || !seen.insert(path).second) return false;
        out.push_back(EmittedClusterHead{path, rank, min_pts});
        return true;
    };

    // ONE budget for every branch below -- see benchmark_pose_limit().
    const int budget = benchmark_pose_limit();

    // ── CF / DensityPeak single-suffix: <prefix>_<rank>.pdb ─────────────────
    int cf_found = 0;
    for (int pi = 0; pi < budget; ++pi) {
        if (try_add(out_prefix + "_" + std::to_string(pi) + ".pdb", pi, /*min_pts=*/-1))
            ++cf_found;
    }
    // TRUNCATION DETECTION, not silence: if rank == budget also exists on disk the
    // engine wrote more than we are scoring, and the pool ceiling computed downstream
    // is a FLOOR. Probe one past the budget and say so.
    const bool cf_truncated =
        fs::exists(out_prefix + "_" + std::to_string(budget) + ".pdb");

    // ── FastOPTICS dual-suffix: <prefix>_<minPts>_<rank>.pdb ────────────────
    // Collected first, then ORDERED, then bounded by the SAME budget. Previously this
    // branch was an unbounded directory_iterator scan whose order is unspecified by
    // the standard, so it was both uncapped relative to CF and non-deterministic.
    std::vector<EmittedClusterHead> fo;
    try {
        const fs::path pfx(out_prefix);
        const fs::path dir = pfx.parent_path().empty() ? fs::path(".") : pfx.parent_path();
        const std::string base = pfx.filename().string();
        if (!base.empty() && fs::is_directory(dir)) {
            const std::string prefix_match = base + "_";
            for (const auto& ent : fs::directory_iterator(dir)) {
                if (!ent.is_regular_file()) continue;
                const std::string fname = ent.path().filename().string();
                if (fname.size() < prefix_match.size() + 6) continue;
                if (fname.compare(0, prefix_match.size(), prefix_match) != 0) continue;
                if (fname.size() < 4 || fname.compare(fname.size() - 4, 4, ".pdb") != 0)
                    continue;
                const std::string mid = fname.substr(
                    prefix_match.size(), fname.size() - prefix_match.size() - 4);
                const auto us = mid.find('_');
                if (us == std::string::npos || us == 0 || us + 1 >= mid.size())
                    continue;
                if (mid.find('_', us + 1) != std::string::npos)
                    continue;
                bool ok = true;
                for (size_t k = 0; k < mid.size(); ++k) {
                    if (k == us) continue;
                    if (!std::isdigit(static_cast<unsigned char>(mid[k]))) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) continue;
                int min_pts = -1;
                int rank = -1;
                try {
                    min_pts = std::stoi(mid.substr(0, us));
                    rank = std::stoi(mid.substr(us + 1));
                } catch (...) {
                    continue;
                }
                if (min_pts < 0 || rank < 0) continue;
                fo.push_back(EmittedClusterHead{ent.path().string(), rank, min_pts});
            }
        }
    } catch (...) {
    }
    const int fo_found = static_cast<int>(fo.size());
    // Deterministic order: (min_pts, rank, path). Rank is the engine's own CF order
    // within a minPts level, so this keeps the best-scoring heads when bounded.
    std::sort(fo.begin(), fo.end(),
              [](const EmittedClusterHead& a, const EmittedClusterHead& b) {
                  if (a.min_pts != b.min_pts) return a.min_pts < b.min_pts;
                  if (a.rank    != b.rank)    return a.rank    < b.rank;
                  return a.path < b.path;
              });
    int fo_kept = 0;
    for (const auto& h : fo) {
        if (static_cast<int>(out.size()) >= budget) break;
        if (try_add(h.path, h.rank, h.min_pts)) ++fo_kept;
    }
    const bool fo_truncated = (fo_kept < fo_found);

    // ── ENUMERATION ATTESTATION ─────────────────────────────────────────────
    // The HARNESS-side count. A gate that reads pose FILES ON DISK cannot detect a
    // budget that reached the engine but not this function; this line can, because it
    // is emitted by the enumerator itself. Always printed, never conditional.
    fprintf(stderr,
            "[ENUM] budget=%d cf_single=%d fo_dual_found=%d fo_dual_kept=%d "
            "enumerated=%d cf_truncated=%d fo_truncated=%d\n",
            budget, cf_found, fo_found, fo_kept,
            static_cast<int>(out.size()),
            cf_truncated ? 1 : 0, fo_truncated ? 1 : 0);
    if (cf_truncated || fo_truncated) {
        fprintf(stderr,
                "[ENUM] WARNING: emitted pool TRUNCATED at budget=%d -- any pool "
                "ceiling or best_cluster_rmsd derived from this set is a FLOOR, not a "
                "ceiling. Raise FLEXAIDDS_MAX_RESULTS to widen it.\n", budget);
    }
    // An empty pool is not a quiet outcome. Downstream it surfaces several
    // frames later as "[TENCOM-EIGEN] fail: elected pose or SHA-256 missing"
    // and "ERROR: Incomplete docking", neither of which names the cause, so the
    // reader goes looking for a scoring or eigen defect. Name it here, where
    // the fact is known, and name the causes that actually produce it.
    if (out.empty()) {
        fprintf(stderr,
                "[ENUM] EMPTY POOL: 0 poses enumerated (budget=%d, cf_single=%d, "
                "fo_dual_found=%d). Nothing downstream can elect, score or rank a "
                "pose from this. Usual causes, in order of frequency:\n"
                "  - the binding site resolved to a centroid-only file (e.g. a\n"
                "    _cleft.site.pdb) with no enumerable grid;\n"
                "  - the site is far from the ligand and the ligand-centered\n"
                "    repair did not fire -- check for an [ORACLE-SITE] line;\n"
                "  - AMINO.def / NUCLEOTIDES.def / the energy matrix are not\n"
                "    beside the docking binary;\n"
                "  - the GA produced no survivors within the job timeout.\n",
                budget, cf_found, fo_found);
    }
    return out;
}

bool has_emitted_cluster_heads(const std::string& out_prefix)
{
    return !enumerate_emitted_cluster_heads(out_prefix).empty();
}

static std::uint64_t stable_seed_hash(const std::string& label,
                                      std::uint64_t stream = 0) {
    std::uint64_t hash = 14695981039346656037ULL;
    for (const unsigned char byte : label) {
        hash ^= byte;
        hash *= 1099511628211ULL;
    }
    for (int shift = 0; shift < 64; shift += 8) {
        hash ^= static_cast<unsigned char>((stream >> shift) & 0xffU);
        hash *= 1099511628211ULL;
    }
    return hash;
}

static int deterministic_ga_seed(const std::string& target_id, int restart,
                                 std::uint64_t seed_base = 0) {
    const std::uint64_t stream = seed_base ^ static_cast<std::uint64_t>(restart);
    return 1 + static_cast<int>(stable_seed_hash(target_id, stream) % 2147483646ULL);
}

/// Read the as-scored companion's OWN count of residues sitting off their input
/// rotamer (the REMARK the writer emits in cluster.cpp).
///
/// Returns -1 when the file cannot be opened or the REMARK is absent, which is
/// deliberately NOT folded into 0: zero means "the engine moved no side chain",
/// absent means "this file did not come from a writer that records it". A
/// rigid-arm water-set verdict is only interpretable if those two are
/// distinguishable, so the caller reports -1 as unknown rather than as rigid.
///
/// Reads NOTHING about receptor composition — it does not count waters and does
/// not look at a B-factor. modify_pdb.cpp decides composition; this only echoes
/// a number the engine already wrote. The key literal is shared with the writer
/// via flexed_receptor.h so the two halves cannot drift.
static int companion_n_res_off_input_rotamer(const std::string& companion_path)
{
    if (companion_path.empty()) return -1;
    std::ifstream in(companion_path);
    if (!in) return -1;
    const std::string key =
        flexaids::flexed_receptor::remark_key_n_res_off_rotamer();
    std::string line;
    // The REMARK block is the file header. Stop at the first coordinate record
    // so this never scans thousands of ATOM lines looking for a key that a
    // foreign PDB was never going to contain.
    while (std::getline(in, line)) {
        if (line.compare(0, 6, "ATOM  ") == 0 ||
            line.compare(0, 6, "HETATM") == 0) break;
        if (line.compare(0, key.size(), key) == 0) {
            try { return std::stoi(line.substr(key.size())); }
            catch (...) { return -1; }
        }
    }
    return -1;
}

/// POSIX-shell single-quote escape for paths interpolated into `sh -c` strings.
/// Turns `foo'bar` into `'foo'\''bar'`. Refuses NUL/newlines/control chars.
/// Prefer argv/exec (fork_exec_argv / shell_exec::run_argv) when no shell is needed.
using flexaids::shell_exec::shell_quote;
using flexaids::shell_exec::is_safe_exec_path;
using flexaids::shell_exec::run_argv;
using flexaids::shell_exec::run_argv_capture;
using flexaids::shell_exec::run_argv_first_token;

// =============================================================================
// Static pointers for async-signal-safe handler access.
// Set just before sigaction(), cleared after signal restore on normal exit.
// =============================================================================
#ifndef _MSC_VER
static SubprocessGuard*   g_active_guard   = nullptr;
static std::atomic<bool>* g_active_shutdown = nullptr;
#endif

// =============================================================================
// SubprocessGuard — RAII process lifecycle
// =============================================================================

SubprocessGuard::SubprocessGuard() = default;

SubprocessGuard::~SubprocessGuard() {
    kill_all();
}

pid_t SubprocessGuard::fork_exec(const std::string& cmd) {
#ifndef _MSC_VER
    pid_t pid = fork();
    if (pid < 0) return -1;

    if (pid == 0) {
        // ── Child process ───────────────────────────────────────────────
        // Create own process group so parent can killpg() all children.
        ::setpgid(0, 0);

        // Redirect stdin to /dev/null
        ::close(0);
        ::open("/dev/null", O_RDONLY);

        // Reset SIGTERM to default (in case parent had a handler)
        ::signal(SIGTERM, SIG_DFL);
        ::signal(SIGINT, SIG_DFL);

        // Shell remains for dock cmds that need env prefixes + redirection.
        // All interpolated paths must pass through shell_quote().
        ::execl("/bin/sh", "sh", "-c", cmd.c_str(), nullptr);
        ::_exit(127);  // exec failed
    }

    // ── Parent: register PID ────────────────────────────────────────────
    {
        std::lock_guard<std::mutex> lock(mtx_);
        pids_.insert(pid);
    }
    // Also set parent-side pgid (redundant with child's setpgid but handles race)
    ::setpgid(pid, pid);
    return pid;
#else
    // Windows: no process groups, use system() and return a sentinel PID.
    // Real PID tracking not available on Windows.
    int ret = std::system(cmd.c_str());
    return ret;
#endif
}

pid_t SubprocessGuard::fork_exec_argv(const std::vector<std::string>& argv) {
#ifndef _MSC_VER
    if (argv.empty() || argv[0].empty()) return -1;

    // Build argv pointer array BEFORE fork() so child runs only async-signal-safe calls.
    std::vector<char*> c_argv;
    c_argv.reserve(argv.size() + 1);
    for (const auto& s : argv) {
        c_argv.push_back(const_cast<char*>(s.c_str()));
    }
    c_argv.push_back(nullptr);

    pid_t pid = fork();
    if (pid < 0) return -1;

    if (pid == 0) {
        ::setpgid(0, 0);
        ::close(0);
        ::open("/dev/null", O_RDONLY);
        ::signal(SIGTERM, SIG_DFL);
        ::signal(SIGINT, SIG_DFL);

        ::execvp(c_argv[0], c_argv.data());
        ::_exit(127);
    }

    {
        std::lock_guard<std::mutex> lock(mtx_);
        pids_.insert(pid);
    }
    ::setpgid(pid, pid);
    return pid;
#else
    (void)argv;
    return -1;
#endif
}

int SubprocessGuard::wait_with_timeout(pid_t pid, int timeout_s) {
#ifndef _MSC_VER
    if (pid <= 0) return -1;

    using clock = std::chrono::steady_clock;
    auto deadline = (timeout_s > 0)
        ? clock::now() + std::chrono::seconds(timeout_s)
        : clock::time_point::max();  // no timeout

    int status = 0;
    for (;;) {
        pid_t wp = ::waitpid(pid, &status, WNOHANG);
        if (wp == pid) {
            // Child exited
            forget(pid);
            return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
        }
        if (wp < 0) {
            // Error (ECHILD = already reaped)
            forget(pid);
            return -1;
        }
        // wp == 0: still running

        if (clock::now() >= deadline) {
            // ── Timeout: escalate SIGTERM → SIGKILL ────────────────────
            std::cerr << "[TIMEOUT] PID " << pid
                      << " exceeded " << timeout_s << "s limit, sending SIGTERM\n";

            // Kill the entire process group (pid's pgid == pid)
            ::killpg(pid, SIGTERM);

            // Grace period: 5 seconds
            auto kill_deadline = clock::now() + std::chrono::seconds(5);
            for (;;) {
                wp = ::waitpid(pid, &status, WNOHANG);
                if (wp == pid || wp < 0) {
                    forget(pid);
                    return -1;  // exited after SIGTERM
                }
                if (clock::now() >= kill_deadline) break;
                ::usleep(100000);  // 100ms
            }

            // Still alive → SIGKILL
            std::cerr << "[TIMEOUT] PID " << pid
                      << " still alive, sending SIGKILL\n";
            ::killpg(pid, SIGKILL);
            ::waitpid(pid, &status, 0);  // reap zombie
            forget(pid);
            return -1;
        }

        ::usleep(200000);  // 200ms poll interval
    }
#else
    return -1;  // Windows: timeout not supported
#endif
}

void SubprocessGuard::forget(pid_t pid) {
    std::lock_guard<std::mutex> lock(mtx_);
    pids_.erase(pid);
}

void SubprocessGuard::kill_all() {
#ifndef _MSC_VER
    std::set<pid_t> to_kill;
    {
        std::lock_guard<std::mutex> lock(mtx_);
        to_kill = pids_;
    }
    if (to_kill.empty()) return;

    std::cerr << "[SubprocessGuard] Killing " << to_kill.size()
              << " remaining child process(es)\n";

    // SIGTERM first
    for (pid_t pid : to_kill) {
        ::killpg(pid, SIGTERM);
    }
    ::usleep(500000);  // 500ms grace

    // SIGKILL for survivors
    for (pid_t pid : to_kill) {
        // Check if still alive (kill(pid,0) returns 0 if process exists)
        if (::kill(pid, 0) == 0) {
            ::killpg(pid, SIGKILL);
        }
        // Reap zombie (non-blocking)
        int dummy;
        ::waitpid(pid, &dummy, WNOHANG);
    }

    {
        std::lock_guard<std::mutex> lock(mtx_);
        pids_.clear();
    }
#endif
}

size_t SubprocessGuard::active_count() const {
    std::lock_guard<std::mutex> lock(const_cast<std::mutex&>(mtx_));
    return pids_.size();
}

// =============================================================================
// Restart launch throttling — SCHEDULING ONLY (contract in DatasetRunner.h)
// =============================================================================

int fold_restart_return_codes(const std::vector<RestartResult>& results,
                              int fallback) {
    int ret = fallback;
    for (const auto& r : results) {
        if (r.ri == 0) ret = r.ret;        // canonical restart sets the base
        else if (r.ret != 0) ret = r.ret;  // any later failure overrides it
    }
    return ret;
}

int restart_concurrency_cap(int cpu_budget, int omp_per_worker,
                            int num_workers, int env_override) {
    if (env_override == 0) return 0;             // unlimited (legacy fan-out)
    if (env_override > 0)  return env_override;  // explicit operator cap
    if (cpu_budget <= 0)   return 1;             // unknown budget → serialize
    const int per_child =
        std::max(1, omp_per_worker) * std::max(1, num_workers);
    return std::max(1, cpu_budget / per_child);
}

// =============================================================================
// RMSD helpers — serial and symmetry-corrected (Hungarian) variants
// =============================================================================

// Munkres O(n³) optimal assignment via the potential method.
// Returns assignment[i] = j (row i → column j), minimizing Σ cost[i][assignment[i]].
static std::vector<int> munkres_solve(std::vector<std::vector<double>> a) {
    int n = (int)a.size();
    if (n == 0) return {};
    std::vector<double> u(n+1, 0.0), v(n+1, 0.0);
    std::vector<int> p(n+1, 0), way(n+1, 0);
    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(n+1, std::numeric_limits<double>::infinity());
        std::vector<bool> used(n+1, false);
        do {
            used[j0] = true;
            int i0 = p[j0], j1 = -1;
            double delta = std::numeric_limits<double>::infinity();
            for (int j = 1; j <= n; ++j) {
                if (!used[j]) {
                    double cur = a[i0-1][j-1] - u[i0] - v[j];
                    if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                    if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                }
            }
            for (int j = 0; j <= n; ++j) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else { minv[j] -= delta; }
            }
            j0 = j1;
        } while (p[j0] != 0);
        do { int j1 = way[j0]; p[j0] = p[j1]; j0 = j1; } while (j0);
    }
    std::vector<int> ans(n, -1);
    for (int j = 1; j <= n; ++j) if (p[j]) ans[p[j]-1] = j-1;
    return ans;
}

// Symmetry-corrected RMSD: find optimal element-type-grouped bijection between
// the docked pose and the crystal reference, then compute RMSD over that assignment.
// crystal / docked: element-labelled heavy-atom XYZ vectors.
// Exposed (non-static, declared in DatasetRunnerStats.h) so unit tests exercise
// the EXACT production symmetry metric rather than a duplicate.
float hungarian_rmsd(
    const std::vector<std::pair<std::string,std::array<float,3>>>& crystal,
    const std::vector<std::pair<std::string,std::array<float,3>>>& docked)
{
    if (crystal.empty() || docked.empty()) return -1.0f;
    std::set<std::string> elems;
    for (const auto& a : crystal) elems.insert(a.first);
    double total_sq = 0.0;
    int total_n = 0;
    for (const auto& el : elems) {
        std::vector<int> ci, di;
        for (int i = 0; i < (int)crystal.size(); ++i)
            if (crystal[i].first == el) ci.push_back(i);
        for (int i = 0; i < (int)docked.size(); ++i)
            if (docked[i].first == el) di.push_back(i);
        int n = (int)std::min(ci.size(), di.size());
        if (n == 0) continue;
        std::vector<std::vector<double>> cost(n, std::vector<double>(n));
        for (int i = 0; i < n; ++i) {
            const auto& dp = docked[di[i]].second;
            for (int j = 0; j < n; ++j) {
                const auto& cp = crystal[ci[j]].second;
                double dx = dp[0]-cp[0], dy = dp[1]-cp[1], dz = dp[2]-cp[2];
                cost[i][j] = dx*dx + dy*dy + dz*dz;
            }
        }
        auto asgn = munkres_solve(cost);
        for (int i = 0; i < n; ++i)
            if (asgn[i] >= 0) total_sq += cost[i][asgn[i]];
        total_n += n;
    }
    return (total_n > 0) ? static_cast<float>(std::sqrt(total_sq / total_n)) : -1.0f;
}

// Shared strict finite PDB XYZ decoder (LIB/PoseBust/PdbCoords.h) — same as
// PoseBust loaders so RMSD and PB consume identical coordinates.
static bool parse_pdb_xyz_span(const std::string& line, std::array<float,3>& xyz)
{
    return flexaids::pdb_coords::parse_xyz_span(line, xyz);
}

// Compute {serial-order RMSD, Hungarian RMSD, fail_reason} of the docked ligand
// in an emitted pose PDB against the crystal ligand heavy-atom coordinates.  The
// docked ligand is selected by CONECT membership (a position-independent
// fingerprint, immune to resSeq/resname collisions with retained cofactors);
// hydrogens (element token H/D/Du) are dropped to match the crystal heavy atoms.
// On any failure both RMSDs are -1 and fail_reason names why (ref_empty,
// pose_block_empty, count_mismatch, elem_mismatch, elem_order_mismatch); a bare
// sentinel without a reason was the 2026-08-22 bug (arms 8/9/10 wrote valid
// poses with all-RMSD=-1 and 0% success summaries).  Shared by the rank-0 RMSD
// report, the P4 best-of-N oracle-ceiling scan over all emitted cluster poses,
// and the authoritative elected-artifact recompute.
PoseRmsdOutcome compute_pose_ligand_rmsd(
    const std::string& pose_pdb,
    const std::vector<std::array<float,3>>& crystal_xyz,
    const std::vector<std::string>& crystal_elem,
    const std::string& pdb_id,
    bool warn)
{
    if (crystal_xyz.empty()) {
        // Bug 2026-08-22: this return used to be silent. A wholesale -1 wall
        // (arms 8/9/10: valid pose libraries, 0% summaries) is distinguishable
        // ONLY by reason codes, so the empty-reference path is now labelled.
        if (warn) {
            std::cerr << "  [RMSD-FAIL] " << pdb_id
                      << " crystal reference empty/unparseable — RMSD=-1"
                      << " (reason=ref_empty)\n";
        }
        return {-1.0f, -1.0f, "ref_empty"};
    }

    // Trailing element token (upper-first, rest lower: "C", "N", "Cl").
    auto get_elem_token = [](const std::string& line) -> std::string {
        size_t end = line.find_last_not_of(" \t\r\n");
        if (end == std::string::npos) return "X";
        size_t start = line.find_last_of(" \t", end);
        std::string tok = line.substr(start == std::string::npos ? 0 : start + 1,
                                      end - (start == std::string::npos
                                             ? static_cast<size_t>(-1) : start));
        if (tok.empty()) return "X";
        tok[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(tok[0])));
        for (size_t kk = 1; kk < tok.size(); ++kk)
            tok[kk] = static_cast<char>(std::tolower(static_cast<unsigned char>(tok[kk])));
        return tok;
    };
    auto elem_is_hydrogen = [&get_elem_token](const std::string& line) -> bool {
        std::string tok = get_elem_token(line);
        for (char& ch : tok) ch = static_cast<char>(std::tolower(
                                       static_cast<unsigned char>(ch)));
        return tok == "h" || tok == "d" || tok == "du";
    };

    // CONECT serials = docked-ligand fingerprint.
    std::set<long> conect_serials;
    {
        std::ifstream pf(pose_pdb);
        std::string l;
        while (std::getline(pf, l)) {
            if (l.compare(0, 6, "CONECT") != 0) continue;
            for (size_t c = 6; c + 1 <= l.size(); c += 5) {
                std::string tok = l.substr(c, std::min<size_t>(5, l.size() - c));
                try { conect_serials.insert(std::stol(tok)); } catch (...) {}
            }
        }
    }

    // docked: (serial, xyz, element)
    std::vector<std::tuple<long, std::array<float,3>, std::string>> docked;
    {
        std::ifstream pdb(pose_pdb);
        std::string pline;
        while (std::getline(pdb, pline)) {
            if (pline.size() < 54) continue;
            const bool is_atom = pline.compare(0,6,"HETATM") == 0 ||
                                 pline.compare(0,6,"ATOM  ") == 0;
            if (!is_atom) continue;
            long serial = 0;
            try { serial = std::stol(pline.substr(6, 5)); } catch (...) { continue; }
            bool selected;
            if (!conect_serials.empty()) {
                selected = conect_serials.count(serial) > 0;
            } else {
                if (pline.compare(0,6,"HETATM") != 0) { selected = false; }
                else {
                    int rs = 0;
                    try { rs = std::stoi(pline.substr(22,4)); } catch (...) {}
                    std::string rn = pline.substr(17,3);
                    while (!rn.empty() && rn.front()==' ') rn.erase(rn.begin());
                    while (!rn.empty() && rn.back() ==' ') rn.pop_back();
                    selected = (rs == 1 && rn.size() >= 2);
                }
            }
            if (!selected) continue;
            if (elem_is_hydrogen(pline)) continue;
            std::array<float,3> xyz{};
            if (!parse_pdb_xyz_span(pline, xyz)) continue;
            docked.push_back({serial, xyz, get_elem_token(pline)});
        }
    }
    std::sort(docked.begin(), docked.end(),
              [](const auto& a, const auto& b){ return std::get<0>(a) < std::get<0>(b); });

    std::vector<std::array<float,3>> pose_xyz;
    std::vector<std::string> pose_elem;
    pose_xyz.reserve(docked.size());
    pose_elem.reserve(docked.size());
    for (auto& d : docked) {
        pose_xyz.push_back(std::get<1>(d));
        pose_elem.push_back(std::get<2>(d));
    }
    if (pose_xyz.empty()) return {-1.0f, -1.0f, "pose_block_empty"};

    // Fail-closed whole-ligand heavy-atom count: no ±2 truncation (audit P0 #2).
    if (crystal_xyz.size() != pose_xyz.size()) {
        if (warn) {
            std::cerr << "  [WARN] RMSD atom count mismatch for " << pdb_id
                      << ": crystal=" << crystal_xyz.size()
                      << " pose(docked-ligand)=" << pose_xyz.size()
                      << " — setting RMSD=-1 (fail-closed; no truncation)\n";
        }
        return {-1.0f, -1.0f, "count_mismatch"};
    }
    if (crystal_elem.size() != crystal_xyz.size() ||
        pose_elem.size() != pose_xyz.size()) {
        if (warn) {
            std::cerr << "  [WARN] RMSD element vector length mismatch for "
                      << pdb_id << " — setting RMSD=-1\n";
        }
        return {-1.0f, -1.0f, "elem_mismatch"};
    }

    const int n = static_cast<int>(crystal_xyz.size());
    // Ordered direct RMSD requires per-index element identity (diagnostic path
    // when serial order matches chemical identity). Graph-valid automorphisms
    // remain a Python-side claim metric for SDF; C++ claim uses this fail-closed
    // ordered metric only when element sequences align.
    bool elements_aligned = true;
    for (int k = 0; k < n; ++k) {
        if (pose_elem[static_cast<size_t>(k)] !=
            crystal_elem[static_cast<size_t>(k)]) {
            elements_aligned = false;
            break;
        }
    }
    float rc = -1.0f;
    std::string reason = "none";
    if (elements_aligned) {
        double sum_sq = 0.0;
        for (int k = 0; k < n; k++) {
            double dx = pose_xyz[k][0] - crystal_xyz[k][0];
            double dy = pose_xyz[k][1] - crystal_xyz[k][1];
            double dz = pose_xyz[k][2] - crystal_xyz[k][2];
            sum_sq += dx * dx + dy * dy + dz * dz;
        }
        rc = static_cast<float>(std::sqrt(sum_sq / n));
    } else if (warn) {
        std::cerr << "  [WARN] ordered RMSD element sequence mismatch for "
                  << pdb_id << " — ordered RMSD=-1 (Hungarian diagnostic only)\n";
        reason = "elem_order_mismatch";
    }

    // Element-only Hungarian is diagnostic symmetry metric only — never success.
    float rh = -1.0f;
    {
        std::vector<std::pair<std::string,std::array<float,3>>> catoms, datoms;
        catoms.reserve(crystal_xyz.size());
        datoms.reserve(pose_xyz.size());
        for (size_t k = 0; k < crystal_xyz.size(); ++k)
            catoms.push_back({crystal_elem[k], crystal_xyz[k]});
        for (size_t k = 0; k < pose_xyz.size(); ++k)
            datoms.push_back({pose_elem[k], pose_xyz[k]});
        rh = hungarian_rmsd(catoms, datoms);
    }
    return {rc, rh, reason};
}

// ── v50 Lever 3 support: load a docked pose's ligand heavy-atom coordinates ──
// Extracts the docked ligand from an emitted pose PDB using the SAME
// CONECT-fingerprint selection and hydrogen-dropping rules as
// compute_pose_ligand_rmsd, but returns the coordinates/elements directly so two
// docked poses can be compared to each other (no crystal reference).  Atoms are
// sorted by serial for a deterministic order.  Returns true if ≥1 heavy atom was
// loaded.
// out_serial, when non-null, receives each retained atom's PDB serial in the same
// order as out_xyz. Needed to join a pose to the engine's <name>_ligtopo.json
// sidecar: bond[] holds INTERNAL indices that do not appear in a pose file, so the
// serial is the only key the two representations share.
static bool load_pose_ligand_coords(
    const std::string& pose_pdb,
    std::vector<std::array<float,3>>& out_xyz,
    std::vector<std::string>& out_elem,
    bool require_conect = false,
    std::vector<long>* out_serial = nullptr)
{
    out_xyz.clear();
    out_elem.clear();
    if (out_serial) out_serial->clear();

    auto get_elem_token = [](const std::string& line) -> std::string {
        size_t end = line.find_last_not_of(" \t\r\n");
        if (end == std::string::npos) return "X";
        size_t start = line.find_last_of(" \t", end);
        std::string tok = line.substr(start == std::string::npos ? 0 : start + 1,
                                      end - (start == std::string::npos
                                             ? static_cast<size_t>(-1) : start));
        if (tok.empty()) return "X";
        tok[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(tok[0])));
        for (size_t kk = 1; kk < tok.size(); ++kk)
            tok[kk] = static_cast<char>(std::tolower(static_cast<unsigned char>(tok[kk])));
        return tok;
    };
    auto elem_is_hydrogen = [&get_elem_token](const std::string& line) -> bool {
        std::string tok = get_elem_token(line);
        for (char& ch : tok) ch = static_cast<char>(std::tolower(
                                       static_cast<unsigned char>(ch)));
        return tok == "h" || tok == "d" || tok == "du";
    };

    std::set<long> conect_serials;
    {
        std::ifstream pf(pose_pdb);
        std::string l;
        while (std::getline(pf, l)) {
            if (l.compare(0, 6, "CONECT") != 0) continue;
            for (size_t c = 6; c + 1 <= l.size(); c += 5) {
                std::string tok = l.substr(c, std::min<size_t>(5, l.size() - c));
                try { conect_serials.insert(std::stol(tok)); } catch (...) {}
            }
        }
    }
    if (require_conect && conect_serials.empty()) return false;

    std::vector<std::tuple<long, std::array<float,3>, std::string>> docked;
    {
        std::ifstream pdb(pose_pdb);
        std::string pline;
        while (std::getline(pdb, pline)) {
            if (pline.size() < 54) continue;
            const bool is_atom = pline.compare(0,6,"HETATM") == 0 ||
                                 pline.compare(0,6,"ATOM  ") == 0;
            if (!is_atom) continue;
            long serial = 0;
            try { serial = std::stol(pline.substr(6, 5)); } catch (...) { continue; }
            bool selected;
            if (!conect_serials.empty()) {
                selected = conect_serials.count(serial) > 0;
            } else {
                if (pline.compare(0,6,"HETATM") != 0) { selected = false; }
                else {
                    int rs = 0;
                    try { rs = std::stoi(pline.substr(22,4)); } catch (...) {}
                    std::string rn = pline.substr(17,3);
                    while (!rn.empty() && rn.front()==' ') rn.erase(rn.begin());
                    while (!rn.empty() && rn.back() ==' ') rn.pop_back();
                    selected = (rs == 1 && rn.size() >= 2);
                }
            }
            if (!selected) continue;
            if (elem_is_hydrogen(pline)) continue;
            std::array<float,3> xyz{};
            if (!parse_pdb_xyz_span(pline, xyz)) continue;
            docked.push_back({serial, xyz, get_elem_token(pline)});
        }
    }
    std::sort(docked.begin(), docked.end(),
              [](const auto& a, const auto& b){ return std::get<0>(a) < std::get<0>(b); });

    out_xyz.reserve(docked.size());
    out_elem.reserve(docked.size());
    for (auto& d : docked) {
        out_xyz.push_back(std::get<1>(d));
        out_elem.push_back(std::get<2>(d));
        if (out_serial) out_serial->push_back(std::get<0>(d));
    }
    return !out_xyz.empty();
}

// Hungarian heavy-atom RMSD between two DOCKED poses (both in the same element
// alphabet).  Mirrors the symmetry-corrected path of compute_pose_ligand_rmsd
// but operates on two in-memory coordinate sets, so the v50 consensus scorer can
// compare cluster representatives across restarts without re-reading files or
// touching crystal coordinates.  Returns -1 on empty input or an atom-count
// mismatch greater than 2.
static float pose_pose_rmsd(
    const std::vector<std::array<float,3>>& xyz_a,
    const std::vector<std::string>& elem_a,
    const std::vector<std::array<float,3>>& xyz_b,
    const std::vector<std::string>& elem_b)
{
    if (xyz_a.empty() || xyz_b.empty()) return -1.0f;
    if (elem_a.size() != xyz_a.size() || elem_b.size() != xyz_b.size()) return -1.0f;
    if (std::abs(static_cast<int>(xyz_a.size()) -
                 static_cast<int>(xyz_b.size())) > 2) return -1.0f;
    std::vector<std::pair<std::string,std::array<float,3>>> a, b;
    a.reserve(xyz_a.size());
    b.reserve(xyz_b.size());
    for (size_t k = 0; k < xyz_a.size(); ++k) a.push_back({elem_a[k], xyz_a[k]});
    for (size_t k = 0; k < xyz_b.size(); ++k) b.push_back({elem_b[k], xyz_b[k]});
    return hungarian_rmsd(a, b);
}

// ── Level-3 H(ω) vibrational-entropy diagnostic over emitted cluster poses ──
// Gated by FLEXAIDDS_HVIB=1 (default OFF).  Mirrors the per-generation [HVIB]
// monitor in gaboom.cpp, but runs POST-GA: DatasetRunner drives the docking
// binary as a subprocess and has no in-process FA atoms[] array, so each cluster
// representative's ligand conformation is read back from its emitted pose PDB
// (via load_pose_ligand_coords) instead of re-materialised from a chromosome.
//
// For the top-N emitted reps (ranked by REMARK CF ascending; rank 0 = best CF)
// it builds a Cartesian ANM over the ligand heavy atoms (tencm::build_from_ligand
// reads only coor[] + element), harvests the positive eigenvalues, and pools them
// into the population vibrational-entropy collapse metrics.  Eigenvalues never
// enter CF or selection — purely diagnostic.
struct HvibColumns {
    float H_rep_rank0 = 0.0f;  // H(ω) of rank-0 (best-CF) rep, computed individually
    float H_pop       = 0.0f;  // pooled population vibrational entropy H(ω)
    float H_rep_mean  = 0.0f;  // mean per-rep vibrational entropy
    float D_vib       = 0.0f;  // inter-rep vibrational divergence
    int   n_reps      = 0;     // contributing reps
    // Coordinate basis the ligand ENM was assembled in, READ BACK from the model
    // rather than assumed. Two bases exist (tencm.h: Basis::Cartesian from
    // build_from_ligand, Basis::Torsional from build_from_ligand_torsional) and
    // their entropies are NOT interchangeable: Cartesian is 3N with six
    // rigid-body modes stripped by a cutoff, torsional is dihedral DOFs with no
    // null space, and a dS_vib cycle mixing them is not a differential. Until
    // this field existed, every emitted row was Cartesian with nothing recording
    // it, so a future torsional run would have been indistinguishable in the CSV
    // from the 2,572 Cartesian cells already on disk.
    // Values: "cartesian" | "torsional" | "none" (no model built). There is
    // deliberately NO "mixed": reps that disagree are refused loudly rather than
    // given a category, because a mixture is structurally impossible today and a
    // value for it would be a state that can never occur.
    std::string basis = "none";
};

struct PoseHvibColumns {
    float H_vib = 0.0f;
    int n_modes = 0;
    bool ok = false;
    std::string error;
};

// ─── ligand-topology sidecar ────────────────────────────────────────────────
// The engine writes <CODE>_ligtopo.json beside <CODE>_INI.pdb at dock time
// (top.cpp), carrying its OWN flexbond DOF list and the ligand bond graph keyed by
// PDB serial. Without it a post-hoc reader cannot build the torsional model at
// all: recs, rec[0..2] and bond[] do not survive into a pose PDB, so the torsional
// builder would see zero DOFs and refuse for every ligand -- a false "all ligands
// are rigid" null.
//
// Poses live at <target>/<CODE>_<N>.pdb and <target>/rN/<CODE>_<N>.pdb, so look in
// the pose's own directory and then its parent.
static std::string find_ligtopo_sidecar(const std::string& pose_path)
{
    // MATCH BY IDENTITY, NOT BY "first file that looks right". The earlier
    // version returned the first *_ligtopo.json that std::filesystem happened to
    // yield, in unspecified order. Ligand PDB serials are assigned per run and
    // REUSED across targets (90001, 90002, ...), so another target's graph joins
    // to this pose without any key collision -- a wrong bond tree that reports
    // success. The pose is <CODE>_<rank>.pdb, so require exactly
    // <CODE>_ligtopo.json. Found by external audit.
    const std::string stem = fs::path(pose_path).stem().string();
    const std::size_t us  = stem.rfind('_');
    if (us == std::string::npos || us == 0) return std::string();
    const std::string want = stem.substr(0, us) + "_ligtopo.json";

    std::error_code ec;
    fs::path dir = fs::path(pose_path).parent_path();
    for (int up = 0; up < 2 && !dir.empty(); ++up) {
        // 1. Identity match preferred.
        const fs::path cand = dir / want;
        if (fs::exists(cand, ec)) return cand.string();

        // 2. Fallback: accept a *_ligtopo.json ONLY IF IT IS UNIQUE here. The
        //    hazard the identity match exists to stop is picking one of SEVERAL
        //    candidates by directory-iteration order, which can bind another
        //    target's graph to this pose (serials are reused across targets). A
        //    single candidate cannot be the wrong one by that mechanism. Strict
        //    identity alone was too narrow: it refused a valid, uniquely-named
        //    sidecar and turned a working torsional run into status=fail --
        //    measured, 1YGC went ok/11 modes -> fail/0 modes.
        //    Two or more candidates still refuse rather than guess.
        std::vector<std::string> found;
        for (const auto& e : fs::directory_iterator(dir, ec)) {
            if (ec) break;
            const std::string fn = e.path().filename().string();
            if (fn.size() > 13 &&
                fn.compare(fn.size() - 13, 13, "_ligtopo.json") == 0)
                found.push_back(e.path().string());
        }
        if (found.size() == 1) return found[0];
        if (found.size() > 1) {
            std::cerr << "  [LIGTOPO] " << found.size() << " sidecars in "
                      << dir.string() << " and none named " << want
                      << "; refusing to guess\n";
            return std::string();
        }
        dir = dir.parent_path();
    }
    return std::string();
}

// Build node-space topology by joining the sidecar's PDB serials to the pose's
// retained heavy atoms. Returns false and leaves topo empty when the join is not
// exact -- a partial join would silently drop DOFs and produce a smaller spectrum
// that still looks like a measurement.
static bool load_ligtopo(const std::string& sidecar_path,
                         const std::vector<long>& serials,
                         tencm::TorsionalENM::LigandTopology& topo,
                         int* n_flexbonds_out,
                         std::string* err)
{
    topo.rot_bonds.clear();
    topo.adjacency.clear();
    std::ifstream f(sidecar_path);
    if (!f) { if (err) *err = "sidecar unreadable"; return false; }
    std::stringstream ss; ss << f.rdbuf();
    json::Value root = json::parse(ss.str());
    if (root.is_null()) { if (err) *err = "sidecar not parseable"; return false; }

    // Schema gate. Without it any JSON object with the right key names is
    // accepted, including a future v2 whose fields mean something else.
    const std::string schema = root["schema"].as_string("");
    if (schema != "flexaidds_ligand_topology_v1") {
        if (err) *err = "sidecar schema is '" + schema +
                        "', expected flexaidds_ligand_topology_v1";
        return false;
    }
    // n_flexbonds is REQUIRED, not optional. It was read with a -1 fallback and
    // the caller's DOF cross-check is written `if (n_flexbonds >= 0 && ...)`, so
    // a sidecar missing the field silently disabled the very check that catches a
    // mismatched graph. Found by external audit.
    const int n_fb = root["n_flexbonds"].as_int(-1);
    if (n_fb < 0) {
        if (err) *err = "sidecar has no n_flexbonds; the DOF cross-check cannot run";
        return false;
    }
    if (n_flexbonds_out) *n_flexbonds_out = n_fb;

    std::map<long,int> node_of;
    for (std::size_t i = 0; i < serials.size(); ++i)
        node_of[serials[i]] = static_cast<int>(i);
    topo.adjacency.assign(serials.size(), {});

    // FULL COVERAGE IS REQUIRED, and this is the subtle one. A pose atom with no
    // entry in the sidecar keeps an EMPTY adjacency row, which does not fail --
    // it silently truncates the downstream traversal in the Jacobian, so that
    // atom and everything beyond it stop moving with their torsion. The spectrum
    // is then computed over a different molecule than the one docked, and still
    // reports success. Every retained pose node must be covered.
    // Found by external audit.
    const json::Value& atoms_j = root["atoms"];
    std::vector<char> covered(serials.size(), 0);
    for (std::size_t i = 0; i < atoms_j.size(); ++i) {
        const long sn = static_cast<long>(atoms_j[i]["number"].as_int(-1));
        auto it = node_of.find(sn);
        if (it == node_of.end()) continue;          // hydrogen or not retained
        covered[static_cast<std::size_t>(it->second)] = 1;
        const json::Value& bl = atoms_j[i]["bond"];
        for (std::size_t b = 0; b < bl.size(); ++b) {
            auto jt = node_of.find(static_cast<long>(bl[b].as_int(-1)));
            if (jt != node_of.end())
                topo.adjacency[static_cast<std::size_t>(it->second)].push_back(jt->second);
        }
    }
    const std::size_t n_missing =
        static_cast<std::size_t>(std::count(covered.begin(), covered.end(), char(0)));
    if (n_missing != 0) {
        if (err) *err = "sidecar covers " +
                        std::to_string(serials.size() - n_missing) + " of " +
                        std::to_string(serials.size()) +
                        " pose heavy atoms; an uncovered atom truncates the "
                        "torsion's moving set without failing";
        topo.adjacency.clear();
        return false;
    }

    const json::Value& dofs = root["dofs"];
    for (std::size_t i = 0; i < dofs.size(); ++i) {
        auto p = node_of.find(static_cast<long>(dofs[i]["rec0_number"].as_int(-1)));
        auto d = node_of.find(static_cast<long>(dofs[i]["rec1_number"].as_int(-1)));
        if (p == node_of.end() || d == node_of.end()) {
            if (err) *err = "sidecar DOF references an atom absent from the pose";
            topo.rot_bonds.clear();
            return false;                            // exact join or nothing
        }
        topo.rot_bonds.push_back({p->second, d->second});
    }
    // The sidecar must be internally consistent before the caller compares it to
    // what the builder assembled.
    if (static_cast<int>(topo.rot_bonds.size()) != n_fb) {
        if (err) *err = "sidecar declares n_flexbonds=" + std::to_string(n_fb) +
                        " but lists " + std::to_string(topo.rot_bonds.size()) +
                        " dofs";
        topo.rot_bonds.clear();
        return false;
    }
    return true;
}

// basis_out, when non-null, receives the coordinate basis the ligand ENM was
// actually assembled in, READ BACK from the model via TorsionalENM::basis().
// Deliberately not a named constant: two builders exist with non-interchangeable
// spectra, and a hardcoded "cartesian" here would be a field that cannot vary --
// the exact defect this column exists to prevent. Reading it from the model means
// the emitted value tracks the builder automatically if the call below changes.
static std::vector<double> compute_pose_eigenvalues(
    const std::string& pose_path, std::string* error = nullptr,
    std::string* basis_out = nullptr)
{
    std::vector<std::array<float,3>> xyz;
    std::vector<std::string> elem;
    std::vector<long> serial;
    if (!load_pose_ligand_coords(pose_path, xyz, elem, true, &serial)) {
        if (error) *error = "no CONECT-defined ligand heavy atoms in elected pose";
        return {};
    }
    if (xyz.size() < 3) {
        if (error) *error = "ligand ANM requires at least three heavy atoms";
        return {};
    }

    std::vector<atom> latoms(xyz.size());
    for (size_t k = 0; k < xyz.size(); ++k) {
        latoms[k] = atom{};
        latoms[k].coor[0] = xyz[k][0];
        latoms[k].coor[1] = xyz[k][1];
        latoms[k].coor[2] = xyz[k][2];
        std::strncpy(latoms[k].element, elem[k].c_str(),
                     sizeof(latoms[k].element) - 1);
    }

    try {
        tencm::TorsionalENM ligand_enm;

        // BASIS SELECTION. Default is the Cartesian ligand ANM, unchanged, so
        // every stored result reproduces. FLEXAIDDS_TENCOM_BASIS=torsional opts
        // into the internal-coordinate model, which requires the engine's DOF list
        // from the <CODE>_ligtopo.json sidecar -- the atom array built below holds
        // coordinates and element only, and the torsional builder handed such an
        // array would find zero DOFs and refuse for every ligand, which reads as
        // "all ligands are rigid" rather than as a missing input. So a requested
        // torsional build with no sidecar is a hard ERROR, never a silent
        // fallback to Cartesian: falling back would emit a Cartesian number under
        // a run the operator believes is torsional.
        const char* basis_env = std::getenv("FLEXAIDDS_TENCOM_BASIS");
        const bool want_torsional =
            (basis_env != nullptr && std::strcmp(basis_env, "torsional") == 0);
        const char* expected_basis = want_torsional ? "torsional" : "cartesian";

        if (want_torsional) {
            const std::string sc = find_ligtopo_sidecar(pose_path);
            if (sc.empty()) {
                if (error) *error = "FLEXAIDDS_TENCOM_BASIS=torsional but no "
                                    "<CODE>_ligtopo.json sidecar beside the pose";
                return {};
            }
            tencm::TorsionalENM::LigandTopology topo;
            int n_flexbonds = -1;
            std::string terr;
            if (!load_ligtopo(sc, serial, topo, &n_flexbonds, &terr)) {
                if (error) *error = "ligand topology sidecar unusable: " + terr;
                return {};
            }
            ligand_enm.build_from_ligand_torsional(
                xyz.data(), static_cast<int>(xyz.size()), topo);
            // Cross-check the two independent DOF counts. n_flexbonds is the
            // engine's own count written at dock time; n_torsion_dofs() is what
            // the builder actually assembled. Disagreement means the sidecar and
            // the model perceive different coordinates, so the entropy would not
            // be comparable to the search that produced the pose.
            if (n_flexbonds >= 0 && ligand_enm.n_torsion_dofs() != n_flexbonds) {
                std::cerr << "  [LIGTOPO-MISMATCH] " << pose_path
                          << ": sidecar n_flexbonds=" << n_flexbonds
                          << " but builder assembled "
                          << ligand_enm.n_torsion_dofs() << " DOFs\n";
                if (error) *error = "ligand DOF count mismatch (sidecar vs builder)";
                return {};
            }
        } else {
            ligand_enm.build_from_ligand(latoms.data(), 0,
                                         static_cast<int>(latoms.size()));
        }

        if (!ligand_enm.is_built()) {
            // For the torsional path this is the DEGENERATE case, not a failure:
            // the builder refuses below 2 rotatable bonds because a 32-bin Shannon
            // entropy is undefined over an empty spectrum and identically 0 over
            // one mode. Reported distinctly so it cannot be read as a broken model.
            if (error) *error = want_torsional
                ? "ligand has fewer than 2 rotatable bonds; torsional spectrum "
                  "is degenerate and was refused"
                : "ligand tENCoM model did not build";
            return {};
        }
        // CHOICE 1 (LP, 2026-09-08): write the expectation down AND ask the model,
        // then validate they agree. Either alone is weaker. The literal below is a
        // DECLARATION of what the call above is supposed to produce; basis() is the
        // measurement. Today they can only agree -- but the day someone swaps
        // build_from_ligand for build_from_ligand_torsional here without touching
        // the declaration, this says so instead of emitting a confident wrong label.
        // That is the whole failure mode this column exists to prevent, applied to
        // the column itself.
        const char* actual_basis   =
            (ligand_enm.basis() == tencm::TorsionalENM::Basis::Torsional)
            ? "torsional" : "cartesian";
        if (std::strcmp(expected_basis, actual_basis) != 0) {
            std::cerr << "  [BASIS-MISMATCH] " << pose_path
                      << ": caller declared '" << expected_basis
                      << "' but the assembled model reports '" << actual_basis
                      << "'. The builder changed without its caller. Refusing to "
                         "emit an entropy whose basis is not the declared one.\n";
            if (error) *error = "ligand ENM basis mismatch (declared vs assembled)";
            if (basis_out) *basis_out = "MISMATCH";
            return {};
        }
        if (basis_out) *basis_out = actual_basis;
        // Cartesian ANM contains six rigid-body null modes plus any additional
        // disconnected-network nullspace. Remove numerical remnants relative to
        // the spectrum scale instead of treating tiny positive roundoff as motion.
        //
        // This reasoning, and the max(1e-10, lam_max*1e-8) rule that implements
        // it, used to live in an inline copy here and a second copy in
        // ligand_tencom_pose.cpp -- while FOUR other consumers used a bare
        // `> 0.0` that removes none of them. Consolidated into ONE
        // implementation so the rule cannot drift again; n_dropped/n_expected
        // additionally make the disconnected-network case LOUD rather than
        // silently absorbed into the entropy.
        int n_dropped = 0, n_expected = 0;
        std::vector<double> eigs =
            ligand_enm.vibrational_eigenvalues(&n_dropped, &n_expected);
        if (eigs.empty() && error) *error = "Eigen returned no positive modes";
        return eigs;
    } catch (const std::exception& exc) {
        if (error) *error = exc.what();
    } catch (...) {
        if (error) *error = "unknown tENCoM/Eigen failure";
    }
    return {};
}

static PoseHvibColumns compute_pose_hvib(const std::string& pose_path)
{
    PoseHvibColumns out;
    std::vector<double> eigs = compute_pose_eigenvalues(pose_path, &out.error);
    if (eigs.empty()) return out;
    const vibentropy::VibEntropyResult entropy =
        vibentropy::compute_vib_entropy_collapse({eigs});
    out.H_vib = static_cast<float>(entropy.H_pop);
    out.n_modes = static_cast<int>(eigs.size());
    out.ok = true;
    return out;
}

static HvibColumns compute_target_hvib(const std::vector<std::string>& all_prefixes,
                                       int top_n = 10)
{
    HvibColumns out;

    // Pool every emitted cluster pose across all restart prefixes, tagged with its
    // REMARK CF so we can rank by CF ascending (rank 0 = best CF).
    struct PosePath { std::string path; float cf; };
    std::vector<PosePath> pool;
    for (const auto& pfx : all_prefixes) {
        for (const auto& head : enumerate_emitted_cluster_heads(pfx)) {
            const std::string& cand = head.path;
            float cf = std::numeric_limits<float>::infinity();
            std::ifstream pf(cand);
            std::string   pl;
            while (std::getline(pf, pl)) {
                auto pos = pl.find("REMARK CF=");
                if (pos != std::string::npos) {
                    try { cf = std::stof(pl.substr(pos + 10)); } catch (...) {}
                    break;
                }
            }
            pool.push_back({cand, cf});
        }
    }
    if (pool.empty()) return out;

    std::sort(pool.begin(), pool.end(),
              [](const PosePath& a, const PosePath& b){ return a.cf < b.cf; });
    if (static_cast<int>(pool.size()) > top_n) pool.resize(top_n);

    // Build the per-rep eigenvalue arrays (positive eigenvalues only).
    std::vector<std::vector<double>> rep_eigs;
    rep_eigs.reserve(pool.size());
    for (size_t i = 0; i < pool.size(); ++i) {
        std::string pose_basis;
        std::vector<double> eigs =
            compute_pose_eigenvalues(pool[i].path, nullptr, &pose_basis);
        // A declared-vs-assembled basis mismatch must REFUSE THE TARGET, not skip
        // one rep. The helper already returns empty on mismatch, so a bare
        // `continue` would drop that pose and leave the target looking merely
        // rep-poor -- a loud check failing quietly one level up, which is the
        // failure shape this whole column exists to catch.
        if (pose_basis == "MISMATCH") {
            std::cerr << "  [BASIS-MISMATCH] refusing target: " << pool[i].path
                      << " reported a basis its caller did not declare.\n";
            return {};
        }
        if (eigs.empty()) continue;
        // CHOICE 2 (LP, 2026-09-08): take the basis from the FIRST rep and assert
        // the rest match, rather than inventing a "mixed" value. Every rep in a
        // target goes through the same function in the same process, so a mixture
        // is structurally impossible today -- which makes a "mixed" branch a gate
        // that can never fire, the exact thing this codebase keeps getting wrong.
        // An assertion costs the same and fails LOUDLY if the impossible becomes
        // possible, instead of silently pooling two coordinate systems.
        if (out.basis == "none") {
            out.basis = pose_basis;
        } else if (out.basis != pose_basis) {
            std::cerr << "  [BASIS-MISMATCH] pooled reps disagree: '"
                      << out.basis << "' vs '" << pose_basis
                      << "'. Pooled vibrational entropy would sum spectra from two "
                         "coordinate systems; refusing.\n";
            return {};
        }
        if (i == 0) {
            const vibentropy::VibEntropyResult rank0 =
                vibentropy::compute_vib_entropy_collapse({eigs});
            out.H_rep_rank0 = static_cast<float>(rank0.H_pop);
        }
        rep_eigs.push_back(std::move(eigs));
    }
    if (rep_eigs.empty()) return out;
    vibentropy::VibEntropyResult hvib =
        vibentropy::compute_vib_entropy_collapse(rep_eigs);
    out.H_pop      = static_cast<float>(hvib.H_pop);
    out.H_rep_mean = static_cast<float>(hvib.H_rep_mean);
    out.D_vib      = static_cast<float>(hvib.D_vib);
    out.n_reps     = hvib.n_reps;
    return out;
}

// Frequency-gated cluster selection (v24 Fix B).
// The min-CF rule frequently picks a deeper-but-wrong "off-native CF minimum"
// (the near-native cluster is almost always the runner-up, idx=1). The emitted
// REMARK already carries each cluster's population (Frequency:) — fitness
// sharing / entropy favour broad, populated minima as near-native. This helper:
//   1. parses CF= and Frequency: from each emitted benchmark pose,
//   2. drops degenerate poses (CF≈0 = unscored / empty emission),
//   3. prefers the pool of populated clusters (freq>1) when any exist,
//      falling back to all scored poses when the GA collapsed to singletons,
//   4. returns the min-CF pose within the chosen pool.
// Simulation on v23 arm A lifts near-native agreement from 31/52 to 42/52.
// Returns {path, cf}; path empty if no pose file is found.
static std::pair<std::string,float> select_pose_freq_gated(const std::string& out_prefix)
{
    struct PoseInfo { std::string path; float cf; int freq; };
    std::vector<PoseInfo> poses;
    for (const auto& head : enumerate_emitted_cluster_heads(out_prefix)) {
        const std::string& cand = head.path;
        float cf = std::numeric_limits<float>::infinity();
        int   freq = 1;
        bool  have_cf = false;
        std::ifstream pf(cand);
        std::string pl;
        while (std::getline(pf, pl)) {
            if (!have_cf && pl.find("REMARK CF=") != std::string::npos) {
                auto p2 = pl.find("CF=");
                if (p2 != std::string::npos) {
                    try { cf = std::stof(pl.substr(p2 + 3)); have_cf = true; }
                    catch (...) {}
                }
            } else if (pl.find("Frequency:") != std::string::npos) {
                auto p2 = pl.find("Frequency:");
                try { freq = std::stoi(pl.substr(p2 + 10)); } catch (...) {}
            }
        }
        if (!have_cf || !std::isfinite(cf)) continue;
        poses.push_back({cand, cf, freq});
    }
    if (poses.empty())
        return {std::string(), std::numeric_limits<float>::infinity()};

    // Drop degenerate (CF≈0, unscored) poses unless that empties the set.
    std::vector<const PoseInfo*> scored;
    for (const auto& p : poses)
        if (std::fabs(p.cf) > 1e-9f) scored.push_back(&p);
    std::vector<const PoseInfo*> pool;
    if (!scored.empty()) pool = scored;
    else for (const auto& p : poses) pool.push_back(&p);

    // Prefer populated clusters (freq>1); fall back to all when GA collapsed.
    std::vector<const PoseInfo*> populated;
    for (const auto* p : pool)
        if (p->freq > 1) populated.push_back(p);
    const std::vector<const PoseInfo*>& chosen = populated.empty() ? pool : populated;

    const PoseInfo* best = chosen.front();
    for (const auto* p : chosen)
        if (p->cf < best->cf) best = p;
    return {best->path, best->cf};
}

// Multi-restart pooled Fix B: same frequency-gate + min-CF logic applied across
// ALL restart prefixes simultaneously. Each restart contributes every retained
// benchmark pose.
// under its own prefix; the combined pool is treated as a single ensemble — a
// larger, more diverse set for Fix B to select from (v25 multi-restart pooling).
static std::pair<std::string,float> select_pose_freq_gated_pooled(
        const std::vector<std::string>& prefixes,
        int seed_elitism_override = -1,  // -1=ProtocolConfig default, 0=force off, 1=force on
        bool cf_window_selector = false, // Fix A: CF-window gate (see header member)
        const flexaids::ProtocolConfig* protocol = nullptr,
        double dock_temperature_K = 0.0)  // dock TEMPER / DockingConfig::temperature
{
    // Pose-selector knobs come from ProtocolConfig (env adapter). Prefer a
    // caller-supplied snapshot (DatasetRunner::protocol_cfg_); fall back to a
    // fresh from_env() for standalone / legacy call sites.
    const flexaids::ProtocolConfig local_proto =
        protocol ? flexaids::ProtocolConfig{} : flexaids::ProtocolConfig::from_env();
    const flexaids::ProtocolConfig& proto = protocol ? *protocol : local_proto;

    // ── Cluster-head election (Morency / 3Dsig 2017 FlexAIDdS ranking) ─────
    //
    // Production arithmetic is ALWAYS log-domain SoftBeta free energy
    // (SoftBetaFreeEnergy.h):
    //   G̃ = E_min − T · ln Σ_i exp(−(E_i − E_min)/T)   == H̃ − T·S̃
    // when FLEXAIDDS_SOFTBETA_ELECTION / FLEXAIDDS_ELECTION_SHANNON_F is ON.
    //
    // When Softβ is OFF (default), elect pure CF rank-0 (min finite head CF).
    // The legacy Z·exp(−αH)·log1p(N) composite with τ=0.592 is **removed** —
    // it mixed unit scales and is not a free-energy ranking objective.
    // Candidates with NaN/Inf CF or G̃ are rejected (fail-closed).
    //
    // Soft-β convention: T is dock soft temperature (β = 1/T), CF is the
    // contact-function scoring proxy in arbitrary units — NOT physical k_B·T.
    // Softβ only reorders already-clustered heads; it cannot create ≤2 Å poses
    // if BCR=0.
    //
    // Member CFs: .mcf sidecar from cluster.cpp; else head CF only (S̃=0, G̃=CF).
    const bool use_shannon_G = proto.election_shannon_free_energy;
    const bool include_singletons =
        proto.election_include_singletons || proto.election_v135 || use_shannon_G;
    // Soft-β T priority (3Dsig / FlexAID soft-β, β=1/T, CF a.u.):
    //   1. FLEXAIDDS_ELECTION_SOFT_T (env override)
    //   2. dock TEMPER / DockingConfig::temperature (same T as the dock)
    //   3. (legacy ZH only) FLEXAIDDS_ELECTION_SCORE_TAU
    //   4. 298 K fallback
    // Shared resolve helper (SoftBetaFreeEnergy.h) for identity with unit tests.
    const char* soft_T_source = "fallback";
    double soft_T = 298.0;
    if (proto.election_soft_T > 0.0) {
        soft_T = proto.election_soft_T;
        soft_T_source = "env";
    } else if (dock_temperature_K > 0.0) {
        soft_T = dock_temperature_K;
        soft_T_source = "dock";
    } else if (!use_shannon_G && proto.election_score_tau > 0.0) {
        soft_T = proto.election_score_tau;
        soft_T_source = "env";  // SCORE_TAU is also an env knob (legacy ZH only)
    } else {
        soft_T = flexaids::soft_beta::resolve_soft_T(
            /*election_soft_T_env=*/0.0,
            /*dock_temperature_K=*/0.0,
            /*fallback_K=*/298.0);
        soft_T_source = "fallback";
    }
    soft_T = std::max(soft_T, 1e-6);

    if (use_shannon_G) {
        fprintf(stderr,
                "[SOFTBETA-ELECT] Softβ S1 ON: elect by log-domain Ĝ=Emin−T·ln Z "
                "over clustered heads (not sampling; cannot fix BCR=0): "
                "T=%.4f source=%s (soft-β CF a.u., not k_B·T) include_singletons=%d\n",
                soft_T, soft_T_source, include_singletons ? 1 : 0);
        fprintf(stderr,
                "[3DSIG-RANK] elect by G̃=H̃−T·S̃ (SoftBetaFreeEnergy.h): "
                "T=%.4f source=%s (soft-β, CF a.u.) include_singletons=%d\n",
                soft_T, soft_T_source, include_singletons ? 1 : 0);
    } else {
        fprintf(stderr,
                "[SOFTBETA-ELECT] Softβ S1 OFF (default): elect min finite head CF "
                "(CF rank-0). Legacy exp(−CF/0.592) ZH composite is removed. "
                "Opt in Softβ with FLEXAIDDS_SOFTBETA_ELECTION=1\n");
    }

    struct PoseInfo {
        std::string path;
        float cf;
        int   freq;
        std::vector<float> member_cfs;   // app_evalue for each cluster member
        bool  is_seed;
        int   restart;                   // restart index that emitted this pose (-1 = seed)
    };

    // Parse "REMARK CF=" and "Frequency:" from a pose PDB.
    // Also reads the .mcf sidecar (one app_evalue per line) if present.
    // Returns false if no finite CF could be read.
    auto parse_pose = [](const std::string& cand, float& cf, int& freq,
                         std::vector<float>& member_cfs) -> bool {
        cf = std::numeric_limits<float>::infinity();
        freq = 1;
        bool have_cf = false;
        std::ifstream pf(cand);
        std::string pl;
        while (std::getline(pf, pl)) {
            if (!have_cf && pl.find("REMARK CF=") != std::string::npos) {
                auto p2 = pl.find("CF=");
                if (p2 != std::string::npos) {
                    try { cf = std::stof(pl.substr(p2 + 3)); have_cf = true; }
                    catch (...) {}
                }
            } else if (pl.find("Frequency:") != std::string::npos) {
                auto p2 = pl.find("Frequency:");
                try { freq = std::stoi(pl.substr(p2 + 10)); } catch (...) {}
            }
        }
        if (!have_cf || !std::isfinite(cf)) return false;
        // Read .mcf sidecar: one app_evalue per line (head first, then members).
        // Written by cluster.cpp immediately after write_pdb().
        {
            std::string mcf = cand;
            if (mcf.size() > 4 && mcf.substr(mcf.size() - 4) == ".pdb")
                mcf = mcf.substr(0, mcf.size() - 4) + ".mcf";
            std::ifstream mf(mcf);
            if (mf.is_open()) {
                std::string ml;
                while (std::getline(mf, ml)) {
                    try {
                        float v = std::stof(ml);
                        if (std::isfinite(v)) member_cfs.push_back(v);
                    } catch (...) {}
                }
            }
        }
        return true;
    };

    // Soft-β free energy via shared SoftBetaFreeEnergy.h (≡ cluster ACF /
    // BindingMode classic G̃). G̃ lower is better — elect min G̃.
    // Returns +∞ for NaN/Inf heads so they are rejected during election.
    auto soft_free_energy = [&](const PoseInfo& p, double& H_out, double& S_out) -> double {
        H_out = std::numeric_limits<double>::quiet_NaN();
        S_out = std::numeric_limits<double>::quiet_NaN();
        if (!std::isfinite(p.cf)) {
            return std::numeric_limits<double>::infinity();
        }
        std::vector<double> energies;
        if (!p.member_cfs.empty()) {
            energies.reserve(p.member_cfs.size());
            for (float e : p.member_cfs)
                if (std::isfinite(e)) energies.push_back(static_cast<double>(e));
        }
        if (energies.empty()) {
            // No members: singleton head — S̃=0, G̃=CF (matches paper for N=1).
            energies.push_back(static_cast<double>(p.cf));
        }
        const auto fe = flexaids::soft_beta::free_energy(energies, soft_T);
        if (!std::isfinite(fe.G)) {
            return std::numeric_limits<double>::infinity();
        }
        H_out = fe.H;
        S_out = fe.S;
        return fe.G;
    };

    // CF rank-0 (Softβ OFF): lower finite head CF wins. NaN/Inf rejected.
    auto score_cf_rank0 = [](const PoseInfo& p) -> double {
        if (!std::isfinite(p.cf))
            return std::numeric_limits<double>::infinity();
        return static_cast<double>(p.cf);
    };

    std::vector<PoseInfo> poses;
    for (size_t ri = 0; ri < prefixes.size(); ++ri) {
        const auto& out_prefix = prefixes[ri];
        // Shared CF/DP + FO dual-suffix enumeration (see enumerate_emitted_cluster_heads).
        for (const auto& head : enumerate_emitted_cluster_heads(out_prefix)) {
            float cf; int freq; std::vector<float> mcfs;
            if (!parse_pose(head.path, cf, freq, mcfs)) continue;
            poses.push_back({head.path, cf, freq, std::move(mcfs), /*is_seed=*/false,
                             /*restart=*/static_cast<int>(ri)});
        }
    }

    // ── FLEXAIDDS_POOLED_ELECTION=mincf: plain min-CF over the pooled set ───
    // Lane B's elector (b) — the 45.3/84 row against the engine's own 40.0/84
    // on three 84-target Astex arms. `poses` above already spans EVERY pooled
    // restart prefix, so this changes the election OBJECTIVE and nothing about
    // its SCOPE; see pooled_election.h for why that distinction is the whole
    // point of the flag and for the measurement that establishes pooling was
    // never off.
    //
    // Placed HERE, before the seed block, deliberately and for two reasons:
    //   1. it bypasses the frequency gate, seed-anchored elitism, macro-cluster
    //      consensus demotion and the Softbeta branch below — those ARE the
    //      objective being replaced, so short-circuiting past them is the
    //      change, not a shortcut around it;
    //   2. `_INI.pdb` seeds are built below and are absent from `poses` (the
    //      enumerator matches digit-only rank suffixes), so a crystal seed
    //      cannot win a min-CF election. That would be an oracle leak, and it
    //      is prevented structurally rather than by a check that could rot.
    // Sentinels (CF >= 1e3) need no exclusion: an argmin cannot pick a large
    // positive CF while any scored head is negative.
    if (flexaids::pooled_election::elects_pooled_mincf(
            flexaids::pooled_election::mode_snapshot())) {
        const PoseInfo* mincf_best = nullptr;
        for (const auto& p : poses) {
            if (!std::isfinite(p.cf)) continue;  // fail-closed, as elsewhere here
            if (mincf_best == nullptr || p.cf < mincf_best->cf) mincf_best = &p;
        }
        if (mincf_best != nullptr) {
            fprintf(stderr,
                    "[POOLED-ELECTION] objective=mincf prefixes=%d candidates=%d "
                    "elected_restart=%d CF=%.4f path=%s\n",
                    static_cast<int>(prefixes.size()),
                    static_cast<int>(poses.size()), mincf_best->restart,
                    static_cast<double>(mincf_best->cf), mincf_best->path.c_str());
            return {mincf_best->path, mincf_best->cf};
        }
        // No finite-CF candidate. Fall through to the default elector rather
        // than returning empty: it can still elect a seed under elitism, and a
        // mode that turns "no GA pose" into "no pose at all" would silently
        // change more than the objective.
        fprintf(stderr,
                "[POOLED-ELECTION] objective=mincf prefixes=%d candidates=0 "
                "-- no finite-CF cluster head; falling through to default "
                "elector\n",
                static_cast<int>(prefixes.size()));
    }

    // ── Seed-anchored elitism (FLEXAIDDS_SEED_ELITISM, default ON) ──────────
    // In oracle mode the engine writes a gen-0 "<prefix>_INI.pdb" whose pose is
    // the crystal seed (RMSD≈0.00 Å — confirmed across all 31 v25 oracle-
    // unreachable targets).  boom_inject_fraction=1.0 + sharing_alpha=4.0 eject
    // this near-native pose from the GA population before termination, so the
    // emitted cluster heads (_0…_N) scatter away from the seed even though its
    // geometry was perfect.  We add each restart's _INI.pdb to the candidate
    // pool as an ALWAYS-ELIGIBLE seed: it bypasses the freq>1 gate and the
    // degenerate-CF drop, and wins only if its CF is competitive (strictly
    // lower than the freq-gated best).  A correct seed can thus be elected
    // rank-0 instead of being lost to diversity pressure.
    bool seed_elitism;
    if (seed_elitism_override >= 0) {
        seed_elitism = (seed_elitism_override != 0);
    } else {
        seed_elitism = proto.seed_elitism;
    }
    std::vector<PoseInfo> seeds;
    if (seed_elitism) {
        for (const auto& out_prefix : prefixes) {
            std::string ini = out_prefix + "_INI.pdb";
            if (!fs::exists(ini)) continue;
            float cf; int freq; std::vector<float> mcfs;
            if (!parse_pose(ini, cf, freq, mcfs)) continue;
            seeds.push_back({ini, cf, /*freq=*/1, {}, /*is_seed=*/true, /*restart=*/-1});
            fprintf(stderr, "[ELITISM] seed candidate: CF=%.4f path=%s\n",
                    cf, ini.c_str());
        }
    }

    if (poses.empty() && seeds.empty())
        return {std::string(), std::numeric_limits<float>::infinity()};

    // ── Freq-gated Z+H composite selection over GA-emitted poses ────────────
    const PoseInfo* freq_best = nullptr;
    if (!poses.empty()) {
        // Drop degenerate (CF≈0, unscored) poses unless that empties the set.
        std::vector<const PoseInfo*> scored;
        for (const auto& p : poses)
            if (std::fabs(p.cf) > 1e-9f) scored.push_back(&p);
        std::vector<const PoseInfo*> pool;
        if (!scored.empty()) pool = scored;
        else for (const auto& p : poses) pool.push_back(&p);

        // Prefer populated clusters (freq>1); fall back to all when GA collapsed.
        // CF-window gate: include singletons within 30 CF units of rank-0 (Fix A).
        // v135: include all singletons (crystal-blind BCR-proxy — near-natives
        // often emit as Frequency:1).
        float cf_min = std::numeric_limits<float>::max();
        if (cf_window_selector || include_singletons)
            for (const auto* p : pool)
                cf_min = std::min(cf_min, p->cf);
        std::vector<const PoseInfo*> populated;
        for (const auto* p : pool)
            if (p->freq > 1 ||
                include_singletons ||
                (cf_window_selector && p->cf <= cf_min + 30.0f))
                populated.push_back(p);
        const std::vector<const PoseInfo*>& chosen =
            populated.empty() ? pool : populated;

        // ── Score + elect ────────────────────────────────────────────────────
        // Softβ ON:  LOWEST log-domain G̃ = Emin − T·ln Z wins.
        // Softβ OFF: LOWEST finite head CF wins (CF rank-0).
        // NaN/Inf scores are dropped (fail-closed).
        std::vector<std::pair<double, const PoseInfo*>> scored_chosen;
        scored_chosen.reserve(chosen.size());
        for (const auto* p : chosen) {
            double score = std::numeric_limits<double>::infinity();
            if (use_shannon_G) {
                double H_tmp = 0.0, S_tmp = 0.0;
                score = soft_free_energy(*p, H_tmp, S_tmp);
            } else {
                score = score_cf_rank0(*p);
            }
            if (!std::isfinite(score))
                continue;
            scored_chosen.push_back({score, p});
        }
        // Ascending (lower better) for both Softβ G̃ and CF rank-0.
        std::sort(scored_chosen.begin(), scored_chosen.end(),
                  [](const auto& a, const auto& b){ return a.first < b.first; });
        int log_n = std::min(3, static_cast<int>(scored_chosen.size()));
        for (int si = 0; si < log_n; ++si) {
            const auto* p = scored_chosen[si].second;
            if (use_shannon_G) {
                double H_tmp = 0.0, S_tmp = 0.0;
                const double G = soft_free_energy(*p, H_tmp, S_tmp);
                fprintf(stderr,
                    "[3DSIG-RANK] rank=%d G=%.4f H=%.4f S=%.4f T=%.2f cf=%.4f "
                    "freq=%d nmembers=%zu path=%s\n",
                    si, G, H_tmp, S_tmp, soft_T, p->cf, p->freq,
                    p->member_cfs.empty()
                        ? static_cast<size_t>(std::max(1, p->freq))
                        : p->member_cfs.size(),
                    p->path.c_str());
            } else {
                fprintf(stderr,
                    "[Z+H] rank=%d cf=%.4f freq=%d nmembers=%zu score=%.4e tau=%.4f path=%s\n",
                    si, p->cf, p->freq, p->member_cfs.size(),
                    scored_chosen[si].first, soft_T, p->path.c_str());
            }
        }

        // ── Two-gate spread guard (FLEXAIDDS_CLUSTER_SPREAD_MAX, default off) ─
        // Replaces the single-gate guard d7ef67380 (reverted in 024ba8068),
        // which demoted rank-0 on spatial isolation alone and cost 64/85 Astex
        // targets by punishing correct near-native heads. Demotion now needs
        // BOTH gates:
        //   Gate 1  rank-0 is ≥ θ Å from all top-4 peers AND holds < f_min of
        //           the merged population (an isolated *minority* basin).
        //   Gate 2  fewer than k restarts independently land within τ Å of it
        //           (no cross-restart support).
        // Either gate failing leaves the CF/Softβ ranking untouched.
        const bool oracle_mode = !proto.oracle_site_dir.empty() ||
                                 !proto.oracle_site.empty();
        if (proto.cluster_spread_max > 0.0f && !oracle_mode &&
            scored_chosen.size() >= 2) {
            const PoseInfo* rank0 = scored_chosen.front().second;
            std::vector<std::array<float,3>> xyz0; std::vector<std::string> el0;
            load_pose_ligand_coords(rank0->path, xyz0, el0);

            // Cached pairwise-RMSD 75th-percentile spread of the merged
            // population — computed at most once per election.
            std::optional<float> q75_cache;
            auto population_q75_spread = [&]() -> float {
                if (q75_cache) return *q75_cache;
                std::vector<std::vector<std::array<float,3>>> xyz(chosen.size());
                std::vector<std::vector<std::string>>         elem(chosen.size());
                for (size_t i = 0; i < chosen.size(); ++i)
                    load_pose_ligand_coords(chosen[i]->path, xyz[i], elem[i]);
                std::vector<float> dists;
                for (size_t i = 0; i < chosen.size(); ++i)
                    for (size_t j = i + 1; j < chosen.size(); ++j) {
                        if (xyz[i].empty() || xyz[j].empty()) continue;
                        float r = pose_pose_rmsd(xyz[i], elem[i], xyz[j], elem[j]);
                        if (r >= 0.0f) dists.push_back(r);
                    }
                if (dists.empty()) {
                    // No usable pairs — an unreachable threshold keeps gate 1 shut.
                    q75_cache = std::numeric_limits<float>::infinity();
                    return *q75_cache;
                }
                size_t k = static_cast<size_t>(0.75 * (dists.size() - 1));
                std::nth_element(dists.begin(), dists.begin() + k, dists.end());
                q75_cache = dists[k];
                return *q75_cache;
            };

            if (!xyz0.empty()) {
                // Gate 1a: distance to the nearest of the top-4 peers.
                const int n_peers =
                    std::min(4, static_cast<int>(scored_chosen.size()) - 1);
                float d_min = std::numeric_limits<float>::infinity();
                for (int si = 1; si <= n_peers; ++si) {
                    std::vector<std::array<float,3>> xyz_s; std::vector<std::string> el_s;
                    load_pose_ligand_coords(scored_chosen[si].second->path, xyz_s, el_s);
                    if (xyz_s.empty()) continue;
                    float r = pose_pose_rmsd(xyz0, el0, xyz_s, el_s);
                    if (r >= 0.0f) d_min = std::min(d_min, r);
                }
                const float theta = (proto.cluster_pocket_radius > 0.0f)
                                      ? proto.cluster_pocket_radius * 0.70f
                                      : population_q75_spread();

                // Gate 1b: rank-0 must be a population minority.
                long total_pop = 0;
                for (const auto* p : chosen)
                    total_pop += std::max(1, p->freq);
                const float f0 = total_pop > 0
                    ? static_cast<float>(std::max(1, rank0->freq)) /
                      static_cast<float>(total_pop)
                    : 1.0f;

                const bool gate1 = std::isfinite(d_min) && d_min >= theta &&
                                   f0 < proto.cluster_pop_min_fraction;

                // Gate 2: cross-restart consensus. Each restart's own best head
                // votes; ≥ k agreeing votes veto the demotion.
                int consensus = 0;
                if (gate1) {
                    std::set<int> seen_restarts;
                    for (const auto& sc : scored_chosen) {
                        const PoseInfo* p = sc.second;
                        if (p->restart < 0) continue;             // seeds do not vote
                        if (!seen_restarts.insert(p->restart).second) continue;
                        if (p == rank0) { ++consensus; continue; }
                        std::vector<std::array<float,3>> xyz_r; std::vector<std::string> el_r;
                        load_pose_ligand_coords(p->path, xyz_r, el_r);
                        if (xyz_r.empty()) continue;
                        float r = pose_pose_rmsd(xyz0, el0, xyz_r, el_r);
                        if (r >= 0.0f && r < proto.cluster_consensus_tau) ++consensus;
                    }
                }
                const bool gate2 = consensus < proto.cluster_consensus_k;

                if (gate1 && gate2) {
                    std::swap(scored_chosen[0], scored_chosen[1]);
                    fprintf(stderr,
                        "[SPREAD-GUARD] demoted rank-0 (d_min=%.2f >= %.2f, "
                        "f0=%.3f < %.3f, consensus=%d < %d): CF=%.4f freq=%d path=%s\n",
                        d_min, theta, f0, proto.cluster_pop_min_fraction,
                        consensus, proto.cluster_consensus_k,
                        rank0->cf, rank0->freq, rank0->path.c_str());
                } else {
                    fprintf(stderr,
                        "[SPREAD-GUARD] kept rank-0 (d_min=%.2f vs theta=%.2f, "
                        "f0=%.3f vs %.3f, consensus=%d vs k=%d)\n",
                        d_min, theta, f0, proto.cluster_pop_min_fraction,
                        consensus, proto.cluster_consensus_k);
                }
            }
        }

        // Winner = best-ranked after sort above (post spread guard).
        freq_best = scored_chosen.front().second;

        // ── v70: frequency-weighted macro-cluster selection ─────────────────
        // At small τ the composite collapses toward CF-rank-0, so a false
        // minimum that scores a lower CF can win even when a near-native head
        // exists. Macro-cluster by pose–pose Hungarian RMSD and score:
        //     effective_CF = CF_min - alpha * (N_restarts_supporting - 1)
        // alpha is in CF a.u. / restart (legacy name "kcal" was incorrect).
        //
        // DEFAULT OFF (v70 full oracle): freq weighting was a net regression
        // (78/85 vs v68's 82/85). Kept env-gated (FLEXAIDDS_FREQSEL=1).
        const bool freqsel = proto.freqsel;
        const double freqsel_alpha = proto.freqsel_alpha;
        const float freqsel_rmsd = proto.freqsel_rmsd;

        if (freqsel && chosen.size() > 1) {
            const int n = static_cast<int>(chosen.size());
            std::vector<std::vector<std::array<float,3>>> xyz(n);
            std::vector<std::vector<std::string>>          elem(n);
            for (int i = 0; i < n; ++i)
                load_pose_ligand_coords(chosen[i]->path, xyz[i], elem[i]);

            // Single-linkage union-find on pose-pose RMSD <= threshold.
            std::vector<int> comp(n);
            for (int i = 0; i < n; ++i) comp[i] = i;
            auto find = [&comp](int a){
                while (comp[a] != a) { comp[a] = comp[comp[a]]; a = comp[a]; }
                return a;
            };
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j) {
                    if (xyz[i].empty() || xyz[j].empty()) continue;
                    float r = pose_pose_rmsd(xyz[i], elem[i], xyz[j], elem[j]);
                    if (r <= freqsel_rmsd) comp[find(i)] = find(j);
                }

            // Aggregate per macro-cluster: distinct supporting restarts and the
            // lowest-CF member (the representative we would emit).
            std::map<int, std::set<int>> supporters;   // root -> restart indices
            std::map<int, int>           best_member;   // root -> chosen[] index
            for (int i = 0; i < n; ++i) {
                int r = find(i);
                supporters[r].insert(chosen[i]->restart);
                auto it = best_member.find(r);
                if (it == best_member.end() ||
                    chosen[i]->cf < chosen[it->second]->cf)
                    best_member[r] = i;
            }

            const PoseInfo* macro_best = nullptr;
            double best_eff  = std::numeric_limits<double>::infinity();
            int    best_nsup = 0;
            for (const auto& kv : best_member) {
                int member = kv.second;
                int nsup   = static_cast<int>(supporters[kv.first].size());
                double eff = static_cast<double>(chosen[member]->cf)
                           - freqsel_alpha * (nsup - 1);
                if (eff < best_eff) {
                    best_eff = eff; best_nsup = nsup; macro_best = chosen[member];
                }
            }
            if (macro_best) {
                if (macro_best != freq_best)
                    fprintf(stderr, "[FREQSEL] macro-cluster override: nsup=%d "
                            "CF=%.4f eff_CF=%.4f path=%s (CF rank-0 was CF=%.4f path=%s)\n",
                            best_nsup, macro_best->cf, best_eff,
                            macro_best->path.c_str(), freq_best->cf,
                            freq_best->path.c_str());
                else
                    fprintf(stderr, "[FREQSEL] consensus agrees with CF rank-0: "
                            "nsup=%d CF=%.4f path=%s\n",
                            best_nsup, macro_best->cf, macro_best->path.c_str());
                freq_best = macro_best;
            }
        }
    }

    // Seed wins only if it beats the Z+H winner by at least DELTA_CF — or if
    // no GA pose qualified at all.  The threshold prevents IC-round-trip error
    // from overriding geometrically superior GA poses when the CF gap is small
    // (e.g. 1XM6: crystal IC 2.60 Å vs GA 0.96 Å with ΔCF ≈ 5).
    // Env: FLEXAIDDS_SEED_ELITISM_DELTA_CF via ProtocolConfig (default 10.0).
    const double DELTA_CF = proto.seed_elitism_delta_cf;
    const PoseInfo* best = freq_best;
    for (const auto& s : seeds)
        if (best == nullptr || s.cf < best->cf - DELTA_CF) best = &s;

    if (best == nullptr)
        return {std::string(), std::numeric_limits<float>::infinity()};
    if (best->is_seed)
        fprintf(stderr, "[ELITISM] seed elected rank-0: CF=%.4f delta_cf=%.4f threshold=%.1f path=%s\n",
                best->cf, (freq_best ? freq_best->cf - best->cf : 0.0),
                DELTA_CF, best->path.c_str());
    else if (freq_best && !seeds.empty())
        fprintf(stderr, "[ELITISM] GA retained (seed CF=%.4f GA CF=%.4f delta=%.4f < threshold=%.1f)\n",
                seeds.front().cf, freq_best->cf,
                freq_best->cf - seeds.front().cf, DELTA_CF);
    return {best->path, best->cf};
}

// Statistical free functions live in DatasetRunnerStats.cpp (P0 leaf extract).

static bool sdf_centroid(const std::string& sdf_path, std::array<double,3>& centroid) {
    std::ifstream in(sdf_path);
    if (!in) return false;
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) lines.push_back(line);
    if (lines.size() < 5 || lines[3].size() < 3) return false;
    int natoms = 0;
    try { natoms = std::stoi(lines[3].substr(0, 3)); }
    catch (...) { return false; }
    if (natoms <= 0 || static_cast<size_t>(4 + natoms) > lines.size()) return false;
    centroid = {0.0, 0.0, 0.0};
    int n = 0;
    for (int i = 0; i < natoms; ++i) {
        const std::string& l = lines[4 + i];
        if (l.size() < 30) return false;
        try {
            centroid[0] += std::stod(l.substr(0, 10));
            centroid[1] += std::stod(l.substr(10, 10));
            centroid[2] += std::stod(l.substr(20, 10));
            ++n;
        } catch (...) {
            return false;
        }
    }
    if (n == 0) return false;
    centroid[0] /= n; centroid[1] /= n; centroid[2] /= n;
    return true;
}

static bool pdb_centroid(const std::string& pdb_path, std::array<double,3>& centroid) {
    std::ifstream in(pdb_path);
    if (!in) return false;
    centroid = {0.0, 0.0, 0.0};
    int n = 0;
    std::string line;
    while (std::getline(in, line)) {
        if (line.size() < 54 ||
            (line.compare(0, 6, "ATOM  ") != 0 &&
             line.compare(0, 6, "HETATM") != 0)) {
            continue;
        }
        try {
            centroid[0] += std::stod(line.substr(30, 8));
            centroid[1] += std::stod(line.substr(38, 8));
            centroid[2] += std::stod(line.substr(46, 8));
            ++n;
        } catch (...) {}
    }
    if (n == 0) return false;
    centroid[0] /= n; centroid[1] /= n; centroid[2] /= n;
    return true;
}

static double dist3(const std::array<double,3>& a, const std::array<double,3>& b) {
    const double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
    return std::sqrt(dx*dx + dy*dy + dz*dz);
}

static bool read_sdf_xyz(const std::string& sdf_path,
                         std::vector<std::array<double,3>>& xyz) {
    std::ifstream in(sdf_path);
    if (!in) return false;
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) lines.push_back(line);
    if (lines.size() < 5 || lines[3].size() < 3) return false;
    int natoms = 0;
    try { natoms = std::stoi(lines[3].substr(0, 3)); }
    catch (...) { return false; }
    if (natoms <= 0 || static_cast<size_t>(4 + natoms) > lines.size()) return false;
    xyz.clear();
    xyz.reserve(static_cast<size_t>(natoms));
    for (int i = 0; i < natoms; ++i) {
        const std::string& l = lines[4 + i];
        if (l.size() < 30) return false;
        try {
            xyz.push_back({std::stod(l.substr(0, 10)),
                           std::stod(l.substr(10, 10)),
                           std::stod(l.substr(20, 10))});
        } catch (...) {
            return false;
        }
    }
    return !xyz.empty();
}

// prune_receptor_to_site_chains(): extract only the chains within `cutoff_A`
// of the binding site centroid.  Called BEFORE rotamer-prep so the expensive
// MIF computation and Dunbrack search run on the relevant fraction of the
// assembly.  Octamers (e.g. 1OF6: 8×2600 = 20 835 atoms) reduce to a dimer
// (5 240 atoms), cutting MIF time by ~8× and rotamer-prep proportionally.
//
// Centroid source (priority order):
//  1. binding_site_path     — oracle sphere PDB (oracle mode)
//  2. <rec_dir>/<stem>_ligand.sdf — co-located cognate ligand (autonomous)
//  3. <rec_dir>/<stem>_binding_site.pdb — pre-computed Astex site file
// If none resolves, receptor_path is returned unchanged (safe fallback).
// Pruning is skipped when the receptor has fewer than min_chains chains.
static std::string prune_receptor_to_site_chains(
        const std::string& receptor_path,
        const std::string& binding_site_path,
        const std::string& out_pruned,
        float cutoff_A = 12.0f,
        int   min_chains = 4)
{
    // ── Count chains ─────────────────────────────────────────────────────────
    std::set<char> chains_present;
    {
        std::ifstream f(receptor_path);
        if (!f) return receptor_path;
        std::string line;
        while (std::getline(f, line)) {
            if (line.size() < 22) continue;
            if (line.compare(0,6,"ATOM  ")==0 || line.compare(0,6,"HETATM")==0)
                chains_present.insert(line[21]);
        }
    }
    if ((int)chains_present.size() < min_chains)
        return receptor_path;   // not a large multimer — skip

    // ── Find binding site centroid ────────────────────────────────────────────
    std::array<double,3> centroid{0.0, 0.0, 0.0};
    bool have_centroid = false;

    // Helper: strip "_apo" suffix (e.g. "1OF6_apo" → "1OF6")
    auto strip_apo = [](const std::string& stem) -> std::string {
        const std::string suf = "_apo";
        if (stem.size() > suf.size() &&
            stem.substr(stem.size() - suf.size()) == suf)
            return stem.substr(0, stem.size() - suf.size());
        return stem;
    };

    // Priority 1: explicit binding_site_path (oracle mode)
    if (!binding_site_path.empty() && fs::exists(binding_site_path))
        have_centroid = pdb_centroid(binding_site_path, centroid);

    // Priority 2: co-located <stem>_ligand.sdf (autonomous cross-docking)
    if (!have_centroid) {
        fs::path rec_p(receptor_path);
        std::string base = strip_apo(rec_p.stem().string());
        fs::path lig_sdf = rec_p.parent_path() / (base + "_ligand.sdf");
        if (fs::exists(lig_sdf)) {
            std::vector<std::array<double,3>> lig_xyz;
            if (read_sdf_xyz(lig_sdf.string(), lig_xyz) && !lig_xyz.empty()) {
                centroid = {0.0, 0.0, 0.0};
                for (const auto& a : lig_xyz) {
                    centroid[0] += a[0]; centroid[1] += a[1]; centroid[2] += a[2];
                }
                const double n = static_cast<double>(lig_xyz.size());
                centroid[0] /= n; centroid[1] /= n; centroid[2] /= n;
                have_centroid = true;
            }
        }
    }

    // Priority 3: co-located <stem>_binding_site.pdb (Astex pre-computed site)
    if (!have_centroid) {
        fs::path rec_p(receptor_path);
        std::string base = strip_apo(rec_p.stem().string());
        fs::path site_pdb = rec_p.parent_path() / (base + "_binding_site.pdb");
        if (fs::exists(site_pdb))
            have_centroid = pdb_centroid(site_pdb.string(), centroid);
    }

    if (!have_centroid) return receptor_path;   // no reference point — skip

    // ── Per-chain minimum distance to centroid (ATOM records only) ───────────
    std::map<char, double> chain_min_dist;
    for (char ch : chains_present) chain_min_dist[ch] = 1.0e18;
    {
        std::ifstream f(receptor_path);
        std::string line;
        while (std::getline(f, line)) {
            if (line.size() < 54 || line.compare(0,6,"ATOM  ") != 0) continue;
            char ch = line[21];
            double x, y, z;
            try {
                x = std::stod(line.substr(30, 8));
                y = std::stod(line.substr(38, 8));
                z = std::stod(line.substr(46, 8));
            } catch (...) { continue; }
            const double dx = x-centroid[0], dy = y-centroid[1], dz = z-centroid[2];
            const double d  = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d < chain_min_dist[ch]) chain_min_dist[ch] = d;
        }
    }

    // ── Decide which chains to keep ───────────────────────────────────────────
    std::set<char> keep_chains;
    for (const auto& [ch, d] : chain_min_dist)
        if (d <= static_cast<double>(cutoff_A)) keep_chains.insert(ch);

    // Safety: never prune to zero chains.
    if (keep_chains.empty()) {
        char best = *chains_present.begin();
        double best_d = 1.0e18;
        for (const auto& [ch, d] : chain_min_dist)
            if (d < best_d) { best_d = d; best = ch; }
        keep_chains.insert(best);
    }

    if (keep_chains.size() == chains_present.size())
        return receptor_path;   // all chains within cutoff — nothing to prune

    // ── Check cache ───────────────────────────────────────────────────────────
    // The old form called last_write_time(receptor_path) with NO existence
    // guard: a receptor pruned from the cache aborted the whole run here
    // instead of regenerating. out_of_date() rebuilds when either side
    // cannot be stat'ed; if the receptor is genuinely gone the write below
    // fails its ifstream check and returns receptor_path unpruned, which is
    // this function's documented fallback.
    if (!flexaids::fs_safe::out_of_date(out_pruned, {receptor_path}))
        return out_pruned;

    // ── Write pruned receptor ─────────────────────────────────────────────────
    {
        std::ifstream src(receptor_path);
        std::ofstream dst(out_pruned);
        if (!src || !dst) return receptor_path;
        std::string line;
        while (std::getline(src, line)) {
            if (line.size() >= 22 &&
                (line.compare(0,6,"ATOM  ")==0 || line.compare(0,6,"HETATM")==0)) {
                if (!keep_chains.count(line[21])) continue;
            }
            dst << line << "\n";
        }
    }

    // ── Diagnostic log ────────────────────────────────────────────────────────
    {
        std::string all_str, kept_str;
        for (char c : chains_present) all_str += c;
        for (char c : keep_chains)    kept_str += c;
        std::cerr << "  [PRUNE] " << fs::path(receptor_path).stem().string()
                  << ": chains " << all_str << " → " << kept_str
                  << " (" << chains_present.size() << "→" << keep_chains.size()
                  << " chains, cutoff=" << cutoff_A << "Å) → " << out_pruned << "\n";
    }
    return out_pruned;
}

static bool write_ligand_centered_site(const std::string& receptor_path,
                                       const std::string& ligand_sdf,
                                       const std::string& out_site,
                                       double radius = 6.0) {
    std::vector<std::array<double,3>> lig_xyz;
    if (!read_sdf_xyz(ligand_sdf, lig_xyz)) return false;
    std::ifstream rec(receptor_path);
    if (!rec) return false;
    std::ofstream out(out_site);
    if (!out) return false;
    const double r2 = radius * radius;
    int kept = 0;
    std::string line;
    while (std::getline(rec, line)) {
        if (line.size() < 54 ||
            (line.compare(0, 6, "ATOM  ") != 0 &&
             line.compare(0, 6, "HETATM") != 0)) {
            continue;
        }
        double x, y, z;
        try {
            x = std::stod(line.substr(30, 8));
            y = std::stod(line.substr(38, 8));
            z = std::stod(line.substr(46, 8));
        } catch (...) { continue; }
        for (const auto& l : lig_xyz) {
            const double dx = x - l[0], dy = y - l[1], dz = z - l[2];
            if (dx*dx + dy*dy + dz*dz <= r2) {
                out << line << "\n";
                ++kept;
                break;
            }
        }
    }
    out.close();
    return kept >= 10;
}

// ── Blind-placement helper (Bug #1 fix) ──────────────────────────────────
// FlexAIDdS direct-mode GA seeding (top.cpp "REFLIG: direct-mode seed") biases
// ~reflig_seed_fraction of the initial population toward grid points nearest
// the LIGAND'S INPUT ANCHOR COORDINATES.  Because DatasetRunner feeds the
// crystal-extracted ligand at its receptor-frame coordinates, that anchor IS
// the crystal pose — so the native ORIENTATION is injected straight into the GA
// and RMSD≈0 is achievable without any real search (1G9V/1HNN/1HQ2 false
// positives: ligand identical across _INI/_0/_1, never moves).
//
// Astex Diverse redocking legitimately defines the binding site, not the native
// pose. Apply a deterministic uniform rigid rotation and, when a site-derived
// target center is provided, translate the ligand centroid to that cavity
// center. This removes both native orientation and exact native-centroid leakage
// while preserving a reproducible known-site protocol. The original crystal
// coordinates remain untouched and are used only after election for RMSD.
//
// Supports SDF (V2000) and MOL2.  Returns true if a blinded copy was written to
// `dst`; on any parse failure returns false and the benchmark caller fails closed.
static bool write_blinded_ligand(const std::string& src,
                                 const std::string& dst,
                                 std::uint64_t seed,
                                 const std::array<double,3>* target_center = nullptr) {
    std::ifstream in(src);
    if (!in.is_open()) return false;
    std::vector<std::string> lines;
    {
        std::string l;
        while (std::getline(in, l)) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            lines.push_back(l);
        }
    }
    if (lines.size() < 5) return false;

    // Deterministic uniformly-distributed rotation matrix (Shoemaker's method:
    // a uniform random unit quaternion → SO(3)).  Seeded by the PDB-id hash so
    // every re-run produces the identical blinded input — reproducibility is a
    // hard requirement of this benchmark.
    double R[3][3];
    {
        constexpr double kTwoPi = 6.283185307179586476925286766559;
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        const double u1 = u(rng), u2 = u(rng), u3 = u(rng);
        const double q0 = std::sqrt(1.0 - u1) * std::sin(kTwoPi * u2);
        const double q1 = std::sqrt(1.0 - u1) * std::cos(kTwoPi * u2);
        const double q2 = std::sqrt(u1)       * std::sin(kTwoPi * u3);
        const double q3 = std::sqrt(u1)       * std::cos(kTwoPi * u3);
        // Quaternion (q0=w, q1=x, q2=y, q3=z) → rotation matrix.
        R[0][0] = 1 - 2*(q2*q2 + q3*q3);
        R[0][1] =     2*(q1*q2 - q0*q3);
        R[0][2] =     2*(q1*q3 + q0*q2);
        R[1][0] =     2*(q1*q2 + q0*q3);
        R[1][1] = 1 - 2*(q1*q1 + q3*q3);
        R[1][2] =     2*(q2*q3 - q0*q1);
        R[2][0] =     2*(q1*q3 - q0*q2);
        R[2][1] =     2*(q2*q3 + q0*q1);
        R[2][2] = 1 - 2*(q1*q1 + q2*q2);
    }
    auto rotate_about = [&](double x, double y, double z,
                            double cx, double cy, double cz,
                            double& ox, double& oy, double& oz) {
        const double dx = x - cx, dy = y - cy, dz = z - cz;
        const double tx = target_center ? (*target_center)[0] : cx;
        const double ty = target_center ? (*target_center)[1] : cy;
        const double tz = target_center ? (*target_center)[2] : cz;
        ox = tx + R[0][0]*dx + R[0][1]*dy + R[0][2]*dz;
        oy = ty + R[1][0]*dx + R[1][1]*dy + R[1][2]*dz;
        oz = tz + R[2][0]*dx + R[2][1]*dy + R[2][2]*dz;
    };

    auto lower = [](std::string s) {
        for (char& c : s) c = static_cast<char>(std::tolower(c));
        return s;
    };
    const std::string ext = lower(fs::path(src).extension().string());
    const bool is_mol2 = (ext == ".mol2");

    double cx = 0, cy = 0, cz = 0;
    long n = 0;

    if (is_mol2) {
        // Locate @<TRIPOS>ATOM .. next @<TRIPOS> block.
        size_t a0 = std::string::npos, a1 = lines.size();
        for (size_t i = 0; i < lines.size(); ++i) {
            if (lines[i].rfind("@<TRIPOS>ATOM", 0) == 0) { a0 = i + 1; break; }
        }
        if (a0 == std::string::npos) return false;
        for (size_t i = a0; i < lines.size(); ++i) {
            if (lines[i].rfind("@<TRIPOS>", 0) == 0) { a1 = i; break; }
        }
        // First pass: centroid (heavy atoms; skip H by SYBYL type field[5]).
        for (size_t i = a0; i < a1; ++i) {
            std::istringstream ss(lines[i]);
            std::string id, name, sx, sy, sz, type;
            if (!(ss >> id >> name >> sx >> sy >> sz >> type)) continue;
            try {
                double x = std::stod(sx), y = std::stod(sy), z = std::stod(sz);
                cx += x; cy += y; cz += z; ++n;
            } catch (...) {}
        }
        if (n == 0) return false;
        cx /= n; cy /= n; cz /= n;
        // Second pass: rewrite x/y/z columns, preserving the rest of the line.
        for (size_t i = a0; i < a1; ++i) {
            std::istringstream ss(lines[i]);
            std::string id, name, sx, sy, sz;
            std::string rest;
            if (!(ss >> id >> name >> sx >> sy >> sz)) continue;
            std::getline(ss, rest);  // remainder (type, subst, charge, …)
            double x, y, z;
            try { x = std::stod(sx); y = std::stod(sy); z = std::stod(sz); }
            catch (...) { continue; }
            double ox, oy, oz;
            rotate_about(x, y, z, cx, cy, cz, ox, oy, oz);
            std::ostringstream out;
            out << std::setw(7) << id << " "
                << std::left << std::setw(8) << name << std::right
                << std::fixed << std::setprecision(4)
                << std::setw(10) << ox
                << std::setw(10) << oy
                << std::setw(10) << oz
                << rest;
            lines[i] = out.str();
        }
    } else {
        // SDF V2000: counts line is lines[3]; atom block follows for natoms.
        int natoms = 0;
        try { natoms = std::stoi(lines[3].substr(0, 3)); } catch (...) { return false; }
        if (natoms <= 0 || static_cast<size_t>(4 + natoms) > lines.size()) return false;
        for (int i = 0; i < natoms; ++i) {
            const std::string& l = lines[4 + i];
            if (l.size() < 30) return false;
            try {
                cx += std::stod(l.substr(0, 10));
                cy += std::stod(l.substr(10, 10));
                cz += std::stod(l.substr(20, 10));
            } catch (...) { return false; }
        }
        cx /= natoms; cy /= natoms; cz /= natoms;
        for (int i = 0; i < natoms; ++i) {
            std::string& l = lines[4 + i];
            double x = std::stod(l.substr(0, 10));
            double y = std::stod(l.substr(10, 10));
            double z = std::stod(l.substr(20, 10));
            double ox, oy, oz;
            rotate_about(x, y, z, cx, cy, cz, ox, oy, oz);
            std::ostringstream out;
            out << std::fixed << std::setprecision(4)
                << std::setw(10) << ox << std::setw(10) << oy << std::setw(10) << oz
                << l.substr(30);
            l = out.str();
        }
    }

    std::ofstream of(dst);
    if (!of.is_open()) return false;
    for (const auto& l : lines) of << l << "\n";
    return true;
}

// =============================================================================
// Excluded residues — water, common ions, buffers
// =============================================================================

const std::set<std::string>& DatasetRunner::excluded_residues() {
    static const std::set<std::string> excl = {
        // ── Water ────────────────────────────────────────────────────────────
        "HOH", "WAT", "H2O", "DOD", "DIS", "OHX",
        // ── Common mono/divalent ions ─────────────────────────────────────────
        "NA",  "CL",  "MG",  "CA",  "ZN",
        "FE",  "MN",  "CU",  "CO",  "NI",
        "K",   "BR",  "I",   "F",   "LI",
        "RB",  "CS",  "BA",  "SR",  "CD",
        "HG",  "PB",  "TL",  "PT",  "AU",
        // ── Buffer / crystallographic agents ─────────────────────────────────
        "SO4", "PO4", "NO3", "ACT",
        "GOL", "EDO", "PEG", "DMS", "MPD",
        "BME", "EPE", "MES", "TRS", "CIT",
        "IMD", "FMT", "ACE", "NH4", "IOD",
        "BOG", "PGE", "1PE", "P6G", "BU3",
        "PDO", "EGL", "PG4", "PE8", "MLI",
        "DTT", "AZI", "SCN", "NO2", "OXL",
        "EDO", "IPA", "EOH", "MOH", "ETA",
        // ── Enzyme cofactors — MUST NOT be selected as the cognate ligand ────
        // (Selecting a ubiquitous enzyme cofactor as the "ligand" would produce
        //  a completely wrong docking benchmark entry.  These codes cover the
        //  standard PDB 3-letter residue names used in the Astex Diverse 85
        //  and broader benchmark sets.)
        //
        // Nicotinamide adenine dinucleotides
        "NAD", "NAP", "NDP", "NCD", "NAI", "NHD", "NDE",
        // Flavins
        "FAD", "FMN", "FNS", "FMD",
        // S-adenosyl compounds
        "SAH", "SAM", "SEH", "ADM",
        // Pyridoxal/PLP/PMP family
        "PLP", "PMP", "PLR", "PLM", "LLP", "PXP",
        // Heme and metalloporphyrins
        "HEM", "HEC", "HEA", "HEB", "CLA", "BCL", "PCU", "SRM", "HAS",
        "MHM", "DHE", "HDD", "HDP", "BPH",
        // Nucleotide cofactors (ATP/ADP/GTP/GDP and mono-phosphates)
        "ATP", "ADP", "AMP", "APS",
        "GTP", "GDP", "GMP",
        "UTP", "UDP", "UMP",
        "CTP", "CDP", "CMP",
        "IMP", "IDP", "ITP",
        "TTP", "TDP", "TMP",
        // Cyclic nucleotides
        "CAM", "CGP",
        // CoA and acyl-CoA derivatives
        "COA", "ACO", "BCO", "SUC", "SXM", "MLC", "PLM",
        "OAC", "PAL", "MAL", "FAL",
        // Thiamine di/mono phosphate
        "TPP", "TDP", "TMP",
        // Biotin (BTN/BTB) is NOT hard-excluded here: it is often the cognate
        // ligand (1STP streptavidin–biotin). Soft-deprioritised in extract_ligand
        // so a co-crystallised drug wins when both are present; sole-BTN kept.
        // Retinal / retinol / retinoic acid
        "RET", "REA", "RBF",
        // Iron-sulfur clusters
        "FES", "SF4", "F3S", "F4S",
        // Molybdopterin
        "MOS", "MGD", "MOP",
        // Cobalamin (B12)
        "B12", "CYN", "CBY",
        // Lipoic acid
        "LPA", "LIP",
        // Ubiquinone/menaquinone
        "UQ1", "MK4",
        // Glutathione
        "GSH", "GSD",
        // NADH/FADH2 reduced forms (same codes as above, PDB uses same 3-letter)
        // (already covered above)
        //
        // Miscellaneous metallic cofactors / clusters
        "MTE", "FEO", "FE2", "3FE", "4FE",
        "MOS", "MGD",
    };
    return excl;
}

// =============================================================================
// Cofactor blacklist — residues that must NEVER be selected as the docking
// target during ligand extraction.
//
// Many crystal structures co-crystallise a ubiquitous biochemical cofactor
// (SAH, NAD, ATP, FAD, heme, a metal ion, a cryo-buffer …) *alongside* the
// actual cognate ligand.  The cofactor is frequently the LARGEST HETATM group
// (e.g. 1HNN: SAH = 26 heavy atoms vs. the 28-atom SKF inhibitor — but in many
// entries the cofactor is the bigger of the two), so naïve "largest residue /
// largest connected component" selection grabs the wrong molecule and yields a
// nonsense self-dock (1HNN: SAH instead of SKF → RMSD ≈ 22.5 Å).
//
// When the highest-priority HETATM residue is on this blacklist, extract_ligand
// falls through to the next non-blacklisted residue and logs the fallback chain.
//
// This set is intentionally DISTINCT from excluded_residues() (water / simple
// ion / buffer junk): the entries here are real, well-formed molecules — they
// are simply never the docking target in a ligand-binding benchmark.  Note the
// deliberate asymmetry with write_receptor_without_ligand()'s keep_catalytic
// set: metals/heme are RETAINED in the receptor (binding-site machinery) but
// must never be EXTRACTED as the ligand.
// =============================================================================
static const std::set<std::string>& cofactor_blacklist() {
    static const std::set<std::string> bl = {
        // ── Mandated core set (FlexAIDdS cofactor blacklist v1) ───────────────
        "SAH", "SAM", "ATP", "ADP", "AMP", "GTP", "GDP",
        "NAD", "NADH", "FAD", "FADH2", "FMN",
        "HEM", "CLA", "BCL", "SF4", "FES",
        "MG", "ZN", "CA", "MN", "FE", "CO", "NI", "CU",
        "GOL", "SO4", "PO4", "EDO", "PEG", "MPD", "BME",
        // ── Real wwPDB aliases / reduced & phosphorylated forms ────────────────
        // The wwPDB encodes NAD(P)(H) and reduced flavins under distinct 3-letter
        // codes; include them so the blacklist actually catches them in practice.
        "NAP", "NDP", "NAI", "NHD", "NDE", "NAJ",   // NAD(P)(H) family
        "FDA",                                        // reduced FAD (FADH2)
        "HEC", "HEA", "HEB", "HAS",                  // heme variants
        "F3S", "F4S",                                // iron-sulfur clusters
        // ── Detergents / surfactants — crystallisation additives, never the ───
        //    cognate drug (1A4Q→DPC was a detergent mis-extracted as the ligand).
        //    NB: free fatty acids (MYR/PLM/OLA/STE) are deliberately NOT listed —
        //    they ARE legitimate ligands for lipid-binding proteins (FABPs etc.).
        "DPC", "LDA", "LMT", "SDS", "BNG", "HTG", "OCT", "DAO",
        "C8E", "F09", "PX4", "9PE", "HEZ", "12P", "15P",
    };
    return bl;
}

// =============================================================================
// Glycan / sugar residue set — N- and O-linked glycosylation monosaccharides.
//
// These are POST-TRANSLATIONAL MODIFICATIONS on the receptor (the attachment
// chemistry is modelled in LIB/PTMAttachment + data/mods/glycan_conformers.json:
// NMan9, ComplexBi, Hybrid N-glycans via ASN; O-GalNAc/O-Man/O-Fuc via SER/THR;
// terminal Sialic acid), NOT the cognate small-molecule ligand.
//
// Unlike a cofactor (a single discrete molecule), a glycan is a COVALENTLY
// LINKED TREE of monosaccharides.  The extractor selects the largest connected
// component, so an N-glycan chain (e.g. 1GPK: 4×NAG bonded together = 56 atoms)
// outranks the real drug (HUP, 18 atoms) and is mis-extracted as the ligand
// (also 2HR7→glycan vs P33, 1L7F→NAG vs BCZ, 1N1M, 1Q4G, 1R55).
//
// Therefore glycans are deprioritised SOFTLY, not hard-blacklisted: they are
// dropped ONLY when a non-sugar candidate also exists.  When a sugar is the
// sole HETATM candidate it IS the legitimate ligand (2GBP→BGC, a glucose/
// galactose-binding protein), so it is kept.  See extract_ligand().
// =============================================================================
static const std::set<std::string>& glycan_residues() {
    static const std::set<std::string> gl = {
        // N-acetylhexosamines (GlcNAc / GalNAc and anomers)
        "NAG", "NDG", "NGA", "A2G", "BGN", "16G", "GCS", "PA1",
        // Hexoses (glucose / mannose / galactose, both anomers)
        "MAN", "BMA", "GLC", "BGC", "GAL", "GLA", "GLB", "GIV",
        // Deoxyhexoses (fucose / rhamnose)
        "FUC", "FUL", "FCA", "FCB", "RAM", "RHA", "G6D",
        // Sialic acids (Neu5Ac / Neu5Gc)
        "SIA", "NGC", "SLB", "NEU",
        // Pentoses (xylose / arabinose / ribose sugars)
        "XYP", "XYS", "XYL", "ARA", "ARB", "LXC",
        // Uronic acids (glucuronic / iduronic) and other ring sugars
        "BDP", "GCU", "IDS", "IDR", "ADA", "MAV", "FRU", "TAG", "SOR",
    };
    return gl;
}

// Soft cofactors: legitimate cognate ligands in some complexes (1STP→BTN) but
// prosthetic/coenzyme in others. Soft-deprioritised like glycans — dropped only
// when a non-soft organic candidate also exists.
static const std::set<std::string>& soft_cofactor_residues() {
    static const std::set<std::string> sc = {
        "BTN", "BTB",  // biotin / biocytin (streptavidin–biotin = classic redock)
    };
    return sc;
}

// =============================================================================
// DatasetRunner constructor
// =============================================================================

DatasetRunner::DatasetRunner(const std::string& cache_dir) {
    if (cache_dir.empty()) {
        cache_dir_ = expand_home("~/.flexaidds/benchmarks");
    } else {
        cache_dir_ = expand_home(cache_dir);
    }
    ensure_dir(cache_dir_);

    // Typed protocol snapshot: env remains the compatibility adapter only.
    protocol_cfg_ = flexaids::ProtocolConfig::from_env();

    // Fix A: CF-window pose selector gate (default off for safety).
    cf_window_selector_ = protocol_cfg_.cf_window_selector;

    // Fix B: cluster member emission for near-miss BCR recovery (default off).
    cluster_member_emit_ = protocol_cfg_.cluster_member_emit;
}

// =============================================================================
// Path utilities
// =============================================================================

std::string DatasetRunner::expand_home(const std::string& path) {
    if (path.empty() || path[0] != '~') return path;
    const char* home = std::getenv("HOME");
    if (!home) home = "/tmp";
    return std::string(home) + path.substr(1);
}

bool DatasetRunner::ensure_dir(const std::string& path) {
    std::error_code ec;
    fs::create_directories(path, ec);
    return !ec;
}

// =============================================================================
// HTTP download using system curl
// =============================================================================

int DatasetRunner::exec_cmd(const std::string& cmd) {
    // Legacy entry point — no timeout, no PID tracking.
    // Used for downloads and other non-docking commands.
    // Docking commands go through exec_dock() which uses proc_guard_.
#ifndef _MSC_VER
    pid_t pid = fork();
    if (pid < 0) return -1;
    if (pid == 0) {
        ::close(0);
        ::open("/dev/null", O_RDONLY);
        ::execl("/bin/sh", "sh", "-c", cmd.c_str(), nullptr);
        ::_exit(127);
    }
    int status = 0;
    while (::waitpid(pid, &status, 0) == -1) {
        if (errno != EINTR) return -1;
    }
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#else
    return std::system(cmd.c_str());
#endif
}

int DatasetRunner::exec_dock(const std::string& cmd, int timeout_s) {
    // Docking entry point — uses SubprocessGuard for PID tracking,
    // process groups, and timeout enforcement.
    if (!proc_guard_) {
        // No guard available — fall back to untracked exec
        return exec_cmd(cmd);
    }
#ifndef _MSC_VER
    pid_t pid = proc_guard_->fork_exec(cmd);
    if (pid < 0) {
        std::cerr << "[ERROR] fork_exec failed: " << strerror(errno) << "\n";
        return -1;
    }
    return proc_guard_->wait_with_timeout(pid, timeout_s);
#else
    return std::system(cmd.c_str());
#endif
}

std::string DatasetRunner::exec_cmd_output(const std::string& cmd) {
    std::string result;
    std::array<char, 4096> buffer;
#ifdef _MSC_VER
    FILE* pipe = _popen(cmd.c_str(), "r");
#else
    FILE* pipe = popen(cmd.c_str(), "r");
#endif
    if (!pipe) return result;
    while (fgets(buffer.data(), static_cast<int>(buffer.size()), pipe) != nullptr) {
        result += buffer.data();
    }
#ifdef _MSC_VER
    _pclose(pipe);
#else
    pclose(pipe);
#endif
    return result;
}

bool DatasetRunner::http_download(const std::string& url, const std::string& out_path) {
    // Ensure parent directory exists
    ensure_dir(fs::path(out_path).parent_path().string());

    auto download_retry_count = []() {
        const char* env = std::getenv("FLEXAIDDS_HTTP_RETRIES");
        if (!env || !*env) return 3;
        int retries = std::atoi(env);
        return retries < 0 ? 0 : retries;
    };

    // Argv exec — no shell. Paths/URLs never pass through sh -c interpolation.
    if (!is_safe_exec_path(out_path) || !is_safe_exec_path(url)) {
        std::cerr << "  [ERROR] Unsafe path/URL for download (NUL/newline/control)\n";
        return false;
    }

    const std::vector<std::string> argv = {
        "curl", "-sS", "-L",
        "--retry", std::to_string(download_retry_count()),
        "--retry-delay", "2",
        "-o", out_path,
        url,
    };
    int ret = run_argv(argv);
    if (ret != 0) {
        std::cerr << "  [ERROR] Download failed: " << url << "\n";
        return false;
    }

    // Verify file exists and is non-empty. file_size_or() folds "cannot
    // stat" into "size 0", which is the branch this already took for a
    // missing file -- and removes an abort if the cache dir is pruned
    // between the exists() and the file_size() that used to be here.
    if (flexaids::fs_safe::file_size_or(out_path) == 0) {
        std::cerr << "  [ERROR] Downloaded file is empty or missing: " << out_path << "\n";
        if (fs::exists(out_path)) fs::remove(out_path);
        return false;
    }

    return true;
}

static bool file_looks_like_html_error_page(const std::string& path) {
    // Unreadable => not an HTML error page, same answer as "not there".
    if (flexaids::fs_safe::file_size_or(path) == 0) return false;

    std::ifstream check(path);
    std::string first_line;
    if (!std::getline(check, first_line)) return false;

    std::string lower = first_line;
    std::transform(lower.begin(), lower.end(), lower.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    return lower.find("<!doctype") != std::string::npos ||
           lower.find("<html") != std::string::npos;
}

static bool valid_cached_pdb_file(const std::string& path) {
    // An unstattable cache entry is treated as INVALID, so the caller
    // re-downloads rather than aborting. Conservative direction.
    return flexaids::fs_safe::file_size_or(path) > 100 &&
           !file_looks_like_html_error_page(path);
}

static bool valid_cached_cif_file(const std::string& path) {
    // As valid_cached_pdb_file: unstattable => invalid => re-download.
    return flexaids::fs_safe::file_size_or(path) > 100 &&
           !file_looks_like_html_error_page(path);
}

// =============================================================================
// PDB/CIF download from RCSB
// =============================================================================

bool DatasetRunner::download_pdb(const std::string& pdb_id, const std::string& out_path) {
    // Check cache first
    if (valid_cached_pdb_file(out_path)) {
        return true;
    }
    if (fs::exists(out_path)) fs::remove(out_path);

    std::string upper_id = pdb_id;
    std::transform(upper_id.begin(), upper_id.end(), upper_id.begin(),
                   [](unsigned char c) { return std::toupper(c); });

    std::string url = "https://files.rcsb.org/download/" + upper_id + ".pdb";
    std::cout << tui::muted() << "  Downloading " << tui::reset() << upper_id << ".pdb ...\n";

    if (!http_download(url, out_path)) {
        // Try lowercase
        std::string lower_id = pdb_id;
        std::transform(lower_id.begin(), lower_id.end(), lower_id.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        url = "https://files.rcsb.org/download/" + lower_id + ".pdb";
        return http_download(url, out_path);
    }

    // Validate it's actually a PDB file (not an error page)
    std::ifstream check(out_path);
    std::string first_line;
    if (std::getline(check, first_line)) {
        if (first_line.find("<!DOCTYPE") != std::string::npos ||
            first_line.find("<html") != std::string::npos) {
            std::cerr << "  [ERROR] Got HTML instead of PDB for " << pdb_id << "\n";
            fs::remove(out_path);
            return false;
        }
    }

    return true;
}

bool DatasetRunner::download_cif(const std::string& pdb_id, const std::string& out_path) {
    if (valid_cached_cif_file(out_path)) {
        return true;
    }
    if (fs::exists(out_path)) fs::remove(out_path);

    std::string upper_id = pdb_id;
    std::transform(upper_id.begin(), upper_id.end(), upper_id.begin(),
                   [](unsigned char c) { return std::toupper(c); });

    std::string url = "https://files.rcsb.org/download/" + upper_id + ".cif";
    std::cout << tui::muted() << "  Downloading " << tui::reset() << upper_id << ".cif ...\n";
    if (!http_download(url, out_path)) return false;
    if (!valid_cached_cif_file(out_path)) {
        std::cerr << "  [ERROR] Got HTML or invalid mmCIF for " << pdb_id << "\n";
        if (fs::exists(out_path)) fs::remove(out_path);
        return false;
    }
    return true;
}

static bool pdb_contains_any_coords_close_to(
    const std::string& pdb_path,
    const std::vector<std::array<double,3>>& ref_xyz,
    double tol)
{
    if (ref_xyz.empty()) return false;

    std::ifstream in(pdb_path);
    if (!in) return false;

    const double tol_sq = tol * tol;
    std::string line;
    while (std::getline(in, line)) {
        if (line.size() < 54 ||
            (line.compare(0, 6, "ATOM  ") != 0 &&
             line.compare(0, 6, "HETATM") != 0)) {
            continue;
        }
        double x = 0.0, y = 0.0, z = 0.0;
        try {
            x = std::stod(line.substr(30, 8));
            y = std::stod(line.substr(38, 8));
            z = std::stod(line.substr(46, 8));
        } catch (...) {
            continue;
        }
        for (const auto& ref : ref_xyz) {
            const double dx = x - ref[0];
            const double dy = y - ref[1];
            const double dz = z - ref[2];
            if (dx*dx + dy*dy + dz*dz <= tol_sq) return true;
        }
    }
    return false;
}

bool DatasetRunner::download_structure(const std::string& pdb_id,
                                       const std::string& entry_dir,
                                       std::string& out_path) {
    std::string upper_id = pdb_id;
    std::transform(upper_id.begin(), upper_id.end(), upper_id.begin(),
                   [](unsigned char c) { return std::toupper(c); });

    ensure_dir(entry_dir);

    // Prefer PDB format: modify_pdb() uses fixed-column parsing that misreads
    // mmCIF atom_site loops (coordinates land in wrong columns → 0-999 Å range
    // → Vcontacts box dim³ = 333³ = 37M entries → ~2 GB allocation per worker).
    // PDB format gives correct coordinate parsing with dim ≈ 20-30 → box ~tiny.
    std::string pdb_path = entry_dir + "/" + upper_id + ".pdb";
    if (valid_cached_pdb_file(pdb_path)) {
        out_path = pdb_path;
        return true;  // already cached
    }
    if (fs::exists(pdb_path)) fs::remove(pdb_path);
    std::string cif_path = entry_dir + "/" + upper_id + ".cif";
    if (valid_cached_cif_file(cif_path)) {
        out_path = cif_path;
        return true;  // cached CIF is good enough when PDB is unavailable
    }
    if (fs::exists(cif_path)) fs::remove(cif_path);
    if (download_pdb(upper_id, pdb_path)) {
        out_path = pdb_path;
        return true;
    }

    // PDB unavailable (structure > 62,000 atoms or withdrawn) → fall back to CIF.
    if (valid_cached_cif_file(cif_path)) {
        out_path = cif_path;
        return true;
    }
    if (download_cif(upper_id, cif_path)) {
        out_path = cif_path;
        return true;
    }

    std::cerr << "  [ERROR] Both PDB and mmCIF unavailable for " << upper_id << "\n";
    out_path.clear();
    return false;
}

// =============================================================================
// PDB/mmCIF HETATM parsing
// =============================================================================

static std::string trim_copy(std::string value) {
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.front())))
        value.erase(value.begin());
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.back())))
        value.pop_back();
    return value;
}

static std::string upper_copy(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return std::toupper(c); });
    return value;
}

static bool standard_polymer_residue_code(const std::string& code) {
    static const std::set<std::string> polymer = {
        "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
        "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
        "SEC","PYL",
        "A","C","G","T","U","DA","DC","DG","DT","DU"
    };
    return polymer.count(upper_copy(trim_copy(code))) > 0;
}

static std::string normalize_token(std::string value) {
    return upper_copy(trim_copy(std::move(value)));
}

struct UnionFind {
    std::vector<int> parent;
    std::vector<int> size;

    explicit UnionFind(size_t n) : parent(n), size(n, 1) {
        std::iota(parent.begin(), parent.end(), 0);
    }

    int find(int x) {
        if (parent[x] == x) return x;
        parent[x] = find(parent[x]);
        return parent[x];
    }

    void unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (size[a] < size[b]) std::swap(a, b);
        parent[b] = a;
        size[a] += size[b];
    }
};

struct CifChemBond {
    std::string comp_id;
    std::string atom_id_1;
    std::string atom_id_2;
    std::string value_order;
    std::string aromatic_flag;
};

static int bond_order_from_cif_fields(const std::string& value_order,
                                      const std::string& aromatic_flag) {
    const std::string order = normalize_token(value_order);
    const std::string aromatic = normalize_token(aromatic_flag);

    if (aromatic == "Y" || aromatic == "YES" || order == "AROM" ||
        order == "AROMATIC" || order == "AR") {
        return 4;
    }
    if (order == "SING" || order == "SINGLE" || order == "1") return 1;
    if (order == "DOUB" || order == "DOUBLE" || order == "2") return 2;
    if (order == "TRIP" || order == "TRIPLE" || order == "3") return 3;
    if (order == "QUAD" || order == "QUADRUPLE" || order == "4") return 4;
    if (order == "DELO" || order == "DELOC" || order == "DELOCATED") return 4;
    return 1;
}

// ── KEKULIZED BOND ORDERS (FLEXAIDDS_KEKULIZE_LIGAND_SDF) ────────────────────
// bond_order_from_cif_fields() above returns MDL order 4 whenever the CCD's
// pdbx_aromatic_flag is Y, DISCARDING the value_order the CCD also supplies --
// and value_order for an aromatic ring is already a valid Kekule structure
// (alternating SING/DOUB). MEASURED CONSEQUENCE: an SDF whose aromatic ring is
// written as order 4 with no explicit hydrogens cannot be kekulized by RDKit
// (KekulizeException on the ring atoms of an N-heteroaromatic, whose NH has no
// explicit H to infer from), so MolFromMolFile returns None and PoseBusters
// emits a 0-BYTE table. On the Astex-84 roster that silently removed 7 targets
// from the denominator -- 1K3U 1N2V 1U1C 1U4D 1XOZ 1Y6R 2BSM -- reported as
// pb_pass=false rather than NOT ASSESSED.
//
// WHY ORDER 4 CANNOT SIMPLY BE REPLACED. SdfReader.cpp sets is_aromatic ONLY
// from `sb.type == 4`, and that drives three VCT atom types that feed CF:
// C.ar (4), N.ar (10) and O.co2 (15). Writing kekulized orders alone would
// silently re-type every aromatic carbon and change every score.
//
// THE FIX IS THEREFORE TWO-PART AND EXACT RATHER THAN HEURISTIC: write the
// kekulized order in the bond block (so RDKit sanitizes) AND carry the aromatic
// bond list in an SD data tag that SdfReader reads back to set is_aromatic
// identically. Typing is preserved BY CONSTRUCTION, not by argument. Ring
// perception is deliberately NOT used -- it would be a second heuristic.
//
// Scope: the CCD path only. bond_order_from_geometry() has no kekulized
// alternative (distances cannot resolve a Kekule assignment), so ligands
// reconstructed from geometry keep order 4 and are unaffected.
static bool kekulize_ligand_sdf_enabled() {
    const char* e = std::getenv("FLEXAIDDS_KEKULIZE_LIGAND_SDF");
    return e && *e && std::string(e) != "0";
}

// The CCD value_order alone, ignoring the aromatic flag: 1/2/3, never 4.
static int bond_order_kekule_from_cif(const std::string& value_order) {
    const std::string order = normalize_token(value_order);
    if (order == "SING" || order == "SINGLE" || order == "1") return 1;
    if (order == "DOUB" || order == "DOUBLE" || order == "2") return 2;
    if (order == "TRIP" || order == "TRIPLE" || order == "3") return 3;
    return 0;  // 0 = no usable Kekule order; caller must keep the legacy value
}

static bool bond_is_aromatic_from_cif(const std::string& value_order,
                                      const std::string& aromatic_flag) {
    const std::string order = normalize_token(value_order);
    const std::string aromatic = normalize_token(aromatic_flag);
    return (aromatic == "Y" || aromatic == "YES" || order == "AROM" ||
            order == "AROMATIC" || order == "AR");
}

// Geometry-based bond-order heuristic for inputs that carry no CCD bond table
// (PDB receptors without a companion .cif) or for individual bonds missing from
// the chem_comp_bond loop.  HETATM/CONECT connectivity is order-blind, so without
// this every extracted ligand collapses to an all-single saturated cage — the
// HUP/1GPK failure mode (lost lactam C=O, pyridone unsaturation, exocyclic C=C).
// Thresholds are deliberate upper bounds on canonical double-bond lengths.
static int bond_order_from_geometry(const std::string& elem_a,
                                    const std::string& elem_b,
                                    float dist, bool in_ring) {
    const std::string e1 = upper_copy(elem_a);
    const std::string e2 = upper_copy(elem_b);
    auto pair_is = [&](const char* a, const char* b) {
        return (e1 == a && e2 == b) || (e1 == b && e2 == a);
    };

    if (pair_is("C", "C")) {
        if (dist < 1.34f) return 2;                 // C=C
        if (in_ring && dist < 1.42f) return 4;      // aromatic C~C
        return 1;
    }
    if (pair_is("C", "O")) {
        return (dist < 1.28f) ? 2 : 1;              // carbonyl C=O
    }
    if (pair_is("C", "N")) {
        if (dist < 1.35f) return in_ring ? 4 : 2;   // aromatic C~N / imine C=N
        return 1;
    }
    if (pair_is("C", "S")) {
        return (dist < 1.65f) ? 2 : 1;              // thiocarbonyl C=S
    }
    return 1;
}

static std::vector<std::string> tokenize_cif_line_local(const std::string& line) {
    std::vector<std::string> tokens;
    size_t i = 0;
    while (i < line.size()) {
        while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (i >= line.size()) break;

        std::string token;
        if (line[i] == '\'' || line[i] == '"') {
            char quote = line[i++];
            while (i < line.size() && line[i] != quote) token += line[i++];
            if (i < line.size()) ++i;
        } else {
            while (i < line.size() && !std::isspace(static_cast<unsigned char>(line[i])))
                token += line[i++];
        }
        tokens.push_back(std::move(token));
    }
    return tokens;
}

static int cif_col(const std::vector<std::string>& headers, const std::string& name) {
    const std::string suffix = "." + name;
    for (size_t i = 0; i < headers.size(); ++i) {
        const std::string& header = headers[i];
        if (header.size() >= suffix.size() &&
            header.compare(header.size() - suffix.size(), suffix.size(), suffix) == 0) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

static std::string cif_val(const std::vector<std::string>& tokens, int idx) {
    if (idx < 0 || idx >= static_cast<int>(tokens.size())) return "?";
    return tokens[idx];
}

static float cif_float(const std::vector<std::string>& tokens, int idx) {
    std::string value = cif_val(tokens, idx);
    if (value == "?" || value == ".") return 0.0f;
    return static_cast<float>(std::atof(value.c_str()));
}

static int cif_int(const std::vector<std::string>& tokens, int idx) {
    std::string value = cif_val(tokens, idx);
    if (value == "?" || value == ".") return 0;
    return std::atoi(value.c_str());
}

// Parse _atom_site records of a given group ("HETATM" by default; pass "ATOM"
// to harvest polymer/peptide coordinates).  Kept name for call-site stability;
// the want_group parameter generalises it to the ATOM block used by the
// peptide-ligand fallback in extract_ligand().
static std::vector<PDBAtom> parse_cif_hetatm_local(const std::string& cif_path,
                                                   const std::string& want_group = "HETATM") {
    std::ifstream ifs(cif_path);
    if (!ifs) return {};

    std::vector<PDBAtom> atoms;
    std::vector<std::string> headers;
    bool reading_atom_site = false;
    bool in_atom_data = false;
    std::string line;
    int generated_serial = 1;

    auto process_tokens = [&](const std::vector<std::string>& tokens) {
        if (tokens.empty()) return;

        int group_col = cif_col(headers, "group_PDB");
        int id_col = cif_col(headers, "id");
        int elem_col = cif_col(headers, "type_symbol");
        int atom_col = cif_col(headers, "auth_atom_id");
        if (atom_col < 0) atom_col = cif_col(headers, "label_atom_id");
        int alt_col = cif_col(headers, "label_alt_id");
        int res_col = cif_col(headers, "auth_comp_id");
        if (res_col < 0) res_col = cif_col(headers, "label_comp_id");
        int chain_col = cif_col(headers, "auth_asym_id");
        if (chain_col < 0) chain_col = cif_col(headers, "label_asym_id");
        int seq_col = cif_col(headers, "auth_seq_id");
        if (seq_col < 0) seq_col = cif_col(headers, "label_seq_id");
        int x_col = cif_col(headers, "Cartn_x");
        int y_col = cif_col(headers, "Cartn_y");
        int z_col = cif_col(headers, "Cartn_z");
        int occ_col = cif_col(headers, "occupancy");
        int b_col = cif_col(headers, "B_iso_or_equiv");

        if (cif_val(tokens, group_col) != want_group) return;
        std::string alt = cif_val(tokens, alt_col);
        if (alt != "." && alt != "?" && alt != "A") return;
        if (x_col < 0 || y_col < 0 || z_col < 0) return;

        PDBAtom atom;
        atom.is_hetatm = (want_group == "HETATM");
        atom.serial = cif_int(tokens, id_col);
        if (atom.serial == 0) atom.serial = generated_serial++;
        atom.name = trim_copy(cif_val(tokens, atom_col));
        atom.altLoc = (alt == "." || alt == "?") ? " " : alt.substr(0, 1);
        atom.resName = trim_copy(cif_val(tokens, res_col));
        atom.chainID = trim_copy(cif_val(tokens, chain_col));
        atom.resSeq = cif_int(tokens, seq_col);
        atom.x = cif_float(tokens, x_col);
        atom.y = cif_float(tokens, y_col);
        atom.z = cif_float(tokens, z_col);
        atom.occupancy = (occ_col >= 0) ? cif_float(tokens, occ_col) : 1.0f;
        atom.tempFactor = (b_col >= 0) ? cif_float(tokens, b_col) : 0.0f;
        atom.element = trim_copy(cif_val(tokens, elem_col));
        if (atom.resName.empty() || atom.resName == "?" || atom.resName == ".") return;
        atoms.push_back(std::move(atom));
    };

    while (std::getline(ifs, line)) {
        std::string stripped = trim_copy(line);
        if (stripped.empty()) continue;

        if (stripped == "loop_") {
            headers.clear();
            reading_atom_site = false;
            in_atom_data = false;
            continue;
        }

        if (stripped.rfind("_atom_site.", 0) == 0 && !in_atom_data) {
            headers.push_back(stripped);
            reading_atom_site = true;
            continue;
        }

        if (reading_atom_site && !headers.empty()) {
            if (stripped[0] == '#' || stripped.rfind("_", 0) == 0) {
                if (in_atom_data) break;
                continue;
            }
            auto tokens = tokenize_cif_line_local(stripped);
            if (tokens.size() < headers.size()) {
                if (in_atom_data) break;
                continue;
            }
            in_atom_data = true;
            process_tokens(tokens);
        }
    }

    return atoms;
}

static std::vector<CifChemBond> parse_cif_chem_comp_bonds_local(const std::string& cif_path) {
    std::ifstream ifs(cif_path);
    if (!ifs) return {};

    std::vector<CifChemBond> bonds;
    std::vector<std::string> headers;
    bool reading_bond_loop = false;
    bool in_bond_data = false;
    std::string line;

    auto process_tokens = [&](const std::vector<std::string>& tokens) {
        if (tokens.empty()) return;

        int comp_col = cif_col(headers, "comp_id");
        int atom1_col = cif_col(headers, "atom_id_1");
        int atom2_col = cif_col(headers, "atom_id_2");
        int order_col = cif_col(headers, "value_order");
        int arom_col = cif_col(headers, "pdbx_aromatic_flag");

        CifChemBond bond;
        bond.comp_id = trim_copy(cif_val(tokens, comp_col));
        bond.atom_id_1 = trim_copy(cif_val(tokens, atom1_col));
        bond.atom_id_2 = trim_copy(cif_val(tokens, atom2_col));
        bond.value_order = trim_copy(cif_val(tokens, order_col));
        bond.aromatic_flag = trim_copy(cif_val(tokens, arom_col));

        if (bond.comp_id.empty() || bond.comp_id == "?" || bond.comp_id == "." ||
            bond.atom_id_1.empty() || bond.atom_id_1 == "?" || bond.atom_id_1 == "." ||
            bond.atom_id_2.empty() || bond.atom_id_2 == "?" || bond.atom_id_2 == ".") {
            return;
        }

        bonds.push_back(std::move(bond));
    };

    while (std::getline(ifs, line)) {
        std::string stripped = trim_copy(line);
        if (stripped.empty()) continue;

        if (stripped == "loop_") {
            headers.clear();
            reading_bond_loop = false;
            in_bond_data = false;
            continue;
        }

        if (stripped.rfind("_chem_comp_bond.", 0) == 0 && !in_bond_data) {
            headers.push_back(stripped);
            reading_bond_loop = true;
            continue;
        }

        if (reading_bond_loop && !headers.empty()) {
            if (stripped[0] == '#' || stripped.rfind("_", 0) == 0) {
                if (in_bond_data) break;
                continue;
            }
            auto tokens = tokenize_cif_line_local(stripped);
            if (tokens.size() < headers.size()) {
                if (in_bond_data) break;
                continue;
            }
            in_bond_data = true;
            process_tokens(tokens);
        }
    }

    return bonds;
}

std::vector<PDBAtom> DatasetRunner::parse_pdb_hetatm(const std::string& pdb_path) {
    std::vector<PDBAtom> atoms;
    std::ifstream ifs(pdb_path);
    if (!ifs) return atoms;

    std::string line;
    while (std::getline(ifs, line)) {
        // Pad line to at least 80 characters for safe substring extraction
        while (line.size() < 80) line += ' ';

        bool is_hetatm = (line.substr(0, 6) == "HETATM");
        if (!is_hetatm) continue;

        PDBAtom atom;
        atom.is_hetatm = true;

        // PDB format column extraction (1-based indexing in spec, 0-based here)
        try {
            atom.serial  = std::stoi(line.substr(6, 5));
        } catch (...) { atom.serial = 0; }

        atom.name    = line.substr(12, 4);
        atom.altLoc  = line.substr(16, 1);
        atom.resName = line.substr(17, 3);
        atom.chainID = line.substr(21, 1);

        try {
            atom.resSeq = std::stoi(line.substr(22, 4));
        } catch (...) { atom.resSeq = 0; }

        try {
            atom.x = std::stof(line.substr(30, 8));
            atom.y = std::stof(line.substr(38, 8));
            atom.z = std::stof(line.substr(46, 8));
        } catch (...) {
            continue; // skip atoms with bad coordinates
        }

        try {
            atom.occupancy   = std::stof(line.substr(54, 6));
        } catch (...) { atom.occupancy = 1.0f; }

        try {
            atom.tempFactor  = std::stof(line.substr(60, 6));
        } catch (...) { atom.tempFactor = 0.0f; }

        if (line.size() >= 78) {
            atom.element = line.substr(76, 2);
            // Trim whitespace
            while (!atom.element.empty() && atom.element.front() == ' ')
                atom.element.erase(atom.element.begin());
            while (!atom.element.empty() && atom.element.back() == ' ')
                atom.element.pop_back();
        }

        // Trim residue name
        while (!atom.resName.empty() && atom.resName.front() == ' ')
            atom.resName.erase(atom.resName.begin());
        while (!atom.resName.empty() && atom.resName.back() == ' ')
            atom.resName.pop_back();

        // Trim atom name
        while (!atom.name.empty() && atom.name.front() == ' ')
            atom.name.erase(atom.name.begin());
        while (!atom.name.empty() && atom.name.back() == ' ')
            atom.name.pop_back();

        atoms.push_back(std::move(atom));
    }

    return atoms;
}

// Parse ATOM (polymer) records from a legacy PDB file.  Mirrors the column
// extraction of parse_pdb_hetatm but harvests the ATOM block, used by the
// peptide-ligand fallback when a structure carries its cognate ligand as a
// short polypeptide chain (e.g. 1TW6: the Smac AVPI motif in chain C) rather
// than as a HETATM small molecule.
static std::vector<PDBAtom> parse_pdb_atom_records_local(const std::string& pdb_path) {
    std::vector<PDBAtom> atoms;
    std::ifstream ifs(pdb_path);
    if (!ifs) return atoms;

    std::string line;
    while (std::getline(ifs, line)) {
        while (line.size() < 80) line += ' ';
        if (line.compare(0, 6, "ATOM  ") != 0) continue;

        PDBAtom atom;
        atom.is_hetatm = false;
        try { atom.serial = std::stoi(line.substr(6, 5)); } catch (...) { atom.serial = 0; }
        atom.name    = line.substr(12, 4);
        atom.altLoc  = line.substr(16, 1);
        atom.resName = line.substr(17, 3);
        atom.chainID = line.substr(21, 1);
        try { atom.resSeq = std::stoi(line.substr(22, 4)); } catch (...) { atom.resSeq = 0; }
        try {
            atom.x = std::stof(line.substr(30, 8));
            atom.y = std::stof(line.substr(38, 8));
            atom.z = std::stof(line.substr(46, 8));
        } catch (...) { continue; }
        try { atom.occupancy  = std::stof(line.substr(54, 6)); } catch (...) { atom.occupancy = 1.0f; }
        try { atom.tempFactor = std::stof(line.substr(60, 6)); } catch (...) { atom.tempFactor = 0.0f; }
        if (line.size() >= 78) {
            atom.element = line.substr(76, 2);
            while (!atom.element.empty() && atom.element.front() == ' ')
                atom.element.erase(atom.element.begin());
            while (!atom.element.empty() && atom.element.back() == ' ')
                atom.element.pop_back();
        }
        atom.resName = trim_copy(atom.resName);
        atom.name    = trim_copy(atom.name);
        atom.chainID = trim_copy(atom.chainID);
        atoms.push_back(std::move(atom));
    }
    return atoms;
}

// Peptide-ligand fallback selector.
//
// A handful of benchmark complexes co-crystallise their cognate ligand as a
// short polypeptide rather than a HETATM small molecule.  The canonical case is
// 1TW6 (ML-IAP/XIAP BIR domain): the only HETATM groups are buffer/ion species
// (BTB, EDO, ZN, LI) — all correctly blacklisted — while the actual ligand is
// the Smac-derived AVPI tetrapeptide sitting in the IAP-binding (IBM) groove,
// stored as ATOM records in a dedicated short chain.  HETATM-only extraction
// therefore reports "only blacklisted cofactors" and the entry is skipped.
//
// This selector scans the ATOM polymer chains and returns the atoms of the most
// ligand-like short peptide: an all-standard-amino-acid chain of 2..kMaxPepRes
// residues, present alongside a clearly larger receptor chain (>= kMinRecRes
// residues) so we never mistake a small stand-alone protein for a ligand.  When
// several qualify (1TW6 has two symmetry copies, chains C=AVPI and D=AVPIAQ) the
// shortest is chosen — the minimal, cleanest motif — with chain ID as a stable
// tie-break.  Returns an empty vector when no peptide ligand is identifiable, in
// which case extract_ligand keeps its original failure behaviour.
static std::vector<PDBAtom> collect_peptide_ligand_atoms(const std::string& structure_path) {
    constexpr size_t kMaxPepRes = 30;   // upper bound on a "ligand" peptide length
    constexpr size_t kMinRecRes = 50;   // a real receptor chain must be at least this long

    std::string lower = structure_path;
    std::transform(lower.begin(), lower.end(), lower.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    const bool is_cif =
        (lower.size() >= 4 && lower.rfind(".cif") == lower.size() - 4) ||
        (lower.size() >= 6 && lower.rfind(".mmcif") == lower.size() - 6);

    std::vector<PDBAtom> atoms = is_cif
        ? parse_cif_hetatm_local(structure_path, "ATOM")
        : parse_pdb_atom_records_local(structure_path);
    if (atoms.empty()) return {};

    struct ChainInfo {
        std::set<int>       residues;
        std::vector<size_t> atom_idx;
        bool                all_standard = true;
    };
    std::map<std::string, ChainInfo> chains;
    for (size_t i = 0; i < atoms.size(); ++i) {
        const auto& a = atoms[i];
        // Keep only the primary alternate conformer.
        if (a.altLoc != " " && a.altLoc != "" && a.altLoc != "A") continue;
        ChainInfo& ci = chains[a.chainID];
        ci.residues.insert(a.resSeq);
        ci.atom_idx.push_back(i);
        if (!standard_polymer_residue_code(a.resName)) ci.all_standard = false;
    }
    if (chains.empty()) return {};

    size_t max_res = 0;
    for (const auto& [cid, ci] : chains) max_res = std::max(max_res, ci.residues.size());
    if (max_res < kMinRecRes) return {};   // no clear receptor → do not guess a ligand

    const std::string* best = nullptr;
    size_t best_res = std::numeric_limits<size_t>::max();
    for (const auto& [cid, ci] : chains) {
        const size_t nres = ci.residues.size();
        if (nres < 2 || nres > kMaxPepRes) continue;   // too short / too long to be a peptide ligand
        if (!ci.all_standard)              continue;   // contains non-standard residue → not a clean peptide
        if (nres < best_res || (nres == best_res && best && cid < *best)) {
            best_res = nres;
            best = &cid;
        }
    }
    if (!best) return {};

    std::vector<PDBAtom> out;
    out.reserve(chains[*best].atom_idx.size());
    for (size_t i : chains[*best].atom_idx) out.push_back(atoms[i]);
    return out;
}

// Detect a degenerate "all-single-bond" cached ligand.  Some early extractions
// wrote SDF/MOL2 files in which every bond is order 1, even for molecules that
// clearly contain rings.  With no double-bond / aromatic information the
// downstream typing pipeline cannot perceive aromaticity, so an aromatic ring
// (benzene, thiophene, …) is scored as aliphatic sp3 carbon — e.g. 1GM8/SOX
// docked at 12.17 Å instead of 1.96 Å because its benzene+thiophene carbons
// were typed C.3 (3) rather than C.AR (4).  This is a chemistry-quality defect
// in the cache itself, independent of the extractor version stamp, so it must
// invalidate the cache and force a fresh re-extraction.
//
// Heuristic: a molecule "has rings" when its cyclomatic number
// (nbonds - natoms + n_connected_components) >= 1.  If it has rings AND every
// bond is order 1, the cache is degenerate.  Hydrogens are terminal and net
// cyclomatic-neutral, so counting them is harmless.  Any parse failure returns
// false (fail safe: do not churn a cache we cannot understand).
static bool ligand_bonds_degenerate(const std::string& path) {
    std::ifstream in(path);
    if (!in.is_open()) return false;
    std::vector<std::string> lines;
    {
        std::string l;
        while (std::getline(in, l)) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            lines.push_back(l);
        }
    }
    if (lines.size() < 5) return false;

    std::string ext = fs::path(path).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    const bool is_mol2 = (ext == ".mol2");

    int natoms = 0;
    std::vector<std::pair<int, int>> edges;  // 1-based atom index pairs
    bool all_single = true;

    if (is_mol2) {
        size_t a0 = std::string::npos, a1 = lines.size();
        for (size_t i = 0; i < lines.size(); ++i)
            if (lines[i].rfind("@<TRIPOS>ATOM", 0) == 0) { a0 = i + 1; break; }
        if (a0 == std::string::npos) return false;
        for (size_t i = a0; i < lines.size(); ++i)
            if (lines[i].rfind("@<TRIPOS>", 0) == 0) { a1 = i; break; }
        for (size_t i = a0; i < a1; ++i)
            if (!lines[i].empty()) ++natoms;

        size_t b0 = std::string::npos, b1 = lines.size();
        for (size_t i = 0; i < lines.size(); ++i)
            if (lines[i].rfind("@<TRIPOS>BOND", 0) == 0) { b0 = i + 1; break; }
        if (b0 == std::string::npos) return false;
        for (size_t i = b0; i < lines.size(); ++i)
            if (lines[i].rfind("@<TRIPOS>", 0) == 0) { b1 = i; break; }
        for (size_t i = b0; i < b1; ++i) {
            std::istringstream ss(lines[i]);
            std::string id, a, b, type;
            if (!(ss >> id >> a >> b >> type)) continue;
            try { edges.emplace_back(std::stoi(a), std::stoi(b)); }
            catch (...) { continue; }
            if (type != "1") all_single = false;  // 2,3,ar,am → has order info
        }
    } else {
        // SDF V2000: counts line is lines[3] (aaabbb...), bonds follow atoms.
        int nbonds = 0;
        try {
            natoms = std::stoi(lines[3].substr(0, 3));
            nbonds = std::stoi(lines[3].substr(3, 3));
        } catch (...) { return false; }
        if (natoms <= 0 || nbonds < 0) return false;
        const size_t bstart = 4 + static_cast<size_t>(natoms);
        if (bstart + static_cast<size_t>(nbonds) > lines.size()) return false;
        for (int i = 0; i < nbonds; ++i) {
            const std::string& l = lines[bstart + i];
            int a = 0, b = 0, order = 0;
            try {
                a = std::stoi(l.substr(0, 3));
                b = std::stoi(l.substr(3, 3));
                order = std::stoi(l.substr(6, 3));
            } catch (...) { continue; }
            edges.emplace_back(a, b);
            if (order != 1) all_single = false;
        }
    }

    if (natoms <= 0 || edges.empty()) return false;
    if (!all_single) return false;  // has bond-order info → not degenerate

    // Ring test via cyclomatic number: nbonds - natoms + components >= 1.
    std::vector<int> parent(natoms + 1);
    for (int i = 0; i <= natoms; ++i) parent[i] = i;
    std::function<int(int)> find = [&](int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    for (const auto& e : edges) {
        if (e.first < 1 || e.first > natoms || e.second < 1 || e.second > natoms)
            return false;  // malformed index → fail safe
        parent[find(e.first)] = find(e.second);
    }
    int components = 0;
    for (int i = 1; i <= natoms; ++i)
        if (find(i) == i) ++components;
    const int cyclomatic =
        static_cast<int>(edges.size()) - natoms + components;
    return cyclomatic >= 1;  // has at least one ring and all bonds order 1
}

// Count rotatable bonds in an SDF (V2000) file for eval-budget scaling.
// A bond counts when: (1) bond order == 1, (2) it is a bridge (acyclic —
// its removal disconnects the molecule), and (3) both endpoints have graph
// degree ≥ 2 (non-terminal).  Benchmark SDFs are extracted from HETATM
// records without explicit H, so graph degree == heavy-atom degree.
// Returns 0 on parse failure or for genuinely rigid molecules.
static int count_rotatable_bonds_sdf(const std::string& path) {
    std::string ext = fs::path(path).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c){ return std::tolower(c); });
    if (ext != ".sdf" && ext != ".mol") return 0;

    std::ifstream in(path);
    if (!in.is_open()) return 0;
    std::vector<std::string> lines;
    {
        std::string l;
        while (std::getline(in, l)) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            lines.push_back(l);
        }
    }
    if (lines.size() < 5) return 0;

    int natoms = 0, nbonds_count = 0;
    try {
        natoms       = std::stoi(lines[3].substr(0, 3));
        nbonds_count = std::stoi(lines[3].substr(3, 3));
    } catch (...) { return 0; }
    if (natoms <= 0 || nbonds_count <= 0) return 0;
    const size_t bstart = 4 + static_cast<size_t>(natoms);
    if (bstart + static_cast<size_t>(nbonds_count) > lines.size()) return 0;

    // Build adjacency list: adj[i] = {(neighbour, bond_order), ...}
    std::vector<std::vector<std::pair<int,int>>> adj(natoms);
    for (int i = 0; i < nbonds_count; ++i) {
        const std::string& bl = lines[bstart + i];
        if (bl.size() < 9) continue;
        int a = 0, b = 0, order = 0;
        try {
            a     = std::stoi(bl.substr(0, 3)) - 1;  // 0-based
            b     = std::stoi(bl.substr(3, 3)) - 1;
            order = std::stoi(bl.substr(6, 3));
        } catch (...) { continue; }
        if (a < 0 || b < 0 || a >= natoms || b >= natoms || a == b) continue;
        adj[a].emplace_back(b, order);
        adj[b].emplace_back(a, order);
    }

    // Bridge test via BFS: removing edge (u,v) disconnects v from u.
    auto is_bridge = [&](int u, int v) -> bool {
        std::vector<bool> seen(natoms, false);
        std::vector<int> bfs;
        bfs.reserve(static_cast<size_t>(natoms));
        bfs.push_back(u);
        seen[u] = true;
        for (size_t qi = 0; qi < bfs.size(); ++qi) {
            int x = bfs[qi];
            for (const auto& nb : adj[x]) {
                int y = nb.first;
                if ((x == u && y == v) || (x == v && y == u)) continue;
                if (!seen[y]) { seen[y] = true; bfs.push_back(y); }
            }
        }
        return !seen[v];
    };

    int fdih = 0;
    for (int u = 0; u < natoms; ++u) {
        for (const auto& nb : adj[u]) {
            int v = nb.first, order = nb.second;
            if (v <= u) continue;           // count each edge once
            if (order != 1) continue;       // only single bonds are rotatable
            if ((int)adj[u].size() < 2 || (int)adj[v].size() < 2) continue;  // terminal
            if (is_bridge(u, v)) ++fdih;
        }
    }
    return fdih;
}

// Count ring-pucker degrees of freedom in an SDF (V2000) for eval-budget
// scaling when ring flex is enabled. Ring pucker is a side-channel gene that
// does NOT pass through FA->npar/map_par, so the standard n_genes = 4 + fdih
// count misses it. Proxy: each ring oxygen (an O with heavy-degree 2 whose
// both bonds are ring bonds, i.e. non-bridges) marks one sugar/ether ring that
// contributes a pucker phase. Counts furanose and pyranose ring oxygens alike;
// over-counting pyranose (whose apply is currently a no-op) only grows the
// budget slightly, which is harmless. Returns 0 on parse failure.
static int count_ring_pucker_dof_sdf(const std::string& path) {
    std::string ext = fs::path(path).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c){ return std::tolower(c); });
    if (ext != ".sdf" && ext != ".mol") return 0;

    std::ifstream in(path);
    if (!in.is_open()) return 0;
    std::vector<std::string> lines;
    {
        std::string l;
        while (std::getline(in, l)) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            lines.push_back(l);
        }
    }
    if (lines.size() < 5) return 0;

    int natoms = 0, nbonds_count = 0;
    try {
        natoms       = std::stoi(lines[3].substr(0, 3));
        nbonds_count = std::stoi(lines[3].substr(3, 3));
    } catch (...) { return 0; }
    if (natoms <= 0 || nbonds_count <= 0) return 0;
    const size_t bstart = 4 + static_cast<size_t>(natoms);
    if (bstart + static_cast<size_t>(nbonds_count) > lines.size()) return 0;

    // Element symbols from the atom block (cols 31-33, 0-based 31).
    std::vector<std::string> elem(natoms);
    for (int i = 0; i < natoms; ++i) {
        const std::string& al = lines[4 + i];
        std::string e = (al.size() >= 34) ? al.substr(31, 3) : "";
        // trim
        size_t s = e.find_first_not_of(" \t");
        size_t f = e.find_last_not_of(" \t");
        elem[i] = (s == std::string::npos) ? "" : e.substr(s, f - s + 1);
    }

    std::vector<std::vector<int>> adj(natoms);
    for (int i = 0; i < nbonds_count; ++i) {
        const std::string& bl = lines[bstart + i];
        if (bl.size() < 9) continue;
        int a = 0, b = 0;
        try {
            a = std::stoi(bl.substr(0, 3)) - 1;
            b = std::stoi(bl.substr(3, 3)) - 1;
        } catch (...) { continue; }
        if (a < 0 || b < 0 || a >= natoms || b >= natoms || a == b) continue;
        adj[a].push_back(b);
        adj[b].push_back(a);
    }

    auto is_bridge = [&](int u, int v) -> bool {
        std::vector<bool> seen(natoms, false);
        std::vector<int> bfs; bfs.reserve(natoms);
        bfs.push_back(u); seen[u] = true;
        for (size_t qi = 0; qi < bfs.size(); ++qi) {
            int x = bfs[qi];
            for (int y : adj[x]) {
                if ((x == u && y == v) || (x == v && y == u)) continue;
                if (!seen[y]) { seen[y] = true; bfs.push_back(y); }
            }
        }
        return !seen[v];
    };

    int ring_o = 0;
    for (int u = 0; u < natoms; ++u) {
        if (elem[u] != "O" || adj[u].size() != 2) continue;
        bool both_ring = true;
        for (int v : adj[u]) if (is_bridge(u, v)) { both_ring = false; break; }
        if (both_ring) ++ring_o;
    }
    return ring_o;
}

static bool ligand_sdf_is_current(const std::string& sdf_path,
                                  const std::string& structure_path) {
    if (!fs::exists(sdf_path) || fs::is_directory(sdf_path)) return false;
    std::error_code ec;
    if (fs::file_size(sdf_path, ec) == 0 || ec) return false;

    // Force a rebuild whenever the source structure is newer than the cache.
    ec.clear();
    auto sdf_time = fs::last_write_time(sdf_path, ec);
    if (ec) return false;

    std::error_code src_ec;
    if (fs::exists(structure_path)) {
        auto src_time = fs::last_write_time(structure_path, src_ec);
        if (!src_ec && src_time > sdf_time) return false;
    }

    // Also check companion CIF freshness when structure is PDB.
    // Bond orders come from the CIF; a newer CIF means we need to re-extract.
    {
        std::string lp = structure_path;
        std::transform(lp.begin(), lp.end(), lp.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        if (lp.size() >= 4 && lp.rfind(".pdb") == lp.size() - 4) {
            std::string companion_cif = structure_path.substr(0, structure_path.size() - 4) + ".cif";
            std::error_code cif_ec;
            if (fs::exists(companion_cif, cif_ec) && !cif_ec) {
                auto cif_time = fs::last_write_time(companion_cif, cif_ec);
                if (!cif_ec && cif_time > sdf_time) return false;
            }
        }
    }

    std::ifstream ifs(sdf_path);
    if (!ifs) return false;
    std::string header[4];
    int nhdr = 0;
    bool has_stamp = false;
    for (int i = 0; i < 4 && std::getline(ifs, header[i]); ++i) {
        ++nhdr;
        if (header[i].find("FLEXAIDDS_LIGAND_EXTRACTOR_V5") != std::string::npos)
            has_stamp = true;
    }
    if (!has_stamp || nhdr < 1) return false;

    // Stale-cofactor guard (extraction root-cause fix).  Early benchmark runs
    // cached ligand SDFs that were extracted BEFORE the cofactor blacklist
    // existed, so the docking target is a ubiquitous cofactor / detergent
    // (1G9V→HEM, 1HNN→SAH, 1A4Q→DPC) instead of the cognate drug — and because
    // those caches still carry the current V3 stamp the old check happily reused
    // them.  The extractor writes the ligand's 3-letter residue code as the SDF
    // title (line 1), so if that title is now blacklisted/excluded the cache is
    // stale by definition: force a re-extraction (which will skip the cofactor
    // and select the real ligand: RQ3, SKF, …).
    std::string title = header[0];
    while (!title.empty() && (title.back()==' '||title.back()=='\t'||title.back()=='\r'))
        title.pop_back();
    while (!title.empty() && (title.front()==' '||title.front()=='\t'))
        title.erase(title.begin());
    std::transform(title.begin(), title.end(), title.begin(),
                   [](unsigned char c){ return std::toupper(c); });
    if (!title.empty() && cofactor_blacklist().count(title)) {
        std::cerr << "  [CACHE] stale cofactor ligand '" << title << "' in "
                  << sdf_path << " — forcing re-extraction\n";
        return false;
    }

    // Bond-order quality guard.  A ringed molecule whose every bond is order 1
    // carries no aromaticity/hybridisation information, so its aromatic carbons
    // are scored as aliphatic sp3 — the 1GM8/SOX 12.17 Å scoring regression.
    // Such a cache is degenerate regardless of its version stamp: invalidate it.
    if (ligand_bonds_degenerate(sdf_path)) {
        std::cerr << "  [CACHE] degenerate all-single-bond ligand in "
                  << sdf_path << " (ring present, no double/aromatic bonds) — "
                  << "forcing re-extraction\n";
        return false;
    }
    return true;
}

// =============================================================================
// Ligand extraction: HETATM → SDF
// =============================================================================

bool DatasetRunner::extract_ligand(const std::string& structure_path,
                                    const std::string& out_sdf) {
    std::string lower_path = structure_path;
    std::transform(lower_path.begin(), lower_path.end(), lower_path.begin(),
                   [](unsigned char c) { return std::tolower(c); });

    std::vector<PDBAtom> hetatm_atoms;
    if (lower_path.size() >= 4 &&
        (lower_path.rfind(".cif") == lower_path.size() - 4 ||
         (lower_path.size() >= 7 && lower_path.rfind(".mmcif") == lower_path.size() - 7))) {
        hetatm_atoms = parse_cif_hetatm_local(structure_path);
    } else {
        hetatm_atoms = parse_pdb_hetatm(structure_path);
    }

    if (hetatm_atoms.empty()) {
        std::cerr << "  [WARN] No HETATM records in " << structure_path << "\n";
        return false;
    }

    // Group HETATM atoms by (resName, chainID, resSeq) triplet, but we keep the
    // full atom pool and later select the largest connected component.  This
    // handles ligands split across multiple HETATM records (e.g. APC + PC) and
    // avoids the old "largest residue only" truncation bug.
    struct ResidueKey {
        std::string resName;
        std::string chainID;
        int resSeq;
        bool operator<(const ResidueKey& o) const {
            if (resName != o.resName) return resName < o.resName;
            if (chainID != o.chainID) return chainID < o.chainID;
            return resSeq < o.resSeq;
        }
    };

    std::vector<PDBAtom> ligand_atoms;
    ligand_atoms.reserve(hetatm_atoms.size());

    std::map<ResidueKey, std::vector<size_t>> residue_groups;
    const auto& excl      = excluded_residues();
    const auto& blacklist = cofactor_blacklist();
    const auto& glycans   = glycan_residues();

    // Soft glycan / soft-cofactor deprioritisation (see glycan_residues() and
    // soft_cofactor_residues()).  A glycan or biotin is the ligand ONLY when no
    // harder organic candidate exists; otherwise a co-crystallised drug wins.
    // Pre-scan for any non-glycan, non-soft-cofactor, non-cofactor, non-buffer
    // HETATM residue.
    const auto& soft_cofactors = soft_cofactor_residues();
    bool has_hard_organic_candidate = false;
    for (const auto& atom : hetatm_atoms) {
        if (atom.altLoc != " " && atom.altLoc != "" && atom.altLoc != "A") continue;
        if (blacklist.count(atom.resName)) continue;
        if (excl.count(atom.resName))      continue;
        if (glycans.count(atom.resName))   continue;
        if (soft_cofactors.count(atom.resName)) continue;
        has_hard_organic_candidate = true;
        break;
    }
    // Alias kept for glycan branch readability (same predicate).
    const bool has_nonglycan_candidate = has_hard_organic_candidate;

    // Tally blacklisted cofactor residues that we skip, keyed by resName, so the
    // fallback chain (e.g. "SAH(26) → SKF(28)") can be reported once the real
    // docking target is resolved.  Insertion order is preserved for the log.
    std::map<std::string, int> skipped_cofactors;       // resName -> heavy-atom count
    std::vector<std::string>    skipped_cofactor_order;  // first-seen order
    std::map<std::string, int> skipped_glycans;         // resName -> heavy-atom count
    std::vector<std::string>    skipped_glycan_order;    // first-seen order
    std::map<std::string, int> skipped_soft_cofactors;  // resName -> heavy-atom count
    std::vector<std::string>    skipped_soft_order;

    for (const auto& atom : hetatm_atoms) {
        // Skip alternate conformers (keep only first)
        if (atom.altLoc != " " && atom.altLoc != "" && atom.altLoc != "A") continue;

        // Never select a ubiquitous biochemical cofactor as the docking target.
        // Record it for the fallback log, then fall through to the next residue.
        if (blacklist.count(atom.resName)) {
            if (skipped_cofactors.find(atom.resName) == skipped_cofactors.end())
                skipped_cofactor_order.push_back(atom.resName);
            skipped_cofactors[atom.resName]++;
            continue;
        }
        // Deprioritise glycosylation sugars when a real ligand is present.
        if (has_nonglycan_candidate && glycans.count(atom.resName)) {
            if (skipped_glycans.find(atom.resName) == skipped_glycans.end())
                skipped_glycan_order.push_back(atom.resName);
            skipped_glycans[atom.resName]++;
            continue;
        }
        // Soft cofactors (BTN biotin): drop only when a harder organic candidate
        // coexists (prosthetic biotin + drug); keep when sole organic HETATM
        // (1STP cognate redock).
        if (has_hard_organic_candidate && soft_cofactors.count(atom.resName)) {
            if (skipped_soft_cofactors.find(atom.resName) == skipped_soft_cofactors.end())
                skipped_soft_order.push_back(atom.resName);
            skipped_soft_cofactors[atom.resName]++;
            continue;
        }
        // Skip excluded residues (water, ions, buffers, hard enzyme cofactors)
        if (excl.count(atom.resName)) continue;

        ResidueKey key{atom.resName, atom.chainID, atom.resSeq};
        residue_groups[key].push_back(ligand_atoms.size());
        ligand_atoms.push_back(atom);
    }

    // Peptide-ligand fallback.  When no HETATM small molecule survives the
    // cofactor/buffer/glycan filters, the cognate ligand may be a short
    // polypeptide stored as ATOM records (e.g. 1TW6: Smac AVPI tetrapeptide in
    // the IBM groove; the only HETATM are BTB/EDO/ZN/LI buffers).  Harvest that
    // peptide chain and feed it through the identical bond-perception + SDF
    // pipeline below.
    if (residue_groups.empty()) {
        std::vector<PDBAtom> peptide = collect_peptide_ligand_atoms(structure_path);
        if (peptide.size() >= 3) {
            const std::string pep_chain = peptide.front().chainID;
            std::cerr << "  [LIGAND] " << structure_path
                      << ": no non-cofactor HETATM ligand";
            if (!skipped_cofactor_order.empty()) {
                std::cerr << " (skipped buffer/cofactor ";
                for (size_t i = 0; i < skipped_cofactor_order.size(); ++i)
                    std::cerr << (i ? ", " : "") << skipped_cofactor_order[i]
                              << "(" << skipped_cofactors[skipped_cofactor_order[i]] << ")";
                std::cerr << ")";
            }
            std::cerr << " — falling back to peptide chain " << pep_chain
                      << " (" << peptide.size() << " atoms, N-term "
                      << trim_copy(peptide.front().resName) << ")\n";

            ligand_atoms = std::move(peptide);
            residue_groups.clear();
            for (size_t i = 0; i < ligand_atoms.size(); ++i) {
                ResidueKey key{ligand_atoms[i].resName, ligand_atoms[i].chainID,
                               ligand_atoms[i].resSeq};
                residue_groups[key].push_back(i);
            }
        }
    }

    if (residue_groups.empty()) {
        if (!skipped_cofactor_order.empty()) {
            std::cerr << "  [WARN] Every non-water HETATM residue in " << structure_path
                      << " is a blacklisted cofactor (";
            for (size_t i = 0; i < skipped_cofactor_order.size(); ++i) {
                const std::string& nm = skipped_cofactor_order[i];
                std::cerr << (i ? ", " : "") << nm << "(" << skipped_cofactors[nm] << ")";
            }
            std::cerr << ") — no docking target to extract\n";
        }
        std::cerr << "  [WARN] No valid ligand residues in " << structure_path << "\n";
        return false;
    }

    if (ligand_atoms.size() < 3) {
        std::cerr << "  [WARN] Ligand too small (" << ligand_atoms.size()
                  << " atoms) in " << structure_path << "\n";
        return false;
    }

    // ── Collect bonds before writing (counts line needs the total) ──────────
    // Priority:
    //   1. Explicit connectivity from PDB CONECT records
    //   2. mmCIF chemical component bond tables
    //   3. Distance-based bridging for split ligands / missing bond tables

    std::map<int, size_t> serial_to_idx;
    for (size_t i = 0; i < ligand_atoms.size(); ++i) {
        serial_to_idx[ligand_atoms[i].serial] = i;
    }

    auto add_bond = [&](size_t i, size_t j, int order,
                        std::map<std::pair<size_t, size_t>, int>& bonds) -> bool {
        if (i == j) return false;
        if (i > j) std::swap(i, j);
        auto key = std::make_pair(i, j);
        auto it = bonds.find(key);
        if (it == bonds.end() || order > it->second) {
            bonds[key] = order;
            return true;
        }
        return false;
    };

    std::map<std::pair<size_t, size_t>, int> bonds;
    // Bonds the CCD flagged aromatic. Populated only on the CCD path and only
    // under FLEXAIDDS_KEKULIZE_LIGAND_SDF; emitted as an SD tag by the writer so
    // SdfReader can restore is_aromatic without relying on MDL order 4.
    std::set<std::pair<size_t, size_t>> aromatic_bonds;

    // Bonds whose order came straight from the CCD chem_comp_bond loop.  These
    // are authoritative and must never be overwritten by the geometry heuristic.
    std::set<std::pair<size_t, size_t>> cif_bonded;

    // (1) PDB CONECT records
    {
        std::ifstream pdb_ifs(structure_path);
        std::string line;
        while (std::getline(pdb_ifs, line)) {
            if (line.size() < 6 || line.substr(0, 6) != "CONECT") continue;
            while (line.size() < 31) line += ' ';
            int central = 0;
            try { central = std::stoi(line.substr(6, 5)); } catch (...) { continue; }
            auto central_it = serial_to_idx.find(central);
            if (central_it == serial_to_idx.end()) continue;

            for (int col = 11; col < 31 && col + 5 <= static_cast<int>(line.size()); col += 5) {
                std::string s = line.substr(col, 5);
                if (s.find_first_not_of(" ") == std::string::npos) continue;
                int bonded = 0;
                try { bonded = std::stoi(s); } catch (...) { continue; }
                auto bonded_it = serial_to_idx.find(bonded);
                if (bonded_it == serial_to_idx.end()) continue;
                add_bond(central_it->second, bonded_it->second, 1, bonds);
            }
        }
    }

    // (2) mmCIF chem_comp_bond tables
    // When structure is a PDB file, check for a companion .cif in the same directory.
    // PDB CONECT records carry no bond-order information; the CIF _chem_comp_bond loop
    // has explicit SING/DOUB/AROM value_order fields that we need for correct VCT typing.
    {
        std::string cif_source;
        if (lower_path.size() >= 4 &&
            (lower_path.rfind(".cif") == lower_path.size() - 4 ||
             (lower_path.size() >= 7 && lower_path.rfind(".mmcif") == lower_path.size() - 7))) {
            cif_source = structure_path;  // structure IS already a CIF
        } else if (lower_path.size() >= 4 && lower_path.rfind(".pdb") == lower_path.size() - 4) {
            // PDB receptor — look for companion .cif in same directory for bond orders
            std::string companion = structure_path.substr(0, structure_path.size() - 4) + ".cif";
            std::error_code comp_ec;
            if (fs::exists(companion, comp_ec) && !comp_ec &&
                fs::file_size(companion, comp_ec) > 100 && !comp_ec) {
                cif_source = companion;
            }
        }

        if (!cif_source.empty()) {
            auto cif_bonds = parse_cif_chem_comp_bonds_local(cif_source);
            if (!cif_bonds.empty()) {
                for (const auto& [key, indices] : residue_groups) {
                    const std::string key_comp = normalize_token(key.resName);
                    std::map<std::string, size_t> atom_lookup;
                    for (size_t idx : indices) {
                        atom_lookup.emplace(normalize_token(ligand_atoms[idx].name), idx);
                    }

                    for (const auto& bond : cif_bonds) {
                        if (normalize_token(bond.comp_id) != key_comp) continue;
                        auto a1_it = atom_lookup.find(normalize_token(bond.atom_id_1));
                        auto a2_it = atom_lookup.find(normalize_token(bond.atom_id_2));
                        if (a1_it == atom_lookup.end() || a2_it == atom_lookup.end()) continue;
                        int ord = bond_order_from_cif_fields(bond.value_order,
                                                             bond.aromatic_flag);
                        const bool arom = bond_is_aromatic_from_cif(bond.value_order,
                                                                    bond.aromatic_flag);
                        auto mm = std::minmax(a1_it->second, a2_it->second);
                        if (kekulize_ligand_sdf_enabled() && arom) {
                            // Prefer the CCD's own Kekule order; keep 4 only if
                            // value_order carries nothing usable (e.g. DELO).
                            const int kek = bond_order_kekule_from_cif(bond.value_order);
                            if (kek > 0) {
                                ord = kek;
                                aromatic_bonds.insert({mm.first, mm.second});
                            }
                        }
                        add_bond(a1_it->second, a2_it->second, ord, bonds);
                        cif_bonded.insert({mm.first, mm.second});
                    }
                }
            }
        }
    }

    // (3) Distance-based bridging across disconnected components.  This keeps
    // split ligands (e.g. APC + PC) together while still allowing a plain
    // HETATM-only structure to be reconstructed.
    UnionFind uf(ligand_atoms.size());
    for (const auto& [pair, order] : bonds) {
        (void)order;
        uf.unite(static_cast<int>(pair.first), static_cast<int>(pair.second));
    }

    const float max_bond_dist_sq = 2.0f * 2.0f;  // 2.0 Å cutoff
    bool bridged = true;
    while (bridged) {
        bridged = false;

        std::vector<int> roots(ligand_atoms.size());
        for (size_t i = 0; i < ligand_atoms.size(); ++i) {
            roots[i] = uf.find(static_cast<int>(i));
        }

        for (size_t i = 0; i < ligand_atoms.size(); ++i) {
            for (size_t j = i + 1; j < ligand_atoms.size(); ++j) {
                if (roots[i] == roots[j]) continue;

                float dx = ligand_atoms[i].x - ligand_atoms[j].x;
                float dy = ligand_atoms[i].y - ligand_atoms[j].y;
                float dz = ligand_atoms[i].z - ligand_atoms[j].z;
                float dist_sq = dx*dx + dy*dy + dz*dz;
                if (dist_sq < max_bond_dist_sq && dist_sq > 0.16f) {
                    if (add_bond(i, j, 1, bonds)) {
                        uf.unite(static_cast<int>(i), static_cast<int>(j));
                        bridged = true;
                    }
                }
            }
        }
    }

    // (4) Geometry-based bond-order inference for every bond whose order was not
    // fixed by the CCD.  CONECT records and the distance bridge above establish
    // connectivity only (order 1); without this pass a PDB receptor with no
    // companion .cif — or any bond absent from chem_comp_bond — keeps an all-single
    // skeleton and ProcessLigand mistypes the whole ligand as a saturated cage.
    {
        std::vector<std::vector<size_t>> adj(ligand_atoms.size());
        for (const auto& [pr, ord] : bonds) {
            (void)ord;
            adj[pr.first].push_back(pr.second);
            adj[pr.second].push_back(pr.first);
        }

        // A bond (a,b) lies in a ring iff a and b remain connected after the bond
        // itself is removed (i.e. the edge is not a bridge in the graph sense).
        auto bond_in_ring = [&](size_t a, size_t b) -> bool {
            std::vector<char> seen(ligand_atoms.size(), 0);
            std::vector<size_t> stack;
            stack.push_back(a);
            seen[a] = 1;
            while (!stack.empty()) {
                size_t cur = stack.back();
                stack.pop_back();
                for (size_t nb : adj[cur]) {
                    if ((cur == a && nb == b) || (cur == b && nb == a)) continue;
                    if (nb == b) return true;
                    if (seen[nb]) continue;
                    seen[nb] = 1;
                    stack.push_back(nb);
                }
            }
            return false;
        };

        auto elem_of = [](const PDBAtom& at) -> std::string {
            std::string e = at.element;
            if (e.empty()) {
                for (char c : at.name) {
                    if (std::isalpha(static_cast<unsigned char>(c))) {
                        e = std::string(1, c);
                        break;
                    }
                }
            }
            return upper_copy(trim_copy(e));
        };

        for (auto& [pr, ord] : bonds) {
            if (cif_bonded.count(pr)) continue;  // authoritative CCD order — leave it
            const auto& A = ligand_atoms[pr.first];
            const auto& B = ligand_atoms[pr.second];
            float dx = A.x - B.x, dy = A.y - B.y, dz = A.z - B.z;
            float dist = std::sqrt(dx * dx + dy * dy + dz * dz);
            bool ring = bond_in_ring(pr.first, pr.second);
            ord = bond_order_from_geometry(elem_of(A), elem_of(B), dist, ring);
        }
    }

    // Identify the largest connected component and keep only that ligand.
    std::map<int, std::vector<size_t>> components;
    for (size_t i = 0; i < ligand_atoms.size(); ++i) {
        components[uf.find(static_cast<int>(i))].push_back(i);
    }
    if (components.empty()) {
        std::cerr << "  [WARN] Could not build a ligand component for " << structure_path << "\n";
        return false;
    }

    int best_root = -1;
    size_t best_size = 0;
    size_t best_first_idx = std::numeric_limits<size_t>::max();
    for (const auto& [root, idxs] : components) {
        size_t first_idx = idxs.empty() ? std::numeric_limits<size_t>::max() : idxs.front();
        if (idxs.size() > best_size || (idxs.size() == best_size && first_idx < best_first_idx)) {
            best_root = root;
            best_size = idxs.size();
            best_first_idx = first_idx;
        }
    }
    if (best_root < 0 || best_size < 3) {
        std::cerr << "  [WARN] Ligand component too small in " << structure_path << "\n";
        return false;
    }

    auto selected_indices = components[best_root];
    std::sort(selected_indices.begin(), selected_indices.end());

    std::vector<int> old_to_new(ligand_atoms.size(), 0);
    for (size_t i = 0; i < selected_indices.size(); ++i) {
        old_to_new[selected_indices[i]] = static_cast<int>(i) + 1;
    }

    // ── Write SDF ─────────────────────────────────────────────────────────
    std::ofstream ofs(out_sdf);
    if (!ofs) return false;

    // Header
    const auto& best_atom = ligand_atoms[selected_indices.front()];

    // ── Fallback-chain log ──────────────────────────────────────────────────
    // If one or more blacklisted cofactors were skipped to reach this ligand,
    // make the decision auditable.  A wrong pick here is the difference between
    // a ~2 Å self-dock and a ~20 Å nonsense pose (cf. 1HNN: SAH vs SKF).
    if (!skipped_cofactor_order.empty()) {
        std::cerr << "  [LIGAND] " << structure_path << ": skipped blacklisted cofactor(s) ";
        for (size_t i = 0; i < skipped_cofactor_order.size(); ++i) {
            const std::string& nm = skipped_cofactor_order[i];
            std::cerr << (i ? ", " : "") << nm << "(" << skipped_cofactors[nm] << ")";
        }
        std::cerr << " → docking target = " << best_atom.resName
                  << "(" << selected_indices.size() << ")\n";
    }
    if (!skipped_glycan_order.empty()) {
        std::cerr << "  [LIGAND] " << structure_path << ": deprioritised glycosylation sugar(s) ";
        for (size_t i = 0; i < skipped_glycan_order.size(); ++i) {
            const std::string& nm = skipped_glycan_order[i];
            std::cerr << (i ? ", " : "") << nm << "(" << skipped_glycans[nm] << ")";
        }
        std::cerr << " → docking target = " << best_atom.resName
                  << "(" << selected_indices.size() << ")\n";
    }

    ofs << best_atom.resName << "\n";
    ofs << "  FlexAIDdS DatasetRunner\n";
    ofs << "  Extracted from structure HETATM/peptide records | FLEXAIDDS_LIGAND_EXTRACTOR_V5\n";

    // Counts line — write ACTUAL bond count so readers respect the block
    size_t selected_bond_count = 0;
    for (const auto& [pair, order] : bonds) {
        (void)order;
        if (old_to_new[pair.first] > 0 && old_to_new[pair.second] > 0) {
            selected_bond_count++;
        }
    }

    ofs << std::setw(3) << selected_indices.size()
        << std::setw(3) << selected_bond_count
        << "  0  0  0  0  0  0  0  0999 V2000\n";

    // Atom block
    for (size_t sel_idx : selected_indices) {
        const auto& atom = ligand_atoms[sel_idx];
        std::string elem = atom.element;
        if (elem.empty()) {
            for (char c : atom.name) {
                if (std::isalpha(static_cast<unsigned char>(c))) {
                    elem = std::string(1, std::toupper(static_cast<unsigned char>(c)));
                    break;
                }
            }
        }
        if (elem.empty()) elem = "C";

        // MDL V2000 atom symbols are CASE-SENSITIVE ("Cl", not "CL"); the PDB
        // element column (cols 77-78) that `atom.element` is read from is
        // UPPERCASE by PDB spec.  Copying the PDB casing verbatim emits "CL" /
        // "BR" into the atom block, which ProcessLigand's OpenBabel perception
        // cannot resolve: the atom is typed 39 (DUMMY) and named "*".  From
        // there vcfunction.cpp:1823 classifies "Du" as non-heavy, so the
        // halogen is dropped from contact scoring entirely -- silently: the
        // run exits 0 and validate_ligand_integrity.py reports one fewer heavy
        // atom while still returning ok.
        //
        // Measured on Astex-85 (2026-09-17): 14/85 targets carry CL or BR, and
        // the same 14 carry a Du atom in their elected pose.  One byte decides
        // it -- 1J3J 39->24, 2BSM 39->24, 1LPZ two atoms 39->24.
        elem[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(elem[0])));
        for (std::size_t ci = 1; ci < elem.size(); ++ci)
            elem[ci] = static_cast<char>(std::tolower(static_cast<unsigned char>(elem[ci])));

        ofs << std::fixed << std::setprecision(4)
            << std::setw(10) << atom.x
            << std::setw(10) << atom.y
            << std::setw(10) << atom.z
            << " " << std::setw(3) << std::left << elem << std::right
            << " 0  0  0  0  0  0  0  0  0  0  0  0\n";
    }

    // Bond block.  Under FLEXAIDDS_KEKULIZE_LIGAND_SDF the CCD-aromatic bonds
    // carry their Kekule order here (1/2) instead of MDL 4, and their 1-based
    // indices in THIS block are collected for the SD tag below.
    std::vector<int> aromatic_bond_indices;
    int emitted_bond = 0;
    for (const auto& [pair, order] : bonds) {
        int a = old_to_new[pair.first];
        int b = old_to_new[pair.second];
        if (a <= 0 || b <= 0) continue;
        ++emitted_bond;
        if (aromatic_bonds.count(pair)) aromatic_bond_indices.push_back(emitted_bond);
        ofs << std::setw(3) << a
            << std::setw(3) << b
            << std::setw(3) << order
            << "  0  0  0  0\n";
    }

    ofs << "M  END\n";

    // ── AROMATIC BOND TAG ────────────────────────────────────────────────────
    // SD data field, emitted only when there is something to record. RDKit
    // ignores unknown SD tags, so the mol block stays sanitizable; SdfReader
    // reads this back to set is_aromatic exactly as MDL order 4 used to, which
    // keeps C.ar/N.ar typing -- and therefore CF -- unchanged by construction.
    // Absent tag (every pre-existing cache) => SdfReader's legacy type-4 path.
    if (!aromatic_bond_indices.empty()) {
        ofs << "> <FLEXAIDDS_AROMATIC_BONDS>\n";
        for (size_t i = 0; i < aromatic_bond_indices.size(); ++i) {
            ofs << aromatic_bond_indices[i]
                << (i + 1 < aromatic_bond_indices.size() ? " " : "\n");
        }
        ofs << "\n";
    }

    ofs << "$$$$\n";
    ofs.close();

    return true;
}

// =============================================================================
// Strip the cognate ligand from the receptor (self-docking site preparation)
// =============================================================================

std::string DatasetRunner::write_receptor_without_ligand(
        const std::string& receptor_path,
        const std::string& ligand_sdf,
        const std::string& out_receptor,
        float tol) {
    // Read ligand heavy-atom coordinates from the extracted SDF.
    std::vector<std::array<float,3>> lig_xyz;
    std::string ligand_res_name;
    bool peptide_ligand = false;
    {
        std::ifstream sdf(ligand_sdf);
        if (!sdf) return receptor_path;
        std::string line;
        if (std::getline(sdf, line)) {
            ligand_res_name = upper_copy(trim_copy(line));
            peptide_ligand = !ligand_res_name.empty() &&
                             ligand_res_name.size() <= 3 &&
                             standard_polymer_residue_code(ligand_res_name);
            if (ligand_res_name.empty() ||
                ligand_res_name.size() > 3 ||
                peptide_ligand) {
                ligand_res_name.clear();
            }
        }
        int atom_block = 0;
        while (std::getline(sdf, line)) {
            if (line.size() > 39) {
                float x = 0, y = 0, z = 0; char elem[4] = {};
                int n = sscanf(line.c_str(), " %f %f %f %3s", &x, &y, &z, elem);
                if (n == 4 && elem[0] != '\0' && std::isalpha((unsigned char)elem[0])
                           && elem[0] != 'M' && elem[0] != 'A') {
                    lig_xyz.push_back({x, y, z});
                    atom_block++;
                }
            }
            if (atom_block > 0 && line.find("M  END") != std::string::npos) break;
        }
    }
    if (lig_xyz.empty()) return receptor_path;  // nothing to strip → dock as-is

    std::set<std::pair<char, int>> peptide_residues_to_strip;
    if (peptide_ligand) {
        std::vector<PDBAtom> peptide = collect_peptide_ligand_atoms(receptor_path);
        if (!peptide.empty()) {
            const std::string pep_chain = peptide.front().chainID;
            const char chain_id = pep_chain.empty() ? ' ' : pep_chain.front();
            for (const auto& atom : peptide) {
                if (!atom.chainID.empty() && atom.chainID.front() == chain_id)
                    peptide_residues_to_strip.emplace(chain_id, atom.resSeq);
            }
            if (!peptide_residues_to_strip.empty()) {
                std::cerr << "  [RECEPTOR] peptide fallback strips chain "
                          << chain_id << " (" << peptide_residues_to_strip.size()
                          << " residues) in " << out_receptor << "\n";
            }
        }
    }

    std::ifstream rec(receptor_path);
    if (!rec) return receptor_path;
    std::ofstream out(out_receptor);
    if (!out) return receptor_path;

    // ── Bulk-cofactor strip set ──────────────────────────────────────────────
    // modify_pdb() (top.cpp) removes only waters and, by proximity, the cognate
    // ligand — every other HETATM (a second NAD, a non-cognate SAH, FAD, ATP,
    // crystallographic buffers …) survives into the apo receptor and pollutes
    // the CF: those atoms add spurious complementarity/clash terms and skew the
    // Boltzmann partition that the Shannon entropy is computed over.  Strip them.
    //
    // CRITICAL ASYMMETRY: catalytic metals and metalloporphyrins are part of the
    // receptor's binding machinery in metalloenzymes (e.g. carbonic-anhydrase
    // Zn, cytochrome heme Fe) — the ligand coordinates TO them.  They must be
    // RETAINED.  We therefore strip only bulk organic / nucleotide / buffer
    // cofactors and explicitly never touch the catalytic-metal keep set below.
    static const std::set<std::string> strip_cofactors = {
        // Nicotinamide / flavin / SAM / PLP / nucleotide / CoA / TPP cofactors
        "NAD","NAP","NDP","NCD","NAI","NHD","NDE",
        "FAD","FMN","FNS","FMD",
        "SAH","SAM","SEH","ADM",
        "PLP","PMP","PLR","LLP","PXP",
        "ATP","ADP","AMP","APS","GTP","GDP","GMP",
        "UTP","UDP","UMP","CTP","CDP","CMP",
        "IMP","IDP","ITP","TTP","TDP","TMP",
        "COA","ACO","BCO","TPP","BTN","B12",
        "GSH","GSD","FES","SF4","F3S","F4S","MGD","MTE",
        // Buffer / cryo / crystallographic agents
        "SO4","PO4","NO3","ACT","GOL","EDO","PEG","DMS","MPD",
        "BME","EPE","MES","TRS","CIT","IMD","FMT","NH4",
        "BOG","PGE","1PE","P6G","BU3","PDO","EGL","PG4","PE8","MLI",
        "DTT","AZI","SCN","NO2","OXL","IPA","EOH","MOH","ETA",
        // Detergents / surfactants (kept in sync with cofactor_blacklist()).
        "DPC","LDA","LMT","SDS","BNG","HTG","OCT","DAO",
        "C8E","F09","PX4","9PE","HEZ","12P","15P",
    };
    // Catalytic metals / metalloporphyrins — NEVER stripped (binding-site atoms).
    static const std::set<std::string> keep_catalytic = {
        "ZN","FE","FE2","MG","MN","CU","CO","NI","CA","NA","K","CD","MO",
        "HEM","HEC","HEA","HEB","HAS","DHE","HDD","SRM","VER",
    };

    auto trim3 = [](const std::string& s) {
        size_t a = s.find_first_not_of(' ');
        if (a == std::string::npos) return std::string();
        size_t b = s.find_last_not_of(' ');
        return s.substr(a, b - a + 1);
    };

    const float tol_sq = tol * tol;
    int dropped = 0;
    int dropped_cofactor = 0;
    std::string line;
    while (std::getline(rec, line)) {
        const bool coordinate_record =
            line.size() >= 54 &&
            (line.compare(0, 6, "HETATM") == 0 ||
             line.compare(0, 6, "ATOM  ") == 0);
        if (coordinate_record) {
            // resName occupies PDB columns 18-20 (0-indexed 17..19).
            std::string resName = trim3(line.substr(17, 3));

            if (!peptide_residues_to_strip.empty()) {
                char chain_id = (line.size() > 21) ? line[21] : ' ';
                int resseq = 0;
                try {
                    resseq = std::stoi(line.substr(22, 4));
                } catch (...) {
                    resseq = 0;
                }
                if (peptide_residues_to_strip.count({chain_id, resseq})) {
                    dropped++;
                    continue;
                }
            }

            // Pass 2 (HETATM strip): drop ALL non-water HETATM except
            // catalytic metals/heme.  The explicit strip_cofactors list is
            // retained for ATOM records (OpenBabel-rewritten cofactors) but
            // for actual HETATM records we no longer require the residue to
            // be on the list — unknown HETATMs (lipids, substrates, buffer
            // species not yet catalogued) were leaking through and creating
            // spurious VCT false minima (e.g. 1HNN HEM-site).
            const bool is_hetatm_record = (line.compare(0, 6, "HETATM") == 0);
            if (is_hetatm_record) {
                if (keep_catalytic.count(resName)) { /* retain */ }
                else if (resName == "HOH" || resName == "WAT") { /* retain waters */ }
                else { dropped_cofactor++; continue; }
            } else if (strip_cofactors.count(resName) && !keep_catalytic.count(resName)) {
                dropped_cofactor++;
                continue;
            }
            if (!ligand_res_name.empty() && resName == ligand_res_name) {
                dropped++;
                continue;
            }

            float x = 0, y = 0, z = 0;
            try {
                x = std::stof(line.substr(30, 8));
                y = std::stof(line.substr(38, 8));
                z = std::stof(line.substr(46, 8));
            } catch (...) { out << line << "\n"; continue; }
            bool is_ligand = false;
            for (const auto& l : lig_xyz) {
                const float dx = x - l[0], dy = y - l[1], dz = z - l[2];
                if (dx*dx + dy*dy + dz*dz <= tol_sq) { is_ligand = true; break; }
            }
            if (is_ligand) { dropped++; continue; }  // drop the cognate ligand atom
        }
        out << line << "\n";
    }
    out.close();
    rec.close();

    if (dropped == 0 && dropped_cofactor == 0) {
        std::cerr << "  [RECEPTOR] " << out_receptor
                  << " — no ligand/cofactor coordinate records matched (docking against original)\n";
        return receptor_path;
    }
    std::cerr << "  [RECEPTOR] stripped " << dropped
              << " cognate-ligand + " << dropped_cofactor
              << " bulk-cofactor coordinate records (catalytic metals/heme retained) → "
              << out_receptor << "\n";
    return out_receptor;
}

// =============================================================================
// Prepare a single PDB entry
// =============================================================================

DatasetEntry DatasetRunner::prepare_pdb_entry(const std::string& pdb_id,
                                               const std::string& dataset_name,
                                               float affinity,
                                               float dH, float dS) {
    std::string upper_id = pdb_id;
    std::transform(upper_id.begin(), upper_id.end(), upper_id.begin(),
                   [](unsigned char c) { return std::toupper(c); });

    // REFUSE non-dockable codes before touching the network or the cache.
    // Emitting an empty result here would be indistinguishable from a docking
    // failure and would silently enter the denominator of any success rate.
    {
        std::string why;
        if (is_non_dockable(upper_id, &why)) {
            std::cerr << "  [REFUSED] " << upper_id << " is registered NON-DOCKABLE in dataset '"
                      << dataset_name << "': " << why << "\n"
                      << "            No entry is produced. Remove it from the dataset "
                         "definition or dock it as a protein-protein / peptide case.\n";
            DatasetEntry refused;
            refused.pdb_id = upper_id;
            refused.source = dataset_name;
            return refused;  // receptor_path empty -> caller must skip
        }
    }

    std::string entry_dir = cache_dir_ + "/" + dataset_name + "/" + upper_id;
    ensure_dir(entry_dir);

    std::string receptor_path;
    std::string ligand_path = entry_dir + "/" + upper_id + "_ligand.sdf";

    DatasetEntry entry;
    entry.pdb_id = upper_id;
    entry.source = dataset_name;
    entry.experimental_affinity = affinity;
    entry.experimental_dH  = dH;
    entry.experimental_TdS = dS;
    entry.conc_M = 1.0; // P3 default; override from dataset yaml later

    // Download structure, preferring mmCIF over legacy PDB.
    if (download_structure(upper_id, entry_dir, receptor_path)) {
        entry.receptor_path = receptor_path;
    } else {
        std::cerr << "  [WARN] Failed to download structure: " << upper_id << "\n";
        return entry;
    }

    // Best-effort: also ensure companion CIF is present for ligand identity and
    // bond-order extraction.  download_structure() prefers PDB for receptor
    // coordinate parsing, but converted PDB caches can demote ligands/cofactors
    // from HETATM to ATOM.  mmCIF keeps the authoritative HETATM identity.
    std::string ligand_source_path = receptor_path;
    {
        std::string lrp = receptor_path;
        std::transform(lrp.begin(), lrp.end(), lrp.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        if (lrp.size() >= 4 && lrp.rfind(".pdb") == lrp.size() - 4) {
            std::string companion_cif = receptor_path.substr(0, receptor_path.size() - 4) + ".cif";
            if (flexaids::fs_safe::file_size_or(companion_cif) <= 100) {
                download_cif(upper_id, companion_cif);  // best-effort, ignore failure
            }
            if (valid_cached_cif_file(companion_cif)) {
                ligand_source_path = companion_cif;
            }
        }
    }

    // Extract ligand.  Regenerate stale caches whenever the extractor version
    // changes or the source structure is newer than the cached SDF.
    //
    // ── CACHE IMMUTABILITY GUARD (FLEXAIDDS_CACHE_READONLY) ──────────────────
    // extract_ligand() writes to `ligand_path`, which IS the cache path, so a
    // failed freshness check silently OVERWRITES the cached ligand in the
    // engine's own bond convention.  MEASURED CONSEQUENCE: an externally
    // repaired cache (cache_ccd, rebuilt from the PDB Chemical Component
    // Dictionary with KEKULIZED aromatic rings so RDKit/PoseBusters can
    // sanitize it) was destroyed on first contact: measured 84/85 sanitizing
    // and a kekulized bond block (1K3U: 15 single, 7 double, 0 aromatic) at
    // 16:51Z, then 78/85 and order-4 aromatics (9/3/10) with every one of the
    // 85 files rewritten at 16:53:37-38Z by a single invocation.
    //
    // WHICH of the two sufficient triggers fired is UNDETERMINED and cannot now
    // be established: ligand_sdf_is_current() returns false if EITHER the
    // FLEXAIDDS_LIGAND_EXTRACTOR_V5 stamp is absent from the first 4 lines OR a
    // source .cif/.pdb is newer than the SDF, and no pre-damage copy of the
    // repaired ligands survives anywhere on disk to test either one.  (Reading
    // the stamp off the post-rewrite file proves nothing — it is the engine's
    // own output.)  This guard is deliberately agnostic: it blocks the
    // overwrite whichever gate fails.  The rewrite also resets the mtimes, so
    // afterwards the freshness gate reads "current" and the destruction is
    // invisible to a post-hoc check — content fingerprinting is the only
    // reliable detector.
    //
    // With FLEXAIDDS_CACHE_READONLY=1 an existing, non-empty cached ligand is
    // used AS-IS and never rewritten; the skip is announced so a stale cache
    // can never be mistaken for a fresh one.  Default (unset) reproduces the
    // previous behaviour exactly.
    const char* ro_env = std::getenv("FLEXAIDDS_CACHE_READONLY");
    const bool cache_readonly =
        (ro_env && *ro_env && std::string(ro_env) != "0");
    std::error_code lig_ec;
    const bool cached_ligand_usable =
        fs::exists(ligand_path, lig_ec) && !lig_ec &&
        fs::file_size(ligand_path, lig_ec) > 0 && !lig_ec;

    if (cache_readonly && cached_ligand_usable) {
        if (!ligand_sdf_is_current(ligand_path, ligand_source_path)) {
            std::cerr << "  [CACHE-RO] " << upper_id
                      << ": freshness check FAILED but FLEXAIDDS_CACHE_READONLY=1"
                      << " — using the cached ligand as-is, NOT re-extracting: "
                      << ligand_path << "\n";
        }
        entry.ligand_path = ligand_path;
    } else if (!ligand_sdf_is_current(ligand_path, ligand_source_path)) {
        if (cache_readonly) {
            std::cerr << "  [CACHE-RO] " << upper_id
                      << ": no usable cached ligand, extracting despite"
                      << " FLEXAIDDS_CACHE_READONLY=1 (cache was incomplete)\n";
        }
        if (extract_ligand(ligand_source_path, ligand_path)) {
            entry.ligand_path = ligand_path;
        } else {
            std::cerr << "  [WARN] Failed to extract ligand from: " << upper_id << "\n";
        }
    } else {
        entry.ligand_path = ligand_path;
    }

    // Self-docking site prep: dock against a receptor with the cognate ligand
    // removed. The downloaded PDB still carries the crystal ligand as HETATM;
    // without this the docked pose overlaps the embedded copy and the native
    // site is rejected as a clash (see write_receptor_without_ligand).
    if (!entry.ligand_path.empty()) {
        std::string apo_receptor = entry_dir + "/" + upper_id + "_apo.pdb";
        // Unstattable apo file OR unstattable source => refresh. Stays a
        // mutable bool: the clash check below re-arms it.
        bool need_refresh = flexaids::fs_safe::out_of_date(
            apo_receptor, {receptor_path, entry.ligand_path});

        if (!need_refresh) {
            std::vector<std::array<double,3>> lig_xyz;
            if (read_sdf_xyz(entry.ligand_path, lig_xyz) &&
                !lig_xyz.empty() &&
                pdb_contains_any_coords_close_to(apo_receptor, lig_xyz, 1.3f)) {
                need_refresh = true;
                std::cerr << "  [RECEPTOR] " << upper_id
                          << ": cached apo receptor still overlaps the cognate ligand; regenerating\n";
            }
        }

        if (need_refresh) {
            std::string cleaned = write_receptor_without_ligand(
                receptor_path, entry.ligand_path, apo_receptor);
            entry.receptor_path = cleaned;
        } else {
            entry.receptor_path = apo_receptor;
        }
    }

    return entry;
}

// =============================================================================
// Astex Diverse 85 PDB codes (Hartshorn et al. 2007 JCIM)
// =============================================================================

std::vector<std::string> DatasetRunner::astex_diverse_codes() {
    // GENERATED list: see LIB/generated/dataset_codes.inc and
    // scripts/gen_dataset_codes.py. Throws if no generated list is declared for
    // this slug -- an engine that cannot name the declaration it executes must
    // not execute a list at all.
    return flexaids::generated::dataset_codes("astex_diverse");
}

std::vector<DatasetEntry> DatasetRunner::fetch_astex() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing Astex Diverse 85 dataset\n";
    auto codes = astex_diverse_codes();
    std::vector<DatasetEntry> entries;
    entries.reserve(codes.size());

    // Fallback oracle site directory (ProtocolConfig / FLEXAIDDS_ORACLE_SITE_DIR)
    const char* oracle_site_dir_env =
        protocol_cfg_.oracle_site_dir.empty() ? nullptr
                                             : protocol_cfg_.oracle_site_dir.c_str();

    // ── Single-case selection, 2026-11-21 ───────────────────────────────────
    // --only-codes is applied by benchmark_datasets.cpp AFTER prepare()
    // returns, so it trims what gets DOCKED but not what gets PREPARED: a
    // one-target run still strips 85 receptors, perceives 85 ligands, resolves
    // 85 sites and writes 85 grid caches. That is minutes of work and, worse,
    // it leaves per-target scratch for targets the caller never asked for --
    // which is how a rescore hook fired against the wrong target's grid and
    // produced a CF that read like a real scoring disagreement.
    //
    // Filtering here, at the one loop that does the expensive work, makes a
    // single case actually single. Comma/space separated, case-insensitive.
    // Empty or unset preserves the historical behaviour exactly.
    std::set<std::string> only_prep;
    if (const char* oc = std::getenv("FLEXAIDDS_ONLY_CODES")) {
        only_prep = parse_only_codes(oc);
        if (!only_prep.empty()) {
            std::cout << "  FLEXAIDDS_ONLY_CODES: preparing " << only_prep.size()
                      << " of " << codes.size() << " codes\n";
        }
    }

    int oracle_count = 0;
    int skipped_by_only = 0;
    for (const auto& pdb : codes) {
        if (!only_prep.empty()) {
            std::string up = pdb;
            for (auto& ch : up) ch = static_cast<char>(std::toupper(
                static_cast<unsigned char>(ch)));
            if (!only_prep.count(up)) { ++skipped_by_only; continue; }
        }
        auto entry = prepare_pdb_entry(pdb, "astex_diverse");
        entry.conc_M = 1.0; // P3 explicit

        // Locate oracle binding site PDB for LOCCLF mode.
        // Primary: adjacent to the receptor in the cache entry directory.
        // Fallback: FLEXAIDDS_ORACLE_SITE_DIR/<PDB>/<PDB>_binding_site.pdb.
        if (!entry.receptor_path.empty()) {
            std::string upper_pdb = entry.pdb_id;
            fs::path entry_dir = fs::path(entry.receptor_path).parent_path();
            fs::path site_candidate = entry_dir / (upper_pdb + "_binding_site.pdb");
            if (fs::exists(site_candidate)) {
                entry.binding_site_path = site_candidate.string();
                ++oracle_count;
            } else if (oracle_site_dir_env) {
                // Two accepted layouts. Nested first (the historical one), then
                // flat. A site directory holding <PDB>_binding_site.pdb at its
                // root used to resolve NOTHING and abort with "0 oracle binding
                // sites. Set FLEXAIDDS_ORACLE_SITE_DIR" -- advice the caller had
                // already followed, which is the worst kind of error message.
                const fs::path nested = fs::path(oracle_site_dir_env)
                                      / upper_pdb / (upper_pdb + "_binding_site.pdb");
                const fs::path flat   = fs::path(oracle_site_dir_env)
                                      / (upper_pdb + "_binding_site.pdb");
                if (fs::exists(nested)) {
                    entry.binding_site_path = nested.string();
                    ++oracle_count;
                } else if (fs::exists(flat)) {
                    entry.binding_site_path = flat.string();
                    ++oracle_count;
                }
            }
            if (!entry.binding_site_path.empty() && !entry.ligand_path.empty()) {
                std::array<double,3> lig_c{}, site_c{};
                if (sdf_centroid(entry.ligand_path, lig_c) &&
                    pdb_centroid(entry.binding_site_path, site_c)) {
                    const double delta = dist3(lig_c, site_c);
                    if (delta > 8.0) {
                        fs::path repaired = entry_dir / (upper_pdb + "_ligand_centered_site.pdb");
                        if (write_ligand_centered_site(entry.receptor_path,
                                                       entry.ligand_path,
                                                       repaired.string())) {
                            std::cerr << "  [ORACLE-SITE] " << upper_pdb
                                      << ": site centroid " << std::fixed << std::setprecision(2)
                                      << delta << " A from ligand; using ligand-centered site "
                                      << repaired << "\n";
                            entry.binding_site_path = repaired.string();
                        } else {
                            std::cerr << "  [WARN] " << upper_pdb
                                      << ": oracle site centroid is " << std::fixed
                                      << std::setprecision(2) << delta
                                      << " A from ligand and repair failed; keeping original site\n";
                        }
                    }
                }
            }
        }

        entries.push_back(std::move(entry));
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " / " << codes.size()
              << " entries (" << oracle_count << " with oracle binding site)";
    if (skipped_by_only > 0)
        std::cout << " [" << skipped_by_only << " skipped by FLEXAIDDS_ONLY_CODES]";
    std::cout << "\n";

    // ── Fix 1: hard abort on a 0-oracle Astex run ─────────────────────────
    // v35–v39 all silently ran with 0 oracle binding sites because
    // FLEXAIDDS_ORACLE_SITE_DIR was unset; DatasetRunner then pose-blinded
    // every target, producing <5% success that was misread as a code/matrix
    // regression. A 0-oracle Astex run is never intentional, so fail loudly.
    if (oracle_count == 0) {
        // Name the paths that were tried. "Set FLEXAIDDS_ORACLE_SITE_DIR" is
        // useless to a caller who set it and pointed it at a directory whose
        // files are named by a different convention -- the failure is then
        // indistinguishable from not having set it at all.
        fprintf(stderr, "[FATAL] Astex benchmark launched with 0 oracle binding sites "
                        "(%zu entries prepared). Aborting.\n", entries.size());
        // Probe a code that was actually PREPARED, not codes.front(). With
        // FLEXAIDDS_ONLY_CODES set, codes still holds the whole roster, so
        // the front entry is usually a target the caller never asked for --
        // and the operator then goes hunting for a site file that was never
        // supposed to exist. Fall back to the roster only when nothing was
        // prepared at all.
        if (!entries.empty() || !codes.empty()) {
            const std::string probe =
                entries.empty() ? codes.front() : entries.front().pdb_id;
            fprintf(stderr, "  looked for, e.g. for %s:\n", probe.c_str());
            fprintf(stderr, "    1. <cache entry dir>/%s_binding_site.pdb   (primary)\n",
                    probe.c_str());
            if (oracle_site_dir_env) {
                fprintf(stderr, "    2. %s/%s/%s_binding_site.pdb   (nested fallback)\n",
                        oracle_site_dir_env, probe.c_str(), probe.c_str());
                fprintf(stderr, "    3. %s/%s_binding_site.pdb      (flat fallback)\n",
                        oracle_site_dir_env, probe.c_str());
            } else {
                fprintf(stderr, "    2./3. skipped: FLEXAIDDS_ORACLE_SITE_DIR is unset\n");
            }
            fprintf(stderr, "  note: the suffix is _binding_site.pdb. A directory of\n"
                            "  _cleft.site.pdb or _cleft.pdb files will not match, and a\n"
                            "  site file that only yields a centroid enumerates 0 poses.\n");
        }
        exit(1);
    }

    return entries;
}

// =============================================================================
// Astex Non-Native (Verdonk et al. 2008 JCIM) — 65 targets, 1112 structures
// =============================================================================

std::vector<AstexNonNativeTarget> astex_nonnative_targets() {
    // 65 protein families with native and alternative (non-native) conformers
    // for cross-docking benchmarks.  The native PDB is the holo crystal
    // structure; alternatives are other crystallographic structures of the same
    // protein.  Based on Verdonk et al. (2008) J. Chem. Inf. Model. 48,
    // 2214-2225 (original: 65 families, 1112 structures).  This table has been
    // expanded with post-2008 crystal structures and currently covers 65/65
    // families with ~1900 unique PDB structures / ~2200 cross-docking pairs.
    return {
        {"ACE",   "1G9V",  {"1EVE", "1GQR", "1QTI", "2ACE", "1DX6", "1F8U", "1GPK", "1HBJ", "1J07", "1JJB", "1MAA", "1MAH", "1OCE", "1VOT", "1W4L", "1W6R", "1W75", "1W76", "2C4H", "2C58", "2CEK", "2CKM", "2CMF", "2GYU"}},
        {"ADA",   "1NDV",  {"1ADD", "1KRM", "1NDW", "1O5R", "1QXL", "2E1W"}},
        {"ADA17", "1BKC",  {"1B8Y", "2FV5", "2FV9", "2DDF"}},
        {"ALR2",  "1T40",  {"1ADS", "1EF3", "1IEI", "1EL3", "1MAR", "1PWL", "1PWM", "1T41", "1US0", "1Z3N", "1Z89", "2ACQ", "2ACR", "2ACS", "2ACU", "2DUX", "2DUZ", "2FZ8", "2FZD", "2HV5", "2HVN", "2I16", "2I17", "2IKG", "2IKH", "2IKI", "2IKJ", "2INE", "2INZ", "2IPW", "2IQ1", "2IQD", "2IS7", "2ISF", "2NVC", "2NVD", "2PD5", "2PDC", "2PDD", "2PDG", "2PDJ", "2PDK", "2PDM", "2PDP", "2PDQ", "2PDU", "3BAJ"}},
        {"ACHE",  "1HQ2",  {"1ACJ", "1ACL", "1AMN", "1AX9", "1B41", "1CFJ", "1DX6", "1E3Q", "1E66", "1EA5", "1EVE", "1F8U", "1GPN", "1GQR", "1GQS", "1H22", "1H23", "1HBJ", "1J07", "1JJB", "1MAA", "1MAH", "1N5M", "1N5R", "1OCE", "1ODC", "1QTI", "1VOT", "1W4L", "1W6R", "1W75", "1W76", "1ZGB", "2ACE", "2C4H", "2C58", "2CEK", "2CKM", "2CMF", "2GYU"}},
        {"AR",    "1T9B",  {"1E3G", "1GS4", "1I37", "1I38", "1R4I", "1T5Z", "1T63", "1T65", "1XJ7", "1XOW", "1XQ3", "1Z95", "2AM9", "2AMA", "2AMB", "2AX6", "2AX7", "2AX8", "2AX9", "2AXA", "2HVC", "2IHQ", "2NW4", "2OZ7", "2PIO", "2PIQ", "2PIR", "2PIT", "2PIU", "2PIV", "2PKL", "2PNU", "2Q7I", "2Q7J", "2Q7K", "2Q7L"}},
        {"BACE1", "1W51",  {"1FKN", "1M4H", "1SGZ", "1TQF", "1XN2", "1XN3", "1XS7", "1YM2", "1YM4", "2B8L", "2B8V", "2F3E", "2F3F", "2G94", "2HM1", "2IRZ", "2IS0", "2OF0", "2OHL", "2OHM", "2OHP", "2OHQ", "2OHR", "2OHS", "2OHT", "2OHU", "2P4J", "2P83", "2PH6", "2PH8", "2QK5", "2QMD", "2QMF", "2QMG"}},
        {"CA2",   "1V4S",  {"1A42", "1AM6", "1BCD", "1BN1", "1BN3", "1BN4", "1BNM", "1BNN", "1BNQ", "1BNT", "1BNU", "1BNV", "1BNW", "1CAY", "1CIL", "1CIM", "1CIN", "1CNI", "1CNW", "1CNX", "1CNY", "1CRA", "1CVA", "1CVB", "1CVD", "1CVF", "1CVH", "1EOU", "1FQL", "1FQM", "1FQN", "1FQR", "1G0E", "1G0F", "1G1D", "1G45", "1G46", "1G48", "1G4J", "1G4O", "1G52", "1G53", "1G54", "1I8Z", "1I90", "1I91", "1IF4", "1IF5", "1IF6", "1IF7", "1IF8", "1IF9", "1IFI", "1KEQ", "1KWQ", "1KWR", "1LG5", "1LG6", "1LGD", "1MOO", "1MUA", "1OKL", "1OKM", "1OKN", "1RJ5", "1RJ6", "1RZA", "1RZB", "1RZC", "1RZD", "1RZE", "1T9N", "1TB0", "1TBT", "1TE3", "1TEQ", "1TG3", "1TG9", "1TH9", "1TTM", "1TU6", "1XEG", "1XEV", "1Z97", "1Z9Y", "1ZE8", "1ZFP", "1ZFQ", "1ZJR", "2ABE", "2CA2", "2CBA", "2CBB", "2CBD", "2CBS", "2EU2", "2EU3", "2EZ7", "2F14", "2FMG", "2FMZ", "2FN0", "2FNK", "2FNM", "2FOV", "2G63", "2H15", "2HD6", "2HKK", "2HNC", "2HL4", "2ILI", "2NMX", "2NNG", "2NNS", "2NXR", "2NXS", "2NXT", "2OSF", "2POU", "2POV", "2Q1B", "2Q1Q", "2Q38", "2QO8", "2QOA"}},
        {"CDK2",  "1KE5",  {"1AQ1", "1B38", "1B39", "1BUH", "1CKP", "1DI8", "1DM2", "1E1V", "1E1X", "1E9H", "1F5Q", "1FIN", "1FQ1", "1FVT", "1FVV", "1G5S", "1GIH", "1GII", "1GIJ", "1GZ8", "1H00", "1H01", "1H07", "1H08", "1H0V", "1H0W", "1H1P", "1H1Q", "1H1R", "1H1S", "1HCK", "1HCL", "1JIN", "1JST", "1JSV", "1JVP", "1KE6", "1KE7", "1KE8", "1KE9", "1OGU", "1OIQ", "1OIR", "1OIT", "1OIU", "1OIY", "1OL1", "1OL2", "1P2A", "1P5E", "1PF8", "1PKD", "1PW2", "1PXI", "1PXJ", "1PXK", "1PXL", "1PXM", "1PXN", "1PXO", "1PXP", "1PYE", "1R78", "1URW", "1V0B", "1V0O", "1V0P", "1VYW", "1VYZ", "1W0X", "1W98", "2A0C", "2A4L", "2B52", "2B53", "2B54", "2B55", "2BHE", "2BKZ", "2BPM", "2BTR", "2BTS", "2C4G", "2C5N", "2C5O", "2C5P", "2C5V", "2C5X", "2C5Y", "2C6I", "2C6K", "2C6L", "2C6M", "2C6O", "2C6T", "2CLX", "2DS1", "2DUV", "2EXM", "2FVD", "2G9X", "2HIC", "2I40"}},
        {"CHK1",  "1NVQ",  {"1NVR", "1NVS", "1ZLT", "1ZYS", "2AYP", "2BRB", "2BRC", "2BR1", "2C3J", "2C3K", "2C3L", "2CGU", "2CGV", "2CGW", "2CGX", "2E9N", "2E9O", "2E9P", "2E9U", "2GDO", "2HOG"}},
        {"COMT",  "1H1D",  {"1JR4"}},
        {"COX1",  "1Q4G",  {"1CQE", "1DIY", "1EBV", "1EQG", "1EQH", "1FE2", "1HT5", "1HT8", "1HTB", "1IGX", "1IGZ", "1PGE", "1PGF", "1PGG", "1PMN", "1PRH", "1Q4G", "2OYE", "2OYU", "3PGH"}},
        {"COX2",  "1PXX",  {"1CVU", "1CX2", "1DDX", "1V0X", "3LN1", "3NTB", "3NTG", "3OLU", "3PGH", "3QMO", "4COX", "5COX", "6COX"}},
        {"DHFR",  "1S3V",  {"1BOZ", "1DHF", "1DRE", "1DRF", "1DRH", "1HFP", "1HFQ", "1HFR", "1KMV", "1MVS", "1MVT", "1OHJ", "1OHK", "1PD8", "1PD9", "1RA2", "1RA3", "1RA9", "1RB2", "1RC4", "1RG7", "1RH3", "1RX2", "1RX3", "1RX4", "1RX5", "1RX6", "1RX7", "1RX9", "1S3U", "1S3W", "2C2S", "2C2T"}},
        {"EGFR",  "1M17",  {"1XKK", "2GS2", "2GS7", "2ITN", "2ITO", "2ITP", "2ITQ", "2ITT", "2ITU", "2ITV", "2ITW", "2ITX", "2ITY", "2ITZ", "2J5E", "2J5F", "2J6M", "2JIT", "2JIU", "2JIV", "2RGP"}},
        {"ER",    "1SJ0",  {"1A52", "1ERE", "1ERR", "1G50", "1GWQ", "1GWR", "1L2I", "1NDE", "1PCG", "1QKT", "1QKU", "1R5K", "1SJ0", "1UOM", "1X7E", "1X7R", "1XP1", "1XP6", "1XP9", "1XPC", "1XQC", "1YIM", "1YIN", "1ZKY", "2AYR", "2B1V", "2B1Z", "2BJ4", "2FAI", "2G44", "2G5O", "2I0G", "2I0J", "2IOG", "2IOK", "2J7X", "2JFA", "2NV7", "2OUZ", "2P15", "2POG", "2Q6J", "2Q70", "2QA8", "2QAB", "2QGT", "2QGW", "2QH6", "2QR9", "2QSE", "2R6W", "2R6Y", "3ERD", "3ERT"}},
        {"FGFR1", "1AGW",  {"1FGI"}},
        {"FXA",   "1MQ6",  {"1EZQ", "1F0R", "1F0S", "1FAX", "1FJS", "1G2L", "1G2M", "1G32", "1IQE", "1IQF", "1IQG", "1IQH", "1IQI", "1IQJ", "1IQK", "1IQL", "1IQM", "1IQN", "1KSN", "1KYE", "1LPG", "1LPK", "1LPZ", "1LQD", "1MQ5", "1MQ6", "1NFU", "1NFW", "1NFX", "1NFY", "1V3X", "1WAY", "1WU1", "1Z6E", "2BMG", "2BQ7", "2BQW", "2CJI", "2EI6", "2EI7", "2EI8", "2G00", "2GD4", "2H9E", "2J2U", "2J34", "2J38", "2J4I", "2J94", "2J95", "2JKH", "2P16", "2P3F", "2P3T", "2P93", "2P94", "2P95", "2PHB", "2PR3", "2Q1J"}},
        {"GAR",   "1UML",  {"1JQ8", "1JQK", "1JQL", "2GAR"}},
        {"GR",    "1M2Z",  {"1NHZ", "1P93"}},
        {"HIVPR", "1HQ2",  {"1A30", "1A94", "1AID", "1B6J", "1B6K", "1B6L", "1B6M", "1B6N", "1B6P", "1BV7", "1BV9", "1BWA", "1BWB", "1D4H", "1D4I", "1D4J", "1D4K", "1D4L", "1D4S", "1D4Y", "1DIF", "1DW6", "1EBW", "1EBY", "1EC0", "1EC1", "1EC2", "1EC3", "1G35", "1G2K", "1HBV", "1HEF", "1HEG", "1HIH", "1HII", "1HOS", "1HPO", "1HPS", "1HPV", "1HPX", "1HSG", "1HTF", "1HTG", "1HVI", "1HVJ", "1HVK", "1HVL", "1HVR", "1HVS", "1HXB", "1HXW", "1IDA", "1IDB", "1IDW", "1IIQ", "1IZH", "1IZI", "1JLD", "1K1T", "1K1U", "1K2B", "1K2C", "1K6C", "1K6P", "1K6T", "1K6V", "1KZK", "1LZQ", "1M0B", "1MER", "1MES", "1MET", "1MEU", "1MSM", "1MSN", "1MUI", "1MUT", "1N49", "1NH0", "1NPA", "1NPV", "1NPW", "1OD1", "1OHR", "1PRO", "1QBR", "1QBS", "1QBT", "1QBU", "1RL8", "1SDT", "1SDU", "1SDV", "1SIV", "1T3R", "1T7I", "1T7J", "1T7K", "1TCX", "1W5V", "1W5W", "1W5X", "1W5Y", "1YT9", "1YTG", "1YTH", "1ZBG", "1ZJ7", "1ZLF", "1ZP8", "1ZPA", "1ZPK", "1ZSR", "2BPV", "2BPW", "2BPX", "2BPY", "2BPZ", "2BQV", "2CEJ", "2CEN", "2F80", "2F81", "2FDD", "2FDE", "2FGU", "2FLE", "2HS1", "2HS2", "2I0A", "2I0D", "2I4D", "2I4U", "2I4V", "2I4W", "2I4X", "2I5J", "2IDW", "2NMW", "2NNK", "2NNP", "2NXD", "2NXL", "2NXM", "2O4K", "2O4L", "2O4N", "2O4P", "2O4S", "2PK5", "2PK6", "2PSU", "2PSV", "2Q11", "2Q54", "2Q55", "2Q63", "2Q64", "2QAK", "2QCI", "2QD6", "2QD7", "2QD8", "2QHY", "2QI0", "2QI1", "2QI3", "2QI4", "2QI6", "2QI7", "2R3W", "2R5P", "2R5Q", "3AID", "4HVP", "4PHV", "5HVP", "6HVP", "7HVP", "7UPJ", "8HVP", "9HVP"}},
        {"HSP90", "1UY6",  {"1BYQ", "1UYC", "1UYD", "1UYE", "1UYF", "1UYG", "1UYH", "1UYI", "1UYK", "1YC1", "1YC3", "1YC4", "1YER", "1YES", "1YET", "2BRC", "2BSM", "2BT0", "2BYH", "2BYI", "2BZ5", "2CCT", "2CCS", "2CGE", "2FWZ", "2QFO", "2VCI", "2WI1", "2WI2", "2WI3", "2WI4", "2WI5", "2WI6", "2WI7", "2XAB", "2XDK", "2XDL", "2XDS", "2XDX", "2XHR", "2XHT", "2XHX", "2XJG", "2XJX", "2XK2", "2YE2", "2YE3", "2YE4", "2YE5", "2YE6", "2YE7", "2YE8", "2YE9", "2YEA", "2YEB", "2YEC", "2YED", "2YEE", "2YEF", "2YEG", "2YEH", "2YEI", "2YEJ", "2YI0", "2YI5", "2YI6", "2YI7", "3B24", "3B25", "3B26", "3B27", "3B28", "3D0B", "3EKO", "3EKR", "3FT5", "3FT8", "3HEK", "3HYY", "3HYZ", "3HZ1", "3HZ5", "3INW", "3INX", "3K97", "3K98", "3K99", "3OWB", "3OWD", "3R91", "3R92", "3RKZ", "3RLP", "3T0Z", "3T10"}},
        {"JNK1",  "2GMX",  {"2G01", "2NO3", "2O0U", "2O2U", "3ELJ", "3O17", "3O2M", "3PZE"}},
        {"JNK3",  "1PMN",  {"1JNK", "1PMQ", "1PMU", "1PMV"}},
        {"LCK",   "1QPJ",  {"1QPC", "1QPD", "1QPE"}},
        {"MAP",   "1V4S",  {"1V4T", "1V4U", "1V4V"}},
        {"MCL1",  "2PQK",  {"2MHS", "2NLA", "2NL9", "2ROC", "2ROD", "3KJ0", "3KJ1", "3KJ2", "3MK8", "3PK1", "3WIX", "3WIY", "3WIZ", "4HW2", "4HW3", "4HW4", "4OQ5", "4OQ6", "4WGI", "4ZBI", "4ZBF", "5C3F", "5FDO", "5FDR", "5FDX", "5IEZ"}},
        {"MMP12", "1Y93",  {"1JIZ", "1JK3", "1NS9", "1OS2", "1OS9", "1OY5", "1RMZ", "1UTT", "1Y93", "1Z3J", "2HU6", "2OXU", "2OXW", "2OXZ", "2OY4", "2PJT", "2W0D"}},
        {"NA",    "1HP0",  {"1A4G", "1A4Q", "1B9S", "1B9T", "1B9V", "1BJI", "1F8B", "1F8C", "1F8D", "1F8E", "1INF", "1ING", "1INV", "1INW", "1INX", "1INY", "1IVB", "1IVC", "1IVD", "1IVE", "1IVF", "1L7F", "1L7G", "1L7H", "1MWE", "1NMB", "1NNC", "1NNB", "1NSB", "1NSC", "1NSD", "2BAT", "2HTQ", "2HTS", "2HTU", "2QWA", "2QWB", "2QWC", "2QWD", "2QWE", "2QWF", "2QWG", "2QWH", "2QWI", "2QWJ", "2QWK"}},
        {"P38",   "1OQ5",  {"1A9U", "1BL6", "1BL7", "1BMK", "1DI9", "1KV1", "1KV2", "1M7Q", "1OUK", "1OVE", "1OZ1", "1R39", "1R3C", "1W7H", "1W82", "1W83", "1W84", "1WBN", "1WBO", "1WBS", "1WBT", "1WBV", "1WBW", "1YQJ", "1ZYJ", "1ZZ2", "1ZZL", "2BAJ", "2BAK", "2BAL", "2BAQ", "2EWA", "2FSL", "2FSM", "2FSO", "2FST", "2GFS", "2GHL", "2I0H", "2LGP", "2NPQ", "2OKR", "2ONL", "2RG5", "2RG6", "2YIS", "2YIW", "2YIX", "2ZAZ", "2ZB0", "2ZB1", "3BV2", "3BV3", "3C5U", "3CTQ", "3D7Z", "3D83", "3DS6", "3E92", "3E93", "3FC1", "3FI1", "3FL4", "3FLN", "3FLZ", "3FMH", "3FMJ", "3FMK", "3FML", "3GC7", "3GCP", "3GCS", "3GCU", "3GCV", "3GFE", "3GI2", "3GI3", "3HA8", "3HEC", "3HEG", "3HL7", "3HLL", "3HRB", "3HUB", "3HVC", "3HV3", "3HV5", "3HV6", "3HV7", "3IW5", "3IW6", "3IW7", "3IW8"}},
        {"PDE4",  "1TBB",  {"1F0J", "1MKD", "1OYN", "1Q9M", "1RO6", "1RO9", "1ROR", "1TBB", "1XLX", "1XLZ", "1XM4", "1XMU", "1XMY", "1XN0", "1XOJ", "1XOM", "1XON", "1XOS", "1XOT", "2CHM", "2FM0", "2FM5", "2PW3", "2QYK", "2QYL", "2QYM", "2QYN", "2QYO", "3G4G", "3G4I", "3G4K", "3G4L", "3G45", "3G58"}},
        {"PDE5",  "1UDT",  {"1RKP", "1T9R", "1T9S", "1TBF", "1UDO", "1UDT", "1UHO", "1XOZ", "1XP0", "2H40", "2H42", "2H44", "3B2R", "3BJC", "3HC8", "3JWR", "3JWQ", "3SHY", "3SHZ", "3TGE", "3TGG"}},
        {"PDGFR", "1T46",  {"1PKG"}},
        {"PNP",   "1UOU",  {"1A69", "1A9S", "1B8N", "1B8O", "1GE0", "1ILR", "1K9S", "1M73", "1PBN", "1PE4", "1PF7", "1PW7", "1RCT", "1RFG", "1RSZ", "1RT9", "1SQP", "1T86", "1TMM", "1TYO", "1UOU", "1ULB", "1V2H", "1V3Q", "1V41", "1V45", "1VII", "1YHM", "1YRY", "2A0W", "2A0X", "2A0Y", "2AOC", "2AOD", "2AOE", "2AOF", "2AOG", "2BSZ", "2OC9", "3BGS", "3BPU"}},
        {"PPARg", "1K74",  {"1FM6", "1FM9", "1I7I", "1K74", "1KNU", "1NYX", "1PRG", "1RDT", "1WM0", "1ZEO", "1ZGY", "2ATH", "2F4B", "2FVJ", "2G0G", "2G0H", "2GTK", "2HFP", "2HWQ", "2HWR", "2I4J", "2I4P", "2I4Z", "2NPA", "2OM9", "2P4Y", "2POB", "2PRG", "2Q59", "2Q5P", "2Q5S", "2Q61", "2Q6R", "2Q6S", "2QMV", "2R5E", "2VSR", "2VST", "2VV0", "2VV1", "2VV2", "2VV3", "2VV4", "2WAK", "2XKW", "2Y0W", "2YFE", "2ZK0", "2ZK1", "2ZK2", "2ZK3", "2ZK4", "2ZK5", "2ZK6", "2ZNO", "3AN3", "3AN4", "3B0Q", "3B0R", "3B1M", "3B3K", "3CDP", "3CS8", "3CWD", "3D6D", "3DZU", "3DZY", "3E00", "3ET0", "3ET3", "3FEJ", "3G9E", "3GBK", "3HOD", "3HZV", "3IA6", "3K8S", "3LMP", "3NOA", "3PBA", "3PRG", "3QT0", "3R5N", "3R8A", "3R8I", "3S9Q", "3SZ1", "3T03", "3TY0", "3U9Q", "3V9T", "3V9V", "3V9Y", "3VJH", "3VJI", "3VN2", "3WJ4", "3WJ5", "3WMH", "3X1H", "3X1I", "4A4V", "4A4W", "4CI5", "4E4K", "4E4Q", "4EM9", "4EMA", "4F9M", "4G2J", "4HEE", "4JAZ", "4JL4", "4L96", "4L98", "4O8F", "4OJ4", "4PRG", "4PVU", "4R2U", "4R6S"}},
        {"PTP1B", "1Q1G",  {"1C83", "1C84", "1C85", "1C86", "1C87", "1C88", "1ECV", "1G1F", "1G1G", "1G1H", "1G7F", "1G7G", "1GFY", "1JF7", "1KAK", "1KAV", "1L8G", "1LQF", "1NL9", "1NL9", "1NO6", "1NWL", "1NZ7", "1ONY", "1ONZ", "1OEM", "1OEO", "1PA1", "1PA9", "1PH0", "1PTY", "1PXH", "1PYN", "1Q1M", "1Q6J", "1Q6M", "1Q6N", "1Q6P", "1Q6S", "1Q6T", "1QXK", "1SUG", "1T48", "1T49", "1T4J", "1WAX", "2B07", "2BGD", "2BGE", "2CM2", "2CM3", "2CM7", "2CM8", "2CNE", "2CNF", "2CNH", "2CNI", "2CNG", "2F6F", "2F6T", "2F6V", "2F6W", "2F6Y", "2F6Z", "2F70", "2F71", "2HNP", "2HNQ", "2QBP", "2QBQ", "2QBR", "2QBS", "2VEV", "2VEW", "2VEX", "2VEY"}},
        {"REN",   "1R9O",  {"1BIL", "1SME", "1RNE", "2REN", "2V0Z", "2V10", "2V11", "2V12", "2V13", "2V16", "3D91", "3G6Z", "3G70", "3G72", "3GW5", "3K1W", "3OAD", "3OAG", "3OAS", "3OOT", "3OOW", "3PCW", "3PCX", "3Q3T", "3Q4B", "3Q5H", "3QRP", "3QRQ", "3QRR", "3SFC", "3VSW", "3VUC", "3VYD", "3VYE", "4AMT", "4GJ5", "4GJ6", "4GJ7", "4GJ8", "4GJ9", "4GJA", "4GJB", "4GJC", "4GJD", "4RYC"}},
        {"RXRA",  "1YGC",  {"1DKF", "1FBY", "1FM6", "1FM9", "1K74", "1MV9", "1MZN", "1RDT"}},
        {"SAHH",  "1LI4",  {"1A7A", "1B3R", "1D4F", "1KY4", "1KY5", "1LI4", "1QI8"}},
        {"SRC",   "1YQY",  {"1KSW", "1O43", "1O44", "1O45", "1O46", "1O47", "1O48", "1O49", "1O4A", "1O4B", "1O4C", "1O4D", "1O4E", "1O4F", "1O4G", "1O4H", "1O4I", "1O4J", "1O4K", "1O4L", "1O4M", "1O4N", "1O4O", "1Y57"}},
        {"THR",   "1TT1",  {"1A2C", "1A4W", "1A46", "1A61", "1ABJ", "1AD8", "1AE8", "1AFE", "1AIX", "1B5G", "1B7X", "1BA8", "1BCU", "1BMM", "1BMN", "1C1U", "1C1V", "1C1W", "1C4U", "1C4V", "1C4Y", "1C5L", "1C5N", "1C5O", "1CA8", "1D3D", "1D3P", "1D3Q", "1D3T", "1D4P", "1D6W", "1D9I", "1DIT", "1DM4", "1DOJ", "1DWB", "1DWC", "1DWD", "1DWE", "1EB1", "1EBZ", "1ER4", "1FPC", "1G30", "1G32", "1G37", "1GHV", "1GHW", "1GHX", "1GHY", "1GJ4", "1GJ5", "1H8D", "1H8I", "1HAH", "1HAI", "1HAO", "1HAP", "1HBT", "1HDT", "1HGT", "1HUT", "1HXE", "1HXF", "1JMO", "1JOU", "1JWT", "1K21", "1K22", "1KTS", "1LHC", "1LHD", "1LHE", "1LHF", "1LHG", "1MBQ", "1MU6", "1MU8", "1MUE", "1NM6", "1NRS", "1NRN", "1NRO", "1NRQ", "1NRR", "1NRS", "1NT1", "1NY2", "1O0D", "1O2G", "1O5G", "1OOK", "1OYT", "1P8V", "1PPB", "1QHR", "1QUR", "1RD3", "1SB1", "1SFQ", "1SHH", "1SL3", "1T4U", "1T4V", "1TA2", "1TA6", "1TB6", "1TBR", "1TBZ", "1TMB", "1TMT", "1TMU", "1TOM", "1TWX", "1UMA", "1VR1", "1VZQ", "1WAY", "1XM1", "1XMN", "1YPE", "1YPF", "1YPG", "1YPH", "1YPI", "1YPJ", "1YPK", "1YPL", "1YPM", "1Z71", "1ZGI", "1ZGV", "1ZPB", "1ZRB", "2AFQ", "2ANK", "2ANM", "2BDY", "2BQ6", "2BQ7", "2BVR", "2BVS", "2BXT", "2C8W", "2C8X", "2C8Y", "2C8Z", "2C90", "2C93", "2CF8", "2CF9", "2CM2", "2GDE", "2GP9", "2GY6", "2GY7", "2HPP", "2HNT", "2HWL", "2OD3", "2PGB", "2PGQ", "2PKS", "2R2M", "2ZC9", "2ZDQ", "2ZDV", "2ZF0", "2ZFF", "2ZFP", "2ZFQ", "2ZFR", "2ZFS", "2ZG0", "2ZGX", "2ZHE", "2ZHF", "2ZHW", "2ZI2", "2ZIQ", "2ZIR", "2ZNK", "2ZO3", "3B9F", "3BEI", "3BF6", "3BIU", "3BV9", "3C1K", "3C27", "3DA9", "3DUX", "3EE0", "3EGK", "3F68", "3GIC", "3GIS", "3HGT", "3JZ1", "3JZ2", "3K65", "3LDX", "3LU9", "3P17", "3P6Z", "3PM8", "3QGN", "3QLP", "3QLU", "3QTO", "3QTV", "3QWC", "3QX5", "3RLW", "3RML", "3RMM", "3RMN", "3RMS", "3RSL", "3SHC", "3SI3", "3SI4", "3SV2", "3T5F", "3U8O", "3U8R", "3U8T", "3U8V", "3U98", "3UIS", "3UIT", "3UNX", "3UQ0", "3UT6", "3VXE", "3VXF", "4AY6", "4AYV", "4AYX", "4AYY", "4BAH", "4BAI", "4BAK", "4BAM", "4BAN", "4BAQ", "4CH2", "4CH8", "4DII", "4DIJ", "4DIK", "4E05", "4E06", "4E07", "4HFP", "4HTC", "4HZH", "4I7Y", "4LXB", "4LZ1", "4LZ4", "4NZQ", "4UD9", "4UEH", "4UEI", "4YES", "5AF9", "5AFY", "5GDS"}},
        {"TK",    "1N2J",  {"1E2I", "1E2K", "1E2N", "1E2P", "1KI6", "1KI7", "1KI8", "1N1M", "1N2V", "1P2Y", "2VTK"}},
        {"TS",    "1JG0",  {"1HVY", "1HW3", "1HW4", "1HZW", "1I00", "1JG0", "1JSB", "1JTD", "1JTQ", "1JU6", "1JUJ", "2BBQ", "3B5A", "3BG4", "3BGS", "3BGX", "3BIH"}},
        {"TYK2",  "4GIH",  {"3LXL", "3LXN", "3LXP", "3NZ0", "3NZ1", "3NYX", "4GI6", "4GIA", "4GIH", "4GVJ"}},
        {"VEGFr2","1Y6B",  {"1VR2", "1Y6A", "1Y6B", "2OH4", "2P2I", "2P2H", "2QU5", "2QU6", "2RL5", "2XIR", "3B8Q", "3B8R", "3BE2", "3C7Q", "3CJF", "3CJG", "3CP9", "3CPC", "3CPB", "3CPD", "3EWH", "3HNG", "3VO3", "4AG8", "4AGC", "4AGD", "4ASD", "4ASE"}},
        // ── 20 additional families completing the full Verdonk 2008 65-family set ──
        // Abl tyrosine kinase (BCR-ABL; imatinib target)
        {"ABL",    "1IEP",  {"1M52", "1OPL", "2E2B", "2F4J", "2GQG", "2HYY", "2HZ0", "2HZ4"}},
        // AKT-1 / protein kinase B alpha
        {"AKT1",   "1MRV",  {"1MRY", "2JDO", "2UVM", "2UW9", "3CQU"}},
        // Aurora kinase A (mitotic kinase; oncology target)
        {"AURKA",  "1MQ4",  {"1Q4K", "2C6D", "2C6E", "2J4Z", "2J50", "2NP8"}},
        // Cathepsin B (lysosomal cysteine protease)
        {"CATB",   "1QDQ",  {"1CSB", "1GMY", "2H2N", "2IPP"}},
        // Dipeptidyl peptidase IV / DPP-4 (type-2 diabetes; gliptin target)
        {"DPP4",   "1R9N",  {"1X70", "2BUB", "2G5P", "2HHE", "2I78"}},
        // Glyoxalase I (antimalarial / anti-cancer metabolic enzyme)
        {"GLO1",   "1QIP",  {"1BH5", "1FRO", "2Q99", "2QD9", "2WFO"}},
        // Glycogen synthase kinase 3β (GSK-3β; CNS / oncology target)
        {"GSK3B",  "1Q3D",  {"1GNG", "1H8F", "1I09", "1Q3W", "1Q41", "2JDR", "2JLD", "2OW3"}},
        // HIV-1 reverse transcriptase (NNRTI binding pocket; distinct from HIVPR)
        {"HIV1RT", "1VRT",  {"1FK9", "1KLM", "1RTH", "2HND", "2IAJ", "2ZD1"}},
        // HMG-CoA reductase (statin target)
        {"HMGR",   "1HWK",  {"1DQA", "1HWI", "1HWJ", "1HWL", "2Q1L", "2Q6N"}},
        // IGF-1 receptor kinase domain (insulin-like growth factor receptor)
        {"IGF1R",  "1K3A",  {"1JQH", "1P4O", "2OJ9", "2ZM3"}},
        // InhA enoyl-ACP reductase (M. tuberculosis; isoniazid / triclosan target)
        {"INHA",   "1P44",  {"1ENO", "2H7I", "2H7L", "2IDZ", "2NSD", "2X22"}},
        // c-KIT receptor tyrosine kinase (imatinib / sunitinib target)
        {"KIT",    "1T45",  {"2E9W", "2EC8", "2OIQ", "3G0E"}},
        // MAPKAP kinase 2 (MK2; p38 downstream substrate; inflammation)
        {"MK2",    "1NXK",  {"1KWP", "2JBO", "2OZA", "2PZY", "3FYJ"}},
        // MMP-3 stromelysin-1 (matrix metalloproteinase; complement to MMP12)
        {"MMP3",   "1SLN",  {"1B3D", "1CAQ", "1G4K", "1HFS", "1QIA", "2D1N", "2JT5"}},
        // Neprilysin / neutral endopeptidase (NEP; CD10; heart failure target)
        {"NEP",    "1R1H",  {"1DMT", "1JE2", "1Y8J", "2OOD", "2QPJ"}},
        // PARP-1 poly(ADP-ribose) polymerase 1 (DNA-repair; oncology target)
        {"PARP1",  "1UK0",  {"2OKK", "2PAX", "2RCW", "3GJW"}},
        // cAMP-dependent protein kinase catalytic subunit α (PKA-Cα; reference kinase)
        {"PKA",    "1ATP",  {"1BKX", "1CMK", "1FMO", "1L3R", "1YDS", "2CPK"}},
        // Polo-like kinase 1 (PLK1; mitotic regulator; oncology)
        {"PLK1",   "2OJX",  {"2RKU", "2V5Q", "2YAC", "3C5L", "3D5U"}},
        // Rho-associated coiled-coil kinase 1 (ROCK1; cytoskeletal / glaucoma target)
        {"ROCK1",  "2ETK",  {"2ESM", "2F2S", "2F2U", "2H9V"}},
        // Trypsin (bovine / human; canonical serine-protease cross-docking model)
        {"TRYPSIN","2AYW",  {"1AZ8", "1BJU", "1EZP", "1EZR", "1GI1", "1K1N", "1Q3N"}},
    };
}

std::vector<DatasetEntry> DatasetRunner::fetch_astex_nonnative() {
    // ── Cross-docking benchmark semantics (Verdonk et al. 2008) ─────────────
    // For each protein family: take one holo ligand from the family and dock it
    // into every alternative receptor conformation. The nominal native holo
    // structure is the preferred ligand donor. If that structure has no
    // extractable small-molecule HETATM ligand, use the first alternative
    // conformer in the same family with a valid small-molecule ligand. That
    // keeps the family in the benchmark instead of silently excluding it.
    // Receptor coordinates are fetched as mmCIF first; PDB is only fallback.
    // ─────────────────────────────────────────────────────────────────────────

    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing Astex Non-Native cross-docking dataset\n";
    auto targets = astex_nonnative_targets();

    std::vector<DatasetEntry> entries;
    std::set<std::string> seen_pairs;   // "NATIVE_ALT" to deduplicate

    for (const auto& target : targets) {
        std::string native_upper = target.native_pdb;
        std::transform(native_upper.begin(), native_upper.end(),
                       native_upper.begin(),
                       [](unsigned char c){ return std::toupper(c); });

        std::string native_dir = cache_dir_ + "/astex_nonnative/" + native_upper;
        ensure_dir(native_dir);
        std::string native_structure;
        std::string native_lig = native_dir + "/" + native_upper + "_ligand.sdf";
        std::string ligand_source = native_upper;

        if (!download_structure(native_upper, native_dir, native_structure)) {
            std::cerr << "  [WARN] Cannot download native structure " << native_upper
                      << " for target " << target.target_name
                      << " — trying alternative ligand donor\n";
        }

        bool ligand_ready = false;
        if (!native_structure.empty()) {
            ligand_ready = (flexaids::fs_safe::file_size_or(native_lig) > 0) ||
                           extract_ligand(native_structure, native_lig);
        }

        if (!ligand_ready) {
            std::cerr << "  [WARN] Native " << native_upper
                      << " has no extractable small-molecule ligand; "
                      << "searching same-family alternatives\n";

            for (const auto& donor : target.alternative_pdbs) {
                std::string donor_upper = donor;
                std::transform(donor_upper.begin(), donor_upper.end(), donor_upper.begin(),
                               [](unsigned char c){ return std::toupper(c); });
                if (donor_upper == native_upper) continue;

                std::string donor_dir = cache_dir_ + "/astex_nonnative/" + donor_upper;
                ensure_dir(donor_dir);
                std::string donor_structure;
                if (!download_structure(donor_upper, donor_dir, donor_structure)) continue;

                std::string donor_lig = donor_dir + "/" + donor_upper + "_ligand.sdf";
                if ((flexaids::fs_safe::file_size_or(donor_lig) > 0) ||
                    extract_ligand(donor_structure, donor_lig)) {
                    native_lig = donor_lig;
                    ligand_source = donor_upper;
                    ligand_ready = true;
                    std::cout << "  [INFO] Using ligand donor " << donor_upper
                              << " for " << target.target_name
                              << " native " << native_upper << "\n";
                    break;
                }
            }
        }

        if (!ligand_ready) {
            std::cerr << "  [WARN] No usable ligand donor found for "
                      << target.target_name << " (native " << native_upper
                      << ") — cannot create docking entries for this family\n";
            continue;
        }

        for (const auto& alt : target.alternative_pdbs) {
            std::string alt_upper = alt;
            std::transform(alt_upper.begin(), alt_upper.end(), alt_upper.begin(),
                           [](unsigned char c){ return std::toupper(c); });

            if (alt_upper == native_upper) continue;

            std::string pair_key = native_upper + "_" + alt_upper;
            if (!seen_pairs.insert(pair_key).second) continue;

            std::string alt_dir = cache_dir_ + "/astex_nonnative/" + alt_upper;
            ensure_dir(alt_dir);
            std::string alt_structure;
            if (!download_structure(alt_upper, alt_dir, alt_structure)) {
                std::cerr << "  [WARN] Cannot download alt structure " << alt_upper
                          << " — skipping pair " << pair_key << "\n";
                continue;
            }

            DatasetEntry entry;
            entry.pdb_id = pair_key;
            entry.source = (ligand_source == native_upper)
                ? "Astex Non-Native"
                : "Astex Non-Native (ligand donor " + ligand_source + ")";
            entry.receptor_path = alt_structure;
            entry.ligand_path = native_lig;
            entry.conc_M = 1.0; // P3 default; from dataset yaml for custom
            entries.push_back(std::move(entry));
        }
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " cross-docking pairs across "
              << targets.size() << " protein families\n";
    return entries;
}

// =============================================================================
// HAP2 — third validation set from FlexAID JCIM 2015
// Gaudreault & Najmanovich, DOI: 10.1021/acs.jcim.5b00078.
// Holo/apo protein-pair structures for non-native docking validation.
// =============================================================================

std::vector<std::string> DatasetRunner::hap2_codes() {
    // GENERATED list: see LIB/generated/dataset_codes.inc and
    // scripts/gen_dataset_codes.py. Throws if no generated list is declared for
    // this slug -- an engine that cannot name the declaration it executes must
    // not execute a list at all.
    return flexaids::generated::dataset_codes("hap2");
}

std::vector<DatasetEntry> DatasetRunner::fetch_hap2() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing HAP2 dataset (59 targets; FlexAID JCIM 2015)\n";
    auto codes = hap2_codes();
    std::vector<DatasetEntry> entries;
    entries.reserve(codes.size());

    for (const auto& pdb : codes) {
        auto entry = prepare_pdb_entry(pdb, "hap2");
        entry.conc_M = 1.0; // P3 explicit; override from yaml for custom conc
        entries.push_back(std::move(entry));
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " / " << codes.size()
              << " entries\n";
    return entries;
}

// =============================================================================
// Non-dockable registry
// =============================================================================
//
// These PDB entries EXIST and download fine, but contain no non-polymer
// component at all, so ligand extraction yields nothing and the runner emits
// an empty result that a reader cannot distinguish from a docking failure.
//
// Measured 2026-09-11 against data.rcsb.org GraphQL in one batch, denominators
// and positive controls in the same call:
//   n checked = 8 claimed + 2 controls
//   nonpolymer_entity_count == 0 for all 8 below
//   controls: 1T46 -> 2 components (STI, PO4); 1G9V -> 3 (SO4, RQ3, HEM)
// So the zero is a real absence, not an empty-field artifact.
//
// Each entry's polymer content was read in the same call, which is what the
// reason strings below record: three carry a PEPTIDE ligand written as polymer
// records (ligand-identity Rule 4b — a multi-residue ligand, not a CCD
// component), three are protein-protein or peptide-MHC complexes, and two are
// single-chain structures with no binding partner of any kind.
bool DatasetRunner::is_non_dockable(const std::string& pdb_id, std::string* reason) {
    static const std::vector<std::pair<std::string, std::string>> kNonDockable = {
        {"1A30", "no non-polymer component; ligand is the tripeptide GLU-ASP-LEU "
                 "written as a polymer entity (HIV-1 protease complex)"},
        {"1PSO", "no non-polymer component; ligand is PEPSTATIN written as a "
                 "polymer entity (pepsin complex)"},
        {"2WHB", "no non-polymer component; ligand is the peptide ARG-ARG-L3O-PFF "
                 "written as a polymer entity (CDK2/cyclin-A complex)"},
        {"2YLB", "no non-polymer component and a single polymer entity (protein Hfq, "
                 "1.15 A) — no binding partner of any kind"},
        {"2YPL", "no non-polymer component; 5 polymer entities (T-cell receptor / "
                 "peptide-MHC complex) — a protein-protein interface, not a ligand"},
        {"3UAH", "no non-polymer component and a single polymer entity (Shq1 domain, "
                 "1.6 A) — no binding partner of any kind"},
        {"3UPV", "no non-polymer component; 2 polymer entities (Hsp70/Sti1 TPR2B "
                 "complex) — a protein-protein interface, not a ligand"},
        {"4KEL", "no non-polymer component; 2 polymer entities (kallikrein-4 with a "
                 "modified SFTI peptide inhibitor) — a protein-peptide interface"},
    };
    std::string up = pdb_id;
    std::transform(up.begin(), up.end(), up.begin(),
                   [](unsigned char c) { return std::toupper(c); });
    for (const auto& kv : kNonDockable) {
        if (kv.first == up) {
            if (reason) *reason = kv.second;
            return true;
        }
    }
    return false;
}

// =============================================================================
// CASF-2016 — PDBbind core set v2016 list as held by this repository
// =============================================================================

std::vector<std::string> DatasetRunner::casf2016_codes() {
    // GENERATED list: see LIB/generated/dataset_codes.inc and
    // scripts/gen_dataset_codes.py. Throws if no generated list is declared for
    // this slug -- an engine that cannot name the declaration it executes must
    // not execute a list at all.
    return flexaids::generated::dataset_codes("casf2016");
}

std::vector<DatasetEntry> DatasetRunner::fetch_casf2016() {
    auto codes = casf2016_codes();
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
              << " Preparing CASF-2016 dataset (" << codes.size() << " codes in this repository's list;"
              << " the published core set is 285)\n";
    std::vector<DatasetEntry> entries;
    entries.reserve(codes.size());

    size_t refused = 0;
    for (const auto& pdb : codes) {
        if (is_non_dockable(pdb)) {
            std::string why;
            is_non_dockable(pdb, &why);
            std::cerr << "  [REFUSED] " << pdb << " excluded from casf2016: " << why << "\n";
            ++refused;
            continue;
        }
        auto entry = prepare_pdb_entry(pdb, "casf2016");
        entry.conc_M = 1.0; // P3 explicit; from dataset yaml later
        entries.push_back(std::move(entry));
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " / " << codes.size()
              << " entries";
    if (refused) std::cout << " (" << refused << " refused as non-dockable)";
    std::cout << "\n";
    return entries;
}

// =============================================================================
// DUD-E — 102 targets from dude.docking.org
// =============================================================================

std::vector<std::string> DatasetRunner::dude_targets() {
    // DUD-E: A Database of Useful Decoys — Enhanced
    // Mysinger et al. (2012) J. Med. Chem. 55, 6582-6594
    // 102 protein targets, each with experimentally confirmed actives
    // and computationally generated decoys (50:1 ratio)
    return {
        "AA2AR",  "ABL1",   "ACE",    "ACES",   "ADA",    "ADA17",
        "ADRB1",  "ADRB2",  "AKT1",   "AKT2",   "ALDR",   "AMPC",
        "ANDR",   "AOFB",   "BACE1",  "BRAF",   "CAH2",   "CASP3",
        "CDK2",   "COMT",   "CP2C9",  "CP3A4",  "CSF1R",  "CXCR4",
        "DEF",    "DHI1",   "DPP4",   "DRD3",   "DYR",    "EGFR",
        "ESR1",   "ESR2",   "FA10",   "FA7",    "FABP4",  "FAK1",
        "FGFR1",  "FKB1A",  "FNTA",   "FPPS",   "GCR",    "GLCM",
        "GRIA2",  "GRIK1",  "HDAC2",  "HDAC8",  "HIVINT", "HIVPR",
        "HIVRT",  "HMDH",   "HS90A",  "HXK4",   "IGF1R",  "INHA",
        "ITAL",   "JAK2",   "KIF11",  "KIT",    "KITH",   "KPCB",
        "LCK",    "LKHA4",  "MAPK2",  "MCR",    "MET",    "MK01",
        "MK10",   "MK14",   "MLK4",   "MP2K1",  "NOS1",   "NRAM",
        "PA2GA",  "PARP1",  "PDE5A",  "PGH1",   "PGH2",   "PLK1",
        "PNPH",   "PPARA",  "PPARD",  "PPARG",  "PRGR",   "PTN1",
        "PUR2",   "PYGM",   "PYRD",   "RENI",   "ROCK1",  "RXRA",
        "SAHH",   "SRC",    "TGFR1",  "THB",    "THRB",   "TRY1",
        "TRYB1",  "TYSY",   "UROK",   "VGFR2",  "WEE1",   "XIAP"
    };
}

std::vector<DatasetEntry> DatasetRunner::fetch_dud_e() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing DUD-E dataset (102 targets)\n";

    // DUD-E provides target structures and actives/decoys
    // We download the crystal structures from the DUD-E website
    auto targets = dude_targets();
    std::vector<DatasetEntry> entries;
    entries.reserve(targets.size());

    // DUD-E provides receptor PDB files at:
    // http://dude.docking.org/targets/{target}/receptor.pdb
    for (const auto& target : targets) {
        std::string entry_dir = cache_dir_ + "/dude/" + target;
        ensure_dir(entry_dir);

        std::string receptor_path = entry_dir + "/receptor.pdb";
        std::string ligand_path = entry_dir + "/crystal_ligand.sdf";

        // Download receptor from DUD-E
        if (!fs::exists(receptor_path)) {
            std::string url = "http://dude.docking.org/targets/" + target + "/receptor.pdb";
            http_download(url, receptor_path);
        }

        // Download crystal ligand from DUD-E
        if (!fs::exists(ligand_path)) {
            std::string url = "http://dude.docking.org/targets/" + target + "/crystal_ligand.mol2";
            std::string mol2_path = entry_dir + "/crystal_ligand.mol2";
            http_download(url, mol2_path);
            // For consistency, if we got the mol2, we keep it; SDF conversion is optional
            if (flexaids::fs_safe::file_size_or(mol2_path) > 0) {
                ligand_path = mol2_path;
            }
        }

        DatasetEntry entry;
        entry.pdb_id = target;
        entry.source = "DUD-E";
        if (flexaids::fs_safe::file_size_or(receptor_path) > 100) {
            entry.receptor_path = receptor_path;
        }
        if (flexaids::fs_safe::file_size_or(ligand_path) > 10) {
            entry.ligand_path = ligand_path;
        }
        entries.push_back(std::move(entry));
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " targets\n";
    return entries;
}

// =============================================================================
// PoseBusters — fetches from GitHub degrado-lab/PoseBusters-Benchmark
// =============================================================================

std::vector<DatasetEntry> DatasetRunner::fetch_posebusters() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing PoseBusters dataset\n";
    std::string pb_dir = cache_dir_ + "/posebusters";
    ensure_dir(pb_dir);

    // Clone or update the PoseBusters benchmark repo
    std::string repo_dir = pb_dir + "/PoseBusters-Benchmark";
    if (!fs::exists(repo_dir)) {
        // cache_dir_ is user-controlled (--cache); quote for /bin/sh -c via exec_cmd.
        const std::string quoted_repo = shell_quote(repo_dir);
        std::string cmd = "git clone --depth 1 https://github.com/maabuu/posebusters_benchmark.git "
                          + quoted_repo + " 2>&1";
        int ret = exec_cmd(cmd);
        if (ret != 0) {
            // Try alternate URL
            cmd = "git clone --depth 1 https://github.com/degrado-lab/PoseBusters-Benchmark.git "
                  + quoted_repo + " 2>&1";
            exec_cmd(cmd);
        }
    }

    // Parse the PDB codes from the CSV/list file in the repo
    std::vector<DatasetEntry> entries;
    std::string csv_path = repo_dir + "/posebusters_benchmark_set.csv";

    if (!fs::exists(csv_path)) {
        // Try alternate filename patterns
        for (const auto& candidate : {"data/posebusters_benchmark.csv",
                                       "posebusters_pdb_list.csv",
                                       "benchmark_set.csv"}) {
            std::string test_path = repo_dir + "/" + candidate;
            if (fs::exists(test_path)) {
                csv_path = test_path;
                break;
            }
        }
    }

    if (fs::exists(csv_path)) {
        std::ifstream ifs(csv_path);
        std::string line;
        // Skip header
        std::getline(ifs, line);
        while (std::getline(ifs, line)) {
            if (line.empty()) continue;
            // Extract first field as PDB code
            std::string pdb_code;
            auto comma = line.find(',');
            if (comma != std::string::npos) {
                pdb_code = line.substr(0, comma);
            } else {
                pdb_code = line;
            }
            // Clean whitespace
            pdb_code.erase(std::remove_if(pdb_code.begin(), pdb_code.end(),
                           [](unsigned char c) { return std::isspace(c); }),
                           pdb_code.end());

            if (pdb_code.size() == 4) {
                auto entry = prepare_pdb_entry(pdb_code, "posebusters");
                entries.push_back(std::move(entry));
            }
        }
    }

    if (entries.empty()) {
        // Fallback: use a hardcoded subset of PoseBusters PDB codes
        // These are representative structures from PoseBusters v1
        std::cout << "  [WARN] Could not parse PoseBusters CSV. Using PDB download.\n";
        std::cout << "  Visit https://github.com/maabuu/posebusters_benchmark for the full set.\n";
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " entries\n";
    return entries;
}

// =============================================================================
// BindingDB-ITC — ITC thermodynamic data
// =============================================================================

std::vector<DatasetEntry> DatasetRunner::fetch_bindingdb_itc() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing BindingDB-ITC dataset\n";
    std::string itc_dir = cache_dir_ + "/bindingdb_itc";
    ensure_dir(itc_dir);

    // Download BindingDB ITC TSV
    std::string zip_path = itc_dir + "/BindingDB_ITC_tsv.zip";
    std::string tsv_path = itc_dir + "/BindingDB_ITC.tsv";

    if (!fs::exists(tsv_path)) {
        // Try multiple potential download URLs (BindingDB updates monthly)
        std::vector<std::string> urls = {
            "https://www.bindingdb.org/bind/downloads/BindingDB_ITC_tsv.zip",
            "https://www.bindingdb.org/bind/downloads/BindingDB_ITC_202603_tsv.zip",
            "https://www.bindingdb.org/bind/downloads/BindingDB_ITC_202501_tsv.zip"
        };

        bool downloaded = false;
        for (const auto& url : urls) {
            if (http_download(url, zip_path)) {
                downloaded = true;
                break;
            }
        }

        if (downloaded && fs::exists(zip_path)) {
            // Unzip without shell interpolation (prevents command injection via cache_dir_)
            SubprocessGuard guard;
            pid_t uz_pid = guard.fork_exec_argv({"unzip", "-o", "-d", itc_dir, zip_path});
            if (uz_pid > 0) {
                guard.wait_with_timeout(uz_pid, 300);
            }

            // Find the TSV file (name may vary)
            for (const auto& entry : fs::directory_iterator(itc_dir)) {
                if (entry.path().extension() == ".tsv") {
                    tsv_path = entry.path().string();
                    break;
                }
            }
        }
    }

    std::vector<DatasetEntry> entries;

    if (fs::exists(tsv_path)) {
        std::ifstream ifs(tsv_path);
        std::string header;
        std::getline(ifs, header);

        // Parse header to find column indices
        // Key columns: PDB ID(s), dG (kcal/mol), dH (kcal/mol), TdS (kcal/mol),
        //              Ka (1/M), Kd (M), Temperature (C), pH
        std::vector<std::string> cols;
        {
            std::istringstream hss(header);
            std::string col;
            while (std::getline(hss, col, '\t')) {
                cols.push_back(col);
            }
        }

        // Find relevant column indices
        int col_pdb = -1, col_dG = -1, col_dH = -1, col_TdS = -1;
        int col_Ka = -1, col_Kd = -1, col_temp = -1, col_pH = -1;

        for (int i = 0; i < static_cast<int>(cols.size()); ++i) {
            std::string& c = cols[i];
            // Normalize
            std::string lower_c = c;
            std::transform(lower_c.begin(), lower_c.end(), lower_c.begin(),
                           [](unsigned char ch) { return std::tolower(ch); });

            if (lower_c.find("pdb") != std::string::npos &&
                lower_c.find("id") != std::string::npos) col_pdb = i;
            if (lower_c.find("dg") != std::string::npos ||
                (lower_c.find("delta") != std::string::npos && lower_c.find("g") != std::string::npos))
                col_dG = i;
            if (lower_c.find("dh") != std::string::npos ||
                (lower_c.find("delta") != std::string::npos && lower_c.find("h") != std::string::npos))
                col_dH = i;
            if (lower_c.find("tds") != std::string::npos ||
                lower_c.find("t*ds") != std::string::npos ||
                lower_c.find("t delta s") != std::string::npos)
                col_TdS = i;
            if (lower_c.find("ka") != std::string::npos && lower_c.find("kcal") == std::string::npos)
                col_Ka = i;
            if (lower_c.find("kd") != std::string::npos && lower_c.find("kcal") == std::string::npos)
                col_Kd = i;
            if (lower_c.find("temp") != std::string::npos) col_temp = i;
            if (lower_c == "ph" || lower_c.find("ph") != std::string::npos) col_pH = i;
        }

        // Parse data rows
        std::string line;
        int row_count = 0;
        while (std::getline(ifs, line)) {
            if (line.empty()) continue;

            std::vector<std::string> fields;
            {
                std::istringstream lss(line);
                std::string field;
                while (std::getline(lss, field, '\t')) {
                    fields.push_back(field);
                }
            }

            if (fields.empty()) continue;

            // Extract PDB ID
            std::string pdb_id;
            if (col_pdb >= 0 && col_pdb < static_cast<int>(fields.size())) {
                pdb_id = fields[col_pdb];
                // Clean up: may contain multiple PDB IDs separated by commas/spaces
                // Take the first valid 4-character PDB code
                std::regex pdb_regex("[0-9][A-Za-z0-9]{3}");
                std::smatch match;
                if (std::regex_search(pdb_id, match, pdb_regex)) {
                    pdb_id = match[0].str();
                    std::transform(pdb_id.begin(), pdb_id.end(), pdb_id.begin(),
                                   [](unsigned char c) { return std::toupper(c); });
                } else {
                    continue; // No valid PDB code
                }
            } else {
                continue;
            }

            // Extract thermodynamic values
            float dG = 0.0f, dH = 0.0f, TdS = 0.0f;
            float affinity = -1.0f;

            auto parse_float = [&](int col) -> float {
                if (col < 0 || col >= static_cast<int>(fields.size())) return 0.0f;
                try {
                    return std::stof(fields[col]);
                } catch (...) {
                    return 0.0f;
                }
            };

            dG  = parse_float(col_dG);
            dH  = parse_float(col_dH);
            TdS = parse_float(col_TdS);

            // Convert dG to pKd if available
            // dG = -RT ln(Ka) = RT ln(Kd) → pKd = -log10(Kd)
            // dG (kcal/mol) = 1.3636 * pKd at 298K
            if (std::abs(dG) > 0.001f) {
                affinity = -dG / 1.3636f; // approximate pKd
            }

            DatasetEntry entry;
            entry.pdb_id = pdb_id;
            entry.source = "BindingDB-ITC";
            entry.experimental_affinity = affinity;
            entry.experimental_dH = dH;
            entry.experimental_TdS = TdS;

            // Download the PDB structure
            std::string entry_dir = itc_dir + "/" + pdb_id;
            ensure_dir(entry_dir);
            std::string receptor_file = entry_dir + "/" + pdb_id + ".pdb";
            std::string ligand_file   = entry_dir + "/" + pdb_id + "_ligand.sdf";

            if (download_pdb(pdb_id, receptor_file)) {
                entry.receptor_path = receptor_file;
                if (flexaids::fs_safe::file_size_or(ligand_file) == 0) {
                    if (extract_ligand(receptor_file, ligand_file)) {
                        entry.ligand_path = ligand_file;
                    }
                } else {
                    entry.ligand_path = ligand_file;
                }
            }

            entries.push_back(std::move(entry));
            row_count++;
        }

        std::cout << "  Parsed " << row_count << " ITC entries from BindingDB TSV\n";
    } else {
        std::cout << "  [WARN] BindingDB ITC TSV not available. "
                  << "Download manually from https://www.bindingdb.org/bind/downloads.jsp\n";
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " entries with ITC data\n";
    return entries;
}

// =============================================================================
// SAMPL6 Host-Guest — 27 systems (OA/TEMOA/CB8) with ITC thermodynamics
// =============================================================================

std::vector<DatasetEntry> DatasetRunner::fetch_sampl6() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing SAMPL6 Host-Guest dataset\n";
    std::string sampl_dir = cache_dir_ + "/sampl6";
    ensure_dir(sampl_dir);

    // Keep preparation offline and deterministic. If a local SAMPL6 checkout is
    // already cached, use it to populate ligand paths; otherwise still return
    // the hardcoded experimental thermodynamic table.
    std::string repo_dir = sampl_dir + "/SAMPL6";

    std::vector<DatasetEntry> entries;

    // SAMPL6 experimental data for OA, TEMOA, and CB8 host-guest systems
    // Reference: Yin et al. (2017) "Overview of the SAMPL6 host-guest binding
    // affinity prediction challenge"
    //
    // Hardcoded experimental ITC data (ΔG, ΔH, TΔS in kcal/mol) from Table 1
    // of the SAMPL6 overview paper

    struct SAMPL6Entry {
        std::string guest_id;
        std::string host;
        float dG;     // kcal/mol
        float dH;     // kcal/mol
        float TdS;    // kcal/mol
    };

    // OA (octa-acid) host-guest systems
    std::vector<SAMPL6Entry> sampl6_data = {
        {"OA-G0", "OA",    -5.68f, -6.58f, -0.90f},
        {"OA-G1", "OA",    -6.36f, -7.23f, -0.87f},
        {"OA-G2", "OA",    -7.82f, -9.84f, -2.02f},
        {"OA-G3", "OA",    -6.38f, -3.95f,  2.43f},
        {"OA-G4", "OA",    -5.19f, -5.62f, -0.43f},
        {"OA-G5", "OA",    -5.23f, -4.55f,  0.68f},
        {"OA-G6", "OA",    -7.39f, -9.72f, -2.33f},
        {"OA-G7", "OA",    -5.01f, -3.25f,  1.76f},
        // TEMOA (tetramethyl octa-acid)
        {"TEMOA-G0", "TEMOA", -4.08f, -6.02f, -1.94f},
        {"TEMOA-G1", "TEMOA", -4.50f, -7.69f, -3.19f},
        {"TEMOA-G2", "TEMOA", -5.88f, -7.45f, -1.57f},
        {"TEMOA-G3", "TEMOA", -4.81f, -2.71f,  2.10f},
        {"TEMOA-G4", "TEMOA", -3.63f, -5.67f, -2.04f},
        {"TEMOA-G5", "TEMOA", -3.46f, -4.43f, -0.97f},
        {"TEMOA-G6", "TEMOA", -5.55f, -8.54f, -2.99f},
        {"TEMOA-G7", "TEMOA", -3.34f, -1.58f,  1.76f},
        // CB8 (cucurbit[8]uril)
        {"CB8-G0", "CB8",   -6.50f, -8.18f, -1.68f},
        {"CB8-G1", "CB8",   -6.23f, -7.50f, -1.27f},
        {"CB8-G2", "CB8",  -11.52f,-15.90f, -4.38f},
        {"CB8-G3", "CB8",  -10.10f, -9.37f,  0.73f},
        {"CB8-G4", "CB8",   -6.24f,-10.02f, -3.78f},
        {"CB8-G5", "CB8",   -5.72f, -5.33f,  0.39f},
        {"CB8-G6", "CB8",   -6.60f, -5.07f,  1.53f},
        {"CB8-G7", "CB8",   -7.95f,-10.89f, -2.94f},
        {"CB8-G8", "CB8",   -6.59f, -9.43f, -2.84f},
        {"CB8-G9", "CB8",   -8.37f,-10.16f, -1.79f},
        {"CB8-G10","CB8",  -11.08f,-10.34f,  0.74f},
    };

    for (const auto& s : sampl6_data) {
        DatasetEntry entry;
        entry.pdb_id = s.guest_id;
        entry.source = "SAMPL6-HG";
        entry.experimental_affinity = -s.dG / 1.3636f;  // approximate pKd
        entry.experimental_dH  = s.dH;
        entry.experimental_TdS = s.TdS;

        // SAMPL6 host-guest systems don't have PDB structures
        // They use SMILES/MOL2 files from the SAMPL6 repo
        std::string mol2_dir = repo_dir + "/host_guest/";

        // Check for mol2 files in the repo
        for (const auto& subdir : {"OA/", "TEMOA/", "CB8/"}) {
            std::string guest_mol2 = mol2_dir + subdir + s.guest_id + ".mol2";
            if (fs::exists(guest_mol2)) {
                entry.ligand_path = guest_mol2;
                break;
            }
        }

        entries.push_back(std::move(entry));
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " host-guest entries with ITC data\n";
    return entries;
}

// =============================================================================
// SAMPL7 Host-Guest
// =============================================================================

std::vector<DatasetEntry> DatasetRunner::fetch_sampl7() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing SAMPL7 Host-Guest dataset\n";
    std::string sampl_dir = cache_dir_ + "/sampl7";
    ensure_dir(sampl_dir);

    // Keep preparation offline and deterministic. SAMPL7 experimental values
    // are embedded below; structure acquisition belongs in an explicit fetch
    // workflow, not in unit-testable metadata preparation.

    // SAMPL7 host-guest experimental data
    // Reference: Rizzi et al. (2020) overview paper
    struct SAMPL7Entry {
        std::string guest_id;
        std::string host;
        float dG;     // kcal/mol
        float dH;     // kcal/mol
        float TdS;    // kcal/mol
    };

    // TrimerTrip (clip) host-guest systems
    std::vector<SAMPL7Entry> sampl7_data = {
        {"clip-g1",  "TrimerTrip", -5.45f, -6.71f, -1.26f},
        {"clip-g2",  "TrimerTrip", -6.05f, -4.89f,  1.16f},
        {"clip-g3",  "TrimerTrip", -5.76f, -9.02f, -3.26f},
        {"clip-g5",  "TrimerTrip", -7.10f,-10.61f, -3.51f},
        {"clip-g6",  "TrimerTrip", -7.65f, -9.34f, -1.69f},
        {"clip-g7",  "TrimerTrip", -4.59f, -5.72f, -1.13f},
        {"clip-g8",  "TrimerTrip", -5.24f, -6.98f, -1.74f},
        {"clip-g9",  "TrimerTrip", -7.20f, -8.84f, -1.64f},
        {"clip-g10", "TrimerTrip", -5.63f, -5.20f,  0.43f},
        {"clip-g11", "TrimerTrip", -5.99f, -7.46f, -1.47f},
        {"clip-g12", "TrimerTrip", -5.33f, -6.87f, -1.54f},
        {"clip-g15", "TrimerTrip", -9.64f,-12.38f, -2.74f},
        {"clip-g16", "TrimerTrip", -4.25f, -4.95f, -0.70f},
        {"clip-g17", "TrimerTrip", -7.86f, -9.31f, -1.45f},
        {"clip-g18", "TrimerTrip", -6.78f, -7.42f, -0.64f},
        {"clip-g19", "TrimerTrip", -5.34f, -6.89f, -1.55f},
        // GDCC: Gibb deep cavity cavitand
        {"GDCC-g1",  "OA",     -6.31f, -7.90f, -1.59f},
        {"GDCC-g2",  "OA",     -4.45f, -5.08f, -0.63f},
        {"GDCC-g3",  "OA",     -6.02f, -7.30f, -1.28f},
        {"GDCC-g4",  "OA",     -7.12f, -8.98f, -1.86f},
        {"GDCC-g5",  "exoOA",  -4.88f, -5.60f, -0.72f},
        {"GDCC-g6",  "exoOA",  -3.24f, -4.10f, -0.86f},
        {"GDCC-g7",  "exoOA",  -5.15f, -6.43f, -1.28f},
        {"GDCC-g8",  "exoOA",  -5.67f, -7.15f, -1.48f},
        // CD (cyclodextrin) host
        {"CD-g1",    "bCD",    -3.53f, -4.20f, -0.67f},
        {"CD-g2",    "bCD",    -3.24f, -4.75f, -1.51f},
        {"CD-g3",    "MGLab19",-4.16f, -5.80f, -1.64f},
        {"CD-g4",    "MGLab23",-3.89f, -5.14f, -1.25f},
        {"CD-g5",    "MGLab24",-4.34f, -5.67f, -1.33f},
        {"CD-g6",    "MGLab34",-3.79f, -5.43f, -1.64f},
    };

    std::vector<DatasetEntry> entries;
    for (const auto& s : sampl7_data) {
        DatasetEntry entry;
        entry.pdb_id = s.guest_id;
        entry.source = "SAMPL7-HG";
        entry.experimental_affinity = -s.dG / 1.3636f;
        entry.experimental_dH  = s.dH;
        entry.experimental_TdS = s.TdS;
        entries.push_back(std::move(entry));
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " host-guest entries with ITC data\n";
    return entries;
}

// =============================================================================
// PDBbind Refined — 5316 complexes (v2020 refined set)
// =============================================================================

std::vector<DatasetEntry> DatasetRunner::fetch_pdbbind_refined() {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing PDBbind Refined dataset\n";
    std::string pdbbind_dir = cache_dir_ + "/pdbbind_refined";
    ensure_dir(pdbbind_dir);

    // PDBbind Refined is too large to hardcode all 5316 PDB codes.
    // We download the index file from the PDBbind website or a mirror.
    std::string index_path = pdbbind_dir + "/INDEX_refined_data.2020";

    if (!fs::exists(index_path)) {
        // Try HuggingFace mirror
        std::string url = "https://huggingface.co/datasets/photonmz/pdbbindpp-2020/resolve/main/INDEX_refined_data.2020";
        if (!http_download(url, index_path)) {
            // Try alternate URL
            url = "https://pdbbind.oss-cn-hangzhou.aliyuncs.com/download/PDBbind_v2020_refined/INDEX_refined_data.2020";
            http_download(url, index_path);
        }
    }

    std::vector<DatasetEntry> entries;

    if (fs::exists(index_path)) {
        std::ifstream ifs(index_path);
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;

            // PDBbind index format:
            // PDB_code  resolution  year  -logKd/Ki=X.XX  Kd/Ki  reference
            std::istringstream lss(line);
            std::string pdb_code, resolution_str, year_str, affinity_str;

            lss >> pdb_code >> resolution_str >> year_str >> affinity_str;

            if (pdb_code.size() != 4) continue;

            std::transform(pdb_code.begin(), pdb_code.end(), pdb_code.begin(),
                           [](unsigned char c) { return std::toupper(c); });

            // Parse affinity: -logKd/Ki=X.XX or format like "Kd=1.5uM"
            float affinity = -1.0f;
            auto eq_pos = affinity_str.find('=');
            if (eq_pos != std::string::npos) {
                try {
                    affinity = std::stof(affinity_str.substr(eq_pos + 1));
                } catch (...) {}
            }

            DatasetEntry entry;
            entry.pdb_id = pdb_code;
            entry.source = "PDBbind-Refined";
            entry.experimental_affinity = affinity;

            // Don't download all 5316 structures at prepare time.
            // Just record the metadata; download on demand during run().
            std::string entry_dir = pdbbind_dir + "/" + pdb_code;
            std::string receptor_path = entry_dir + "/" + pdb_code + ".pdb";
            std::string ligand_path   = entry_dir + "/" + pdb_code + "_ligand.sdf";

            if (fs::exists(receptor_path)) entry.receptor_path = receptor_path;
            if (fs::exists(ligand_path))   entry.ligand_path = ligand_path;

            entries.push_back(std::move(entry));
        }

        std::cout << "  Parsed " << entries.size() << " entries from PDBbind index\n";
    } else {
        std::cout << "  [WARN] PDBbind index not available.\n"
                  << "  Download from http://www.pdbbind.org.cn/ (requires registration)\n";
    }

    return entries;
}

// =============================================================================
// DOI-based parsing
// =============================================================================

std::vector<std::string> DatasetRunner::extract_pdb_codes_from_doi(const std::string& doi) {
    std::vector<std::string> codes;

    // Fetch the DOI metadata via CrossRef API
    std::string api_url = "https://api.crossref.org/works/" + doi;
    std::string json_path = cache_dir_ + "/doi_metadata.json";

    if (http_download(api_url, json_path)) {
        // Read the JSON and extract text
        std::ifstream ifs(json_path);
        std::string content((std::istreambuf_iterator<char>(ifs)),
                            std::istreambuf_iterator<char>());

        // Search for 4-character PDB codes (digit followed by 3 alphanumerics)
        std::regex pdb_regex("[^A-Za-z0-9]([0-9][A-Za-z0-9]{3})[^A-Za-z0-9]");
        std::sregex_iterator it(content.begin(), content.end(), pdb_regex);
        std::sregex_iterator end;

        std::set<std::string> unique_codes;
        while (it != end) {
            std::string code = (*it)[1].str();
            std::transform(code.begin(), code.end(), code.begin(),
                           [](unsigned char c) { return std::toupper(c); });
            unique_codes.insert(code);
            ++it;
        }

        codes.assign(unique_codes.begin(), unique_codes.end());
    }

    return codes;
}

// =============================================================================
// Public API: prepare()
// =============================================================================

std::vector<DatasetEntry> DatasetRunner::prepare(BenchmarkSet set) {
    switch (set) {
        case BenchmarkSet::ASTEX_DIVERSE:    return fetch_astex();
        case BenchmarkSet::ASTEX_NON_NATIVE: return fetch_astex_nonnative();
        case BenchmarkSet::HAP2:             return fetch_hap2();
        case BenchmarkSet::CASF_2016:        return fetch_casf2016();
        case BenchmarkSet::POSEBUSTERS:      return fetch_posebusters();
        case BenchmarkSet::DUD_E:            return fetch_dud_e();
        case BenchmarkSet::BINDINGDB_ITC:    return fetch_bindingdb_itc();
        case BenchmarkSet::SAMPL6_HG:        return fetch_sampl6();
        case BenchmarkSet::SAMPL7_HG:        return fetch_sampl7();
        case BenchmarkSet::PDBBIND_REFINED:  return fetch_pdbbind_refined();
        default:
            std::cerr << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Unknown benchmark set\n";
            return {};
    }
}

std::vector<DatasetEntry> DatasetRunner::prepare_from_doi(const std::string& doi) {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing dataset from DOI: " << doi << "\n";
    auto codes = extract_pdb_codes_from_doi(doi);
    std::cout << "  Extracted " << codes.size() << " PDB codes from DOI\n";

    std::vector<DatasetEntry> entries;
    for (const auto& pdb : codes) {
        auto entry = prepare_pdb_entry(pdb, "doi_" + doi);
        entries.push_back(std::move(entry));
    }
    return entries;
}

std::vector<DatasetEntry> DatasetRunner::prepare_from_pdb_list(const std::string& file_path) {
    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Preparing dataset from PDB list: " << file_path << "\n";

    std::ifstream ifs(file_path);
    if (!ifs) {
        std::cerr << "  [ERROR] Cannot open file: " << file_path << "\n";
        return {};
    }

    std::vector<DatasetEntry> entries;
    std::string line;
    while (std::getline(ifs, line)) {
        // Trim
        line.erase(0, line.find_first_not_of(" \t\r\n"));
        line.erase(line.find_last_not_of(" \t\r\n") + 1);
        if (line.empty() || line[0] == '#') continue;

        // May contain affinity on the same line: "1ABC 6.5"
        std::istringstream lss(line);
        std::string pdb_code;
        float affinity = -1.0f;
        lss >> pdb_code;
        if (lss >> affinity) {} // optional

        if (pdb_code.size() == 4) {
            auto entry = prepare_pdb_entry(pdb_code, "custom_pdb_list", affinity);
            entries.push_back(std::move(entry));
        }
    }

    std::cout << tui::mint() << "  Prepared " << tui::reset() << entries.size() << " entries\n";
    return entries;
}

// =============================================================================
// Run: dock all entries and compute metrics
// =============================================================================

BenchmarkReport DatasetRunner::run(const std::vector<DatasetEntry>& entries,
                                    const DockingConfig& config) {
    BenchmarkReport report;
    if (entries.empty()) return report;

    report.dataset_name = entries.front().source;
    report.total_systems = static_cast<int>(entries.size());

    // Re-snapshot protocol knobs at run() entry so long-lived runners pick up
    // env changes after construction (chunk 1 only snapshotted the ctor).
    protocol_cfg_ = flexaids::ProtocolConfig::from_env();
    cf_window_selector_ = protocol_cfg_.cf_window_selector;
    cluster_member_emit_ = protocol_cfg_.cluster_member_emit;

    // ── Clustering algorithm override ─────────────────────────────────────
    // FLEXAIDDS_USE_DP=1  → use Density Peak (DP) clustering instead of the
    // default CF.  DP elects the highest-density region as cluster head
    // (OUTPUT_CLUSTER_CENTER=true in DensityPeak_Cluster.cpp) which is more
    // representative of the fitness landscape than the lowest-CF outlier.
    const std::string effective_clustering_algo =
        protocol_cfg_.use_dp ? "DP" : config.clustering_algorithm;
    if (effective_clustering_algo != config.clustering_algorithm) {
        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " FLEXAIDDS_USE_DP=1 → clustering_algorithm overridden to DP\n";
    }

    // ── Locate FlexAIDdS docking binary ─────────────────────────────────
    // The benchmark runner is not the docking engine.  Abort if the real
    // FlexAID/FlexAIDdS executable cannot be resolved; otherwise launcher
    // failures become bogus 0% success-rate reports.
    std::string flexaidds_bin;
    std::vector<std::string> candidates;
    if (const char* env_bin = std::getenv("FLEXAIDDS_BINARY")) {
        candidates.emplace_back(env_bin);
    }
    if (const char* env_build = std::getenv("FLEXAIDDS_BUILD")) {
        candidates.emplace_back(std::string(env_build) + "/FlexAIDdS");
        candidates.emplace_back(std::string(env_build) + "/FlexAID");
    }
    if (const char* env_repo = std::getenv("FLEXAIDDS_REPO")) {
        candidates.emplace_back(std::string(env_repo) + "/build/FlexAIDdS");
        candidates.emplace_back(std::string(env_repo) + "/build/FlexAID");
        candidates.emplace_back(std::string(env_repo) + "/BIN/FlexAIDdS");
        candidates.emplace_back(std::string(env_repo) + "/BIN/FlexAID");
    }

    std::error_code cwd_ec;
    fs::path cwd = fs::current_path(cwd_ec);
    if (!cwd_ec) {
        candidates.emplace_back((cwd / "FlexAIDdS").string());
        candidates.emplace_back((cwd / "FlexAID").string());
        candidates.emplace_back((cwd / "build" / "FlexAIDdS").string());
        candidates.emplace_back((cwd / "build" / "FlexAID").string());
        if (cwd.has_parent_path()) {
            fs::path parent = cwd.parent_path();
            candidates.emplace_back((parent / "build" / "FlexAIDdS").string());
            candidates.emplace_back((parent / "build" / "FlexAID").string());
            candidates.emplace_back((parent / "BIN" / "FlexAIDdS").string());
            candidates.emplace_back((parent / "BIN" / "FlexAID").string());
        }
    }

    for (const auto& c : candidates) {
        if (!c.empty() && fs::exists(c) && !fs::is_directory(c)) {
            flexaidds_bin = c;
            break;
        }
    }
    if (flexaidds_bin.empty()) {
        // This check fires AFTER receptor preparation, ligand perception and
        // binding-site resolution have run. The resulting trail looks like a
        // docking failure and is not one, so the message has to carry enough
        // to short-circuit that reading: say that nothing was docked, and
        // name every path that was tried.
        //
        // It does NOT claim preparation succeeded. prepare_pdb_entry() leaves
        // entry.ligand_path empty on a failed extract and only emits [WARN],
        // so a run can reach here with some entries unprepared. Asserting
        // success here would be a false statement of exactly the kind these
        // guards exist to remove.
        std::string msg =
            "No FlexAID/FlexAIDdS docking executable found.\n"
            "  NOTE: this is a launcher failure, not a docking failure. No\n"
            "  target was docked and no result is implied by the receptor prep,\n"
            "  ligand perception or site resolution logged above -- check those\n"
            "  for [WARN] lines separately, they are not vouched for here.\n";
        if (candidates.empty()) {
            msg += "  no candidate paths were generated (FLEXAIDDS_BINARY, "
                   "FLEXAIDDS_BUILD and FLEXAIDDS_REPO are all unset, and the "
                   "working directory could not be read).\n";
        } else {
            msg += "  tried, in order:\n";
            for (const auto& c : candidates) {
                const bool present = !c.empty() && fs::exists(c);
                msg += "    " + std::string(present ? "[is a directory] " : "[absent] ")
                     + c + "\n";
            }
        }
        msg += "  Set FLEXAIDDS_BINARY to the docking executable, or place "
               "FlexAID/FlexAIDdS in FLEXAIDDS_BUILD.";
        throw std::runtime_error(msg);
    }

    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Using docking binary: " << flexaidds_bin << "\n";
    // Layer 1: log BenchmarkMode for provenance
    {
        const char* mode_label =
            (config.mode == BenchmarkMode::ORACLE_CEILING)       ? "oracle-ceiling" :
            (config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK) ? "defined-cleft-redock" :
            (config.mode == BenchmarkMode::AUTONOMOUS)           ? "autonomous" :
                                                                   "unset (env-var)";
        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " BenchmarkMode:    " << mode_label << "\n";
    }

    // Argv-only hash helpers — no shell (security harden from main).
    auto md5_of = [](const std::string& path) -> std::string {
        if (path.empty() || !fs::exists(path) || !is_safe_exec_path(path)) return "";
        std::string t = run_argv_first_token({"md5", "-q", path});
        if (t.empty()) t = run_argv_first_token({"md5sum", path});
        return t;
    };

    // ── RUN_RECEIPT.json + legacy provenance.json ─────────────────────────
    // Align with C0 iCloud launch scripts: matrix/binary hashes, GA knobs,
    // mode, seed flags, and a full ProtocolConfig JSON snapshot. Best-effort:
    // failure here must not block docking.
    {
        auto sha256_of = [](const std::string& path) -> std::string {
            if (path.empty() || !fs::exists(path) || !is_safe_exec_path(path)) return "";
            std::string t = flexaids::posebust::sha256_file(path);
            if (t.empty()) t = run_argv_first_token({"shasum", "-a", "256", path});
            if (t.empty()) t = run_argv_first_token({"sha256sum", path});
            return t;
        };

        std::string matrix_path;
        if (!protocol_cfg_.data_dir.empty()) {
            std::string cand = protocol_cfg_.data_dir + "/MC_st0r5.2_6.dat";
            if (fs::exists(cand)) matrix_path = cand;
        }
        if (matrix_path.empty()) {
            std::string bin_dir = flexaidds_bin;
            auto slash = bin_dir.rfind('/');
            if (slash != std::string::npos) bin_dir = bin_dir.substr(0, slash);
            const std::string staged = bin_dir + "/MC_st0r5.2_6.dat";
            const std::string source = bin_dir + "/../WRK/MC_st0r5.2_6.dat";
            if (fs::exists(staged)) matrix_path = staged;
            else if (fs::exists(source)) matrix_path = source;
        }

        const char* receipt_mode_label =
            (config.mode == BenchmarkMode::ORACLE_CEILING)       ? "oracle-ceiling" :
            (config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK) ? "defined-cleft-redock" :
            (config.mode == BenchmarkMode::AUTONOMOUS)           ? "autonomous" :
                                                                   "unset";


        // Mode forces seed_elitism regardless of env for oracle vs production.
        // UNSET is the CLI default for claim canaries (seed_fraction always 0.0
        // above): leave seed_elitism ON and INI-election confounds genuine RMSD.
        bool receipt_seed_elitism = protocol_cfg_.seed_elitism;
        if (config.mode == BenchmarkMode::ORACLE_CEILING) receipt_seed_elitism = true;
        if (config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK ||
            config.mode == BenchmarkMode::AUTONOMOUS ||
            config.mode == BenchmarkMode::UNSET) {
            receipt_seed_elitism = false;
        }

        flexaids::RunReceiptInput receipt;
        receipt.run_id = report.dataset_name.empty()
            ? fs::path(config.output_dir).filename().string()
            : report.dataset_name;
        if (receipt.run_id.empty()) receipt.run_id = "dataset_run";
        receipt.started_utc = flexaids::utc_now_iso8601();
        receipt.output = config.output_dir;
        receipt.dataset = report.dataset_name;
        receipt.mode = receipt_mode_label;
        receipt.temperature_K = static_cast<double>(config.temperature);
        receipt.pop = config.ga_population;
        receipt.gen = config.ga_generations;
        receipt.restarts = std::max(1, protocol_cfg_.restarts);
        receipt.seed_base = protocol_cfg_.seed_base;
        receipt.seed_elitism = receipt_seed_elitism;
        receipt.matrix_path = matrix_path;
        receipt.matrix_md5 = md5_of(matrix_path);
        receipt.matrix_sha256 = sha256_of(matrix_path);
        receipt.binary_path = flexaidds_bin;
        receipt.binary_sha256 = sha256_of(flexaidds_bin);
        receipt.git_commit = run_argv_first_token({"git", "rev-parse", "HEAD"});
        receipt.oracle_site_dir = protocol_cfg_.oracle_site_dir;
        receipt.oracle_site_dir_set = !protocol_cfg_.oracle_site_dir.empty();
        receipt.protocol = protocol_cfg_;

        // Self-path for runner_sha256 when available (benchmark_datasets / host).
#if defined(__APPLE__)
        {
            char self_path[4096];
            uint32_t size = sizeof(self_path);
            if (_NSGetExecutablePath(self_path, &size) == 0) {
                receipt.runner_path = self_path;
                receipt.runner_sha256 = sha256_of(receipt.runner_path);
            }
        }
#elif defined(__linux__)
        {
            std::error_code lec;
            auto self = fs::read_symlink("/proc/self/exe", lec);
            if (!lec) {
                receipt.runner_path = self.string();
                receipt.runner_sha256 = sha256_of(receipt.runner_path);
            }
        }
#endif

        // ── The roster this run is about to execute ────────────────────────
        // Recorded from `entries`, i.e. what the runner ENUMERATED after
        // preparation -- not from the code list it started with. Those two
        // differ whenever preparation drops a target, and the difference is
        // exactly what a receipt has to be able to show. The declared count
        // comes from the generated source record, so
        // executed_codes_count < declared_codes_count is visible in the receipt
        // without reading any log.
        {
            receipt.executed_codes.reserve(entries.size());
            for (const auto& e : entries) {
                std::string code = e.pdb_id;
                for (auto& ch : code) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                receipt.executed_codes.push_back(code);
            }
            // Sidecar first, then hash the sidecar: the digest is then over a
            // real file anyone can rehash with shasum, by the same code path as
            // matrix_sha256/binary_sha256, instead of an in-process digest of a
            // string nobody can see.
            const std::string codes_txt = config.output_dir + "/executed_codes.txt";
            {
                std::error_code mkec;
                fs::create_directories(config.output_dir, mkec);
                std::ofstream cf(codes_txt, std::ios::trunc);
                if (cf) {
                    for (const auto& c : receipt.executed_codes) cf << c << "\n";
                    cf.close();
                    receipt.executed_codes_file = codes_txt;
                    receipt.executed_codes_sha256 = sha256_of(codes_txt);
                } else {
                    std::cerr << "[WARN] Could not write executed_codes.txt to "
                              << config.output_dir << "; the receipt will carry the list "
                              << "but no sha256\n";
                }
            }
            // What that list CLAIMS to implement. Only datasets whose code list
            // is generated have a declared source; for the others the fields stay
            // empty and the validator reports NO_DECLARED_SOURCE rather than
            // inventing one.
            try {
                const auto& src = flexaids::generated::dataset_code_source(report.dataset_name);
                receipt.dataset_source_path = src.source_path;
                receipt.dataset_source_sha256 = src.source_sha256;
                receipt.dataset_source_provenance = src.provenance;
                receipt.dataset_source_primary = src.primary_source;
                receipt.declared_codes_count = src.count;
            } catch (const std::exception&) {
                // Not an error: astex_nonnative, dude37 and friends build their
                // rosters from tables that this codegen does not cover yet.
            }
        }

        if (flexaids::write_run_receipt(config.output_dir, receipt,
                                        /*also_write_provenance_json=*/true)) {
            std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Wrote RUN_RECEIPT.json + provenance.json → "
                      << config.output_dir << "\n";
        } else {
            std::cerr << "[WARN] Could not write RUN_RECEIPT.json to "
                      << config.output_dir << "\n";
        }
    }

    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Docking " << entries.size() << " entries ("
              << config.num_threads << " threads)...\n";

    // ── TargetServer: one per unique receptor ───────────────────────────
    // Group entries by receptor path so ligands sharing a receptor
    // feed into the same TargetServer.  This enables cross-ligand
    // competitive binding analysis: selectivity (K_a/K_b), grand Ξ,
    // and conformer population priors.
    // ── Process lifecycle guard ───────────────────────────────────────────
    // Owns all child FlexAIDdS processes.  Kills remaining children on scope
    // exit (normal return, exception, or stack unwinding from signal handler).
    proc_guard_ = std::make_unique<SubprocessGuard>();
    shutdown_requested_.store(false, std::memory_order_relaxed);

    // ── Signal handlers for graceful shutdown ──────────────────────────────
    // SIGINT (Ctrl+C) and SIGTERM trigger orderly shutdown:
    //   1. Set shutdown_requested_ flag → workers stop pulling new jobs
    //   2. kill_all() on proc_guard_ → SIGTERM all running FlexAIDdS children
    //   3. Thread pool joins → workers exit after current waitpid returns
    //   4. io_pipeline.stop() → flush pending I/O
    //   5. Partial report written with completed results so far

#ifndef _MSC_VER
    // Publish pointers for the signal handler before installing it.
    g_active_guard    = proc_guard_.get();
    g_active_shutdown = &shutdown_requested_;

    struct sigaction sa;
    sa.sa_handler = [](int) {
        // Async-signal-safe handler.  Uses only static/global pointers and
        // async-signal-safe calls (write, kill, raise, signal).
        static std::atomic<int> sigint_count{0};
        if (sigint_count.fetch_add(1) >= 1) {
            // Second Ctrl+C — user really wants out
            ::signal(SIGINT, SIG_DFL);
            ::raise(SIGINT);
            return;
        }
        if (g_active_shutdown) {
            g_active_shutdown->store(true, std::memory_order_relaxed);
        }
        // Fix C: do NOT call kill_all() from the signal handler.
        // Workers finish their current dock_one(), check shutdown_requested_,
        // exit the loop, and thread_pool.join() triggers ~SubprocessGuard()
        // which calls kill_all() to reap any orphaned children.
    };
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = 0;
    struct sigaction old_int, old_term, old_hup;
    ::sigaction(SIGINT,  &sa, &old_int);
    ::sigaction(SIGTERM, &sa, &old_term);
    ::sigaction(SIGHUP,  &sa, &old_hup);   // Fix A: catch terminal disconnect
#endif

    target_servers_.clear();
    {
        target::TargetConfig tcfg;
        tcfg.temperature_K = static_cast<double>(config.temperature);
        tcfg.default_conc_M = 1.0; // P3 default; per-ligand conc_M from yaml later

        for (const auto& entry : entries) {
            if (entry.receptor_path.empty()) continue;
            if (target_servers_.find(entry.receptor_path) == target_servers_.end()) {
                target_servers_[entry.receptor_path] =
                    std::make_unique<target::TargetServer>(tcfg);
            }
        }
    }
    if (!target_servers_.empty()) {
        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " TargetServer: "
                  << target_servers_.size() << " unique receptor(s), "
                  << entries.size() << " ligand(s)\n";
    }

    // Per-entry session handles (indexed same as entries)
    std::vector<target::DockingSession> sessions(entries.size());

    // ── Receptor grouping for grid reuse ──────────────────────────────────
    // Build an execution order that groups entries sharing the same receptor_path
    // consecutively.  This enables grid reuse: once the first ligand of a receptor
    // completes, subsequent ligands can skip grid regeneration by pointing to the
    // already-written .rrg file.
    //
    // The schedule maps execution slot → original entry index.
    // stable_sort preserves dataset order within each receptor group.
    const size_t n_entries = entries.size();
    std::vector<size_t> schedule(n_entries);
    std::iota(schedule.begin(), schedule.end(), 0);
    std::stable_sort(schedule.begin(), schedule.end(),
                     [&entries](size_t a, size_t b) {
                         return entries[a].receptor_path < entries[b].receptor_path;
                     });

    // ── Priority target queue: FLEXAIDDS_PRIORITY_TARGETS ─────────────────
    // Comma-separated PDB IDs moved to the front of the dispatch schedule via
    // stable_partition so they complete first.  Relative order within the
    // priority group and the remainder group is both preserved from the
    // receptor-grouped stable_sort above.
    // Example: FLEXAIDDS_PRIORITY_TARGETS=1HP0,1Q4G,1Q41
    {
        const char* prio_env = std::getenv("FLEXAIDDS_PRIORITY_TARGETS");
        if (prio_env && *prio_env) {
            std::set<std::string> prio_set;
            std::istringstream prio_ss(prio_env);
            std::string prio_tok;
            while (std::getline(prio_ss, prio_tok, ',')) {
                // trim whitespace
                prio_tok.erase(0, prio_tok.find_first_not_of(" \t"));
                auto prio_last = prio_tok.find_last_not_of(" \t");
                if (prio_last != std::string::npos) prio_tok.erase(prio_last + 1);
                // normalise to uppercase to match DatasetEntry::pdb_id convention
                for (char& c : prio_tok)
                    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                if (!prio_tok.empty()) prio_set.insert(prio_tok);
            }
            if (!prio_set.empty()) {
                std::stable_partition(schedule.begin(), schedule.end(),
                    [&](size_t entry_idx) {
                        return prio_set.count(entries[entry_idx].pdb_id) > 0;
                    });
                fprintf(stderr, "[PRIORITY] %zu priority target(s) moved to front: %s\n",
                        prio_set.size(), prio_env);
            }
        }
    }

    // Track completed receptors and their output prefix for grid reuse.
    // Key: receptor_path, Value: output prefix of the first completed run for that receptor.
    // Protected by grid_reuse_mtx because multiple workers may finish concurrently.
    std::mutex grid_reuse_mtx;
    std::map<std::string, std::string> receptor_completed_prefix;

    // Log cross-ligand sharing statistics.
    {
        std::map<std::string, size_t> receptor_counts;
        for (const auto& entry : entries) {
            if (!entry.receptor_path.empty()) {
                receptor_counts[entry.receptor_path]++;
            }
        }
        size_t multi_ligand_receptors = 0;
        size_t grid_reuse_eligible = 0;
        for (const auto& [rpath, count] : receptor_counts) {
            if (count > 1) {
                multi_ligand_receptors++;
                grid_reuse_eligible += (count - 1);  // first ligand generates, rest reuse
            }
        }
        if (multi_ligand_receptors > 0) {
            size_t est_mb_saved = grid_reuse_eligible * 200;  // ~200 MB per grid reload
            std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " Receptor sharing: "
                      << multi_ligand_receptors << " receptor(s) shared across "
                      << (grid_reuse_eligible + multi_ligand_receptors) << " ligands — "
                      << grid_reuse_eligible << " ~200 MB grid reloads avoidable ("
                      << est_mb_saved << " MB)\n";
        }
    }

    bench::Timer timer;
    timer.start();

    report.results.resize(entries.size());

    // ── Async I/O pipeline ─────────────────────────────────────────────────
    // Overlaps per-complex result writing with the next complex's docking.
    // Queue depth 4 keeps at most 4 pending I/O tasks; 2 background workers
    // drain the queue.  stop() is called after the docking loop to flush.
    AsyncPipeline io_pipeline(/*max_queue_depth=*/4, /*num_workers=*/2);
    io_pipeline.start();

    // ── Helper: dock one entry by schedule slot ───────────────────────────
    // Takes a schedule slot (0..n_entries-1) which is already sorted by
    // receptor_path so same-receptor entries are processed consecutively.
    // The schedule maps slot → original entry index.
    auto dock_one = [&](size_t slot) {
        const size_t idx = schedule[slot];
        const auto& entry = entries[idx];
        DockingResult result;
        result.pdb_id = entry.pdb_id;

        // ── TargetServer: create per-ligand session ─────────────────────
        target::DockingSession session;
        auto ts_it = target_servers_.find(entry.receptor_path);
        if (ts_it != target_servers_.end()) {
            session = ts_it->second->create_session(entry.pdb_id);
            session.conc_M = entry.conc_M;  // P3: per-ligand conc from entry (yaml or hardcoded)
        }
        sessions[idx] = session;

        if (entry.receptor_path.empty() || entry.ligand_path.empty()) {
            result.success = false;
            result.rmsd_to_crystal = -1.0f;
            result.rmsd_fail_reason = "input_missing";
            report.results[idx] = result;
            return;
        }

        if (!fs::exists(entry.receptor_path) || !fs::exists(entry.ligand_path)) {
            std::cerr << "  [WARN] Missing file for " << entry.pdb_id
                      << ": rec=" << entry.receptor_path
                      << " lig=" << entry.ligand_path << "\n";
            result.success = false;
            result.rmsd_to_crystal = -1.0f;
            result.rmsd_fail_reason = "input_missing";
            report.results[idx] = result;
            return;
        }

        const std::string rmsd_reference_path =
            !entry.rmsd_reference_path.empty()
                ? entry.rmsd_reference_path
                : entry.ligand_path;

        // Per-target output directory (resolved before the skip check so both
        // paths — cached and fresh — share the same variable definitions)
        std::string out_dir    = config.output_dir + "/" + entry.pdb_id;
        std::string out_prefix = out_dir + "/" + entry.pdb_id;
        std::string stdout_path = out_dir + "/stdout.log";

        // ── Multi-restart pooling (FLEXAIDDS_RESTARTS=N) ─────────────────────
        // Run the GA N independent times per target using different random seeds.
        // All emitted pose PDBs are pooled before Fix B cluster selection, directly
        // expanding the oracle ceiling by exploiting run-to-run variance without
        // any changes to GA internals.  Restart 0 always uses the canonical out_dir
        // / out_prefix for backward compatibility with cached single-run results.
        // v58 default: consensus-5r (v50b proved +2% vs single-run v55).
        // FLEXAIDDS_RESTARTS via protocol_cfg_ (ProtocolConfig::from_env).
        const int n_restarts = std::max(1, protocol_cfg_.restarts);
        std::vector<std::string> all_prefixes;  // populated by exec_dock loop below

        // ── Grid reuse: check if a prior same-receptor run left a grid file ──
        // Look up the completed prefix for this receptor.  If found, check for
        // a .rrg (grid) file in that output directory.  When present, the JSON
        // config will include a "grid_file" field so FlexAIDdS can skip grid
        // regeneration and reload the existing grid (~200 MB, ~2-5 s saved).
        std::string reusable_grid_path;
        if (!entry.has_cleft_spheres()) {
            std::lock_guard<std::mutex> lock(grid_reuse_mtx);
            auto reuse_it = receptor_completed_prefix.find(entry.receptor_path);
            if (reuse_it != receptor_completed_prefix.end()) {
                // The prior run's prefix — try .rrg (standard grid format)
                std::string candidate_rrg = reuse_it->second + ".rrg";
                if (fs::exists(candidate_rrg)) {
                    reusable_grid_path = candidate_rrg;
                } else {
                    // Also check _0.rrg suffix (FlexAID per-generation grid naming)
                    candidate_rrg = reuse_it->second + "_0.rrg";
                    if (fs::exists(candidate_rrg)) {
                        reusable_grid_path = candidate_rrg;
                    }
                }
            }
        }
        if (!reusable_grid_path.empty()) {
            std::cerr << "  [GRID-REUSE] " << entry.pdb_id
                      << " reusing grid from " << reusable_grid_path << "\n";
        }

        // ── Skip-if-complete check ───────────────────────────────────────
        // A run is complete when its output dir contains either a successful
        // per-complex result.csv row or >=1 clustered pose PDB with a non-empty
        // stdout.log. The CSV path matters for resumed campaigns because some
        // historical successful runs wrote result.csv but no *_mode_/*.pdb pose
        // artifact matching the older predicate.
        // FLEXAIDDS_IGNORE_CACHE=1 forces re-run regardless of cached result.csv.
        // Use when the binary or scoring parameters changed between runs so stale
        // cached results from a different binary are not silently reused.
        const bool ignore_cache = protocol_cfg_.ignore_cache;
        bool skip = false;
        bool cached_csv_success = false;
        float cached_csv_best_score = 0.0f;
        float cached_csv_predicted_dg = 0.0f;
        bool cached_csv_has_free_energy = false;
        bool cached_csv_cf_fallback = true;
        int cached_csv_num_poses = 0;
        int cached_docking_exit_code = -1;
        bool cached_docking_completed = false;
        double cached_csv_wall_time_s = 0.0;
        if (!ignore_cache && config.skip_completed && fs::exists(out_dir)) {
            int cached_poses = 0;
            try {
                for (const auto& f : fs::directory_iterator(out_dir)) {
                    const std::string fname = f.path().filename().string();
                    if ((fname.find("_mode_") != std::string::npos ||
                         fname.find("_cluster_") != std::string::npos) &&
                        fname.size() > 4 &&
                        fname.substr(fname.size() - 4) == ".pdb") {
                        ++cached_poses;
                    }
                }
            } catch (...) {}

            const std::string result_csv_path = out_dir + "/result.csv";
            try {
                // Inside a try, so this was never an abort risk -- converted
                // anyway so the invariant for this file is the simple one
                // ("no throwing file_size here") rather than one that depends
                // on a surrounding try block staying where it is.
                if (flexaids::fs_safe::file_size_or(result_csv_path) > 0) {
                    std::ifstream csv(result_csv_path);
                    std::string header;
                    std::string row;
                    if (std::getline(csv, header) && std::getline(csv, row)) {
                        std::vector<std::string> cells;
                        std::stringstream ss(row);
                        std::string cell;
                        while (std::getline(ss, cell, ',')) {
                            while (!cell.empty() &&
                                   (cell.back() == '\r' || cell.back() == '\n' ||
                                    cell.back() == ' ' || cell.back() == '\t')) {
                                cell.pop_back();
                            }
                            while (!cell.empty() &&
                                   (cell.front() == ' ' || cell.front() == '\t')) {
                                cell.erase(cell.begin());
                            }
                            cells.push_back(cell);
                        }
                        std::vector<std::string> headers;
                        {
                            std::stringstream hs(header);
                            std::string hcell;
                            while (std::getline(hs, hcell, ',')) {
                                while (!hcell.empty() &&
                                       (hcell.back() == '\r' || hcell.back() == '\n' ||
                                        hcell.back() == ' ' || hcell.back() == '\t')) {
                                    hcell.pop_back();
                                }
                                while (!hcell.empty() &&
                                       (hcell.front() == ' ' || hcell.front() == '\t')) {
                                    hcell.erase(hcell.begin());
                                }
                                headers.push_back(hcell);
                            }
                        }
                        auto cell_for = [&](const std::string& name) -> std::string {
                            for (size_t i = 0; i < headers.size() && i < cells.size(); ++i) {
                                if (headers[i] == name) return cells[i];
                            }
                            return std::string();
                        };
                        auto parse_int_cell = [&](const std::string& name, int fallback) -> int {
                            const std::string v = cell_for(name);
                            if (v.empty() || v == "NA") return fallback;
                            try { return std::stoi(v); } catch (...) { return fallback; }
                        };
                        auto parse_float_cell = [&](const std::string& name, float fallback) -> float {
                            const std::string v = cell_for(name);
                            if (v.empty() || v == "NA") return fallback;
                            try { return std::stof(v); } catch (...) { return fallback; }
                        };
                        auto parse_double_cell = [&](const std::string& name, double fallback) -> double {
                            const std::string v = cell_for(name);
                            if (v.empty() || v == "NA") return fallback;
                            try { return std::stod(v); } catch (...) { return fallback; }
                        };
                        const std::string success_cell = cell_for("success");
                        cached_csv_success =
                            success_cell == "1" || success_cell == "true" || success_cell == "True";
                        cached_csv_best_score = parse_float_cell("best_score", 0.0f);
                        cached_csv_predicted_dg = parse_float_cell("predicted_dG", 0.0f);
                        {
                            const std::string hf = cell_for("has_free_energy");
                            cached_csv_has_free_energy =
                                hf == "1" || hf == "true" || hf == "True";
                            const std::string cfb = cell_for("cf_fallback");
                            if (!cfb.empty()) {
                                cached_csv_cf_fallback =
                                    cfb == "1" || cfb == "true" || cfb == "True";
                            } else {
                                cached_csv_cf_fallback = !cached_csv_has_free_energy;
                            }
                        }
                        cached_csv_num_poses = parse_int_cell("num_poses", 0);
                        result.matrix_md5 = cell_for("matrix_md5");
                        cached_csv_wall_time_s = parse_double_cell("wall_time_s", 0.0);
                        // A pose or stale success flag does not witness a child
                        // exit. Legacy cache rows remain explicitly unwitnessed.
                        cached_docking_exit_code = docking_exit_code_or_unknown(cell_for("docking_exit_code"));
                        const auto completed = cell_for("docking_completed");
                        cached_docking_completed = completed == "1" || completed == "true" || completed == "True";
                    }
                }
            } catch (...) {
                cached_csv_success = false;
            }

            const bool cached_stdout = flexaids::fs_safe::file_size_or(stdout_path) > 0;
            const bool cached_csv_complete = (cached_csv_num_poses > 0) || cached_csv_success;
            if (cached_csv_complete || (cached_poses > 0 && cached_stdout)) {
                skip = true;
                std::cerr << "  [CACHED] " << entry.pdb_id << " -- "
                          << (cached_csv_complete ?
                              "result.csv with " + std::to_string(cached_csv_num_poses) + " pose(s)" :
                              std::to_string(cached_poses) + " pose artifact(s)")
                          << " already on disk, skipping\n";
            }
        }

        // Cached execution status is read separately from its receipt; the
        // initial value of ret must not manufacture a successful child exit.
        int ret = 0;

        if (!skip) {
            ensure_dir(out_dir);

            // ── Eval-budget scaling ──────────────────────────────────────────────
            // GA search space grows by one dimension per rotatable bond.  The
            // engine's parameter vector is 4 (rigid body: 3 trans + 1 rotation)
            // + fdih (one gene per perceived rotatable bond).  Keeping n_gen fixed
            // at 500 for a 14-gene ligand (fdih=10) gives 2.5× fewer evals per
            // dimension than for a rigid 4-gene ligand — which is exactly what the
            // v18 rigid-vs-flex oracle gap (2.4% vs 1.2%) measured empirically.
            // Scale: n_gen = ga_generations * ceil(n_genes / 4).
            // force_rigid suppresses dihedral DoF → use fdih=0.
            const int fdih_est = config.force_rigid
                                 ? 0
                                 : count_rotatable_bonds_sdf(entry.ligand_path);
            // Ring pucker (LigandRingFlex Phase 2) adds DoF via a side-channel
            // gene that does NOT pass through FA->npar — so fold its DoF into the
            // budget scaling input here, but only when ring flex is enabled.
            const int   ring_dof_est =
                protocol_cfg_.ring_flex
                ? count_ring_pucker_dof_sdf(entry.ligand_path) : 0;
            const int n_genes  = 4 + fdih_est + ring_dof_est;

            // ── Lever 1 (v50): dihedral eval-budget scaling ──────────────────
            // Contract (normative for claim runs — agents: do not invert this):
            //   **Modulate POPULATION (chromosomes), keep GENERATIONS fixed.**
            // High-DoF ligands need more initial diversity H(X), not longer
            // trajectories. Scaling n_gen is legacy and forbidden for new claim
            // campaigns (mode 0). Base CLI pop×gen is the *base*, not the ceiling.
            //
            // Gated by FLEXAIDDS_EVAL_SCALE_DIHEDRAL (ProtocolConfig):
            //   1 (default) = pop-scale by DoF; n_gen fixed at base
            //   0           = legacy gen-scale ceil(n_genes/4) — NOT for claim runs
            //   -1 / "off"  = fixed pop+gen — oracle-ceiling restore only
            //
            // Anti-pattern: --ga-population 1000 --ga-generations 6000 plus
            // EVAL_SCALE_DIHEDRAL=-1 freezes the budget and disables pop modulation.
            const int eval_scale_mode = protocol_cfg_.eval_scale_dihedral;
            const int   n_flex_bonds   = fdih_est;
            const int   n_gen_base     = config.ga_generations;
            const int   pop_base       = config.ga_population;
            int n_gen_scaled           = n_gen_base;  // generations fixed at base
            int pop_scaled             = pop_base;    // population scaled by DoF
            if (eval_scale_mode > 0) {
                // ── Population-based eval scaling (chromosome / diversity axis) ──
                // Rationale: GA search-space dimensionality grows with n_flex_bonds.
                // Fixed small populations collapse early; scaling POPULATION raises
                // initial Shannon entropy over genes so multi-basin ligands explore
                // more hypotheses. Generations stay at n_gen_base (depth fixed).
                // Total evals grow with pop_eff (not iso-budget); that is intentional.
                //
                // Scale: pop_effective = pop_base × max(1, n_flex_bonds / 4)
                //        n_gen stays at n_gen_base (no generation inflation)
                const float dihedral_scale =
                    std::max(1.0f, static_cast<float>(n_flex_bonds) / 4.0f);
                pop_scaled = static_cast<int>(
                    std::lround(static_cast<double>(pop_base) * dihedral_scale));
                fprintf(stderr,
                        "[EVAL-SCALE] %s: n_flex_bonds=%d pop_base=%d pop_effective=%d n_gen=%d\n",
                        entry.pdb_id.c_str(), n_flex_bonds, pop_base, pop_scaled, n_gen_scaled);
            } else if (eval_scale_mode == 0) {
                // LEGACY: generation inflation — not for three-engine / TIER-1 claim.
                n_gen_scaled = n_gen_base * ((n_genes + 3) / 4);  // legacy ceil(n_genes/4)
            } else {
                // mode < 0: fixed budget (v43 / oracle-ceiling restore)
                fprintf(stderr,
                        "[EVAL-SCALE] %s: FIXED pop=%d n_gen=%d (no DoF scaling)\n",
                        entry.pdb_id.c_str(), pop_scaled, n_gen_scaled);
            }

            // ── v27 high-DoF budget scaling (FLEXAIDDS_BUDGET_SCALE via ProtocolConfig) ──
            // High-DoF ligands (n_genes >= 14): extra POPULATION multiplier only
            // (generations still fixed). Not a generation budget multiplier.
            const bool budget_scale_on = protocol_cfg_.budget_scale;
            double budget_scale_factor = 1.0;
            if (budget_scale_on && n_genes >= 14) {
                budget_scale_factor = std::max(1.0,
                                               static_cast<double>(n_genes) / 7.0);
                pop_scaled = static_cast<int>(
                    std::lround(static_cast<double>(pop_scaled) * budget_scale_factor));
            }
            fprintf(stderr, "[EVAL-BUDGET] %s: fdih=%d ring_dof=%d n_genes=%d budget_scale=%.3f n_gen=%d pop=%d\n",
                    entry.pdb_id.c_str(), fdih_est, ring_dof_est, n_genes, budget_scale_factor, n_gen_scaled, pop_scaled);

            // ── Multi-restart loop ──────────────────────────────────────────
            // Restart 0 uses the canonical out_dir/out_prefix.  Restarts 1+
            // write to out_dir/r<ri>/ subdirs with per-restart seeds so each GA
            // run explores a different region of conformational space.
            //
            // ── Parallel restarts (FLEXAIDDS_PARALLEL_RESTARTS, default ON) ──
            // When n_restarts > 1 and FLEXAIDDS_PARALLEL_RESTARTS != 0, all
            // restart configs are written sequentially (fast, disk-bound), then
            // all GA processes are forked simultaneously.  They run in parallel
            // sharing the per-target CPU budget already divided among workers
            // (omp_per_worker above).  Wall-clock time collapses from
            //   n_restarts x T_dock  ->  max(T_dock_r0, T_dock_r1, ...)
            // which is ~3x speedup for the default FLEXAIDDS_RESTARTS=3.
            // Set FLEXAIDDS_PARALLEL_RESTARTS=0 to revert to sequential mode.
            bool parallel_restarts = protocol_cfg_.parallel_restarts && (n_restarts > 1);
            // Fall back to sequential if proc_guard_ unavailable (no PID tracking).
            if (!proc_guard_) parallel_restarts = false;

            struct RestartPid {
                pid_t pid;
                int   ri;
                std::chrono::steady_clock::time_point launch_t;
                int   ret{-1};       ///< exit code, filled in at reap time
                bool  reaped{false}; ///< guards against double-waiting a pid
            };
            std::vector<RestartPid> par_pids;
            auto par_wall_start = std::chrono::steady_clock::now();

            // Reap one restart child. Each restart keeps its OWN full
            // per_job_timeout_s budget, measured from ITS OWN fork — identical
            // to the unthrottled drain loop. Idempotent: safe to call again
            // from the final drain after the launch window already reaped it.
            auto reap_restart = [&](RestartPid& rp) {
                if (rp.reaped) return;
                int ri_ret = -1;
                if (rp.pid > 0) {
                    auto elapsed_s = static_cast<int>(
                        std::chrono::duration_cast<std::chrono::seconds>(
                            std::chrono::steady_clock::now() - rp.launch_t).count());
                    int remaining = std::max(1,
                        config.per_job_timeout_s - elapsed_s);
                    ri_ret = proc_guard_->wait_with_timeout(rp.pid, remaining);
                }
                rp.ret    = ri_ret;
                rp.reaped = true;
            };

            // ── Sliding launch window (CPU-oversubscription fix) ─────────────
            // par_max_inflight < 0 = not yet resolved (needs omp_per_worker,
            // which is computed further down inside the loop body).
            // par_reap_cursor = FIFO index of the next entry to reap for a slot.
            int    par_max_inflight = -1;
            size_t par_reap_cursor  = 0;

            for (int ri = 0; ri < n_restarts; ri++) {
                const std::string ri_dir    = (ri == 0) ? out_dir
                    : (out_dir + "/r" + std::to_string(ri));
                const std::string ri_prefix = (ri == 0) ? out_prefix
                    : (ri_dir + "/" + entry.pdb_id);
                if (ri > 0) ensure_dir(ri_dir);

            // Generate per-target JSON config for FlexAIDdS
            std::string config_path = ri_dir + "/dock_config.json";
            // P7: opt-in fine sampling grid (FLEXAIDDS_FINE_GRID=1) — halve the
            // rotation step (5->2.5 deg) and tighten torsion/side-chain steps.
            // Emitted into the optimization block below so the arm is greppable.
            std::string opt_extra;
            if (protocol_cfg_.fine_grid) {
                opt_extra = ",\n    \"angle_step\": 2.5,"
                            "\n    \"dihedral_step\": 5.0,"
                            "\n    \"flexible_step\": 5.0";
            }
            // Lever 2 (v25b): VCT scoring-fix knobs, runner-tunable so the
            // r0-decay sweep and contact-count normalization A/B reuse the same
            // engine binary (the engine reads both keys from dock_config.json).
            //   FLEXAIDDS_VCT_R0=<float>  override the exp(-r/r0) decay length.
            //     P9 set this to 4.0 which crushed CF.com to the noise floor
            //     (1LPZ com -1.3, total CF -3.8) — the orientation-independent
            //     SAS baseline (~-104) then dominates and the GA landscape goes
            //     flat (population collapses to the seed clone). A gentler decay
            //     (7.0) restores the com gradient relative to the SAS floor.
            //   FLEXAIDDS_VCT_NORM=1      emit vct_normalize_contacts:true →
            //     engine divides CF.com by the contact count (intensive score),
            //     targeting the deep-com-on-wrong-pose (over-burial) subtype.
            // v70: restored P9 default 4.0 → 7.0.  The v69 r0=4.0 revert was a net
            // regression (79/85 vs v68's 82/85); r0=7.0 was better for the full
            // set, so we keep it (env FLEXAIDDS_VCT_R0 still overrides).
            const double vct_r0 = protocol_cfg_.vct_r0;
            const bool vct_norm = protocol_cfg_.vct_normalize_contacts;
            const double vct_entropy_w = protocol_cfg_.vct_entropy_weight;
            // tENCoM ligand vibrational entropy weight. Was a hardcoded 0.0 in
            // the emit below, which made the campaign's own entropy channel
            // unreachable through this harness: measured 0 of 4000 emitted
            // configs with a nonzero value, 0 drivers setting it. Now sourced
            // from ProtocolConfig like every other scoring knob, DEFAULT 0.0,
            // so with FLEXAIDDS_TENCOM_WEIGHT unset the emitted JSON is byte-
            // identical to before and ic2cf.cpp:29 still skips the ANM.
            const double tencom_w = protocol_cfg_.tencom_weight;
            // THE RUNNER NO LONGER IMPOSES THE ENGINE'S SCORING DEFAULTS.
            //
            // Until this change the emitted config ALWAYS carried hbond_enabled,
            // hbond_search_enabled, hbond_rank_enabled and sas_weight, so every
            // dock ran under settings this file chose rather than the engine's
            // own defaults.  Two consequences, both bad.  An A/B across those
            // defaults ran two identical arms and could not fail, whatever the
            // engine shipped.  And no stored benchmark number was a measurement
            // of the engine as configured: each was a measurement under the
            // settings imposed here.  Those numbers are not wrong; they are
            // explicitly what they always were, and nothing restates them.
            //
            // The four keys are now written ONLY when a sweep asks for one by
            // environment variable.  An ordinary run emits none of them, the
            // engine's compiled defaults govern, and an A/B across them is live.
            //
            // COUPLED TO #572, WHICH MUST LAND FIRST OR TOGETHER WITH THIS.
            // With #572's restored defaults (hbond true / sas 0.40) omitting the
            // keys reproduces exactly what this file used to write, so results
            // do not move.  WITHOUT #572 the engine's defaults are hbond false /
            // sas 1.0 -- the pre-v122 regression described next -- and every
            // benchmark silently runs under it.
            //
            // Why 0.40 / true are the values a sweep should reach for: the v122
            // flip to 1.0 / false (152426c59) collapsed genuine top-1 from 52.2%
            // to 6%.  At sas_weight=1.0 the SAS penalty dominates CF, so the
            // crystal pose scores worse than shallow decoys (native CF.sas
            // 100-190 vs 25-65 for the elected GA pose) and the GA is driven out
            // of the native basin.
            double sas_weight = 0.40;
            bool sas_weight_explicit = false;
            if (const char* env_sas = std::getenv("FLEXAIDDS_SAS_WEIGHT")) {
                sas_weight = std::atof(env_sas);
                sas_weight_explicit = true;
                std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " FLEXAIDDS_SAS_WEIGHT=" << sas_weight
                          << " (overriding the engine default)\n";
            }
            bool hbond_rank = true;
            bool hbond_rank_explicit = false;
            if (const char* env_hbr = std::getenv("FLEXAIDDS_HBOND_RANK")) {
                hbond_rank = (std::atoi(env_hbr) != 0);
                hbond_rank_explicit = true;
                std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " FLEXAIDDS_HBOND_RANK="
                          << (hbond_rank ? "1" : "0") << " (overriding the engine default)\n";
            }
            // Each fragment is a whole JSON line carrying its own trailing comma,
            // or the empty string.  Emitting them inside the chain below keeps the
            // object valid whether or not a sweep asked for the key.
            std::string sas_weight_json;
            if (sas_weight_explicit) {
                std::ostringstream sw_os;
                sw_os << "    \"sas_weight\": " << sas_weight << ",\n";
                sas_weight_json = sw_os.str();
            }
            std::string hbond_rank_json;
            if (hbond_rank_explicit) {
                hbond_rank_json = std::string("    \"hbond_rank_enabled\": ")
                                + (hbond_rank ? "true" : "false") + ",\n";
            }
            // Coarse-init grid resolution (Å). Configurable per-target via env so
            // tight/deep pockets (e.g. 1K3U) can use a finer scan without touching
            // other targets. Floor at 0.5 Å to bound the scan cost.
            float grid_step = 3.0f;
            if (const char* gs_env = std::getenv("FLEXAIDDS_COARSE_GRID_STEP")) {
                grid_step = std::max(0.5f, static_cast<float>(std::atof(gs_env)));
                std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset() << " FLEXAIDDS_COARSE_GRID_STEP=" << grid_step
                          << " (default 3.0)\n";
            }
            {
                // Opt-in receptor side-chain flexibility. 0 = off, which reproduces
                // every arm run before this feature existed.
                int autoflex_max = 0;
                bool autoflex_metal_shrink = false;
                if (const char* ms = std::getenv("FLEXAIDDS_AUTOFLEX_METAL_SHRINK")) {
                    autoflex_metal_shrink = (ms[0] == '1');
                }
                bool scored_only = false;
                if (const char* so = std::getenv("FLEXAIDDS_SCORED_ONLY")) {
                    scored_only = (so[0] == '1');
                }
                // ── RECEPTOR CONFORMATIONAL STRAIN (default OFF) ──────────────
                // ENGINE CHANGE IMPLIES HARNESS CHANGE. The engine reads
                // FLEXAIDDS_RECEPTOR_STRAIN (LIB/receptor_strain.h) and each
                // FlexAIDdS subprocess INHERITS this process's environment (see
                // the OMP_NUM_THREADS note further down), so the variable does
                // reach the engine. What was missing in at least eight past
                // features was the RECORD: the per-case dock_config.json is the
                // artifact a reader greps months later to find out which arm a
                // cell actually ran. Echo it there, and say so on stdout.
                // Named *_on so it can never shadow the flexaids::receptor_strain
                // namespace if a future include pulls receptor_strain.h in here.
                const bool receptor_strain_on =
                    flexaids::env_bool("FLEXAIDDS_RECEPTOR_STRAIN", false);
                double receptor_strain_T = 298.15;
                if (const char* rst = std::getenv("FLEXAIDDS_RECEPTOR_STRAIN_T")) {
                    const double v = std::atof(rst);
                    if (v > 1.0 && v < 1000.0) receptor_strain_T = v;
                }
                if (receptor_strain_on) {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_RECEPTOR_STRAIN=1 T=" << receptor_strain_T
                              << " K (default OFF; reported as REMARK CF.strain, NOT summed into CF.app)\n";
                }
                if (const char* afx = std::getenv("FLEXAIDDS_AUTOFLEX_MAX")) {
                    autoflex_max = std::atoi(afx);
                    if (autoflex_max < 0) autoflex_max = 0;
                }
                // ── WALL-CAP MODE (default "legacy") ───────────────────────────
                // ENGINE CHANGE IMPLIES HARNESS CHANGE. The engine reads
                // FLEXAIDDS_WAL_CAP_MODE / FLEXAIDDS_WAL_CAP_FLEX in
                // LIB/vcfunction.cpp, and each FlexAIDdS subprocess inherits this
                // process's environment, so the value does reach it. What was
                // missing in past features was the RECORD: dock_config.json is the
                // artifact a reader greps months later to find out which arm a cell
                // actually ran. config_parser does not consume these keys (it
                // ignores unknown ones, same as force_rigid / receptor_strain).
                //
                // Named wal_cap_* locals; they cannot collide with the engine's
                // file-static readers, which live in vcfunction.cpp's TU.
                std::string wal_cap_mode = "legacy";
                if (const char* wcm = std::getenv("FLEXAIDDS_WAL_CAP_MODE")) {
                    const std::string v(wcm);
                    if (v == "legacy" || v == "flex") {
                        wal_cap_mode = v;
                    } else if (!v.empty()) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " WARNING: FLEXAIDDS_WAL_CAP_MODE='" << v
                                  << "' is not one of legacy|flex; the engine will fall"
                                     " back to legacy. Recording legacy here too.\n";
                    }
                }
                double wal_cap_flex = 0.0;
                if (const char* wcf = std::getenv("FLEXAIDDS_WAL_CAP_FLEX")) {
                    wal_cap_flex = std::atof(wcf);
                    if (wal_cap_flex < 0.0) wal_cap_flex = 0.0;
                }
                if (wal_cap_mode == "flex") {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_WAL_CAP_MODE=flex wal_cap_flex=" << wal_cap_flex
                              << " (0 = no ceiling on the soft-core wall for contacts that"
                                 " involve a flexed receptor side chain; the legacy r^-12"
                                 " wall stays capped at 50 unless a finite value is given)\n";
                    // Precondition check. With no flexible side chains there is no
                    // OptRes of type 0, so no contact can qualify and the gate is a
                    // STRUCTURAL NO-OP while every log still looks clean. Say so.
                    if (autoflex_max <= 0) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " WARNING: FLEXAIDDS_WAL_CAP_MODE=flex with autoflex_max="
                                  << autoflex_max << " -> the receptor is RIGID, no contact can"
                                     " be attributed to a flexed side chain, and this gate is a"
                                     " structural no-op. Set FLEXAIDDS_AUTOFLEX_MAX>0 for the"
                                     " flexible arm.\n";
                    }
                }
                // ── IMPLICIT-SOLVENT REFERENCE (default "dynamic") ─────────────
                // ENGINE CHANGE IMPLIES HARNESS CHANGE. The engine reads
                // FLEXAIDDS_SOLVATION_REF in LIB/vcfunction.cpp, and every
                // FlexAIDdS subprocess inherits this process's environment, so the
                // value does reach it. What was missing in past features was the
                // RECORD: dock_config.json is the artifact a reader greps months
                // later to find out which arm a cell actually ran. config_parser
                // does not consume this key (it ignores unknown ones, same as
                // force_rigid / receptor_strain / wal_cap_mode).
                std::string solvation_ref = "dynamic";
                if (const char* sr = std::getenv("FLEXAIDDS_SOLVATION_REF")) {
                    const std::string v(sr);
                    if (v == "dynamic" || v == "crystal") {
                        solvation_ref = v;
                    } else if (!v.empty()) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " WARNING: FLEXAIDDS_SOLVATION_REF='" << v
                                  << "' is not one of dynamic|crystal; the engine will"
                                     " fall back to dynamic. Recording dynamic here too.\n";
                    }
                }
                if (solvation_ref == "crystal") {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_SOLVATION_REF=crystal (the ligand-solvent"
                                 " term is priced against the INPUT receptor envelope;"
                                 " surface vacated by a moved side chain is withheld"
                                 " from the solvent term instead of re-priced as bulk"
                                 " water)\n";
                    if (config.receptor_rotamer_prep &&
                        config.mode != BenchmarkMode::ORACLE_CEILING) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " NOTE: receptor_rotamer_prep is ON, so the frozen"
                                     " solvent reference is the PRE-RELAXED receptor"
                                     " conformation, not the deposited crystal one.\n";
                    }
                    // Precondition check. With no flexible side chains no residue is
                    // ever off rotamer 0, the occluder table is empty, and the gate is
                    // a STRUCTURAL NO-OP while every log still looks clean. Say so.
                    if (autoflex_max <= 0) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " WARNING: FLEXAIDDS_SOLVATION_REF=crystal with"
                                     " autoflex_max=" << autoflex_max << " -> the receptor"
                                     " is RIGID, no side chain can vacate anything, and"
                                     " this gate is a structural no-op. Set"
                                     " FLEXAIDDS_AUTOFLEX_MAX>0 for the flexible arm.\n";
                    }
                }
                // ── ATOM-TYPE-PAIR CONTACT-SURFACE VECTOR (default off) ───────
                // ENGINE CHANGE IMPLIES HARNESS CHANGE. The engine reads
                // FLEXAIDDS_CONTACT_PROFILE in LIB/vcfunction.cpp and every
                // FlexAIDdS subprocess inherits this process's environment, so the
                // value does reach it. What has been missing in past features is the
                // RECORD: dock_config.json is the artifact a reader greps months
                // later to find out whether a cell produced .cprof.csv sidecars.
                // config_parser does not consume this key (it ignores unknown ones,
                // same as force_rigid / receptor_strain / wal_cap_mode /
                // solvation_ref).
                bool contact_profile_on = false;
                if (const char* cp = std::getenv("FLEXAIDDS_CONTACT_PROFILE")) {
                    const std::string v(cp);
                    contact_profile_on = (!v.empty() && v != "0");
                }
                if (contact_profile_on) {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_CONTACT_PROFILE=1 -> every emitted pose"
                                 " gets a <pose>.cprof.csv sidecar carrying the total"
                                 " Voronoi contact surface per unordered atom-type"
                                 " pair (inter/intra split) plus the CF contribution"
                                 " credited for that pair. PURE INSTRUMENT: nothing is"
                                 " added to any CF channel and no ranking can change.\n";
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " NOTE: pairs whose interaction-matrix entry is"
                                 " exactly 0.0 ARE recorded (area_total > 0 with"
                                 " cf_pair == 0.0 means surface the CF priced at"
                                 " nothing). Analyse with"
                                 " scripts/contact_profile_tanimoto.py.\n";
                    // Precondition check for the ORACLE arm of the metric. The
                    // native-complex profile is written by native_score.cpp, which
                    // only runs under FLEXAIDDS_SCORE_NATIVE. Without it there is
                    // no <prefix>_native.cprof.csv to compare against, and only
                    // pose-vs-pose (oracle-free) comparisons are possible.
                    const char* sn = std::getenv("FLEXAIDDS_SCORE_NATIVE");
                    const bool score_native_on = (sn != nullptr && sn[0] != '\0' &&
                                                  std::string(sn) != "0");
                    if (!score_native_on) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " NOTE: FLEXAIDDS_SCORE_NATIVE is not set, so no"
                                     " <prefix>_native.cprof.csv will be written and"
                                     " only pose-vs-pose (oracle-free) Tanimoto is"
                                     " available. Set it for the oracle arm.\n";
                    }
                }
                // ── RECEPTOR FRAME OF THE VALIDITY VERDICT (default: crystal) ─
                // TWO gates, both DEFAULT OFF / default-preserving:
                //
                //  FLEXAIDDS_WRITE_FLEXED_RECEPTOR=1 (ENGINE, cluster.cpp) makes
                //    every emitted pose gain a companion
                //    <dir>/flexed_receptor/<pose-stem>_receptor.pdb holding the
                //    receptor AS SCORED — every residue at its live rotamer, the
                //    docked ligand removed, cofactors/waters kept. It writes a new
                //    file and touches nothing else: the pose PDB, its REMARKs, the
                //    .mcf, the .rrd and every CF channel are byte-identical.
                //    FLEXAIDDS_SCORED_ONLY (below) is deliberately NOT consulted by
                //    that writer — SCORED_ONLY=1 is precisely what suppressed these
                //    coordinates for the whole campaign to date.
                //
                //  FLEXAIDDS_PB_RECEPTOR=crystal|flexed|scored (HARNESS, this file)
                //    selects which receptor validate_elected_pose() is handed. DEFAULT
                //    "crystal" = entry.receptor_path, i.e. exactly today's call, so
                //    every existing validity outcome is reproduced bit for bit.
                //    "flexed" and "scored" both read the companion above; they differ
                //    in the question asked and in what is recorded, not in the bytes
                //    read. "scored" is the receptor COMPOSITION frame (the engine's
                //    water set) and is the one that means something on a RIGID arm.
                //
                // WHY: PoseBusters currently judges every arm against the CRYSTAL
                // receptor. In the flexible arm the engine moved side chains, so an
                // "overlap with protein" failure is unattributable — genuine clash,
                // or an artifact of measuring an induced-fit pose against an unflexed
                // reference. These two gates make the frame selectable AND recorded.
                //
                // Both are read again at the point of use; the values echoed here are
                // the RECORD, which is what has been missing from past features.
                const bool write_flexed_receptor =
                    flexaids::flexed_receptor::write_enabled();
                const std::string pb_receptor_cfg =
                    flexaids::flexed_receptor::pb_receptor_mode();
                if (!flexaids::flexed_receptor::pb_receptor_recognised()) {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " WARNING: FLEXAIDDS_PB_RECEPTOR='"
                              << flexaids::flexed_receptor::pb_receptor_raw()
                              << "' is not one of "
                              << flexaids::flexed_receptor::pb_receptor_modes_csv()
                              << "; falling back to"
                                 " crystal and recording crystal here too.\n";
                }
                if (write_flexed_receptor) {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_WRITE_FLEXED_RECEPTOR=1 -> each emitted"
                                 " pose gains <dir>/flexed_receptor/<stem>_receptor.pdb,"
                                 " the receptor as the engine scored it. Pure output:"
                                 " no CF channel and no ranking can change.\n";
                    if (autoflex_max <= 0) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " NOTE: autoflex_max=" << autoflex_max
                                  << " -> the receptor is RIGID, so every companion"
                                     " will equal the input receptor CONFORMATION"
                                     " (REMARK n_residues_off_input_rotamer 0). That is"
                                     " a useful NULL control, not an error.\n";
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " NOTE: equal conformation is NOT an equal FILE."
                                     " The companion carries the receptor COMPOSITION"
                                     " the engine scored — waters filtered by"
                                     " protein.structural_water_bfactor_max, altloc 'A'"
                                     " only, hydrogens removed — while the cache"
                                     " receptor still carries all of them."
                                     " On a rigid arm that difference is the entire"
                                     " content of the companion, and it is what"
                                     " FLEXAIDDS_PB_RECEPTOR=scored exists to"
                                     " validate against.\n";
                    }
                }
                if (pb_receptor_cfg == "flexed") {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_PB_RECEPTOR=flexed -> PoseBusters judges"
                                 " the pose against the receptor it was SCORED in, not"
                                 " the crystal receptor. This CHANGES validity numbers"
                                 " by design; it is not comparable to a crystal-frame"
                                 " arm and must be reported as its own arm.\n";
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " CAVEAT: a flexed-frame overlap check says nothing"
                                 " about whether the receptor STATE is physical. If the"
                                 " search evicted a side chain, the overlap disappears"
                                 " because the protein moved. Pair this arm with"
                                 " FLEXAIDDS_RECEPTOR_STRAIN.\n";
                    if (!write_flexed_receptor) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " WARNING: FLEXAIDDS_PB_RECEPTOR=flexed with"
                                     " FLEXAIDDS_WRITE_FLEXED_RECEPTOR unset -> no"
                                     " as-scored receptor will exist, every case will"
                                     " fall back to the crystal receptor, and"
                                     " validator_provenance.json will read"
                                     " pb_receptor_used="
                                     "\"crystal_fallback_no_flexed_receptor\". Set BOTH.\n";
                    }
                    if (autoflex_max <= 0) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " NOTE: autoflex_max=" << autoflex_max
                                  << " -> the receptor is RIGID, so the flexed frame and"
                                     " the crystal frame are the same CONFORMATION, and"
                                     " no side-chain overlap can be reattributed. Set"
                                     " FLEXAIDDS_AUTOFLEX_MAX>0 for the flexible arm."
                                     " This is NOT a total no-op: the two frames still"
                                     " differ in their WATER set, so if that is what you"
                                     " are after, ask for it by name with"
                                     " FLEXAIDDS_PB_RECEPTOR=scored, which records"
                                     " pb_receptor_used=scored instead of flexed.\n";
                    }
                }
                // ── FLEXAIDDS_PB_RECEPTOR=scored ────────────────────────────
                // Same companion file as "flexed", different question and a
                // different record. See flexed_receptor.h "THE WATER SET".
                // Valid on EVERY arm: unlike "flexed" there is no autoflex
                // precondition, because the receptor COMPOSITION differs from
                // the crystal file whether or not a side chain moved.
                if (pb_receptor_cfg == "scored") {
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " FLEXAIDDS_PB_RECEPTOR=scored -> PoseBusters judges"
                                 " the pose against the receptor COMPOSITION the engine"
                                 " scored, i.e. the receptor as modify_pdb() produced"
                                 " it: waters filtered by"
                                 " protein.structural_water_bfactor_max, alternate"
                                 " conformation 'A' only, hydrogens removed, cofactors"
                                 " and metals kept. The cache receptor used by default"
                                 " carries every water and every alt-conformer, so"
                                 " ligand-water checks there are scored against waters"
                                 " the engine had already removed. This CHANGES validity"
                                 " numbers by design and must be reported as its own"
                                 " arm.\n";
                    std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                              << " NOTE: this mode does no filtering of its own. It"
                                 " selects the file the engine wrote; modify_pdb.cpp"
                                 " remains the only place receptor composition is"
                                 " decided.\n";
                    if (!write_flexed_receptor) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " WARNING: FLEXAIDDS_PB_RECEPTOR=scored with"
                                     " FLEXAIDDS_WRITE_FLEXED_RECEPTOR unset -> no"
                                     " as-scored receptor will exist, every case will"
                                     " fall back to the crystal receptor, and"
                                     " validator_provenance.json will read"
                                     " pb_receptor_used="
                                     "\"crystal_fallback_no_scored_receptor\". Set BOTH."
                                     " Retro-fitting an ALREADY-RUN arm is not possible"
                                     " from here: no companion was written, so a"
                                     " re-validation of existing poses has to be done"
                                     " offline.\n";
                    }
                    if (autoflex_max <= 0) {
                        std::cout << tui::strawberry() << "[DatasetRunner]" << tui::reset()
                                  << " NOTE: autoflex_max=" << autoflex_max
                                  << " -> RIGID receptor, which is the CLEANEST case for"
                                     " this mode, not a degenerate one: side chains are"
                                     " identical to the crystal frame, so any validity"
                                     " delta is attributable to COMPOSITION rather than"
                                     " to motion. Composition is not waters alone —"
                                     " alt-conformers and hydrogens are also absent"
                                     " (e.g. 1GPK: 529 waters AND 91 non-'A' altloc"
                                     " atoms), so do not report a flip as water-only"
                                     " without checking the structure. The companion's"
                                     " REMARK n_residues_off_input_rotamer will be 0 and"
                                     " is echoed per case on the [PB-RECEPTOR] line.\n";
                    }
                }
                std::ofstream jf(config_path);
                jf << "{\n"
                   << "  \"flexibility\": {\n"
                   // Ligand torsional flexibility. intramolecular=true switches
                   // on BOTH internal-clash scoring AND torsional DoF: the engine
                   // adds one dihedral gene per perceived rotatable bond to the GA
                   // chromosome (top.cpp direct-mode opt-vector setup, gated on
                   // FA->intramolecular). The previous hard-coded `false` made
                   // every ligand dock as a rigid body (num_genes=4), so ligands
                   // with rotatable bonds could not reach their bound conformer or
                   // relieve clashes by rotation. Rigid molecules cost nothing
                   // extra here: the engine's resligand->fdih==0 makes the
                   // dihedral loop a no-op even with the flag on. The force_rigid
                   // config field re-pins the legacy rigid behaviour for ablation.
                   // Echo the ablation flag itself (engine ignores unknown
                   // keys — config_parser reads only flexibility.intramolecular)
                   // so the per-case dock_config.json is self-documenting and
                   // greppable for verification.
                   << "    \"force_rigid\": "
                   << (config.force_rigid ? "true" : "false") << ",\n"
                   << "    \"intramolecular\": "
                   << (config.force_rigid ? "false" : "true") << ",\n"
                   // permeability < 1.0 keeps native van-der-Waals contacts from
                   // tripping the r^-12 clash filter (1.0 flags every touching pair).
                   << "    \"permeability\": 0.9,\n"
                   // v43 soft-core wall: overlap o = cr−d < soft_wall_cutoff (Å)
                   // gets a Hermite cubic ramp instead of the full r^-12 spike.
                   // Fixes 1Q4G class: apo-induced micro-overlaps (~0.2-0.4 Å)
                   // no longer over-penalise near-native poses vs pocket-periphery
                   // decoys.  0.40 Å targets the apo-to-holo induced-fit regime
                   // without softening genuine clashes (o > 0.40 Å → quadratic).
                   // Set to 0.0 to recover v42 hard-wall (legacy) behaviour.
                   << "    \"soft_wall_cutoff\": 0.40,\n"
                   // Per-contact wall ceiling policy (see the env block above).
                   // "legacy": every contact keeps the WAL_CONTACT_CAP = 50
                   //   per-contact ceiling, so evict-a-side-chain-then-bury costs
                   //   a bounded 50 no matter how deep the burial.
                   // "flex":   that ceiling is lifted ONLY for contacts involving a
                   //   flexed receptor side-chain atom (OptRes type 0); rigid,
                   //   backbone, cofactor and ligand-intramolecular contacts are
                   //   byte-for-byte unchanged.
                   // wal_cap_flex 0 = uncapped on the soft-core wall (bounded
                   //   quadratic growth); > 0 = that finite ceiling instead.
                   // Meaningless unless autoflex_max > 0 -- with a rigid receptor
                   // no contact can qualify.
                   << "    \"wal_cap_mode\": \"" << wal_cap_mode << "\",\n"
                   << "    \"wal_cap_flex\": " << wal_cap_flex << ",\n"
                   // Implicit-solvent reference for the ligand-solvent term.
                   // "dynamic": the reference is the receptor as it is RIGHT NOW,
                   //   so volume a flexed side chain vacated is re-priced as bulk
                   //   water (today's behaviour, and the defect this key names).
                   // "crystal": the reference is frozen at the INPUT receptor
                   //   envelope (rotamer index 0). Ligand surface that is exposed
                   //   only because a movable side chain left is withheld from the
                   //   solvent term and priced as neither water nor protein.
                   // Read together with receptor_rotamer_prep above: when that is
                   //   true the frozen reference is the PRE-RELAXED conformer.
                   // Meaningless unless autoflex_max > 0 -- with a rigid receptor
                   //   no residue is ever off rotamer 0.
                   << "    \"solvation_ref\": \"" << solvation_ref << "\",\n"
                   // Match PoseBusters' relative-vdW intermolecular clash cutoff
                   // during search so invalid overlaps cannot win on VCT score.
                   << "    \"intermolecular_clash_ratio\": 0.75,\n"
                   // v44: receptor rotamer pre-relaxation enabled by default.
                   // Greedy Dunbrack search on pocket sidechains before GA launch.
                   // Documented here for provenance; actual flag read from
                   // BenchmarkConfig::receptor_rotamer_prep (DatasetRunner.h).
                   // v122: disabled for ORACLE_CEILING — crystal receptor is already
                   // in native crystal geometry; rotamer prep rotates sidechains away
                   // from crystal packing → degrades CF(native) by ~15 kcal/mol for
                   // buried targets (1GPK: -74→-59 kcal). v50b had this flag false.
                   << "    \"receptor_rotamer_prep\": "
                   << ((config.receptor_rotamer_prep &&
                        config.mode != BenchmarkMode::ORACLE_CEILING) ? "true" : "false") << ",\n"
                   // RECEPTOR SIDE-CHAIN FLEXIBILITY DURING SEARCH (default 0 = OFF).
                   // Distinct from receptor_rotamer_prep above, which is STATIC file
                   // prep before docking; this one puts side chains in the GA.
                   // The engine had the whole path (select_flexible_residues,
                   // build_rotamers, add2_optimiz_vec("SC")) but the runner never
                   // supplied its precondition, so every arm to date ran
                   // rigid-receptor while autoflex_enabled read 1 -- verified from
                   // 85 target logs, num_genes never exceeding 4 + ligand torsions.
                   // Emitting the key here is the harness half of that fix; the
                   // engine half is top.cpp direct-mode. Cost: ONE gene per
                   // flexible residue (a rotamer index), so 5 residues is ~63% more
                   // dimensionality on a median-8 Astex chromosome -- an arm that
                   // enables this MUST report num_genes or a loss is uninterpretable.
                   << "    \"autoflex_max\": " << autoflex_max << ",\n"
                   << "    \"autoflex_metal_shrink\": "
                   << (autoflex_metal_shrink ? "true" : "false") << ",\n"
                   // Receptor conformational strain, E_strain(r) = E(r) - E(r_ref).
                   // Provenance echo of the FLEXAIDDS_RECEPTOR_STRAIN env gate the
                   // engine reads; config_parser does not consume these keys (it
                   // ignores unknown ones, same as force_rigid above). Present so a
                   // dock_config.json is sufficient on its own to tell whether a
                   // cell charged for side-chain eviction, and at what temperature.
                   << "    \"receptor_strain\": "
                   << (receptor_strain_on ? "true" : "false") << ",\n"
                   << "    \"receptor_strain_temperature_K\": "
                   << receptor_strain_T << ",\n"
                   << "    \"rotamer_observations\": true\n"
                   << "  },\n"
                   << "  \"optimization\": {\n"
                   << "    \"grid_spacing\": " << config.grid_spacing << opt_extra << "\n"
                   << "  },\n"
                   << "  \"output\": {\n"
                   << "    \"max_results\": " << benchmark_pose_limit() << ",\n"
                   // POSE FILE CONTENT. scored_only writes ONLY atoms belonging to an
                   // OPTIMIZABLE residue -- the ligand plus any flexible side chains,
                   // since build_rotamers.cpp:320-323 gives each flexed side chain its
                   // own OptRes with type=0 and update_optres.cpp:44 sets the per-atom
                   // back-pointer. This is the original FlexAID vHTS flag SCOOUT
                   // (read_input.cpp:247); config_parser.cpp:337 has always read
                   // output.scored_only and only THIS emitter was missing -- the same
                   // engine/harness desync shape as autoflex. 8 of the 9 keys
                   // config_parser reads from "output" are still unemitted.
                   // NOTE flexaid.h:576 calls it "ligand coordinates only"; that
                   // comment predates reachable side-chain flexibility. Trust the code.
                   // Default false so every existing arm stays byte-identical.
                   << "    \"scored_only\": " << (scored_only ? "true" : "false") << ",\n"
                   // DIAGNOSTIC SIDECAR, not a scoring switch. true => each
                   // emitted <pose>.pdb is accompanied by <pose>.cprof.csv: the
                   // total Voronoi contact surface per unordered atom-type pair
                   // (columns area_total / area_inter / area_intra) together with
                   // the CF contribution the engine credited for that same pair
                   // (cf_pair). Accumulation is NOT filtered on the interaction
                   // matrix, so pairs with epsilon exactly 0.0 appear with
                   // area_total > 0 and cf_pair == 0.0 — real buried surface the
                   // contact function priced at nothing. Provenance echo of the
                   // FLEXAIDDS_CONTACT_PROFILE env gate the engine reads;
                   // config_parser does not consume this key.
                   << "    \"contact_profile\": "
                   << (contact_profile_on ? "true" : "false") << ",\n"
                   // RECEPTOR AS SCORED. true => each emitted <pose>.pdb gains
                   // <dir>/flexed_receptor/<pose-stem>_receptor.pdb: every residue
                   // at its live rotamer index, the docked ligand removed,
                   // cofactors/metals/waters kept. Independent of scored_only
                   // above, on purpose: scored_only=1 is what suppressed these
                   // coordinates for the whole campaign. Provenance echo of the
                   // FLEXAIDDS_WRITE_FLEXED_RECEPTOR env gate the ENGINE reads;
                   // config_parser does not consume this key.
                   << "    \"write_flexed_receptor\": "
                   << (write_flexed_receptor ? "true" : "false") << ",\n"
                   // WHICH RECEPTOR THE VALIDATOR JUDGES THE POSE AGAINST.
                   // "crystal" (DEFAULT) = entry.receptor_path, exactly today's
                   // call, so existing validity outcomes are unchanged.
                   // "flexed" = the as-scored companion above, asked for as a
                   // SIDE-CHAIN frame (needs FLEXAIDDS_AUTOFLEX_MAX>0 to mean
                   // anything).
                   // "scored" = the same companion, asked for as the receptor
                   // COMPOSITION the engine scored — the waters that survived
                   // protein.structural_water_bfactor_max above, not the full
                   // water set of the cache receptor. Valid on a rigid arm,
                   // where it is the only difference between the two frames.
                   // Read by the HARNESS
                   // (this file), not by the engine, and echoed here because a
                   // validity verdict whose receptor is unrecorded is not
                   // interpretable. The per-case ground truth of what was actually
                   // used is validator_provenance.json -> pb_receptor_used.
                   << "    \"pb_receptor\": \"" << pb_receptor_cfg << "\"\n"
                   << "  },\n"
                   // The MC_st0r5.2_6 interaction matrix is loaded weighted (single
                   // value per type-pair), so the complementarity term must be
                   // normalised by atom surface area. Without this the CF scales with
                   // raw contact area (~1e5), overflowing the Boltzmann partition
                   // function and collapsing the Shannon entropy to ~0.
                   << "  \"scoring\": {\n"
                   << "    \"normalize_area\": true,\n"
                   // P9: VCT distance-weighted contacts — each contact's matrix
                   // complementarity scaled by exp(-r/r0), r0=4.0 Å.  Down-weights
                   // distal contacts (e.g. a halogen arm at ~12 Å → ~0.05) vs
                   // proximal ones (~3.5 Å → ~0.42), breaking VCT degeneracy.
                   << "    \"vct_dist_weight_r0\": " << vct_r0 << ",\n"
                   << "    \"vct_normalize_contacts\": "
                   << (vct_norm ? "true" : "false") << ",\n"
                   // Directional H-bond and metal-coordination potentials are
                   // pure geometric terms (no external grid required).  They
                   // default OFF in config_parser.cpp, which left cfs->hbond and
                   // cfs->metal_coord identically zero for every pose — the CF
                   // reduced to bare shape complementarity and the Shannon
                   // entropy could not distinguish H-bond-satisfied poses from
                   // sterically-equivalent decoys.  Enabling them restores the
                   // enthalpic ΔH channel that the MEGA ΔG = ΔH − T·ΔS needs.
                   // GIST hard-disabled for strict claims until evaluator/grid
                   // type confusion is repaired (config_parser also force-off).
                   << "    \"gist_enabled\": false,\n"
                   // hbond_enabled, hbond_search_enabled, hbond_rank_enabled and
                   // sas_weight are NOT written here any more.  See the long note
                   // beside sas_weight above: writing them made every A/B across
                   // those defaults run two identical arms.  The engine's compiled
                   // defaults now govern, and the two fragments below are empty
                   // unless a sweep set FLEXAIDDS_HBOND_RANK / FLEXAIDDS_SAS_WEIGHT.
                   //
                   // Kept for the record, because it is why #572 restores these
                   // values rather than leaving them off: with hbond off,
                   // 1XOZ/1Y6R/1R55/1T46 all show best_score >> 0 (clashed poses)
                   // because VCT-only CF(native) is too weak (-22 to -103 kcal) to
                   // guide the GA — hbond is the only directional discriminator for
                   // these targets.  In v119 (PSHARE+hbond), 1Y6R reached 2.00 Å.
                   //
                   // metal_coord_enabled is STILL imposed here.  It is the same
                   // shape of fault as the four keys above — it writes true over a
                   // compiled default of false — and it is deliberately left alone
                   // in this pass, because changing it would move every
                   // metal-containing target under a term whose three detection
                   // defects are open (dead coordination-number half reading the
                   // ligand atom, collapsed ligand donor types, bondless residues
                   // after explicit H).  Fixing it is its own change with its own
                   // measurement.
                   << hbond_rank_json
                   << "    \"metal_coord_enabled\": true,\n"
                   << sas_weight_json
                   << "    \"tencom_weight\": " << tencom_w << ",\n"
                   << "    \"vct_entropy_weight\": " << vct_entropy_w << "\n"
                   << "  },\n"
                   // MIF-weighted GA seeding: bias gene[0] toward grid points
                   // with favourable probe-interaction energy (Boltzmann CDF at
                   // mif_temperature).  Adds a chemical prior on top of the
                   // reference-ligand seed and removes the dependence on the
                   // (now fixed) uniform fallback.  grid_prio_percent is left at
                   // its 100 default → weight only, no destructive grid pruning,
                   // so the full cleft search space is preserved.
                   << "  \"seeding\": {\n"
                   << "    \"mif_enabled\": true\n"
                   << "  },\n"
                   // Crystal coordinates must NOT enter the GA as pose seeds.
                   // RMSD/PoseBusters use a separate post-dock reference path
                   // (rmsd_reference_path); leave reference_ligand.file empty so
                   // neither orientation/torsion flood nor nearest-grid crystal
                   // bias is injected. Known-site search (ORACLE_CEILING /
                   // DEFINED_CLEFT) is pocket confinement only — not inheritance.
                   << "  \"reference_ligand\": {\n"
                   << "    \"file\": \"\",\n"
                   << "    \"seed_fraction\": 0.0,\n"
                   << "    \"pose_seed_enabled\": false,\n"
                   << "    \"k_nearest\": 10,\n"
                   << "    \"hetatm_fallback\": false\n"
                   << "  },\n"
                   // Coarse pocket scan: pre-screen a grid over the binding cleft
                   // with random orientations before the GA loop so gen-0 starts with
                   // VCT-scored contact-forming placements instead of blind randoms.
                   // Required whenever crystal IC seeds are not injected (seed_fraction
                   // is always 0.0 above). Mode UNSET used to leave this false, which
                   // left tight pockets (e.g. 1M2Z) with every random orientation at
                   // the Vcontacts CLASH_THRESHOLD=1e4 floor (CF=10000 all gen-0).
                   // Always ON — blind random gen-0 is not a viable search start.
                   << "  \"coarse_init\": {\n"
                   << "    \"enabled\": true,\n"
                   << "    \"grid_step\": " << grid_step << ",\n"
                   << "    \"n_seeds\": 25,\n"
                   << "    \"n_orientations\": 64\n"
                   << "  },\n"
                   // ── PROTEIN / SOLVENT PREPARATION ──────────────────────────
                   // This block was NEVER EMITTED, so config_parser.cpp:362-369 fell
                   // back to its own defaults on every cell this project has ever run.
                   // MEASURED consequence: remove_water=true AND keep_structural_waters=true
                   // AND structural_water_bfactor_max=20.0, which modify_pdb.cpp:158-166
                   // implements as B-FACTOR-THRESHOLDED CONSERVED-WATER RETENTION -- not
                   // full stripping. Verified with FLEXAIDDS_WRITE_FLEXED_RECEPTOR=1 on
                   // 1JD0: the receptor as scored holds 4325 atoms including 156 HOH, all
                   // with bf<=20 and none above it (504 waters in, 156 retained). Across
                   // the 84-target set, 2822 of 28608 waters (9.9%) reach the search and
                   // 19 targets retain none at all.
                   //
                   // Every value below equals the parser fallback it replaces, so the
                   // emitted config reproduces every prior run bit for bit. The env gates
                   // exist so the shipped policy can be ABLATED -- it never has been.
                   //   FLEXAIDDS_REMOVE_WATER=0            -> keep ALL waters (CSARdock
                   //                                          reports this HURTS; negative control)
                   //   FLEXAIDDS_KEEP_STRUCTURAL_WATERS=0  -> strip ALL waters (never run)
                   //   FLEXAIDDS_STRUCTURAL_WATER_BFACTOR_MAX=<f>  -> move the cutoff
                   << "  \"protein\": {\n"
                   << "    \"is_protein\": true,\n"
                   << "    \"exclude_het\": false,\n"
                   << "    \"keep_ions\": true,\n"
                   << "    \"remove_water\": "
                   << ((std::getenv("FLEXAIDDS_REMOVE_WATER") &&
                        std::getenv("FLEXAIDDS_REMOVE_WATER")[0] == '0')
                           ? "false" : "true")
                   << ",\n"
                   << "    \"keep_structural_waters\": "
                   << ((std::getenv("FLEXAIDDS_KEEP_STRUCTURAL_WATERS") &&
                        std::getenv("FLEXAIDDS_KEEP_STRUCTURAL_WATERS")[0] == '0')
                           ? "false" : "true")
                   << ",\n"
                   << "    \"structural_water_bfactor_max\": "
                   << (std::getenv("FLEXAIDDS_STRUCTURAL_WATER_BFACTOR_MAX")
                           ? std::atof(std::getenv("FLEXAIDDS_STRUCTURAL_WATER_BFACTOR_MAX"))
                           : 20.0)
                   << "\n"
                   << "  },\n"
                   << "  \"thermodynamics\": {\n"
                   << "    \"temperature\": " << config.temperature << ",\n"
                   << "    \"clustering_algorithm\": \"" << effective_clustering_algo << "\",\n"
                   << "    \"cluster_rmsd\": 2.0,\n"
                   // Classic FlexAID soft-β ACF / BindingMode F elects rank-0 when T>0.
                   // force_cf_rank_emission=true restores P3b lowest-CF emission (rollback).
                   // Env overrides: FLEXAIDDS_FORCE_CF_RANK_EMISSION, FLEXAIDDS_CLASSIC_ENTROPY_RANKING.
                   << "    \"classic_entropy_ranking\": true,\n"
                   << "    \"force_cf_rank_emission\": false\n"
                   << "  },\n"
                   << "  \"ga\": {\n"
                   << "    \"num_chromosomes\": " << pop_scaled << ",\n"
                   << "    \"num_generations\": " << n_gen_scaled << ",\n"
                   << "    \"crossover_rate\": 0.8,\n"
                   << "    \"mutation_rate\": 0.03,\n"
                   // P8: gene-space diversity monitor ON — gates SEC termination on
                   // JOINT (energy + gene-space) collapse and drives catastrophic
                   // mutation rescue.  Echoed so the experiment arm is greppable.
                   << "    \"diversity_monitoring\": true,\n"
                   // P6: ADAPTVGA — Srinivas-Patnaik adaptive crossover/mutation.
                   // k1=0.95 max crossover (avg-fitness pairs, decays to 0 at the
                   // best), k2=0.10 max mutation, k3=1.0 below-avg crossover,
                   // k4=0.05 below-avg mutation.  Replaces the fixed 0.8/0.03.
                   << "    \"adaptive\": true,\n"
                   << "    \"adaptive_k\": [0.95, 0.10, 1.0, 0.05],\n"
                   // P5: PSHARE niche sharing (alpha=4, original FlexAID) + periodic
                   // BOOM random injection (every 100 gens, re-randomize the worst
                   // half) to hold multiple binding-mode hypotheses against the
                   // deepest VCT minimum.  sharing already active via SMFREE fitness.
                   << "    \"sharing_alpha\": "
                   // Inverse pop-scaling: when pop_scaled > pop_base (DoF scaling
                   // increased chromosomes), niche density increases proportionally.
                   // Reduce alpha so each niche still contains ~pop_base chromosomes:
                   //   alpha_eff = 4.0 * pop_base / pop_scaled
                   // At pop_scaled==pop_base (rigid target) this is 4.0 (original).
                   << protocol_cfg_.effective_sharing_alpha(pop_base, pop_scaled)
                   << ",\n"
                   << "    \"boom_inject_interval\": 100,\n"
                   << "    \"boom_inject_fraction\": "
                   // No-seed modes must preserve accumulated GA progress.
                   // boom_inject_fraction=1.0 fires every 100 gens and replaces the
                   // entire population with fresh randoms, destroying any convergence
                   // progress before it can accumulate.  In oracle mode this never
                   // matters: entropy collapse terminates the GA at gen ~10, before
                   // the first injection.  In blind mode it is catastrophic — the GA
                   // terminates at gen 300 by fitness stagnation with CF≈0 (no
                   // contacts found) because every 100-gen run gets reset.
                   // Fix: disable boom injection whenever crystal IC seeds are off
                   // (seed_fraction always 0.0 above) — includes mode UNSET, which
                   // previously fell through to effective_boom_frac()=1.0 and wiped
                   // 1M2Z-style all-clash gen-0 populations every 100 gens.
                   << 0.0
                   << ",\n"
                   // v27: true GA elitism — protect n_elite lowest-CF individuals
                   // from boom injection + niche-sharing (engine-side env override
                   // FLEXAIDDS_N_ELITE still wins, but echo it for auditability).
                   << "    \"n_elite\": "
                   << protocol_cfg_.n_elite
                   << ",\n"
                   // Shannon configurational entropy in the GA fitness is OFF by
                   // default (config_parser ga.use_shannon=false). Setting the
                   // env var FLEXAIDDS_USE_SHANNON=1 emits use_shannon:true so the
                   // Shannon-ON vs default A/B is a single-flag toggle on the same
                   // binary — no source fork. The flag is echoed into the per-case
                   // dock_config.json so the experiment arm is greppable on disk.
                   // FLEXAIDDS_FITNESS_MODEL: default SMFREE (unset/empty) so every
                   // existing number stays bit-identical. PSHARE is the 2016
                   // production model. Unknown values fail-closed in ProtocolConfig.
                   // v121: SMFREE e^(-CF/kT) overflows at docking CF~-80,kT=0.596 ->
                   // fitness=1000 for all -> GA=random sampler. v50b 81.2% relied on
                   // this: crystal-seed+exploration+5r-consensus finds native.
                   // PSHARE (ee9db7f9) optimizes correctly but converges to CF
                   // false-min -> 41.2%.
                   <<    "    \"fitness_model\": \"" << protocol_cfg_.fitness_model << "\"";
                if (protocol_cfg_.use_shannon) {
                    jf << ",\n    \"use_shannon\": true";
                }
                // Every restart is deterministic. FLEXAIDDS_SEED_BASE can define
                // an independent replicate while the emitted config records the
                // exact target-specific seed used by this run.
                jf << ",\n    \"seed\": "
                   << deterministic_ga_seed(entry.pdb_id, ri, protocol_cfg_.seed_base);
                jf << "\n  }";
                // ThermodynamicEngine — disabled by default; enable via FLEXAIDDS_THERMO=1
                if (protocol_cfg_.thermo_enabled) {
                    jf << ",\n  \"thermo_engine\": {\"enabled\": true, \"T_eff\": "
                       << protocol_cfg_.t_eff << ", \"tencom_scale\": "
                       << protocol_cfg_.tencom_scale << "}";
                }
                // If a grid file from a prior same-receptor run exists, tell
                // FlexAIDdS to reuse it instead of regenerating from scratch.
                if (!reusable_grid_path.empty()) {
                    jf << ",\n  \"grid_file\": \"" << reusable_grid_path << "\"";
                }
                jf << "\n}\n";
            }

            // Build FlexAIDdS command with --config
            // Resolve the runtime data directory with reproducible precedence.
            // Paths are shell_quote'd: dock still uses /bin/sh -c for env
            // prefixes + stdout/stderr redirection (fork_exec_argv cannot).
            std::string data_dir_arg;
            std::string selected_matrix_path;
            {
                // FLEXAIDDS_DATA_DIR remains the explicit matrix-swap hook for
                // controlled A/B tests. Normal runs prefer data staged beside
                // the binary so uncommitted WRK edits cannot silently change a
                // benchmark; WRK remains a development-only fallback.
                const std::string& dd_override = protocol_cfg_.data_dir;
                if (!dd_override.empty() &&
                    fs::exists(dd_override + "/MC_st0r5.2_6.dat")) {
                    // canonical() throws when any component is missing; this
                    // runs once per docking target, so that abort lands mid
                    // campaign. Fall back to the path as given -- the
                    // is_safe_exec_path() check below still gates it.
                    const std::string canon = flexaids::fs_safe::canonical_or(dd_override);
                    if (!is_safe_exec_path(canon)) {
                        throw std::runtime_error(
                            "FLEXAIDDS_DATA_DIR/path is unsafe for shell (NUL/newline/control)");
                    }
                    data_dir_arg = " --data-dir " + shell_quote(canon) + " ";
                    selected_matrix_path = canon + "/MC_st0r5.2_6.dat";
                } else {
                    std::string bin_dir = flexaidds_bin;
                    auto slash = bin_dir.rfind('/');
                    if (slash != std::string::npos) bin_dir = bin_dir.substr(0, slash);
                    const std::string staged_candidate = bin_dir;
                    const std::string wrk_candidate = bin_dir + "/../WRK";
                    if (fs::exists(staged_candidate + "/MC_st0r5.2_6.dat")) {
                        data_dir_arg = " --data-dir " +
                                       shell_quote(flexaids::fs_safe::canonical_or(staged_candidate)) + " ";
                        selected_matrix_path = staged_candidate + "/MC_st0r5.2_6.dat";
                    } else if (fs::exists(wrk_candidate + "/MC_st0r5.2_6.dat")) {
                        data_dir_arg = " --data-dir " +
                                       shell_quote(flexaids::fs_safe::canonical_or(wrk_candidate)) + " ";
                        selected_matrix_path = wrk_candidate + "/MC_st0r5.2_6.dat";
                    }
                }
            }
            result.matrix_md5 = md5_of(selected_matrix_path);
            // ── Per-worker OMP thread budget ──────────────────────────
            // Each FlexAIDdS subprocess inherits the parent environment, so
            // OMP_NUM_THREADS must be set explicitly in the command string.
            // Without this, --threads N launches N workers each requesting
            // OMP_NUM_THREADS threads → N×OMP_NUM_THREADS on N P-cores (thrash).
            //
            // Resolution order:
            //   1. config.omp_threads_per_worker if > 0  (explicit user override)
            //   2. floor(parent OMP_NUM_THREADS / num_workers)
            //   3. floor(hardware_concurrency()  / num_workers)
            //   minimum 1 in all cases.
            // `omp_budget_base` is hoisted out of the branch below (pure
            // computation, identical value) so the restart-concurrency cap can
            // reuse the very same CPU budget the per-worker split was taken
            // from.  omp_per_worker itself is UNCHANGED — thread count is
            // science-affecting in this engine and must never be tuned here.
            const char* env_omp = std::getenv("OMP_NUM_THREADS");
            const int omp_budget_base = (env_omp && std::atoi(env_omp) > 0)
                ? std::atoi(env_omp)
                : static_cast<int>(std::thread::hardware_concurrency());
            int omp_per_worker = config.omp_threads_per_worker;
            if (omp_per_worker <= 0) {
                omp_per_worker = std::max(1,
                    omp_budget_base / std::max(1, config.num_threads));
            }

            // ── Blind the initial placement (Bug #1 fix) ─────────────────
            // Hand FlexAIDdS a pose-blinded ligand copy. Known-site modes
            // (ORACLE_CEILING, DEFINED_CLEFT) rotate + recenter on the pocket
            // centroid; AUTONOMOUS rotates without a crystal site. Crystal
            // coordinates are evaluation-only (post-election RMSD/PB) — never
            // GA pose seeds. Fail closed if blinding cannot be performed.
            //
            const bool entry_has_oracle_site =
                !entry.binding_site_path.empty() &&
                fs::exists(entry.binding_site_path);
            // Known-site modes may use the pocket file for chain pruning / rotamer
            // prep of the receptor, but never for ligand pose inheritance.
            const bool use_oracle_geometry =
                entry_has_oracle_site &&
                (config.mode == BenchmarkMode::ORACLE_CEILING ||
                 config.mode == BenchmarkMode::UNSET);
            // Layer 1: BenchmarkMode controls blinding. All publishable modes
            // (AUTONOMOUS, DEFINED_CLEFT_REDOCK, ORACLE_CEILING) blind the ligand
            // pose so crystal orientation/torsions cannot enter the GA. UNSET
            // retains legacy "skip blinding when an oracle site is present"
            // behavior for internal ablations only — not for campaign claims.
            bool oracle_direct_active;
            if (config.mode == BenchmarkMode::ORACLE_CEILING ||
                config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK ||
                config.mode == BenchmarkMode::AUTONOMOUS) {
                oracle_direct_active = false;  // no crystal pose inheritance
            } else {
                oracle_direct_active = entry_has_oracle_site && !config.force_rigid;
            }
            std::string dock_ligand_path = entry.ligand_path;
            if (oracle_direct_active) {
                std::cerr << "  [ORACLE-DIRECT] " << entry.pdb_id
                          << ": skipping pose-blinding (legacy UNSET ablation only)\n";
                // dock_ligand_path stays = entry.ligand_path (crystal SDF).
            } else {
                std::string blinded = out_dir + "/" + entry.pdb_id + "_dockin"
                                    + fs::path(entry.ligand_path).extension().string();
                const std::uint64_t blind_seed =
                    stable_seed_hash(entry.pdb_id, 0x424c494e44ULL);
                std::array<double,3> site_anchor{};
                const std::array<double,3>* site_anchor_ptr = nullptr;
                if (config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK ||
                    config.mode == BenchmarkMode::ORACLE_CEILING) {
                    const std::string anchor_path =
                        (!entry.cleft_sphere_path.empty() &&
                         fs::exists(entry.cleft_sphere_path))
                            ? entry.cleft_sphere_path
                            : entry.binding_site_path;
                    if (config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK &&
                        (anchor_path.empty() || !fs::exists(anchor_path) ||
                         !pdb_centroid(anchor_path, site_anchor))) {
                        throw std::runtime_error(
                            entry.pdb_id +
                            ": defined-cleft redocking requires a readable site "
                            "or cleft centroid for pose blinding");
                    }
                    if (!anchor_path.empty() && fs::exists(anchor_path) &&
                        pdb_centroid(anchor_path, site_anchor)) {
                        site_anchor_ptr = &site_anchor;
                        std::cerr << "  [POSE-BLIND] " << entry.pdb_id
                                  << " recentered on site/cleft centroid ("
                                  << site_anchor[0] << ", " << site_anchor[1] << ", "
                                  << site_anchor[2] << ")\n";
                    } else if (config.mode == BenchmarkMode::ORACLE_CEILING) {
                        std::cerr << "  [POSE-BLIND] " << entry.pdb_id
                                  << " random blind (no site centroid for recenter)\n";
                    }
                }
                if (write_blinded_ligand(entry.ligand_path, blinded, blind_seed,
                                         site_anchor_ptr)) {
                    dock_ligand_path = blinded;
                } else {
                    throw std::runtime_error(
                        entry.pdb_id +
                        ": could not blind ligand placement; refusing to run a "
                        "no-seed benchmark with crystal coordinates");
                }
            }

            // ── Rotamer pre-relaxation (Option 3: apo-strain fix) ──────────
            // Pre-relax binding-site sidechains before docking to reduce
            // CF.wal false penalties on near-native poses in apo structures.
            // Gated on config.receptor_rotamer_prep (default false).
            std::string effective_receptor = entry.receptor_path;

            // ── Chain pruning for large multimers ────────────────────────────
            // Large assemblies (octamers, hexamers, tetramers) bloat MIF
            // grid computation and rotamer prep far beyond what the binding
            // pocket requires.  Prune to chains within 12 Å of the binding
            // site centroid before passing the receptor to FlexAIDdS.
            // This is a receptor topology fix, not a scoring change: SURFNET,
            // MIF, and VCT all operate on the trimmed pocket-relevant chains.
            if (use_oracle_geometry) {
                std::string pruned = out_dir + "/" + entry.pdb_id + "_pruned.pdb";
                std::string pruned_rec = prune_receptor_to_site_chains(
                    effective_receptor,
                    entry.binding_site_path,
                    pruned,
                    12.0f,   // Å cutoff: A+B at 3/3.5Å kept; C-H at 13–59Å dropped
                    4);      // only activate for ≥4-chain assemblies
                if (pruned_rec != effective_receptor)
                    effective_receptor = pruned_rec;
            }
            // ── end chain pruning ─────────────────────────────────────────────

            if (config.receptor_rotamer_prep &&
                use_oracle_geometry &&
                config.mode != BenchmarkMode::ORACLE_CEILING)
            {
                std::string prepped = out_dir + "/" + entry.pdb_id + "_prepped.pdb";
                // Re-prep whenever freshness cannot be PROVEN. Reusing an
                // unverifiable rotamer-prepped receptor would change docked
                // geometry with no trace in the receipt.
                const bool need_prep = flexaids::fs_safe::out_of_date(
                    prepped, {entry.receptor_path, entry.binding_site_path});

                if (need_prep) {
                    int n_mod = receptor_prep::prep_receptor_rotamers(
                        entry.receptor_path,
                        entry.binding_site_path,
                        prepped);
                    if (n_mod >= 0) {
                        effective_receptor = prepped;
                        std::cerr << "  [PREP] " << entry.pdb_id
                                  << ": rotamer-prepped " << n_mod
                                  << " pocket residues → " << prepped << "\n";
                    } else {
                        std::cerr << "  [PREP-WARN] " << entry.pdb_id
                                  << ": prep_receptor_rotamers() failed, "
                                     "using unmodified apo receptor\n";
                    }
                } else {
                    effective_receptor = prepped;
                    std::cerr << "  [PREP] " << entry.pdb_id
                              << ": using cached rotamer-prepped receptor\n";
                }
            }
            // ── end rotamer pre-relaxation ──────────────────────────────────

            std::ostringstream cmd;
            if (!entry.cleft_sphere_path.empty() && fs::exists(entry.cleft_sphere_path)) {
                cmd << "FLEXAIDDS_CLEFT_SPHERE_FILE="
                    << shell_quote(entry.cleft_sphere_path) << " ";
                std::cerr << "  [MULTI-CLEFT] " << entry.pdb_id
                          << " using cleft sphere file: "
                          << entry.cleft_sphere_path << "\n";
            }
            // Oracle LOCCLF: pass binding site PDB via env var so top.cpp
            // can skip SURFNET auto-detection and load the oracle spheres.
            // AUTONOMOUS mode must not inject this env var; otherwise a blind
            // run still uses the answer-derived site.
            //
            // COGNATE-REDOCK opt-in (FLEXAIDDS_COGNATE_SITE): allow the known
            // binding site to be injected EVEN in AUTONOMOUS mode.  This composes
            // the literature-standard cognate-redocking protocol — search confined
            // to the known pocket (like ORACLE_CEILING) while retaining every
            // AUTONOMOUS no-leakage property: reference_ligand seed_fraction=0.0,
            // pose_seed_enabled=false, ligand pose-blinded, seed_elitism OFF, and
            // no FLEXAIDDS_SCORE_NATIVE channel.  This is the protocol directly
            // comparable to rDock/GOLD/Vina Astex redocking numbers (known site,
            // ligand pose searched from scratch — NOT a crystal-pose ceiling).
            const bool cognate_site_opt_in = protocol_cfg_.cognate_site;
            const bool inject_oracle_site =
                (config.mode != BenchmarkMode::AUTONOMOUS) || cognate_site_opt_in;
            if (entry.cleft_sphere_path.empty() &&
                inject_oracle_site &&
                !entry.binding_site_path.empty() && fs::exists(entry.binding_site_path)) {
                cmd << "FLEXAIDDS_ORACLE_SITE="
                    << shell_quote(entry.binding_site_path) << " ";
                std::cerr << "  ["
                          << (config.mode == BenchmarkMode::AUTONOMOUS
                                  ? "COGNATE-REDOCK"
                                  : config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK
                                      ? "DEFINED-CLEFT-REDOCK"
                                      : "ORACLE")
                          << "] " << entry.pdb_id
                          << " using binding site: " << entry.binding_site_path << "\n";
            }
            // Native-pose CF diagnostic: score crystal pose before GA, append
            // [NATIVE_CF] to stderr.log.  Pass the unblinded crystal SDF so the
            // scorer sees the correct reference pose, not the blinded input.
            // Skip SCORE_NATIVE in AUTONOMOUS so blind runs have no native CF
            // scoring channel.  DUMP_POP audit is separate: it needs RMSDST only
            // (refstructure/coor_ref for .pop.tsv), never SCORE_NATIVE or seeds.
            const bool native_diag_requested = protocol_cfg_.score_native;
            const char* dump_pop_env = std::getenv("FLEXAIDDS_DUMP_POP");
            const bool dump_pop_on =
                dump_pop_env && dump_pop_env[0] != '\0' &&
                std::strcmp(dump_pop_env, "0") != 0;
            if (config.mode != BenchmarkMode::AUTONOMOUS &&
                (config.mode != BenchmarkMode::DEFINED_CLEFT_REDOCK ||
                 native_diag_requested) &&
                !rmsd_reference_path.empty() && fs::exists(rmsd_reference_path)) {
                cmd << "FLEXAIDDS_SCORE_NATIVE=1 "
                    << "FLEXAIDDS_RMSDST=" << shell_quote(rmsd_reference_path) << " ";
            } else if (dump_pop_on &&
                       !rmsd_reference_path.empty() &&
                       fs::exists(rmsd_reference_path)) {
                // AUTONOMOUS-safe audit: crystal SDF for RMSD dump only.
                cmd << "FLEXAIDDS_RMSDST=" << shell_quote(rmsd_reference_path) << " ";
                std::cerr << "  [DUMP_POP] " << entry.pdb_id
                          << " injecting FLEXAIDDS_RMSDST for .pop.tsv audit "
                          << "(no SCORE_NATIVE, no pose seed)\n";
            }
            cmd << "OMP_NUM_THREADS=" << omp_per_worker << " "
                << "OMP_PLACES=cores "
                << "OMP_PROC_BIND=spread "
                << "OMP_WAIT_POLICY=passive "
                << shell_quote(flexaidds_bin) << " "
                << data_dir_arg
                << shell_quote(effective_receptor) << " "
                << shell_quote(dock_ligand_path) << " "
                << "--config " << shell_quote(config_path) << " ";

            // ── Multi-cleft parallel docking (FLEXAIDDS_MULTI_CLEFT=N) ────────
            // When set, each FlexAIDdS invocation runs N independent GA instances
            // on octree-decomposed spatial sub-regions of the binding site grid.
            // The best pose across all regions is written to <prefix>_0.pdb via
            // the fixed ParallelDockManager::get_best_chromosome() path.
            // N=8 is recommended for M3 Pro (leaves headroom for DatasetRunner).
            {
                if (protocol_cfg_.multi_cleft > 1) {
                    cmd << "--parallel-dock --parallel-dock-regions "
                        << protocol_cfg_.multi_cleft << " ";
                }
            }

            cmd << "-o " << shell_quote(ri_prefix) << " "
                << "2>" << shell_quote(ri_dir + "/stderr.log") << " "
                << ">" << shell_quote(ri_dir + "/stdout.log");

            if (parallel_restarts) {
                // ── Parallel mode: fork inside a bounded launch window ────────
                // Every parent-side artifact for this restart (dock_config.json,
                // blinded ligand, receptor prep) has already been written above,
                // in exactly the same order as the unthrottled path. ONLY the
                // fork is gated, so no child's inputs can change.
                if (par_max_inflight < 0) {
                    par_max_inflight = restart_concurrency_cap(
                        omp_budget_base, omp_per_worker, config.num_threads,
                        protocol_cfg_.max_concurrent_restarts);
                    char capbuf[32];
                    if (par_max_inflight > 0)
                        std::snprintf(capbuf, sizeof capbuf, "%d", par_max_inflight);
                    else
                        std::snprintf(capbuf, sizeof capbuf, "unlimited");
                    fprintf(stderr,
                        "[PARALLEL-RESTART] %s: launch window = %s concurrent "
                        "restart(s) (cpu_budget=%d omp/worker=%d workers=%d)\n",
                        entry.pdb_id.c_str(), capbuf,
                        omp_budget_base, omp_per_worker, config.num_threads);
                }
                // Free a slot before forking. Reaping is FIFO in launch order,
                // so par_pids stays ordered by ri and the failure fold below is
                // bit-for-bit what the unthrottled drain produced.
                while (par_max_inflight > 0 &&
                       par_reap_cursor < par_pids.size() &&
                       static_cast<int>(par_pids.size() - par_reap_cursor)
                           >= par_max_inflight) {
                    reap_restart(par_pids[par_reap_cursor]);
                    ++par_reap_cursor;
                }
                pid_t rp = proc_guard_->fork_exec(cmd.str());
                par_pids.push_back({rp, ri, std::chrono::steady_clock::now()});
                if (rp < 0) {
                    std::cerr << "[PARALLEL-RESTART] " << entry.pdb_id
                              << " ri=" << ri << " fork_exec failed\n";
                }
            } else {
                // ── Sequential mode (original behaviour) ─────────────────────
                bench::Timer dock_timer;
                dock_timer.start();

                int ri_ret = exec_dock(cmd.str(), config.per_job_timeout_s);

                dock_timer.stop();
                if (ri == 0) {
                    ret = ri_ret;
                    result.wall_time_s = dock_timer.elapsed_s();
                } else {
                    if (ri_ret != 0) ret = ri_ret;  // propagate any failure
                    result.wall_time_s += dock_timer.elapsed_s();
                }
            }
            all_prefixes.push_back(ri_prefix);

            }  // end multi-restart loop (ri)

            // ── Drain parallel restarts (all forked above, now wait for each) ─
            // Children have been running concurrently since their respective
            // fork_exec() calls.  Waiting sequentially here is correct: by the
            // time wait_with_timeout(r0) returns, r1 and r2 are likely already
            // done (same T_dock budget), so their waits return immediately.
            // Remaining timeout = per_job_timeout - elapsed since that restart's
            // fork, ensuring no restart silently outlives the budget.
            if (parallel_restarts && !par_pids.empty()) {
                // par_pids is in launch order (== ri order); entries already
                // reaped by the launch window are no-ops here and contribute
                // their recorded exit code, so the fold sees the identical
                // sequence of (ri, ret) pairs the unthrottled path produced.
                std::vector<RestartResult> restart_rets;
                restart_rets.reserve(par_pids.size());
                for (auto& rp : par_pids) {
                    reap_restart(rp);
                    restart_rets.push_back({rp.ri, rp.ret});
                }
                ret = fold_restart_return_codes(restart_rets, ret);
                // Wall time = elapsed from first fork to last finish.
                result.wall_time_s = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - par_wall_start).count();
                fprintf(stderr,
                    "[PARALLEL-RESTART] %s: %d restarts completed in %.1fs wall\n",
                    entry.pdb_id.c_str(), n_restarts, result.wall_time_s);
            }
        }  // end if (!skip)

        // ── Build pooled prefix list for Fix B selection ─────────────────────
        // For fresh runs, all_prefixes was populated by the restart loop above.
        // For cached (skip=true) runs we reconstruct from whatever restart subdirs
        // are already on disk.  This ensures re-scored runs automatically gain
        // benefit from any previously-completed restarts.
        if (all_prefixes.empty()) {
            for (int ri = 0; ri < n_restarts; ri++) {
                std::string ri_dir2    = (ri == 0) ? out_dir
                    : (out_dir + "/r" + std::to_string(ri));
                std::string ri_prefix2 = (ri == 0) ? out_prefix
                    : (ri_dir2 + "/" + entry.pdb_id);
                // FO dual-suffix heads (prefix_minPts_rank.pdb) must count too —
                // otherwise FO-only restarts are dropped from the election/BCR pool.
                if (has_emitted_cluster_heads(ri_prefix2))
                    all_prefixes.push_back(ri_prefix2);
            }
            if (all_prefixes.empty()) all_prefixes.push_back(out_prefix);
        }
        if (n_restarts > 1) {
            std::cerr << "  [POOL] " << entry.pdb_id
                      << " pooling " << all_prefixes.size()
                      << "/" << n_restarts << " restart(s) for Fix B selection\n";
        }

        // ── Parse results ────────────────────────────────────────────────
        // Shared by both the fresh-run and cached-run paths.
        // Check for output files: <prefix>_INI.pdb, clustered PDBs
        int n_poses = 0;
        float best_cf = std::numeric_limits<float>::infinity();
        float best_dG = 0.0f;

        // Count clustered output PDBs
        try {
            for (const auto& f : fs::directory_iterator(out_dir)) {
                std::string fname = f.path().filename().string();
                // FlexAID output: <prefix>_mode_N.pdb or <prefix>_cluster_N.pdb
                if ((fname.find("_mode_") != std::string::npos ||
                     fname.find("_cluster_") != std::string::npos) &&
                    fname.size() > 4 && fname.substr(fname.size()-4) == ".pdb") {
                    n_poses++;
                }
            }
        } catch (...) {}

        // Parse stdout for n_chrom_snapshot, CF scores, and clash diagnostics
        std::ifstream stdout_file(stdout_path);  // stdout_path declared above
        long clashed_count = 0, total_evals = 0;
        // -1 == the engine did not report a count. NOT zero, NOT derived.
        long evals_actual_parsed = -1;
        float free_energy_F = 0.0f;
        bool have_free_energy = false;
        float mean_energy_E = 0.0f;
        bool have_mean_energy = false;
        float entropy_conf_S = 0.0f;
        bool have_entropy_conf = false;
        float shannon_conf_nats = 0.0f;
        bool have_shannon_conf_nats = false;
        float h_final_parsed = 0.0f;
        bool have_h_final = false;
        DatasetThermoLog thermo_log;
        if (stdout_file.is_open()) {
            std::string line;
            while (std::getline(stdout_file, line)) {
                thermo_log.consume(line);
                // "n_chrom_snapshot=N" — total individuals evaluated
                if (line.find("n_chrom_snapshot=") != std::string::npos) {
                    auto pos = line.find('=');
                    if (pos != std::string::npos) {
                        try {
                            long snap = std::stol(line.substr(pos+1));
                            n_poses = std::max(n_poses, static_cast<int>(snap));
                            total_evals = std::max(total_evals, snap);
                        } catch (...) {}
                    }
                }
                // "[EVALS] evals_actual=N" — the true CF-evaluation count,
                // emitted on the engine's normal exit path. Recorded verbatim
                // and never derived: if this line is absent the field stays -1
                // so a consumer can tell "not reported" from "zero".
                if (line.find("evals_actual=") != std::string::npos) {
                    auto pos = line.find("evals_actual=");
                    try {
                        evals_actual_parsed =
                            std::stol(line.substr(pos + std::strlen("evals_actual=")));
                    } catch (...) {}
                }
                // "individuals clashed=N"
                if (line.find("individuals clashed=") != std::string::npos) {
                    auto pos = line.find("clashed=");
                    if (pos != std::string::npos) {
                        try { clashed_count = std::stol(line.substr(pos+8)); }
                        catch (...) {}
                    }
                }
                // "individuals skipped=N"
                if (line.find("individuals skipped=") != std::string::npos) {
                    auto pos = line.find("skipped=");
                    if (pos != std::string::npos) {
                        try {
                            long skipped = std::stol(line.substr(pos+8));
                            total_evals = std::max(total_evals, clashed_count + skipped);
                        } catch (...) {}
                    }
                }
                // "H_final = N"  (Shannon entropy at convergence)
                if (line.find("H_final") != std::string::npos) {
                    auto pos = line.find('=');
                    if (pos != std::string::npos) {
                        try {
                            h_final_parsed = std::stof(line.substr(pos+1));
                            have_h_final = true;
                        }
                        catch (...) {}
                    }
                }
                // "[THERMO] G_bind=X H_vct=X H_vct_raw=X n_heavy=N TdS_shannon=X TdS_vib=X D_vib=X compensation=X"
                if (line.find("[THERMO]") != std::string::npos) {
                    auto parse_tag = [&](const char* tag) -> float {
                        auto pos = line.find(tag);
                        if (pos == std::string::npos) return 0.0f;
                        pos += std::strlen(tag);
                        try { return std::stof(line.substr(pos)); } catch (...) { return 0.0f; }
                    };
                    auto parse_int_tag = [&](const char* tag) -> int {
                        auto pos = line.find(tag);
                        if (pos == std::string::npos) return 0;
                        pos += std::strlen(tag);
                        try { return std::stoi(line.substr(pos)); } catch (...) { return 0; }
                    };
                    result.thermo_G_bind        = parse_tag("G_bind=");
                    result.thermo_H_vct         = parse_tag("H_vct=");
                    result.thermo_H_vct_raw     = parse_tag("H_vct_raw=");
                    result.thermo_n_heavy       = parse_int_tag("n_heavy=");
                    result.thermo_TdS_shannon   = parse_tag("TdS_shannon=");
                    result.thermo_TdS_vib       = parse_tag("TdS_vib=");
                    result.thermo_D_vib         = parse_tag("D_vib=");
                    result.thermo_compensation  = parse_tag("compensation=");
                    result.has_thermo           = true;
                }
                // "[THERMO2] report_T=X I_ES=X CF_r2s=X regime=STRING"
                if (line.find("[THERMO2]") != std::string::npos) {
                    auto parse_tag = [&](const char* tag) -> float {
                        auto pos = line.find(tag);
                        if (pos == std::string::npos) return 0.0f;
                        pos += std::strlen(tag);
                        try { return std::stof(line.substr(pos)); } catch (...) { return 0.0f; }
                    };
                    result.thermo_report_T = parse_tag("report_T=");
                    result.thermo_I_ES     = parse_tag("I_ES=");
                    result.thermo_CF_r2s   = parse_tag("CF_r2s=");
                    {
                        auto pos = line.find("regime=");
                        if (pos != std::string::npos) {
                            pos += std::strlen("regime=");
                            auto end = line.find_first_of(" \t\r\n", pos);
                            result.thermo_binding_regime =
                                line.substr(pos, end == std::string::npos ? std::string::npos : end - pos);
                        }
                    }
                    result.has_thermo2 = true;
                }
                // P1: [GRAND] log_Z=... from BindingPopulation ensemble (emitted by top/cluster hook)
                if (line.find("[GRAND]") != std::string::npos && line.find("log_Z=") != std::string::npos) {
                    auto pos = line.find("log_Z=");
                    if (pos != std::string::npos) {
                        pos += 6;
                        try { result.ensemble_log_Z = std::stod(line.substr(pos)); } catch (...) {}
                    }
                }
                // "[THERMO_SNAP gen=N] TdS_shannon=V"
                if (line.find("[THERMO_SNAP") != std::string::npos) {
                    auto parse_snap_val = [&]() -> float {
                        auto pos = line.find("TdS_shannon=");
                        if (pos == std::string::npos) return std::numeric_limits<float>::quiet_NaN();
                        pos += std::strlen("TdS_shannon=");
                        try { return std::stof(line.substr(pos)); }
                        catch (...) { return std::numeric_limits<float>::quiet_NaN(); }
                    };
                    if (line.find("gen=500") != std::string::npos)
                        result.thermo_TdS_shannon_gen500  = parse_snap_val();
                    else if (line.find("gen=1000") != std::string::npos)
                        result.thermo_TdS_shannon_gen1000 = parse_snap_val();
                }
                // "  Shannon conf entropy    = N nats"
                if (line.find("Shannon conf entropy") != std::string::npos) {
                    auto pos = line.find('=');
                    if (pos != std::string::npos) {
                        try {
                            shannon_conf_nats = std::stof(line.substr(pos+1));
                            have_shannon_conf_nats = true;
                        } catch (...) {}
                    }
                }
                // Extract best contact-function score from pose remarks or GA trace lines.
                if (line.find("REMARK CF=") != std::string::npos ||
                    line.find("cf=") != std::string::npos) {
                    auto pos = line.find("CF=");
                    size_t value_offset = 3;
                    if (pos == std::string::npos) {
                        pos = line.find("cf=");
                        value_offset = 3;
                    }
                    if (pos != std::string::npos) {
                        try {
                            const float cf = std::stof(line.substr(pos + value_offset));
                            if (std::isfinite(cf)) best_cf = std::min(best_cf, cf);
                        } catch (...) {}
                    }
                }
                // Thermodynamic output lines
                if (line.find("dG=") != std::string::npos || line.find("ΔG=") != std::string::npos) {
                    auto pos = line.find("=");
                    if (pos != std::string::npos) {
                        try { best_dG = std::stof(line.substr(pos+1)); }
                        catch (...) {}
                    }
                }
            }
        }
        free_energy_F = thermo_log.free_energy;
        have_free_energy = thermo_log.have_free_energy;
        mean_energy_E = thermo_log.mean_energy;
        have_mean_energy = thermo_log.have_mean_energy;
        entropy_conf_S = thermo_log.configurational_entropy;
        have_entropy_conf = thermo_log.have_configurational_entropy;

        // ── Parse [NATIVE_CF] from stderr.log ────────────────────────────────
        // Line format (emitted by native_score.cpp):
        //   [NATIVE_CF] cf=<total> breakdown=com:<v>,wal:<v>,sas:<v>,con:<v>,...
        //   (ten get_cf_evalue channels; parser reads only cf=)
        {
            std::string stderr_path = out_dir + "/stderr.log";
            std::ifstream nf(stderr_path);
            if (nf.is_open()) {
                std::string nline;
                while (std::getline(nf, nline)) {
                    if (nline.find("[NATIVE_CF]") != std::string::npos) {
                        auto pos = nline.find("cf=");
                        if (pos != std::string::npos) {
                            try {
                                // stof stops at first non-numeric char (space)
                                result.cf_native = std::stof(nline.substr(pos + 3));
                            } catch (...) {}
                            break;  // got the value line; stop scanning
                        }
                        // WARN line (no cf=) — keep scanning for the value line
                    }
                }
            }
        }

        if (skip && cached_csv_success) {
            n_poses = std::max(n_poses, cached_csv_num_poses);
            best_cf = cached_csv_best_score;
            best_dG = cached_csv_predicted_dg;
            result.wall_time_s = cached_csv_wall_time_s;
        }

        // ── Clash diagnostics ────────────────────────────────────────────────
        if (total_evals <= 0 && config.ga_population > 0 && config.ga_generations > 0) {
            total_evals = static_cast<long>(config.ga_population) *
                          static_cast<long>(config.ga_generations);
        }
        result.individuals_clashed = clashed_count;
        result.individuals_total   = total_evals;
        // evals_actual is a PER-TARGET total, so it must span every engine
        // process the target ran, not just the one whose stdout we parsed above.
        // MEASURED 2026-09-18 on 1G9V at pop 1000 / gen 2000 / restarts 5: the
        // top-level process reported 3,524,539 while r1..r4 reported 3,515,610 /
        // 3,502,372 / 3,522,625 / 3,522,621 — so reading one log understates the
        // target's search effort by ~5x. Summed, the target consumed 17,587,767.
        //
        // CORRECTION 2026-09-19 — an earlier version of this comment (and of the
        // PR that landed it) said the derivation "UNDERCOUNTS by 1.76x", from
        // 17,587,767 against a nominal 10,000,000 = ga_population x generations x
        // restarts. That was the WRONG DENOMINATOR. The engine SCALES population
        // by ligand flexibility before running: [EVAL-SCALE] reports
        // pop_base=1000 pop_effective=1750 for 1G9V (n_flex_bonds=7), so 1000 was
        // never the population that ran. Against pop_effective the derivation is
        // accurate, measured on two independent campaign targets:
        //     1GM8  n_flex=5  pop_eff 1250  measured 12,556,460  ratio 1.005
        //     1G9V  n_flex=7  pop_eff 1750  measured 17,528,846  ratio 1.002
        // and the "1.76x" was almost exactly 1750/1000.
        //
        // The counter is still the right instrument, for reasons that do NOT
        // depend on that retracted claim: (a) the generation loop can exit early
        // on an operator STOP file without marking the restart short, so any
        // derivation is unfalsifiable from stored data; (b) individuals_total
        // reached no CSV writer at all; and (c) pop_effective appears in no
        // receipt field, so a reader cannot reconstruct the right denominator
        // from the stored artifacts even knowing the rule.
        //
        // FAIL-CLOSED IS PRESERVED: the sum starts from the parsed top-level
        // value and only adds restart logs that actually carry a count. If NO
        // process reported one, the field stays -1 rather than becoming 0.
        if (evals_actual_parsed >= 0) {
            try {
                for (const auto& d : fs::directory_iterator(out_dir)) {
                    if (!d.is_directory()) continue;
                    const std::string rn = d.path().filename().string();
                    if (rn.size() < 2 || rn[0] != 'r') continue;
                    if (!std::all_of(rn.begin() + 1, rn.end(),
                                     [](unsigned char c){ return std::isdigit(c); })) continue;
                    std::ifstream rf(d.path().string() + "/stdout.log");
                    if (!rf.is_open()) continue;
                    std::string rl;
                    while (std::getline(rf, rl)) {
                        auto rp = rl.find("evals_actual=");
                        if (rp == std::string::npos) continue;
                        try {
                            evals_actual_parsed +=
                                std::stol(rl.substr(rp + std::strlen("evals_actual=")));
                        } catch (...) {}
                    }
                }
            } catch (...) {}   // restart logs are best-effort; the top-level count stands
        }
        // Deliberately assigned from the PARSED value only. The
        // pop x generations fallback above rewrites total_evals; it must
        // never reach this field, which exists precisely to be absent
        // when the engine did not witness the search effort.
        result.evals_actual        = evals_actual_parsed;
        if (total_evals > 0) {
            result.clash_rate = std::min(1.0f,
                static_cast<float>(clashed_count) / static_cast<float>(total_evals));
        }
        // "Stuck" means the run exited without any saved pose/snapshot; do not
        // reject a completed run solely because FlexAID's cumulative clash counter
        // exceeds the saved-snapshot count.
        result.stuck = (n_poses == 0 && result.clash_rate > 0.95f && have_free_energy && free_energy_F > 0.0f);
        if (result.stuck) {
            std::cerr << "  [STUCK] " << entry.pdb_id
                      << "  clash=" << std::fixed << std::setprecision(1)
                      << (result.clash_rate * 100.0f) << "%"
                      << "  F~=" << free_energy_F << " [proxy scale]"
                      << "  — likely bad SDF bonds or grid placement\n";
        }

        // Layer 1: pre-compute seed_elitism_override for both pose-selection calls.
        // Matches receipt_seed_elitism above: force OFF for all claim modes
        // including UNSET (CLI default). Only ORACLE_CEILING keeps seed elitism.
        const int sel_elitism_ovr =
            (config.mode == BenchmarkMode::ORACLE_CEILING) ? 1 :
            (config.mode == BenchmarkMode::AUTONOMOUS ||
             config.mode == BenchmarkMode::DEFINED_CLEFT_REDOCK ||
             config.mode == BenchmarkMode::UNSET) ? 0 : -1;

        // ── best_score: CF/contact-function scoring proxy of the EMITTED pose ──
        // CSV column `best_score` is the Voronoi CF of the elected pose (NOT free
        // energy / ΔG). Prefer the emitted REMARK CF, not the stdout-trace min:
        // the GA trace ("... cf=...") includes the gen-0 seeded population. With
        // seed_fraction≈0.90 those seeded chromosomes start AT the crystal pose,
        // so min(cf= over stdout) collapses onto cf_native — best_score would echo
        // the crystal score rather than the GA's emitted result (see
        // project_pose_emission_blowup / project_vct_degeneracy_is_conflation).
        // After the P0 emission fix (920609d) each emitted rank pose carries a
        // valid "REMARK CF=" (its app_evalue). Report the CF of the SAME pose the
        // frequency-gated selector (Fix B) picks for the RMSD, so best_score and
        // rmsd_to_crystal always describe one pose. Fall back to the stdout-trace
        // min only if no emitted pose with a REMARK CF is found.
        {
            auto sel = select_pose_freq_gated_pooled(
                all_prefixes, sel_elitism_ovr, cf_window_selector_,
                &protocol_cfg_, static_cast<double>(config.temperature));
            if (!sel.first.empty() && std::isfinite(sel.second))
                best_cf = sel.second;
        }

        if (!std::isfinite(best_cf)) best_cf = 0.0f;
        result.num_poses = n_poses;
        result.best_score = best_cf;  // CF proxy; column name is historical

        // ── Fix 2 (revised): seed-echo detection ────────────────────────
        // Moved to the pose-election site below (after best_pose_pdb is
        // finalised including consensus re-ranking).  Path-based: elected
        // path ending in "_INI.pdb" → ini_elitism; anything else → ga_cluster.
        // The old CF-tolerance ±0.01 missed cases like 1SJ0 (diff=0.17).
        result.seed_echo = false;   // overwritten below once best_pose_pdb is known
        // predicted_dG CSV column: ensemble F estimate when Post-GA Helmholtz F
        // is available; otherwise best_dG parse or CF fallback. NOT experimental
        // binding free energy ΔG unless the full validated ledger path applies.
        // Machine-readable flags: has_free_energy + cf_fallback (never treat CF
        // as experimental ΔG_bind).
        {
            const auto dg = make_predicted_dg(
                have_free_energy, free_energy_F, best_dG, best_cf);
            result.predicted_dG = dg.predicted_dG;
            result.has_free_energy = dg.has_free_energy;
            result.cf_fallback = dg.cf_fallback;
            if (skip && cached_csv_success) {
                // Cached rows may already carry provenance; prefer those flags
                // when the columns exist so a resume does not relabel F as CF.
                if (cached_csv_has_free_energy) {
                    result.has_free_energy = true;
                    result.cf_fallback = cached_csv_cf_fallback;
                }
            }
        }
        // Keep the GA collapse diagnostic alive under its own name.
        result.search_entropy_proxy = have_h_final ? h_final_parsed : 0.0f;

        // Thermodynamic Shannon entropy is the conformational -Σ p_i ln p_i over
        // the Boltzmann ensemble. Prefer the explicit ShannonThermoStack line; if
        // absent, reconstruct it from S_conf = kB * H. Legacy runs that only
        // emitted H_final fall back to that proxy so old CSVs stay usable.
        if (have_shannon_conf_nats) {
            result.shannon_entropy = shannon_conf_nats;
        } else if (have_entropy_conf) {
            result.shannon_entropy =
                entropy_conf_S / static_cast<float>(statmech::kB_kcal);
        } else if (have_h_final) {
            result.shannon_entropy = h_final_parsed;
        }

        // Configurational thermodynamic ledger (ensemble estimates, not exp. ΔG):
        //   F_est ≈ Helmholtz F from StatMech (stored in predicted_dG column)
        //   ΔH_est ≈ <E>
        //   TΔS_est = <E> - F = T * S_conf = kBT * H_conf
        const float temperature_K = static_cast<float>(config.temperature);
        const float kBT = static_cast<float>(statmech::kB_kcal) * temperature_K;
        if (have_free_energy && have_mean_energy) {
            result.predicted_dH  = mean_energy_E;
            result.predicted_TdS = mean_energy_E - free_energy_F;
        } else if (have_free_energy && have_entropy_conf) {
            result.predicted_TdS = temperature_K * entropy_conf_S;
            result.predicted_dH  = result.predicted_dG + result.predicted_TdS;
        } else if (have_free_energy && have_shannon_conf_nats) {
            result.predicted_TdS = kBT * shannon_conf_nats;
            result.predicted_dH  = result.predicted_dG + result.predicted_TdS;
        } else if (have_free_energy && have_h_final) {
            // Legacy fallback for pre-ShannonThermoStack logs.
            result.predicted_TdS = kBT * h_final_parsed;
            result.predicted_dH  = result.predicted_dG + result.predicted_TdS;
        }

        // Runtime completion is tracked separately from benchmark success.
        // The latter is only true once we have a valid pose RMSD under 2 Å.
        result.docking_exit_code = skip ? cached_docking_exit_code : ret;
        const bool docking_completed = (result.docking_exit_code == 0 && n_poses > 0 &&
                                        !result.stuck && (!skip || cached_docking_completed));
        result.docking_completed = docking_completed;
        if (!docking_completed && result.rmsd_fail_reason == "none")
            result.rmsd_fail_reason = "docking_incomplete";

        // If the dock produced no output, surface stderr for clues.
        //
        // This used to be gated on `ret == 0`, which skipped the no-poses case
        // most in need of explaining: a TIMEOUT returns -1 from
        // SubprocessGuard::wait_with_timeout and also yields zero poses, so the
        // one diagnostic written to explain "no poses" declined to run exactly
        // when the [TIMEOUT] line it would have surfaced was sitting in
        // stderr.log.  Widened to any zero-pose outcome, with the exit code
        // named so the two cases stay distinguishable in the console output.
        if (n_poses == 0) {
            std::string stderr_path = out_dir + "/stderr.log";
            std::ifstream stderr_file(stderr_path);
            if (stderr_file.is_open()) {
                std::string err_line;
                int err_lines = 0;
                std::cerr << "  [WARN] " << entry.pdb_id
                          << " produced no output poses (exit " << result.docking_exit_code
                          << "). stderr:\n";
                while (std::getline(stderr_file, err_line) && err_lines < 5) {
                    std::cerr << "    " << err_line << "\n";
                    err_lines++;
                }
            }
        }

        // RMSD: compute from best-pose PDB vs crystal ligand SDF coordinates.
        // Both encode the same molecule in the same atom order, so we compute
        // positional RMSD directly without alignment (self-docking) or use
        // minimum-distance matching for cross-docking.
        // Elected pose path and crystal coordinates are hoisted so all
        // validators can be tied to the final immutable elected artifact.
        std::string elected_pose_pdb;
        std::vector<std::array<float,3>> crystal_xyz;
        std::vector<std::string> crystal_elem;
        if (docking_completed &&
            !rmsd_reference_path.empty() &&
            fs::exists(rmsd_reference_path)) {
            // Frequency-gated cluster selection (v24 Fix B). The plain min-CF
            // rule picks the deeper-but-wrong "off-native CF minimum"; the
            // near-native cluster is almost always the populated runner-up.
            //
            // SCOPE: this elects over `all_prefixes` — EVERY restart, pooled.
            // It is select_pose_freq_gated_POOLED(), not the single-prefix
            // select_pose_freq_gated(); the latter has no callers and is dead
            // code kept only for reference. The distinction is not cosmetic:
            // this comment previously named the single-prefix helper, and that
            // is the most likely origin of the standing (and measurably false)
            // belief that "the engine elects from restart 0 only". Measured on
            // the three stored 84-target Astex arms: the `[POOL]` receipt reads
            // `pooling 3/3` on 254/254 target receipts, and the `[ELECTED-POSE]`
            // receipt shows a restart OTHER than r0 winning on 165/252 cells
            // (65.5%). Cross-restart pooling is the DEFAULT and has been.
            //
            // The elector drops degenerate (CF≈0) poses, prefers clusters with
            // Frequency>1, admits `_INI.pdb` seeds under seed-anchored elitism,
            // and returns the min-CF pose within the chosen pool (see helper
            // definition near compute_pose_ligand_rmsd). What the pool is
            // pooled OVER is settled above; what the election OPTIMISES over it
            // is selectable via FLEXAIDDS_POOLED_ELECTION (pooled_election.h).
            // elected_pose_for_pb lives outside this block for PoseBust post-pass.
            std::string best_pose_pdb = select_pose_freq_gated_pooled(
                all_prefixes, sel_elitism_ovr, cf_window_selector_,
                &protocol_cfg_, static_cast<double>(config.temperature)).first;
            // Fallback: no scored pose found — take first available pose file from any restart.
            if (best_pose_pdb.empty()) {
                for (const auto& pfx : all_prefixes) {
                    auto heads = enumerate_emitted_cluster_heads(pfx);
                    if (!heads.empty()) {
                        best_pose_pdb = heads.front().path;
                        break;
                    }
                }
            }

            // ── v50 Lever 3: cross-restart cluster consensus re-ranking ──────
            // Blind signal (no crystal coords, no oracle): reward a pose whose
            // basin is independently rediscovered by multiple restarts.  If N
            // independent thermodynamic trajectories converge to the same
            // geometry, that basin is more likely the true free-energy minimum
            // than one only a single restart finds.  Pool = every emitted cluster
            // pose across all restart prefixes.  For each candidate, consensus =
            // number of OTHER restart prefixes that have ≥1 pose within δ=1.5 Å
            // (Hungarian heavy-atom RMSD, via pose_pose_rmsd).  Re-rank by
            // PRIMARY consensus (desc), SECONDARY CF (asc); the winner becomes the
            // reported pose. Gated by FLEXAIDDS_CONSENSUS_SCORER and disabled by
            // default because it is a diagnostic heuristic, not a preregistered
            // benchmark endpoint. It needs at least two restart
            // prefixes to carry any cross-restart signal.
            {
                const bool consensus_on = protocol_cfg_.consensus_scorer;
                if (consensus_on && all_prefixes.size() >= 2 && !best_pose_pdb.empty()) {
                    constexpr float kConsensusDelta = 1.5f;
                    struct Cand {
                        std::string path;
                        int         pfx_id = 0;
                        float       cf = std::numeric_limits<float>::infinity();
                        float       cf_com = std::numeric_limits<float>::infinity();
                        float       cf_wal = 0.0f;
                        std::vector<std::array<float,3>> xyz;
                        std::vector<std::string>         elem;
                    };
                    std::vector<Cand> pool;
                    for (size_t ip = 0; ip < all_prefixes.size(); ++ip) {
                        const std::string& pfx = all_prefixes[ip];
                        for (const auto& head : enumerate_emitted_cluster_heads(pfx)) {
                            const std::string& cand = head.path;
                            Cand c;
                            c.path   = cand;
                            c.pfx_id = static_cast<int>(ip);
                            if (!load_pose_ligand_coords(cand, c.xyz, c.elem)) continue;
                            std::ifstream pf(cand);
                            std::string   pl;
                            while (std::getline(pf, pl)) {
                                auto pos = pl.find("REMARK CF=");
                                if (pos != std::string::npos) {
                                    try { c.cf = std::stof(pl.substr(pos + 10)); }
                                    catch (...) {}
                                    continue;
                                }
                                pos = pl.find("REMARK CF.com=");
                                if (pos != std::string::npos) {
                                    try { c.cf_com = std::stof(pl.substr(pos + 14)); }
                                    catch (...) {}
                                    continue;
                                }
                                pos = pl.find("REMARK CF.wal=");
                                if (pos != std::string::npos) {
                                    try { c.cf_wal = std::stof(pl.substr(pos + 14)); }
                                    catch (...) {}
                                    continue;
                                }
                            }
                            if (std::isfinite(c.cf) && !std::isfinite(c.cf_com))
                                c.cf_com = c.cf;
                            pool.push_back(std::move(c));
                        }
                    }
                    if (pool.size() >= 2) {
                        std::vector<int> consensus(pool.size(), 0);
                        for (size_t i = 0; i < pool.size(); ++i) {
                            std::set<int> agreeing;   // distinct OTHER prefixes
                            for (size_t j = 0; j < pool.size(); ++j) {
                                if (pool[j].pfx_id == pool[i].pfx_id) continue;
                                float r = pose_pose_rmsd(pool[i].xyz, pool[i].elem,
                                                         pool[j].xyz, pool[j].elem);
                                if (r <= kConsensusDelta) agreeing.insert(pool[j].pfx_id);
                            }
                            consensus[i] = static_cast<int>(agreeing.size());
                        }
                        // Narrow selector rescue to 1Q4G-like medium-entropy,
                        // high-pose-count cases; avoid diffuse tails such as 1TW6.
                        const bool high_entropy_gate =
                            have_h_final &&
                            result.search_entropy_proxy >= 0.8f &&
                            result.search_entropy_proxy <= 1.2f &&
                            n_poses >= 80 &&
                            n_poses <= 200;
                        const bool low_entropy_gate =
                            have_h_final &&
                            result.search_entropy_proxy <= 0.45f &&
                            n_poses <= 1;

                        int best_i = -1;
                        if (high_entropy_gate) {
                            auto score = [&](size_t i) {
                                return static_cast<double>(pool[i].cf) +
                                       2.0 * static_cast<double>(pool[i].cf_wal) -
                                       6.0 * static_cast<double>(consensus[i]);
                            };
                            for (size_t i = 0; i < pool.size(); ++i) {
                                if (best_i < 0 ||
                                    score(i) < score(static_cast<size_t>(best_i)) ||
                                    (score(i) == score(static_cast<size_t>(best_i)) &&
                                     pool[i].cf < pool[best_i].cf)) {
                                    best_i = static_cast<int>(i);
                                }
                            }
                        } else if (low_entropy_gate) {
                            for (size_t i = 0; i < pool.size(); ++i) {
                                if (best_i < 0 ||
                                    pool[i].cf_com < pool[best_i].cf_com ||
                                    (pool[i].cf_com == pool[best_i].cf_com &&
                                     pool[i].cf < pool[best_i].cf)) {
                                    best_i = static_cast<int>(i);
                                }
                            }
                        } else {
                            // Default: consensus desc, then CF asc.
                            for (size_t i = 0; i < pool.size(); ++i) {
                                if (best_i < 0 ||
                                    consensus[i] > consensus[best_i] ||
                                    (consensus[i] == consensus[best_i] &&
                                     pool[i].cf < pool[best_i].cf)) {
                                    best_i = static_cast<int>(i);
                                }
                            }
                        }
                        int sel_i = -1;
                        for (size_t i = 0; i < pool.size(); ++i)
                            if (pool[i].path == best_pose_pdb) { sel_i = static_cast<int>(i); break; }
                        auto base = [](const std::string& p) {
                            auto s = p.find_last_of('/');
                            return s == std::string::npos ? p : p.substr(s + 1);
                        };
                        std::cerr << "  [CONSENSUS] " << entry.pdb_id
                                  << ": mode="
                                  << (high_entropy_gate ? "entropy-midwall" :
                                      low_entropy_gate  ? "entropy-contact" :
                                                          "consensus")
                                  << " sel_pose=" << base(best_pose_pdb)
                                  << " consensus=" << (best_i >= 0 ? consensus[best_i] : 0)
                                  << " best_consensus_pose="
                                  << (best_i >= 0 ? base(pool[best_i].path)
                                                  : std::string("none"))
                                  << " CF_B=" << std::fixed << std::setprecision(3)
                                  << (best_i >= 0 ? pool[best_i].cf : 0.0f)
                                  << " (sel_consensus="
                                  << (sel_i >= 0 ? consensus[sel_i] : -1) << ")\n";
                        if (best_i >= 0) {
                            // v124 Guard: the INI seed elected by seed_elitism is
                            // NOT in the cluster pool (sel_i==-1), so the consensus
                            // block compares only GA clusters against each other and
                            // can blindly override the INI with a thermodynamically
                            // inferior cluster (higher CF = worse energy).  Root
                            // cause for 1XOZ/1R55: all GA clusters clashed (CF >> 0)
                            // while INI CF is negative — consensus picks any cluster,
                            // ignoring that it's energetically worse.
                            //
                            // Fix: when the currently-elected pose is an INI seed
                            // (ends with _INI.pdb, sel_i==-1) and the consensus
                            // winner's CF is thermodynamically worse than the INI's
                            // CF, protect the INI from the override.
                            {
                                // CF-best candidate in the pool, for rank0_demoted.
                                // Defined against min-CF rather than pool order so the
                                // field does not change meaning if the pool is re-sorted.
                                // Ties resolve to the first index, so an elected pose
                                // tied on CF reads as demoted -- rare, and documented
                                // rather than special-cased.
                                int cf_best_i = -1;
                                for (size_t i = 0; i < pool.size(); ++i)
                                    if (cf_best_i < 0 || pool[i].cf < pool[cf_best_i].cf)
                                        cf_best_i = static_cast<int>(i);
                                const std::string ini_sfx = "_INI.pdb";
                                const bool elected_is_ini =
                                    best_pose_pdb.size() >= ini_sfx.size() &&
                                    best_pose_pdb.compare(
                                        best_pose_pdb.size() - ini_sfx.size(),
                                        ini_sfx.size(), ini_sfx) == 0;
                                const bool consensus_winner_is_worse =
                                    sel_i < 0 && elected_is_ini &&
                                    std::isfinite(result.best_score) &&
                                    pool[best_i].cf > result.best_score;
                                if (consensus_winner_is_worse) {
                                    std::cerr << "  [CONSENSUS-GUARD] " << entry.pdb_id
                                              << ": INI seed (CF=" << std::fixed
                                              << std::setprecision(4) << result.best_score
                                              << ") protected from "
                                              << (high_entropy_gate ? "entropy-midwall" :
                                                  low_entropy_gate  ? "entropy-contact"
                                                                    : "consensus")
                                              << " override (winner CF="
                                              << pool[best_i].cf << ")\n";
                                    // The override was VETOED: the reported pose is the
                                    // protected INI seed, not pool[best_i].  Recording
                                    // the gate mode here would name a rule that did not
                                    // decide this pose.
                                    result.election_mode   = "guard-protected";
                                    result.consensus_count = -1;  // INI is not in the pool
                                    result.rank0_demoted   = false;
                                } else {
                                    best_pose_pdb = pool[best_i].path;
                                    // Keep best_score describing the SAME pose now reported.
                                    if (std::isfinite(pool[best_i].cf))
                                        result.best_score = pool[best_i].cf;
                                    // Record against the ELECTED pose (best_i), not the
                                    // incumbent it replaced (sel_i).  The stderr line
                                    // above prints both deliberately -- consensus= for
                                    // the winner, sel_consensus= for the incumbent -- and
                                    // these fields describe the pose whose RMSD lands on
                                    // this row.
                                    result.election_mode = high_entropy_gate ? "entropy-midwall"
                                                         : low_entropy_gate  ? "entropy-contact"
                                                                             : "consensus";
                                    result.consensus_count = consensus[best_i];
                                    result.rank0_demoted =
                                        (cf_best_i >= 0 && best_i != cf_best_i);
                                }
                            }
                        }
                    }
                }
            }

            if (!best_pose_pdb.empty()) {
                // ── Fix 2 (revised): path-based seed-echo + pose_source ──────
                // "_INI.pdb" suffix → crystal-seeded chromosome elected by
                // seed_elitism; any other path → genuine GA-cluster pose.
                // This is unambiguous and immune to CF drift / tolerance choices.
                {
                    const std::string ini_suffix = "_INI.pdb";
                    bool is_ini = (best_pose_pdb.size() >= ini_suffix.size() &&
                                   best_pose_pdb.compare(best_pose_pdb.size() -
                                       ini_suffix.size(), ini_suffix.size(),
                                       ini_suffix) == 0);
                    result.seed_echo   = is_ini;
                    result.pose_source = is_ini ? "ini_elitism" : "ga_cluster";
                }
                // Read crystal ligand heavy-atom coords from SDF (lines with X Y Z elem)
                {
                    std::ifstream sdf(rmsd_reference_path);
                    std::string sline;
                    int atom_block = 0;
                    while (std::getline(sdf, sline)) {
                        // SDF atom block: lines with 10+ fields, 4th field = element
                        if (sline.size() > 39) {
                            float x = 0, y = 0, z = 0;
                            char elem[4] = {};
                            int n = sscanf(sline.c_str(), " %f %f %f %3s", &x, &y, &z, elem);
                            if (n == 4 && elem[0] != '\0' && std::isalpha(elem[0])
                                       && elem[0] != 'M' && elem[0] != 'A') {
                                if (elem[0] != 'H') { // heavy atoms only
                                    crystal_xyz.push_back({x, y, z});
                                    // Normalise element: upper-first, rest lower (e.g. "Cl", "Br")
                                    std::string el(elem);
                                    el[0] = static_cast<char>(std::toupper(
                                                static_cast<unsigned char>(el[0])));
                                    for (size_t k = 1; k < el.size(); ++k)
                                        el[k] = static_cast<char>(std::tolower(
                                                    static_cast<unsigned char>(el[k])));
                                    crystal_elem.push_back(std::move(el));
                                }
                                atom_block++;
                            }
                        }
                        if (atom_block > 0 && sline.find("M  END") != std::string::npos) break;
                    }
                }

                // Rank-0 (reported) pose RMSD via the shared helper.  The docked
                // ligand is selected by CONECT membership (a position-independent
                // fingerprint immune to resSeq/resname collisions with retained
                // cofactors) with hydrogens dropped; see compute_pose_ligand_rmsd.
                // Declared here so BCR-gate below can reference it (inner block scope
                // would make it invisible to the BCR-gate at this outer level).
                std::string best_cluster_pfx;   // prefix that achieved best_cluster_rmsd
                std::string best_cluster_path;  // full path (single- or dual-suffix FO)
                // Parse "REMARK CF=" from a pose PDB (election-gap diagnostic).
                auto parse_pose_cf = [](const std::string& cand) -> float {
                    std::ifstream pf(cand);
                    if (!pf) return std::numeric_limits<float>::quiet_NaN();
                    std::string pl;
                    while (std::getline(pf, pl)) {
                        auto p = pl.find("REMARK CF=");
                        if (p != std::string::npos) {
                            try { return std::stof(pl.substr(p + 10)); }
                            catch (...) { return std::numeric_limits<float>::quiet_NaN(); }
                        }
                    }
                    return std::numeric_limits<float>::quiet_NaN();
                };
                {
                    auto r0 = compute_pose_ligand_rmsd(
                        best_pose_pdb, crystal_xyz, crystal_elem, entry.pdb_id, true);
                    result.rmsd_to_crystal = r0.serial;
                    result.rmsd_hungarian  = r0.hungarian;
                    // Machine-readable failure reason (bug 2026-08-22). A bare
                    // -1 here previously collapsed "pose failed" and "the whole
                    // crystal reference never loaded" into the same value.
                    result.rmsd_fail_reason = r0.fail_reason;

                    // P4: oracle best-of-N ceiling over all emitted cluster heads.
                    // FO dual-suffix: <prefix>_<minPts>_<rank>.pdb via shared helper
                    // so BCR is not stuck at -1 on FO-only packaging.
                    for (const auto& pfx : all_prefixes) {
                        for (const auto& head : enumerate_emitted_cluster_heads(pfx)) {
                            const std::string& cand = head.path;
                            const int pi = head.rank;
                            auto rp = compute_pose_ligand_rmsd(
                                cand, crystal_xyz, crystal_elem, entry.pdb_id, false);
                            // Pool ceiling uses ordered direct RMSD only (fail-closed).
                            // Hungarian remains diagnostic; never drives ceiling or claims.
                            const float ceiling_r = rp.serial;
                            if (ceiling_r >= 0.0f &&
                                (result.best_cluster_rmsd < 0.0f ||
                                 ceiling_r < result.best_cluster_rmsd)) {
                                result.best_cluster_rmsd = ceiling_r;
                                result.conditional_scanned_pool_ceiling = ceiling_r;
                                result.best_cluster_idx = pi;
                                best_cluster_pfx = pfx;
                                best_cluster_path = cand;
                                result.cf_best_cluster = parse_pose_cf(cand);
                            }

                            // Enumerate every actually emitted cluster member into the
                            // conditional scanned-pool ceiling (not any-pose census).
                            // Members: <head_stem>_member<M>.pdb (single- and dual-suffix).
                            // Copy-with-RMSD labels remain limited to near-miss heads when
                            // cluster_member_emit_ is enabled (diagnostic packaging only).
                            {
                                std::string head_stem = cand;
                                if (head_stem.size() > 4 &&
                                    head_stem.compare(head_stem.size() - 4, 4, ".pdb") == 0)
                                    head_stem = head_stem.substr(0, head_stem.size() - 4);
                                for (int mi = 0; mi < 64; ++mi) {
                                    std::string mcand = head_stem +
                                                        "_member" + std::to_string(mi) + ".pdb";
                                    if (!fs::exists(mcand)) {
                                        if (mi == 0) break;
                                        continue;
                                    }
                                    auto mr = compute_pose_ligand_rmsd(
                                        mcand, crystal_xyz, crystal_elem, entry.pdb_id, false);
                                    const float m_ceil = mr.serial;
                                    if (m_ceil >= 0.0f &&
                                        (result.best_cluster_rmsd < 0.0f ||
                                         m_ceil < result.best_cluster_rmsd)) {
                                        result.best_cluster_rmsd = m_ceil;
                                        result.conditional_scanned_pool_ceiling = m_ceil;
                                        result.best_cluster_idx  = pi;
                                        best_cluster_pfx = pfx;
                                        best_cluster_path = mcand;
                                        result.cf_best_cluster = parse_pose_cf(mcand);
                                    }
                                    if (cluster_member_emit_ &&
                                        ceiling_r >= 2.0f && ceiling_r <= 4.0f) {
                                        try {
                                            char rbuf[16];
                                            std::snprintf(rbuf, sizeof(rbuf), "%.2f",
                                                          mr.serial >= 0.0f ? mr.serial
                                                                           : mr.hungarian);
                                            fs::path dst = fs::path(mcand).parent_path() /
                                                (entry.pdb_id + "_cluster" +
                                                 std::to_string(pi) +
                                                 "_member" + std::to_string(mi) +
                                                 "_rmsd" + rbuf + ".pdb");
                                            fs::copy_file(mcand, dst,
                                                fs::copy_options::overwrite_existing);
                                        } catch (const std::exception&) {
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                // ── Seed-echo provenance is immutable ────────────────────────────
                // seed_echo is path-based (_INI.pdb election only). The scanned
                // pool ceiling must NEVER clear or mutate seed_echo / pose_source.
                // A sub-2 Å non-INI head in the pool is a sampling-ceiling fact
                // (conditional_scanned_pool_ceiling), not evidence to rebrand an
                // INI-elected pose as a GA discovery.
                if (result.seed_echo) {
                    std::cerr << "  [SEED-ECHO] " << entry.pdb_id
                              << ": INI seed elected, conditional_scanned_pool_ceiling="
                              << (result.best_cluster_rmsd < 0.0f
                                      ? -1.0f
                                      : result.best_cluster_rmsd)
                              << "A cf_best_cluster="
                              << (std::isnan(result.cf_best_cluster)
                                      ? 0.0f
                                      : result.cf_best_cluster)
                              << " — seed_echo preserved (pool ceiling is diagnostic only)\n";
                }

                // ── BCR pool ceiling (diagnostic only; NEVER mutates top-1) ─────
                // Audit P0 #1: crystal-RMSD override of the elected pose converts
                // S_top1 into S_pool_ceiling (oracle). Knowing the site does not
                // authorize crystal-RMSD selection. best_cluster_rmsd remains the
                // any-pose sampling ceiling; success_rmsd uses the immutable
                // elected artifact only.
                if (result.best_cluster_rmsd >= 0.0f &&
                    result.best_cluster_rmsd <= 2.0f &&
                    (result.rmsd_to_crystal < 0.0f || result.rmsd_to_crystal > 2.0f)) {
                    std::cerr << "  [BCR-CEILING] " << entry.pdb_id
                              << ": pool_ceiling_ordered=" << std::fixed
                              << std::setprecision(3) << result.best_cluster_rmsd
                              << "A elected_ordered="
                              << result.rmsd_to_crystal
                              << "A (ceiling recorded only; top-1 NOT replaced; "
                                 "pose_source stays election, never bcr_gate)\n";
                }
                // Hoist elected path for PoseBust (immutable election identity).
                elected_pose_pdb = best_pose_pdb;
            } else {
                result.rmsd_to_crystal = -1.0f;
            }
        } else {
            result.rmsd_to_crystal = -1.0f;
            // Still try to elect a pose for PoseBust even without crystal RMSD ref.
            if (docking_completed) {
                elected_pose_pdb = select_pose_freq_gated_pooled(
                    all_prefixes, sel_elitism_ovr, cf_window_selector_,
                    &protocol_cfg_, static_cast<double>(config.temperature)).first;
            }
        }

        // Publishable modes never inject crystal pose into the GA. Track that
        // protocol exposure independently of seed_echo (literal _INI election).
        // native_pose_seeded is reserved for legacy UNSET ablations only.
        result.native_pose_seeded =
            config.mode != BenchmarkMode::AUTONOMOUS &&
            config.mode != BenchmarkMode::DEFINED_CLEFT_REDOCK &&
            config.mode != BenchmarkMode::ORACLE_CEILING;
        result.native_pose_seed_fraction = result.native_pose_seeded ? 0.90f : 0.0f;
        result.protocol_claim_eligible =
            !result.native_pose_seeded && !result.seed_echo;
        result.success_rmsd = false;
        result.success = false;

        // ── Receptor-frame provenance for the validator ────────────────────
        // A validity verdict whose receptor is unrecorded is not interpretable,
        // so these are declared here (function scope) and written into
        // validator_provenance.json below whatever path the run takes — including
        // the paths where no flexed receptor exists at all.
        //   flexed_receptor_src  : the engine's as-scored receptor for the elected
        //                          pose, if FLEXAIDDS_WRITE_FLEXED_RECEPTOR wrote one
        //   flexed_receptor_path : the immutable copy kept next to elected_pose.pdb
        // Empty strings mean "the engine did not write one", which is the DEFAULT.
        std::string flexed_receptor_src;
        std::string flexed_receptor_path;
        std::string flexed_receptor_sha256;
        // Which receptor frame the validator was actually handed. Requested is
        // the gate value; used is what happened, which can differ when "flexed"
        // was asked for and the engine wrote no companion (a rigid arm, or the
        // engine gate left off). Never silently equal.
        std::string pb_receptor_requested =
            flexaids::flexed_receptor::pb_receptor_mode();
        std::string pb_receptor_used = "crystal";
        std::string pb_receptor_path;
        std::string pb_receptor_sha256;
        std::string pb_receptor_note;
        if (!flexaids::flexed_receptor::pb_receptor_recognised()) {
            pb_receptor_note = "unrecognised FLEXAIDDS_PB_RECEPTOR value; using crystal";
        }

        // ── Election-objective provenance (FLEXAIDDS_POOLED_ELECTION) ──────
        // requested = the gate value; used = what the elector actually did.
        // Never silently equal. The cases that must stay distinguishable in
        // the record:
        //   mincf                       genuine multi-restart pooled min-CF
        //   mincf_single_restart_pool   objective changed, but only ONE prefix
        //                               was in the pool, so cross-restart
        //                               pooling contributed nothing. A NULL
        //                               CONTROL, not an error -- and not
        //                               aggregable with the row above.
        //   default_fallback_unrecognised  a typo; today's elector ran
        //   none_docking_incomplete     no election was held at all
        // restarts_pooled is recorded unconditionally, including under the
        // default objective, because "how many restarts did this election see"
        // was the unrecorded quantity that let a false belief about election
        // scope stand for a whole campaign.
        const std::string pooled_election_requested =
            flexaids::pooled_election::mode_snapshot();
        const int pooled_election_restarts_pooled =
            static_cast<int>(all_prefixes.size());
        std::string pooled_election_used = "default";
        std::string pooled_election_note;
        if (!flexaids::pooled_election::recognised()) {
            pooled_election_used = "default_fallback_unrecognised";
            pooled_election_note =
                "unrecognised FLEXAIDDS_POOLED_ELECTION value '" +
                flexaids::pooled_election::raw_sanitized() +
                "'; using default objective (recognised: " +
                std::string(flexaids::pooled_election::modes_csv()) + ")";
            std::cerr << "  [POOLED-ELECTION] WARNING: unrecognised "
                         "FLEXAIDDS_POOLED_ELECTION value '"
                      << flexaids::pooled_election::raw_sanitized()
                      << "' -- recognised values are "
                      << flexaids::pooled_election::modes_csv()
                      << "; falling back to the default objective\n";
        } else if (!docking_completed) {
            pooled_election_used = "none_docking_incomplete";
            pooled_election_note = "docking did not complete; no election held";
        } else if (flexaids::pooled_election::elects_pooled_mincf(
                       pooled_election_requested)) {
            if (pooled_election_restarts_pooled >= 2) {
                pooled_election_used = "mincf";
            } else {
                pooled_election_used = "mincf_single_restart_pool";
                pooled_election_note =
                    "only 1 restart prefix in the pool, so cross-restart "
                    "pooling contributed nothing (NULL CONTROL, not an error); "
                    "the min-CF objective still replaced the frequency-gated "
                    "one";
            }
        }
        std::cerr << "  [POOLED-ELECTION] requested=" << pooled_election_requested
                  << " used=" << pooled_election_used
                  << " restarts_pooled=" << pooled_election_restarts_pooled;
        if (!pooled_election_note.empty())
            std::cerr << " note=\"" << pooled_election_note << "\"";
        std::cerr << "\n";

        // ── Persist elected pose + SHA256 (audit P0) ───────────────────────
        // Downstream validators must cite this hash, not root <pdb>_0.pdb.
        if (docking_completed && !elected_pose_pdb.empty() && fs::exists(elected_pose_pdb)) {
            result.elected_pose_source = elected_pose_pdb;
            // Parse restart / cluster from path: .../r3/1G9V_2.pdb or .../1G9V_2.pdb
            {
                const fs::path ep(elected_pose_pdb);
                const std::string parent = ep.parent_path().filename().string();
                if (!parent.empty() && parent[0] == 'r' && parent.size() > 1 &&
                    std::isdigit(static_cast<unsigned char>(parent[1]))) {
                    try { result.elected_restart = std::stoi(parent.substr(1)); }
                    catch (...) { result.elected_restart = -1; }
                } else {
                    result.elected_restart = 0;
                }
                // stem like 1G9V_2
                const std::string stem = ep.stem().string();
                auto us = stem.find_last_of('_');
                if (us != std::string::npos) {
                    try { result.elected_cluster = std::stoi(stem.substr(us + 1)); }
                    catch (...) { result.elected_cluster = -1; }
                }
            }
            // Exact emitted-pose CF audit from the elected artifact.
            {
                std::ifstream pf(elected_pose_pdb);
                std::string pl;
                while (std::getline(pf, pl)) {
                    auto p = pl.find("REMARK CF=");
                    if (p != std::string::npos) {
                        try { result.elected_cf = std::stof(pl.substr(p + 10)); }
                        catch (...) {}
                    }
                    constexpr const char* delta_key = "REMARK CF.pose_score_delta=";
                    p = pl.find(delta_key);
                    if (p != std::string::npos) {
                        try {
                            result.score_pose_delta = std::stof(
                                pl.substr(p + std::strlen(delta_key)));
                        } catch (...) {}
                    }
                    constexpr const char* consistent_key =
                        "REMARK CF.pose_score_consistent=";
                    p = pl.find(consistent_key);
                    if (p != std::string::npos) {
                        const std::string value =
                            pl.substr(p + std::strlen(consistent_key));
                        result.score_pose_consistent = value.rfind("true", 0) == 0;
                    }
                }
            }
            const std::string elect_dst = out_dir + "/elected_pose.pdb";
            std::string copy_err;
            if (flexaids::posebust::copy_file_atomic(elected_pose_pdb, elect_dst, &copy_err)) {
                result.elected_pose_path = elect_dst;
                result.pose_sha256 = flexaids::posebust::sha256_file(elect_dst);
            } else {
                std::cerr << "  [ELECTED-POSE] copy failed: " << copy_err << "\n";
                result.pose_sha256 = flexaids::posebust::sha256_file(elected_pose_pdb);
                result.elected_pose_path = elected_pose_pdb;
            }

            // ── Persist the receptor AS SCORED beside the elected pose ──────
            // Present only when the engine ran with FLEXAIDDS_WRITE_FLEXED_RECEPTOR
            // =1; otherwise every variable below stays empty and nothing changes.
            // The path is derived from elected_pose_source (the ENGINE-side pose
            // path), not from elected_pose_path (the harness copy), because the
            // companion was written next to the former. Both halves compute it
            // with the same flexaids::flexed_receptor::companion_path(), so the
            // engine and the harness cannot drift apart without a compile error.
            {
                const std::string cand =
                    flexaids::flexed_receptor::companion_path(result.elected_pose_source);
                if (!cand.empty() && fs::exists(cand)) {
                    flexed_receptor_src = cand;
                    const std::string dst = out_dir + "/elected_receptor.pdb";
                    std::string rc_err;
                    if (flexaids::posebust::copy_file_atomic(cand, dst, &rc_err)) {
                        flexed_receptor_path = dst;
                    } else {
                        std::cerr << "  [FLEXREC] copy failed: " << rc_err
                                  << " (falling back to the engine-side path)\n";
                        flexed_receptor_path = cand;
                    }
                    flexed_receptor_sha256 =
                        flexaids::posebust::sha256_file(flexed_receptor_path);
                    std::cerr << "  [FLEXREC] as-scored receptor src=" << cand
                              << " dst=" << flexed_receptor_path
                              << " sha256=" << flexed_receptor_sha256 << "\n";
                }
            }

            // Recompute authoritative RMSD from the immutable elected artifact.
            // Earlier RMSDs are selection diagnostics only (for example BCR).
            if (!crystal_xyz.empty() && crystal_xyz.size() == crystal_elem.size()) {
                const auto canonical_rmsd = compute_pose_ligand_rmsd(
                    result.elected_pose_path, crystal_xyz, crystal_elem,
                    entry.pdb_id, true);
                result.rmsd_to_crystal = canonical_rmsd.serial;
                result.rmsd_hungarian = canonical_rmsd.hungarian;
                result.rmsd_fail_reason = canonical_rmsd.fail_reason;
                result.rmsd_pose_sha256 =
                    flexaids::posebust::sha256_file(result.elected_pose_path);
            } else {
                // Bug 2026-08-22: this guard used to fall through silently,
                // leaving rank-0 -1s with no explanation. Label it.
                result.rmsd_fail_reason =
                    crystal_xyz.empty() ? "ref_empty" : "elem_mismatch";
                std::cerr << "  [RMSD-FAIL] " << entry.pdb_id
                          << " authoritative RMSD skipped: reason="
                          << result.rmsd_fail_reason << "\n";
            }
            // Fail-closed claim gate: ordered direct RMSD only.
            // Element-only Hungarian (result.rmsd_hungarian) is diagnostic and
            // must never set success_rmsd / success / success_pb.
            const float rmsd_report = result.rmsd_to_crystal;
            result.success_rmsd =
                docking_completed && rmsd_report >= 0.0f &&
                rmsd_report <= 2.0f && !result.seed_echo &&
                !result.pose_sha256.empty() &&
                result.rmsd_pose_sha256 == result.pose_sha256;
            // Legacy column remains exactly the same-pose ordered-RMSD gate.
            result.success = result.success_rmsd;

            // Persist dual estimands: CF top-1 and entropy/consensus top-1 as
            // separate paths/scores/hashes/RMSDs. When Softβ election is OFF,
            // both equal the elected pose. When Softβ is ON, elected is entropy
            // top-1; CF top-1 is the min-head-CF among scanned prefixes.
            {
                const bool softbeta_on =
                    protocol_cfg_.election_shannon_free_energy;
                if (!softbeta_on || result.pose_source != "softbeta") {
                    result.cf_top1_pose_path = result.elected_pose_path;
                    result.cf_top1_score = result.elected_cf;
                    result.cf_top1_rmsd = result.rmsd_to_crystal;
                    result.cf_top1_pose_sha256 = result.pose_sha256;
                    result.entropy_top1_pose_path = result.elected_pose_path;
                    result.entropy_top1_score = result.elected_cf;
                    result.entropy_top1_rmsd = result.rmsd_to_crystal;
                    result.entropy_top1_pose_sha256 = result.pose_sha256;
                } else {
                    result.entropy_top1_pose_path = result.elected_pose_path;
                    result.entropy_top1_score = result.elected_cf;
                    result.entropy_top1_rmsd = result.rmsd_to_crystal;
                    result.entropy_top1_pose_sha256 = result.pose_sha256;
                    // CF rank-0 among scanned heads (independent estimand).
                    auto read_cf = [](const std::string& path) -> float {
                        float cf = std::numeric_limits<float>::quiet_NaN();
                        std::ifstream pf(path);
                        std::string pl;
                        while (std::getline(pf, pl)) {
                            auto p = pl.find("REMARK CF=");
                            if (p == std::string::npos) continue;
                            try {
                                cf = std::stof(pl.substr(p + 10));
                            } catch (...) {}
                            break;
                        }
                        return cf;
                    };
                    float best_cf = std::numeric_limits<float>::infinity();
                    std::string best_cf_path;
                    for (const auto& pfx : all_prefixes) {
                        for (const auto& head : enumerate_emitted_cluster_heads(pfx)) {
                            const float cf = read_cf(head.path);
                            if (std::isfinite(cf) && cf < best_cf) {
                                best_cf = cf;
                                best_cf_path = head.path;
                            }
                        }
                    }
                    if (!best_cf_path.empty()) {
                        result.cf_top1_pose_path = best_cf_path;
                        result.cf_top1_score = best_cf;
                        result.cf_top1_pose_sha256 =
                            flexaids::posebust::sha256_file(best_cf_path);
                        if (!crystal_xyz.empty()) {
                            auto rr = compute_pose_ligand_rmsd(
                                best_cf_path, crystal_xyz, crystal_elem,
                                entry.pdb_id, false);
                            result.cf_top1_rmsd = rr.serial;
                        }
                    }
                }
            }
            std::cerr << "  [ELECTED-POSE] src=" << result.elected_pose_source
                      << " dst=" << result.elected_pose_path
                      << " restart=" << result.elected_restart
                      << " cluster=" << result.elected_cluster
                      << " CF=" << result.elected_cf
                      << " score_pose_delta=" << result.score_pose_delta
                      << " score_pose_consistent="
                      << (result.score_pose_consistent ? 1 : 0)
                      << " sha256=" << result.pose_sha256 << "\n";

            // Immutable per-pose ledger entry (unique by restart/cluster/sha).
            // Full pre-election multi-pose ledger is a follow-on; elected is
            // always written so validators cite the same hash as result.csv.
            try {
                const std::string led_dir = out_dir + "/pose_ledger";
                fs::create_directories(led_dir);
                const std::string sha12 = result.pose_sha256.empty()
                    ? "unknown"
                    : result.pose_sha256.substr(0, 12);
                std::ostringstream led_name;
                led_name << entry.pdb_id
                         << "_r" << result.elected_restart
                         << "_c" << result.elected_cluster
                         << "_" << sha12 << ".json";
                const std::string led_path = led_dir + "/" + led_name.str();
                std::ofstream led(led_path);
                if (led) {
                    led << "{\n"
                        << "  \"pdb_id\": \"" << entry.pdb_id << "\",\n"
                        << "  \"role\": \"elected\",\n"
                        << "  \"restart\": " << result.elected_restart << ",\n"
                        << "  \"cluster\": " << result.elected_cluster << ",\n"
                        << "  \"cf\": " << (std::isnan(result.elected_cf)
                                               ? "null"
                                               : std::to_string(result.elected_cf))
                        << ",\n"
                        << "  \"score_pose_consistent\": "
                        << (result.score_pose_consistent ? "true" : "false") << ",\n"
                        << "  \"score_pose_delta\": "
                        << (std::isnan(result.score_pose_delta)
                                ? "null"
                                : std::to_string(result.score_pose_delta))
                        << ",\n"
                        << "  \"source_path\": \"" << result.elected_pose_source
                        << "\",\n"
                        << "  \"elected_pose_path\": \"" << result.elected_pose_path
                        << "\",\n"
                        << "  \"pose_sha256\": \"" << result.pose_sha256 << "\",\n"
                        << "  \"rmsd_pose_sha256\": \"" << result.rmsd_pose_sha256 << "\",\n"
                        << "  \"rmsd_to_crystal\": " << result.rmsd_to_crystal << ",\n"
                        << "  \"rmsd_hungarian\": " << result.rmsd_hungarian << ",\n"
                        << "  \"rmsd_fail_reason\": \"" << result.rmsd_fail_reason << "\"\n"
                        << "}\n";
                    std::cerr << "  [POSE-LEDGER] " << led_path << "\n";
                }
            } catch (...) {
                // ledger is best-effort provenance; do not fail docking
            }
        }

        // ── Mandatory PoseBust on elected BindingMode pose ─────────────────
        // Single entry: flexaids::posebust::validate_elected_pose.
        // success_pb := success_rmsd && pb_pass; never imply pass without pb_ran.
        {
            result.pb_pass = false;
            result.pb_ran  = false;
            result.success_pb = false;

            if (!docking_completed) {
                result.pb_backend = "skipped_docking_incomplete";
                result.pb_failed_keys = "docking_incomplete";
                // No validator ran, so no receptor frame was consumed. Do not
                // leave the provenance reading "crystal" — that would claim a
                // measurement that never happened.
                pb_receptor_used = "none_docking_incomplete";
                pb_receptor_path.clear();
                pb_receptor_sha256.clear();
            } else {
                const std::string crystal =
                    !rmsd_reference_path.empty() ? rmsd_reference_path
                                                 : entry.ligand_path;
                const std::string pb_dir = out_dir + "/posebust";
                fs::create_directories(pb_dir);

                flexaids::posebust::ElectedPoseValidateOptions pb_opt;
                pb_opt.backend = flexaids::posebust::resolve_backend_from_env();
                pb_opt.sidecar_dir = pb_dir;
                pb_opt.pdb_id = entry.pdb_id;
                // Mandatory: Off → Native floor; missing bust → native fallback.
                pb_opt.force_native_when_off = true;
                pb_opt.native_fallback_if_bust_missing = true;

                // ── FLEXAIDDS_PB_RECEPTOR: which receptor frame is judged ────
                // DEFAULT "crystal" reproduces today's validity outcomes
                // EXACTLY: entry.receptor_path is passed unchanged, so no
                // published number can move without the gate being set.
                //
                // "flexed" hands the validator the receptor the engine actually
                // scored this pose against. That is the only frame in which a
                // volume_overlap_with_protein failure is attributable in the
                // flexible arm — against the crystal receptor an induced-fit
                // pose overlaps a side chain that was not there during scoring.
                //
                // Fail-VISIBLE, not fail-silent: asking for "flexed" when no
                // as-scored receptor exists falls back to crystal and SAYS SO,
                // both on stderr and in validator_provenance.json. Silently
                // scoring in the other frame would make an arm uninterpretable.
                pb_receptor_path = entry.receptor_path;
                pb_receptor_used = "crystal";
                //
                // "scored" reads the SAME companion as "flexed" — the water-set
                // correction was already reachable under the "flexed" name,
                // because neither this selection nor the companion discovery
                // above is gated on autoflex_max. What "scored" adds is a name
                // for the water question and a distinguishable record; see
                // flexed_receptor.h "THE WATER SET".
                if (flexaids::flexed_receptor::pb_receptor_uses_companion(
                        pb_receptor_requested)) {
                    if (!flexed_receptor_path.empty() &&
                        fs::exists(flexed_receptor_path)) {
                        pb_receptor_path = flexed_receptor_path;
                        // Record the mode ASKED FOR, not a single shared label:
                        // a rigid water-set arm and a flexible side-chain arm
                        // read the same file but are not the same measurement,
                        // and pooling them under "flexed" would make neither
                        // recoverable from the record.
                        pb_receptor_used = pb_receptor_requested;
                    } else {
                        // Built from the requested mode so a new mode cannot
                        // land without its own fallback label. For "flexed"
                        // this yields "crystal_fallback_no_flexed_receptor",
                        // byte-identical to HEAD, which stored arms carry.
                        pb_receptor_used = "crystal_fallback_no_" +
                                           pb_receptor_requested + "_receptor";
                        if (pb_receptor_note.empty()) {
                            // Per-mode advice: AUTOFLEX_MAX>0 is a precondition
                            // for "flexed" only. Telling a "scored" user to set
                            // it would send them after the wrong variable.
                            pb_receptor_note =
                                (pb_receptor_requested == "scored")
                                    ? "FLEXAIDDS_PB_RECEPTOR=scored but no as-scored "
                                      "receptor was written; FLEXAIDDS_WRITE_FLEXED_"
                                      "RECEPTOR=1 must be set on the ENGINE run that "
                                      "produced these poses. An arm already on disk "
                                      "cannot be retro-fitted here; re-validate its "
                                      "poses offline instead."
                                    : "FLEXAIDDS_PB_RECEPTOR=flexed but no as-scored "
                                      "receptor was written; is FLEXAIDDS_WRITE_FLEXED_"
                                      "RECEPTOR=1 set and FLEXAIDDS_AUTOFLEX_MAX>0?";
                        }
                    }
                }
                pb_receptor_sha256 =
                    flexaids::posebust::sha256_file(pb_receptor_path);

                auto pb = flexaids::posebust::validate_elected_pose(
                    result.elected_pose_path, pb_receptor_path, crystal,
                    pb_opt);
                pb.finalize_success_pb(result.success_rmsd);

                result.pb_ran = pb.pb_ran;
                result.pb_pass = pb.pb_pass;
                result.success_pb = pb.success_pb;
                result.pb_backend = pb.pb_backend;
                result.pb_failed_keys = pb.pb_failed_keys;
                result.pb_n_pass = pb.pb_n_pass;
                result.pb_n_fail = pb.pb_n_fail;
                result.pb_n_checks = pb.pb_n_checks;
                result.native_qc_ran = pb.native_qc_ran;
                result.native_qc_pass = pb.native_qc_pass;
                result.native_qc_failed_keys = pb.native_qc_failed_keys;
                result.pb_min_lig_prot_dist = pb.pb_min_lig_prot_dist;
                result.pb_volume_overlap = pb.pb_volume_overlap;
                if (!pb.posebusters_pose_sha256.empty())
                    result.posebusters_pose_sha256 = pb.posebusters_pose_sha256;
                if (!pb.posebusters_input_sha256.empty())
                    result.posebusters_input_sha256 = pb.posebusters_input_sha256;
                // Keep result.pose_sha256 from election; do not overwrite unless empty.
                if (result.pose_sha256.empty() && !pb.pose_sha256.empty())
                    result.pose_sha256 = pb.pose_sha256;

                std::cerr << "  [NATIVE-POSE-QC] " << entry.pdb_id
                          << " pass=" << (result.native_qc_pass ? 1 : 0)
                          << " failed=[" << result.native_qc_failed_keys << "]"
                          << " (full dock suite; parity diagnostic)\n";
                std::cerr << "  [POSEBUSTERS] backend=" << result.pb_backend
                          << " pb_ran=" << (result.pb_ran ? 1 : 0)
                          << " pb_pass=" << (result.pb_pass ? 1 : 0)
                          << " success_pb=" << (result.success_pb ? 1 : 0)
                          << " checks=" << result.pb_n_pass << "/"
                          << result.pb_n_checks
                          << " failed=[" << result.pb_failed_keys << "]"
                          << " pose_sha256=" << result.pose_sha256 << "\n";
                // The verdict above is meaningless without its frame. Print it
                // on the same pass so a stderr log alone is sufficient.
                std::cerr << "  [PB-RECEPTOR] requested=" << pb_receptor_requested
                          << " used=" << pb_receptor_used
                          << " path=" << pb_receptor_path
                          << " sha256=" << pb_receptor_sha256;
                if (!pb_receptor_note.empty())
                    std::cerr << " note=\"" << pb_receptor_note << "\"";
                if (pb_receptor_used == "flexed")
                    std::cerr << " CAVEAT=\"flexed-frame overlap does NOT check"
                                 " receptor internal geometry; read with"
                                 " FLEXAIDDS_RECEPTOR_STRAIN\"";
                // For the water-set mode, the companion's own REMARK is what
                // says whether this verdict is a clean water-only delta or a
                // water delta mixed with side-chain motion. Printing the mode
                // without that number would leave the two indistinguishable in
                // a stderr log.
                if (pb_receptor_used == "scored") {
                    const int n_off =
                        companion_n_res_off_input_rotamer(pb_receptor_path);
                    std::cerr << " n_residues_off_input_rotamer=" << n_off;
                    if (n_off == 0)
                        std::cerr << " CAVEAT=\"side chains identical to the crystal"
                                     " frame, so any validity delta is the"
                                     " water/heteroatom set alone\"";
                    else if (n_off > 0)
                        std::cerr << " CAVEAT=\"" << n_off << " residue(s) off input"
                                     " rotamer, so this verdict MIXES a water-set"
                                     " delta with side-chain motion, and receptor"
                                     " internal geometry is not checked; read with"
                                     " FLEXAIDDS_RECEPTOR_STRAIN\"";
                    else
                        std::cerr << " CAVEAT=\"companion REMARK absent or unreadable:"
                                     " cannot say whether side chains moved\"";
                }
                std::cerr << "\n";
            }

            // tENCoM/Eigen is mandatory for benchmark claims and is computed
            // below from the exact immutable elected-pose artifact.
            result.tencom_status = "not_run";
            result.eigen_status  = "not_run";
            result.claim_ready = false;
        }

        // ── FLEXAIDDS_DSVIB read-back from the elected pose's own REMARKs ─────
        // The engine wrote these next to the CF components it scored with
        // (cluster.cpp), so parsing them here reports the value that was IN the
        // objective rather than a re-derivation that could differ. Absent REMARKs
        // leave status 0 / NaN, which is how a gate-OFF run must look.
        if (!result.elected_pose_path.empty()) {
            std::ifstream dfs(result.elected_pose_path);
            std::string   dl;
            auto grab = [](const std::string& line, const char* key, float& dst) {
                const auto p = line.find(key);
                if (p == std::string::npos) return false;
                try { dst = std::stof(line.substr(p + std::strlen(key))); }
                catch (...) {}
                return true;
            };
            while (std::getline(dfs, dl)) {
                if (dl.find("REMARK DSVIB.status=") != std::string::npos) {
                    try {
                        result.dsvib_status =
                            std::stoi(dl.substr(dl.find("status=") + 7));
                    } catch (...) {}
                    const auto bp = dl.find("basis=");
                    if (bp != std::string::npos) {
                        std::string b = dl.substr(bp + 6);
                        b = b.substr(0, b.find_first_of(" \t\r\n"));
                        result.dsvib_basis = b;
                    }
                    const auto np = dl.find("n_torsion_dofs=");
                    if (np != std::string::npos) {
                        try { result.dsvib_ndof = std::stoi(dl.substr(np + 15)); }
                        catch (...) {}
                    }
                    continue;
                }
                if (grab(dl, "REMARK DSVIB.S_complex_minus_apo=",
                         result.dsvib_S_complex_minus_apo_kcal_mol_K)) continue;
                if (grab(dl, "REMARK DSVIB.S_ligand_free=",
                         result.dsvib_S_ligand_free_kcal_mol_K)) continue;
                if (grab(dl, "REMARK DSVIB.dS_vib=",
                         result.dsvib_dS_kcal_mol_K)) continue;
                if (grab(dl, "REMARK DSVIB.minus_T_dS_vib=",
                         result.dsvib_minus_T_dS_kcal_mol)) continue;
            }
            // Cross-check the two INDEPENDENT DOF perceptions, the same rule the
            // torsional pose path already applies at :1220. The sidecar's
            // n_flexbonds is the engine's own count written at dock time from
            // FA->nflexbonds; dsvib_ndof is what tENCoM's perception assembled.
            // A disagreement means the entropy was computed over a different
            // coordinate set than the search moved in, so the number is not
            // comparable to the search result that produced it.
            const std::string dsc = find_ligtopo_sidecar(result.elected_pose_path);
            if (!dsc.empty()) {
                std::ifstream sf(dsc);
                std::string   sline, sall;
                while (std::getline(sf, sline)) sall += sline;
                const auto kp = sall.find("\"n_flexbonds\"");
                if (kp != std::string::npos) {
                    const auto cp = sall.find(':', kp);
                    if (cp != std::string::npos) {
                        try { result.dsvib_nflexbonds = std::stoi(sall.substr(cp + 1)); }
                        catch (...) {}
                    }
                }
            }
            if (result.dsvib_status == 1 && result.dsvib_ndof >= 0 &&
                result.dsvib_nflexbonds >= 0 &&
                result.dsvib_ndof != result.dsvib_nflexbonds) {
                std::cerr << "  [DSVIB-DOF-MISMATCH] " << entry.pdb_id
                          << ": REMARK n_torsion_dofs=" << result.dsvib_ndof
                          << " but engine nflexbonds=" << result.dsvib_nflexbonds
                          << "\n";
            }
        }

        // ── Exact-pose tENCoM/Eigen validator + population H(ω) diagnostic ──
        // Enabled by default because claim_ready requires it. Set
        // FLEXAIDDS_HVIB=0 only for non-claim diagnostics. The pooled metrics do
        // not alter pose election; exact-pose status is hash-joined to the same
        // elected_pose.pdb used by RMSD and PoseBusters.
        {
            const bool hvib_enabled = protocol_cfg_.hvib_enabled;
            if (hvib_enabled) {
                HvibColumns hv = compute_target_hvib(all_prefixes);
                result.H_rep_rank0 = hv.H_rep_rank0;
                result.H_pop       = hv.H_pop;
                result.H_rep_mean  = hv.H_rep_mean;
                result.D_vib       = hv.D_vib;
                result.tencom_basis = hv.basis;
                // eigen_model was declared with a hardcoded "ligand_cartesian_anm"
                // default and NEVER assigned anywhere, so the JSON it feeds at
                // :8652 asserted a basis nothing had measured. Derived from the
                // same single source as tencom_basis so the two cannot disagree.
                if      (hv.basis == "torsional") result.eigen_model = "ligand_torsional_enm";
                else if (hv.basis == "cartesian") result.eigen_model = "ligand_cartesian_anm";
                else                              result.eigen_model = "ligand_" + hv.basis;
                std::cerr << "  [HVIB] " << entry.pdb_id
                          << ": H_rep0=" << std::fixed << std::setprecision(4)
                          << hv.H_rep_rank0
                          << " H_pop=" << hv.H_pop
                          << " H_rep_mean=" << hv.H_rep_mean
                          << " D_vib=" << hv.D_vib
                          << " n_reps=" << hv.n_reps << "\n";

                if (!result.elected_pose_path.empty() &&
                    !result.pose_sha256.empty()) {
                    const PoseHvibColumns elected =
                        compute_pose_hvib(result.elected_pose_path);
                    result.elected_H_vib = elected.H_vib;
                    result.eigen_n_modes = elected.n_modes;
                    result.tencom_pose_sha256 =
                        flexaids::posebust::sha256_file(result.elected_pose_path);
                    const bool same_pose =
                        !result.tencom_pose_sha256.empty() &&
                        result.tencom_pose_sha256 == result.pose_sha256;
                    result.tencom_status = elected.ok && same_pose ? "ok" : "fail";
                    result.eigen_status  = elected.ok &&
                                           elected.n_modes > 0 && same_pose
                                         ? "ok" : "fail";
                    std::cerr << "  [TENCOM-EIGEN] " << entry.pdb_id
                              << " status=" << result.tencom_status
                              << " eigen_status=" << result.eigen_status
                              << " modes=" << result.eigen_n_modes
                              << " H_elected=" << result.elected_H_vib
                              << " pose_sha256=" << result.tencom_pose_sha256;
                    if (!elected.error.empty())
                        std::cerr << " error=\"" << elected.error << "\"";
                    if (!same_pose)
                        std::cerr << " error=\"pose hash mismatch\"";
                    std::cerr << "\n";
                } else {
                    result.tencom_status = "fail";
                    result.eigen_status = "fail";
                    std::cerr << "  [TENCOM-EIGEN] " << entry.pdb_id
                              << " fail: elected pose or SHA-256 missing\n";
                }
            }
        }

        // Publication gate: official PoseBusters and ligand tENCoM/Eigen must
        // all have consumed the exact elected pose represented by pose_sha256.
        // Per-complex flag only. STRICT n/85 (numerator ∩ frozen Astex-85
        // manifest) is aggregated in scripts/aggregate_claim_metrics.py.
        result.claim_ready =
            result.success_pb &&
            result.protocol_claim_eligible &&
            result.score_pose_consistent &&
            std::isfinite(result.score_pose_delta) &&
            std::fabs(result.score_pose_delta) <= 1e-4f &&
            result.pb_backend == "bust_cli" &&
            result.rmsd_pose_sha256 == result.pose_sha256 &&
            result.posebusters_pose_sha256 == result.pose_sha256 &&
            !result.posebusters_input_sha256.empty() &&
            result.tencom_status == "ok" &&
            result.eigen_status == "ok" &&
            !result.pose_sha256.empty() &&
            result.tencom_pose_sha256 == result.pose_sha256;

        try {
            std::ofstream vp(out_dir + "/validator_provenance.json");
            if (vp) {
                vp << "{\n"
                   << "  \"pdb_id\": \"" << entry.pdb_id << "\",\n"
                   << "  \"pose_sha256\": \"" << result.pose_sha256 << "\",\n"
                   << "  \"rmsd_pose_sha256\": \"" << result.rmsd_pose_sha256 << "\",\n"
                   << "  \"rmsd_fail_reason\": \"" << result.rmsd_fail_reason << "\",\n"
                   << "  \"posebusters_backend\": \"" << result.pb_backend << "\",\n"
                   << "  \"posebusters_pose_sha256\": \""
                   << result.posebusters_pose_sha256 << "\",\n"
                   << "  \"posebusters_input_sha256\": \""
                   << result.posebusters_input_sha256 << "\",\n"
                   // RECEPTOR FRAME OF THE VALIDITY VERDICT. A pass/fail on
                   // volume_overlap_with_protein or minimum_distance_to_protein
                   // is a statement about a pose AND a receptor; without the
                   // receptor it is not interpretable, and in the flexible arm
                   // the two candidate receptors give different answers by
                   // construction. requested = the FLEXAIDDS_PB_RECEPTOR gate;
                   // used = what was actually handed to PoseBusters, which
                   // differs when a companion mode ("flexed" or "scored") was
                   // asked for and the engine wrote no as-scored receptor — the
                   // COMMON case on any arm run before the writer existed, not
                   // an edge case. flexed_receptor_* are present iff
                   // the engine ran with FLEXAIDDS_WRITE_FLEXED_RECEPTOR=1.
                   << "  \"pb_receptor_requested\": \"" << pb_receptor_requested
                   << "\",\n"
                   << "  \"pb_receptor_used\": \"" << pb_receptor_used << "\",\n"
                   << "  \"pb_receptor_path\": \"" << pb_receptor_path << "\",\n"
                   << "  \"pb_receptor_sha256\": \"" << pb_receptor_sha256
                   << "\",\n"
                   << "  \"pb_receptor_note\": \"" << pb_receptor_note << "\",\n"
                   // ELECTION OBJECTIVE AND SCOPE. requested = the
                   // FLEXAIDDS_POOLED_ELECTION gate; used = what the elector
                   // did, which differs when the value was unrecognised (typo
                   // -> default objective) or when only one restart prefix was
                   // in the pool (objective changed, pooling a no-op -- a null
                   // control that must not be aggregated with a genuine pooled
                   // election). restarts_pooled is how many restart prefixes
                   // the election actually saw: cross-restart pooling is the
                   // DEFAULT here and always has been, and leaving that
                   // unrecorded is what let the opposite belief stand.
                   << "  \"pooled_election_requested\": \""
                   << pooled_election_requested << "\",\n"
                   << "  \"pooled_election_used\": \"" << pooled_election_used
                   << "\",\n"
                   << "  \"pooled_election_restarts_pooled\": "
                   << pooled_election_restarts_pooled << ",\n"
                   << "  \"pooled_election_note\": \"" << pooled_election_note
                   << "\",\n"
                   << "  \"crystal_receptor_path\": \"" << entry.receptor_path
                   << "\",\n"
                   << "  \"flexed_receptor_written\": "
                   << (flexed_receptor_src.empty() ? "false" : "true") << ",\n"
                   << "  \"flexed_receptor_source_path\": \""
                   << flexed_receptor_src << "\",\n"
                   << "  \"flexed_receptor_path\": \"" << flexed_receptor_path
                   << "\",\n"
                   << "  \"flexed_receptor_sha256\": \"" << flexed_receptor_sha256
                   << "\",\n"
                   << "  \"tencom_pose_sha256\": \""
                   << result.tencom_pose_sha256 << "\",\n"
                   << "  \"eigen_model\": \"" << result.eigen_model << "\",\n"
                   << "  \"eigen_n_modes\": " << result.eigen_n_modes << ",\n"
                   << "  \"score_pose_consistent\": "
                   << (result.score_pose_consistent ? "true" : "false") << ",\n"
                   << "  \"score_pose_delta\": "
                   << (std::isnan(result.score_pose_delta)
                           ? "null"
                           : std::to_string(result.score_pose_delta))
                   << ",\n"
                   << "  \"claim_ready\": "
                   << (result.claim_ready ? "true" : "false") << "\n"
                   << "}\n";
            }
        } catch (...) {
            // CSV output still carries the complete validator provenance.
        }

        report.results[idx] = result;

        // ── TargetServer: register completed session ─────────────────────
        {
            auto ts_it2 = target_servers_.find(entry.receptor_path);
            if (ts_it2 != target_servers_.end() && docking_completed) {
                auto& sess = sessions[idx];
                sess.completed = true;
                sess.n_poses = result.num_poses;
                // best_energy / log_Z use predicted_dG (ensemble F estimate, or CF
                // fallback when the ledger is absent) — not experimental ΔG_bind.
                sess.best_energy = static_cast<double>(result.predicted_dG);
                sess.conc_M = entry.conc_M; // P3: per-ligand
                // P1: use real ensemble_log_Z if emitted by binary (from BindingPop.get_log_Z() via cluster hook)
                // else fallback to approx. This replaces the dG/kT proxy when available.
                if (result.ensemble_log_Z != 0.0) {
                    sess.log_Z = result.ensemble_log_Z;
                } else {
                    sess.log_Z = -static_cast<double>(result.predicted_dG) /
                                 (statmech::kB_kcal * static_cast<double>(config.temperature));
                }
                // TODO: best_center / conformer_populations from actual BindingMode data.
                // Live call — do not comment this out; GPF/TargetServer depends on it.
                ts_it2->second->register_result(sess);
            }
        }

        // ── Grid reuse: register this run's prefix for subsequent ligands ──
        // Only the first completed run per receptor registers its prefix so
        // that later same-receptor entries can find and reuse its grid file.
        if (docking_completed && !entry.receptor_path.empty()) {
            std::lock_guard<std::mutex> lock(grid_reuse_mtx);
            if (receptor_completed_prefix.find(entry.receptor_path)
                    == receptor_completed_prefix.end()) {
                receptor_completed_prefix[entry.receptor_path] = out_prefix;
            }
        }

        // ── Async per-complex result I/O ─────────────────────────────────
        // Write a per-complex CSV file in the background via the async pipeline,
        // overlapping this I/O with the next complex's docking computation.
        // The lambda captures all data by value (or const reference to entries
        // which outlive the pipeline).  The final summary CSV and markdown
        // report are written synchronously after io_pipeline.stop().
        io_pipeline.enqueue([result, out_dir]() {
            try {
                std::string csv_path = out_dir + "/result.csv";
                std::ofstream ofs(csv_path);
                if (ofs.is_open()) {
                    ofs << "pdb_id,best_score,rmsd_to_crystal,rmsd_hungarian,predicted_dG,"
                           "predicted_dH,predicted_TdS,shannon_entropy,search_entropy_proxy,num_poses,"
                           "wall_time_s,success,success_rmsd,pb_pass,success_pb,claim_ready,"
                           "native_pose_seeded,native_pose_seed_fraction,protocol_claim_eligible,"
                           "pb_ran,pb_n_pass,pb_n_fail,pb_n_checks,pb_failed_keys,pb_backend,"
                           "native_qc_ran,native_qc_pass,native_qc_failed_keys,"
                           "pb_min_lig_prot_dist,pb_volume_overlap,"
                           "elected_pose_path,elected_pose_source,elected_restart,elected_cluster,"
                           "elected_cf,score_pose_consistent,score_pose_delta,"
                           "pose_sha256,rmsd_pose_sha256,"
                           "posebusters_pose_sha256,posebusters_input_sha256,"
                           "tencom_status,tencom_basis,eigen_status,"
                           "tencom_pose_sha256,eigen_n_modes,elected_H_vib,"
                           // FLEXAIDDS_DSVIB. Units are in the column names on
                           // purpose: elected_H_vib above is nats, these are
                           // kcal/mol. Added to header and row TOGETHER -- a
                           // header short of the row silently shifts every later
                           // named column left in pandas (see the note below).
                           "dsvib_status,dsvib_basis,dsvib_ndof,dsvib_nflexbonds,"
                           "dsvib_S_complex_minus_apo_kcal_mol_K,dsvib_S_ligand_free_kcal_mol_K,"
                           "dsvib_dS_kcal_mol_K,dsvib_minus_T_dS_kcal_mol,"
                           "cf_native,best_cluster_rmsd,conditional_scanned_pool_ceiling,best_cluster_idx,"
                           "seed_echo,pose_source,"
                           "election_mode,consensus_count,rank0_demoted,"
                           "cf_top1_pose_path,cf_top1_score,cf_top1_rmsd,cf_top1_pose_sha256,"
                           "entropy_top1_pose_path,entropy_top1_score,entropy_top1_rmsd,entropy_top1_pose_sha256,"
                           "H_rep_rank0,H_pop,H_rep_mean,D_vib,"
                           "G_bind,H_vct,H_vct_raw,n_heavy,TdS_shannon,TdS_vib,D_vib_thermo,"
                           "compensation_ratio,TdS_shannon_gen500,TdS_shannon_gen1000,"
                           "cf_best_cluster,"
                           "report_T,I_ES,CF_r2s,binding_regime,ensemble_log_Z,"
                           "rmsd_fail_reason,docking_exit_code,docking_completed,matrix_md5,"
                           // evals_actual LAST, per the position-stability rule
                           // below. -1 means the engine reported no count; it is
                           // NOT zero and NOT pop x generations. Added to header
                           // and row together.
                           "has_free_energy,cf_fallback,evals_actual\n";
                    ofs << std::fixed << std::setprecision(4)
                        << result.pdb_id << ","
                        << result.best_score << ","
                        << result.rmsd_to_crystal << ","
                        << result.rmsd_hungarian << ","
                        << result.predicted_dG << ","
                        << result.predicted_dH << ","
                        << result.predicted_TdS << ","
                        << result.shannon_entropy << ","
                        << result.search_entropy_proxy << ","
                        << result.num_poses << ","
                        << result.wall_time_s << ","
                        << (result.success ? 1 : 0) << ","
                        << (result.success_rmsd ? 1 : 0) << ","
                        << (result.pb_pass ? 1 : 0) << ","
                        << (result.success_pb ? 1 : 0) << ","
                        << (result.claim_ready ? 1 : 0) << ","
                        << (result.native_pose_seeded ? 1 : 0) << ","
                        << result.native_pose_seed_fraction << ","
                        << (result.protocol_claim_eligible ? 1 : 0) << ","
                        << (result.pb_ran ? 1 : 0) << ","
                        << result.pb_n_pass << ","
                        << result.pb_n_fail << ","
                        << result.pb_n_checks << ","
                        << "\"" << result.pb_failed_keys << "\","
                        << result.pb_backend << ","
                        << (result.native_qc_ran ? 1 : 0) << ","
                        << (result.native_qc_pass ? 1 : 0) << ","
                        << "\"" << result.native_qc_failed_keys << "\","
                        << (std::isnan(result.pb_min_lig_prot_dist) ? "NA" : std::to_string(result.pb_min_lig_prot_dist)) << ","
                        << (std::isnan(result.pb_volume_overlap) ? "NA" : std::to_string(result.pb_volume_overlap)) << ","
                        << "\"" << result.elected_pose_path << "\","
                        << "\"" << result.elected_pose_source << "\","
                        << result.elected_restart << ","
                        << result.elected_cluster << ","
                        << (std::isnan(result.elected_cf) ? "NA" : std::to_string(result.elected_cf)) << ","
                        << (result.score_pose_consistent ? 1 : 0) << ","
                        << (std::isnan(result.score_pose_delta) ? "NA" : std::to_string(result.score_pose_delta)) << ","
                        << result.pose_sha256 << ","
                        << result.rmsd_pose_sha256 << ","
                        << result.posebusters_pose_sha256 << ","
                        << result.posebusters_input_sha256 << ","
                        << result.tencom_status << ","
                        << result.tencom_basis << ","
                        << result.eigen_status << ","
                        << result.tencom_pose_sha256 << ","
                        << result.eigen_n_modes << ","
                        << result.elected_H_vib << ","
                        << result.dsvib_status << ","
                        << result.dsvib_basis << ","
                        << result.dsvib_ndof << ","
                        << result.dsvib_nflexbonds << ","
                        << (std::isnan(result.dsvib_S_complex_minus_apo_kcal_mol_K) ? "NA" : std::to_string(result.dsvib_S_complex_minus_apo_kcal_mol_K)) << ","
                        << (std::isnan(result.dsvib_S_ligand_free_kcal_mol_K) ? "NA" : std::to_string(result.dsvib_S_ligand_free_kcal_mol_K)) << ","
                        << (std::isnan(result.dsvib_dS_kcal_mol_K) ? "NA" : std::to_string(result.dsvib_dS_kcal_mol_K)) << ","
                        << (std::isnan(result.dsvib_minus_T_dS_kcal_mol) ? "NA" : std::to_string(result.dsvib_minus_T_dS_kcal_mol)) << ","
                        << result.cf_native << ","
                        << result.best_cluster_rmsd << ","
                        << result.conditional_scanned_pool_ceiling << ","
                        << result.best_cluster_idx << ","
                        << (result.seed_echo ? 1 : 0) << ","
                        << result.pose_source << ","
                        << result.election_mode << ","
                        << result.consensus_count << ","
                        << (result.rank0_demoted ? 1 : 0) << ","
                        << "\"" << result.cf_top1_pose_path << "\","
                        << (std::isnan(result.cf_top1_score) ? "NA" : std::to_string(result.cf_top1_score)) << ","
                        << result.cf_top1_rmsd << ","
                        << result.cf_top1_pose_sha256 << ","
                        << "\"" << result.entropy_top1_pose_path << "\","
                        << (std::isnan(result.entropy_top1_score) ? "NA" : std::to_string(result.entropy_top1_score)) << ","
                        << result.entropy_top1_rmsd << ","
                        << result.entropy_top1_pose_sha256 << ","
                        << result.H_rep_rank0 << ","
                        << result.H_pop << ","
                        << result.H_rep_mean << ","
                        << result.D_vib << ","
                        << result.thermo_G_bind << ","
                        << result.thermo_H_vct << ","
                        << result.thermo_H_vct_raw << ","
                        << result.thermo_n_heavy << ","
                        << result.thermo_TdS_shannon << ","
                        << result.thermo_TdS_vib << ","
                        << result.thermo_D_vib << ","
                        << result.thermo_compensation << ","
                        << (std::isnan(result.thermo_TdS_shannon_gen500)  ? "NA" : std::to_string(result.thermo_TdS_shannon_gen500))  << ","
                        << (std::isnan(result.thermo_TdS_shannon_gen1000) ? "NA" : std::to_string(result.thermo_TdS_shannon_gen1000)) << ","
                        << (std::isnan(result.cf_best_cluster) ? "NA" : std::to_string(result.cf_best_cluster)) << ","
                        << result.thermo_report_T << ","
                        << result.thermo_I_ES << ","
                        << result.thermo_CF_r2s << ","
                        << "\"" << result.thermo_binding_regime << "\","
                        << result.ensemble_log_Z << ","
                        << result.rmsd_fail_reason << "," << result.docking_exit_code
                        << "," << (result.docking_completed ? 1 : 0) << "," << result.matrix_md5
                        << "," << (result.has_free_energy ? 1 : 0)
                        << "," << (result.cf_fallback ? 1 : 0)
                        << "," << result.evals_actual << "\n";
                }
            } catch (...) {
                // Per-complex CSV is best-effort; failures are non-fatal.
                // The aggregate write_report() still has all data.
            }
        });
    };

    // ── Parallel docking via thread pool ──────────────────────────────────
    // OpenMP is unavailable on macOS (Apple Clang), so we use std::thread.
    // config.num_threads controls how many FlexAIDdS processes run concurrently.
    const size_t n_workers = (config.num_threads > 0)
        ? static_cast<size_t>(config.num_threads) : 1;
    const size_t n_jobs = entries.size();

    if (n_jobs <= 1 || n_workers <= 1) {
        // Serial path — single job or single worker
        for (size_t i = 0; i < n_jobs; ++i) {
            if (shutdown_requested_.load(std::memory_order_relaxed)) {
                std::cerr << "\n[DatasetRunner] Shutdown requested — stopping after "
                          << i << "/" << n_jobs << " jobs\n";
                break;
            }
            dock_one(i);
        }
    } else {
        // Thread pool: atomically distribute indices to workers
        std::atomic<size_t> next_idx{0};
        std::mutex cout_mtx;  // protect interleaved stdout/cerr

        auto worker = [&]() {
            for (;;) {
                if (shutdown_requested_.load(std::memory_order_relaxed)) break;
                size_t idx = next_idx.fetch_add(1);
                if (idx >= n_jobs) break;
                dock_one(idx);
            }
        };

        std::vector<std::thread> pool;
        pool.reserve(n_workers);
        for (size_t w = 0; w < n_workers; ++w) {
            pool.emplace_back(worker);
        }
        for (auto& t : pool) t.join();
    }

    timer.stop();

    // ── Flush async I/O pipeline ─────────────────────────────────────────
    // Blocks until all pending per-complex CSV writes complete.
    io_pipeline.stop();

    // ── TargetServer: cross-ligand competitive binding analysis ────────
    for (const auto& [receptor_path, ts] : target_servers_) {
        if (ts->completed_sessions() < 1) continue;

        BenchmarkReport::CrossLigandResult clr;
        // Extract receptor ID from path (filename without extension)
        clr.receptor_id = fs::path(receptor_path).stem().string();

        // Count ligands for this receptor
        for (size_t i = 0; i < entries.size(); ++i) {
            if (entries[i].receptor_path == receptor_path) {
                clr.n_ligands++;
                if (report.results[i].success) clr.n_completed++;
            }
        }

        // Get ranked ligands from grand partition function Ξ
        if (ts->completed_sessions() >= 2) {
            clr.ranked_ligands = ts->rank_ligands();
        }

        report.cross_ligand_results.push_back(std::move(clr));
    }

    // Compute aggregate statistics
    int success_count = 0;
    int success_rmsd_count = 0;
    int success_pb_count = 0;
    int claim_ready_count = 0;
    int rows_with_any_poses = 0;
    int rmsd_negative_rows = 0;
    int rmsd_negative_wholesale = 0;
    std::vector<double> rmsds;
    std::vector<double> pred_affinities;
    std::vector<double> exp_affinities;

    for (size_t i = 0; i < report.results.size(); ++i) {
        const auto& r = report.results[i];
        if (r.success) success_count++;
        if (r.success_rmsd) success_rmsd_count++;
        if (r.success_pb) success_pb_count++;
        if (r.claim_ready) claim_ready_count++;
        if (r.num_poses > 0) rows_with_any_poses++;
        if (r.rmsd_to_crystal < 0.0f) {
            rmsd_negative_rows++;
            if (r.rmsd_fail_reason == "ref_empty" ||
                r.rmsd_fail_reason == "input_missing" ||
                r.rmsd_fail_reason == "pose_block_empty") {
                rmsd_negative_wholesale++;
            }
        }
        if (r.rmsd_to_crystal >= 0.0f) {
            rmsds.push_back(r.rmsd_to_crystal);
        }
        if (entries[i].has_affinity() && r.predicted_dG != 0.0f &&
            r.has_free_energy && !r.cf_fallback) {
            exp_affinities.push_back(entries[i].experimental_affinity);
            // NOT a pKd. predicted_dG here is the ensemble F estimate (kcal/mol
            // proxy units). CF fallback is excluded: never treat CF as
            // experimental ΔG_bind. The 1.3636 factor is a monotone rescale;
            // Pearson r is invariant (up to sign) under an affine transform.
            pred_affinities.push_back(-r.predicted_dG / 1.3636);
        }
    }

    report.successful = success_count;
    report.successful_rmsd = success_rmsd_count;
    report.successful_pb = success_pb_count;
    report.claim_ready_count = claim_ready_count;

    // ── Zero-success plausibility gate (bug 2026-08-22) ─────────────────
    // Never alters any count; only flags the summary for humans and tooling.
    {
        dataset::ZeroSuccessGateInput gate;
        gate.total_systems = report.total_systems;
        gate.successful_rmsd = success_rmsd_count;
        gate.rows_with_any_poses = rows_with_any_poses;
        gate.rmsd_negative_rows = rmsd_negative_rows;
        gate.rmsd_negative_wholesale = rmsd_negative_wholesale;
        report.suspect_zero_success =
            dataset::zero_success_is_suspect(gate);
        if (report.suspect_zero_success) {
            std::cerr
                << "  [SUMMARY-GATE] *** SUSPECT ZERO-SUCCESS SUMMARY ***\n"
                << "  [SUMMARY-GATE] 0/" << report.total_systems
                << " RMSD successes while " << rows_with_any_poses
                << " rows produced poses and " << rmsd_negative_rows
                << " RMSDs are -1 (" << rmsd_negative_wholesale
                << " wholesale reasons: ref_empty/input_missing/"
                << "pose_block_empty).\n"
                << "  [SUMMARY-GATE] This pattern matched campaign arms "
                << "8/9/10: valid pose libraries, broken crystal-reference "
                << "resolution, 0% summaries.\n"
                << "  [SUMMARY-GATE] Recompute from pose archives with "
                << "scripts/backfill_inline_rmsd.py before quoting this "
                << "summary. Column suspect_zero_success=1 marks the row.\n";
        }
    }

    report.affinity_pairs = static_cast<int>(pred_affinities.size());
    report.success_rate = (report.total_systems > 0)
        ? static_cast<double>(success_count) / report.total_systems : 0.0;
    if (report.total_systems > 0) {
        report.success_rate_rmsd =
            static_cast<double>(success_rmsd_count) / report.total_systems;
        report.success_rate_pb =
            static_cast<double>(success_pb_count) / report.total_systems;
        report.claim_ready_rate =
            static_cast<double>(claim_ready_count) / report.total_systems;
    }

    const auto rmsd_summary = summarize_rmsds(rmsds);
    report.valid_rmsd_count = static_cast<int>(rmsd_summary.count);
    report.mean_rmsd = rmsd_summary.mean;
    report.median_rmsd = rmsd_summary.median;
    report.completed_systems = static_cast<int>(std::count_if(
        report.results.begin(), report.results.end(),
        [](const DockingResult& r) { return r.docking_completed; }));

    // Correlation metrics
    if (pred_affinities.size() >= 3) {
        report.pearson_r    = compute_pearson_r(pred_affinities, exp_affinities);
        report.spearman_rho = compute_spearman_rho(pred_affinities, exp_affinities);
        report.kendall_tau  = compute_kendall_tau(pred_affinities, exp_affinities);
    }

    // ── Restore signal handlers ─────────────────────────────────────────────
    // Clear the global pointers first so stale signals can't dereference them,
    // then restore SIGINT/SIGTERM/SIGHUP to their previous handlers.
    // (Fix A: SIGHUP restored here too; Fix C: kill_all() via destructor only.)
#ifndef _MSC_VER
    g_active_guard    = nullptr;
    g_active_shutdown = nullptr;
    ::sigaction(SIGINT,  &old_int,  nullptr);
    ::sigaction(SIGTERM, &old_term, nullptr);
    ::sigaction(SIGHUP,  &old_hup,  nullptr);
#endif

    return report;
}

// =============================================================================
// Report generation: Markdown + CSV
// =============================================================================

void DatasetRunner::write_report(const BenchmarkReport& report,
                                  const std::string& output_dir) {
    ensure_dir(output_dir);

    std::string safe_name = report.dataset_name;
    std::replace(safe_name.begin(), safe_name.end(), ' ', '_');
    std::replace(safe_name.begin(), safe_name.end(), '-', '_');
    std::transform(safe_name.begin(), safe_name.end(), safe_name.begin(),
                   [](unsigned char c) { return std::tolower(c); });

    // ── Markdown report ──────────────────────────────────────────────
    {
        std::string md_path = output_dir + "/" + safe_name + "_report.md";
        std::ofstream ofs(md_path);

        ofs << "# FlexAIDdS Benchmark Report: " << report.dataset_name << "\n\n";

        // Summary table — claim_ready is the sole headline success metric.
        // RMSD-only and conditional scanned-pool ceiling are diagnostic only.
        ofs << "## Summary\n\n";
        ofs << "| Metric | Value |\n";
        ofs << "|--------|-------|\n";
        ofs << "| Total systems | " << report.total_systems << " |\n";
        ofs << std::fixed << std::setprecision(1);
        ofs << "| **claim_ready (STRICT headline)** | "
            << report.claim_ready_count << " ("
            << (report.claim_ready_rate * 100.0) << "%) |\n";
        ofs << "| success_pb (RMSD∧PB, intermediate) | "
            << report.successful_pb << " ("
            << (report.success_rate_pb * 100.0) << "%) |\n";
        ofs << "| success_rmsd (RMSD-only, diagnostic) | "
            << report.successful_rmsd << " ("
            << (report.success_rate_rmsd * 100.0) << "%) |\n";
        ofs << "| Success rate (legacy == RMSD-only) | "
            << (report.success_rate * 100.0) << "% |\n";
        ofs << std::setprecision(2);
        ofs << "| Runtime-completed systems | " << report.completed_systems << " |\n";
        ofs << "| Valid elected ordered RMSDs | " << report.valid_rmsd_count << " |\n";
        ofs << "| Mean elected ordered RMSD (Å) | ";
        if (report.valid_rmsd_count > 0 && std::isfinite(report.mean_rmsd)) ofs << report.mean_rmsd;
        else ofs << "NA";
        ofs << " |\n| Median elected ordered RMSD (Å) | ";
        if (report.valid_rmsd_count > 0 && std::isfinite(report.median_rmsd)) ofs << report.median_rmsd;
        else ofs << "NA";
        ofs << " |\n";
        ofs << "| Affinity pairs | " << report.affinity_pairs << " |\n";
        ofs << "\n**Notes:** Headline claim success is **claim_ready** only "
               "(ordered RMSD ≤2 Å + official PoseBusters + tENCoM/Eigen + hash "
               "receipts + protocol eligibility). `success_rmsd` is RMSD-only "
               "diagnostic. Pool ceiling (`conditional_scanned_pool_ceiling` / "
               "`best_cluster_rmsd`) is scanned heads/members only — **not** any-pose "
               "and never mutates `seed_echo`.\n";
        if (report.affinity_pairs >= 3 &&
            std::isfinite(report.pearson_r) &&
            std::isfinite(report.spearman_rho) &&
            std::isfinite(report.kendall_tau)) {
            ofs << std::setprecision(3);
            ofs << "| Pearson r (proxy vs experiment) | " << report.pearson_r << " |\n";
            ofs << "| Spearman ρ (proxy vs experiment) | " << report.spearman_rho << " |\n";
            ofs << "| Kendall τ (proxy vs experiment) | " << report.kendall_tau << " |\n";
        } else {
            ofs << "| Pearson r (proxy vs experiment) | NA |\n";
            ofs << "| Spearman ρ (proxy vs experiment) | NA |\n";
            ofs << "| Kendall τ (proxy vs experiment) | NA |\n";
        }
        ofs << "\nCorrelations relate the **CF-proxy** `predicted_dG` (arbitrary units, "
               "monotonically rescaled) to experimental affinity. They measure how well the "
               "proxy *orders* targets; they are **not** evidence of calibrated affinity "
               "prediction, and no pKd is derived from them.\n";
        ofs << "\n";

        // Per-system results table
        // Column semantics (CSV names kept for campaign compatibility):
        //   CF (best_score) = Voronoi CF scoring proxy of elected pose — NOT ΔG
        //   F_est (predicted_dG) = ensemble free-energy estimate or CF fallback
        //   ΔH_est / TΔS_est = configurational ledger proxies when available
        ofs << "## Per-System Results\n\n";
        ofs << "Column notes: **CF** = `best_score` (contact-function scoring proxy, not free energy); "
               "**F_est** = `predicted_dG` (ensemble free-energy estimate when ledger available, else CF fallback — not experimental ΔG_bind); "
               "**ΔH_est** / **TΔS_est** = configurational ledger proxies.\n\n";
        ofs << "| PDB | CF | RMSD_ord | RMSD_H | pool_ceil | claim_ready | success_pb | RMSD-only | F_est | Poses | Time (s) |\n";
        ofs << "|-----|----|----------|--------|-----------|-------------|------------|-----------|-------|-------|----------|\n";

        for (const auto& r : report.results) {
            ofs << "| " << r.pdb_id
                << " | " << std::setprecision(2) << r.best_score
                << " | " << std::setprecision(2) << r.rmsd_to_crystal
                << " | " << std::setprecision(2) << r.rmsd_hungarian
                << " | " << std::setprecision(2) << r.conditional_scanned_pool_ceiling
                << " | " << (r.claim_ready ? "✓" : "✗")
                << " | " << (r.success_pb ? "✓" : "✗")
                << " | " << (r.success_rmsd ? "✓" : "✗")
                << " | " << std::setprecision(2) << r.predicted_dG
                << " | " << r.num_poses
                << " | " << std::setprecision(1) << r.wall_time_s
                << " |\n";
        }

        ofs.close();
        std::cout << "  Markdown report: " << md_path << "\n";
    }

    // ── Cross-ligand competitive binding report ──────────────────────────
    if (!report.cross_ligand_results.empty()) {
        // Markdown section
        std::string cl_md = output_dir + "/" + safe_name + "_cross_ligand.md";
        std::ofstream ofs(cl_md);
        ofs << "# Cross-Ligand Competitive Binding Analysis\n\n";
        ofs << "Generated by TargetServer grand canonical partition function Ξ.\n\n";

        for (const auto& clr : report.cross_ligand_results) {
            ofs << "## Receptor: " << clr.receptor_id << "\n\n";
            ofs << "- Ligands docked: " << clr.n_ligands << "\n";
            ofs << "- Completed (binding modes found): " << clr.n_completed << "\n\n";

            if (!clr.ranked_ligands.empty()) {
                ofs << "### Ranked Ligands (by ensemble F estimate, ascending)\n\n";
                ofs << "F_est is the grand-partition session energy (ensemble free-energy "
                       "estimate or CF fallback), **not** experimental binding free energy.\n\n";
                ofs << "| Rank | Ligand | F_est (kcal/mol proxy) | p(bind) |\n";
                ofs << "|------|--------|------------------------|--------|\n";
                int rank = 1;
                for (const auto& lr : clr.ranked_ligands) {
                    ofs << "| " << rank++
                        << " | " << lr.name
                        << " | " << std::fixed << std::setprecision(3) << lr.dG
                        << " | " << std::setprecision(4) << lr.p_bound
                        << " |\n";
                }
                ofs << "\n";
            }
        }

        ofs.close();
        std::cout << "  Cross-ligand report: " << cl_md << "\n";

        // CSV version
        std::string cl_csv = output_dir + "/" + safe_name + "_cross_ligand.csv";
        std::ofstream coefs(cl_csv);
        // Column `delta_G_kcal` kept for compatibility: stores grand-PF F_est
        // (ensemble free-energy estimate / CF fallback), not experimental ΔG.
        coefs << "receptor,ligand,delta_G_kcal,binding_probability,rank\n";
        for (const auto& clr : report.cross_ligand_results) {
            int rank = 1;
            for (const auto& lr : clr.ranked_ligands) {
                coefs << std::fixed << std::setprecision(4)
                      << clr.receptor_id << ","
                      << lr.name << ","
                      << lr.dG << ","
                      << lr.p_bound << ","
                      << rank++ << "\n";
            }
        }
        coefs.close();
        std::cout << "  Cross-ligand CSV: " << cl_csv << "\n";
    }

    // ── CSV results ──────────────────────────────────────────────────
    {
        std::string csv_path = output_dir + "/" + safe_name + "_results.csv";
        std::ofstream ofs(csv_path);

        // ITC calibration: when FLEXAIDDS_THERMO_CSV=1, append the raw
        // thermodynamic decomposition columns (H_vct/TdS_vib/TdS_shannon/G_bind)
        // to the aggregate results CSV so benchmarks/calibrate_itc.py can fit the
        // α (enthalpy) and β (entropy) scaling factors directly from one file.
        const bool thermo_csv = protocol_cfg_.thermo_csv;

        ofs << "pdb_id,best_score,rmsd_to_crystal,rmsd_hungarian,predicted_dG,"
               "predicted_dH,predicted_TdS,shannon_entropy,search_entropy_proxy,num_poses,wall_time_s,success,"
               "success_rmsd,pb_pass,success_pb,claim_ready,score_pose_consistent,score_pose_delta,"
               "pb_backend,pose_sha256,rmsd_pose_sha256,"
               "posebusters_pose_sha256,posebusters_input_sha256,"
               "tencom_status,tencom_basis,eigen_status,tencom_pose_sha256,eigen_n_modes,elected_H_vib,"
               "dsvib_status,dsvib_basis,dsvib_ndof,dsvib_nflexbonds,"
               "dsvib_S_complex_minus_apo_kcal_mol_K,dsvib_S_ligand_free_kcal_mol_K,"
               "dsvib_dS_kcal_mol_K,dsvib_minus_T_dS_kcal_mol,"
               "native_pose_seeded,native_pose_seed_fraction,protocol_claim_eligible,"
               "cf_native,best_cluster_rmsd,conditional_scanned_pool_ceiling,best_cluster_idx,"
               "seed_echo,pose_source,"
               // The row writer below emits election_mode/consensus_count/rank0_demoted
               // here. Omitting them left the header 3 fields short of every row, so
               // pandas promoted the surplus to an index and shifted every named column
               // from cf_top1_pose_path onward left by 3 -- silently, without an error.
               "election_mode,consensus_count,rank0_demoted,"
               "cf_top1_pose_path,cf_top1_score,cf_top1_rmsd,cf_top1_pose_sha256,"
               "entropy_top1_pose_path,entropy_top1_score,entropy_top1_rmsd,entropy_top1_pose_sha256,"
               "H_rep_rank0,H_pop,H_rep_mean,D_vib";
        if (thermo_csv) {
            ofs << ",g_bind,h_vct,h_vct_raw,n_heavy,tds_shannon,tds_vib";
            ofs << ",report_T,i_es,cf_r2s,binding_regime";
        }
        // Appended at END (not mid-header): column names are position-stable
        // for live campaigns; new diagnostics go last.
        ofs << ",rmsd_fail_reason,docking_exit_code,docking_completed,matrix_md5,pb_ran,pb_n_checks,pb_n_pass,pb_n_fail,has_free_energy,cf_fallback,evals_actual\n";

        for (const auto& r : report.results) {
            ofs << std::fixed << std::setprecision(4)
                << r.pdb_id << ","
                << r.best_score << ","
                << r.rmsd_to_crystal << ","
                << r.rmsd_hungarian << ","
                << r.predicted_dG << ","
                << r.predicted_dH << ","
                << r.predicted_TdS << ","
                << r.shannon_entropy << ","
                << r.search_entropy_proxy << ","
                << r.num_poses << ","
                << r.wall_time_s << ","
                << (r.success ? 1 : 0) << ","
                << (r.success_rmsd ? 1 : 0) << ","
                << (r.pb_pass ? 1 : 0) << ","
                << (r.success_pb ? 1 : 0) << ","
                << (r.claim_ready ? 1 : 0) << ","
                << (r.score_pose_consistent ? 1 : 0) << ","
                << (std::isnan(r.score_pose_delta) ? "NA" : std::to_string(r.score_pose_delta)) << ","
                << r.pb_backend << ","
                << r.pose_sha256 << ","
                << r.rmsd_pose_sha256 << ","
                << r.posebusters_pose_sha256 << ","
                << r.posebusters_input_sha256 << ","
                << r.tencom_status << ","
                << r.tencom_basis << ","
                << r.eigen_status << ","
                << r.tencom_pose_sha256 << ","
                << r.eigen_n_modes << ","
                << r.elected_H_vib << ","
                << r.dsvib_status << ","
                << r.dsvib_basis << ","
                << r.dsvib_ndof << ","
                << r.dsvib_nflexbonds << ","
                << (std::isnan(r.dsvib_S_complex_minus_apo_kcal_mol_K) ? "NA" : std::to_string(r.dsvib_S_complex_minus_apo_kcal_mol_K)) << ","
                << (std::isnan(r.dsvib_S_ligand_free_kcal_mol_K) ? "NA" : std::to_string(r.dsvib_S_ligand_free_kcal_mol_K)) << ","
                << (std::isnan(r.dsvib_dS_kcal_mol_K) ? "NA" : std::to_string(r.dsvib_dS_kcal_mol_K)) << ","
                << (std::isnan(r.dsvib_minus_T_dS_kcal_mol) ? "NA" : std::to_string(r.dsvib_minus_T_dS_kcal_mol)) << ","
                << (r.native_pose_seeded ? 1 : 0) << ","
                << r.native_pose_seed_fraction << ","
                << (r.protocol_claim_eligible ? 1 : 0) << ","
                << r.cf_native << ","
                << r.best_cluster_rmsd << ","
                << r.conditional_scanned_pool_ceiling << ","
                << r.best_cluster_idx << ","
                << (r.seed_echo ? 1 : 0) << ","
                << r.pose_source << ","
                << r.election_mode << ","
                << r.consensus_count << ","
                << (r.rank0_demoted ? 1 : 0) << ","
                << "\"" << r.cf_top1_pose_path << "\","
                << (std::isnan(r.cf_top1_score) ? "NA" : std::to_string(r.cf_top1_score)) << ","
                << r.cf_top1_rmsd << ","
                << r.cf_top1_pose_sha256 << ","
                << "\"" << r.entropy_top1_pose_path << "\","
                << (std::isnan(r.entropy_top1_score) ? "NA" : std::to_string(r.entropy_top1_score)) << ","
                << r.entropy_top1_rmsd << ","
                << r.entropy_top1_pose_sha256 << ","
                << r.H_rep_rank0 << ","
                << r.H_pop << ","
                << r.H_rep_mean << ","
                << r.D_vib;
            if (thermo_csv) {
                ofs << "," << r.thermo_G_bind
                    << "," << r.thermo_H_vct
                    << "," << r.thermo_H_vct_raw
                    << "," << r.thermo_n_heavy
                    << "," << r.thermo_TdS_shannon
                    << "," << r.thermo_TdS_vib
                    << "," << r.thermo_report_T
                    << "," << r.thermo_I_ES
                    << "," << r.thermo_CF_r2s
                    << ",\"" << r.thermo_binding_regime << "\"";
            }
            ofs << "," << r.rmsd_fail_reason << "," << r.docking_exit_code
                << "," << (r.docking_completed ? 1 : 0) << "," << r.matrix_md5
                << "," << (r.pb_ran ? 1 : 0) << "," << r.pb_n_checks
                << "," << r.pb_n_pass << "," << r.pb_n_fail
                << "," << (r.has_free_energy ? 1 : 0)
                << "," << (r.cf_fallback ? 1 : 0)
                << "," << r.evals_actual << "\n";
        }

        ofs.close();
        std::cout << "  CSV results: " << csv_path
                  << (thermo_csv ? "  [+thermo columns]" : "") << "\n";
    }

    // ── Summary CSV ──────────────────────────────────────────────────
    {
        std::string summary_csv = output_dir + "/" + safe_name + "_summary.csv";
        std::ofstream ofs(summary_csv);

        // Headline: claim_ready. RMSD-only and pool ceiling stay diagnostic.
        // Runtime and valid-count fields are appended; existing positions stay stable:
        // 1 when the zero-success plausibility gate fired (bug 2026-08-22).
        ofs << "dataset,total_systems,"
               "claim_ready_count,claim_ready_rate,"
               "successful_pb,success_rate_pb,"
               "successful_rmsd,success_rate_rmsd,"
               "successful,success_rate,"
               "mean_rmsd,median_rmsd,pearson_r,spearman_rho,kendall_tau,"
               "suspect_zero_success,valid_rmsd_count,completed_systems\n";
        ofs << std::fixed << std::setprecision(4)
            << report.dataset_name << ","
            << report.total_systems << ","
            << report.claim_ready_count << ","
            << report.claim_ready_rate << ","
            << report.successful_pb << ","
            << report.success_rate_pb << ","
            << report.successful_rmsd << ","
            << report.success_rate_rmsd << ","
            << report.successful << ","
            << report.success_rate << ",";
        if (report.valid_rmsd_count > 0 && std::isfinite(report.mean_rmsd)) ofs << report.mean_rmsd;
        ofs << ",";
        if (report.valid_rmsd_count > 0 && std::isfinite(report.median_rmsd)) ofs << report.median_rmsd;
        ofs << "," << report.pearson_r << ","
            << report.spearman_rho << ","
            << report.kendall_tau << ","
            << (report.suspect_zero_success ? 1 : 0) << ","
            << report.valid_rmsd_count << "," << report.completed_systems << "\n";

        ofs.close();
        std::cout << "  Summary CSV: " << summary_csv << "\n";
    }
}

} // namespace dataset

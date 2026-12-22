// =============================================================================
// test_dataset_runner.cpp — GTest suite for DatasetRunner
//
// Tests:
//   - PDB code list validity (correct count for each dataset)
//   - Statistical metric computation (Pearson, Spearman, Kendall on synthetic)
//   - RMSD computation on known coordinates
//   - BenchmarkSet enum parsing
//   - Report generation
//   - PDB HETATM parsing (with inline test data)
//   - Ligand extraction logic
//   - Excluded residue set
//
// Copyright 2026 Le Bonhomme Pharma. Licensed under Apache-2.0.
// =============================================================================

// Include gtest FIRST to avoid macro pollution from flexaid.h (e.g. #define E)
#include <gtest/gtest.h>
#define private public
#include "DatasetRunner.h"
#include "DatasetRunnerStats.h"  // P0 leaf: pure stats must compile standalone
#include "DatasetRunnerProvenance.h"  // P1 leaf: provenance.json writer
#include "DatasetThermoLog.h"
#include "predicted_dg_contract.h"
#include "rmsd_crosscheck_engine.h"   // engine calc_Hungarian_RMSD, for the cross-check
#undef private
#include "DatasetRunEvidence.h"
#include "generated/dataset_codes.inc"  // declared source records for the generated rosters
#include <algorithm>
#include <cctype>
#include <cmath>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <map>
#include <set>
#include <sstream>
#include <vector>

namespace fs = std::filesystem;
using namespace dataset;

TEST(DatasetThermoLog, ParsesCurrentProxyLabelsExactly) {
    DatasetThermoLog parsed;
    parsed.consume("  F-like proxy          F~  =   -12.3456 [legacy transform]");
    parsed.consume("  Mean CF proxy       <CF>  =    -9.5000 [CF units]");
    parsed.consume("  S-like diagnostic         =     0.009543 [proxy scale/K]");

    EXPECT_TRUE(parsed.have_free_energy);
    EXPECT_TRUE(parsed.have_mean_energy);
    EXPECT_TRUE(parsed.have_configurational_entropy);
    EXPECT_FLOAT_EQ(parsed.free_energy, -12.3456f);
    EXPECT_FLOAT_EQ(parsed.mean_energy, -9.5f);
    EXPECT_FLOAT_EQ(parsed.configurational_entropy, 0.009543f);
}

TEST(DatasetThermoLog, RetainsLegacyLabelCompatibility) {
    DatasetThermoLog parsed;
    parsed.consume("  Helmholtz free energy  F  = -8.25 kcal/mol");
    parsed.consume("  Mean energy          <E>  = -7.00 kcal/mol");
    parsed.consume("  Entropy (conf)        S   = 0.0042 kcal/(mol*K)");

    EXPECT_TRUE(parsed.have_free_energy);
    EXPECT_TRUE(parsed.have_mean_energy);
    EXPECT_TRUE(parsed.have_configurational_entropy);
    EXPECT_FLOAT_EQ(parsed.free_energy, -8.25f);
    EXPECT_FLOAT_EQ(parsed.mean_energy, -7.0f);
    EXPECT_FLOAT_EQ(parsed.configurational_entropy, 0.0042f);
}

TEST(DatasetThermoLog, LegacyMeanCannotLeakFromAnotherEnsemble) {
    DatasetThermoLog parsed;
    parsed.consume("F-like proxy F~ = -10");
    parsed.consume("Mean CF proxy <CF> = -10");
    parsed.consume("S-like diagnostic = 0");
    parsed.consume("F-like proxy = -12");
    parsed.consume("Mean CF = -12");
    parsed.consume("S-like value = 0");

    EXPECT_TRUE(parsed.have_mean_energy);
    EXPECT_DOUBLE_EQ(parsed.free_energy, -10.0);
    EXPECT_DOUBLE_EQ(parsed.mean_energy, -10.0);
    EXPECT_DOUBLE_EQ(parsed.configurational_entropy, 0.0);
    EXPECT_DOUBLE_EQ(parsed.mean_energy - parsed.free_energy, 0.0);

    DatasetThermoLog means;
    means.consume("Mean CF = -3.25");
    EXPECT_FALSE(means.have_mean_energy);
}

TEST(DatasetThermoLog, MalformedLineCannotRevokeAnEarlierGoodParse) {
    // The inline parsers this helper replaced only set their flag inside a
    // successful try, so a later unparsable line left the earlier value intact.
    DatasetThermoLog parsed;
    parsed.consume("  F-like proxy          F~  =   -12.3456 [legacy transform]");
    parsed.consume("  Mean CF proxy       <CF>  =    -9.5000 [CF units]");
    parsed.consume("  S-like diagnostic         =     0.009543 [proxy scale/K]");
    ASSERT_TRUE(parsed.have_free_energy);

    parsed.consume("  F-like proxy          F~  = unavailable");
    parsed.consume("  Mean CF proxy       <CF>  = n/a");
    parsed.consume("  S-like diagnostic         = ?");

    EXPECT_TRUE(parsed.have_free_energy);
    EXPECT_TRUE(parsed.have_mean_energy);
    EXPECT_TRUE(parsed.have_configurational_entropy);
    EXPECT_FLOAT_EQ(parsed.free_energy, -12.3456f);
    EXPECT_FLOAT_EQ(parsed.mean_energy, -9.5f);
    EXPECT_FLOAT_EQ(parsed.configurational_entropy, 0.009543f);
}

TEST(DatasetThermoLog, MalformedValuesFailClosed) {
    DatasetThermoLog parsed;
    parsed.consume("  F-like proxy F~ = unavailable");
    parsed.consume("  Mean CF proxy <CF> = nope");
    parsed.consume("  S-like diagnostic = ?");

    EXPECT_FALSE(parsed.have_free_energy);
    EXPECT_FALSE(parsed.have_mean_energy);
    EXPECT_FALSE(parsed.have_configurational_entropy);
}

TEST(DatasetThermoLog, FullRecordKeepsItsOwnStageAndPopulation) {
    DatasetThermoLog parsed;
    parsed.consume("F-like proxy F~ = -10");
    parsed.consume("Mean CF proxy <CF> = -10");
    parsed.consume("S-like diagnostic = 0");
    parsed.consume("[RUN_PROTOCOL] temperature_K=300 matrix_md5=9dc93717dfed0698006d88dd6a9627bc seed=17");
    parsed.consume("[ENSEMBLE] stage=post_rescore temperature_K=300 n=2 F=-0.413227870827542 "
                   "mean=0 S=0.001377426236091807 log_Z=0.6931471805599453 claim_validity=proxy_only");
    parsed.consume("Mean CF = -12");
    parsed.consume("H_final = 2.0");
    parsed.consume("[THERMO_SNAP gen=500] TdS_shannon=0.9");
    parsed.consume("[GRAND] log_Z=0 ligand=ga-ligand n_modes=1 conc=1 temperature_K=300");
    parsed.consume("[GRAND] ga-ligand: log_Z=0 p_bind=0.5 dG=0 claim_validity=proxy_only");

    DockingResult result;
    result.matrix_md5 = "9dc93717dfed0698006d88dd6a9627bc";
    apply_restart_thermo(result, parsed, 2, 17, 300, 1);
    ASSERT_TRUE(result.has_free_energy);
    EXPECT_FALSE(result.cf_fallback);
    EXPECT_EQ(result.thermo_stage, "post_rescore");
    EXPECT_EQ(result.thermo_restart, 2);
    EXPECT_EQ(result.thermo_seed, 17);
    EXPECT_FALSE(parsed.protocol_matches(300, result.matrix_md5, 18));
    EXPECT_EQ(result.thermo_sample_count, 2);
    EXPECT_EQ(result.thermo_temperature_K, 300.0);
    EXPECT_NEAR(result.predicted_dG, -0.41322787, 1e-7);
    EXPECT_FLOAT_EQ(result.predicted_dH, 0.0f);
    EXPECT_NEAR(result.predicted_TdS, 0.41322787, 1e-7);
    EXPECT_NEAR(result.shannon_entropy, std::log(2.), 1e-6);
    EXPECT_TRUE(result.has_search_entropy_proxy);
    EXPECT_FLOAT_EQ(result.search_entropy_proxy, 2.0f);
    EXPECT_FLOAT_EQ(result.thermo_TdS_shannon_gen500, 0.9f);
    EXPECT_TRUE(result.has_ensemble_log_Z);
    EXPECT_DOUBLE_EQ(result.ensemble_log_Z, 0.0);
    EXPECT_FALSE(parsed.registered_at(300, 1e-6));
    EXPECT_FALSE(parsed.registered_at(298, 1));
    EXPECT_FALSE(parsed.protocol_matches(298, result.matrix_md5, 17));
    EXPECT_FALSE(parsed.protocol_matches(300, std::string(32, 'a'), 17));
}

TEST(DatasetThermoLog, SearchEntropyCannotCompleteTheEnsembleOrFabricateLogZ) {
    DatasetThermoLog parsed;
    parsed.consume("H_final = 2");
    parsed.consume("F-like proxy F~ = -7");
    parsed.consume("Mean CF = -12");
    parsed.consume("Shannon conf entropy = 4.5 nats");
    DockingResult result;
    result.best_score = -5.0f;
    apply_restart_thermo(result, parsed, 0, 17, 300, 1);
    EXPECT_TRUE(result.has_search_entropy_proxy);
    EXPECT_FLOAT_EQ(result.search_entropy_proxy, 2.0f);
    EXPECT_FALSE(result.has_free_energy);
    EXPECT_TRUE(result.cf_fallback);
    EXPECT_FLOAT_EQ(result.predicted_dG, -5.0f);
    EXPECT_FLOAT_EQ(result.predicted_TdS, 0.0f);
    EXPECT_FLOAT_EQ(result.shannon_entropy, 0.0f);
    EXPECT_FALSE(result.has_ensemble_log_Z);
    EXPECT_EQ(result.thermo_stage, "unavailable");
}

TEST(DatasetThermoLog, NamedFallbackIsIndependentOfLogZAndPreservesZero) {
    for (const auto value : {"-1", "0"}) {
        DatasetThermoLog parsed;
        parsed.consume(std::string("[GRAND] A: log_Z=2.5 p_bind=1 dG=") + value);
        DockingResult result;
        result.best_score = -5;
        apply_restart_thermo(result, parsed, 0, 17, 300, 1);
        EXPECT_TRUE(result.cf_fallback);
        EXPECT_FLOAT_EQ(result.predicted_dG, std::stof(value));
        EXPECT_FALSE(result.has_ensemble_log_Z);
    }
}

TEST(DatasetThermoLog, PartialNonfiniteAmbiguousOrMismatchedRecordsFailClosed) {
    for (const auto fields : {
         "temperature_K=298 n=1 F=0 mean=0 S=0 log_Z=0",
         "temperature_K=300 n=1 F=0 mean=1 S=0 log_Z=0",
         "temperature_K=300 n=1 F=0 mean=0 S=0 log_Z=1",
         "temperature_K=300 n=1 F=0 F=-1 mean=0 S=0 log_Z=0",
         "temperature_K=300 n=1 F=0 mean=0 S=nan log_Z=0",
         "temperature_K=300 n=1 F=0 mean=0 S=0 log_Z=0bad",
         "temperature_K=300 n=1 F=0 mean=0 log_Z=0"}) {
        DatasetThermoLog parsed;
        parsed.consume("F-like proxy F~ = -10");
        parsed.consume("Mean CF proxy <CF> = -10");
        parsed.consume("S-like diagnostic = 0");
        parsed.consume("[RUN_PROTOCOL] temperature_K=300 matrix_md5=9dc93717dfed0698006d88dd6a9627bc seed=17");
        parsed.consume(std::string("[ENSEMBLE] stage=post_rescore ") + fields +
                       " claim_validity=proxy_only");
        DockingResult result;
        result.matrix_md5 = "9dc93717dfed0698006d88dd6a9627bc";
        apply_restart_thermo(result, parsed, 0, 17, 300, 1);
        EXPECT_FALSE(result.has_free_energy) << fields;
        EXPECT_FALSE(result.has_ensemble_log_Z);
    }
}

TEST(DatasetThermoLog, UnverifiedOrForeignRegistrationIsUnavailable) {
    for (const auto ligand : {"ga-ligand", "other"}) {
        DatasetThermoLog parsed;
        if (std::string(ligand) == "other")
            parsed.consume("[RUN_PROTOCOL] temperature_K=300 matrix_md5=9dc93717dfed0698006d88dd6a9627bc seed=17");
        parsed.consume(std::string("[GRAND] log_Z=1 ligand=") + ligand +
                       " n_modes=1 conc=1 temperature_K=300");
        DockingResult result;
        result.matrix_md5 = "9dc93717dfed0698006d88dd6a9627bc";
        apply_restart_thermo(result, parsed, 0, 17, 300, 1);
        EXPECT_FALSE(result.has_ensemble_log_Z);
    }
}

// =============================================================================
// PDB code list validity tests
// =============================================================================

TEST(DatasetRunnerCodes, AstexDiverse85Count) {
    auto codes = DatasetRunner::astex_diverse_codes();
    EXPECT_EQ(codes.size(), 85u);
}

TEST(DatasetRunnerCodes, AstexDiverse85NoDuplicates) {
    auto codes = DatasetRunner::astex_diverse_codes();
    std::set<std::string> unique(codes.begin(), codes.end());
    EXPECT_EQ(unique.size(), codes.size()) << "Astex Diverse list has duplicates";
}

TEST(DatasetRunnerCodes, AstexDiverse85ValidFormat) {
    auto codes = DatasetRunner::astex_diverse_codes();
    for (const auto& code : codes) {
        EXPECT_EQ(code.size(), 4u) << "Invalid PDB code length: " << code;
        // PDB codes: digit followed by 3 alphanumeric
        EXPECT_TRUE(std::isdigit(static_cast<unsigned char>(code[0])))
            << "First char should be digit: " << code;
        for (size_t i = 1; i < 4; ++i) {
            EXPECT_TRUE(std::isalnum(static_cast<unsigned char>(code[i])))
                << "Char " << i << " should be alphanumeric: " << code;
        }
    }
}

TEST(DatasetRunnerCodes, AstexDiverse85SpecificCodes) {
    auto codes = DatasetRunner::astex_diverse_codes();
    // Check first and last codes from the hardcoded list
    EXPECT_EQ(codes.front(), "1G9V");
    EXPECT_EQ(codes.back(), "2J62");
    // Check a few known codes are present
    auto has = [&](const std::string& c) {
        return std::find(codes.begin(), codes.end(), c) != codes.end();
    };
    EXPECT_TRUE(has("1Z95"));
    EXPECT_TRUE(has("1UNL"));
    EXPECT_TRUE(has("1HQ2"));
    EXPECT_TRUE(has("2BM2"));
}

// This repository's casf2016 roster is 283 codes. a0fef2bf removed "3QGS" and
// "3RP3" from a 285-code list after both resolved as WDRN against data.rcsb.org:
// an ID was reserved, the deposition was withdrawn before release, no
// coordinates were ever published. Neither appears in the removed-entry list, so
// there is no successor code to substitute and removal was the only option.
//
// 285 is the published CASF-2016 core set (Su et al. 2019, 57 clusters x 5).
// Since issue #482 the roster is generated from CoreSet.dat with
// provenance=ROSTER_CSV; tests/test_dataset_codes_codegen.py enforces the
// 285 / 57 x 5 invariant on the source CSV. The 283-code roster this replaced
// overlapped the published set on only 115 codes.
TEST(DatasetRunnerCodes, CASF2016Count) {
    auto codes = DatasetRunner::casf2016_codes();
    EXPECT_EQ(codes.size(), 285u);

    // The compiled list must agree with the count its OWN generated source
    // record declares. A hand-edit to LIB/generated/dataset_codes.inc that adds
    // or drops a code without rerunning scripts/gen_dataset_codes.py fails here
    // even if someone also updates the literal above.
    EXPECT_EQ(codes.size(),
              flexaids::generated::dataset_code_source("casf2016").count);
}

// Withdrawn depositions must stay out BY NAME. Neither 3QGS nor 3RP3 is in the
// published core set; they were in the replaced 283-code roster until a0fef2bf.
// A count assertion alone cannot see one being re-added while another code is
// dropped, so the guard stays.
TEST(DatasetRunnerCodes, CASF2016ExcludesWithdrawnDepositions) {
    auto codes = DatasetRunner::casf2016_codes();
    for (const char* withdrawn : {"3QGS", "3RP3"}) {
        const bool present =
            std::find(codes.begin(), codes.end(), withdrawn) != codes.end();
        EXPECT_FALSE(present)
            << withdrawn << " is a WDRN deposition (never released; removed in "
            << "a0fef2bf) and must not appear in the executed roster";
    }
}

TEST(DatasetRunnerCodes, CASF2016NoDuplicates) {
    auto codes = DatasetRunner::casf2016_codes();
    std::set<std::string> unique(codes.begin(), codes.end());
    EXPECT_EQ(unique.size(), codes.size()) << "CASF-2016 list has duplicates";
}

TEST(DatasetRunnerCodes, DUDETargetCount) {
    auto targets = DatasetRunner::dude_targets();
    EXPECT_EQ(targets.size(), 102u);
}

TEST(DatasetRunnerCodes, DUDENoDuplicates) {
    auto targets = DatasetRunner::dude_targets();
    std::set<std::string> unique(targets.begin(), targets.end());
    EXPECT_EQ(unique.size(), targets.size()) << "DUD-E target list has duplicates";
}

TEST(DatasetRunnerCodes, HAP2Count) {
    auto codes = DatasetRunner::hap2_codes();
    EXPECT_EQ(codes.size(), 59u);
}

TEST(DatasetRunnerCodes, AstexNonNativeTargetCount) {
    auto targets = astex_nonnative_targets();
    // 65 targets (but we have a representative subset)
    EXPECT_GE(targets.size(), 30u);

    // Count total structures
    size_t total = 0;
    for (const auto& t : targets) {
        total += 1 + t.alternative_pdbs.size(); // native + alternatives
    }
    EXPECT_GE(total, 500u) << "Expected at least 500 total structures in Astex Non-Native";
}

// =============================================================================
// Statistical computation tests (synthetic data)
// =============================================================================

TEST(StatisticalMetrics, PearsonPerfectPositive) {
    // Perfect positive correlation
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {2.0, 4.0, 6.0, 8.0, 10.0};
    double r = compute_pearson_r(x, y);
    EXPECT_NEAR(r, 1.0, 1e-10);
}

TEST(StatisticalMetrics, PearsonPerfectNegative) {
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {10.0, 8.0, 6.0, 4.0, 2.0};
    double r = compute_pearson_r(x, y);
    EXPECT_NEAR(r, -1.0, 1e-10);
}

TEST(StatisticalMetrics, PearsonZero) {
    // Uncorrelated data
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {1.0, -1.0, 1.0, -1.0, 1.0};
    double r = compute_pearson_r(x, y);
    // Not exactly zero but close to zero
    EXPECT_LT(std::abs(r), 0.5);
}

TEST(StatisticalMetrics, PearsonKnownValue) {
    // Known Pearson r ≈ 0.8
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    std::vector<double> y = {1.2, 2.5, 2.8, 4.1, 5.3, 5.8};
    double r = compute_pearson_r(x, y);
    EXPECT_NEAR(r, 0.995, 0.01);  // Nearly perfect correlation
}

TEST(StatisticalMetrics, SpearmanPerfect) {
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {10.0, 20.0, 30.0, 40.0, 50.0};
    double rho = compute_spearman_rho(x, y);
    EXPECT_NEAR(rho, 1.0, 1e-10);
}

TEST(StatisticalMetrics, SpearmanPerfectNegative) {
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {50.0, 40.0, 30.0, 20.0, 10.0};
    double rho = compute_spearman_rho(x, y);
    EXPECT_NEAR(rho, -1.0, 1e-10);
}

TEST(StatisticalMetrics, SpearmanMonotone) {
    // Monotone but non-linear: Spearman should be 1.0
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {1.0, 4.0, 9.0, 16.0, 25.0}; // y = x^2
    double rho = compute_spearman_rho(x, y);
    EXPECT_NEAR(rho, 1.0, 1e-10);
}

TEST(StatisticalMetrics, KendallPerfect) {
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {1.0, 2.0, 3.0, 4.0, 5.0};
    double tau = compute_kendall_tau(x, y);
    EXPECT_NEAR(tau, 1.0, 1e-10);
}

TEST(StatisticalMetrics, KendallPerfectNegative) {
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {5.0, 4.0, 3.0, 2.0, 1.0};
    double tau = compute_kendall_tau(x, y);
    EXPECT_NEAR(tau, -1.0, 1e-10);
}

TEST(StatisticalMetrics, KendallWithTies) {
    // With ties: tau-b should handle them
    std::vector<double> x = {1.0, 2.0, 2.0, 3.0};
    std::vector<double> y = {1.0, 2.0, 2.0, 3.0};
    double tau = compute_kendall_tau(x, y);
    EXPECT_NEAR(tau, 1.0, 1e-10);
}

TEST(StatisticalMetrics, KendallKnownValue) {
    // Example from Wikipedia: x = (1,2,3,4,5), y = (3,4,1,2,5)
    // C = 6, D = 4, tau = (6-4)/10 = 0.2
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {3.0, 4.0, 1.0, 2.0, 5.0};
    double tau = compute_kendall_tau(x, y);
    EXPECT_NEAR(tau, 0.2, 1e-10);
}

TEST(StatisticalMetrics, EmptyInput) {
    std::vector<double> empty;
    EXPECT_EQ(compute_pearson_r(empty, empty), 0.0);
    EXPECT_EQ(compute_spearman_rho(empty, empty), 0.0);
    EXPECT_EQ(compute_kendall_tau(empty, empty), 0.0);
}

TEST(StatisticalMetrics, SingleElement) {
    std::vector<double> x = {1.0};
    std::vector<double> y = {2.0};
    EXPECT_EQ(compute_pearson_r(x, y), 0.0);
    EXPECT_EQ(compute_spearman_rho(x, y), 0.0);
    EXPECT_EQ(compute_kendall_tau(x, y), 0.0);
}

// Leaf isolation: constant / mismatched series (DatasetRunnerStats.cpp contract)
TEST(StatisticalMetrics, ConstantSeriesReturnsZero) {
    std::vector<double> x = {3.0, 3.0, 3.0, 3.0};
    std::vector<double> y = {1.0, 2.0, 3.0, 4.0};
    EXPECT_EQ(compute_pearson_r(x, y), 0.0);
    EXPECT_EQ(compute_pearson_r(y, x), 0.0);
}

TEST(StatisticalMetrics, MismatchedLengthReturnsZero) {
    std::vector<double> x = {1.0, 2.0, 3.0};
    std::vector<double> y = {1.0, 2.0};
    EXPECT_EQ(compute_pearson_r(x, y), 0.0);
    EXPECT_EQ(compute_spearman_rho(x, y), 0.0);
    EXPECT_EQ(compute_kendall_tau(x, y), 0.0);
}

// =============================================================================
// RMSD computation tests
// =============================================================================

TEST(RMSDComputation, IdenticalCoords) {
    std::vector<float> coords = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f};
    double rmsd = compute_rmsd(coords, coords);
    EXPECT_NEAR(rmsd, 0.0, 1e-10);
}

TEST(RMSDComputation, KnownRMSD) {
    // 2 atoms, one shifted by 1.0 in x, other identical
    // RMSD = sqrt((1^2 + 0 + 0 + 0 + 0 + 0) / 2) = sqrt(0.5) ≈ 0.707
    std::vector<float> a = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    std::vector<float> b = {1.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    double rmsd = compute_rmsd(a, b);
    EXPECT_NEAR(rmsd, std::sqrt(0.5), 1e-5);
}

TEST(RMSDComputation, UniformShift) {
    // All atoms shifted by same amount: RMSD = that amount
    std::vector<float> a = {0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f};
    std::vector<float> b = {2.0f, 0.0f, 0.0f, 3.0f, 1.0f, 1.0f};
    double rmsd = compute_rmsd(a, b);
    EXPECT_NEAR(rmsd, 2.0, 1e-5);
}

TEST(RMSDComputation, EmptyCoords) {
    std::vector<float> empty;
    double rmsd = compute_rmsd(empty, empty);
    EXPECT_EQ(rmsd, -1.0); // Invalid/not-computed sentinel
}

TEST(RMSDComputation, MismatchedSize) {
    std::vector<float> a = {0.0f, 0.0f, 0.0f};
    std::vector<float> b = {0.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f};
    double rmsd = compute_rmsd(a, b);
    EXPECT_EQ(rmsd, -1.0); // Invalid/not-computed sentinel
}

// =============================================================================
// Symmetry-corrected (Hungarian) RMSD — the ACTUAL production symmetry metric
// (dataset::hungarian_rmsd, shared by compute_pose_ligand_rmsd / pose_pose_rmsd).
// These lock the two ways a symmetry correction can silently cheat:
//   (1) rescuing a genuine displacement, and
//   (2) pairing atoms across element types (e.g. Cl<->C — the halogen-typing
//       failure mode). A symmetry correction can only ever LOWER an RMSD, so a
//       cross-element pairing would flatter every number; these forbid it.
// =============================================================================
namespace {
using ElemXYZ = std::vector<std::pair<std::string, std::array<float, 3>>>;
ElemXYZ mk_elem_xyz(
    std::initializer_list<std::pair<const char*, std::array<float, 3>>> in) {
    ElemXYZ v;
    for (const auto& p : in) v.push_back({std::string(p.first), p.second});
    return v;
}
} // namespace

TEST(HungarianRMSD, IdenticalIsZero) {
    ElemXYZ m = mk_elem_xyz({{"C", {0, 0, 0}}, {"N", {1, 0, 0}}, {"O", {0, 1, 0}}});
    EXPECT_NEAR(dataset::hungarian_rmsd(m, m), 0.0f, 1e-5f);
}

TEST(HungarianRMSD, GenuineDisplacementNotRescued) {
    // A rigid 3 A translation must stay 3 A — symmetry cannot hide it.
    ElemXYZ a = mk_elem_xyz({{"C", {0, 0, 0}}, {"N", {1, 0, 0}}, {"O", {2, 0, 0}}});
    ElemXYZ b = mk_elem_xyz({{"C", {3, 0, 0}}, {"N", {4, 0, 0}}, {"O", {5, 0, 0}}});
    EXPECT_NEAR(dataset::hungarian_rmsd(a, b), 3.0f, 1e-4f);
}

TEST(HungarianRMSD, SymmetricRelabellingIsRescued) {
    // Two equivalent carbons swapped in the docked list — the same pose, so the
    // optimal within-element assignment must recover RMSD 0. Positional pairing
    // would have reported sqrt((25+25)/3) ~ 4.08 here.
    ElemXYZ crystal = mk_elem_xyz({{"C", {0, 0, 0}}, {"C", {5, 0, 0}}, {"O", {0, 3, 0}}});
    ElemXYZ docked  = mk_elem_xyz({{"C", {5, 0, 0}}, {"C", {0, 0, 0}}, {"O", {0, 3, 0}}});
    EXPECT_NEAR(dataset::hungarian_rmsd(crystal, docked), 0.0f, 1e-5f);
}

TEST(HungarianRMSD, CarbonOxygenNeverSwap) {
    // A C/O position swap is NOT a symmetry; each element bucket has one atom,
    // so the pairing is forced and the RMSD stays 5 A.
    ElemXYZ crystal = mk_elem_xyz({{"C", {0, 0, 0}}, {"O", {5, 0, 0}}});
    ElemXYZ docked  = mk_elem_xyz({{"C", {5, 0, 0}}, {"O", {0, 0, 0}}});
    EXPECT_NEAR(dataset::hungarian_rmsd(crystal, docked), 5.0f, 1e-4f);
}

TEST(HungarianRMSD, HalogenNeverPairsWithCarbon) {
    // The C++ analogue of the halogen-typing bug: a chlorine typed correctly as
    // "Cl" stays in its own bucket, so the swap that would zero the RMSD if it
    // were mistyped as carbon is forbidden. hungarian_rmsd respects the element
    // token it is given; DatasetRunner's get_elem_token preserves the full
    // two-letter symbol ("CL" -> "Cl") rather than truncating to one char.
    ElemXYZ crystal = mk_elem_xyz({{"C", {0, 0, 0}}, {"Cl", {5, 0, 0}}});
    ElemXYZ docked  = mk_elem_xyz({{"C", {5, 0, 0}}, {"Cl", {0, 0, 0}}});
    EXPECT_NEAR(dataset::hungarian_rmsd(crystal, docked), 5.0f, 1e-4f);
}

TEST(HungarianRMSD, EmptyIsSentinel) {
    ElemXYZ empty;
    ElemXYZ m = mk_elem_xyz({{"C", {0, 0, 0}}});
    EXPECT_EQ(dataset::hungarian_rmsd(empty, m), -1.0f);
}

// =============================================================================
// compute_pose_ligand_rmsd reason codes (bug 2026-08-22).
// A bare rmsd_to_crystal == -1 used to be ambiguous between a per-pose failure
// and a wholesale crystal-reference-resolution failure. Campaign arms 8/9/10
// wrote valid pose libraries with all-RMSD=-1 and 0% success summaries because
// the empty-reference path returned {-1,-1} silently. These tests pin the
// machine-readable reason contract on the exact production function.
// =============================================================================

namespace {

// Minimal pose PDB: three heavy atoms (C, C, N) with CONECT selecting all of
// them. Element token is the trailing column per PDB 3.3.
std::string write_pose_pdb(const fs::path& dir, const std::string& name,
                           int serials) {
    const auto p = dir / name;
    std::ofstream ofs(p);
    EXPECT_TRUE(ofs.is_open());  // EXPECT (not ASSERT): void return is illegal here
    ofs << "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n";
    if (serials >= 2)
        ofs << "HETATM    2  C2  LIG A   1       1.500   0.000   0.000  1.00  0.00           C\n";
    if (serials >= 3)
        ofs << "HETATM    3  N1  LIG A   1       3.000   0.000   0.000  1.00  0.00           N\n";
    ofs << "CONECT    1    2\n";
    if (serials >= 2) ofs << "CONECT    2    1   3\n";
    if (serials >= 3) ofs << "CONECT    3    2\n";
    ofs << "END\n";
    return p.string();
}

} // namespace

TEST(ComputePoseLigandRmsd, EmptyCrystalReferenceIsLabelledRefEmpty) {
    // Short-circuits before any file I/O: the pose path need not exist. This is
    // the previously-silent wholesale-failure path (arms 8/9/10 signature:
    // every RMSD column -1 across every target while pose files were valid).
    const auto out = dataset::compute_pose_ligand_rmsd(
        "/nonexistent/pose.pdb", {}, {}, "TSTD", /*warn=*/false);
    EXPECT_EQ(out.serial, -1.0f);
    EXPECT_EQ(out.hungarian, -1.0f);
    EXPECT_EQ(out.fail_reason, "ref_empty");
}

TEST(ComputePoseLigandRmsd, PoseWithoutSelectableLigandIsPoseBlockEmpty) {
    const auto tmp = fs::temp_directory_path() /
                     ("flexaidds_rmsdreason_" +
                      std::to_string(
                          std::chrono::steady_clock::now().time_since_epoch().count()) +
                      "_a");
    fs::create_directories(tmp);
    const auto pdb = tmp / "nolig.pdb";
    {
        // Receptor-like ATOM records only: no CONECT, no HETATM fallback hit.
        std::ofstream ofs(pdb);
        ofs << "ATOM      1  CA  ALA A   7       1.000   2.000   3.000  1.00  0.00           C\n";
        ofs << "END\n";
    }
    std::vector<std::array<float,3>> xyz{{0.f,0.f,0.f}};
    std::vector<std::string> elem{"C"};
    const auto out = dataset::compute_pose_ligand_rmsd(
        pdb.string(), xyz, elem, "TSTD", /*warn=*/false);
    EXPECT_EQ(out.serial, -1.0f);
    EXPECT_EQ(out.fail_reason, "pose_block_empty");
    fs::remove_all(tmp);
}

TEST(ComputePoseLigandRmsd, CountMismatchIsFailClosedWithReason) {
    const auto tmp = fs::temp_directory_path() /
                     ("flexaidds_rmsdreason_" +
                      std::to_string(
                          std::chrono::steady_clock::now().time_since_epoch().count()) +
                      "_b");
    fs::create_directories(tmp);
    // Pose carries only two CONECT-selected heavy atoms vs a 3-atom crystal ref.
    const std::string pose = write_pose_pdb(tmp, "two_atoms.pdb", 2);
    std::vector<std::array<float,3>> xyz{
        {0.f,0.f,0.f}, {1.5f,0.f,0.f}, {3.f,0.f,0.f}};
    std::vector<std::string> elem{"C", "C", "N"};
    const auto out = dataset::compute_pose_ligand_rmsd(
        pose, xyz, elem, "TSTD", /*warn=*/false);
    EXPECT_EQ(out.serial, -1.0f);
    EXPECT_EQ(out.hungarian, -1.0f);
    EXPECT_EQ(out.fail_reason, "count_mismatch");
    fs::remove_all(tmp);
}

TEST(ComputePoseLigandRmsd, HappyPathReasonIsNone) {
    const auto tmp = fs::temp_directory_path() /
                     ("flexaidds_rmsdreason_" +
                      std::to_string(
                          std::chrono::steady_clock::now().time_since_epoch().count()) +
                      "_c");
    fs::create_directories(tmp);
    const std::string pose = write_pose_pdb(tmp, "ok.pdb", 3);
    std::vector<std::array<float,3>> xyz{
        {0.f,0.f,0.f}, {1.5f,0.f,0.f}, {3.f,0.f,0.f}};
    std::vector<std::string> elem{"C", "C", "N"};
    const auto out = dataset::compute_pose_ligand_rmsd(
        pose, xyz, elem, "TSTD", /*warn=*/false);
    EXPECT_NEAR(out.serial, 0.0f, 1e-5f);
    EXPECT_NEAR(out.hungarian, 0.0f, 1e-5f);
    EXPECT_EQ(out.fail_reason, "none");
    fs::remove_all(tmp);
}

// =============================================================================
// Zero-success plausibility gate (bug 2026-08-22: arms 8/9/10 wrote 0%
// summaries over valid pose libraries). Pins the pure predicate.
// =============================================================================

TEST(ZeroSuccessGate, Arms8910SignatureIsSuspect) {
    dataset::ZeroSuccessGateInput in;
    in.total_systems = 85;
    in.successful_rmsd = 0;
    in.rows_with_any_poses = 85;      // every target produced modes
    in.rmsd_negative_rows = 85;       // every RMSD is -1
    in.rmsd_negative_wholesale = 85;  // ...all wholesale reasons (ref_empty)
    EXPECT_TRUE(dataset::zero_success_is_suspect(in));
}

TEST(ZeroSuccessGate, GenuineAllFailIsNotSuspect) {
    // True all-fail: docking ran, RMSDs are VALID but above threshold — no
    // negative rows at all, so there is nothing measurement-side to blame.
    dataset::ZeroSuccessGateInput in;
    in.total_systems = 85;
    in.successful_rmsd = 0;
    in.rows_with_any_poses = 85;
    in.rmsd_negative_rows = 0;
    in.rmsd_negative_wholesale = 0;
    EXPECT_FALSE(dataset::zero_success_is_suspect(in));
}

TEST(ZeroSuccessGate, NoPosesProducedIsNotSuspect) {
    // If the GA produced no modes the run failed operationally, not at the
    // reference layer; the summary is honest even though it is 0%.
    dataset::ZeroSuccessGateInput in;
    in.total_systems = 85;
    in.successful_rmsd = 0;
    in.rows_with_any_poses = 10;     // arm10 void signature (~100 poses total)
    in.rmsd_negative_rows = 85;
    in.rmsd_negative_wholesale = 85;
    EXPECT_FALSE(dataset::zero_success_is_suspect(in));
}

TEST(ZeroSuccessGate, MixedReasonsAndSmallRunsNotSuspect) {
    dataset::ZeroSuccessGateInput in;
    in.total_systems = 85;
    in.successful_rmsd = 0;
    in.rows_with_any_poses = 85;
    in.rmsd_negative_rows = 8;
    in.rmsd_negative_wholesale = 3;  // minority wholesale → not systematic
    EXPECT_FALSE(dataset::zero_success_is_suspect(in));

    dataset::ZeroSuccessGateInput small = in;
    small.total_systems = 4;         // below minimum meaningful N
    small.rows_with_any_poses = 4;
    small.rmsd_negative_rows = 4;
    small.rmsd_negative_wholesale = 4;
    EXPECT_FALSE(dataset::zero_success_is_suspect(small));

    dataset::ZeroSuccessGateInput nonzero = in;  // any success ⇒ gate silent
    nonzero.successful_rmsd = 1;
    EXPECT_FALSE(dataset::zero_success_is_suspect(nonzero));
}

// =============================================================================
// RMSD cross-check: engine calc_Hungarian_RMSD (groups by FlexAID/SYBYL atom
// TYPE; writes the pose PDB REMARK) vs dataset::hungarian_rmsd (groups by ELEMENT
// symbol; writes result.csv). The two are separate implementations of the same
// algorithm over DIFFERENT equivalence classes, so a pose's REMARK RMSD and its
// result.csv RMSD can legitimately differ. These pin exactly WHEN:
//   1. one type per element      -> the partitions coincide, they MUST agree
//   2. split type within element -> element relaxes type,  dataset <= engine
//   3. one type spans elements   -> element refines type,  engine  <= dataset
// Cases 2/3 show the partitions CROSS: neither dominates unconditionally. A
// naive "assert they are equal" guard would fail on correct code (Honey/Bumble).
// =============================================================================
namespace {
using crosscheck::AtomSpec;
std::vector<std::pair<std::string, std::array<float, 3>>> cc_ref(
    const std::vector<AtomSpec>& v) {
    std::vector<std::pair<std::string, std::array<float, 3>>> o;
    for (const auto& s : v) o.push_back({s.element, s.coor_ref});
    return o;
}
std::vector<std::pair<std::string, std::array<float, 3>>> cc_pose(
    const std::vector<AtomSpec>& v) {
    std::vector<std::pair<std::string, std::array<float, 3>>> o;
    for (const auto& s : v) o.push_back({s.element, s.coor});
    return o;
}
constexpr int DUMMY_TYPE = 39;  // read_lig.cpp: FA->ntypes-1, one row spanning all elements
}  // namespace

TEST(RmsdCrossCheck, AlignedTyping_SolversAgreeOnASharedAssignment) {
    // Two carbons: ONE element and ONE type, so a single bucket of two under BOTH
    // partitions -- and a real assignment to search, unlike three distinct atoms
    // where the identity is the only option and nothing is tested (Bumble, #371).
    // They are swapped vs their refs, so the optimal assignment is the non-identity
    // swap (RMSD 0); the identity would give sqrt(200/2) = 10. If the two Munkres
    // implementations disagreed on the assignment, this is where it would show.
    std::vector<AtomSpec> a = {
        {4, "C", {10, 0, 0}, {0, 0, 0}},
        {4, "C", {0, 0, 0}, {10, 0, 0}},
    };
    const float eng = crosscheck::engine_hungarian_rmsd(a);
    const float dat = dataset::hungarian_rmsd(cc_ref(a), cc_pose(a));
    EXPECT_NEAR(eng, dat, 1e-4f);   // same bucket both sides -> must agree
    EXPECT_NEAR(dat, 0.0f, 1e-3f);  // both solvers must find the swap; identity would be 10
}

TEST(RmsdCrossCheck, SplitTypeWithinElement_DatasetRelaxesEngine) {
    // Two carbons at swapped positions vs their refs, but DIFFERENT force-field
    // types. Element-blocking allows the swap (RMSD 0); type-blocking forbids it.
    std::vector<AtomSpec> a = {
        {1, "C", {10, 0, 0}, {0, 0, 0}},  // C.ar
        {2, "C", {0, 0, 0}, {10, 0, 0}},  // C.3
    };
    const float eng = crosscheck::engine_hungarian_rmsd(a);
    const float dat = dataset::hungarian_rmsd(cc_ref(a), cc_pose(a));
    EXPECT_NEAR(eng, 10.0f, 1e-3f);
    EXPECT_NEAR(dat, 0.0f, 1e-3f);
    EXPECT_LE(dat, eng + 1e-4f);  // property 2 holds under the no-shared-type precondition
}

TEST(RmsdCrossCheck, OneTypeSpansElements_InvertsTheInequality) {
    // The DUMMY / aliasing case: N and O share one type, so the ENGINE permits a
    // cross-element swap that element-blocking forbids -> engine < dataset. Pins
    // that dataset <= engine is NOT unconditional; the partitions cross.
    std::vector<AtomSpec> a = {
        {DUMMY_TYPE, "N", {10, 0, 0}, {0, 0, 0}},
        {DUMMY_TYPE, "O", {0, 0, 0}, {10, 0, 0}},
    };
    const float eng = crosscheck::engine_hungarian_rmsd(a);
    const float dat = dataset::hungarian_rmsd(cc_ref(a), cc_pose(a));
    EXPECT_NEAR(eng, 0.0f, 1e-3f);
    EXPECT_NEAR(dat, 10.0f, 1e-3f);
    EXPECT_LT(eng, dat);  // inversion: a shared type flatters the engine, not the dataset metric
}

// METHODOLOGY.md §0 claim cutoff: rank-0 in-place RMSD <= 2.0 Å.
// Methods 4 (engine Hungarian / REMARK) and 5 (DatasetRunner Hungarian / CSV)
// must agree on success/failure for an asymmetric translation (one type per
// element, so the partitions coincide). Superposition is not applied here.
namespace {
constexpr float kClaimRmsdA = 2.0f;
bool claim_success(float rmsd) { return rmsd <= kClaimRmsdA; }

std::vector<AtomSpec> translated_asymmetric(float dx) {
    return {
        {4, "C", {dx, 0, 0}, {0, 0, 0}},
        {7, "N", {1.0f + dx, 0, 0}, {1, 0, 0}},
        {8, "O", {dx, 1.0f, 0}, {0, 1, 0}},
    };
}
}  // namespace

TEST(RmsdClaimCutoff, Rank0InPlaceHitAt1p5A) {
    const auto a = translated_asymmetric(1.5f);
    const float eng = crosscheck::engine_hungarian_rmsd(a);
    const float dat = dataset::hungarian_rmsd(cc_ref(a), cc_pose(a));
    EXPECT_NEAR(eng, dat, 1e-4f);
    EXPECT_NEAR(eng, 1.5f, 1e-3f);
    EXPECT_TRUE(claim_success(eng));
    EXPECT_TRUE(claim_success(dat));
}

TEST(RmsdClaimCutoff, Rank0InPlaceInclusiveTwoAngstrom) {
    const auto a = translated_asymmetric(2.0f);
    const float eng = crosscheck::engine_hungarian_rmsd(a);
    const float dat = dataset::hungarian_rmsd(cc_ref(a), cc_pose(a));
    EXPECT_NEAR(eng, 2.0f, 1e-3f);
    EXPECT_TRUE(claim_success(eng));
    EXPECT_TRUE(claim_success(dat));
}

TEST(RmsdClaimCutoff, Rank0InPlaceMissAt2p5A) {
    const auto a = translated_asymmetric(2.5f);
    const float eng = crosscheck::engine_hungarian_rmsd(a);
    const float dat = dataset::hungarian_rmsd(cc_ref(a), cc_pose(a));
    EXPECT_NEAR(eng, dat, 1e-4f);
    EXPECT_NEAR(eng, 2.5f, 1e-3f);
    EXPECT_FALSE(claim_success(eng));
    EXPECT_FALSE(claim_success(dat));
}

// =============================================================================
// Provenance JSON writer tests (P1 leaf — DatasetRunnerProvenance)
// No network, no docking; temp-dir only.
// =============================================================================

TEST(ProvenanceJson, EscapeQuotesAndBackslash) {
    EXPECT_EQ(provenance_json_escape("a\"b\\c"), "a\\\"b\\\\c");
    EXPECT_EQ(provenance_json_escape("line\nbreak"), "line\\nbreak");
    EXPECT_EQ(provenance_json_escape("plain"), "plain");
}

TEST(ProvenanceJson, FormatContainsRequiredKeys) {
    RunProvenanceFields p;
    p.dataset = "Astex Diverse";
    p.matrix_path = "/tmp/MC_st0r5.2_6.dat";
    p.matrix_md5 = "deadbeef";
    p.matrix_sha256 = "cafebabe";
    p.binary_path = "/opt/FlexAID";
    p.binary_sha256 = "012345";
    p.git_commit = "abc123";
    p.eigen_version = "5.0.1";
    p.oracle_site_dir = "/sites";
    p.oracle_site_dir_set = true;

    const std::string j = format_run_provenance_json(p);
    for (const char* key : {
             "\"dataset\"", "\"matrix_path\"", "\"matrix_md5\"", "\"matrix_sha256\"",
             "\"binary_path\"", "\"binary_sha256\"", "\"git_commit\"",
             "\"eigen_version\"",
             "\"oracle_site_dir\"", "\"oracle_site_dir_set\""}) {
        EXPECT_NE(j.find(key), std::string::npos) << "missing key " << key;
    }
    EXPECT_NE(j.find("\"eigen_version\": \"5.0.1\""), std::string::npos);
    EXPECT_NE(j.find("\"Astex Diverse\""), std::string::npos);
    EXPECT_NE(j.find("\"oracle_site_dir_set\": true"), std::string::npos);
    // Trailing newline, no trailing comma after last field
    EXPECT_NE(j.find("true\n}\n"), std::string::npos);
}

TEST(ProvenanceJson, FormatOracleUnset) {
    RunProvenanceFields p;
    p.dataset = "test";
    p.oracle_site_dir_set = false;
    const std::string j = format_run_provenance_json(p);
    EXPECT_NE(j.find("\"oracle_site_dir\": \"\""), std::string::npos);
    EXPECT_NE(j.find("\"oracle_site_dir_set\": false"), std::string::npos);
}

TEST(ProvenanceJson, WriteToTempDir) {
    const auto tmp = fs::temp_directory_path() /
                     ("flexaidds_prov_test_" +
                      std::to_string(
                          std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(tmp);

    RunProvenanceFields p;
    p.dataset = "unit-test-set";
    p.matrix_path = (tmp / "MC_st0r5.2_6.dat").string();
    p.matrix_md5 = "md5hash";
    p.matrix_sha256 = "sha256hash";
    p.binary_path = (tmp / "FlexAID").string();
    p.binary_sha256 = "binhash";
    p.git_commit = "deadbeef";
    p.eigen_version = "5.0.1";
    p.oracle_site_dir = "";
    p.oracle_site_dir_set = false;

    ASSERT_TRUE(write_run_provenance_json(tmp.string(), p, /*log=*/false));

    const fs::path prov = tmp / "provenance.json";
    ASSERT_TRUE(fs::exists(prov));
    std::ifstream in(prov);
    std::stringstream buf;
    buf << in.rdbuf();
    const std::string body = buf.str();
    EXPECT_EQ(body, format_run_provenance_json(p));
    EXPECT_NE(body.find("\"dataset\": \"unit-test-set\""), std::string::npos);
    EXPECT_NE(body.find("\"matrix_md5\": \"md5hash\""), std::string::npos);
    EXPECT_NE(body.find("\"binary_sha256\": \"binhash\""), std::string::npos);
    EXPECT_NE(body.find("\"git_commit\": \"deadbeef\""), std::string::npos);
    EXPECT_NE(body.find("\"eigen_version\": \"5.0.1\""), std::string::npos);
    EXPECT_NE(body.find("\"oracle_site_dir_set\": false"), std::string::npos);

    fs::remove_all(tmp);
}

TEST(ProvenanceJson, ResolveMatrixPrefersDataDir) {
    const auto tmp = fs::temp_directory_path() /
                     ("flexaidds_matrix_test_" +
                      std::to_string(
                          std::chrono::steady_clock::now().time_since_epoch().count()));
    const fs::path data_dir = tmp / "data";
    const fs::path bin_dir = tmp / "bin";
    const fs::path wrk = tmp / "WRK";
    fs::create_directories(data_dir);
    fs::create_directories(bin_dir);
    fs::create_directories(wrk);

    {
        std::ofstream(data_dir / "MC_st0r5.2_6.dat") << "data\n";
        std::ofstream(bin_dir / "MC_st0r5.2_6.dat") << "staged\n";
        std::ofstream(wrk / "MC_st0r5.2_6.dat") << "wrk\n";
        std::ofstream(bin_dir / "FlexAID") << "bin\n";
    }

    const std::string bin = (bin_dir / "FlexAID").string();
    const std::string resolved =
        resolve_scoring_matrix_path(data_dir.string(), bin);
    EXPECT_EQ(resolved, (data_dir / "MC_st0r5.2_6.dat").string());

    // Without data_dir, prefer binary-adjacent staged matrix over WRK.
    const std::string staged_only = resolve_scoring_matrix_path("", bin);
    EXPECT_EQ(staged_only, (bin_dir / "MC_st0r5.2_6.dat").string());

    fs::remove(bin_dir / "MC_st0r5.2_6.dat");
    const std::string wrk_fallback = resolve_scoring_matrix_path("", bin);
    // path is bin_dir + "/../WRK/MC_st0r5.2_6.dat" (not necessarily lexically unique)
    EXPECT_TRUE(fs::exists(wrk_fallback));
    EXPECT_NE(wrk_fallback.find("WRK/MC_st0r5.2_6.dat"), std::string::npos);

    fs::remove_all(tmp);
}

TEST(ProvenanceJson, FileHashesEmptyWhenMissing) {
    EXPECT_EQ(provenance_file_md5(""), "");
    EXPECT_EQ(provenance_file_sha256(""), "");
    EXPECT_EQ(provenance_file_md5("/no/such/file/for/provenance_test"), "");
    EXPECT_EQ(provenance_file_sha256("/no/such/file/for/provenance_test"), "");
}

TEST(ProvenanceJson, FileHashesMatchOnTempFile) {
    const auto tmp = fs::temp_directory_path() /
                     ("flexaidds_hash_test_" +
                      std::to_string(
                          std::chrono::steady_clock::now().time_since_epoch().count()));
    {
        std::ofstream out(tmp);
        out << "hello provenance\n";
    }
    const std::string md5 = provenance_file_md5(tmp.string());
    const std::string sha = provenance_file_sha256(tmp.string());
    EXPECT_FALSE(md5.empty());
    EXPECT_FALSE(sha.empty());
    // Hex digests only
    for (char c : md5) {
        EXPECT_TRUE(std::isxdigit(static_cast<unsigned char>(c))) << md5;
    }
    for (char c : sha) {
        EXPECT_TRUE(std::isxdigit(static_cast<unsigned char>(c))) << sha;
    }
    EXPECT_EQ(sha.size(), 64u);
    fs::remove(tmp);
}

// =============================================================================
// BenchmarkSet enum parsing tests
// =============================================================================

TEST(BenchmarkSetParsing, ValidNames) {
    EXPECT_EQ(parse_benchmark_set("astex"), BenchmarkSet::ASTEX_DIVERSE);
    EXPECT_EQ(parse_benchmark_set("ASTEX"), BenchmarkSet::ASTEX_DIVERSE);
    EXPECT_EQ(parse_benchmark_set("astex_diverse"), BenchmarkSet::ASTEX_DIVERSE);
    EXPECT_EQ(parse_benchmark_set("astex_nonnative"), BenchmarkSet::ASTEX_NON_NATIVE);
    EXPECT_EQ(parse_benchmark_set("hap2"), BenchmarkSet::HAP2);
    EXPECT_EQ(parse_benchmark_set("casf2016"), BenchmarkSet::CASF_2016);
    EXPECT_EQ(parse_benchmark_set("posebusters"), BenchmarkSet::POSEBUSTERS);
    EXPECT_EQ(parse_benchmark_set("dude"), BenchmarkSet::DUD_E);
    EXPECT_EQ(parse_benchmark_set("bindingdb_itc"), BenchmarkSet::BINDINGDB_ITC);
    EXPECT_EQ(parse_benchmark_set("sampl6"), BenchmarkSet::SAMPL6_HG);
    EXPECT_EQ(parse_benchmark_set("sampl7"), BenchmarkSet::SAMPL7_HG);
    EXPECT_EQ(parse_benchmark_set("pdbbind"), BenchmarkSet::PDBBIND_REFINED);
}

TEST(BenchmarkSetParsing, InvalidNames) {
    EXPECT_FALSE(parse_benchmark_set("invalid").has_value());
    EXPECT_FALSE(parse_benchmark_set("").has_value());
    EXPECT_FALSE(parse_benchmark_set("xyz123").has_value());
}

TEST(BenchmarkSetParsing, BenchmarkSetName) {
    EXPECT_EQ(benchmark_set_name(BenchmarkSet::ASTEX_DIVERSE), "Astex Diverse");
    EXPECT_EQ(benchmark_set_name(BenchmarkSet::CASF_2016), "CASF-2016");
    EXPECT_EQ(benchmark_set_name(BenchmarkSet::DUD_E), "DUD-E");
    EXPECT_EQ(benchmark_set_name(BenchmarkSet::SAMPL6_HG), "SAMPL6 Host-Guest");
}

// =============================================================================
// DatasetEntry tests
// =============================================================================

TEST(DatasetEntry, HasAffinityFlags) {
    DatasetEntry entry;
    entry.experimental_affinity = -1.0f;
    EXPECT_FALSE(entry.has_affinity());

    entry.experimental_affinity = 6.5f;
    EXPECT_TRUE(entry.has_affinity());
}

TEST(DatasetEntry, HasEnthalpyFlags) {
    DatasetEntry entry;
    EXPECT_FALSE(entry.has_enthalpy());

    entry.experimental_dH = -7.5f;
    EXPECT_TRUE(entry.has_enthalpy());
}

TEST(DatasetEntry, HasEntropyFlags) {
    DatasetEntry entry;
    EXPECT_FALSE(entry.has_entropy());

    entry.experimental_TdS = -2.3f;
    EXPECT_TRUE(entry.has_entropy());
}

// =============================================================================
// PDB HETATM parsing tests (with inline test data)
// =============================================================================

TEST(PDBParsing, ParseHETATMRecords) {
    // Create a minimal PDB file for testing
    std::string test_dir = "/tmp/flexaidds_test_pdb";
    fs::create_directories(test_dir);
    std::string pdb_path = test_dir + "/test.pdb";

    {
        std::ofstream ofs(pdb_path);
        ofs << "HEADER    TEST PROTEIN\n";
        ofs << "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00 10.00           N\n";
        ofs << "ATOM      2  CA  ALA A   1       2.000   3.000   4.000  1.00 10.00           C\n";
        ofs << "HETATM    3  C1  LIG B   1       5.000   6.000   7.000  1.00 20.00           C\n";
        ofs << "HETATM    4  N1  LIG B   1       6.000   7.000   8.000  1.00 20.00           N\n";
        ofs << "HETATM    5  O1  LIG B   1       7.000   8.000   9.000  1.00 20.00           O\n";
        ofs << "HETATM    6  C2  LIG B   1       8.000   9.000  10.000  1.00 20.00           C\n";
        ofs << "HETATM    7  O   HOH C   1      10.000  10.000  10.000  1.00  5.00           O\n";
        ofs << "END\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    auto atoms = runner.parse_pdb_hetatm(pdb_path);

    // Should have 5 HETATM records (4 ligand + 1 water)
    EXPECT_EQ(atoms.size(), 5u);

    // Check first ligand atom
    EXPECT_EQ(atoms[0].resName, "LIG");
    EXPECT_NEAR(atoms[0].x, 5.0f, 0.01f);
    EXPECT_NEAR(atoms[0].y, 6.0f, 0.01f);
    EXPECT_NEAR(atoms[0].z, 7.0f, 0.01f);
    EXPECT_EQ(atoms[0].element, "C");

    // Check water atom
    EXPECT_EQ(atoms[4].resName, "HOH");

    // Cleanup
    fs::remove_all(test_dir);
}

TEST(PDBParsing, ExtractLigandFromPDB) {
    std::string test_dir = "/tmp/flexaidds_test_extract";
    fs::create_directories(test_dir);
    std::string pdb_path = test_dir + "/test.pdb";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(pdb_path);
        ofs << "HEADER    TEST\n";
        ofs << "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00 10.00           N\n";
        ofs << "ATOM      2  CA  ALA A   1       2.000   3.000   4.000  1.00 10.00           C\n";
        // Ligand with 5 atoms
        ofs << "HETATM    3  C1  LIG B   1       5.000   6.000   7.000  1.00 20.00           C\n";
        ofs << "HETATM    4  N1  LIG B   1       6.000   7.000   8.000  1.00 20.00           N\n";
        ofs << "HETATM    5  O1  LIG B   1       7.000   8.000   9.000  1.00 20.00           O\n";
        ofs << "HETATM    6  C2  LIG B   1       8.000   9.000  10.000  1.00 20.00           C\n";
        ofs << "HETATM    7  N2  LIG B   1       9.000  10.000  11.000  1.00 20.00           N\n";
        // Water
        ofs << "HETATM    8  O   HOH C   1      20.000  20.000  20.000  1.00  5.00           O\n";
        // Ion
        ofs << "HETATM    9 ZN   ZN  D   1      25.000  25.000  25.000  1.00  5.00          ZN\n";
        ofs << "END\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    bool extracted = runner.extract_ligand(pdb_path, sdf_path);
    EXPECT_TRUE(extracted);
    EXPECT_TRUE(fs::exists(sdf_path));
    EXPECT_GT(fs::file_size(sdf_path), 0u);

    // Read SDF and verify header
    std::ifstream ifs(sdf_path);
    std::string line;
    std::getline(ifs, line); // molecule name
    EXPECT_EQ(line, "LIG");  // should be the ligand residue name

    // Cleanup
    fs::remove_all(test_dir);
}

// 1TW6 regression: the cognate ligand is the Smac AVPI tetrapeptide stored as
// ATOM records in a short chain; the only HETATM are blacklisted buffers/ions
// (BTB, EDO, ZN, LI).  HETATM-only extraction reports "only blacklisted
// cofactors" and skips the entry.  The peptide fallback must rescue it by
// harvesting the short standard-amino-acid chain and writing a multi-atom SDF.
TEST(PDBParsing, ExtractPeptideLigandFallback) {
    std::string test_dir = "/tmp/flexaidds_test_peptide";
    fs::create_directories(test_dir);
    std::string pdb_path = test_dir + "/test.pdb";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(pdb_path);
        ofs << "HEADER    TEST PEPTIDE LIGAND\n";
        // Receptor chain A: 60 standard residues so a clear receptor exists
        // (kMinRecRes = 50).  Coordinates are far from the peptide so they never
        // bridge into the ligand component.
        int serial = 1;
        for (int r = 1; r <= 60; ++r) {
            float bx = 200.0f + static_cast<float>(r);
            char buf[128];
            std::snprintf(buf, sizeof(buf),
                "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 10.00           C\n",
                serial++, r, bx, 0.0f, 0.0f);
            ofs << buf;
        }
        // Ligand chain C: AVPI tetrapeptide (real 1TW6 chain C coordinates).
        const char* avpi =
            "ATOM   1495  N   ALA C   1      86.680  60.766  15.403  1.00  5.51           N\n"
            "ATOM   1496  CA  ALA C   1      85.268  60.974  15.829  1.00  8.36           C\n"
            "ATOM   1497  C   ALA C   1      84.459  61.499  14.652  1.00  9.27           C\n"
            "ATOM   1498  O   ALA C   1      85.021  61.916  13.640  1.00  8.72           O\n"
            "ATOM   1499  CB  ALA C   1      85.198  61.933  17.006  1.00 10.14           C\n"
            "ATOM   1500  N   VAL C   2      83.140  61.448  14.785  1.00 10.44           N\n"
            "ATOM   1501  CA  VAL C   2      82.223  61.934  13.754  1.00  9.18           C\n"
            "ATOM   1502  C   VAL C   2      81.061  62.685  14.398  1.00  9.13           C\n"
            "ATOM   1503  O   VAL C   2      80.740  62.439  15.558  1.00  8.39           O\n"
            "ATOM   1504  CB  VAL C   2      81.663  60.772  12.895  1.00  9.29           C\n"
            "ATOM   1505  CG1 VAL C   2      82.786  60.057  12.156  1.00 10.46           C\n"
            "ATOM   1506  CG2 VAL C   2      80.853  59.787  13.748  1.00 10.38           C\n"
            "ATOM   1507  N   PRO C   3      80.418  63.597  13.669  1.00  8.40           N\n"
            "ATOM   1508  CA  PRO C   3      79.250  64.295  14.224  1.00  9.15           C\n"
            "ATOM   1509  C   PRO C   3      78.101  63.346  14.595  1.00  9.70           C\n"
            "ATOM   1510  O   PRO C   3      77.916  62.319  13.946  1.00  8.21           O\n"
            "ATOM   1511  CB  PRO C   3      78.840  65.251  13.101  1.00 10.26           C\n"
            "ATOM   1512  CG  PRO C   3      80.065  65.406  12.271  1.00 11.14           C\n"
            "ATOM   1513  CD  PRO C   3      80.741  64.070  12.312  1.00 11.16           C\n"
            "ATOM   1514  N   ILE C   4      77.342  63.698  15.628  1.00 10.20           N\n"
            "ATOM   1515  CA  ILE C   4      76.248  62.854  16.112  1.00 11.44           C\n"
            "ATOM   1516  C   ILE C   4      75.122  62.775  15.082  1.00 10.89           C\n"
            "ATOM   1517  O   ILE C   4      74.908  63.716  14.327  1.00  9.55           O\n"
            "ATOM   1518  CB  ILE C   4      75.716  63.384  17.468  1.00 10.54           C\n"
            "ATOM   1519  CG1 ILE C   4      76.766  63.159  18.562  1.00  9.08           C\n"
            "ATOM   1520  CG2 ILE C   4      74.383  62.711  17.841  1.00 11.57           C\n"
            "ATOM   1521  CD1 ILE C   4      76.443  63.841  19.889  1.00  9.00           C\n";
        ofs << avpi;
        // Hard-excluded HETATM only: buffer + metal ions (not soft cofactors
        // BTN/BTB — those are legitimate cognate ligands when sole organics).
        ofs << "HETATM 1566  C1  MES B 331      69.509  48.419  59.696  1.00 33.71           C\n";
        ofs << "HETATM 9001 ZN    ZN B 401      70.000  50.000  60.000  1.00  5.00          ZN\n";
        ofs << "HETATM 9002  O   HOH B 500      30.000  30.000  30.000  1.00  5.00           O\n";
        ofs << "END\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    bool extracted = runner.extract_ligand(pdb_path, sdf_path);
    EXPECT_TRUE(extracted);
    ASSERT_TRUE(fs::exists(sdf_path));
    EXPECT_GT(fs::file_size(sdf_path), 0u);

    // Title is the N-terminal residue name; counts line must report all 27
    // heavy atoms of the AVPI tetrapeptide.
    std::ifstream ifs(sdf_path);
    std::string l0, l1, l2, counts;
    std::getline(ifs, l0);      // title (N-term residue, e.g. ALA)
    std::getline(ifs, l1);
    std::getline(ifs, l2);
    std::getline(ifs, counts);  // V2000 counts line
    int natoms = std::stoi(counts.substr(0, 3));
    int nbonds = std::stoi(counts.substr(3, 3));
    EXPECT_EQ(natoms, 27);          // AVPI heavy-atom count
    EXPECT_GE(nbonds, 26);          // connected peptide (tree has natoms-1 bonds; PRO ring adds one)
    ASSERT_GE(counts.size(), 39u);
    EXPECT_EQ(counts.substr(34, 5), "V2000");

    // Receptor cleanup must remove the peptide chain from the apo receptor too.
    std::string apo_path = test_dir + "/apo.pdb";
    std::string cleaned = runner.write_receptor_without_ligand(pdb_path, sdf_path, apo_path);
    EXPECT_EQ(cleaned, apo_path);

    std::ifstream apo(apo_path);
    ASSERT_TRUE(apo.good());
    std::string rec_line;
    bool has_chain_a = false;
    bool has_chain_c = false;
    while (std::getline(apo, rec_line)) {
        if (rec_line.size() < 22) continue;
        if (rec_line.compare(0, 6, "ATOM  ") != 0 &&
            rec_line.compare(0, 6, "HETATM") != 0) {
            continue;
        }
        if (rec_line[21] == 'A') has_chain_a = true;
        if (rec_line[21] == 'C') has_chain_c = true;
    }
    EXPECT_TRUE(has_chain_a);
    EXPECT_FALSE(has_chain_c);

    fs::remove_all(test_dir);
}

TEST(PDBParsing, ExtractLigandFromMMCIFWithChemCompBonds) {
    std::string test_dir = "/tmp/flexaidds_test_extract_mmcif";
    fs::create_directories(test_dir);
    std::string cif_path = test_dir + "/test.cif";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(cif_path);
        ofs << "data_test\n";
        ofs << "#\n";
        ofs << "loop_\n";
        ofs << "_atom_site.group_PDB\n";
        ofs << "_atom_site.id\n";
        ofs << "_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n";
        ofs << "_atom_site.label_alt_id\n";
        ofs << "_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n";
        ofs << "_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n";
        ofs << "_atom_site.Cartn_y\n";
        ofs << "_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n";
        ofs << "_atom_site.B_iso_or_equiv\n";
        ofs << "HETATM 1 C C1 . LIG A 1 0.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 2 C C2 . LIG A 1 5.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 3 C C3 . LIG A 1 10.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 4 C C4 . LIG A 1 15.000 0.000 0.000 1.00 10.00\n";
        ofs << "#\n";
        ofs << "loop_\n";
        ofs << "_chem_comp_bond.comp_id\n";
        ofs << "_chem_comp_bond.atom_id_1\n";
        ofs << "_chem_comp_bond.atom_id_2\n";
        ofs << "_chem_comp_bond.value_order\n";
        ofs << "_chem_comp_bond.pdbx_aromatic_flag\n";
        ofs << "LIG C1 C2 SING N\n";
        ofs << "LIG C2 C3 DOUB N\n";
        ofs << "LIG C3 C4 SING N\n";
        ofs << "#\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    bool extracted = runner.extract_ligand(cif_path, sdf_path);
    EXPECT_TRUE(extracted);
    EXPECT_TRUE(fs::exists(sdf_path));
    EXPECT_GT(fs::file_size(sdf_path), 0u);

    std::ifstream ifs(sdf_path);
    ASSERT_TRUE(ifs.good());
    std::string contents((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_NE(contents.find("FLEXAIDDS_LIGAND_EXTRACTOR_V5"), std::string::npos);

    std::istringstream iss(contents);
    std::string line1, line2, line3, counts;
    std::getline(iss, line1);
    std::getline(iss, line2);
    std::getline(iss, line3);
    std::getline(iss, counts);
    EXPECT_EQ(line1, "LIG");

    int atom_count = 0;
    int bond_count = 0;
    std::istringstream counts_stream(counts);
    counts_stream >> atom_count >> bond_count;
    EXPECT_EQ(atom_count, 4);
    EXPECT_EQ(bond_count, 3);

    fs::remove_all(test_dir);
}

// 1TW6 regression, mmCIF path: the peptide fallback must also fire when the
// structure is an mmCIF (the benchmark prefers the companion CIF for ligand
// identity).  Exercises parse_cif_hetatm_local(..., "ATOM").
TEST(PDBParsing, ExtractPeptideLigandFallbackMMCIF) {
    std::string test_dir = "/tmp/flexaidds_test_peptide_cif";
    fs::create_directories(test_dir);
    std::string cif_path = test_dir + "/test.cif";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(cif_path);
        ofs << "data_test\n#\nloop_\n";
        ofs << "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n_atom_site.label_alt_id\n_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n";
        // Receptor chain A: 55 residues (> kMinRecRes) far from the peptide.
        int id = 1;
        for (int r = 1; r <= 55; ++r) {
            char buf[160];
            std::snprintf(buf, sizeof(buf),
                "ATOM %d C CA . ALA A %d %.3f 0.000 0.000 1.00 10.00\n",
                id++, r, 200.0 + r);
            ofs << buf;
        }
        // Ligand chain C: AVPI tetrapeptide (real 1TW6 chain C coordinates).
        struct A { const char* el; const char* nm; const char* res; int seq; double x, y, z; };
        const A avpi[] = {
            {"N","N","ALA",1,86.680,60.766,15.403},{"C","CA","ALA",1,85.268,60.974,15.829},
            {"C","C","ALA",1,84.459,61.499,14.652},{"O","O","ALA",1,85.021,61.916,13.640},
            {"C","CB","ALA",1,85.198,61.933,17.006},{"N","N","VAL",2,83.140,61.448,14.785},
            {"C","CA","VAL",2,82.223,61.934,13.754},{"C","C","VAL",2,81.061,62.685,14.398},
            {"O","O","VAL",2,80.740,62.439,15.558},{"C","CB","VAL",2,81.663,60.772,12.895},
            {"C","CG1","VAL",2,82.786,60.057,12.156},{"C","CG2","VAL",2,80.853,59.787,13.748},
            {"N","N","PRO",3,80.418,63.597,13.669},{"C","CA","PRO",3,79.250,64.295,14.224},
            {"C","C","PRO",3,78.101,63.346,14.595},{"O","O","PRO",3,77.916,62.319,13.946},
            {"C","CB","PRO",3,78.840,65.251,13.101},{"C","CG","PRO",3,80.065,65.406,12.271},
            {"C","CD","PRO",3,80.741,64.070,12.312},{"N","N","ILE",4,77.342,63.698,15.628},
            {"C","CA","ILE",4,76.248,62.854,16.112},{"C","C","ILE",4,75.122,62.775,15.082},
            {"O","O","ILE",4,74.908,63.716,14.327},{"C","CB","ILE",4,75.716,63.384,17.468},
            {"C","CG1","ILE",4,76.766,63.159,18.562},{"C","CG2","ILE",4,74.383,62.711,17.841},
            {"C","CD1","ILE",4,76.443,63.841,19.889},
        };
        for (const auto& a : avpi) {
            char buf[200];
            std::snprintf(buf, sizeof(buf),
                "ATOM %d %s %s . %s C %d %.3f %.3f %.3f 1.00 10.00\n",
                id++, a.el, a.nm, a.res, a.seq, a.x, a.y, a.z);
            ofs << buf;
        }
        // Hard-excluded HETATM only (MES buffer; not soft-cofactor BTB/BTN).
        ofs << "HETATM " << id++ << " C C1 . MES B 331 69.509 48.419 59.696 1.00 33.71\n";
        ofs << "HETATM " << id++ << " ZN ZN . ZN B 401 70.000 50.000 60.000 1.00 5.00\n";
        ofs << "#\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    bool extracted = runner.extract_ligand(cif_path, sdf_path);
    EXPECT_TRUE(extracted);
    ASSERT_TRUE(fs::exists(sdf_path));

    std::ifstream ifs(sdf_path);
    std::string l0, l1, l2, counts;
    std::getline(ifs, l0);
    std::getline(ifs, l1);
    std::getline(ifs, l2);
    std::getline(ifs, counts);
    int natoms = std::stoi(counts.substr(0, 3));
    EXPECT_EQ(natoms, 27);   // AVPI heavy atoms, harvested from the CIF ATOM block

    fs::remove_all(test_dir);
}

// Glycan deprioritisation: when an N-glycan (NAG/BMA…) is co-crystallised with a
// real small-molecule ligand, the linked sugar tree is the LARGEST connected
// component and would be mis-extracted as the docking target (1GPK: 4×NAG vs
// HUP).  extract_ligand() must drop the sugars and select the drug — but only
// when a non-sugar candidate exists (2GBP→BGC keeps the sugar when it is alone).
TEST(PDBParsing, ExtractLigandDeprioritisesGlycanWhenDrugPresent) {
    std::string test_dir = "/tmp/flexaidds_test_glycan_dedup";
    fs::create_directories(test_dir);
    std::string cif_path = test_dir + "/test.cif";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(cif_path);
        ofs << "data_test\n#\nloop_\n";
        ofs << "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n_atom_site.label_alt_id\n_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n";
        // N-glycan tree: 8 NAG/BMA atoms, spatially contiguous (distance-bridged
        // into one large component) — larger than the 4-atom drug.
        ofs << "HETATM 1 C C1 . NAG A 1 0.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 2 C C2 . NAG A 1 1.500 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 3 C C3 . NAG A 1 3.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 4 O O3 . NAG A 1 4.500 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 5 C C1 . NAG A 2 6.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 6 C C2 . NAG A 2 7.500 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 7 C C1 . BMA A 3 9.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 8 O O5 . BMA A 3 10.500 0.000 0.000 1.00 10.00\n";
        // Real drug, far away (separate component), only 4 atoms.
        ofs << "HETATM 9 C C1 . DRG B 1 50.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 10 C C2 . DRG B 1 51.500 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 11 N N1 . DRG B 1 53.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 12 O O1 . DRG B 1 54.500 0.000 0.000 1.00 10.00\n";
        ofs << "#\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    ASSERT_TRUE(runner.extract_ligand(cif_path, sdf_path));
    std::ifstream ifs(sdf_path);
    std::string title;
    std::getline(ifs, title);
    EXPECT_EQ(title, "DRG");   // sugar tree dropped, drug selected

    fs::remove_all(test_dir);
}

// Inverse case: a sugar-binding protein where the monosaccharide IS the cognate
// ligand (2GBP→BGC).  With no non-sugar candidate present, the sugar must be
// kept rather than discarded.
TEST(PDBParsing, ExtractLigandKeepsSugarWhenItIsTheOnlyCandidate) {
    std::string test_dir = "/tmp/flexaidds_test_sugar_only";
    fs::create_directories(test_dir);
    std::string cif_path = test_dir + "/test.cif";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(cif_path);
        ofs << "data_test\n#\nloop_\n";
        ofs << "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n_atom_site.label_alt_id\n_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n";
        ofs << "HETATM 1 C C1 . BGC A 1 0.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 2 C C2 . BGC A 1 1.500 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 3 C C3 . BGC A 1 3.000 0.000 0.000 1.00 10.00\n";
        ofs << "HETATM 4 O O3 . BGC A 1 4.500 0.000 0.000 1.00 10.00\n";
        ofs << "#\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    ASSERT_TRUE(runner.extract_ligand(cif_path, sdf_path));
    std::ifstream ifs(sdf_path);
    std::string title;
    std::getline(ifs, title);
    EXPECT_EQ(title, "BGC");   // only candidate → sugar kept

    fs::remove_all(test_dir);
}

TEST(PDBParsing, PrepareEntryRegeneratesStaleLigandCache) {
    std::string test_dir = "/tmp/flexaidds_test_prepare_cache";
    std::string cache_dir = test_dir + "/cache";
    std::string entry_dir = cache_dir + "/Demo Dataset/TEST";
    fs::create_directories(entry_dir);

    std::string pdb_path = entry_dir + "/TEST.pdb";
    std::string sdf_path = entry_dir + "/TEST_ligand.sdf";

    {
        std::ofstream ofs(pdb_path);
        ofs << "HEADER    TEST CACHE ENTRY\n";
        for (int i = 0; i < 40; ++i) {
            ofs << "REMARK    CACHE PADDING LINE " << i << " ............................................................\n";
        }
        ofs << "HETATM    1  C1  LIG A   1       1.000   2.000   3.000  1.00 20.00           C\n";
        ofs << "HETATM    2  C2  LIG A   1       2.000   3.000   4.000  1.00 20.00           C\n";
        ofs << "HETATM    3  O1  LIG A   1       3.000   4.000   5.000  1.00 20.00           O\n";
        ofs << "HETATM    4  N1  LIG A   1       4.000   5.000   6.000  1.00 20.00           N\n";
        ofs << "END\n";
    }
    {
        std::ofstream ofs(sdf_path);
        ofs << "LIG\n";
        ofs << "  stale cache\n";
        ofs << "  missing extractor marker\n";
        ofs << "  0  0  0  0  0  0  0  0  0  0  0  0 V2000\n";
        ofs << "M  END\n";
        ofs << "$$$$\n";
    }

    auto source_time = fs::last_write_time(pdb_path);
    fs::last_write_time(sdf_path, source_time + std::chrono::hours(1));

    DatasetRunner runner(cache_dir);
    auto entry = runner.prepare_pdb_entry("TEST", "Demo Dataset", 0.0f, 0.0f, 0.0f);

    EXPECT_EQ(entry.pdb_id, "TEST");
    EXPECT_TRUE(fs::exists(entry.ligand_path));
    EXPECT_EQ(entry.ligand_path, sdf_path);

    std::ifstream ifs(sdf_path);
    ASSERT_TRUE(ifs.good());
    std::string contents((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    EXPECT_NE(contents.find("FLEXAIDDS_LIGAND_EXTRACTOR_V5"), std::string::npos);

    fs::remove_all(test_dir);
}

TEST(PDBParsing, PrepareEntryUsesCompanionCifForConvertedAtomLigands) {
    std::string test_dir = "/tmp/flexaidds_test_prepare_companion_cif";
    std::string cache_dir = test_dir + "/cache";
    std::string entry_dir = cache_dir + "/Demo Dataset/TEST";
    fs::create_directories(entry_dir);

    std::string pdb_path = entry_dir + "/TEST.pdb";
    std::string cif_path = entry_dir + "/TEST.cif";
    std::string sdf_path = entry_dir + "/TEST_ligand.sdf";

    {
        std::ofstream ofs(pdb_path);
        ofs << "HEADER    CONVERTED ATOM CACHE\n";
        for (int i = 0; i < 4; ++i) {
            ofs << "REMARK    padding padding padding padding padding padding padding\n";
        }
        ofs << "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N\n";
        ofs << "ATOM      2  C1  SAH B   0      10.000   0.000   0.000  1.00 20.00           C\n";
        ofs << "ATOM      3  C2  SAH B   0      11.500   0.000   0.000  1.00 20.00           C\n";
        ofs << "ATOM      4  O1  SAH B   0      13.000   0.000   0.000  1.00 20.00           O\n";
        ofs << "ATOM      5  C1  SKF C   0       1.000   2.000   3.000  1.00 20.00           C\n";
        ofs << "ATOM      6  C2  SKF C   0       2.400   2.000   3.000  1.00 20.00           C\n";
        ofs << "ATOM      7  N1  SKF C   0       3.800   2.000   3.000  1.00 20.00           N\n";
        ofs << "ATOM      8  O1  SKF C   0       5.200   2.000   3.000  1.00 20.00           O\n";
        ofs << "ATOM      9  C1  SKF D   0      21.000   2.000   3.000  1.00 20.00           C\n";
        ofs << "ATOM     10  C2  SKF D   0      22.400   2.000   3.000  1.00 20.00           C\n";
        ofs << "ATOM     11  N1  SKF D   0      23.800   2.000   3.000  1.00 20.00           N\n";
        ofs << "ATOM     12  O1  SKF D   0      25.200   2.000   3.000  1.00 20.00           O\n";
        ofs << "END\n";
    }

    {
        std::ofstream ofs(cif_path);
        ofs << "data_TEST\n";
        ofs << "loop_\n";
        ofs << "_atom_site.group_PDB\n";
        ofs << "_atom_site.id\n";
        ofs << "_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n";
        ofs << "_atom_site.label_alt_id\n";
        ofs << "_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n";
        ofs << "_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n";
        ofs << "_atom_site.Cartn_y\n";
        ofs << "_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n";
        ofs << "_atom_site.B_iso_or_equiv\n";
        ofs << "HETATM 1 C C1 . SAH B 0 10.000 0.000 0.000 1.00 20.00\n";
        ofs << "HETATM 2 C C2 . SAH B 0 11.500 0.000 0.000 1.00 20.00\n";
        ofs << "HETATM 3 O O1 . SAH B 0 13.000 0.000 0.000 1.00 20.00\n";
        ofs << "HETATM 4 C C1 . SKF C 0 1.000 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 5 C C2 . SKF C 0 2.400 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 6 N N1 . SKF C 0 3.800 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 7 O O1 . SKF C 0 5.200 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 8 C C1 . SKF D 0 21.000 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 9 C C2 . SKF D 0 22.400 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 10 N N1 . SKF D 0 23.800 2.000 3.000 1.00 20.00\n";
        ofs << "HETATM 11 O O1 . SKF D 0 25.200 2.000 3.000 1.00 20.00\n";
        ofs << "#\n";
    }

    {
        std::ofstream ofs(sdf_path);
        ofs << "SAH\n";
        ofs << "  stale cache\n";
        ofs << "  Extracted from structure HETATM records | FLEXAIDDS_LIGAND_EXTRACTOR_V4\n";
        ofs << "  3  2  0  0  0  0  0  0  0999 V2000\n";
        ofs << "   10.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n";
        ofs << "   11.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n";
        ofs << "   13.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n";
        ofs << "  1  2  1  0  0  0  0\n";
        ofs << "  2  3  1  0  0  0  0\n";
        ofs << "M  END\n$$$$\n";
    }
    fs::last_write_time(sdf_path, fs::last_write_time(cif_path) + std::chrono::hours(1));

    DatasetRunner runner(cache_dir);
    auto entry = runner.prepare_pdb_entry("TEST", "Demo Dataset", 0.0f, 0.0f, 0.0f);

    ASSERT_EQ(entry.ligand_path, sdf_path);
    std::ifstream ligand(sdf_path);
    ASSERT_TRUE(ligand.good());
    std::string title;
    std::getline(ligand, title);
    EXPECT_EQ(title, "SKF");

    ASSERT_TRUE(fs::exists(entry.receptor_path));
    std::ifstream apo(entry.receptor_path);
    ASSERT_TRUE(apo.good());
    std::string apo_contents((std::istreambuf_iterator<char>(apo)),
                             std::istreambuf_iterator<char>());
    EXPECT_EQ(apo_contents.find("SAH"), std::string::npos);
    EXPECT_EQ(apo_contents.find("SKF"), std::string::npos);
    EXPECT_NE(apo_contents.find("ALA"), std::string::npos);

    fs::remove_all(test_dir);
}

TEST(PDBParsing, ReadPdbSplitsConvertedNonpolymerResidues) {
    std::string test_dir = "/tmp/flexaidds_test_read_pdb_nag";
    fs::create_directories(test_dir);
    std::string pdb_path = test_dir + "/nag.pdb";

    {
        std::ofstream ofs(pdb_path);
        ofs << "ATOM      1  C1  NAG B   0       0.000   0.000   0.000  1.00 20.00           C\n";
        ofs << "ATOM      2  C2  NAG B   0       1.400   0.000   0.000  1.00 20.00           C\n";
        ofs << "ATOM      3  O5  NAG B   0       0.000   1.400   0.000  1.00 20.00           O\n";
        ofs << "ATOM      4  C1  NAG B   0       5.000   0.000   0.000  1.00 20.00           C\n";
        ofs << "ATOM      5  C2  NAG B   0       6.400   0.000   0.000  1.00 20.00           C\n";
        ofs << "ATOM      6  O5  NAG B   0       5.000   1.400   0.000  1.00 20.00           O\n";
        ofs << "END\n";
    }

    FA_Global FA;
    std::memset(static_cast<void*>(&FA), 0, sizeof(FA));
    FA.MIN_NUM_ATOM = 32;
    FA.MIN_NUM_RESIDUE = 16;
    // Match top.cpp production defaults — read_coor allocates fatm/latm/bond
    // with these sizes; zero leaves malloc(0) and ASan heap-buffer-overflow.
    FA.MIN_ROTAMER = 1;
    FA.MIN_FLEX_BONDS = 5;
    FA.ntypes = 40;
    atom* atoms = nullptr;
    resid* residue = nullptr;

    read_pdb(&FA, &atoms, &residue, const_cast<char*>(pdb_path.c_str()));

    EXPECT_EQ(FA.res_cnt, 2);
    EXPECT_EQ(atoms[1].ofres, 1);
    EXPECT_EQ(atoms[4].ofres, 2);
    EXPECT_EQ(residue[1].type, 1);
    EXPECT_EQ(residue[2].type, 1);

    for (int r = 0; r <= FA.res_cnt; ++r) {
        free(residue[r].fatm);
        free(residue[r].latm);
        free(residue[r].bond);
    }
    free(residue);
    free(atoms);
    free(FA.num_atm);
    fs::remove_all(test_dir);
}

TEST(PDBParsing, DownloadStructureUsesCachedCIFBeforeNetwork) {
    std::string test_dir = "/tmp/flexaidds_test_download_cached_cif";
    std::string entry_dir = test_dir + "/2HKK";
    fs::create_directories(entry_dir);

    std::string cif_path = entry_dir + "/2HKK.cif";
    {
        std::ofstream ofs(cif_path);
        ofs << "data_2HKK\n";
        ofs << "loop_\n";
        ofs << "_atom_site.group_PDB\n";
        ofs << "_atom_site.id\n";
        ofs << "_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n";
        ofs << "_atom_site.label_alt_id\n";
        ofs << "_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n";
        ofs << "_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n";
        ofs << "_atom_site.Cartn_y\n";
        ofs << "_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n";
        ofs << "_atom_site.B_iso_or_equiv\n";
        for (int i = 0; i < 80; ++i) {
            ofs << "HETATM " << (i + 1) << " C C" << (i + 1)
                << " . LIG A 1 " << (0.5 * i) << " 0.000 0.000 1.00 10.00\n";
        }
        ofs << "#\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    std::string receptor_path;
    bool ok = runner.download_structure("2HKK", entry_dir, receptor_path);
    EXPECT_TRUE(ok);
    EXPECT_EQ(receptor_path, cif_path);
    EXPECT_TRUE(fs::exists(receptor_path));

    fs::remove_all(test_dir);
}

TEST(PDBParsing, DownloadStructureRejectsCachedHtmlPdbAndUsesCIF) {
    std::string test_dir = "/tmp/flexaidds_test_download_cached_html";
    std::string entry_dir = test_dir + "/2HKK";
    fs::create_directories(entry_dir);

    std::string pdb_path = entry_dir + "/2HKK.pdb";
    {
        std::ofstream ofs(pdb_path);
        ofs << "<!DOCTYPE html>\n";
        ofs << "<html><body>404</body></html>\n";
    }

    std::string cif_path = entry_dir + "/2HKK.cif";
    {
        std::ofstream ofs(cif_path);
        ofs << "data_2HKK\n";
        ofs << "loop_\n";
        ofs << "_atom_site.group_PDB\n";
        ofs << "_atom_site.id\n";
        ofs << "_atom_site.type_symbol\n";
        ofs << "_atom_site.auth_atom_id\n";
        ofs << "_atom_site.label_alt_id\n";
        ofs << "_atom_site.auth_comp_id\n";
        ofs << "_atom_site.auth_asym_id\n";
        ofs << "_atom_site.auth_seq_id\n";
        ofs << "_atom_site.Cartn_x\n";
        ofs << "_atom_site.Cartn_y\n";
        ofs << "_atom_site.Cartn_z\n";
        ofs << "_atom_site.occupancy\n";
        ofs << "_atom_site.B_iso_or_equiv\n";
        for (int i = 0; i < 80; ++i) {
            ofs << "HETATM " << (i + 1) << " C C" << (i + 1)
                << " . LIG A 1 " << (0.5 * i) << " 0.000 0.000 1.00 10.00\n";
        }
        ofs << "#\n";
    }

    DatasetRunner runner(test_dir + "/cache");
    std::string receptor_path;
    bool ok = runner.download_structure("2HKK", entry_dir, receptor_path);
    EXPECT_TRUE(ok);
    EXPECT_EQ(receptor_path, cif_path);
    EXPECT_FALSE(fs::exists(pdb_path)) << "HTML error page should be purged from cache";

    fs::remove_all(test_dir);
}

// =============================================================================
// Excluded residues tests
// =============================================================================

TEST(ExcludedResidues, WaterExcluded) {
    DatasetRunner runner("/tmp/flexaidds_test_excl/cache");
    // Water should be in the excluded set — verify via extract_ligand behavior
    std::string test_dir = "/tmp/flexaidds_test_excl";
    fs::create_directories(test_dir);
    std::string pdb_path = test_dir + "/water_only.pdb";
    std::string sdf_path = test_dir + "/ligand.sdf";

    {
        std::ofstream ofs(pdb_path);
        ofs << "HETATM    1  O   HOH A   1       1.000   2.000   3.000  1.00  5.00           O\n";
        ofs << "HETATM    2  O   HOH A   2       4.000   5.000   6.000  1.00  5.00           O\n";
        ofs << "END\n";
    }

    bool extracted = runner.extract_ligand(pdb_path, sdf_path);
    EXPECT_FALSE(extracted) << "Should not extract water as ligand";

    fs::remove_all(test_dir);
}

// =============================================================================
// Report generation tests
// =============================================================================

TEST(ReportGeneration, EmptyReport) {
    BenchmarkReport report;
    report.dataset_name = "Test Dataset";
    report.total_systems = 0;

    std::string test_dir = "/tmp/flexaidds_test_report";
    fs::create_directories(test_dir);

    DatasetRunner runner(test_dir + "/cache");
    runner.write_report(report, test_dir);

    // Should create markdown and CSV files
    EXPECT_TRUE(fs::exists(test_dir + "/test_dataset_report.md"));
    EXPECT_TRUE(fs::exists(test_dir + "/test_dataset_results.csv"));
    EXPECT_TRUE(fs::exists(test_dir + "/test_dataset_summary.csv"));

    fs::remove_all(test_dir);
}

TEST(ReportGeneration, WithResults) {
    BenchmarkReport report;
    report.dataset_name = "Astex Diverse";
    report.total_systems = 3;
    report.successful = 2;
    report.success_rate = 2.0 / 3.0;
    report.mean_rmsd = 1.5;
    report.median_rmsd = 1.2;
    report.pearson_r = 0.85;
    report.spearman_rho = 0.82;
    report.kendall_tau = 0.70;

    DockingResult r1;
    r1.pdb_id = "1ABC";
    r1.best_score = -8.5f;
    r1.rmsd_to_crystal = 0.9f;
    r1.predicted_dG = -8.5f;
    r1.predicted_dH = -6.0f;
    r1.predicted_TdS = -2.5f;
    r1.predicted_IEE = 3.2f;
    r1.num_poses = 15;
    r1.wall_time_s = 12.5;
    r1.success = true;

    DockingResult r2;
    r2.pdb_id = "2DEF";
    r2.best_score = -7.2f;
    r2.rmsd_to_crystal = 1.5f;
    r2.predicted_dG = -7.2f;
    r2.predicted_dH = -5.0f;
    r2.predicted_TdS = -2.2f;
    r2.predicted_IEE = 2.8f;
    r2.num_poses = 10;
    r2.wall_time_s = 15.0;
    r2.success = true;

    DockingResult r3;
    r3.pdb_id = "3GHI";
    r3.best_score = -5.0f;
    r3.rmsd_to_crystal = 3.5f;
    r3.predicted_dG = -5.0f;
    r3.predicted_dH = -3.0f;
    r3.predicted_TdS = -2.0f;
    r3.predicted_IEE = 4.1f;
    r3.num_poses = 5;
    r3.wall_time_s = 20.0;
    r3.success = false;
    report.results = {r1, r2, r3};

    std::string test_dir = "/tmp/flexaidds_test_report2";
    fs::create_directories(test_dir);

    DatasetRunner runner(test_dir + "/cache");
    runner.write_report(report, test_dir);

    // Verify CSV content
    std::ifstream csv(test_dir + "/astex_diverse_results.csv");
    EXPECT_TRUE(csv.good());

    std::string header;
    std::getline(csv, header);
    EXPECT_TRUE(header.find("pdb_id") != std::string::npos);
    EXPECT_TRUE(header.find("rmsd_to_crystal") != std::string::npos);
    EXPECT_TRUE(header.find("has_free_energy") != std::string::npos);
    EXPECT_TRUE(header.find("cf_fallback") != std::string::npos);

    // Read first data line
    std::string data_line;
    std::getline(csv, data_line);
    EXPECT_TRUE(data_line.find("1ABC") != std::string::npos);

    // Verify summary CSV
    std::ifstream summary(test_dir + "/astex_diverse_summary.csv");
    EXPECT_TRUE(summary.good());

    std::string summary_header;
    std::getline(summary, summary_header);
    EXPECT_TRUE(summary_header.find("pearson_r") != std::string::npos);

    fs::remove_all(test_dir);
}

TEST(ReportGeneration, MissingAffinityCorrelationShowsNA) {
    BenchmarkReport report;
    report.dataset_name = "Astex Diverse";
    report.total_systems = 2;
    report.successful = 1;
    report.success_rate = 0.5;
    report.mean_rmsd = 1.5;
    report.median_rmsd = 1.5;

    DockingResult r1;
    r1.pdb_id = "1ABC";
    r1.best_score = -8.5f;
    r1.rmsd_to_crystal = 0.9f;
    r1.predicted_dG = -8.5f;
    r1.success = true;

    DockingResult r2;
    r2.pdb_id = "2DEF";
    r2.best_score = -5.0f;
    r2.rmsd_to_crystal = 2.1f;
    r2.predicted_dG = -5.0f;
    r2.success = false;

    report.results = {r1, r2};

    std::string test_dir = "/tmp/flexaidds_test_report3";
    fs::create_directories(test_dir);

    DatasetRunner runner(test_dir + "/cache");
    runner.write_report(report, test_dir);

    std::ifstream md(test_dir + "/astex_diverse_report.md");
    ASSERT_TRUE(md.good());
    std::string markdown((std::istreambuf_iterator<char>(md)),
                         std::istreambuf_iterator<char>());
    EXPECT_TRUE(markdown.find("| Affinity pairs | 0 |") != std::string::npos);
    // The row labels carry an explicit "(proxy vs experiment)" qualifier: the
    // correlated quantity is the CF-proxy predicted_dG, not a calibrated pKd.
    EXPECT_TRUE(markdown.find("| Pearson r (proxy vs experiment) | NA |") != std::string::npos);
    EXPECT_TRUE(markdown.find("| Spearman ρ (proxy vs experiment) | NA |") != std::string::npos);
    EXPECT_TRUE(markdown.find("| Kendall τ (proxy vs experiment) | NA |") != std::string::npos);

    fs::remove_all(test_dir);
}

// =============================================================================
// DatasetRunner construction and path tests
// =============================================================================

TEST(DatasetRunnerConstruction, DefaultCacheDir) {
    DatasetRunner runner;
    std::string cache = runner.cache_dir();
    EXPECT_FALSE(cache.empty());
    EXPECT_TRUE(cache.find("flexaidds") != std::string::npos ||
                cache.find("benchmarks") != std::string::npos);
}

TEST(DatasetRunnerConstruction, CustomCacheDir) {
    std::string custom_dir = "/tmp/flexaidds_test_custom_cache";
    DatasetRunner runner(custom_dir);
    EXPECT_EQ(runner.cache_dir(), custom_dir);

    // Should have created the directory
    EXPECT_TRUE(fs::exists(custom_dir));

    fs::remove_all(custom_dir);
}

// =============================================================================
// --redock path: prepare_pdb_entry under dataset_name "redock" (CLI contract)
// Offline: pre-seed cache with a mini holo PDB so no RCSB download is needed.
// =============================================================================

TEST(RedockCLI, PreparePdbEntryPublicRedockLayout) {
    // Mirrors FlexAIDdS --redock cache layout:
    //   <cache>/redock/<PDBID>/{PDBID.pdb, PDBID_ligand.sdf, PDBID_apo.pdb}
    // Use a non-RCSB id so companion CIF download cannot overwrite fixtures.
    const std::string test_dir = "/tmp/flexaidds_test_redock_cli_layout";
    const std::string cache_dir = test_dir + "/cache";
    const std::string entry_dir = cache_dir + "/redock/XRED";
    fs::remove_all(test_dir);
    fs::create_directories(entry_dir);

    const std::string pdb_path = entry_dir + "/XRED.pdb";
    {
        std::ofstream ofs(pdb_path);
        ofs << "HEADER    REDOCK CLI CONTRACT\n";
        // Padding so valid_cached_pdb_file size checks pass.
        for (int i = 0; i < 40; ++i) {
            ofs << "REMARK    PADDING LINE " << i
                << " ............................................................\n";
        }
        // Minimal protein scaffolding
        ofs << "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N\n";
        ofs << "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00 10.00           C\n";
        ofs << "ATOM      3  C   ALA A   1       2.000   1.400   0.000  1.00 10.00           C\n";
        ofs << "ATOM      4  O   ALA A   1       1.500   2.400   0.000  1.00 10.00           O\n";
        // Cognate ligand (biotin stub — soft cofactor kept when sole organic HETATM)
        ofs << "HETATM   10  C1  BTN A 100      10.000   0.000   0.000  1.00 20.00           C\n";
        ofs << "HETATM   11  C2  BTN A 100      11.500   0.000   0.000  1.00 20.00           C\n";
        ofs << "HETATM   12  N1  BTN A 100      13.000   0.000   0.000  1.00 20.00           N\n";
        ofs << "HETATM   13  O1  BTN A 100      14.500   0.000   0.000  1.00 20.00           O\n";
        ofs << "END\n";
    }

    DatasetRunner runner(cache_dir);
    auto entry = runner.prepare_pdb_entry("xred", "redock");

    EXPECT_EQ(entry.pdb_id, "XRED");
    EXPECT_EQ(entry.source, "redock");
    ASSERT_FALSE(entry.ligand_path.empty());
    ASSERT_FALSE(entry.receptor_path.empty());
    EXPECT_TRUE(fs::exists(entry.ligand_path));
    EXPECT_TRUE(fs::exists(entry.receptor_path));
    EXPECT_NE(entry.ligand_path.find("XRED_ligand.sdf"), std::string::npos);
    EXPECT_NE(entry.receptor_path.find("XRED_apo.pdb"), std::string::npos);

    // Apo must not retain cognate BTN coordinates.
    {
        std::ifstream apo(entry.receptor_path);
        ASSERT_TRUE(apo.good());
        std::string apo_txt((std::istreambuf_iterator<char>(apo)),
                            std::istreambuf_iterator<char>());
        EXPECT_EQ(apo_txt.find("BTN"), std::string::npos)
            << "apo receptor must strip cognate ligand residue BTN";
    }
    // Ligand SDF must be BTN
    {
        std::ifstream lig(entry.ligand_path);
        ASSERT_TRUE(lig.good());
        std::string title;
        std::getline(lig, title);
        EXPECT_EQ(title, "BTN");
    }

    fs::remove_all(test_dir);
}

// =============================================================================
// Additional statistical tests for edge cases
// =============================================================================

TEST(StatisticalMetrics, PearsonConstantX) {
    // All x values the same — undefined correlation
    std::vector<double> x = {5.0, 5.0, 5.0, 5.0};
    std::vector<double> y = {1.0, 2.0, 3.0, 4.0};
    double r = compute_pearson_r(x, y);
    EXPECT_NEAR(r, 0.0, 1e-10); // Should return 0 for degenerate case
}

TEST(StatisticalMetrics, PearsonLargeN) {
    // Test with larger dataset
    const int N = 1000;
    std::vector<double> x(N), y(N);
    for (int i = 0; i < N; ++i) {
        x[i] = static_cast<double>(i);
        y[i] = 2.0 * i + 1.0; // perfect linear
    }
    double r = compute_pearson_r(x, y);
    EXPECT_NEAR(r, 1.0, 1e-10);
}

TEST(StatisticalMetrics, SpearmanWithTies) {
    std::vector<double> x = {1.0, 2.0, 2.0, 4.0};
    std::vector<double> y = {1.0, 3.0, 3.0, 4.0};
    double rho = compute_spearman_rho(x, y);
    // With ties, Spearman should still be close to 1.0
    EXPECT_GT(rho, 0.9);
}

TEST(StatisticalMetrics, KendallTwoElements) {
    std::vector<double> x = {1.0, 2.0};
    std::vector<double> y = {1.0, 2.0};
    double tau = compute_kendall_tau(x, y);
    EXPECT_NEAR(tau, 1.0, 1e-10);
}

// =============================================================================
// Prepare from PDB list test
// =============================================================================

TEST(PrepareFromList, ParsePDBList) {
    std::string test_dir = "/tmp/flexaidds_test_pdblist";
    fs::create_directories(test_dir);

    // Create a PDB list file
    std::string list_path = test_dir + "/pdb_list.txt";
    {
        std::ofstream ofs(list_path);
        ofs << "# Comment line\n";
        ofs << "1UNL\n";
        ofs << "1HQ2 6.5\n";  // with affinity
        ofs << "  1Z95  \n";  // with whitespace
        ofs << "\n";           // empty line
        ofs << "2BM2\n";
    }

    DatasetRunner runner(test_dir + "/cache");

    // Don't actually download — just test the parsing logic
    // We can't easily test download without network, but we can verify
    // the function doesn't crash and returns entries
    // (In CI, these PDB downloads may not work)

    // Just verify the list file is readable
    std::ifstream ifs(list_path);
    EXPECT_TRUE(ifs.good());

    int line_count = 0;
    std::string line;
    while (std::getline(ifs, line)) {
        line.erase(0, line.find_first_not_of(" \t\r\n"));
        line.erase(line.find_last_not_of(" \t\r\n") + 1);
        if (line.empty() || line[0] == '#') continue;
        line_count++;
    }
    EXPECT_EQ(line_count, 4); // 4 valid PDB entries

    fs::remove_all(test_dir);
}

// =============================================================================
// DockingResult/BenchmarkReport structure tests
// =============================================================================

TEST(DockingResult, DefaultValues) {
    DockingResult r;
    EXPECT_EQ(r.best_score, 0.0f);
    EXPECT_EQ(r.rmsd_to_crystal, -1.0f);
    EXPECT_FALSE(r.success);
    EXPECT_EQ(r.num_poses, 0);
}

TEST(BenchmarkReport, DefaultValues) {
    BenchmarkReport report;
    EXPECT_EQ(report.total_systems, 0);
    EXPECT_EQ(report.successful, 0);
    EXPECT_EQ(report.success_rate, 0.0);
    EXPECT_TRUE(report.results.empty());
}

// =============================================================================
// SAMPL6/7 data integrity tests
// =============================================================================

TEST(SAMPL6Data, ThermodynamicConsistency) {
    // ΔG = ΔH - TΔS, so ΔG ≈ ΔH - TΔS for each entry
    // This is a sanity check on the hardcoded data
    DatasetRunner runner("/tmp/flexaidds_test_sampl6/cache");
    auto entries = runner.prepare(BenchmarkSet::SAMPL6_HG);

    EXPECT_EQ(entries.size(), 27u); // 8 OA + 8 TEMOA + 11 CB8

    for (const auto& entry : entries) {
        if (entry.has_enthalpy() && entry.has_entropy()) {
            // ΔG = ΔH - TΔS
            float dG_from_affinity = -entry.experimental_affinity * 1.3636f;
            float dG_from_components = entry.experimental_dH - entry.experimental_TdS;
            // Allow some rounding tolerance
            EXPECT_NEAR(dG_from_affinity, dG_from_components, 0.5f)
                << "Thermodynamic inconsistency for " << entry.pdb_id
                << ": dG(aff)=" << dG_from_affinity
                << " dG(H-TS)=" << dG_from_components;
        }
    }

    fs::remove_all("/tmp/flexaidds_test_sampl6");
}

TEST(SAMPL7Data, EntryCount) {
    DatasetRunner runner("/tmp/flexaidds_test_sampl7/cache");
    auto entries = runner.prepare(BenchmarkSet::SAMPL7_HG);

    EXPECT_EQ(entries.size(), 30u);

    for (const auto& entry : entries) {
        EXPECT_EQ(entry.source, "SAMPL7-HG");
    }

    fs::remove_all("/tmp/flexaidds_test_sampl7");
}


// =============================================================================
// FO dual-suffix / CF single-suffix cluster-head enumeration
// =============================================================================

TEST(EmittedClusterHeads, SingleSuffixCfDpOnly) {
    const fs::path dir = fs::temp_directory_path() / "flexaidds_enum_single";
    fs::remove_all(dir);
    fs::create_directories(dir);
    const std::string prefix = (dir / "1G9V").string();

    // CF/DP emission: prefix_rank.pdb
    for (int i : {0, 1, 3}) {
        std::ofstream((dir / ("1G9V_" + std::to_string(i) + ".pdb")).string())
            << "REMARK CF=-12.3\n";
    }
    // Noise that must NOT be enumerated as heads
    std::ofstream((dir / "1G9V_INI.pdb").string()) << "REMARK CF=0\n";
    std::ofstream((dir / "1G9V_0_member0.pdb").string()) << "REMARK CF=-1\n";
    std::ofstream((dir / "1G9V_notes.txt").string()) << "nope\n";

    auto heads = enumerate_emitted_cluster_heads(prefix);
    ASSERT_EQ(heads.size(), 3u);
    EXPECT_TRUE(has_emitted_cluster_heads(prefix));

    std::set<int> ranks;
    for (const auto& h : heads) {
        EXPECT_EQ(h.min_pts, -1);
        ranks.insert(h.rank);
        EXPECT_TRUE(fs::exists(h.path));
        EXPECT_NE(h.path.find("1G9V_"), std::string::npos);
        // Must not pick dual-suffix or members
        EXPECT_EQ(h.path.find("_member"), std::string::npos);
    }
    EXPECT_EQ(ranks, (std::set<int>{0, 1, 3}));

    fs::remove_all(dir);
}

TEST(EmittedClusterHeads, DualSuffixFoOnly) {
    const fs::path dir = fs::temp_directory_path() / "flexaidds_enum_dual";
    fs::remove_all(dir);
    fs::create_directories(dir);
    const std::string prefix = (dir / "1G9V").string();

    // FO emission: prefix_minPts_rank.pdb (BindingMode.cpp)
    std::ofstream((dir / "1G9V_15_0.pdb").string()) << "REMARK CF=-10.0\nFrequency: 12\n";
    std::ofstream((dir / "1G9V_15_1.pdb").string()) << "REMARK CF=-8.5\nFrequency: 4\n";
    std::ofstream((dir / "1G9V_12_0.pdb").string()) << "REMARK CF=-9.0\nFrequency: 3\n";
    // Noise
    std::ofstream((dir / "1G9V_15_0_member0.pdb").string()) << "REMARK CF=-1\n";
    std::ofstream((dir / "1G9V_15_MODEL_0.pdb").string()) << "REMARK CF=-1\n";
    std::ofstream((dir / "other_15_0.pdb").string()) << "REMARK CF=-1\n";

    auto heads = enumerate_emitted_cluster_heads(prefix);
    ASSERT_EQ(heads.size(), 3u) << "FO dual-suffix heads must be discovered without single-suffix files";
    EXPECT_TRUE(has_emitted_cluster_heads(prefix));

    // All dual-suffix; ranks/minPts parsed
    std::set<std::pair<int,int>> keys;
    for (const auto& h : heads) {
        EXPECT_GE(h.min_pts, 0);
        EXPECT_GE(h.rank, 0);
        keys.insert({h.min_pts, h.rank});
        // path ends with .pdb and contains minPts_rank
        EXPECT_TRUE(h.path.size() > 4 && h.path.substr(h.path.size() - 4) == ".pdb");
        EXPECT_EQ(h.path.find("_member"), std::string::npos);
        EXPECT_EQ(h.path.find("MODEL"), std::string::npos);
    }
    EXPECT_EQ(keys, (std::set<std::pair<int,int>>{{15, 0}, {15, 1}, {12, 0}}));

    fs::remove_all(dir);
}

TEST(EmittedClusterHeads, MixedSingleAndDualSuffix) {
    const fs::path dir = fs::temp_directory_path() / "flexaidds_enum_mixed";
    fs::remove_all(dir);
    fs::create_directories(dir);
    const std::string prefix = (dir / "1Z95").string();

    std::ofstream((dir / "1Z95_0.pdb").string()) << "REMARK CF=-5\n";
    std::ofstream((dir / "1Z95_1.pdb").string()) << "REMARK CF=-4\n";
    std::ofstream((dir / "1Z95_10_0.pdb").string()) << "REMARK CF=-6\n";
    std::ofstream((dir / "1Z95_10_2.pdb").string()) << "REMARK CF=-3\n";

    auto heads = enumerate_emitted_cluster_heads(prefix);
    ASSERT_EQ(heads.size(), 4u);

    int n_single = 0, n_dual = 0;
    for (const auto& h : heads) {
        if (h.min_pts < 0) ++n_single;
        else ++n_dual;
    }
    EXPECT_EQ(n_single, 2);
    EXPECT_EQ(n_dual, 2);

    // Empty prefix yields no heads
    EXPECT_FALSE(has_emitted_cluster_heads((dir / "MISSING").string()));
    EXPECT_TRUE(enumerate_emitted_cluster_heads((dir / "MISSING").string()).empty());

    fs::remove_all(dir);
}

TEST(EmittedClusterHeads, RejectsNonDigitSuffixes) {
    const fs::path dir = fs::temp_directory_path() / "flexaidds_enum_reject";
    fs::remove_all(dir);
    fs::create_directories(dir);
    const std::string prefix = (dir / "2BM2").string();

    std::ofstream((dir / "2BM2_foo_0.pdb").string()) << "x\n";
    std::ofstream((dir / "2BM2_10_bar.pdb").string()) << "x\n";
    std::ofstream((dir / "2BM2_10_0_extra.pdb").string()) << "x\n";  // extra non-digit mid
    // valid FO head for contrast
    std::ofstream((dir / "2BM2_10_0.pdb").string()) << "REMARK CF=-1\n";

    auto heads = enumerate_emitted_cluster_heads(prefix);
    ASSERT_EQ(heads.size(), 1u);
    EXPECT_EQ(heads[0].min_pts, 10);
    EXPECT_EQ(heads[0].rank, 0);

    fs::remove_all(dir);
}

// =============================================================================
// Restart launch throttling (CPU-oversubscription fix)
//
// These cover the PURE-SCHEDULING contract: the sliding launch window bounds
// how many restart children run at once, without changing any child's inputs
// or the failure-propagation semantics the rest of the pipeline depends on.
// =============================================================================

TEST(RestartThrottle, CapArithmeticMatchesCpuBudget) {
    // Legacy / opt-out: 0 means "unlimited", regardless of the budget.
    EXPECT_EQ(restart_concurrency_cap(11, 5, 2, 0), 0);

    // Explicit operator override wins over the derived value.
    EXPECT_EQ(restart_concurrency_cap(11, 5, 2, 4), 4);

    // Auto (env unset, -1). The observed defect configuration: 11 cores split
    // across 2 workers => 5 OMP threads each. 2 workers * 5 threads already
    // saturates the host, so restarts must serialize (cap 1) rather than
    // multiply demand by n_restarts.
    EXPECT_EQ(restart_concurrency_cap(11, 5, 2, -1), 1);

    // Under-allocated threads leave genuine headroom for concurrent restarts.
    EXPECT_EQ(restart_concurrency_cap(11, 2, 2, -1), 2);   // 11 / 4
    EXPECT_EQ(restart_concurrency_cap(12, 1, 3, -1), 4);   // 12 / 3
    EXPECT_EQ(restart_concurrency_cap(16, 2, 1, -1), 8);   // 16 / 2

    // Floor of 1: never returns 0 (which would mean "unlimited") from auto.
    EXPECT_EQ(restart_concurrency_cap(4, 8, 4, -1), 1);
    EXPECT_EQ(restart_concurrency_cap(1, 64, 64, -1), 1);

    // Degenerate inputs must not divide by zero or go negative.
    EXPECT_EQ(restart_concurrency_cap(0, 0, 0, -1), 1);
    EXPECT_EQ(restart_concurrency_cap(-1, 4, 2, -1), 1);
    EXPECT_GE(restart_concurrency_cap(11, 0, 0, -1), 1);
}

TEST(RestartThrottle, FoldPreservesAnyFailureWins) {
    // All restarts succeeded → success.
    EXPECT_EQ(fold_restart_return_codes(
        {{0, 0}, {1, 0}, {2, 0}}, 99), 0);

    // Restart 0 sets the base code.
    EXPECT_EQ(fold_restart_return_codes(
        {{0, 7}, {1, 0}, {2, 0}}, 99), 7);

    // ONE failed restart poisons the whole target, even when restart 0 was
    // fine. This is what drives docking_completed=false downstream.
    EXPECT_EQ(fold_restart_return_codes(
        {{0, 0}, {1, 0}, {2, 3}}, 99), 3);

    // Timeout (-1 from wait_with_timeout) propagates like any other failure.
    EXPECT_EQ(fold_restart_return_codes(
        {{0, 0}, {1, -1}, {2, 0}}, 99), -1);

    // LAST non-zero wins among restarts 1..n-1 — not first-failure-wins.
    EXPECT_EQ(fold_restart_return_codes(
        {{0, 0}, {1, 2}, {2, 0}, {3, 5}}, 99), 5);

    // Restart 0 is order-sensitive: it unconditionally overwrites whatever
    // came before it. par_pids must therefore stay in launch order (ri order),
    // which is exactly what FIFO reaping in the launch window guarantees.
    EXPECT_EQ(fold_restart_return_codes(
        {{1, 4}, {0, 0}}, 99), 0);
    EXPECT_EQ(fold_restart_return_codes(
        {{0, 0}, {1, 4}}, 99), 4);

    // Empty (no restarts forked) leaves the caller's value untouched.
    EXPECT_EQ(fold_restart_return_codes({}, 99), 99);
}

#ifndef _MSC_VER
// Drives REAL child processes through the same sliding-window algorithm the
// runner uses, and proves (a) no more than `cap` children are ever un-reaped,
// and (b) the window actually serializes — wall time scales with n/cap.
TEST(RestartThrottle, SlidingWindowBoundsLiveChildren) {
    SubprocessGuard guard;

    struct Slot {
        pid_t pid;
        int   ri;
        std::chrono::steady_clock::time_point launch_t;
        int   ret{-1};
        bool  reaped{false};
    };

    const int n_restarts = 6;
    const int cap        = restart_concurrency_cap(/*cpu_budget=*/8,
                                                   /*omp_per_worker=*/2,
                                                   /*num_workers=*/2,
                                                   /*env_override=*/-1);
    ASSERT_EQ(cap, 2);

    std::vector<Slot> slots;
    size_t reap_cursor = 0;
    size_t max_inflight_seen = 0;

    auto reap = [&](Slot& s) {
        if (s.reaped) return;
        int r = -1;
        if (s.pid > 0) r = guard.wait_with_timeout(s.pid, 60);
        s.ret    = r;
        s.reaped = true;
    };

    const auto t0 = std::chrono::steady_clock::now();
    for (int ri = 0; ri < n_restarts; ri++) {
        while (cap > 0 && reap_cursor < slots.size() &&
               static_cast<int>(slots.size() - reap_cursor) >= cap) {
            reap(slots[reap_cursor]);
            ++reap_cursor;
        }
        pid_t pid = guard.fork_exec("sleep 1");
        ASSERT_GT(pid, 0) << "fork_exec failed for ri=" << ri;
        slots.push_back({pid, ri, std::chrono::steady_clock::now()});

        // active_count() = registered-but-unreaped children. A pid is only
        // forgotten after its child has exited, so this is an UPPER bound on
        // the number actually alive; bounding it bounds real concurrency.
        max_inflight_seen = std::max(max_inflight_seen, guard.active_count());
        EXPECT_LE(static_cast<int>(guard.active_count()), cap)
            << "launch window exceeded at ri=" << ri;
    }

    std::vector<RestartResult> rets;
    for (auto& s : slots) {
        reap(s);
        rets.push_back({s.ri, s.ret});
    }
    const double elapsed_s =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Every restart ran, in launch order, and all succeeded.
    ASSERT_EQ(rets.size(), static_cast<size_t>(n_restarts));
    for (int ri = 0; ri < n_restarts; ri++) {
        EXPECT_EQ(rets[static_cast<size_t>(ri)].ri, ri);
        EXPECT_EQ(rets[static_cast<size_t>(ri)].ret, 0);
    }
    EXPECT_EQ(fold_restart_return_codes(rets, 42), 0);
    EXPECT_EQ(static_cast<int>(max_inflight_seen), cap);

    // 6 x `sleep 1` at 2-at-a-time cannot finish faster than ~3 s; the
    // unthrottled fan-out would land near 1 s. Generous lower bound to stay
    // robust on a loaded machine (which only ever makes this slower).
    EXPECT_GE(elapsed_s, 2.5) << "window did not actually serialize";
    EXPECT_EQ(guard.active_count(), 0u);
}
#endif  // !_MSC_VER


TEST(ReportRuntime, CompletionIsIndependentOfScientificSuccess) {
    BenchmarkReport report;
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
    EXPECT_EQ(benchmark_runtime_exit_code(report, true), 0);
    report.total_systems = 1;
    DockingResult result;
    result.pdb_id = "1G9V";
    result.num_poses = 2;
    result.rmsd_to_crystal = 9.0f;
    result.docking_completed = true;
    result.docking_exit_code = 0;
    report.results = {result};
    // An inaccurate, PB-failing completed search is a completed process.
    EXPECT_FALSE(report.results[0].success);
    EXPECT_FALSE(report.results[0].claim_ready);
    EXPECT_EQ(benchmark_runtime_exit_code(report), 0);
    report.results[0].docking_exit_code = 139;
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
    report.results[0].docking_exit_code = 0;
    report.results[0].num_poses = 0;
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
    report.results[0] = result;
    report.results[0].docking_completed = false;
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
    report.results[0] = result;
    report.results[0].stuck = true;
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
    report.results[0] = result;
    report.total_systems = 2;
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
}

TEST(ReportRmsd, MissingMeasurementsAreNotZero) {
    const auto missing = summarize_rmsds({-1.0, std::numeric_limits<double>::quiet_NaN(),
                                        std::numeric_limits<double>::infinity()});
    EXPECT_EQ(missing.count, 0u);
    EXPECT_TRUE(std::isnan(missing.mean));
    EXPECT_TRUE(std::isnan(missing.median));
    const auto measured = summarize_rmsds({-1.0, 0.0, 2.0, 4.0, 8.0});
    EXPECT_EQ(measured.count, 4u);
    EXPECT_DOUBLE_EQ(measured.mean, 3.5);
    EXPECT_DOUBLE_EQ(measured.median, 3.0);
}

TEST(ReportGeneration, ZeroPoseReportPreservesMissingnessAndRuntime) {
    BenchmarkReport report;
    report.dataset_name = "Audit Missing";
    report.total_systems = 1;
    DockingResult result;
    result.pdb_id = "1MQ6";
    result.rmsd_fail_reason = "docking_incomplete";
    result.docking_exit_code = 139;
    report.results = {result};
    const auto dir = fs::temp_directory_path() / "flexaidds_audit_missing_report";
    fs::create_directories(dir);
    DatasetRunner runner((dir / "cache").string());
    runner.write_report(report, dir.string());
    std::ifstream md(dir / "audit_missing_report.md");
    const std::string text((std::istreambuf_iterator<char>(md)), {});
    EXPECT_NE(text.find("| Valid elected ordered RMSDs | 0 |"), std::string::npos);
    EXPECT_NE(text.find("| Mean elected ordered RMSD (Å) | NA |"), std::string::npos);
    EXPECT_NE(text.find("| Median elected ordered RMSD (Å) | NA |"), std::string::npos);
    std::ifstream summary(dir / "audit_missing_summary.csv");
    std::string header, row;
    std::getline(summary, header); std::getline(summary, row);
    EXPECT_EQ(std::count(header.begin(), header.end(), ','), std::count(row.begin(), row.end(), ','));
    std::stringstream hs(header), rs(row);
    std::string key, value;
    std::map<std::string, std::string> fields;
    while (std::getline(hs, key, ',') && std::getline(rs, value, ',')) fields[key] = value;
    EXPECT_EQ(fields["mean_rmsd"], "");
    EXPECT_EQ(fields["median_rmsd"], "");
    EXPECT_EQ(fields["valid_rmsd_count"], "0");
    EXPECT_EQ(fields["completed_systems"], "0");
    std::ifstream results(dir / "audit_missing_results.csv");
    std::getline(results, header); std::getline(results, row);
    EXPECT_NE(header.find("rmsd_fail_reason,docking_exit_code,docking_completed"), std::string::npos);
    EXPECT_NE(row.find("docking_incomplete,139,0"), std::string::npos);
    fs::remove_all(dir);
}

TEST(ReportRuntime, CachedExitCodesRetainRecordedFailures) {
    EXPECT_EQ(docking_exit_code_or_unknown("0"), 0);
    EXPECT_EQ(docking_exit_code_or_unknown("139"), 139);
    EXPECT_EQ(docking_exit_code_or_unknown("6"), 6);
    EXPECT_EQ(docking_exit_code_or_unknown("-1"), -1);
    EXPECT_EQ(docking_exit_code_or_unknown(""), -1);
    EXPECT_EQ(docking_exit_code_or_unknown("0garbage"), -1);
    EXPECT_EQ(docking_exit_code_or_unknown("9999999999999999999999"), -1);
}

TEST(PredictedDGContract, FreeEnergyIsNotCfFallback) {
    const auto c = dataset::make_predicted_dg(true, -7.5f, -1.0f, 12.0f);
    EXPECT_FLOAT_EQ(c.predicted_dG, -7.5f);
    EXPECT_TRUE(c.has_free_energy);
    EXPECT_FALSE(c.cf_fallback);
}

TEST(PredictedDGContract, CfFallbackNeverLooksLikeExperimentalBind) {
    const auto from_parsed = dataset::make_predicted_dg(false, 0.0f, -3.0f, 9.0f);
    EXPECT_FLOAT_EQ(from_parsed.predicted_dG, -3.0f);
    EXPECT_FALSE(from_parsed.has_free_energy);
    EXPECT_TRUE(from_parsed.cf_fallback);

    const auto from_cf = dataset::make_predicted_dg(false, 0.0f, 0.0f, 4.5f);
    EXPECT_FLOAT_EQ(from_cf.predicted_dG, 4.5f);
    EXPECT_FALSE(from_cf.has_free_energy);
    EXPECT_TRUE(from_cf.cf_fallback);
}

// =============================================================================
// FLEXAIDDS_ONLY_CODES splitting (dataset::parse_only_codes)
//
// The gate trims what gets PREPARED, so a token that fails to match does not
// narrow the run — it empties it. The failure then surfaces as an abort on 0
// oracle binding sites, with the flag table still showing the code the caller
// asked for, which reads as a missing site directory rather than a parse
// problem. Same class of silent mismatch as the DSVIB gate on this branch.
// =============================================================================

TEST(OnlyCodesSplit, CarriageReturnSeparatesLikeAnyWhitespace)
{
    // The CRLF shapes: a code read from a file written on Windows, and a
    // value exported by a Windows shell. The CR must not survive into the
    // token — std::toupper leaves it alone, and "1HNN\r" matches no roster
    // code, so the whole run prepares nothing.
    for (const char* raw : {"1HNN\r\n", "1HNN\r", "\r\n1HNN\r\n", "1HNN \r"}) {
        const auto got = dataset::parse_only_codes(raw);
        ASSERT_EQ(got.size(), 1u) << "raw=[" << raw << "]";
        EXPECT_EQ(*got.begin(), "1HNN")
            << "raw=[" << raw << "] must yield a bare 1HNN";
        EXPECT_EQ(got.count("1HNN"), 1u);
    }
}

TEST(OnlyCodesSplit, CrlfSeparatedListKeepsEveryCode)
{
    const auto got = dataset::parse_only_codes("1HNN\r\n2BSM\r\n1P62\r\n");
    EXPECT_EQ(got.size(), 3u);
    EXPECT_EQ(got.count("1HNN"), 1u);
    EXPECT_EQ(got.count("2BSM"), 1u);
    EXPECT_EQ(got.count("1P62"), 1u);
}

TEST(OnlyCodesSplit, CommaSpaceTabAndNewlineStillSeparate)
{
    // The separators the pre-fix parser already honoured, pinned so the
    // rewrite onto std::isspace did not drop any of them.
    const auto got = dataset::parse_only_codes("1hnn,2bsm 1p62\t1sj0\n1gpk");
    EXPECT_EQ(got.size(), 5u);
    for (const char* c : {"1HNN", "2BSM", "1P62", "1SJ0", "1GPK"})
        EXPECT_EQ(got.count(c), 1u) << "missing " << c;
}

TEST(OnlyCodesSplit, EmptyAndSeparatorOnlyValuesYieldNothing)
{
    // An empty set means "no filter" at the call site, which preserves the
    // historical behaviour exactly. A value of only separators must land
    // there too, not on a phantom empty code.
    EXPECT_TRUE(dataset::parse_only_codes("").empty());
    EXPECT_TRUE(dataset::parse_only_codes(nullptr).empty());
    EXPECT_TRUE(dataset::parse_only_codes(" ").empty());
    EXPECT_TRUE(dataset::parse_only_codes("\r\n").empty());
    EXPECT_TRUE(dataset::parse_only_codes(",,, ,\t\r\n").empty());
}

TEST(OnlyCodesSplit, CaseIsFoldedAndDuplicatesCollapse)
{
    const auto got = dataset::parse_only_codes("1hnn,1HNN, 1Hnn\r\n");
    EXPECT_EQ(got.size(), 1u);
    EXPECT_EQ(*got.begin(), "1HNN");
}

TEST(RunEffort, EffectivePopulationIncludesTheSeparateHighDofMultiplier) {
    for (auto [dihedrals, expected] : {std::pair{9, 2250}, {10, 5000}, {12, 6857}}) {
        const auto budget = evidence::budget(1000, 2000, dihedrals, 0, 1, true);
        EXPECT_EQ(budget.population, expected);
        EXPECT_EQ(budget.generations, 2000);
    }
    EXPECT_EQ(evidence::budget(1000, 2000, 10, 0, -1, true).population, 2000);
    EXPECT_EQ(evidence::budget(1000, 2000, 10, 0, -1, false).population, 1000);
    EXPECT_EQ(evidence::budget(1000, 2000, 10, 0, 0, false).generations, 8000);
    EXPECT_THROW(evidence::budget(std::numeric_limits<int>::max(), 2000, 10, 0, 1, true),
                 std::overflow_error);
}

TEST(RunEffort, RequiresOneFiniteIntegralWitnessFromEverySuccessfulAttempt) {
    const auto budget = evidence::budget(100, 10, 0, 0, 1, true);
    evidence::Attempt first;
    first.exit = 0;
    first.verified = true;
    first.stdout_line("[EVALS] evals_actual=1000");
    first.stderr_line("[GA-STOP] reason=max_generations completed_generations=10 "
                      "max_generations=10 population=100 NO_SEC=1");
    EXPECT_TRUE(first.matches_stop(budget, true));
    EXPECT_FALSE(first.matches_stop(budget, false));
    DockingResult result;
    for (const auto* invalid : {"", "-1", "14.5", "nan", "4 trailing",
                                 "9223372036854775808", "02 evals_actual=99"}) {
        evidence::Attempt bad;
        bad.verified = true;
        bad.exit = 0;
        bad.stdout_line(std::string("[EVALS] evals_actual=") + invalid);
        evidence::summarize(result, {first, bad}, budget, true);
        EXPECT_EQ(result.evals_actual, -1) << invalid;
        EXPECT_EQ(result.evals_covered, 1);
        EXPECT_EQ(result.evals_subtotal, 1000);
        EXPECT_FALSE(result.ga_budget_verified);
    }
    evidence::Attempt other = first;
    other.evaluations = 0;
    evidence::summarize(result, {first, other}, budget, true);
    EXPECT_EQ(result.evals_actual, 1000);
    EXPECT_EQ(result.evals_covered, 2);
    other.evaluations = std::numeric_limits<long>::max();
    evidence::summarize(result, {first, other}, budget, true);
    EXPECT_EQ(result.evals_actual, -1);
    EXPECT_EQ(result.evals_subtotal, -1);
    other.exit = 7;
    evidence::summarize(result, {first, other}, budget, true);
    EXPECT_EQ(result.evals_actual, -1);
    EXPECT_EQ(result.evals_subtotal, 1000);
    other = first;
    other.verified = false;
    evidence::summarize(result, {other, first}, budget, true);
    EXPECT_EQ(result.evals_actual, -1);
    EXPECT_EQ(result.evals_subtotal, 1000);
    first.stderr_line("[GA-STOP] reason=max_generations completed_generations=10 "
                      "max_generations=10 population=100 NO_SEC=1");
    EXPECT_FALSE(first.matches_stop(budget, true));
}

#ifndef _WIN32
namespace {
// A synthetic child exercises the real runner, including fork/exec, pooling,
// receipt validation and asynchronous row publication. It performs no docking.
class DatasetRunnerEvidence : public testing::Test {
protected:
    fs::path base, out, child;
    DockingConfig config;
    DatasetEntry entry;
    std::map<std::string, std::optional<std::string>> original_env;

    void env(const char* key, const std::string& value) {
        if (!original_env.contains(key)) {
            const auto* old = std::getenv(key);
            original_env[key] = old ? std::optional<std::string>(old) : std::nullopt;
        }
        ::setenv(key, value.c_str(), 1);
    }
    void SetUp() override {
        base = fs::temp_directory_path() / ("dataset-runner-proof-" +
            std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        fs::create_directories(base);
        out = base / "out";
        child = base / "engine";
        env("FLEXAIDDS_BINARY", child.string());
        env("FLEXAIDDS_DATA_DIR", base.string());
        env("FLEXAIDDS_RESTARTS", "1");
        env("FLEXAIDDS_PARALLEL_RESTARTS", "0");
        env("FLEXAIDDS_IGNORE_CACHE", "0");
        env("FLEXAIDDS_HVIB", "0");
        env("FLEXAIDDS_NO_SEC", "1");
        env("FLEXAIDDS_POSEBUSTERS_BIN", (base / "absent").string());
        env("DATASET_TEST_CASE", "normal");
        std::ofstream(base / "MC_st0r5.2_6.dat") << "matrix";
        entry.pdb_id = "TEST";
        entry.source = "synthetic";
        entry.receptor_path = (base / "receptor.pdb").string();
        entry.ligand_path = (base / "ligand.sdf").string();
        std::ofstream(entry.receptor_path) <<
            "ATOM      1  CA  ALA A   7       8.000   2.000   3.000  1.00  0.00           C\nEND\n";
        std::ofstream(entry.ligand_path) <<
            "Synthetic\nfixture\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "M  END\n$$$$\n";
        config.output_dir = out.string();
        config.ga_population = 100;
        config.ga_generations = 10;
        config.mode = BenchmarkMode::AUTONOMOUS;
        config.force_rigid = true;
        config.receptor_rotamer_prep = false;
        config.omp_threads_per_worker = 1;
        std::ofstream(child) << R"SH(#!/bin/sh
set -eu
[ "$FLEXAIDDS_REPORT_PROTOCOL" = 1 ] || exit 30
while [ "$1" != -o ]; do shift; done
prefix=$2
dir=$(dirname "$prefix")
echo run >> "$FLEXAIDDS_DATA_DIR/launches"
temperature=300
[ "$DATASET_TEST_CASE" != mismatch ] || temperature=310
seed=$(sed -n 's/.*"seed": \([0-9]*\).*/\1/p' "$dir/dock_config.json")
[ "$DATASET_TEST_CASE" != wrongseed ] || seed=0
echo "[RUN_PROTOCOL] temperature_K=$temperature matrix_md5=21b72c0b7adc5c7b4a50ffcb90d92dd6 seed=$seed"
case "$prefix" in
  */r1/*) count=900; cf=-12; z=0; entropy=1 ;;
  *) count=1000; cf=-5; z=5; entropy=2 ;;
esac
echo "H_final = $entropy"
echo "[ENSEMBLE] stage=post_rescore temperature_K=300 n=1 F=0 mean=0 S=0 log_Z=0 claim_validity=proxy_only"
if [ "$DATASET_TEST_CASE" != nogrand ]; then
    echo "[GRAND] log_Z=$z ligand=ga-ligand n_modes=1 conc=1 temperature_K=300 claim_validity=proxy_only"
fi
[ "$DATASET_TEST_CASE" = nosnapshot ] || echo "n_chrom_snapshot=17"
if [ "$DATASET_TEST_CASE" != missing ] || [ "$count" != 900 ]; then
    echo "[EVALS] evals_actual=$count"
fi
if [ "$DATASET_TEST_CASE" = duplicate ] && [ "$count" = 900 ]; then echo "[EVALS] evals_actual=$count"; fi
echo "[GA-STOP] reason=max_generations completed_generations=10 max_generations=10 population=100 NO_SEC=1" >&2
[ "$DATASET_TEST_CASE" != empty ] || exit 0
suffix=0
[ "$DATASET_TEST_CASE" != dual ] || suffix=3_0
pose="$prefix"_"$suffix".pdb
echo "REMARK CF=$cf" > "$pose"
echo "REMARK Frequency: 2" >> "$pose"
[ "$DATASET_TEST_CASE" != malformed ] || exit 0
echo "HETATM    1  C1  LIG A   1       5.000   0.000   0.000  1.00  0.00           C" >> "$pose"
echo "END" >> "$pose"
[ "$DATASET_TEST_CASE" != blockcsv ] || mkdir "$dir/result.csv"
[ "$DATASET_TEST_CASE" != failed ] || exit 7
exit 0
)SH";
        fs::permissions(child, fs::perms::owner_exec, fs::perm_options::add);
    }

    void TearDown() override {
        for (const auto& [key, value] : original_env) {
            if (value) ::setenv(key.c_str(), value->c_str(), 1);
            else ::unsetenv(key.c_str());
        }
        fs::remove_all(base);
    }

    BenchmarkReport execute() {
        DatasetRunner runner((base / "cache").string());
        return runner.run({entry}, config);
    }

    std::string read(const fs::path& file) {
        std::ifstream is(file);
        return {std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>()};
    }
};

TEST_F(DatasetRunnerEvidence, EmittedHeadsAloneDeterminePoseCount) {
    for (const auto* name : {"normal", "nosnapshot", "dual", "empty", "malformed", "failed", "mismatch", "wrongseed"}) {
        SCOPED_TRACE(name);
        env("DATASET_TEST_CASE", name);
        config.output_dir = (base / name).string();
        const auto report = execute();
        ASSERT_EQ(report.results.size(), 1u);
        const auto& result = report.results.front();
        const std::string scenario(name);
        const bool emitted = scenario != "empty" && scenario != "malformed";
        const bool complete = emitted && scenario != "failed" && scenario != "mismatch" && scenario != "wrongseed";
        EXPECT_EQ(result.num_poses, emitted ? 1 : 0);
        EXPECT_EQ(result.docking_completed, complete);
        EXPECT_EQ(benchmark_runtime_exit_code(report), complete ? 0 : 2);
        EXPECT_FALSE(result.success_rmsd);
        EXPECT_EQ(fs::exists(fs::path(config.output_dir) / "TEST/completed.sha256"), complete);
    }
}

TEST_F(DatasetRunnerEvidence, ResumeBindsAllInputsAndPreservesAnInaccurateObservation) {
    const auto first = execute();
    ASSERT_EQ(benchmark_runtime_exit_code(first), 0);
    const auto& old = first.results.front();
    ASSERT_FALSE(old.success_rmsd);
    const auto receipt = read(out / "RUN_RECEIPT.json");
    const auto codes = read(out / "executed_codes.txt");
    const auto row = read(out / "TEST/result.csv");
    ASSERT_FALSE(row.empty());
    const auto resumed = execute();
    ASSERT_EQ(benchmark_runtime_exit_code(resumed), 0);
    const auto& result = resumed.results.front();
    EXPECT_DOUBLE_EQ(result.wall_time_s, old.wall_time_s);
    EXPECT_EQ(result.pose_sha256, old.pose_sha256);
    EXPECT_EQ(result.native_pose_seeded, old.native_pose_seeded);
    EXPECT_EQ(result.protocol_claim_eligible, old.protocol_claim_eligible);
    EXPECT_EQ(read(out / "TEST/result.csv"), row);
    config.mode = BenchmarkMode::ORACLE_CEILING;
    EXPECT_THROW(execute(), std::runtime_error);
    config.mode = BenchmarkMode::AUTONOMOUS;
    env("FLEXAIDDS_RESTARTS", "2");
    EXPECT_THROW(execute(), std::runtime_error);
    env("FLEXAIDDS_RESTARTS", "1");
    std::ofstream(entry.ligand_path, std::ios::app) << "changed\n";
    EXPECT_THROW(execute(), std::runtime_error);
    EXPECT_EQ(read(out / "RUN_RECEIPT.json"), receipt);
    EXPECT_EQ(read(out / "executed_codes.txt"), codes);
    EXPECT_EQ(read(out / "TEST/result.csv"), row);
    EXPECT_EQ(read(base / "launches"), "run\n");
}

TEST_F(DatasetRunnerEvidence, RejectsForeignRowsAndChangedArtifactsBeforeAnyWrite) {
    ASSERT_EQ(benchmark_runtime_exit_code(execute()), 0);
    const auto receipt = read(out / "RUN_RECEIPT.json");
    for (const auto* artifact : {"TEST/attempts.csv", "TEST/result.csv", "TEST/TEST_0.pdb", "TEST/stdout.log",
                                 "TEST/dock_config.json", "executed_codes.txt", "observation_manifest.txt"}) {
        SCOPED_TRACE(artifact);
        const auto path = out / artifact;
        const auto original = read(path);
        ASSERT_FALSE(original.empty());
        std::ofstream(path) << "pdb_id,native_pose_seeded,success\nOTHR,1,1\n";
        EXPECT_THROW(execute(), std::runtime_error);
        EXPECT_EQ(read(out / "RUN_RECEIPT.json"), receipt);
        EXPECT_NE(read(path), original);
        std::ofstream(path) << original;
    }
    EXPECT_EQ(read(base / "launches"), "run\n");
}

TEST_F(DatasetRunnerEvidence, RejectsUnreceiptedLegacyEvidenceAndDuplicateIds) {
    fs::create_directories(out / "TEST");
    std::ofstream(out / "TEST/result.csv") << "pdb_id,success,num_poses\nTEST,1,17\n";
    EXPECT_THROW(execute(), std::runtime_error);
    EXPECT_FALSE(fs::exists(out / "RUN_RECEIPT.json"));
    EXPECT_FALSE(fs::exists(out / "executed_codes.txt"));
    DatasetRunner runner((base / "cache").string());
    auto other = entry;
    other.pdb_id = "test";
    EXPECT_THROW(runner.run({entry, other}, config), std::invalid_argument);
}

TEST_F(DatasetRunnerEvidence, BlockedCsvCannotCertifyCompletionOrResume) {
    env("DATASET_TEST_CASE", "blockcsv");
    const auto report = execute();
    const auto& result = report.results.front();
    EXPECT_EQ(result.docking_exit_code, 0);
    EXPECT_TRUE(result.docking_completed);
    EXPECT_TRUE(result.evidence_write_failed);
    EXPECT_FALSE(result.claim_ready);
    EXPECT_EQ(benchmark_runtime_exit_code(report), 2);
    EXPECT_FALSE(fs::exists(out / "TEST/completed.sha256"));
    env("DATASET_TEST_CASE", "normal");
    EXPECT_EQ(benchmark_runtime_exit_code(execute()), 0);
    EXPECT_EQ(read(base / "launches"), "run\nrun\n");
}

TEST_F(DatasetRunnerEvidence, ExactRestartCoverageAndReplayIgnoreAnUnrelatedDirectory) {
    env("FLEXAIDDS_RESTARTS", "2");
    for (const auto* name : {"normal", "missing", "duplicate", "parallel"}) {
        SCOPED_TRACE(name);
        const std::string scenario(name);
        env("DATASET_TEST_CASE", name);
        env("FLEXAIDDS_PARALLEL_RESTARTS", scenario == "parallel" ? "1" : "0");
        config.output_dir = (base / name).string();
        const auto dir = base / name / "TEST";
        const auto fresh = execute();
        ASSERT_EQ(benchmark_runtime_exit_code(fresh), 0);
        const auto& result = fresh.results.front();
        const bool complete = scenario == "normal" || scenario == "parallel";
        EXPECT_EQ(result.restarts_expected, 2);
        EXPECT_EQ(result.evals_actual, complete ? 1900 : -1);
        EXPECT_EQ(result.evals_subtotal, complete ? 1900 : 1000);
        EXPECT_EQ(result.evals_covered, complete ? 2 : 1);
        EXPECT_TRUE(result.ga_budget_verified);
        EXPECT_EQ(result.protocol_claim_eligible, complete);
        EXPECT_GT(result.thermo_seed, 0);
        const auto records = read(dir / "attempts.csv");
        EXPECT_NE(records.find("1," + std::to_string(result.thermo_seed) + "," +
                               std::to_string(result.thermo_seed) + ",1,0,1,"), std::string::npos);
        const auto launches = read(base / "launches");
        fs::create_directories(dir / "r9");
        std::ofstream(dir / "r9/stdout.log") << "[EVALS] evals_actual=100000\n";
        const auto replay = execute();
        ASSERT_EQ(benchmark_runtime_exit_code(replay), 0);
        EXPECT_EQ(replay.results.front().evals_actual, result.evals_actual);
        EXPECT_EQ(replay.results.front().evals_covered, result.evals_covered);
        EXPECT_EQ(replay.results.front().thermo_seed, result.thermo_seed);
        EXPECT_EQ(read(dir / "attempts.csv"), records);
        EXPECT_EQ(read(base / "launches"), launches);
    }
}

TEST_F(DatasetRunnerEvidence, GrandPartitionFollowsTheElectedRestartOrRemainsUnavailable) {
    env("FLEXAIDDS_RESTARTS", "2");
    for (const auto* name : {"normal", "nogrand"}) {
        config.output_dir = (base / name).string();
        env("DATASET_TEST_CASE", name);
        const auto report = execute();
        ASSERT_EQ(benchmark_runtime_exit_code(report), 0);
        const auto& result = report.results.front();
        EXPECT_EQ(result.num_poses, 2);
        EXPECT_EQ(result.elected_restart, 1);
        EXPECT_EQ(result.thermo_restart, 1);
        EXPECT_FLOAT_EQ(result.search_entropy_proxy, 1);
        EXPECT_EQ(result.has_ensemble_log_Z, std::string(name) == "normal");
        if (result.has_ensemble_log_Z) EXPECT_DOUBLE_EQ(result.ensemble_log_Z, 0);
    }
}
}  // namespace
#endif

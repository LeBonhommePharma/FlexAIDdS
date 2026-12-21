// tests/test_protocol_config.cpp — ProtocolConfig from_env + JSON round-trip
// Apache-2.0 © 2026 Le Bonhomme Pharma

#include <gtest/gtest.h>

#include "EnvFlags.h"
#include "ProtocolConfig.h"
#include "RunReceipt.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unistd.h>

namespace {

// RAII env override that restores the previous value on scope exit.
class ScopedEnv {
public:
    ScopedEnv(const char* name, const char* value) : name_(name) {
        const char* prev = std::getenv(name);
        if (prev) {
            had_prev_ = true;
            prev_ = prev;
        }
        if (value) {
#if defined(_WIN32)
            _putenv_s(name, value);
#else
            setenv(name, value, 1);
#endif
        } else {
#if defined(_WIN32)
            _putenv_s(name, "");
#else
            unsetenv(name);
#endif
        }
    }

    ~ScopedEnv() {
#if defined(_WIN32)
        if (had_prev_) _putenv_s(name_.c_str(), prev_.c_str());
        else _putenv_s(name_.c_str(), "");
#else
        if (had_prev_) setenv(name_.c_str(), prev_.c_str(), 1);
        else unsetenv(name_.c_str());
#endif
    }

    ScopedEnv(const ScopedEnv&) = delete;
    ScopedEnv& operator=(const ScopedEnv&) = delete;

private:
    std::string name_;
    std::string prev_;
    bool had_prev_{false};
};

// Clear the knobs ProtocolConfig::from_env() reads so tests are hermetic.
struct ClearProtocolEnv {
    ClearProtocolEnv()
        : seed_base("FLEXAIDDS_SEED_BASE", nullptr)
        , restarts("FLEXAIDDS_RESTARTS", nullptr)
        , parallel("FLEXAIDDS_PARALLEL_RESTARTS", nullptr)
        , max_conc("FLEXAIDDS_MAX_CONCURRENT_RESTARTS", nullptr)
        , vct_r0("FLEXAIDDS_VCT_R0", nullptr)
        , vct_norm("FLEXAIDDS_VCT_NORM", nullptr)
        , vct_ew("FLEXAIDDS_VCT_ENTROPY_WEIGHT", nullptr)
        , sharing("FLEXAIDDS_SHARING_ALPHA", nullptr)
        , boom("FLEXAIDDS_BOOM_FRAC", nullptr)
        , n_elite("FLEXAIDDS_N_ELITE", nullptr)
        , shannon("FLEXAIDDS_USE_SHANNON", nullptr)
        , fitness_model("FLEXAIDDS_FITNESS_MODEL", nullptr)
        , thermo("FLEXAIDDS_THERMO", nullptr)
        , t_eff("FLEXAIDDS_T_EFF", nullptr)
        , tencom("FLEXAIDDS_TENCOM_SCALE", nullptr)
        , data_dir("FLEXAIDDS_DATA_DIR", nullptr)
        , oracle_dir("FLEXAIDDS_ORACLE_SITE_DIR", nullptr)
        , oracle_site("FLEXAIDDS_ORACLE_SITE", nullptr)
        , cleft("FLEXAIDDS_CLEFT_SPHERE_FILE", nullptr)
        , cf_win("FLEXAIDDS_CF_WINDOW_SELECTOR", nullptr)
        , cluster("FLEXAIDDS_CLUSTER_MEMBER_EMIT", nullptr)
        , seed_elit("FLEXAIDDS_SEED_ELITISM", nullptr)
        , seed_delta("FLEXAIDDS_SEED_ELITISM_DELTA_CF", nullptr)
        , freqsel("FLEXAIDDS_FREQSEL", nullptr)
        , freq_a("FLEXAIDDS_FREQSEL_ALPHA", nullptr)
        , freq_r("FLEXAIDDS_FREQSEL_RMSD", nullptr)
        , consensus("FLEXAIDDS_CONSENSUS_SCORER", nullptr)
        , cl_spread("FLEXAIDDS_CLUSTER_SPREAD_MAX", nullptr)
        , cl_popfrac("FLEXAIDDS_CLUSTER_POP_MIN_FRACTION", nullptr)
        , cl_ctau("FLEXAIDDS_CLUSTER_CONSENSUS_TAU", nullptr)
        , cl_ck("FLEXAIDDS_CLUSTER_CONSENSUS_K", nullptr)
        , cl_prad("FLEXAIDDS_CLUSTER_POCKET_RADIUS", nullptr)
        , hvib("FLEXAIDDS_HVIB", nullptr)
        , ring("FLEXAIDDS_RING_FLEX", nullptr)
        , eval_scale("FLEXAIDDS_EVAL_SCALE_DIHEDRAL", nullptr)
        , budget("FLEXAIDDS_BUDGET_SCALE", nullptr)
        , fine("FLEXAIDDS_FINE_GRID", nullptr)
        , multi("FLEXAIDDS_MULTI_CLEFT", nullptr)
        , cognate("FLEXAIDDS_COGNATE_SITE", nullptr)
        , score_n("FLEXAIDDS_SCORE_NATIVE", nullptr)
        , native_o("FLEXAIDDS_NATIVE_ONLY", nullptr)
        , use_dp("FLEXAIDDS_USE_DP", nullptr)
        , ignore("FLEXAIDDS_IGNORE_CACHE", nullptr)
        , thermo_csv("FLEXAIDDS_THERMO_CSV", nullptr)
        , hbond("FLEXAIDDS_HBOND_WEIGHT", nullptr)
        , no_sec("FLEXAIDDS_NO_SEC", nullptr)
        , bench("FLEXAIDDS_BENCHMARK", nullptr)
        , t_hot("FLEXAIDDS_T_HOT", nullptr)
        , instream("FLEXAIDDS_INSTREAM_INTERVAL", nullptr)
        , chain("FLEXAIDDS_CHAIN_NORM", nullptr)
        , smfree("FLEXAIDDS_SMFREE_REQUIRE_T", nullptr)
        , force_cf("FLEXAIDDS_FORCE_CF_RANK_EMISSION", nullptr)
        , classic("FLEXAIDDS_CLASSIC_ENTROPY_RANKING", nullptr)
        , ent_w("FLEXAIDDS_ENTROPY_WEIGHT", nullptr)
        , div_m("FLEXAIDDS_DIVERSITY_MONITORING", nullptr)
        , elect_shannon("FLEXAIDDS_ELECTION_SHANNON_F", nullptr)
        , elect_softbeta("FLEXAIDDS_SOFTBETA_ELECTION", nullptr)
        , elect_legacy_zh("FLEXAIDDS_ELECTION_LEGACY_ZH", nullptr)
        , elect_soft_t("FLEXAIDDS_ELECTION_SOFT_T", nullptr)
        , elect_v135("FLEXAIDDS_ELECTION_V135", nullptr)
        , elect_tau("FLEXAIDDS_ELECTION_SCORE_TAU", nullptr)
        , elect_sing("FLEXAIDDS_ELECTION_INCLUDE_SINGLETONS", nullptr)
        , dsvib("FLEXAIDDS_DSVIB", nullptr) {}

    ScopedEnv seed_base, restarts, parallel, max_conc, vct_r0, vct_norm, vct_ew,
              sharing, boom, n_elite, shannon, fitness_model, thermo, t_eff, tencom,
              data_dir, oracle_dir, oracle_site, cleft, cf_win, cluster,
              seed_elit, seed_delta, freqsel, freq_a, freq_r, consensus,
              cl_spread, cl_popfrac, cl_ctau, cl_ck, cl_prad,
              hvib, ring, eval_scale, budget, fine, multi, cognate, score_n,
              native_o, use_dp, ignore, thermo_csv, hbond, no_sec, bench,
              t_hot, instream, chain, smfree, force_cf, classic, ent_w, div_m,
              elect_shannon, elect_softbeta, elect_legacy_zh, elect_soft_t,
              elect_v135, elect_tau, elect_sing, dsvib;
};

}  // namespace

TEST(ProtocolConfig, DefaultsMatchHistoricalFallbacks) {
    ClearProtocolEnv clear;
    const auto d = flexaids::ProtocolConfig::defaults();
    const auto e = flexaids::ProtocolConfig::from_env();

    EXPECT_EQ(e.seed_base, d.seed_base);
    EXPECT_EQ(e.restarts, 5);
    EXPECT_TRUE(e.parallel_restarts);  // restarts default 5 > 1
    EXPECT_DOUBLE_EQ(e.vct_r0, 7.0);
    EXPECT_FALSE(e.vct_normalize_contacts);
    EXPECT_DOUBLE_EQ(e.vct_entropy_weight, 0.0);
    EXPECT_FALSE(e.sharing_alpha.has_value());
    EXPECT_FALSE(e.boom_frac.has_value());
    EXPECT_EQ(e.n_elite, 1);
    EXPECT_FALSE(e.use_shannon);
    EXPECT_EQ(e.fitness_model, "SMFREE");
    EXPECT_FALSE(e.thermo_enabled);
    EXPECT_FALSE(e.dsvib_mode);
    EXPECT_FLOAT_EQ(e.t_eff, 0.596f);
    EXPECT_FLOAT_EQ(e.tencom_scale, 1.0f);
    EXPECT_TRUE(e.data_dir.empty());
    EXPECT_FALSE(e.cf_window_selector);
    EXPECT_FALSE(e.cluster_member_emit);
    EXPECT_DOUBLE_EQ(e.hbond_weight, -2.5);

    // Chunk 2 defaults
    EXPECT_TRUE(e.seed_elitism);
    EXPECT_DOUBLE_EQ(e.seed_elitism_delta_cf, 10.0);
    EXPECT_FALSE(e.freqsel);
    EXPECT_DOUBLE_EQ(e.freqsel_alpha, 12.0);
    EXPECT_FLOAT_EQ(e.freqsel_rmsd, 1.5f);
    // Two-gate spread guard must default to a no-op: the single-gate version
    // (d7ef67380) shipped a 15 Å default and cost 64/85 Astex targets.
    EXPECT_FLOAT_EQ(e.cluster_spread_max, 0.0f);
    EXPECT_FLOAT_EQ(e.cluster_pop_min_fraction, 0.35f);
    EXPECT_FLOAT_EQ(e.cluster_consensus_tau, 2.0f);
    EXPECT_EQ(e.cluster_consensus_k, 3);
    EXPECT_FLOAT_EQ(e.cluster_pocket_radius, 0.0f);
    EXPECT_FALSE(e.consensus_scorer);
    EXPECT_FALSE(e.election_v135);
    EXPECT_DOUBLE_EQ(e.election_score_tau, 0.0);
    EXPECT_FALSE(e.election_include_singletons);
    EXPECT_FALSE(e.election_shannon_free_energy);  // OFF until Astex pilot
    EXPECT_DOUBLE_EQ(e.election_soft_T, 0.0);
    EXPECT_TRUE(e.hvib_enabled);
    EXPECT_FALSE(e.ring_flex);
    EXPECT_EQ(e.eval_scale_dihedral, 1);
    EXPECT_TRUE(e.budget_scale);
    EXPECT_FALSE(e.fine_grid);
    EXPECT_EQ(e.multi_cleft, 0);
    EXPECT_FALSE(e.cognate_site);
    EXPECT_FALSE(e.score_native);
    EXPECT_FALSE(e.native_only);
    EXPECT_FALSE(e.use_dp);
    EXPECT_FALSE(e.ignore_cache);
    EXPECT_FALSE(e.thermo_csv);
    EXPECT_FALSE(e.no_sec);
    EXPECT_FALSE(e.benchmark_mode);
    EXPECT_DOUBLE_EQ(e.t_hot, 0.0);
    EXPECT_EQ(e.instream_interval, 0);
    EXPECT_FALSE(e.chain_norm);
    EXPECT_FALSE(e.smfree_require_t);

    // Chunk 3 defaults (optional ranking/ablation knobs)
    EXPECT_FALSE(e.n_elite_set);
    EXPECT_FALSE(e.vct_entropy_weight_set);
    EXPECT_FALSE(e.force_cf_rank_emission.has_value());
    EXPECT_FALSE(e.classic_entropy_ranking.has_value());
    EXPECT_FALSE(e.entropy_weight.has_value());
    EXPECT_FALSE(e.diversity_monitoring.has_value());

    EXPECT_DOUBLE_EQ(e.effective_sharing_alpha(1000, 1000), 4.0);
    EXPECT_DOUBLE_EQ(e.effective_sharing_alpha(1000, 2000), 2.0);
    EXPECT_DOUBLE_EQ(e.effective_boom_frac(), 1.0);
}

TEST(ProtocolConfig, FromEnvOverridesKeyVars) {
    ClearProtocolEnv clear;
    ScopedEnv seed("FLEXAIDDS_SEED_BASE", "42");
    ScopedEnv restarts("FLEXAIDDS_RESTARTS", "3");
    ScopedEnv vct("FLEXAIDDS_VCT_R0", "5.5");
    ScopedEnv alpha("FLEXAIDDS_SHARING_ALPHA", "2.5");
    ScopedEnv elite("FLEXAIDDS_N_ELITE", "4");
    ScopedEnv data("FLEXAIDDS_DATA_DIR", "/tmp/flexaidds-data");
    ScopedEnv hbond("FLEXAIDDS_HBOND_WEIGHT", "-3.1");

    const auto cfg = flexaids::ProtocolConfig::from_env();
    EXPECT_EQ(cfg.seed_base, 42u);
    EXPECT_EQ(cfg.restarts, 3);
    EXPECT_DOUBLE_EQ(cfg.vct_r0, 5.5);
    ASSERT_TRUE(cfg.sharing_alpha.has_value());
    EXPECT_DOUBLE_EQ(*cfg.sharing_alpha, 2.5);
    EXPECT_DOUBLE_EQ(cfg.effective_sharing_alpha(1000, 2000), 2.5);
    EXPECT_EQ(cfg.n_elite, 4);
    EXPECT_TRUE(cfg.n_elite_set);
    EXPECT_EQ(cfg.data_dir, "/tmp/flexaidds-data");
    EXPECT_DOUBLE_EQ(cfg.hbond_weight, -3.1);
}

TEST(ProtocolConfig, PresenceFlagsAndParallelRestarts) {
    ClearProtocolEnv clear;
    ScopedEnv norm("FLEXAIDDS_VCT_NORM", "1");
    ScopedEnv shannon("FLEXAIDDS_USE_SHANNON", "1");
    ScopedEnv thermo("FLEXAIDDS_THERMO", "1");
    ScopedEnv teff("FLEXAIDDS_T_EFF", "0.8");
    ScopedEnv tscale("FLEXAIDDS_TENCOM_SCALE", "1.5");
    ScopedEnv cf("FLEXAIDDS_CF_WINDOW_SELECTOR", "1");
    ScopedEnv cl("FLEXAIDDS_CLUSTER_MEMBER_EMIT", "0");
    ScopedEnv restarts("FLEXAIDDS_RESTARTS", "1");
    ScopedEnv par("FLEXAIDDS_PARALLEL_RESTARTS", "1");

    const auto cfg = flexaids::ProtocolConfig::from_env();
    EXPECT_TRUE(cfg.vct_normalize_contacts);
    EXPECT_TRUE(cfg.use_shannon);
    EXPECT_TRUE(cfg.thermo_enabled);
    EXPECT_FLOAT_EQ(cfg.t_eff, 0.8f);
    EXPECT_FLOAT_EQ(cfg.tencom_scale, 1.5f);
    EXPECT_TRUE(cfg.cf_window_selector);
    EXPECT_FALSE(cfg.cluster_member_emit);
    EXPECT_EQ(cfg.restarts, 1);
    // Explicit parallel=1 but restarts==1 → parallel stays false.
    EXPECT_FALSE(cfg.parallel_restarts);
    EXPECT_TRUE(cfg.parallel_restarts_explicit);
}

TEST(ProtocolConfig, FitnessModelFromEnv) {
    // Unset / empty → SMFREE (DatasetRunner historical hardcode; bit-identical default).
    {
        ClearProtocolEnv clear;
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().fitness_model, "SMFREE");
        EXPECT_EQ(flexaids::ProtocolConfig::defaults().fitness_model, "SMFREE");
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv empty("FLEXAIDDS_FITNESS_MODEL", "");
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().fitness_model, "SMFREE");
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv pshare("FLEXAIDDS_FITNESS_MODEL", "PSHARE");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_EQ(cfg.fitness_model, "PSHARE");
        EXPECT_NE(cfg.to_json().find("\"fitness_model\":\"PSHARE\""), std::string::npos);
        const auto round = flexaids::ProtocolConfig::from_json(cfg.to_json());
        EXPECT_EQ(round.fitness_model, "PSHARE");
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv smfree("FLEXAIDDS_FITNESS_MODEL", "SMFREE");
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().fitness_model, "SMFREE");
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv typo("FLEXAIDDS_FITNESS_MODEL", "LINEAR");
        EXPECT_THROW(flexaids::ProtocolConfig::from_env(), std::runtime_error);
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv typo("FLEXAIDDS_FITNESS_MODEL", "pshare");
        EXPECT_THROW(flexaids::ProtocolConfig::from_env(), std::runtime_error);
    }
}

TEST(ProtocolConfig, MaxConcurrentRestartsFromEnvAndJsonRoundTrip) {
    {   // Unset → -1 ("auto": derive the cap from the CPU budget).
        ClearProtocolEnv clear;
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().max_concurrent_restarts, -1);
    }
    {   // 0 → unlimited, i.e. the legacy unbounded restart fan-out.
        ClearProtocolEnv clear;
        ScopedEnv mc("FLEXAIDDS_MAX_CONCURRENT_RESTARTS", "0");
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().max_concurrent_restarts, 0);
    }
    {   // Explicit positive cap passes through.
        ClearProtocolEnv clear;
        ScopedEnv mc("FLEXAIDDS_MAX_CONCURRENT_RESTARTS", "3");
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().max_concurrent_restarts, 3);
    }
    {   // Junk negatives normalize to -1 rather than becoming a bogus cap.
        ClearProtocolEnv clear;
        ScopedEnv mc("FLEXAIDDS_MAX_CONCURRENT_RESTARTS", "-7");
        EXPECT_EQ(flexaids::ProtocolConfig::from_env().max_concurrent_restarts, -1);
    }
    {   // Survives the RUN_RECEIPT JSON round-trip (provenance for the knob).
        ClearProtocolEnv clear;
        ScopedEnv mc("FLEXAIDDS_MAX_CONCURRENT_RESTARTS", "2");
        const auto a = flexaids::ProtocolConfig::from_env();
        const std::string json = a.to_json();
        EXPECT_NE(json.find("\"max_concurrent_restarts\":2"), std::string::npos);
        const auto b = flexaids::ProtocolConfig::from_json(json);
        EXPECT_EQ(b.max_concurrent_restarts, a.max_concurrent_restarts);
    }
}

TEST(ProtocolConfig, Chunk2PoseAndBudgetKnobs) {
    ClearProtocolEnv clear;
    ScopedEnv elit("FLEXAIDDS_SEED_ELITISM", "0");
    ScopedEnv delta("FLEXAIDDS_SEED_ELITISM_DELTA_CF", "7.5");
    ScopedEnv freq("FLEXAIDDS_FREQSEL", "1");
    ScopedEnv fa("FLEXAIDDS_FREQSEL_ALPHA", "9.0");
    ScopedEnv fr("FLEXAIDDS_FREQSEL_RMSD", "2.0");
    ScopedEnv ring("FLEXAIDDS_RING_FLEX", "1");
    ScopedEnv eval("FLEXAIDDS_EVAL_SCALE_DIHEDRAL", "off");
    ScopedEnv budget("FLEXAIDDS_BUDGET_SCALE", "0");
    ScopedEnv fine("FLEXAIDDS_FINE_GRID", "1");
    ScopedEnv multi("FLEXAIDDS_MULTI_CLEFT", "8");
    ScopedEnv hvib("FLEXAIDDS_HVIB", "0");
    ScopedEnv cons("FLEXAIDDS_CONSENSUS_SCORER", "1");
    ScopedEnv v135("FLEXAIDDS_ELECTION_V135", "1");
    ScopedEnv hot("FLEXAIDDS_T_HOT", "1500");
    ScopedEnv nosec("FLEXAIDDS_NO_SEC", "1");
    ScopedEnv bench("FLEXAIDDS_BENCHMARK", "1");

    const auto cfg = flexaids::ProtocolConfig::from_env();
    EXPECT_FALSE(cfg.seed_elitism);
    EXPECT_DOUBLE_EQ(cfg.seed_elitism_delta_cf, 7.5);
    EXPECT_TRUE(cfg.freqsel);
    EXPECT_DOUBLE_EQ(cfg.freqsel_alpha, 9.0);
    EXPECT_FLOAT_EQ(cfg.freqsel_rmsd, 2.0f);
    EXPECT_TRUE(cfg.ring_flex);
    EXPECT_EQ(cfg.eval_scale_dihedral, -1);
    EXPECT_FALSE(cfg.budget_scale);
    EXPECT_TRUE(cfg.fine_grid);
    EXPECT_EQ(cfg.multi_cleft, 8);
    EXPECT_FALSE(cfg.hvib_enabled);
    EXPECT_TRUE(cfg.consensus_scorer);
    EXPECT_TRUE(cfg.election_v135);
    EXPECT_DOUBLE_EQ(cfg.election_score_tau, 25.0);  // CF a.u. default under v135
    EXPECT_TRUE(cfg.election_include_singletons);
    EXPECT_DOUBLE_EQ(cfg.t_hot, 1500.0);
    EXPECT_TRUE(cfg.no_sec);
    EXPECT_TRUE(cfg.benchmark_mode);
}

TEST(ProtocolConfig, GuardedSearchControlsAreIndependentAndRoundTrip) {
    ScopedEnv full("FLEXAIDDS_NO_SEC", nullptr);
    ScopedEnv patience("FLEXAIDDS_ADAPTIVE_GENERATIONS", "50");
    ScopedEnv sec_guard("FLEXAIDDS_SEC_GUARD", "yes");
    ScopedEnv rescue_sync("FLEXAIDDS_RESCUE_SYNC", "yes");
    ScopedEnv mutation_31bit("FLEXAIDDS_MUTATION_31BIT", "yes");
    ScopedEnv rng_stream_fix("FLEXAIDDS_RNG_STREAM_FIX", "yes");
    ScopedEnv voronoi_keyed_jitter("FLEXAIDDS_VORONOI_KEYED_JITTER", "yes");
    const auto cfg = flexaids::ProtocolConfig::from_env();
    const auto round = flexaids::ProtocolConfig::from_json(cfg.to_json());
    const auto legacy = flexaids::ProtocolConfig::from_json("{}");
    EXPECT_FALSE(legacy.sec_guard);
    EXPECT_TRUE(round.sec_guard);
    EXPECT_FALSE(legacy.rescue_sync);
    EXPECT_TRUE(round.rescue_sync);
    EXPECT_FALSE(legacy.mutation_31bit);
    EXPECT_TRUE(round.mutation_31bit);
    EXPECT_FALSE(legacy.rng_stream_fix);
    EXPECT_TRUE(round.rng_stream_fix);
    EXPECT_FALSE(legacy.voronoi_keyed_jitter);
    EXPECT_TRUE(round.voronoi_keyed_jitter);
    EXPECT_EQ(round.effective_adaptive_generations(), 50);
    // NO_SEC has always been presence-based, including a literal "0".
    ScopedEnv fixed("FLEXAIDDS_NO_SEC", "0");
    const auto capped = flexaids::ProtocolConfig::from_env();
    EXPECT_TRUE(capped.no_sec);
    EXPECT_EQ(capped.adaptive_generations, 50);
    EXPECT_EQ(capped.effective_adaptive_generations(), 0);
    ScopedEnv no_guard("FLEXAIDDS_SEC_GUARD", "off");
    EXPECT_FALSE(flexaids::ProtocolConfig::from_env().sec_guard);
}

TEST(ProtocolConfig, ElectionV135TauOverride) {
    ClearProtocolEnv clear;
    ScopedEnv v135("FLEXAIDDS_ELECTION_V135", "1");
    ScopedEnv tau("FLEXAIDDS_ELECTION_SCORE_TAU", "40.0");
    ScopedEnv sing("FLEXAIDDS_ELECTION_INCLUDE_SINGLETONS", "0");
    const auto cfg = flexaids::ProtocolConfig::from_env();
    EXPECT_TRUE(cfg.election_v135);
    EXPECT_DOUBLE_EQ(cfg.election_score_tau, 40.0);
    EXPECT_FALSE(cfg.election_include_singletons);
}

// Softβ S1 election default OFF; opt-in via FLEXAIDDS_SOFTBETA_ELECTION=1 or
// FLEXAIDDS_ELECTION_SHANNON_F=1; LEGACY_ZH=1 forces OFF path.
TEST(ProtocolConfig, ElectionShannonDefaultOffOptInAndLegacyZh) {
    {
        ClearProtocolEnv clear;
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_FALSE(cfg.election_shannon_free_energy);
        EXPECT_FALSE(cfg.election_include_singletons);  // not forced when Softβ OFF
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv sh("FLEXAIDDS_ELECTION_SHANNON_F", "1");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_TRUE(cfg.election_shannon_free_energy);
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv sb("FLEXAIDDS_SOFTBETA_ELECTION", "1");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_TRUE(cfg.election_shannon_free_energy);  // preferred alias
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv sb("FLEXAIDDS_SOFTBETA_ELECTION", "0");
        ScopedEnv sh("FLEXAIDDS_ELECTION_SHANNON_F", "1");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_TRUE(cfg.election_shannon_free_energy);  // either ON alias wins
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv sb("FLEXAIDDS_SOFTBETA_ELECTION", "1");
        ScopedEnv zh("FLEXAIDDS_ELECTION_LEGACY_ZH", "1");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_FALSE(cfg.election_shannon_free_energy);  // LEGACY_ZH wins
    }
    {
        ClearProtocolEnv clear;
        ScopedEnv sh("FLEXAIDDS_ELECTION_SHANNON_F", "1");
        ScopedEnv zh("FLEXAIDDS_ELECTION_LEGACY_ZH", "1");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_FALSE(cfg.election_shannon_free_energy);  // LEGACY_ZH wins
    }
    {
        ClearProtocolEnv clear;
        // Missing JSON key must keep default OFF (not coerce to true).
        const auto cfg = flexaids::ProtocolConfig::from_json("{}");
        EXPECT_FALSE(cfg.election_shannon_free_energy);
    }
    {
        ClearProtocolEnv clear;
        const auto cfg =
            flexaids::ProtocolConfig::from_json(
                "{\"election_shannon_free_energy\":true}");
        EXPECT_TRUE(cfg.election_shannon_free_energy);
    }
}

// FLEXAIDDS_ELECTION_SOFT_T=0 (unset) means "resolve at election": dock TEMPER
// first, then 298 fallback. The env knob itself stays 0 in ProtocolConfig.
TEST(ProtocolConfig, ElectionSoftTFromEnv) {
    ClearProtocolEnv clear;
    {
        const auto unset = flexaids::ProtocolConfig::from_env();
        EXPECT_DOUBLE_EQ(unset.election_soft_T, 0.0);
        EXPECT_FALSE(unset.election_shannon_free_energy);  // default OFF (P0.5)
    }
    {
        ScopedEnv soft("FLEXAIDDS_ELECTION_SOFT_T", "21.0");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_DOUBLE_EQ(cfg.election_soft_T, 21.0);
        EXPECT_FALSE(cfg.election_shannon_free_energy);
    }
    {
        ScopedEnv soft("FLEXAIDDS_ELECTION_SOFT_T", "298.15");
        const auto cfg = flexaids::ProtocolConfig::from_env();
        EXPECT_DOUBLE_EQ(cfg.election_soft_T, 298.15);
    }
}

TEST(ProtocolConfig, ElectionSoftTJsonRoundTrip) {
    ClearProtocolEnv clear;
    ScopedEnv soft("FLEXAIDDS_ELECTION_SOFT_T", "21.0");
    const auto a = flexaids::ProtocolConfig::from_env();
    EXPECT_DOUBLE_EQ(a.election_soft_T, 21.0);
    const std::string json = a.to_json();
    EXPECT_NE(json.find("\"election_soft_T\":"), std::string::npos);
    const auto b = flexaids::ProtocolConfig::from_json(json);
    EXPECT_DOUBLE_EQ(b.election_soft_T, 21.0);
}

TEST(ProtocolConfig, JsonRoundTrip) {
    ClearProtocolEnv clear;
    ScopedEnv seed("FLEXAIDDS_SEED_BASE", "99");
    ScopedEnv restarts("FLEXAIDDS_RESTARTS", "7");
    ScopedEnv alpha("FLEXAIDDS_SHARING_ALPHA", "3.25");
    ScopedEnv data("FLEXAIDDS_DATA_DIR", "/opt/share/flexaidds");
    ScopedEnv hot("FLEXAIDDS_T_HOT", "900");
    ScopedEnv multi("FLEXAIDDS_MULTI_CLEFT", "4");

    const auto a = flexaids::ProtocolConfig::from_env();
    const std::string json = a.to_json();
    EXPECT_NE(json.find("\"seed_base\":99"), std::string::npos);
    EXPECT_NE(json.find("\"restarts\":7"), std::string::npos);
    EXPECT_NE(json.find("\"t_hot\":"), std::string::npos);
    EXPECT_NE(json.find("\"multi_cleft\":4"), std::string::npos);

    const auto b = flexaids::ProtocolConfig::from_json(json);
    EXPECT_EQ(b.seed_base, a.seed_base);
    EXPECT_EQ(b.restarts, a.restarts);
    ASSERT_TRUE(b.sharing_alpha.has_value());
    EXPECT_DOUBLE_EQ(*b.sharing_alpha, 3.25);
    EXPECT_EQ(b.data_dir, "/opt/share/flexaidds");
    EXPECT_DOUBLE_EQ(b.t_hot, 900.0);
    EXPECT_EQ(b.multi_cleft, 4);
}

TEST(ProtocolConfig, SpreadGuardEnvAndJsonRoundTrip) {
    ClearProtocolEnv clear;
    ScopedEnv smax("FLEXAIDDS_CLUSTER_SPREAD_MAX", "10.0");
    ScopedEnv frac("FLEXAIDDS_CLUSTER_POP_MIN_FRACTION", "0.25");
    ScopedEnv tau("FLEXAIDDS_CLUSTER_CONSENSUS_TAU", "1.5");
    ScopedEnv k("FLEXAIDDS_CLUSTER_CONSENSUS_K", "4");
    ScopedEnv rad("FLEXAIDDS_CLUSTER_POCKET_RADIUS", "12.0");

    const auto a = flexaids::ProtocolConfig::from_env();
    EXPECT_FLOAT_EQ(a.cluster_spread_max, 10.0f);
    EXPECT_FLOAT_EQ(a.cluster_pop_min_fraction, 0.25f);
    EXPECT_FLOAT_EQ(a.cluster_consensus_tau, 1.5f);
    EXPECT_EQ(a.cluster_consensus_k, 4);
    EXPECT_FLOAT_EQ(a.cluster_pocket_radius, 12.0f);

    const auto b = flexaids::ProtocolConfig::from_json(a.to_json());
    EXPECT_FLOAT_EQ(b.cluster_spread_max, 10.0f);
    EXPECT_FLOAT_EQ(b.cluster_pop_min_fraction, 0.25f);
    EXPECT_FLOAT_EQ(b.cluster_consensus_tau, 1.5f);
    EXPECT_EQ(b.cluster_consensus_k, 4);
    EXPECT_FLOAT_EQ(b.cluster_pocket_radius, 12.0f);
}

TEST(ProtocolConfig, Chunk3RankingAndAblationKnobs) {
    ClearProtocolEnv clear;
    ScopedEnv force("FLEXAIDDS_FORCE_CF_RANK_EMISSION", "1");
    ScopedEnv classic("FLEXAIDDS_CLASSIC_ENTROPY_RANKING", "0");
    ScopedEnv ew("FLEXAIDDS_ENTROPY_WEIGHT", "0.25");
    ScopedEnv div("FLEXAIDDS_DIVERSITY_MONITORING", "0");
    ScopedEnv vctew("FLEXAIDDS_VCT_ENTROPY_WEIGHT", "0.7");
    ScopedEnv elite("FLEXAIDDS_N_ELITE", "3");

    const auto cfg = flexaids::ProtocolConfig::from_env();
    ASSERT_TRUE(cfg.force_cf_rank_emission.has_value());
    EXPECT_TRUE(*cfg.force_cf_rank_emission);
    ASSERT_TRUE(cfg.classic_entropy_ranking.has_value());
    EXPECT_FALSE(*cfg.classic_entropy_ranking);
    ASSERT_TRUE(cfg.entropy_weight.has_value());
    EXPECT_DOUBLE_EQ(*cfg.entropy_weight, 0.25);
    ASSERT_TRUE(cfg.diversity_monitoring.has_value());
    EXPECT_FALSE(*cfg.diversity_monitoring);
    EXPECT_TRUE(cfg.vct_entropy_weight_set);
    EXPECT_DOUBLE_EQ(cfg.vct_entropy_weight, 0.7);
    EXPECT_TRUE(cfg.n_elite_set);
    EXPECT_EQ(cfg.n_elite, 3);
}

TEST(RunReceipt, BuildJsonHasRequiredKeys) {
    ClearProtocolEnv clear;
    flexaids::RunReceiptInput in;
    in.run_id = "unit_test_run";
    in.started_utc = "2026-07-15T00:00:00Z";
    in.output = "/tmp/flexaidds_receipt_test";
    in.dataset = "astex_diverse";
    in.mode = "defined-cleft-redock";
    in.temperature_K = 298.0;
    in.pop = 1000;
    in.gen = 6000;
    in.restarts = 5;
    in.seed_base = 42;
    in.seed_elitism = false;
    in.matrix_path = "/data/MC_st0r5.2_6.dat";
    in.matrix_md5 = "deadbeef";
    in.matrix_sha256 = "cafebabe";
    in.binary_path = "/bin/FlexAIDdS";
    in.binary_sha256 = "0123456789abcdef";
    in.git_commit = "abc123";
    in.protocol = flexaids::ProtocolConfig::from_env();
    in.protocol.seed_base = 42;
    in.protocol.restarts = 5;

    const std::string json = flexaids::build_run_receipt_json(in);
    // Assert against the constant, not a literal. This test hardcoded "1" and
    // went red when 3a4fa608 bumped kRunReceiptSchemaVersion to 2 to add
    // executed_codes / executed_codes_sha256 / dataset_source_*. The Python gate
    // (tests/test_run_receipt_codes.py) reads the constant and rode the bump
    // without edit; this one did not. A literal here checks a number, not the
    // writer -- and the next bump would break it again for no reason.
    EXPECT_NE(json.find("\"schema_version\": "
                        + std::to_string(flexaids::kRunReceiptSchemaVersion)),
              std::string::npos);
    EXPECT_NE(json.find("\"run_id\": \"unit_test_run\""), std::string::npos);
    EXPECT_NE(json.find("\"mode\": \"defined-cleft-redock\""), std::string::npos);
    EXPECT_NE(json.find("\"temperature_K\":"), std::string::npos);
    EXPECT_NE(json.find("\"pop\": 1000"), std::string::npos);
    EXPECT_NE(json.find("\"gen\": 6000"), std::string::npos);
    EXPECT_NE(json.find("\"restarts\": 5"), std::string::npos);
    EXPECT_NE(json.find("\"seed_base\": 42"), std::string::npos);
    EXPECT_NE(json.find("\"seed_elitism\": 0"), std::string::npos);
    EXPECT_NE(json.find("\"matrix_md5\": \"deadbeef\""), std::string::npos);
    EXPECT_NE(json.find("\"matrix_sha256\": \"cafebabe\""), std::string::npos);
    EXPECT_NE(json.find("\"binary_sha256\": \"0123456789abcdef\""), std::string::npos);
    EXPECT_NE(json.find("\"git_commit\": \"abc123\""), std::string::npos);
    EXPECT_NE(json.find("\"protocol_config\":"), std::string::npos);
    EXPECT_NE(json.find("\"seed_base\":42"), std::string::npos);
}

TEST(RunReceipt, WriteReceiptFiles) {
    ClearProtocolEnv clear;
    namespace fs = std::filesystem;
    const auto tmp = fs::temp_directory_path() /
        ("flexaidds_receipt_" + std::to_string(::getpid()));
    fs::create_directories(tmp);

    flexaids::RunReceiptInput in;
    in.run_id = "write_test";
    in.started_utc = flexaids::utc_now_iso8601();
    in.output = tmp.string();
    in.dataset = "smoke";
    in.mode = "autonomous";
    in.temperature_K = 300.0;
    in.pop = 500;
    in.gen = 1000;
    in.restarts = 2;
    in.seed_elitism = true;
    in.protocol = flexaids::ProtocolConfig::defaults();

    ASSERT_TRUE(flexaids::write_run_receipt(tmp.string(), in, true));
    EXPECT_TRUE(fs::exists(tmp / "RUN_RECEIPT.json"));
    EXPECT_TRUE(fs::exists(tmp / "provenance.json"));

    std::ifstream rf(tmp / "RUN_RECEIPT.json");
    std::string body((std::istreambuf_iterator<char>(rf)),
                     std::istreambuf_iterator<char>());
    EXPECT_NE(body.find("\"run_id\": \"write_test\""), std::string::npos);
    EXPECT_NE(body.find("\"protocol_config\":"), std::string::npos);

    fs::remove_all(tmp);
}

// ── FLEXAIDDS_DSVIB gate — regression for the 2026-11-21 fix ────────────────
// The gate was a hand-rolled strcmp in top.cpp against exactly "0", "off" and
// "false", so every OTHER off-spelling enabled the ligand -T*dS_vib term and
// silently changed the objective. The trailing newline is the case that bites
// in practice: FLEXAIDDS_DSVIB=$(cat flag) carries "0\n".

TEST(ProtocolConfig, DsvibGateReadsEveryOffSpellingAsOff) {
    ClearProtocolEnv clear;
    EXPECT_FALSE(flexaids::ProtocolConfig::from_env().dsvib_mode)
        << "unset FLEXAIDDS_DSVIB must reproduce the control arm";

    for (const char* off : {"", "0", "0.0", " 0", "0\n", "0\r\n", "00",
                            "off", "OFF", "Off", "false", "False", "FALSE",
                            "no", "n", "N"}) {
        ScopedEnv g("FLEXAIDDS_DSVIB", off);
        EXPECT_FALSE(flexaids::ProtocolConfig::from_env().dsvib_mode)
            << "FLEXAIDDS_DSVIB=[" << off << "] must read OFF";
    }
}

TEST(ProtocolConfig, DsvibGateStillEnablesOnNumericTruth) {
    ClearProtocolEnv clear;
    for (const char* on : {"1", " 1", "1\n", "1\r\n"}) {
        ScopedEnv g("FLEXAIDDS_DSVIB", on);
        EXPECT_TRUE(flexaids::ProtocolConfig::from_env().dsvib_mode)
            << "FLEXAIDDS_DSVIB=[" << on << "] must read ON";
    }
}

// "2" and "-1" read ON under atoi and read as the DEFAULT under
// flexaids::env_bool, which recognises 0/1 and the words and falls back on
// anything else. That is a deliberate narrowing: the registry
// (flexaidds_flags.cpp) has always parsed this gate with env_bool_str, so
// under atoi the two layers disagreed about "2" exactly as they disagreed
// about "true". They now agree, and they agree on OFF -- the documented
// fallback for an unrecognised value, and the arm every stored run
// reproduces. No script in this repo sets the gate to a bare integer other
// than through $(cat flag), which holds 0 or 1.
TEST(ProtocolConfig, DsvibOddIntegersFallBackToTheDefaultInBothLayers) {
    ClearProtocolEnv clear;
    for (const char* odd : {"2", "-1", "00", "1.0"}) {
        ScopedEnv g("FLEXAIDDS_DSVIB", odd);
        EXPECT_FALSE(flexaids::ProtocolConfig::from_env().dsvib_mode)
            << "FLEXAIDDS_DSVIB=[" << odd << "] must fall back to the default";
        EXPECT_FALSE(flexaids::env_bool("FLEXAIDDS_DSVIB", false))
            << "the registry's parser must agree on [" << odd << "]";
    }
}

// Was DsvibWordTruthyReadsOffByDesign, which pinned atoi's word-blindness as
// the safe direction. It was not safe. FLEXAIDDS_DSVIB is a REGISTERED gate
// and the registry parses it with flexaids::env_bool_str, which reads these
// words as ON -- so FLEXAIDDS_DSVIB=true reported the gate active in the flag
// table while the engine ran the control objective. A disagreement between
// what the record says and what the run did is the exact failure this branch
// exists to close, so the engine now reads the same words.
TEST(ProtocolConfig, DsvibWordTruthyEnablesTheGate) {
    ClearProtocolEnv clear;
    for (const char* word : {"true", "TRUE", "True", "yes", "YES",
                             "on", "ON", " on ", "true\n"}) {
        ScopedEnv g("FLEXAIDDS_DSVIB", word);
        EXPECT_TRUE(flexaids::ProtocolConfig::from_env().dsvib_mode)
            << "FLEXAIDDS_DSVIB=[" << word << "] must read ON";
    }
}

// The guard itself: for every spelling, the engine's view and the flag
// registry's view of this gate must be the SAME. This is the invariant, not
// the particular verdict -- change either parser alone and this fails.
TEST(ProtocolConfig, DsvibEngineAndRegistryAgreeOnEverySpelling) {
    ClearProtocolEnv clear;
    for (const char* v : {"", "0", "1", "2", "-1", "00", " 0", " 1",
                          "0\n", "1\n", "0\r\n", "1\r\n",
                          "off", "OFF", "Off", "false", "FALSE", "no", "N",
                          "true", "TRUE", "yes", "YES", "on", "ON",
                          "1.0", "0.0", "maybe", "junk"}) {
        ScopedEnv g("FLEXAIDDS_DSVIB", v);
        const bool engine = flexaids::ProtocolConfig::from_env().dsvib_mode;
        const bool registry = flexaids::env_bool("FLEXAIDDS_DSVIB", false);
        EXPECT_EQ(engine, registry)
            << "FLEXAIDDS_DSVIB=[" << v << "]: engine says "
            << (engine ? "ON" : "OFF") << ", registry says "
            << (registry ? "ON" : "OFF")
            << " -- the run and its own flag record would disagree";
    }
}

// The receipt has to be able to tell the two arms apart. RunReceipt.cpp
// embeds ProtocolConfig::to_json() verbatim, so a field missing there is a
// field missing from RUN_RECEIPT.json, and an entropy-term run serialised
// identically to a control run.
TEST(ProtocolConfig, DsvibModeSurvivesTheJsonRoundTrip) {
    for (const bool want : {false, true}) {
        flexaids::ProtocolConfig cfg = flexaids::ProtocolConfig::defaults();
        cfg.dsvib_mode = want;
        const std::string js = cfg.to_json();
        EXPECT_NE(js.find("\"dsvib_mode\""), std::string::npos)
            << "dsvib_mode must appear in the serialised protocol";
        EXPECT_EQ(flexaids::ProtocolConfig::from_json(js).dsvib_mode, want);
    }

    // And the two arms must not serialise to the same bytes.
    flexaids::ProtocolConfig off = flexaids::ProtocolConfig::defaults();
    flexaids::ProtocolConfig on = flexaids::ProtocolConfig::defaults();
    on.dsvib_mode = true;
    EXPECT_NE(off.to_json(), on.to_json())
        << "a control run and a -T*dS_vib run must be distinguishable in the "
           "stored receipt";
}

TEST(ProtocolConfig, CoordinateMeasureIsOptInAndCanBeReplayed) {
    ScopedEnv enabled("FLEXAIDDS_SOFTBETA_COORDS", "yes");
    ScopedEnv legacy("FLEXAIDDS_ELECT_LEGACY_ACF", nullptr);
    const auto config = flexaids::ProtocolConfig::from_env();
    EXPECT_TRUE(config.softbeta_coords);
    EXPECT_TRUE(flexaids::ProtocolConfig::from_json(config.to_json()).softbeta_coords);
    EXPECT_FALSE(flexaids::ProtocolConfig::from_json("{}").softbeta_coords);
    ScopedEnv replay("FLEXAIDDS_ELECT_LEGACY_ACF", "1");
    EXPECT_FALSE(flexaids::ProtocolConfig::from_env().softbeta_coords);
}

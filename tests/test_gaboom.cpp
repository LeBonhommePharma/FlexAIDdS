// tests/test_gaboom.cpp
// Unit tests for the Genetic Algorithm engine (gaboom.cpp)
// Tests cover: gene encoding, chromosome operations, sorting, selection,
// crossover, mutation, fitness stats, and adaptive probabilities.
// Apache-2.0 © 2026 Le Bonhomme Pharma

#include <gtest/gtest.h>

// flexaid.h defines E as a macro which conflicts with GoogleTest templates.
// Include gtest first, then our headers.
#include "../LIB/gaboom.h"
#include "../LIB/GaChromosomeStorage.h"
#include "../LIB/GaUniqueness.h"
#include "../LIB/GaSearchGuard.h"
#include "../LIB/ga_diversity.h"
#include "../LIB/GaEliteBuffer.h"
#include "../LIB/GaEvaluationPolicy.h"
#include "../LIB/GaPopulationReceipt.h"
#include "../LIB/RngSeed.h"
#include "../LIB/GAContext.h"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>
#include <algorithm>
#include <numeric>
#include <string>
#include <atomic>
#include <memory>

// ===========================================================================
// HELPERS
// ===========================================================================

namespace {

static constexpr double EPSILON = 1e-6;

// Allocate a simple chromosome array with gene storage.
struct ChromArray {
    std::vector<chromosome> chroms;
    std::vector<std::vector<gene>> gene_store;

    ChromArray(int n, int ng) : chroms(n), gene_store(n, std::vector<gene>(ng)) {
        for (int i = 0; i < n; ++i)
            chroms[i].genes = gene_store[i].data();
    }

    chromosome* data() { return chroms.data(); }
    chromosome& operator[](int i) { return chroms[i]; }
};

} // namespace

TEST(GaStorage, CompactCapacityMatchesTheWriterAndRejectsOverflow) {
    using Storage = flexaids::GaChromosomeStorage;
    EXPECT_EQ(Storage::snapshot_capacity(19, 2000), 0);
    EXPECT_EQ(Storage::snapshot_capacity(20, 2000), 2000);
    EXPECT_EQ(Storage::snapshot_capacity(1000, 2000), 100000);
    EXPECT_EQ(Storage::snapshot_capacity(5000, 2000), 500000);
    EXPECT_EQ(Storage::snapshot_capacity(6857, 2000), 684000);
    EXPECT_EQ(Storage::snapshot_capacity(0, 2), -1);
    EXPECT_EQ(Storage::snapshot_capacity(100, -1), -1);
    const int high = std::numeric_limits<int>::max();
    EXPECT_EQ(Storage::snapshot_capacity(high, high), -1);
    EXPECT_EQ(Storage::allocate(high, high), nullptr);
    EXPECT_EQ(Storage::allocate(0, 3), nullptr);
    EXPECT_EQ(Storage::allocate(1, -1), nullptr);
    GB_Global ga{};
    ga.num_chrom = 10;
    ga.ssnum = 11;
    ga.pbfrac = std::numeric_limits<double>::infinity();
    EXPECT_THROW(flexaids::offspring_count(ga, "STEADY"), FlexAIDException);
    EXPECT_THROW(flexaids::offspring_count(ga, "BOOM"), FlexAIDException);
}

TEST(GaStorage, SortedRecordsKeepIndependentGenesAndRingMetadata) {
    using Storage = flexaids::GaChromosomeStorage;
    for (int generations : {1, 4}) {
        Storage owner;
        owner.population = Storage::allocate(40, 3);
        owner.snapshots = Storage::allocate(Storage::snapshot_capacity(40, 4), 3);
        ASSERT_NE(owner.population, nullptr);
        ASSERT_NE(owner.snapshots, nullptr);
        for (int gen = 0; gen < generations; ++gen) {
            for (int i = 0; i < 2; ++i) {
                auto& c = owner.population[i];
                c.evalue = 2 * gen + i;
                c.genes[2] = {int32_t(c.evalue), c.evalue};
                c.ring_phases[0] = static_cast<float>(c.evalue);
            }
            save_snapshot(owner.snapshots + 2 * gen, owner.population, 2, 3);
        }
        owner.population[0].genes[2].to_ic = -99.0;
        const int written = 2 * generations;
        swap_chrom(&owner.snapshots[0], &owner.snapshots[written - 1]);
        QuickSort(owner.snapshots, 0, written - 1, true);
        for (int i = 0; i < written; ++i) {
            EXPECT_EQ(owner.snapshots[i].genes[2].to_ic, i);
            EXPECT_EQ(owner.snapshots[i].genes[2].to_int32, i);
            EXPECT_EQ(owner.snapshots[i].ring_phases[0], i);
        }
    }
}

// ===========================================================================
// RANDOM NUMBER HELPERS (deterministic overload)
// ===========================================================================

TEST(RandomDouble_Deterministic, ZeroMapsToZero) {
    EXPECT_DOUBLE_EQ(RandomDouble(static_cast<int32_t>(0)), 0.0);
}

TEST(RandomDouble_Deterministic, MaxMapsToJustBelowOne) {
    double v = RandomDouble(MAX_RANDOM_VALUE);
    EXPECT_GT(v, 0.99);
    EXPECT_LT(v, 1.0);
}

TEST(RandomDouble_Deterministic, MidpointMapsCorrectly) {
    int32_t mid = MAX_RANDOM_VALUE / 2;
    double v = RandomDouble(mid);
    EXPECT_NEAR(v, 0.5, 0.01);
}

TEST(RandomInt_Test, ZeroFractionGivesZero) {
    EXPECT_EQ(RandomInt(0.0), 0);
}

TEST(RandomInt_Test, OneFractionGivesRandMaxPlusOne) {
    int v = RandomInt(1.0);
    // float→int conversion of RAND_MAX+1.0 saturates to RAND_MAX on ARM (Apple Silicon)
    EXPECT_EQ(v, RAND_MAX);
}

// ===========================================================================
// GENE ENCODING / DECODING
// ===========================================================================

class GeneEncodingTest : public ::testing::Test {
protected:
    genlim gl;

    void SetUp() override {
        // Simple gene limits: range [0, 10] with step 1.0
        gl.min = 0.0;
        gl.max = 10.0;
        gl.del = 1.0;
        gl.nbin = 11;               // 11 discrete values: 0,1,...,10
        gl.bin = 1.0 / 11.0;        // probability per bin
        gl.map = 0;
    }
};

TEST_F(GeneEncodingTest, GeneToICReturnsValueInRange) {
    // Test multiple gene values → IC should be within [min, max]
    const int64_t step = static_cast<int64_t>(MAX_RANDOM_VALUE) / 100;
    for (int64_t g = 0; g < MAX_RANDOM_VALUE; g += step) {
        double ic = genetoic(&gl, static_cast<int32_t>(g));
        EXPECT_GE(ic, gl.min - EPSILON);
        EXPECT_LE(ic, gl.max + EPSILON);
    }
}

TEST_F(GeneEncodingTest, ICToGeneRoundTripsApproximately) {
    // Convert IC → gene → IC; result should be close to a discrete bin
    double ic = 5.0;
    int32_t g = ictogene(&gl, ic);
    double ic2 = genetoic(&gl, g);
    // Should map to a valid discrete value
    EXPECT_GE(ic2, gl.min - EPSILON);
    EXPECT_LE(ic2, gl.max + EPSILON);
    // Should be within one bin width of original
    EXPECT_NEAR(ic2, ic, gl.del + EPSILON);
}

TEST_F(GeneEncodingTest, BoundaryMinIC) {
    double ic = 0.0;
    int32_t g = ictogene(&gl, ic);
    double ic2 = genetoic(&gl, g);
    // Round-trip should land within the gene limits range
    EXPECT_GE(ic2, gl.min - EPSILON);
    EXPECT_LE(ic2, gl.max + EPSILON);
}

TEST_F(GeneEncodingTest, BoundaryMaxIC) {
    double ic = 10.0;
    int32_t g = ictogene(&gl, ic);
    double ic2 = genetoic(&gl, g);
    // Round-trip should land within the gene limits range
    EXPECT_GE(ic2, gl.min - EPSILON);
    EXPECT_LE(ic2, gl.max + EPSILON);
}

TEST_F(GeneEncodingTest, OneBinGeneStepChangesDecodedIC) {
    // G4.3 premise: step of size ~2^31/nbin in gene int space moves phenotype.
    const int32_t g0 = ictogene(&gl, 5.0);
    const int32_t step = static_cast<int32_t>(std::max(
        1.0, std::floor((static_cast<double>(MAX_RANDOM_VALUE) + 1.0) / gl.nbin)));
    int32_t g1 = g0 + step;
    if (g1 > MAX_RANDOM_VALUE) g1 = g0 - step;
    ASSERT_NE(g0, g1);
    const double ic0 = genetoic(&gl, g0);
    const double ic1 = genetoic(&gl, g1);
    EXPECT_NE(ic0, ic1);
}

TEST(MutationGranular, EnvOnWithGeneLimAppliesBinStep) {
    // Drive shipped mutate(..., gene_lim) with FLEXAIDDS_MUTATION_GRANULAR=1.
    // High mut_rate so gene is almost always selected; mid-range gene so ±step stays in range.
    ASSERT_EQ(setenv("FLEXAIDDS_MUTATION_GRANULAR", "1", 1), 0);
    genlim gl{};
    gl.min = 0.0;
    gl.max = 10.0;
    gl.del = 1.0;
    gl.nbin = 11.0;
    gl.bin = 1.0 / 11.0;
    gl.map = 0;

    gene g{};
    g.to_int32 = ictogene(&gl, 5.0);
    const int32_t before = g.to_int32;
    const double ic_before = genetoic(&gl, before);

    // Force many attempts; mut_rate=1.0 always fires.
    bool changed = false;
    for (int trial = 0; trial < 20; ++trial) {
        g.to_int32 = before;
        mutate(&g, 1, /*mut_rate=*/1.0, &gl);
        if (g.to_int32 != before) {
            changed = true;
            const double ic_after = genetoic(&gl, g.to_int32);
            // Phenotype must move by at least one bin width (allow float noise).
            EXPECT_GE(std::fabs(ic_after - ic_before), gl.del - 1e-6);
            break;
        }
    }
    EXPECT_TRUE(changed) << "granular mutate with mut_rate=1 never changed gene";
    unsetenv("FLEXAIDDS_MUTATION_GRANULAR");
}

TEST(MutationGranular, EnvOffKeepsClassicBitflipApi) {
    unsetenv("FLEXAIDDS_MUTATION_GRANULAR");
    gene g{};
    g.to_int32 = 123456789;
    // Classic path (null gene_lim) must still compile and run.
    mutate(&g, 1, 0.0, nullptr);
    EXPECT_EQ(g.to_int32, 123456789);
}

// ===========================================================================
// CHROMOSOME OPERATIONS
// ===========================================================================

TEST(CopyChrom, CopiesAllFields) {
    gene src_genes[3] = {{100, 1.5}, {200, 2.5}, {300, 3.5}};
    gene dst_genes[3] = {};

    chromosome src{}, dst{};
    src.genes = src_genes;
    dst.genes = dst_genes;

    src.evalue = -10.0;
    src.app_evalue = -9.5;
    src.fitnes = 42.0;
    src.status = 'n';
    src.cf.com = 1.0; src.cf.con = 2.0; src.cf.wal = 3.0;
    src.cf.sas = 4.0; src.cf.totsas = 5.0; src.cf.rclash = 0;

    copy_chrom(&dst, &src, 3);

    EXPECT_DOUBLE_EQ(dst.evalue, -10.0);
    EXPECT_DOUBLE_EQ(dst.app_evalue, -9.5);
    EXPECT_DOUBLE_EQ(dst.fitnes, 42.0);
    EXPECT_EQ(dst.status, 'n');
    EXPECT_DOUBLE_EQ(dst.cf.com, 1.0);

    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(dst.genes[i].to_int32, src.genes[i].to_int32);
        EXPECT_DOUBLE_EQ(dst.genes[i].to_ic, src.genes[i].to_ic);
    }
}

TEST(GaElitism, RestoresCachedScoreWithOwnedGenesAndEveryRingField) {
    ChromArray population(3, 2);
    auto full_state_score = [](const chromosome& c) {
        return c.genes[0].to_ic + 2.0 * c.genes[1].to_ic +
               c.ring_phases[0] + 10.0 * c.ring_six[0] + 100.0 * c.ring_five[0];
    };
    for (int i = 0; i < 3; ++i) {
        auto& c = population[i];
        c.genes[0] = {i + 10, static_cast<double>(i)};
        c.genes[1] = {i + 20, static_cast<double>(i + 1)};
        c.ring_phases[0] = 20.0f + 100.0f * i;
        c.ring_six[0] = i + 1;
        c.ring_five[0] = i + 1;
        c.ring_phases[MAX_RING_FLEX - 1] = 71.0f + i;
        c.ring_six[MAX_RING_FLEX - 1] = i + 2;
        c.ring_five[MAX_RING_FLEX - 1] = i + 3;
        c.evalue = c.cf.com = full_state_score(c);
        c.app_evalue = c.evalue - 1.0;
        c.status = 'n';
    }
    const chromosome elite = population[0];
    const gene elite_genes[] = {population[0].genes[0], population[0].genes[1]};
    gene* const destination_storage = population[2].genes;
    flexaids::GaEliteBuffer saved(1, 2);
    saved.capture(population.data(), 3);
    // Reproduction destroys the original elite's storage and leaves the worst
    // destination with a different pucker. The actual GA restore must own both.
    population[0].genes[0].to_ic = 999.0;
    population[0].ring_phases[0] = 359.0f;
    population[2].fitnes = population[2].free_energy = population[2].boltzmann_weight = 9.0;
    saved.restore(population.data(), 3);
    const auto& restored = population[2];
    EXPECT_EQ(restored.genes, destination_storage);
    EXPECT_NE(restored.genes, population[0].genes);
    EXPECT_EQ(restored.genes[0].to_int32, elite_genes[0].to_int32);
    EXPECT_DOUBLE_EQ(restored.genes[0].to_ic, elite_genes[0].to_ic);
    EXPECT_DOUBLE_EQ(restored.genes[1].to_ic, elite_genes[1].to_ic);
    EXPECT_EQ(std::memcmp(restored.ring_phases, elite.ring_phases, sizeof(elite.ring_phases)), 0);
    EXPECT_EQ(std::memcmp(restored.ring_six, elite.ring_six, sizeof(elite.ring_six)), 0);
    EXPECT_EQ(std::memcmp(restored.ring_five, elite.ring_five, sizeof(elite.ring_five)), 0);
    EXPECT_DOUBLE_EQ(restored.evalue, full_state_score(restored));
    EXPECT_DOUBLE_EQ(restored.cf.com, restored.evalue);
    EXPECT_DOUBLE_EQ(restored.app_evalue, elite.app_evalue);
    EXPECT_EQ(restored.status, 'n');
    EXPECT_DOUBLE_EQ(restored.fitnes, 0.0);
    EXPECT_DOUBLE_EQ(restored.free_energy, 0.0);
    EXPECT_DOUBLE_EQ(restored.boltzmann_weight, 0.0);
}

TEST(GaElitism, MultipleElitesKeepRankAndDoNotCertifyUnscoredChromosomes) {
    ChromArray population(3, 1);
    for (int i = 0; i < 3; ++i) {
        population[i].evalue = i + 1;
        population[i].genes[0].to_ic = i + 1;
        population[i].status = i == 0 ? 'o' : 'n';
    }
    flexaids::GaEliteBuffer saved(2, 1);
    saved.capture(population.data(), 3);
    for (int i = 0; i < 3; ++i) population[i].evalue = 10 + i;
    saved.restore(population.data(), 3);
    EXPECT_DOUBLE_EQ(population[2].evalue, 1.0);
    EXPECT_DOUBLE_EQ(population[1].evalue, 2.0);
    EXPECT_EQ(population[2].status, 'o');
    EXPECT_EQ(population[1].status, 'n');
    EXPECT_DOUBLE_EQ(population[0].evalue, 10.0);
}

namespace {
class GaScopedEnvironment {
public:
    GaScopedEnvironment(const char* name, const char* value) : name_(name) {
        const char* previous = std::getenv(name);
        existed_ = previous != nullptr;
        if (previous) previous_ = previous;
        set(value);
    }
    ~GaScopedEnvironment() { set(existed_ ? previous_.c_str() : nullptr); }
private:
    void set(const char* value) {
#ifdef _WIN32
        _putenv_s(name_.c_str(), value ? value : "");
#else
        if (value) setenv(name_.c_str(), value, 1);
        else unsetenv(name_.c_str());
#endif
    }
    std::string name_, previous_;
    bool existed_;
};

std::atomic<int> population_target_calls{0};

cfstr population_scheduling_target(FA_Global*, VC_Global*, atom*, resid*,
                                  gridpoint*, int, double* values) {
    ++population_target_calls;
    // Actual production RNG stream: a worker assignment changes this score.
    auto& rng = flexaids_rng::lazy_thread_rng(0x0C0A11ULL);
    cfstr result{};
    result.com = values[0] + std::uniform_real_distribution<double>(0.0, 0.1)(rng);
    return result;
}
}  // namespace

TEST(GaEvaluation, DeterministicGenerationZeroUsesOneActualWorkerAndStableScores) {
    GaScopedEnvironment deterministic("FLEXAID_DETERMINISTIC", "1");
    GaScopedEnvironment cpu("FLEXAIDDS_FORCE_CPU", "1");
    GaScopedEnvironment receipt("FLEXAIDDS_GEN0_RECEIPT", "observer-only-no-file-written");
#ifdef _OPENMP
    const int previous_threads = omp_get_max_threads();
    const int previous_dynamic = omp_get_dynamic();
    omp_set_dynamic(0);
#endif
    std::vector<std::pair<int32_t, double>> baseline;
    for (int requested : {1, 4, 4}) {
#ifdef _OPENMP
        omp_set_num_threads(requested);
#endif
        auto fa = std::make_unique<FA_Global>();
        auto gb = std::make_unique<GB_Global>();
        VC_Global vc{};
        atom atoms[2]{};
        resid residues[2]{};
        OptRes optres[1]{};
        optmap map[1]{};
        map[0].atm = 1;
        fa->atm_cnt = fa->atm_cnt_real = fa->res_cnt = fa->num_optres = fa->ntypes = fa->npar = 1;
        fa->optres = optres;
        fa->map_par = map;
        fa->temperature = 300.0;
        atoms[1].optres = optres;
        gb->num_chrom = 8;
        gb->num_genes = 1;
        gb->duplicates = 1;
        std::strcpy(gb->fitness_model, "LINEAR");
        genlim limits{};
        limits.min = 0.0;
        limits.max = 63.0;
        limits.del = 1.0;
        limits.nbin = 64.0;
        limits.bin = 1.0 / 64.0;
        ChromArray population(gb->num_chrom, 1);
        int draw = 0;
        std::function<int32_t()> dice = [&] { return ictogene(&limits, ++draw); };
        std::unordered_map<size_t, int> duplicates;
        char method[] = "RANDOM";
        char file[] = "";
        population_target_calls = 0;
        flexaids_rng::set_master_seed(12345);
        flexaids::GaPopulationObservation observation;
        populate_chromosomes(fa.get(), gb.get(), &vc, population.data(), &limits,
                             atoms, residues, nullptr, method, population_scheduling_target,
                             file, 0, 0, 0, dice, duplicates);
        EXPECT_EQ(population_target_calls.load(), gb->num_chrom);
        ASSERT_EQ(observation.batches.size(), 1u);
        const auto& batch = observation.batches[0];
        EXPECT_EQ(batch.region, "populate_chromosomes");
        ASSERT_EQ(batch.workers.size(), 1u);
        EXPECT_EQ(batch.workers[0].team_size, 1);
        EXPECT_EQ(batch.workers[0].evaluated_chromosomes, 8u);
        std::vector<std::pair<int32_t, double>> scores;
        for (const auto& c : population.chroms) {
            EXPECT_EQ(c.status, 'n');
            scores.emplace_back(c.genes[0].to_int32, c.evalue);
        }
        if (baseline.empty()) baseline = scores;
        else EXPECT_EQ(scores, baseline) << "requested workers=" << requested;
        for (auto& c : population.chroms) c.status = 'o';
        flexaids_rng::set_master_seed(12345);
        GAContext context;
        calculate_fitness(fa.get(), gb.get(), &vc, population.data(), &limits,
                          atoms, residues, nullptr, gb->fitness_model, gb->num_chrom,
                          0, population_scheduling_target, context);
        EXPECT_EQ(population_target_calls.load(), 2 * gb->num_chrom);
        ASSERT_EQ(observation.batches.size(), 2u);
        EXPECT_EQ(observation.batches[1].region, "calculate_fitness");
        ASSERT_EQ(observation.batches[1].workers.size(), 1u);
        EXPECT_EQ(observation.batches[1].workers[0].team_size, 1);
        EXPECT_EQ(observation.batches[1].workers[0].evaluated_chromosomes, 8u);
        for (int i = 0; i < gb->num_chrom; ++i)
            EXPECT_DOUBLE_EQ(population[i].evalue, baseline[i].second);
    }
#ifdef _OPENMP
    omp_set_num_threads(previous_threads);
    omp_set_dynamic(previous_dynamic);
#endif
}

TEST(GaSearchIntegrity, MutationDomainPreservesDrawOrderAndEliminatesSignCollapse) {
    GaScopedEnvironment coarse("FLEXAIDDS_MUTATION_GRANULAR", "0");
    GaScopedEnvironment classic("FLEXAIDDS_PHENOTYPE_UNIQUE", "0");
    GaScopedEnvironment architecture("FLEXAIDDS_NEW_SEARCH_ARCH", nullptr);
    genlim lim{};
    lim.min = -50;
    lim.max = 49;
    lim.del = 1;
    lim.bin = 0.01;
    lim.nbin = 100;
    std::vector<gene> before(20000);
    std::vector<genlim> limits(before.size(), lim);
    for (int i = 0; i < static_cast<int>(before.size()); ++i)
        before[i].to_int32 = ictogene(&lim, i % 100 - 50.0);
    auto legacy = before;
    auto safe = before;
    double next_draw;
    {
        GaScopedEnvironment arm("FLEXAIDDS_MUTATION_31BIT", "off");
        flexaids_rng::set_master_seed(12345);
        mutate(legacy.data(), static_cast<int>(legacy.size()), 0.05, limits.data());
        next_draw = RandomDouble();
    }
    {
        GaScopedEnvironment arm("FLEXAIDDS_MUTATION_31BIT", "on");
        flexaids_rng::set_master_seed(12345);
        mutate(safe.data(), static_cast<int>(safe.size()), 0.05, limits.data());
        EXPECT_DOUBLE_EQ(RandomDouble(), next_draw);
    }
    int negative = 0, legacy_min = 0, safe_min = 0;
    for (size_t i = 0; i < safe.size(); ++i) {
        EXPECT_GE(safe[i].to_int32, 0);
        EXPECT_EQ(safe[i].to_int32, legacy[i].to_int32 & MAX_RANDOM_VALUE);
        negative += legacy[i].to_int32 < 0;
        legacy_min += genetoic(&lim, legacy[i].to_int32) == lim.min;
        safe_min += genetoic(&lim, safe[i].to_int32) == lim.min;
    }
    EXPECT_GT(negative, 0);
    EXPECT_LT(safe_min, legacy_min);
}

TEST(GaSearchIntegrity, VoronoiFallbackInterleavesWithRealGaDrawsUnderAllFourSettings) {
    GaScopedEnvironment seed("FLEXAID_SEED", "12345");
    for (bool isolated : {false, true}) {
        for (bool keyed : {false, true}) {
            GaScopedEnvironment streams("FLEXAIDDS_RNG_STREAM_FIX", isolated ? "1" : "0");
            GaScopedEnvironment jitter("FLEXAIDDS_VORONOI_KEYED_JITTER", keyed ? "1" : "0");
            flexaids_rng::set_master_seed(12345);
            const double first = RandomDouble();
            const double second = RandomDouble();
            ASSERT_NE(first, second);
            flexaids_rng::set_master_seed(12345);
            EXPECT_DOUBLE_EQ(RandomDouble(), first);
            float coords[3]{1, 2, 3};
            flexaids_rng::apply_voronoi_jitter(coords, 7);
            EXPECT_DOUBLE_EQ(RandomDouble(), isolated || keyed ? second : first);
            const auto id = flexaids_rng::pose_atom_identity(7, 1, 2, 3);
            auto reference = flexaids_rng::make_thread_rng(0x0C0A11ULL);
            std::uniform_real_distribution<float> displacement(-0.005f, 0.005f);
            for (int axis = 0; axis < 3; ++axis) {
                const float offset = keyed ? flexaids_rng::keyed_jitter(id, axis)
                                           : displacement(reference);
                EXPECT_FLOAT_EQ(coords[axis], static_cast<float>(axis + 1) + offset);
            }
        }
    }
    flexaids_rng::set_master_seed(12345); // refresh cached flags after scoped overrides
}

TEST(GaSearchGuard, WideningFullHistogramAndOneDiverseGeneCannotStop) {
    std::vector<double> initial(1000);
    ChromArray population(1000, 4);
    genlim limits[4]{};
    for (auto& limit : limits) limit.max = 19;
    for (int i = 0; i < 1000; ++i) {
        initial[i] = i % 20;
        for (int g = 0; g < 4; ++g)
            population.data()[i].genes[g].to_ic = g == 0 ? i % 20 : 0;
    }
    auto dm = ga_diversity::compute_diversity(population.data(), 1000, 4, limits, 0.3);
    EXPECT_NEAR(dm.allele_entropy, 0.25, 1e-12);
    EXPECT_NEAR(dm.max_gene_entropy, 1, 1e-12);
    EXPECT_TRUE(dm.collapse_detected); // original mean-only gate
    flexaids::GaSearchGuard guard(initial, 5, 0.01);
    std::vector<double> legacy;
    for (int scale = 1; scale <= 5; ++scale) {
        auto current = initial;
        for (double& v : current) v *= scale;
        EXPECT_FALSE(guard.observe(current, 0.0, 0.3));
        EXPECT_NEAR(guard.last().adaptive_h, std::log(20.0), 1e-12);
        legacy.push_back(guard.last().adaptive_h);
    }
    EXPECT_TRUE(shannon_thermo::detect_entropy_plateau(legacy, 5, 0.01));
    EXPECT_DOUBLE_EQ(guard.last().span(), 95.0);
    for (int i = 0; i < 6; ++i)
        EXPECT_FALSE(guard.observe({0,0,0,0}, dm.max_gene_entropy, 0.3));
}

TEST(GaSearchGuard, DilationAndEndpointAgreementDoNotEstablishStability) {
    flexaids::GaSearchGuard guard({0,0,0,100,100,100}, 5, 0.01);
    for (double width : {2., 3., 4., 3., 2.})
        EXPECT_FALSE(guard.observe({0,0,0,width,width,width}, 0, 0.3));
    guard.reset_history();
    for (double width : {1., 1.1, 1.2, 1.3, 1.4})
        EXPECT_FALSE(guard.observe({0,0,0,width,width,width}, 0, 0.3));
    guard.reset_history();
    for (int i = 0; i < 5; ++i)
        EXPECT_EQ(guard.observe({0,0,0,2,2,2}, 0, 0.3), i == 4);
    EXPECT_NEAR(guard.last().fixed_h, 0, 1e-12);
    EXPECT_NEAR(guard.last().adaptive_h, std::log(2.0), 1e-12);
    EXPECT_FALSE(guard.observe({0,0,0,100,100,100}, 0, 0.3));
}

TEST(GaSearchGuard, RequiresUninterruptedFiniteChecksAndHandlesZeroSpread) {
    flexaids::GaSearchGuard guard({1,1,1}, 2, 0.01);
    EXPECT_FALSE(guard.observe({1,1,1}, 0, 0.3));
    EXPECT_FALSE(guard.observe({1,1,std::numeric_limits<double>::quiet_NaN()}, 0, 0.3));
    EXPECT_FALSE(guard.last().valid);
    EXPECT_FALSE(guard.observe({1,1,1}, 0, 0.3));
    EXPECT_TRUE(guard.observe({1,1,1}, 0, 0.3));
    guard.reset_history();
    EXPECT_FALSE(guard.observe({1,1,1}, 0, 0.3));
    EXPECT_FALSE(guard.observe({1,1,2}, 0, 0.3));
    EXPECT_FALSE(guard.observe({}, 0, 0.3));
}

class GaReproduction : public ::testing::Test {
protected:
    GaScopedEnvironment deterministic{"FLEXAID_DETERMINISTIC", "1"};
    GaScopedEnvironment cpu{"FLEXAIDDS_FORCE_CPU", "1"};
    std::unique_ptr<FA_Global> fa = std::make_unique<FA_Global>();
    GB_Global gb{};
    VC_Global vc{};
    atom atoms[2]{};
    resid residues[2]{};
    OptRes optres[1]{};
    optmap map[1]{};
    genlim limit{};
    GAContext context;
    flexaids::GaChromosomeStorage storage;
    std::function<int32_t()> dice = [] { return 0; };
    std::unordered_map<size_t, int> duplicates;

    void SetUp() override {
        map[0].atm = 1;
        fa->atm_cnt = fa->atm_cnt_real = fa->res_cnt = fa->num_optres = fa->ntypes = fa->npar = 1;
        fa->optres = optres;
        fa->map_par = map;
        fa->temperature = 300;
        atoms[1].optres = optres;
        gb.num_chrom = 8;
        gb.num_genes = 1;
        gb.duplicates = 1;
        gb.ssnum = 2;
        std::strcpy(gb.rep_model, "STEADY");
        std::strcpy(gb.fitness_model, "LINEAR");
        limit.max = 63;
        limit.del = 1;
        limit.nbin = 64;
        limit.bin = 1.0 / 64;
        storage.population = storage.allocate(gb.num_chrom + gb.ssnum, 1);
        ASSERT_NE(storage.population, nullptr);
        for (int i = 0; i < gb.num_chrom; ++i) {
            auto& c = storage.population[i];
            c.genes[0] = {ictogene(&limit, i), static_cast<double>(i)};
            c.status = 'n';
            c.evalue = i;
            c.fitnes = gb.num_chrom - i;
        }
        flexaids_rng::set_master_seed(12345);
    }

    void advance() {
        reproduce(fa.get(), &gb, &vc, storage.population, &limit, atoms, residues,
                  nullptr, gb.rep_model, 0, 0, 0, dice, duplicates,
                  population_scheduling_target, context);
    }
};

TEST_F(GaReproduction, ExhaustedLifetimeKeysStopReproductionWithoutRelaxingUniqueness) {
    gb.duplicates = 0;
    for (int i = 0; i < gb.num_chrom; ++i)
        duplicates.emplace(hash_genes(storage.population[i].genes, 1), 1);
    EXPECT_THROW(advance(), FlexAIDException);
    EXPECT_EQ(gb.duplicates, 0);
}

TEST_F(GaReproduction, RepeatedInitializationDrawsCannotStallForever) {
    gb.duplicates = 0;
    char method[] = "RANDOM";
    char file[] = "";
    EXPECT_THROW(populate_chromosomes(fa.get(), &gb, &vc, storage.population, &limit,
                 atoms, residues, nullptr, method, population_scheduling_target,
                 file, 0, 0, 0, dice, duplicates), FlexAIDException);
    EXPECT_EQ(gb.duplicates, 0);
}

TEST_F(GaReproduction, ExactKeysCompareDecodedBinsIncludingNegativeValues) {
    gb.duplicates = 0;
    limit.min = -32;
    limit.max = 31;
    flexaids::GaPhenotypeHistory history;
    flexaids::GaUniqueProposals proposals(duplicates, &history, &limit, gb);
    gene negative{0, -1}, zero{0, 0};
    EXPECT_EQ(hash_genes(&negative, 1), hash_genes(&zero, 1)); // legacy replay
    EXPECT_TRUE(proposals.accept(&negative, 0, "test"));
    EXPECT_TRUE(proposals.accept(&zero, 1, "test"));
    negative.to_int32 = 1;
    EXPECT_FALSE(proposals.accept(&negative, 2, "test"));
    history.clear();
    EXPECT_TRUE(proposals.accept(&negative, 2, "test"));
}

TEST_F(GaReproduction, RescuedGenesAreScoredAndInheritedBeforeAnotherGeneration) {
    std::mt19937 rng(12345);
    auto* pop = storage.population;
    for (int i = 0; i < gb.num_chrom; ++i)
        pop[i].fitnes = -1;
    ga_diversity::catastrophic_mutation(pop, gb.num_chrom, 1, &limit, 0.5, rng);
    for (int i = 0; i < gb.num_chrom; ++i) {
        EXPECT_EQ(pop[i].status, i < 4 ? 'n' : 'r');
        EXPECT_DOUBLE_EQ(genetoic(&limit, pop[i].genes[0].to_int32), pop[i].genes[0].to_ic);
    }
    const auto previous_gen = context.gen_id;
    population_target_calls = 0;
    calculate_fitness(fa.get(), &gb, &vc, pop, &limit, atoms, residues, nullptr,
                      gb.fitness_model, gb.num_chrom, 0, population_scheduling_target,
                      context, /*refresh_selection=*/true);
    EXPECT_EQ(context.gen_id, previous_gen);
    EXPECT_EQ(population_target_calls.load(), 4);
    EXPECT_DOUBLE_EQ(gb.fit_max, 8);
    EXPECT_DOUBLE_EQ(gb.fit_avg, 4.5);
    std::vector<int32_t> parents;
    for (int i = 0; i < gb.num_chrom; ++i) {
        EXPECT_EQ(pop[i].status, 'n');
        EXPECT_DOUBLE_EQ(pop[i].fitnes, gb.num_chrom - i);
        EXPECT_NEAR(pop[i].evalue, pop[i].genes[0].to_ic, 0.101);
        parents.push_back(pop[i].genes[0].to_int32);
    }
    advance(); // crossover and mutation both disabled
    EXPECT_EQ(context.gen_id, previous_gen + 1);
    for (int i = gb.num_chrom; i < gb.num_chrom + gb.ssnum; ++i) {
        const auto& locus = pop[i].genes[0];
        EXPECT_NE(std::find(parents.begin(), parents.end(), locus.to_int32), parents.end());
        EXPECT_DOUBLE_EQ(genetoic(&limit, locus.to_int32), locus.to_ic);
        EXPECT_NEAR(pop[i].evalue, locus.to_ic, 0.101);
    }
}

TEST_F(GaReproduction, RescueGridRoundTripsAndLegacyReplayRetainsDrawOrder) {
    auto* pop = storage.population;
    std::mt19937 rng(17), reference(17);
    std::uniform_real_distribution<double> legacy(limit.min, limit.max);
    const auto original = pop[6].genes[0].to_int32;
    ga_diversity::legacy_catastrophic_mutation(pop, gb.num_chrom, 1, &limit, 0.25, rng);
    EXPECT_EQ(pop[6].genes[0].to_int32, original);
    EXPECT_DOUBLE_EQ(pop[6].genes[0].to_ic, legacy(reference));
    EXPECT_DOUBLE_EQ(pop[7].genes[0].to_ic, legacy(reference));
    EXPECT_EQ(rng(), reference());

    for (double step : {0.1, 0.7, 1.0, 4.0}) {
        limit.min = -19;
        limit.max = 19;
        limit.del = step;
        limit.map = 1;
        set_bins(&limit, 1);
        for (int r = 0; r < 100; ++r) {
            ga_diversity::catastrophic_mutation(pop, gb.num_chrom, 1, &limit, 1, rng);
            for (int i = 0; i < gb.num_chrom; ++i) {
                const auto& locus = pop[i].genes[0];
                EXPECT_GE(locus.to_ic, limit.min);
                EXPECT_LE(locus.to_ic, limit.max);
                EXPECT_GE(locus.to_int32, 0);
                EXPECT_DOUBLE_EQ(genetoic(&limit, locus.to_int32), locus.to_ic);
            }
        }
    }
    limit.bin = 0;
    EXPECT_THROW(ga_diversity::catastrophic_mutation(pop, 8, 1, &limit, 1, rng),
                 FlexAIDException);
}

#if GTEST_HAS_STREAM_REDIRECTION
TEST_F(GaReproduction, RealLoopReportsCompletedWorkAndNoSecOverridesEveryStop) {
    GaScopedEnvironment receipt("FLEXAIDDS_GEN0_RECEIPT", nullptr);
    GaScopedEnvironment shannon("FLEXAIDDS_USE_SHANNON", "0");
    GaScopedEnvironment elite("FLEXAIDDS_N_ELITE", "0");
    GaScopedEnvironment bench("FLEXAIDDS_BENCHMARK", nullptr);
    GaScopedEnvironment inject("FLEXAIDDS_BASIN_REINJECT", "0");
    GaScopedEnvironment architecture("FLEXAIDDS_NEW_SEARCH_ARCH", nullptr);
    double lo = 0, hi = 1, step = 1, optimum = 0;
    int mapped = 0; // single periodic bin, so both CF and every gene are constant
    fa->min_opt_par = &lo;
    fa->max_opt_par = &hi;
    fa->del_opt_par = &step;
    fa->map_opt_par = &mapped;
    fa->opt_par = &optimum;
    fa->htpmode = true;
    std::strcpy(fa->state_path, "unused-ga-test-state");
    std::strcpy(gb.pop_init_method, "RANDOM");
    gb.peaks = gb.scale = 1;
    gb.seed = 12345;
    gb.print_int = 10000;
    gb.max_generations = 52;
    gb.num_chrom = 20;
    const auto run = [&](bool guarded, bool full, const char* patience,
                         bool legacy_rescue = false) {
        GaScopedEnvironment guard("FLEXAIDDS_SEC_GUARD", guarded ? "1" : "0");
        GaScopedEnvironment no_sec("FLEXAIDDS_NO_SEC", full ? "0" : nullptr);
        GaScopedEnvironment adaptive("FLEXAIDDS_ADAPTIVE_GENERATIONS", patience);
        char gainp[] = "";
        int capacity = 0;
        gridpoint* grid = nullptr;
        flexaids::GaChromosomeStorage owner;
        GAContext local_context;
        const auto target = [](FA_Global*, VC_Global*, atom*, resid*, gridpoint*, int,
                               double*) -> cfstr { return {}; };
        testing::internal::CaptureStderr();
        const int survivors = GA(fa.get(), &gb, &vc, &owner.population, &owner.snapshots,
                                 &owner.limits, atoms, residues, &grid, gainp,
                                 &capacity, target, &local_context);
        const std::string log = testing::internal::GetCapturedStderr();
        EXPECT_EQ(capacity, gb.num_chrom + gb.ssnum);
        // Only replay can introduce unsnapped continuous coordinates into
        // a one-bin domain, so its deduplicated survivor count can vary.
        if (legacy_rescue) {
            EXPECT_GE(survivors, 1);
            EXPECT_LE(survivors, gb.max_generations);
        } else {
            EXPECT_EQ(survivors, gb.num_chrom < 20 ? 0 : 1);
        }
        EXPECT_EQ(owner.snapshots == nullptr, gb.num_chrom < 20);
        return log;
    };
    const auto replay = run(false, false, nullptr);
    EXPECT_NE(replay.find("reason=entropy_soft completed_generations=9 "), std::string::npos);
    EXPECT_NE(replay.find("capacity=52 written=9 survivors=1"), std::string::npos);
    const auto gated = run(true, false, "1");
    EXPECT_NE(gated.find("reason=entropy_guard completed_generations=49 "), std::string::npos);
    EXPECT_NE(gated.find("capacity=52 written=49 survivors=1"), std::string::npos);
    const auto fixed = run(true, true, "1");
    EXPECT_NE(fixed.find("would_stop=1 NO_SEC=1"), std::string::npos);
    EXPECT_NE(fixed.find("reason=max_generations completed_generations=52 "), std::string::npos);
    EXPECT_NE(fixed.find("capacity=52 written=52 survivors=1"), std::string::npos);
    EXPECT_NE(fixed.find("initialization=20 repopulation=0 rescue=0 reproduction=104 "),
              std::string::npos);
    EXPECT_NE(fixed.find("eval_calls=104 us/eval="), std::string::npos);
    gb.diversity_monitoring = 1;
    gb.diversity_check_interval = 2;
    gb.diversity_collapse_threshold = 0.3;
    gb.catastrophic_mutation_fraction = 0.25;
    gb.boom_inject_interval = 3;
    gb.boom_inject_fraction = 0.5;
    gb.max_generations = 10;
    {
        GaScopedEnvironment sync("FLEXAIDDS_RESCUE_SYNC", "1");
        const auto rescue = run(false, true, "1");
        // Two catastrophic mutations (gens 2 and 4) and three BOOM injections
        // (3, 6 and 9), each rescoring 5 chromosomes before parent selection.
        EXPECT_NE(rescue.find("rescue=25 reproduction=20 "), std::string::npos);
        EXPECT_EQ(rescue.find("Legacy rescue"), std::string::npos);
    }
    {
        GaScopedEnvironment replay_rescue("FLEXAIDDS_RESCUE_SYNC", "0");
        const auto rescue = run(false, true, "1", true);
        EXPECT_NE(rescue.find("rescue=15 "), std::string::npos);
        const auto warning = rescue.find("Legacy rescue");
        EXPECT_NE(warning, std::string::npos);
        EXPECT_EQ(warning, rescue.rfind("Legacy rescue"));
    }
    gb.diversity_monitoring = 0;
    gb.boom_inject_interval = 0;
    gb.num_chrom = 8;
    gb.max_generations = 4;
    const auto tiny = run(false, true, "1");
    EXPECT_NE(tiny.find("reason=max_generations completed_generations=4 "), std::string::npos);
    EXPECT_NE(tiny.find("capacity=0 written=0 survivors=0"), std::string::npos);
}
#endif

TEST_F(GaReproduction, ModelSelectorStaysOutsideExactPhysicalParameterArrays) {
    GaScopedEnvironment full("FLEXAIDDS_NO_SEC", "1");
    GaScopedEnvironment receipt("FLEXAIDDS_GEN0_RECEIPT", nullptr);
    GaScopedEnvironment shannon("FLEXAIDDS_USE_SHANNON", "0");
    // The regional workspace owns exactly npar entries in every IC array.
    double lo = 1, hi = 4, step = 3, optimum = 1;
    int mapped = 1;
    fa->min_opt_par = &lo;
    fa->max_opt_par = &hi;
    fa->del_opt_par = &step;
    fa->map_opt_par = &mapped;
    fa->opt_par = &optimum;
    fa->htpmode = true;
    fa->multi_model = true;
    std::strcpy(fa->state_path, "unused-ga-test-state");
    std::strcpy(gb.pop_init_method, "RANDOM");
    gb.peaks = gb.scale = 1;
    gb.seed = 12345;
    gb.print_int = 10000;
    gb.max_generations = 3;
    gb.num_chrom = 32;
    for (int count : {1, 2}) {
        fa->n_models = count;
        fa->model_strain.assign(count, 0.0);
        if (count == 2) fa->model_strain[0] = 2.0;
        const auto target = [](FA_Global* fa, VC_Global*, atom*, resid*, gridpoint*, int npar,
                               double* coordinates) -> cfstr {
            cfstr cf{};
            // A physical scorer like ic2cf visits map_par once per input IC.
            for (int j = 0; j < npar; ++j)
                if (fa->map_par[j].atm != 1 || coordinates[j] < 1) cf.com = 1000;
            if (npar != 1) cf.com = 1000;
            return cf;
        };
        char gainp[] = "";
        gridpoint* grid = nullptr;
        int capacity = 0;
        flexaids::GaChromosomeStorage owner;
        GAContext local_context;
        const auto survivors = GA(fa.get(), &gb, &vc, &owner.population, &owner.snapshots,
                                  &owner.limits, atoms, residues, &grid, gainp,
                                  &capacity, target, &local_context);
        ASSERT_GT(survivors, 0);
        ASSERT_EQ(gb.num_genes, count);
        ASSERT_EQ(fa->model_gene_index, count == 2 ? 1 : -1);
        EXPECT_DOUBLE_EQ(owner.population[0].evalue, 0);
        EXPECT_DOUBLE_EQ(owner.snapshots[0].evalue, 0);
        if (count == 2) {
            EXPECT_DOUBLE_EQ(owner.population[0].genes[1].to_ic, 1);
            EXPECT_DOUBLE_EQ(owner.snapshots[0].genes[1].to_ic, 1);
            // The parent in ParallelDock reconstructs limits after the
            // region's local GA and its arrays have gone out of scope.
            fa->model_gene_index = -1;
            genlim global[2]{};
            set_gene_lim(fa.get(), &gb, global);
            EXPECT_EQ(fa->model_gene_index, 1);
            EXPECT_DOUBLE_EQ(global[1].min, 0);
            EXPECT_DOUBLE_EQ(global[1].max, 1);
            EXPECT_DOUBLE_EQ(global[1].nbin, 2);
            EXPECT_DOUBLE_EQ(global[1].bin, 0.5);
        }
    }
}

TEST_F(GaReproduction, SteadyNeverAliasesParentAndOffspringStorage) {
    for (int generation = 0; generation < 3; ++generation) {
        advance();
        for (int i = 0; i < gb.num_chrom + gb.ssnum; ++i)
            for (int j = 0; j < i; ++j)
                EXPECT_NE(storage.population[i].genes, storage.population[j].genes);
    }
}

TEST(SwapChrom, SwapsContents) {
    gene g1[1] = {{111, 1.0}};
    gene g2[1] = {{222, 2.0}};
    chromosome a{}, b{};
    a.genes = g1; a.evalue = -5.0; a.fitnes = 10.0;
    b.genes = g2; b.evalue = -3.0; b.fitnes = 20.0;

    swap_chrom(&a, &b);

    // Note: swap_chrom does a shallow struct copy, so gene pointers swap
    EXPECT_DOUBLE_EQ(a.evalue, -3.0);
    EXPECT_DOUBLE_EQ(a.fitnes, 20.0);
    EXPECT_DOUBLE_EQ(b.evalue, -5.0);
    EXPECT_DOUBLE_EQ(b.fitnes, 10.0);
}

// ===========================================================================
// HASH GENES
// ===========================================================================

TEST(HashGenes, UniqueForDifferentGenes) {
    gene g1[3] = {{0, 1.0}, {0, 2.0}, {0, 3.0}};
    gene g2[3] = {{0, 1.0}, {0, 2.0}, {0, 4.0}};

    EXPECT_NE(hash_genes(g1, 3), hash_genes(g2, 3));
}

TEST(HashGenes, IdenticalForSameGenes) {
    gene g1[2] = {{0, 5.0}, {0, 10.0}};
    gene g2[2] = {{0, 5.0}, {0, 10.0}};

    EXPECT_EQ(hash_genes(g1, 2), hash_genes(g2, 2));
}

TEST(HashGenes, Deterministic) {
    gene g[1] = {{0, 7.3}};
    size_t h1 = hash_genes(g, 1);
    size_t h2 = hash_genes(g, 1);
    EXPECT_EQ(h1, h2);
}

// ===========================================================================
// QUICKSORT
// ===========================================================================

class QuickSortTest : public ::testing::Test {
protected:
    void verifyAscendingEnergy(ChromArray& ca, int n) {
        for (int i = 1; i < n; ++i)
            EXPECT_LE(ca[i - 1].evalue, ca[i].evalue)
                << "Energy not ascending at index " << i;
    }

    void verifyDescendingFitness(ChromArray& ca, int n) {
        for (int i = 1; i < n; ++i)
            EXPECT_GE(ca[i - 1].fitnes, ca[i].fitnes)
                << "Fitness not descending at index " << i;
    }
};

TEST_F(QuickSortTest, SortByEnergyAscending) {
    const int N = 10;
    ChromArray ca(N, 1);
    double energies[] = {5.0, -3.0, 8.0, 1.0, -10.0, 0.0, 3.0, -1.0, 7.0, 2.0};
    for (int i = 0; i < N; ++i)
        ca[i].evalue = energies[i];

    QuickSort(ca.data(), 0, N - 1, true);
    verifyAscendingEnergy(ca, N);
}

TEST_F(QuickSortTest, SortByFitnessDescending) {
    const int N = 8;
    ChromArray ca(N, 1);
    double fits[] = {1.0, 5.0, 3.0, 8.0, 2.0, 7.0, 4.0, 6.0};
    for (int i = 0; i < N; ++i)
        ca[i].fitnes = fits[i];

    QuickSort(ca.data(), 0, N - 1, false);

    // Verify descending order (highest fitness first)
    for (int i = 0; i < N - 1; ++i)
        EXPECT_GE(ca[i].fitnes, ca[i + 1].fitnes);

    // Verify all original values are still present (no data loss)
    std::vector<double> sorted_fits(N);
    for (int i = 0; i < N; ++i)
        sorted_fits[i] = ca[i].fitnes;
    std::sort(sorted_fits.begin(), sorted_fits.end());
    std::vector<double> expected = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    EXPECT_EQ(sorted_fits, expected);
}

TEST_F(QuickSortTest, AlreadySorted) {
    const int N = 5;
    ChromArray ca(N, 1);
    for (int i = 0; i < N; ++i)
        ca[i].evalue = static_cast<double>(i);

    QuickSort(ca.data(), 0, N - 1, true);
    verifyAscendingEnergy(ca, N);
}

TEST_F(QuickSortTest, ReverseSorted) {
    const int N = 5;
    ChromArray ca(N, 1);
    for (int i = 0; i < N; ++i)
        ca[i].evalue = static_cast<double>(N - i);

    QuickSort(ca.data(), 0, N - 1, true);
    verifyAscendingEnergy(ca, N);
}

TEST_F(QuickSortTest, SingleElement) {
    ChromArray ca(1, 1);
    ca[0].evalue = 42.0;
    QuickSort(ca.data(), 0, 0, true);
    EXPECT_DOUBLE_EQ(ca[0].evalue, 42.0);
}

TEST_F(QuickSortTest, TwoElements) {
    ChromArray ca(2, 1);
    ca[0].evalue = 10.0;
    ca[1].evalue = -5.0;
    QuickSort(ca.data(), 0, 1, true);
    EXPECT_LE(ca[0].evalue, ca[1].evalue);
}

TEST_F(QuickSortTest, DuplicateValues) {
    const int N = 6;
    ChromArray ca(N, 1);
    double vals[] = {3.0, 3.0, 1.0, 1.0, 2.0, 2.0};
    for (int i = 0; i < N; ++i)
        ca[i].evalue = vals[i];

    QuickSort(ca.data(), 0, N - 1, true);
    verifyAscendingEnergy(ca, N);
}

TEST_F(QuickSortTest, NonFiniteEnergySortsLastWhenGuardEnabled) {
    // Opt-in path: FLEXAIDDS_NAN_RANK_GUARD. DEFAULT is OFF, so enable it
    // explicitly here and restore, rather than depending on gtest ordering.
    struct GuardOn {
        bool prev;
        GuardOn() : prev(flexaids_nan_rank_guard_flag()) {
            flexaids_nan_rank_guard_flag() = true;
        }
        ~GuardOn() { flexaids_nan_rank_guard_flag() = prev; }
    } guard_on;

    const int N = 4;
    ChromArray ca(N, 1);
    ca[0].evalue = std::numeric_limits<double>::quiet_NaN();
    ca[1].evalue = -10.0;
    ca[2].evalue = std::numeric_limits<double>::infinity();
    ca[3].evalue = -5.0;

    QuickSort(ca.data(), 0, N - 1, true);

    EXPECT_TRUE(std::isfinite(ca[0].evalue));
    EXPECT_TRUE(std::isfinite(ca[1].evalue));
    EXPECT_DOUBLE_EQ(ca[0].evalue, -10.0);
    EXPECT_DOUBLE_EQ(ca[1].evalue, -5.0);
    EXPECT_FALSE(std::isfinite(ca[2].evalue) && std::isfinite(ca[3].evalue));
}

// ===========================================================================
// REMOVE DUPLICATES
// ===========================================================================

TEST(RemoveDups, AllUnique) {
    ChromArray ca(3, 2);
    ca[0].genes[0].to_ic = 1.0; ca[0].genes[1].to_ic = 2.0;
    ca[1].genes[0].to_ic = 3.0; ca[1].genes[1].to_ic = 4.0;
    ca[2].genes[0].to_ic = 5.0; ca[2].genes[1].to_ic = 6.0;

    int result = remove_dups(ca.data(), 3, 2);
    EXPECT_EQ(result, 3);
}

TEST(RemoveDups, AllIdentical) {
    ChromArray ca(4, 2);
    for (int i = 0; i < 4; ++i) {
        ca[i].genes[0].to_ic = 1.0;
        ca[i].genes[1].to_ic = 2.0;
    }

    int result = remove_dups(ca.data(), 4, 2);
    EXPECT_EQ(result, 1);
}

TEST(RemoveDups, SomeDuplicates) {
    ChromArray ca(4, 1);
    ca[0].genes[0].to_ic = 1.0;
    ca[1].genes[0].to_ic = 1.0;  // duplicate of [0]
    ca[2].genes[0].to_ic = 5.0;
    ca[3].genes[0].to_ic = 5.0;  // duplicate of [2]

    int result = remove_dups(ca.data(), 4, 1);
    EXPECT_EQ(result, 2);
}

TEST(RemoveDups, SingleChromosome) {
    ChromArray ca(1, 2);
    ca[0].genes[0].to_ic = 1.0;
    ca[0].genes[1].to_ic = 2.0;

    int result = remove_dups(ca.data(), 1, 2);
    EXPECT_EQ(result, 1);
}

TEST(RemoveDups, ToleranceBoundary) {
    // Values differ by exactly 0.1 per gene → should NOT be duplicates
    ChromArray ca(2, 1);
    ca[0].genes[0].to_ic = 1.0;
    ca[1].genes[0].to_ic = 1.1;

    int result = remove_dups(ca.data(), 2, 1);
    EXPECT_EQ(result, 2);
}

TEST(RemoveDups, WithinTolerance) {
    // Values differ by 0.05 < 0.1 → should be duplicates
    ChromArray ca(2, 1);
    ca[0].genes[0].to_ic = 1.0;
    ca[1].genes[0].to_ic = 1.05;

    int result = remove_dups(ca.data(), 2, 1);
    EXPECT_EQ(result, 1);
}

// ===========================================================================
// FITNESS STATISTICS
// ===========================================================================

TEST(FitnessStats, CalculatesMaxAndAverage) {
    GB_Global gb{};
    ChromArray ca(4, 1);
    ca[0].fitnes = 10.0;
    ca[1].fitnes = 20.0;
    ca[2].fitnes = 30.0;
    ca[3].fitnes = 40.0;

    fitness_stats(&gb, ca.data(), 4);

    // Average: (10+20+30+40)/4 = 25.0
    EXPECT_DOUBLE_EQ(gb.fit_avg, 25.0);
    // Max: 40.0
    EXPECT_DOUBLE_EQ(gb.fit_max, 40.0);
}

TEST(FitnessStats, SingleChromosome) {
    GB_Global gb{};
    ChromArray ca(1, 1);
    ca[0].fitnes = 42.0;

    fitness_stats(&gb, ca.data(), 1);

    EXPECT_DOUBLE_EQ(gb.fit_avg, 42.0);
}

// ===========================================================================
// ADAPTIVE PROBABILITIES
// ===========================================================================

TEST(AdaptProb, HighFitnessReducesProbability) {
    GB_Global gb{};
    gb.fit_max = 100.0;
    gb.fit_avg = 50.0;
    gb.k1 = 1.0;
    gb.k2 = 1.0;
    gb.k3 = 0.5;
    gb.k4 = 0.5;

    double mutp = 0.0, crossp = 0.0;
    // Both parents above average
    adapt_prob(&gb, 80.0, 90.0, &mutp, &crossp);

    // crossp = k1 * (max - high) / (max - avg) = 1.0 * (100 - 90) / (100 - 50) = 0.2
    EXPECT_NEAR(crossp, 0.2, EPSILON);
    // mutp = k2 * (max - low) / (max - avg) = 1.0 * (100 - 80) / (100 - 50) = 0.4
    EXPECT_NEAR(mutp, 0.4, EPSILON);
}

TEST(AdaptProb, BelowAverageUsesConstants) {
    GB_Global gb{};
    gb.fit_max = 100.0;
    gb.fit_avg = 50.0;
    gb.k1 = 1.0;
    gb.k2 = 1.0;
    gb.k3 = 0.5;
    gb.k4 = 0.3;

    double mutp = 0.0, crossp = 0.0;
    // Both parents below average
    adapt_prob(&gb, 20.0, 30.0, &mutp, &crossp);

    EXPECT_DOUBLE_EQ(crossp, 0.5);  // k3
    EXPECT_DOUBLE_EQ(mutp, 0.3);    // k4
}

TEST(AdaptProb, AtMaxFitnessZeroesProbability) {
    GB_Global gb{};
    gb.fit_max = 100.0;
    gb.fit_avg = 50.0;
    gb.k1 = 1.0;
    gb.k2 = 1.0;
    gb.k3 = 0.5;
    gb.k4 = 0.5;

    double mutp = 0.0, crossp = 0.0;
    // Higher parent is at maximum
    adapt_prob(&gb, 100.0, 60.0, &mutp, &crossp);

    // crossp = k1 * (100 - 100) / (100 - 50) = 0.0
    EXPECT_NEAR(crossp, 0.0, EPSILON);
}

// ===========================================================================
// CROSSOVER
// ===========================================================================

TEST(Crossover, MaterialIsConserved) {
    // After crossover, the combined bits of both parents should be the same
    // (crossover only swaps bits, never creates new ones)
    srand(42);  // deterministic
    gene john[2] = {{0x0F0F0F0F, 0.0}, {0x00FF00FF, 0.0}};
    gene mary[2] = {{static_cast<int32_t>(0xF0F0F0F0u), 0.0}, {static_cast<int32_t>(0xFF00FF00u), 0.0}};

    int32_t combined_before_0 = john[0].to_int32 | mary[0].to_int32;
    int32_t combined_before_1 = john[1].to_int32 | mary[1].to_int32;

    crossover(john, mary, 2, 0);  // inter-gene crossover

    // All bits that existed before should still exist in one parent or the other
    EXPECT_EQ(john[0].to_int32 | mary[0].to_int32, combined_before_0);
    EXPECT_EQ(john[1].to_int32 | mary[1].to_int32, combined_before_1);
}

TEST(Crossover, SingleGeneSwapsBits) {
    srand(123);
    gene john[1] = {{static_cast<int32_t>(0xAAAAAAAAu), 0.0}};
    gene mary[1] = {{0x55555555, 0.0}};

    int32_t j_before = john[0].to_int32;
    int32_t m_before = mary[0].to_int32;

    crossover(john, mary, 1, 1);  // intra-gene crossover

    // At least one bit should have changed (with very high probability)
    bool john_changed = (john[0].to_int32 != j_before);
    bool mary_changed = (mary[0].to_int32 != m_before);
    // Both should change symmetrically
    EXPECT_EQ(john_changed, mary_changed);
}

// ===========================================================================
// MUTATION
// ===========================================================================

TEST(Mutate, ZeroRateNoChange) {
    gene john[3] = {{0x12345678, 0.0}, {static_cast<int32_t>(0xABCDEF01u), 0.0}, {0x0, 0.0}};
    gene backup[3];
    std::memcpy(backup, john, sizeof(john));

    mutate(john, 3, 0.0);

    for (int i = 0; i < 3; ++i)
        EXPECT_EQ(john[i].to_int32, backup[i].to_int32);
}

TEST(Mutate, FullRateFlipsAllBits) {
    // With mut_rate = 1.0, every bit should flip
    // But RandomDouble() returns values in [0,1), so < 1.0 is always true
    gene john[1] = {{0x00000000, 0.0}};

    mutate(john, 1, 1.0);

    // All 32 bits should have flipped: 0x00000000 → 0xFFFFFFFF
    EXPECT_EQ(john[0].to_int32, static_cast<int32_t>(0xFFFFFFFFu));
}

// ===========================================================================
// ROULETTE WHEEL SELECTION
// ===========================================================================

TEST(RouletteWheel, UniformFitnessSelectsValid) {
    srand(42);
    ChromArray ca(5, 1);
    for (int i = 0; i < 5; ++i)
        ca[i].fitnes = 1.0;  // all equal

    for (int trial = 0; trial < 50; ++trial) {
        int selected = roullete_wheel(ca.data(), 5);
        EXPECT_GE(selected, 0);
        EXPECT_LT(selected, 5);
    }
}

TEST(RouletteWheel, DominantFitnessSelected) {
    srand(42);
    ChromArray ca(3, 1);
    ca[0].fitnes = 0.001;
    ca[1].fitnes = 0.001;
    ca[2].fitnes = 1000.0;  // overwhelmingly dominant

    // Over many trials, index 2 should be selected most often
    int count_2 = 0;
    for (int trial = 0; trial < 100; ++trial) {
        if (roullete_wheel(ca.data(), 3) == 2)
            ++count_2;
    }
    EXPECT_GT(count_2, 90);  // should be ~99%
}

TEST(RouletteWheel, SingleIndividual) {
    ChromArray ca(1, 1);
    ca[0].fitnes = 5.0;

    int selected = roullete_wheel(ca.data(), 1);
    EXPECT_EQ(selected, 0);
}

// ===========================================================================
// CALC_RMSP (RMS parameter-space distance)
// ===========================================================================

TEST(CalcRMSP, IdenticalGenesZeroDistance) {
    gene g1[3] = {{0, 1.0}, {0, 2.0}, {0, 3.0}};
    gene g2[3] = {{0, 1.0}, {0, 2.0}, {0, 3.0}};

    double rmsp = calc_rmsp(3, g1, g2, nullptr, nullptr);
    EXPECT_NEAR(rmsp, 0.0, EPSILON);
}

TEST(CalcRMSP, KnownDistance) {
    // g1 = (0, 0, 0), g2 = (1, 1, 1)
    // diff² = 1+1+1 = 3, rmsp = sqrt(3/3) = 1.0
    gene g1[3] = {{0, 0.0}, {0, 0.0}, {0, 0.0}};
    gene g2[3] = {{0, 1.0}, {0, 1.0}, {0, 1.0}};

    double rmsp = calc_rmsp(3, g1, g2, nullptr, nullptr);
    EXPECT_NEAR(rmsp, 1.0, EPSILON);
}

TEST(CalcRMSP, Symmetric) {
    gene g1[2] = {{0, 3.0}, {0, 4.0}};
    gene g2[2] = {{0, 0.0}, {0, 0.0}};

    double d1 = calc_rmsp(2, g1, g2, nullptr, nullptr);
    double d2 = calc_rmsp(2, g2, g1, nullptr, nullptr);
    EXPECT_NEAR(d1, d2, EPSILON);
}

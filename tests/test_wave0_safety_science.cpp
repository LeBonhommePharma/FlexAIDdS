// tests/test_wave0_safety_science.cpp — Regression tests for Wave 0 P0 safety & science fixes
//
// Verifies:
//   1. ReferenceEntropy::compute_reference_correction positive binding penalties
//   2. ThermodynamicEngine::compute vibrational entropy sign (gain stabilizes G_bind)
//   3. read_conect bounds safety (short lines, 80-col lines, out-of-range serials, split records)
//   4. Vcontacts::save_areas 2*NC growth guard without heap overflow
//   5. VoronoiCFBatch::ThreadWorkspace 1-based copy, optres rebind, calc_count=0, realloc-safe ca_rec
//   6. AsyncPipeline::stop() mutex-synchronized shutdown (no lost-wakeup deadlock)
//
// Copyright 2026 Le Bonhomme Pharma
// SPDX-License-Identifier: Apache-2.0

#include <gtest/gtest.h>

#include "AsyncPipeline.h"
#include "FOPTICS.h"
#include "MetalRMSDBridge.h"
#include "ReferenceEntropy.h"
#include "ThermodynamicEngine.h"
#include "TurboQuantMetalBridge.h"
#include "Vcontacts.h"
#include "VoronoiCFBatch.h"
#include "flexaid.h"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>

// ── 1. ReferenceEntropy positive penalty signs ─────────────────────────────

TEST(Wave0SafetyScience, ReferenceEntropyCorrectionSignsArePositivePenalties) {
    const std::vector<double> apo_energies = {-10.0, -9.8, -9.5, -9.2};
    auto c0 = reference_entropy::compute_reference_correction(apo_energies, 0, 300.0);
    auto c5 = reference_entropy::compute_reference_correction(apo_energies, 5, 300.0);
    auto c10 = reference_entropy::compute_reference_correction(apo_energies, 10, 300.0);

    // Losing unbound receptor/ligand/cratic entropy on binding MUST add positive
    // free-energy penalties (+T*S_free > 0), never negative rewards.
    EXPECT_GT(c5.T_dS_receptor, 0.0);
    EXPECT_GT(c5.T_dS_ligand, 0.0);
    EXPECT_GT(c5.T_dS_cratic, 0.0);
    EXPECT_DOUBLE_EQ(c0.T_dS_ligand, 0.0);
    EXPECT_GT(c5.T_dS_ligand, c0.T_dS_ligand);
    EXPECT_GT(c10.T_dS_ligand, c5.T_dS_ligand);
    EXPECT_NEAR(c5.T_dS_total, c5.T_dS_receptor + c5.T_dS_ligand + c5.T_dS_cratic, 1e-12);
    EXPECT_GT(c10.T_dS_total, c5.T_dS_total);
}

// ── 2. ThermodynamicEngine vibrational entropy sign ────────────────────────

TEST(Wave0SafetyScience, ThermodynamicEngineVibGainStabilizesGBind) {
    ThermodynamicEngine eng(1.0f, 1.0f);
    eng.set_unbound_reference(2.0f, 1.0f); // H_rep_ref = 3.0

    const std::vector<std::vector<float>> pop = {{0.2f, 0.3f}, {0.4f, 0.5f}};
    const std::vector<float> cfs = {-20.0f, -18.0f};

    // Vibrational gain (H_rep_bound = 4.0 > 3.0 ⇒ TdS_vib = +1.0) must LOWER G_bind
    // relative to vibrational loss (H_rep_bound = 2.0 < 3.0 ⇒ TdS_vib = -1.0).
    auto r_gain = eng.compute(pop, cfs, 4.0f, 10);
    auto r_loss = eng.compute(pop, cfs, 2.0f, 10);

    EXPECT_GT(r_gain.TdS_vib, 0.0f);
    EXPECT_LT(r_loss.TdS_vib, 0.0f);
    EXPECT_LT(r_gain.G_bind, r_loss.G_bind);
}

// ── 3. read_conect bounds & split-record safety ────────────────────────────

TEST(Wave0SafetyScience, ReadConectHandlesShortLongAndSplitRecordsSafely) {
    FA_Global FA{};
    FA.atm_cnt = 5;
    std::vector<int> num_atm(MAX_ATOM_NUMBER, 0);
    for (int i = 1; i <= 5; ++i) num_atm[i * 10] = i; // serials 10,20,30,40,50 -> idx 1..5
    FA.num_atm = num_atm.data();

    std::vector<atom> atom_storage(6);
    std::memset(atom_storage.data(), 0, atom_storage.size() * sizeof(atom));
    atom* atoms_ptr = atom_storage.data();

    // Short line (< 12 chars) previously caused unsigned underflow of `len -= 12`
    char short_line[] = "CONECT\n";
    read_conect(&FA, &atoms_ptr, short_line);
    EXPECT_EQ(atoms_ptr[1].bond[0], 0);

    // Standard 80-column space-padded line (len = 80 ⇒ previously ncont = 13 > tmp[6] stack overflow)
    char wide_line[82];
    std::memset(wide_line, ' ', 80);
    wide_line[80] = '\n';
    wide_line[81] = '\0';
    std::memcpy(wide_line, "CONECT   10   20   30", 21);
    read_conect(&FA, &atoms_ptr, wide_line);
    EXPECT_EQ(atoms_ptr[1].bond[0], 2);
    EXPECT_EQ(atoms_ptr[1].bond[1], 2);
    EXPECT_EQ(atoms_ptr[1].bond[2], 3);

    // Split CONECT record for same atom: must append at bond[3..4], not overwrite bond[1..2]
    char split_line[] = "CONECT   10   40   50\n";
    read_conect(&FA, &atoms_ptr, split_line);
    EXPECT_EQ(atoms_ptr[1].bond[0], 4);
    EXPECT_EQ(atoms_ptr[1].bond[1], 2);
    EXPECT_EQ(atoms_ptr[1].bond[2], 3);
    EXPECT_EQ(atoms_ptr[1].bond[3], 4);
    EXPECT_EQ(atoms_ptr[1].bond[4], 5);

    // Out-of-range serials must be ignored cleanly
    char bad_line[] = "CONECT99999   -599998\n";
    read_conect(&FA, &atoms_ptr, bad_line);
    EXPECT_EQ(atoms_ptr[1].bond[0], 4);
}

// ── 4. save_areas 2*NC growth guard ────────────────────────────────────────

TEST(Wave0SafetyScience, SaveAreasGrowsSafelyForLargeContactCount) {
    // Previously save_areas() checked (*numcarec) > (*ca_recsize) - 100 once,
    // overflowing whenever 2*NC exceeded the remaining headroom (e.g., ca_recsize=100, NC=80).
    constexpr int kNC = 80;
    constexpr int kNumAtoms = kNC + 2;

    std::vector<atomsas> calc(kNumAtoms);
    std::memset(calc.data(), 0, calc.size() * sizeof(atomsas));
    for (int i = 0; i < kNumAtoms; ++i) {
        calc[i].done = 'N';
        calc[i].ca_index = -1;
    }

    std::vector<plane> cont(kNC);
    std::vector<contactlist> contlist(kNC);
    for (int i = 0; i < kNC; ++i) {
        cont[i].area = 1.5;
        cont[i].flag = ' ';
        cont[i].index = i + 1;
        contlist[i].dist = 3.0;
    }

    std::vector<int> ca_index(kNumAtoms, -1);
    int ca_recsize = 100;
    int numcarec = 0;
    ca_struct* ca_rec = static_cast<ca_struct*>(
        std::calloc(static_cast<std::size_t>(ca_recsize), sizeof(ca_struct)));
    ASSERT_NE(ca_rec, nullptr);

    save_areas(cont.data(), contlist.data(), kNC, 0,
               calc.data(), &ca_recsize, &numcarec, &ca_rec, ca_index.data());

    EXPECT_EQ(numcarec, 2 * kNC);
    EXPECT_GE(ca_recsize, numcarec);
    EXPECT_EQ(calc[0].done, 'Y');

    std::free(ca_rec);
}

// ── 5. VoronoiCFBatch::ThreadWorkspace invariants ──────────────────────────

TEST(Wave0SafetyScience, VoronoiCFBatchWorkspacePreservesOneBasedAndRebindsOptres) {
    FA_Global FA{};
    FA.atm_cnt = 4;
    FA.atm_cnt_real = 4;
    FA.res_cnt = 2;
    FA.num_optres = 1;
    FA.ntypes = 4;

    OptRes master_opt{};
    master_opt.type = 1;
    FA.optres = &master_opt;

    std::vector<atom> ref_atoms(5);
    std::memset(ref_atoms.data(), 0, ref_atoms.size() * sizeof(atom));
    ref_atoms[4].number = 444;
    ref_atoms[4].optres = &master_opt;

    std::vector<resid> ref_res(3);
    std::memset(ref_res.data(), 0, ref_res.size() * sizeof(resid));
    ref_res[2].number = 222;

    VC_Global VC{};
    VC.ca_recsize = 10;
    VC.calc_count = 99; // stale parent count must NOT leak into fresh workspace

    voronoi_cf::ThreadWorkspace ws(&FA, &VC, ref_atoms.data(), ref_res.data());

    // 1-based terminal slots [natm] and [nres] must be copied (not truncated!)
    ASSERT_EQ(ws.atoms.size(), 5u);
    ASSERT_EQ(ws.residue.size(), 3u);
    EXPECT_EQ(ws.atoms[4].number, 444);
    EXPECT_EQ(ws.residue[2].number, 222);

    // atoms[4].optres must point to private workspace optres, NOT master_opt
    EXPECT_EQ(ws.atoms[4].optres, &ws.optres[0]);
    EXPECT_NE(ws.atoms[4].optres, &master_opt);

    // Fresh workspace must zero calc_count and allocate realloc-safe ca_rec
    EXPECT_EQ(ws.vc.calc_count, 0);
    EXPECT_GE(ws.vc.ca_recsize, 100);
    EXPECT_NE(ws.vc.ca_rec, nullptr);

    // reset() must clear all cf fields including entropy and pb_clash, and keep optres rebound
    ws.optres[0].cf.entropy = 9.5;
    ws.optres[0].cf.pb_clash = 12.3;
    ws.reset(&FA, ref_atoms.data(), ref_res.data());
    EXPECT_DOUBLE_EQ(ws.optres[0].cf.entropy, 0.0);
    EXPECT_DOUBLE_EQ(ws.optres[0].cf.pb_clash, 0.0);
    EXPECT_EQ(ws.atoms[4].optres, &ws.optres[0]);
}

// ── 6. AsyncPipeline::stop() stress test (no lost-wakeup deadlock) ─────────

TEST(Wave0SafetyScience, AsyncPipelineRepeatedStartStopDoesNotDeadlock) {
    for (int iter = 0; iter < 100; ++iter) {
        dataset::AsyncPipeline pipe(/*num_workers=*/2, /*max_queue_size=*/4);
        pipe.start();
        pipe.stop();
    }
    SUCCEED();
}

// ── 7. FastOPTICS::compute_distance_idx O(1) & bounds safety ───────────────

TEST(Wave0SafetyScience, FastOpticsComputeDistanceIdxMatchesEuclideanAndGuardsBounds) {
    FA_Global FA{};
    GB_Global GB{};
    VC_Global VC{};

    FA.temperature = 300;
    FA.num_het_atm = 1;
    FA.nors = 1;
    FA.use_tqnn = false;
    FA.multi_model = 0;
    FA.n_models = 1;

    optmap map_par[1] = {{-1, 1, 0}};
    double opt_par[1] = {0.0};
    int mov0[1] = {1};
    FA.map_par = map_par;
    FA.opt_par = opt_par;
    FA.nmov[0] = 1;
    FA.mov[0] = mov0;

    GB.num_genes = 1;

    atom atoms[2];
    std::memset(atoms, 0, sizeof(atoms));
    atoms[1].ofres = 0;
    atoms[1].rec[0] = 0;
    atoms[1].rec[1] = 0;
    atoms[1].rec[2] = 0;

    int fatm[1] = {1};
    int latm[1] = {1};
    resid residue[1];
    std::memset(residue, 0, sizeof(residue));
    residue[0].rot = 0;
    residue[0].fatm = fatm;
    residue[0].latm = latm;

    gridpoint grid[3];
    std::memset(grid, 0, sizeof(grid));
    grid[0].dis = 1.0f; grid[0].ang = 0.0f; grid[0].dih = 0.0f;
    grid[1].dis = 4.0f; grid[1].ang = 0.0f; grid[1].dih = 0.0f;
    grid[2].dis = 9.0f; grid[2].ang = 0.0f; grid[2].dih = 0.0f;

    gene g0[1] = {{0, 0.0}};
    gene g1[1] = {{1, 1.0}};
    gene g2[1] = {{2, 2.0}};
    chromosome chroms[3];
    std::memset(chroms, 0, sizeof(chroms));
    chroms[0].genes = g0;
    chroms[1].genes = g1;
    chroms[2].genes = g2;

    genlim glim[1];
    std::memset(glim, 0, sizeof(glim));

    BindingPopulation pop(&FA, &GB, &VC, chroms, glim, atoms, residue, grid, 3);
    FastOPTICS foptics(&FA, &GB, &VC, chroms, glim, atoms, residue, grid, 3, pop, 2);

    // Distance along fixed ray (ang=0, dih=0) equals |dis_a - dis_b|
    EXPECT_NEAR(foptics.compute_distance_idx(0, 0), 0.0f, 1e-5f);
    EXPECT_NEAR(foptics.compute_distance_idx(0, 1), 3.0f, 1e-4f);
    EXPECT_NEAR(foptics.compute_distance_idx(1, 0), 3.0f, 1e-4f);
    EXPECT_NEAR(foptics.compute_distance_idx(0, 2), 8.0f, 1e-4f);
    EXPECT_NEAR(foptics.compute_distance_idx(1, 2), 5.0f, 1e-4f);

    // Out-of-bounds indices must return 0.0f safely without crashing
    EXPECT_FLOAT_EQ(foptics.compute_distance_idx(-1, 0), 0.0f);
    EXPECT_FLOAT_EQ(foptics.compute_distance_idx(0, -1), 0.0f);
    EXPECT_FLOAT_EQ(foptics.compute_distance_idx(3, 0), 0.0f);
    EXPECT_FLOAT_EQ(foptics.compute_distance_idx(0, 999), 0.0f);
}

#ifdef FLEXAIDS_USE_METAL

// ── 8. MetalRMSDBridge GPU-vs-CPU parity & edge-case safety ────────────────

TEST(Wave0SafetyScience, MetalRMSDPairwiseMatchesHandComputedCPU) {
    constexpr int kNConf = 5;
    constexpr int kNAtoms = 12;
    constexpr int kStride = kNAtoms * 3;

    std::vector<float> coords(kNConf * kStride);
    for (int i = 0; i < kNConf; ++i) {
        for (int a = 0; a < kNAtoms; ++a) {
            coords[i * kStride + a * 3 + 0] = static_cast<float>(i * 1.5 + a * 0.25);
            coords[i * kStride + a * 3 + 1] = static_cast<float>(std::sin(i + a * 0.3));
            coords[i * kStride + a * 3 + 2] = static_cast<float>(std::cos(i * 0.7 - a * 0.2));
        }
    }

    // Hand-computed reference pairwise RMSD
    std::vector<float> ref(kNConf * kNConf, 0.0f);
    for (int i = 0; i < kNConf; ++i) {
        for (int j = i + 1; j < kNConf; ++j) {
            double sum_sq = 0.0;
            for (int k = 0; k < kStride; ++k) {
                double d = static_cast<double>(coords[i * kStride + k]) -
                           static_cast<double>(coords[j * kStride + k]);
                sum_sq += d * d;
            }
            float rmsd = static_cast<float>(std::sqrt(sum_sq / kNAtoms));
            ref[i * kNConf + j] = rmsd;
            ref[j * kNConf + i] = rmsd;
        }
    }

    std::vector<float> got;
    const bool used_gpu = metal_rmsd::compute_pairwise_rmsd_metal(
        coords.data(), kNConf, kNAtoms, got);
    if (metal_rmsd::is_metal_rmsd_available()) {
        EXPECT_TRUE(used_gpu);
    }
    ASSERT_EQ(got.size(), static_cast<size_t>(kNConf * kNConf));
    for (int i = 0; i < kNConf; ++i) {
        EXPECT_FLOAT_EQ(got[i * kNConf + i], 0.0f);
        for (int j = 0; j < kNConf; ++j) {
            EXPECT_NEAR(got[i * kNConf + j], ref[i * kNConf + j], 1e-4f)
                << "Mismatch at (" << i << ", " << j << ")";
        }
    }
}

TEST(Wave0SafetyScience, MetalRMSDEdgeCasesAreSafe) {
    std::vector<float> dist;
    const float dummy_coords[12] = {0.0f};

    // n_atoms <= 0 must not divide by zero or produce NaN/Inf
    EXPECT_FALSE(metal_rmsd::compute_pairwise_rmsd_metal(dummy_coords, 4, 0, dist));
    ASSERT_EQ(dist.size(), 16u);
    for (float v : dist) EXPECT_FLOAT_EQ(v, 0.0f);

    EXPECT_FALSE(metal_rmsd::compute_pairwise_rmsd_metal(dummy_coords, 3, -5, dist));
    ASSERT_EQ(dist.size(), 9u);
    for (float v : dist) EXPECT_FLOAT_EQ(v, 0.0f);

    // Null coords with n_conf > 1 && n_atoms > 0 must fail safely
    EXPECT_FALSE(metal_rmsd::compute_pairwise_rmsd_metal(nullptr, 3, 2, dist));
    ASSERT_EQ(dist.size(), 9u);
    for (float v : dist) EXPECT_FLOAT_EQ(v, 0.0f);

    // n_conf == 0 clears output
    dist.assign(4, 1.0f);
    EXPECT_TRUE(metal_rmsd::compute_pairwise_rmsd_metal(nullptr, 0, 0, dist));
    EXPECT_TRUE(dist.empty());
}

// ── 9. TurboQuantMetalBridge invalid bit_width rejection ───────────────────

TEST(Wave0SafetyScience, TurboQuantMetalRejectsInvalidBitWidth) {
    const float pi[4] = {1, 0, 0, 1};
    const float vec[2] = {1.0f, 0.0f};
    const float bd[1] = {0.0f};
    const float cent[2] = {-1.0f, 1.0f};
    uint8_t idx[2] = {0, 0};
    float norms[1] = {0.0f};
    float out[2] = {0.0f, 0.0f};

    for (int bad_bw : {0, -1, 32}) {
        EXPECT_FALSE(turboquant_metal_batch_quantize(
            pi, vec, idx, norms, bd, 1, 1, 2, bad_bw));
        EXPECT_FALSE(turboquant_metal_batch_dequantize(
            pi, idx, cent, out, 1, 2, bad_bw));
    }
    // dequantize kernel only has tg_centroids[16] (bit_width <= 4)
    EXPECT_FALSE(turboquant_metal_batch_dequantize(
        pi, idx, cent, out, 1, 2, 5));
}

#endif // FLEXAIDS_USE_METAL

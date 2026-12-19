#include "Vcontacts.h"
#include "soft_wall.h"
#include "GISTEvaluator.h"
#include "HBondEvaluator.h"
#include "hbond_potential.h"
#include "metal_coordination.h"
#include "GISTGrid.h"
#include "ProtocolConfig.h"
#include "ca_rec_flat.h"
#include "EnvFlags.h"
#include "get_yval.h"
// Atom-type-pair contact-surface vector. Gate FLEXAIDDS_CONTACT_PROFILE,
// DEFAULT OFF: unset, begin()/add() are never called, the thread_local
// accumulators stay empty (no allocation) and NOTHING is added to CF. This is
// an instrument, not a term. See contact_profile.h.
#include "contact_profile.h"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <climits>
#include <vector>
#include <unordered_map>
#include <type_traits>

#define DEBUG_LEVEL 0

// Coulomb constant: 332.0637 kcal·Å/(mol·e²)
#define KCOULOMB 332.0637

// ── File-scope magic-static env flags (hoisted from vcfunction body) ─────────
// Each reads the environment exactly once (thread-safe C++11 static init) so
// std::getenv() is never called inside the hot per-contact loop.
static const bool softcore_wal =
    (std::getenv("FLEXAIDDS_SOFTCORE_WAL") != nullptr);
static const double softcore_floor_frac = [](){
    const char* s = std::getenv("FLEXAIDDS_SOFTCORE_FLOOR");
    double v = 0.5;   // default: hard wall below 50 % of contact radius
    if(s){ double p = strtod(s, nullptr); if(p > 0.0 && p < 0.7) v = p; }
    return v;
}();
static const bool dist_weight_con =
    (std::getenv("FLEXAIDDS_DIST_WEIGHT_CON") != nullptr);
static const float con_r0 = []() {
    const char* s = std::getenv("FLEXAIDDS_CON_R0");
    float v = 3.5f;
    if(s){ float p = strtof(s, nullptr); if(p > 0.0f){ v = p; } }
    return v;
}();
static const bool no_sas = (std::getenv("FLEXAIDDS_NO_SAS") != nullptr);

// FLEXAIDDS_CONTACT_PROFILE (default OFF): keep the per-atom-type-pair contact
// SURFACE profile that CF contracts away, so a pose can be described without
// reference to the receptor frame. Hoisted here, like every other gate in this
// file, so the magic-static guard is never touched inside the per-contact loop
// — with the gate off the loop pays one predictable branch on a plain bool and
// nothing else. Adds NOTHING to any CF channel; see contact_profile.h.
static const bool contact_profile_on = flexaids::contact_profile::enabled();
// FLEXAIDDS_GET_YVAL_LUT default OFF (METHODOLOGY.md §1). Same magic-static
// hoist as the flags above — getenv is never in the per-contact loop.
// LUT remains opt-in; the 3-arg get_yval uses this snapshot.
static const bool get_yval_use_lut = flexaids::get_yval_lut_enabled_cached();

// FLEXAIDDS_POLAR_DESOLV_WEIGHT (float >= 0, default 0.0 = OFF): per-ligand-atom
// polar-burial desolvation penalty, folded into the cfs->sas channel (which
// ic2cf already sums into the CF total, so no new struct field / no ic2cf edit
// is needed). Scoped fix for the com-over-burial CF-inversion (1G9V): a polar
// ligand atom that gets buried on binding WITHOUT forming a compensating
// H-bond / salt-bridge / metal coordination pays a desolvation cost. Well
// satisfied polar atoms (s_i -> 1) pay ~0, so deep, H-bonded natives are
// protected. Default 0.0 -> the block is skipped entirely (zero overhead,
// bit-identical). Read once (magic static, thread-safe) — never in the loop.
//   penalty_i = w * P(type_i) * b_i * (1 - s_i)   (>= 0, added to cfs->sas)
//     b_i = 1 - SAS/surfA          buried fraction, clamped to [0,1]
//     s_i = min(1, (|E_hb_i|+|E_elec_i|+|E_mc_i|) / E_ref),  E_ref = 2.5
static const double polar_desolv_weight = [](){
    const char* s = std::getenv("FLEXAIDDS_POLAR_DESOLV_WEIGHT");
    double v = 0.0;
    if(s){ double p = strtod(s, nullptr); if(p > 0.0) v = p; }
    return v;
}();
// Reference satisfaction energy (kcal-scale) that saturates s_i to 1.
static const double polar_desolv_eref = 2.5;
// P(type_i): polar propensity by VCT row (atoms[].type).
//   0.0  C rows 1-5, S rows 17-21, halogens 23-26, DUMMY 39 (and any other)
//   1.0  neutral polar N/O: rows 6-8, 10-14, 16
//   1.75 charged: N.4 (row 9), O.co2 (row 15), P.3 (row 22)
static inline double polar_desolv_ptype(int t){
    switch(t){
        case 9:  case 15: case 22:
            return 1.75;
        case 6:  case 7:  case 8:
        case 10: case 11: case 12: case 13: case 14:
        case 16:
            return 1.0;
        default:
            return 0.0;
    }
}


// ── pb_clash receptor grid cache (Route A hoist) ─────────────────────────────
// The receptor is rigid across all CF evals in one dock session. The cell-list
// grid over receptor atoms (atoms where optres==NULL) is therefore loop-invariant
// and can be built once per dock rather than once per eval.
//
// Invalidation key: (atm_cnt, pb_clash_ratio).  atm_cnt changes between docks;
// pb_clash_ratio is a config value that only changes at dock-init time.
// Within a single dock the receptor atom positions are fixed, so a matching key
// guarantees a valid grid.
//
// Always active whenever pb_clash_weight>0.  This was previously gated behind
// FLEXAIDDS_PB_CLASH_GRID_HOIST (default OFF) as a caution during initial
// testing; the hoist is verified bit-identical, and leaving it opt-in meant a
// config that enabled pb_clash but forgot the env var silently reproduced the
// v134 timeout.  CF math is unchanged — only grid *construction* is skipped on
// evals 2…N.

struct PBClashGridCache {
    // Invalidation key
    int    atm_cnt   = -1;
    double ratio     = -1.0;
    // Cached grid data
    double rmin[3]   = {};
    int    dim[3]    = {};
    double cell      = 0.0;
    double inv_cell  = 0.0;
    std::vector<int>    rec_idx;                        // rigid receptor atom indices
    std::vector<double> rec_vdw;                        // precomputed vdW per rec atom (parallel to rec_idx)
    std::vector<char>   rec_metal;                      // 1 if rec atom is a coordinating metal (parallel to rec_idx)
    std::vector<char>   rec_heavy;                      // 1 if rec atom is a heavy (non-H) atom (parallel to rec_idx)
    std::unordered_map<int, std::vector<int>> grid;     // cell-list: flat cell key → rec_idx positions
    bool valid = false;

    bool matches(int a, double r) const { return valid && (a == atm_cnt) && (r == ratio); }
};
static thread_local PBClashGridCache pb_cache;

// FLEXAIDDS_PB_METAL_CARVEOUT (truthy, default OFF): exclude ligand/receptor
// pairs in which either partner is a coordinating metal (Zn, Fe, Mg, Ca, Mn,
// Co, Ni, Cu) from the pb_clash penalty. Genuine coordination bonds sit at
// ~1.9-2.3 A, well inside pb_clash_ratio*(vdw_i+vdw_j), so without this they
// are scored as hard clashes and fight the cf.metal_coord Morse reward.
// Default OFF → the pair set is unchanged and CF is bit-identical.
// EMPTY-STRING HAZARD, fixed 2026-09-21: the previous form was
//     getenv(X) != nullptr && getenv(X)[0] != '0'
// An empty value is a NON-NULL pointer whose first byte is '\0', and
// '\0' != '0' is true, so X="" -- the natural shell idiom for "off" --
// turned this gate ON. flexaids::env_bool returns the fallback on an empty
// or whitespace-only value and accepts 0/false/no/off. Same fix as
// FLEXAIDDS_WAL_C1. Peers that were already safe test [0] != '\0' first
// (BindingMode.cpp:831, ProtocolConfig.cpp:327, Vcontacts.cpp:2678);
// these three did not.
static const bool pb_metal_carveout = flexaids::env_bool("FLEXAIDDS_PB_METAL_CARVEOUT", false);

// FLEXAIDDS_PB_VDW_CACHED (truthy, default OFF): read the precomputed
// atoms[].pb_vdw_radius (populated once in update_optres() from the structure
// file's element column) instead of re-running posebusters_vdw_radius() on
// get_element(atoms[].type) per ligand atom per eval. Vcontacts.cpp already
// reads the cached field; this brings vcfunction.cpp onto the same source.
//
// NOT a pure perf swap — the two sources are NOT fully interchangeable, which is
// why this is flag-gated rather than applied unconditionally. The cause is the
// READER tables, not the PoseBusters table: `element` records the true element,
// while `type` is a VCT slot, and the readers deliberately map some elements
// onto a different element's slot or onto DUMMY. type -> element via
// get_element() therefore loses the true element for exactly those atoms.
// tests/test_pb_vdw_parity.cpp encodes the reader tables and pins the result:
//   * every element mapped onto its OWN row: identical on both paths (no-op).
//   * iodine: readers assign the BROMINE row (type 25) on purpose, so the type
//     path gives 1.90 while the element path gives the true iodine 2.10.
//   * Na / K: no row in the 40-type table, so they land in DUMMY and the type
//     path falls back to the NRG radius 1.70, against 2.40 / 2.80 by element.
//   * hydrogen: lands in DUMMY too, but the readers give H an NRG radius of
//     exactly 1.20, which IS the PoseBusters H radius — so H does NOT diverge.
// Enabling this widens the clash cutoff for I/Na/K toward the chemically correct
// radius, but it is a scoring change and must be benchmarked before it becomes a
// default. Default OFF → bit-identical.
// EMPTY-STRING HAZARD, fixed 2026-09-21: the previous form was
//     getenv(X) != nullptr && getenv(X)[0] != '0'
// An empty value is a NON-NULL pointer whose first byte is '\0', and
// '\0' != '0' is true, so X="" -- the natural shell idiom for "off" --
// turned this gate ON. flexaids::env_bool returns the fallback on an empty
// or whitespace-only value and accepts 0/false/no/off. Same fix as
// FLEXAIDDS_WAL_C1. Peers that were already safe test [0] != '\0' first
// (BindingMode.cpp:831, ProtocolConfig.cpp:327, Vcontacts.cpp:2678);
// these three did not.
static const bool pb_vdw_cached = flexaids::env_bool("FLEXAIDDS_PB_VDW_CACHED", false);

// FLEXAIDDS_PB_POCKET_DEBUG: emit the per-eval [PB_POCKET] trace line.
static const bool pb_pocket_debug =
    (std::getenv("FLEXAIDDS_PB_POCKET_DEBUG") != nullptr);

// FLEXAIDDS_WAL_COERCIVE: remove WAL_CONTACT_CAP ceiling on the soft-core
// fitness wall so deep clashes can overcome unbounded CF.com overpacking.
// Default OFF → bit-identical to current behaviour.
// EMPTY-STRING HAZARD, fixed 2026-09-21: the previous form was
//     getenv(X) != nullptr && getenv(X)[0] != '0'
// An empty value is a NON-NULL pointer whose first byte is '\0', and
// '\0' != '0' is true, so X="" -- the natural shell idiom for "off" --
// turned this gate ON. flexaids::env_bool returns the fallback on an empty
// or whitespace-only value and accepts 0/false/no/off. Same fix as
// FLEXAIDDS_WAL_C1. Peers that were already safe test [0] != '\0' first
// (BindingMode.cpp:831, ProtocolConfig.cpp:327, Vcontacts.cpp:2678);
// these three did not.
static const bool wal_coercive = flexaids::env_bool("FLEXAIDDS_WAL_COERCIVE", false);
// FLEXAIDDS_WAL_STIFF: override k_wal (default WAL_CONTACT_CAP=50) for
// stiffness sweeps at benchmark time.  0 or unset → existing default.
static const double wal_stiff = [](){
    const char* s = std::getenv("FLEXAIDDS_WAL_STIFF");
    if (!s) return 0.0;
    double v = strtod(s, nullptr);
    return (v > 0.0) ? v : 0.0;
}();

// FLEXAIDDS_WAL_C1: match the soft branch's ARRIVAL SLOPE to the continuation,
// and continue the quadratic above the join instead of freezing it at its join
// value. DEFAULT ON since 2026-09-13 (flip record below). FLEXAIDDS_WAL_C1=0
// reaches the legacy wall and reproduces any arm stored before that commit.
//
// This paragraph read "Default OFF -> bit-identical to current behaviour" until
// 2026-09-21, contradicting both the flip record 30 lines down and the
// env_bool(..., true) at the declaration. A reader who stopped at the first
// paragraph got the wrong default.
//
// WHAT IT FIXES, both measured 2026-09-12 at cr=3.50, o_soft=0.40, k_wal=50:
//   join kink   dE/do 0.029994 -> 4.916560 (164x) becomes 44.91 -> 44.91
//   soft band   the shipped physical wall is SOFTER than the capped quadratic
//               it replaced on 789 of 2500 sampled overlaps, worst deficit
//               -26.4924 against a per-contact cap of 50. Under the quadratic
//               continuation that becomes 1 of 2500 at -2.4e-07, which is the
//               float o_soft, not structure.
//
// DEFAULT-FLIP CONDITION -- RATIFIED BY THE PROJECT OWNER 2026-09-12,
// AND ITS GATE METRIC RETIRED BY THE SAME OWNER 2026-09-21. The flip stands and
// the default stays ON; what is retired is oracle-in-pool as the metric that
// decides it. Read the retirement before using the condition below for anything.
//
// WHY RETIRED: oracle-in-pool is dominated by POOL DEPTH, not by the wall form.
// Measured over 252 arm-target cells: at the 150-pose write cap oracle-in-pool
// is 0.589, below the cap 0.986 -- a difference of 0.396, Fisher exact
// p < 0.0001, with 46 of the 48 oracle failures occurring in capped cells
// against 2 below. That nuisance effect is ~8x the +0.05 A wall effect the gate
// was asked to resolve, so the gate decides on pool depth rather than on the
// thing being gated.
//
// INDEPENDENTLY REPRODUCED 2026-09-21 on the paired wall campaign
// (campaigns/wall_paired_85, both arms docked separately, seed 20260919):
// removing the 9 truncated-pool cells from the 82 scored moved the reach
// (oracle-in-pool) endpoint from median +0.0564 A, bootstrap CI95
// [+0.0080, +0.1033], to +0.0459 A, CI95 [+0.0000, +0.0743] -- its sign becomes
// unresolved -- while the ELECTION endpoint did not move at all: +0.0521 A,
// CI95 [+0.0334, +0.0753], to +0.0530 A, CI95 [+0.0341, +0.0753]. The reach
// signal was substantially an artefact of unequal pool depth between arms.
//
// CONSEQUENCE FOR ANY FUTURE GATE ON THIS FLAG: a pool-based endpoint must be
// pool-matched BY CONSTRUCTION -- same restart count, same write cap, equality
// verified per cell before scoring -- never corrected after the fact. The
// election endpoint is the one that survived scrutiny here; prefer it.
//
// The condition as originally ratified, kept verbatim for provenance:
// The default flips to c1_match once the validation arm completes and shows NO
// REGRESSION in oracle-in-pool. The bar is explicitly NOT "demonstrated
// improvement": this is a correctness fix to a wall that rewards
// interpenetration past 1.0 A of overlap, and an improvement bar would leave a
// known non-physical potential in place indefinitely with a gate beside it as
// evidence someone knew. The legacy form stays reachable by gate so stored arms
// remain reproducible.
//
// WHAT "NO REGRESSION" CAN MEAN AT THIS n, measured 2026-09-12 from the three
// stored same-protocol arms (oracle-in-pool, symcorr, <2.0 A, n=84):
//   per-arm rates          guard 67/84, seed2 68/84, seed3 69/84
//   seed-only churn        5 / 8 / 5 discordant pairs, |net| never exceeds 2
//   resolvable effect      at ~6 discordant a 6/0 split is needed for p<0.05;
//                          at 4 discordant NO split reaches it
//   bootstrap over targets 95% CI on a same-protocol net is [-3, +8] targets
// So a null arm rules out regressions worse than about -3.6 pp and nothing
// below 6 targets one-way is resolvable. The arm is insurance against a LARGE
// regression, not a discovery experiment -- record it that way in the result.
// DEFAULT FLIPPED TO ON, 2026-09-13, on the pre-registered condition above.
// EVIDENCE (wall_pilot_20260912T234850Z, 24 cells, engine bb31a833 QUALIFIED,
// ga 1000x1000, 3 restarts, seed 12345, budget 600, paired within target):
//   admissible   12 of 12 targets; 0 censored, 0 vacuous -- the gate was reached
//                 on every cell, so no target is measuring an inert knob
//   paired delta  median +0.0442 A in best_cluster_rmsd (ON - OFF, negative =
//                 ON better); bootstrap CI95 [-0.5212, +0.6069] INCLUDES ZERO
//   split         5 improved, 7 worse, 0 tied
//   rescue        1KZK and 1MQ6 saturated the 600 cap and were censored by the
//                 pre-registered clause; both were re-run at cap 1500 and came
//                 back uncensored (1KZK needed 1283 clusters, >2x the 600 cap).
//                 The endpoint is paired WITHIN target, so the per-target cap
//                 difference does not bias the delta.
//   NOTE          on the 10 admissible targets alone the median was -0.0439 A.
//                 Adding the two rescued targets FLIPPED THE SIGN to +0.0442 and
//                 narrowed the interval. Both are indistinguishable from zero, but
//                 the 10-target figure must not be quoted: two targets reversed it.
//   determinism   every restart NOT at the cap reproduced EXACTLY between the
//                 cap-600 and cap-1500 runs (1MQ6 OFF 507/-/557 both times), so
//                 the cap was the sole cause of the censoring
// That is a NULL, which is what the pre-registration predicted and what the bar
// was written to accept. It rules out a large regression; it does not and was
// never sized to demonstrate an improvement. Do not cite it as one.
//
// Reading the flag now goes through flexaids::env_bool rather than a raw getenv
// on byte 0. The old form read FLEXAIDDS_WAL_C1="" as ENABLED, because the first
// byte of an empty string is '\0' and '\0' != '0' -- so the natural way to
// express "off" in a shell turned the gate ON. env_bool returns the fallback on
// an empty or whitespace-only value and accepts 0/false/no/off, so
// FLEXAIDDS_WAL_C1=0 is now the documented way to reach the legacy wall and
// reproduce any arm stored before this commit.
static const bool wal_c1 = flexaids::env_bool("FLEXAIDDS_WAL_C1", true);

// ── FLEXAIDDS_WAL_CAP_MODE — receptor-state-conditional per-contact ceiling ──
//
// WHY. FlexAID's contact function uses IMPLICIT solvation: absence of an atom
// means that space is water. That is coherent for a RIGID receptor, where empty
// space really is bulk solvent. It breaks for a FLEXIBLE receptor: when the GA
// rotates a side chain away, the vacated space reads as "water", and water is
// cheap to displace. The only term that could charge for burying into that
// space is the wall — and WAL_CONTACT_CAP bounds it at 50 per contact, so
// evict-then-bury has a FIXED maximum cost no matter how deep the burial goes.
//
// FLEXAIDDS_WAL_COERCIVE already lifts that ceiling, but it lifts it GLOBALLY:
// rigid-receptor contacts, ligand-intramolecular contacts and cofactor contacts
// all lose their ceiling too. This gate is the selective version — it lifts the
// ceiling ONLY on contacts where at least one partner is an atom the GA is
// actually allowed to move.
//
//   legacy  (default, and any unrecognised value)
//           Every contact keeps WAL_CONTACT_CAP exactly as today.
//           BIT-IDENTICAL to HEAD: the predicate below is never evaluated.
//   flex    Contacts that involve a FLEXED receptor side-chain atom get their
//           ceiling lifted; every other contact keeps the capped path
//           byte-for-byte.
//
// See wal_contact_touches_flexed() below for the attribution rule, and
// wal_cap_flex for the (optional) finite replacement ceiling.
// Plain file-static constants rather than a global enum: this is a .cpp, and a
// named global enum here would be an ODR hazard for any other TU.
static constexpr int WAL_CAP_LEGACY = 0;
static constexpr int WAL_CAP_FLEX   = 1;
static const int wal_cap_mode = [](){
    const char* s = std::getenv("FLEXAIDDS_WAL_CAP_MODE");
    if (!s || s[0] == '\0')          return WAL_CAP_LEGACY;
    if (std::strcmp(s, "legacy") == 0) return WAL_CAP_LEGACY;
    if (std::strcmp(s, "flex")   == 0) return WAL_CAP_FLEX;
    fprintf(stderr,
            "[WAL_CAP] WARNING: unrecognised FLEXAIDDS_WAL_CAP_MODE='%s'; "
            "falling back to 'legacy' (today's capped behaviour). "
            "Accepted values: legacy | flex\n", s);
    fflush(stderr);
    return WAL_CAP_LEGACY;
}();

// FLEXAIDDS_WAL_CAP_FLEX: OPTIONAL finite replacement ceiling, in CF units, for
// the flex-involving contacts selected by FLEXAIDDS_WAL_CAP_MODE=flex.
//
//   unset / <= 0 (default)
//       Overlap-quadratic wall (FA->soft_wall_cutoff > 0, which is the LIVE
//       production path — DatasetRunner emits soft_wall_cutoff 0.40 and
//       config_parser.cpp:164 defaults to 0.40): NO ceiling on flex contacts.
//       That is safe because the v43 wall grows only quadratically in the
//       overlap, exactly the regime FLEXAIDDS_WAL_COERCIVE already exercises.
//       Legacy hard r^-12 wall (FA->soft_wall_cutoff == 0): the ceiling is
//       DELIBERATELY RETAINED. r^-12 is unbounded as d -> 0 (KWALL=1e6, so a
//       0.5 A contact is O(1e9)) and silently uncapping it would not be a
//       "lift", it would be a numerical detonation. Lifting that path requires
//       an explicit finite value below.
//   > 0 That value replaces WAL_CONTACT_CAP as the ceiling on flex contacts,
//       on BOTH wall paths. Use this for a bounded sweep (e.g. 200, 500).
//
// A value BELOW WAL_CONTACT_CAP would TIGHTEN the ceiling rather than lift it,
// i.e. do the opposite of what this gate is named for. Refuse it loudly instead
// of silently inverting the experiment.
static const double wal_cap_flex = [](){
    const char* s = std::getenv("FLEXAIDDS_WAL_CAP_FLEX");
    if (!s || s[0] == '\0') return 0.0;
    const double v = strtod(s, nullptr);
    if (v <= 0.0) return 0.0;
    if (v < WAL_CONTACT_CAP) {
        fprintf(stderr,
                "[WAL_CAP] WARNING: FLEXAIDDS_WAL_CAP_FLEX=%g is below "
                "WAL_CONTACT_CAP=%g. That would TIGHTEN the flex-contact "
                "ceiling, not lift it. Ignoring (flex contacts stay uncapped "
                "on the soft-core path).\n", v, WAL_CONTACT_CAP);
        fflush(stderr);
        return 0.0;
    }
    return v;
}();

// Per-contact attribution of a wall contact to a FLEXED receptor side chain,
// derived WITHOUT touching any red-flag file (Vcontacts.cpp/.h, gaboom.cpp,
// ic2cf.cpp, buildlist.cpp are neither read nor modified for this).
//
// The chain of custody, all in files that are readable:
//   * build_rotamers.cpp:307-323 registers an OptRes for a protein side chain
//     ONLY when that side chain actually has accepted rotamers
//     (residue[kres].trot > 0) and sets .type = 0 there ("0: side-chain
//     (protein)"). A side chain with no accepted rotamer never gets one and is
//     therefore rigid.
//   * Mol2Reader.cpp:430 / SdfReader.cpp:760 set the LIGAND's OptRes .type = 1.
//   * update_optres.cpp assigns atoms[j].optres for every atom of an OptRes
//     residue EXCEPT protein backbone atoms
//     (`residue[ofres].type != 0 || !atoms[j].isbb`), so for a protein residue
//     only the SIDE-CHAIN atoms — precisely the ones a rotamer change moves —
//     carry the back-pointer.
//
// So `optres != NULL && optres->type == 0` is exactly "this atom is a movable
// side-chain atom of a residue the GA is allowed to rotate". Everything else —
// rigid receptor, backbone, cofactor, ion, ligand — is false.
//
// LIMIT, stated plainly: this is receptor-FLEXIBILITY attribution, not
// receptor-MOTION attribution. It does not ask whether the side chain moved
// away from its crystal rotamer on THIS pose; the crystal-rotamer answer lives
// in residue[].rot, which is written by ic2cf.cpp (red-flag). Charging by
// "is movable" rather than "did move" is the conservative choice anyway: the
// crystal rotamer keeps the same, stricter wall as every rotated one, so the
// gate cannot make the native side-chain placement look artificially good.
static inline bool wal_contact_touches_flexed(const atom* atoms, int a0, int a1)
{
    const OptRes* o0 = atoms[a0].optres;
    if (o0 != NULL && o0->type == 0) return true;
    const OptRes* o1 = atoms[a1].optres;
    if (o1 != NULL && o1->type == 0) return true;
    return false;
}


// ── FLEXAIDDS_SOLVATION_REF — freeze the implicit-solvent reference ─────────
//
// WHY. FlexAID scores with IMPLICIT solvation: the absence of an atom means
// that space is water. Every scored atom's residual solvent-accessible surface
// S(i,w) — the sphere area left after every Voronoi contact area is subtracted
// (`SAS -= area;` in the contact loop below) — is priced against the solvent
// pseudo-type row of the energy matrix, eps(i,w).
//
// That is coherent for a RIGID receptor, where empty space really IS bulk
// solvent. It breaks for a FLEXIBLE receptor. When the GA rotates a side chain
// away, the vacated volume becomes "empty", and the model cannot tell genuine
// bulk solvent from space that is empty ONLY because the search evicted a
// protein atom from it. Both read as water. So the ligand-solvent term is
// re-priced against a receptor envelope the search itself invented.
//
//   dynamic  (default, and any unrecognised value)
//            The solvent reference is whatever the receptor looks like RIGHT
//            NOW. Exactly today's behaviour, bit-identical.
//   crystal  The solvent reference is frozen at the INPUT receptor conformation
//            (rotamer index 0 — see the naming caveat below). Ligand surface
//            that is solvent-exposed only because a movable side chain vacated
//            the space in front of it is REMOVED from the solvent term.
//
// EXACT DEFINITION OF WHAT `crystal` COMPUTES — this is the whole point of the
// gate, so it is spelled out rather than summarised.
//
//   Let i be a LIGAND atom (its OptRes type is 1) with solvent-expanded radius
//   R_i = radius_i + Rw, centred at c_i, and let
//       S_live(i) = 4*PI*R_i^2 - sum_j A_voronoi(i,j)
//   be the residual computed by the loop below against the LIVE receptor.
//
//   For each flexible side chain r that is currently OFF its input conformer
//   (residue[r].trot > 0 AND residue[r].rot > 0) let A_r^0 be its atom block in
//   the INPUT conformation (atoms[residue[r].fatm[0] .. latm[0]]) and A_r^live
//   the SAME atoms in the live rotamer block (atoms[residue[r].fatm[rot] + k]).
//   build_rotamers.cpp:126 copies the whole residue verbatim into every rotamer
//   block, so those two blocks are parallel, same length, same order, same
//   radii — index k in one is the same physical atom as index k in the other.
//
//   Define the per-pair occlusion
//       cap(R_i, R_j, d) = area of i's expanded sphere lying beyond the plane
//                          through the intersection circle of the two expanded
//                          spheres  =  2*PI*R_i*h,
//                          h = R_i - (d^2 + R_i^2 - R_j^2)/(2d),  clamped to
//                          [0, 2R_i], and 0 when d >= R_i + R_j.
//   That cutting plane is the RADICAL plane of the pair, i.e. exactly the plane
//   the additively-weighted Voronoi face of (i,j) lies in, so cap() and the
//   A_voronoi() the loop subtracts are areas of the same surface cut by the same
//   plane; cap() is the face BEFORE truncation by other neighbours and is
//   therefore an upper bound on it (see BIAS below).
//
//   Then
//       Vacated(i) = sum over moved side chains r of
//                        max( 0,  sum_{a in A_r^0}    cap(R_i, R_a, |c_i - c_a|)
//                               - sum_{a in A_r^live} cap(R_i, R_a, |c_i - c_a|) )
//       S_solv(i)  = max( 0, S_live(i) - Vacated(i) )
//   and S_solv(i) replaces S_live(i) IN THE SOLVENT TERM ONLY.
//
// WHAT HAPPENS TO A CONTACT WHERE THE CRYSTAL HAD AN ATOM AND THE FLEXED
// RECEPTOR DOES NOT — the question this gate exists to answer:
//   That surface is priced as NOTHING. It is removed from the solvent term and
//   it is NOT converted into a phantom protein contact. We deliberately do not
//   credit eps(i, type_of_the_absent_atom) * area, because that would invent an
//   interaction with an atom that is not there (and would need a matching wall
//   term for an overlap that does not exist). The claim `crystal` makes is the
//   weaker, defensible one: "this is not bulk water", not "this is still
//   protein". Charging for the eviction itself is a SEPARATE term
//   (receptor_strain.h, FLEXAIDDS_RECEPTOR_STRAIN) and is not duplicated here.
//
// FOUR PROPERTIES THAT FALL OUT OF THE per-residue max(0, crystal - live) FORM:
//   1. A side chain that did not move contributes EXACTLY 0.0 — the two sums are
//      over identical coordinates and identical radii, term by term. No
//      tolerance, no epsilon, no "did it move enough" threshold is needed.
//   2. Backbone atoms and CB, which are copied unchanged into every rotamer
//      block and do not move under a chi rotation, cancel exactly for the same
//      reason. They cannot leak a spurious charge.
//   3. A side chain that moved TOWARD the ligand yields a negative net and is
//      clamped to 0: `crystal` NEVER ADDS solvent surface, it only withholds it.
//      The correction is deliberately ONE-SIDED. Space that is empty in the
//      input conformer but occupied now is already handled correctly by the live
//      contact and wall terms; re-pricing it as water would be a second bug.
//   4. Per-residue rather than global clamping, so a side chain that swung
//      closer cannot pay for one that swung away.
//
// SCOPE: LIGAND ATOMS ONLY (optres->type == 1). The flexed side chain's OWN
// atoms keep the live reference: a side chain that rotates out into bulk really
// is more solvated, and withholding that would be a different claim than the one
// this gate makes.
//
// NAMING CAVEAT, stated plainly: "crystal" is the INPUT receptor conformation,
// i.e. rotamer index 0, which is the conformer as read from the receptor file.
// It is the crystal conformer only if the receptor file is the crystal. With
// `receptor_rotamer_prep` (a STATIC pre-relaxation that rewrites side chains
// before docking) the frozen reference is the PREPPED conformation, not the
// deposited one. dock_config.json records both keys so a reader can tell.
//
// BIAS, stated plainly: cap() is an upper bound on the Voronoi face area it is
// compared against (the face is the cap truncated by every other neighbour's
// plane), so Vacated(i) can over-estimate the withheld area for an atom with
// many crowding neighbours. Two things bound the damage: the subtraction is
// crystal-MINUS-live over the same atoms with the same estimator, so the bias
// largely cancels, and S_solv is clamped at 0. The residual bias direction is
// "withholds slightly too much solvent surface", never "invents surface".
//
// The exact Voronoi answer — re-running the tessellation against the input
// conformer — needs Vcontacts.cpp, which is a red-flag file in this repository.
// It was neither read nor modified for this gate. See the notes file.
static constexpr int SOLV_REF_DYNAMIC = 0;
static constexpr int SOLV_REF_CRYSTAL = 1;
static const int solvation_ref_mode = [](){
    const char* s = std::getenv("FLEXAIDDS_SOLVATION_REF");
    if (!s || s[0] == '\0')             return SOLV_REF_DYNAMIC;
    if (std::strcmp(s, "dynamic") == 0) return SOLV_REF_DYNAMIC;
    if (std::strcmp(s, "crystal") == 0) return SOLV_REF_CRYSTAL;
    fprintf(stderr,
            "[SOLV_REF] WARNING: unrecognised FLEXAIDDS_SOLVATION_REF='%s'; "
            "falling back to 'dynamic' (today's behaviour). "
            "Accepted values: dynamic | crystal\n", s);
    fflush(stderr);
    return SOLV_REF_DYNAMIC;
}();

// One atom of a moved side chain, carried in BOTH conformations at once so the
// crystal-minus-live difference is formed over the same physical atom.
struct SolvRefAtom {
    double cx, cy, cz;   // input-conformer (rotamer 0) centre
    double lx, ly, lz;   // live (rotamer residue[].rot) centre
    double Rc;           // input-conformer solvent-expanded radius, 0 => ignore
    double Rl;           // live solvent-expanded radius, 0 => ignore
};

// Half-open range begin..end-1 into the flat SolvRefAtom vector, one per moved
// side chain. The max(0,.) clamp is applied PER RANGE.
struct SolvRefResidue {
    int begin;
    int end;
};

// Build the occluder table for one evaluation. residue[].rot is written by
// ic2cf() before vcfunction() is entered (ic2cf.cpp:270 is the call site) and is
// constant for the whole call, so this is loop-invariant and is built once.
// Only called when the gate is on; in `dynamic` mode both vectors stay empty.
static void solvref_collect(const FA_Global* FA, const atom* atoms, const resid* residue,
                            std::vector<SolvRefAtom>& flat,
                            std::vector<SolvRefResidue>& res)
{
    if (FA == NULL || atoms == NULL || residue == NULL) return;
    if (FA->flex_res == NULL || FA->nflxsc <= 0) return;

    for (int i = 0; i < FA->nflxsc; ++i) {
        const int ires = FA->flex_res[i].inum;
        if (ires <= 0 || ires > FA->res_cnt) continue;
        const resid* R = &residue[ires];
        if (R->trot <= 0) continue;                     // no accepted rotamer: rigid
        if (R->fatm == NULL || R->latm == NULL) continue;
        const int rot = R->rot;
        if (rot <= 0 || rot > R->trot) continue;        // still ON the input conformer
        const int f0 = R->fatm[0];
        const int l0 = R->latm[0];
        const int fr = R->fatm[rot];
        if (f0 <= 0 || l0 < f0 || fr <= 0) continue;
        const int n = l0 - f0 + 1;
        if (l0 > FA->atm_cnt) continue;
        if (fr + n - 1 > FA->atm_cnt) continue;         // malformed block: refuse to read it

        const int begin = static_cast<int>(flat.size());
        for (int k = 0; k < n; ++k) {
            const atom* ac = &atoms[f0 + k];
            const atom* al = &atoms[fr + k];
            if (!(ac->radius > 0.0f) && !(al->radius > 0.0f)) continue;
            SolvRefAtom s;
            s.cx = static_cast<double>(ac->coor[0]);
            s.cy = static_cast<double>(ac->coor[1]);
            s.cz = static_cast<double>(ac->coor[2]);
            s.lx = static_cast<double>(al->coor[0]);
            s.ly = static_cast<double>(al->coor[1]);
            s.lz = static_cast<double>(al->coor[2]);
            s.Rc = (ac->radius > 0.0f) ? (static_cast<double>(ac->radius) + static_cast<double>(Rw)) : 0.0;
            s.Rl = (al->radius > 0.0f) ? (static_cast<double>(al->radius) + static_cast<double>(Rw)) : 0.0;
            flat.push_back(s);
        }
        if (static_cast<int>(flat.size()) > begin) {
            SolvRefResidue rr;
            rr.begin = begin;
            rr.end   = static_cast<int>(flat.size());
            res.push_back(rr);
        }
    }
}

// Area of the part of i's solvent-expanded sphere occluded by j's — the
// spherical cap cut off by the radical plane of the pair. `d2` is the SQUARED
// centre distance so the common "far apart, nothing occluded" case costs no
// sqrt. Standard Lee-Richards pairwise identity; no fitted constant.
static inline double solvref_cap_area(double Ri, double Rj, double d2)
{
    if (!(Ri > 0.0) || !(Rj > 0.0)) return 0.0;
    const double sum = Ri + Rj;
    if (d2 >= sum * sum) return 0.0;
    const double d = std::sqrt(d2);
    if (!(d > 0.0)) return (Rj >= Ri) ? (4.0 * PI * Ri * Ri) : 0.0;  // concentric
    double h = Ri - (d * d + Ri * Ri - Rj * Rj) / (2.0 * d);
    if (h <= 0.0) return 0.0;
    if (h >= 2.0 * Ri) return 4.0 * PI * Ri * Ri;                    // i inside j
    return 2.0 * PI * Ri * h;
}

// Vacated(i): see the long comment above for the definition and the clamps.
static inline double solvref_vacated_area(double x, double y, double z, double Ri,
                                          const std::vector<SolvRefAtom>& flat,
                                          const std::vector<SolvRefResidue>& res)
{
    double vacated = 0.0;
    for (std::size_t r = 0; r < res.size(); ++r) {
        double occ_crystal = 0.0;
        double occ_live    = 0.0;
        for (int k = res[r].begin; k < res[r].end; ++k) {
            const SolvRefAtom& s = flat[static_cast<std::size_t>(k)];
            double dx = x - s.cx, dy = y - s.cy, dz = z - s.cz;
            occ_crystal += solvref_cap_area(Ri, s.Rc, dx*dx + dy*dy + dz*dz);
            dx = x - s.lx; dy = y - s.ly; dz = z - s.lz;
            occ_live    += solvref_cap_area(Ri, s.Rl, dx*dx + dy*dy + dz*dz);
        }
        const double net = occ_crystal - occ_live;
        if (net > 0.0) vacated += net;   // per-residue clamp: never ADD solvent
    }
    return vacated;
}


// FLEXAIDDS_CONTACTS_EPOCH: O(1) clear of FA->contacts (avoids a
// MAX_ATOM_NUMBER-sized memset every eval; see below). Default off —
// legacy memset-every-call behavior is unchanged unless this is set.
static const bool contacts_epoch_mode =
    (std::getenv("FLEXAIDDS_CONTACTS_EPOCH") != nullptr);

// FLEXAIDDS_RIGID_FASTPATH: live getenv via env_bool (no pre-main snapshot).

// provided by Vcontacts.cpp (sibling). Weak stubs keep this TU linkable
// until those helpers land; a strong definition in Vcontacts.cpp wins.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((weak))
#endif
const int* vc_scorable_indices(int* n)
{
    if (n) *n = 0;
    return nullptr;
}
#if defined(__GNUC__) || defined(__clang__)
__attribute__((weak))
#endif
bool vc_fastpath_active()
{
    return false;
}

namespace {
template<typename T, typename = void>
struct vc_has_scorable_fields : std::false_type {};

template<typename T>
struct vc_has_scorable_fields<T, std::void_t<
    decltype(std::declval<T&>().scorable_list),
    decltype(std::declval<T&>().n_scorable)>> : std::true_type {};

template<typename VC_T>
const int* vcfunction_scorable_list_impl(VC_T* VC, int* n)
{
    *n = 0;
    if constexpr (vc_has_scorable_fields<VC_T>::value) {
        if (VC->n_scorable > 0 && VC->scorable_list) {
            *n = VC->n_scorable;
            return VC->scorable_list;
        }
    }
    int hn = 0;
    const int* h = vc_scorable_indices(&hn);
    if (h && hn > 0) {
        *n = hn;
        return h;
    }
    return nullptr;
}

inline const int* vcfunction_scorable_list(VC_Global* VC, int* n)
{
    return vcfunction_scorable_list_impl(VC, n);
}

// Null Calc[i].atom for score==true. Fastpath walks the scorable list when
// the flag is on and a list is available; otherwise the original O(N) loop.
inline void vc_null_scorable_atoms(VC_Global* VC, int atm_cnt_real, bool use_list)
{
    int n = 0;
    const int* idx = use_list ? vcfunction_scorable_list(VC, &n) : nullptr;
    if (idx && n > 0) {
        for (int k = 0; k < n; ++k) {
            const int i = idx[k];
            if (i >= 0 && i < atm_cnt_real)
                VC->Calc[i].atom = NULL;
        }
        return;
    }
    for(int i=0;i<atm_cnt_real;i++){
        if(VC->Calc[i].score){
            VC->Calc[i].atom = NULL;
        }
    }
}
} // namespace

double vcfunction(FA_Global* FA,VC_Global* VC,atom* atoms,resid* residue, std::vector<std::pair<int,int> > & intraclashes, bool* error)
{
	int    rnum=0;
	int    type=1;
	
	// reset all values pointed
	// contacts[] is a per-atom "already visited this eval" flag, read via
	// truthy check and written as 1 (see the two use sites below). In the
	// default (legacy) path we still memset it to 0 every call — bit-identical
	// to before. Under FLEXAIDDS_CONTACTS_EPOCH we instead stamp visited slots
	// with a monotonically increasing per-eval epoch and treat any slot whose
	// stamp != current epoch as unset, making the "clear" O(1) instead of an
	// O(MAX_ATOM_NUMBER) memset. The counter lives INSIDE the buffer it stamps
	// (slot CONTACTS_EPOCH_SLOT) so that a shallow FA_Global copy — which every
	// per-thread workspace in gaboom.cpp/VoronoiCFBatch.h performs, and which
	// gaboom.cpp repeats at every generation boundary — cannot separate the two
	// and rewind the counter against a resident stamp buffer. See flexaid.h
	// (contacts_epoch_begin) for the full invariant and tests/test_contacts_epoch.cpp.
	if(contacts_epoch_mode){
		contacts_epoch_begin(FA->contacts);
	} else {
		// Legacy path: the epoch slot is never read, so it is left untouched
		// here — this memset is byte-for-byte the pre-epoch behaviour.
		memset(FA->contacts,0,MAX_ATOM_NUMBER*sizeof(int));
	}
	memset(FA->contributions,0,FA->ntypes*FA->ntypes*sizeof(float));

	// ── FLEXAIDDS_CONTACT_PROFILE (default OFF) ─────────────────────────────
	// Start this evaluation's atom-type-pair contact-surface vector. Sized from
	// FA->ntypes so the packed length is ntypes*(ntypes+1)/2 — 820 for the
	// 40-type MC_st0r5.2_6 matrix. Reset here, next to the FA->contributions
	// memset it is the surface-side twin of: contributions[] holds the CF the
	// engine credited per type pair, this holds the AREA that produced it.
	// Gate OFF -> never called -> the accumulator never allocates.
	if(contact_profile_on){ flexaids::contact_profile::begin(FA->ntypes); }

	// reset CF values
	for(int j=0; j<FA->num_optres; ++j){
		FA->optres[j].cf.rclash=0;
		FA->optres[j].cf.wal=0.0;
		FA->optres[j].cf.com=0.0;
		FA->optres[j].cf.con=0.0;
		FA->optres[j].cf.elec=0.0;
		FA->optres[j].cf.gist=0.0;
		FA->optres[j].cf.hbond=0.0;
		FA->optres[j].cf.gist_desolv=0.0;
		FA->optres[j].cf.metal_coord=0.0;
		FA->optres[j].cf.entropy=0.0;
		FA->optres[j].cf.pb_clash=0.0;
		FA->optres[j].cf.sas=0.0;
		FA->optres[j].cf.totsas=0.0;
	}
	
	double permea = (double)FA->permeability;
	double dee_clash = (double)FA->dee_clash;

	// Lever 2: per-optres VCT contact tally for intensive CF.com normalization.
	// Only allocated/used when the flag is set so the default path is unchanged.
	std::vector<long> vct_ncon;
	if(FA->vct_normalize_contacts){ vct_ncon.assign(FA->num_optres, 0); }

	// ── FLEXAIDDS_SOLVATION_REF=crystal: crystal-envelope occluder table ────────
	// Built once per evaluation because residue[].rot is fixed for the whole
	// call. In the default `dynamic` mode both vectors stay default-constructed
	// and empty (no allocation), solvref_collect() is never called, and the
	// per-atom hook further down is skipped by an empty-vector test — so the
	// solvent term is computed from the same double it was before this patch.
	std::vector<SolvRefAtom>    solvref_atoms;
	std::vector<SolvRefResidue> solvref_res;
	if(solvation_ref_mode == SOLV_REF_CRYSTAL){
		solvref_collect(FA, atoms, residue, solvref_atoms, solvref_res);
	}
	
	// allocate
	//float  matrix[FA->ntypes*FA->ntypes];
	/*
	// empty surface matrix values
	for(i=0;i<FA->ntypes;++i){
	for(j=0;j<FA->ntypes;++j){
	matrix[i][j]=0.0;
	}
	}
	*/  
    
	//printf("=============NEW INDIVIDUAL==============\n");
    
	double clash_value;
	*error = false;
	int rv = Vcontacts(FA,atoms,residue,VC,&clash_value,false);
	if(rv < 0){
		*error = true;
		
		vc_null_scorable_atoms(VC, FA->atm_cnt_real,
		                       flexaids::rigid_fastpath_requested());
		
		if(!FA->vindex){ free(VC->box); }
		
		if(rv == -1){
			FA->skipped++;
			return(POLYHEDRON_PENALTY);
		}else if(rv == -2){
			FA->clashed++;
			return(clash_value);
		}
	}
	
	int fp_n = 0;
	const int* fp_idx = nullptr;
	if (flexaids::rigid_fastpath_requested())
		fp_idx = vcfunction_scorable_list(VC, &fp_n);
	const bool use_fp = (fp_idx != nullptr && fp_n > 0);

	for(int k=0; k<(use_fp ? fp_n : FA->atm_cnt_real); ++k) {
		const int i = use_fp ? fp_idx[k] : k;
		if(VC->Calc[i].atom == NULL) continue;
		
		cfstr* cfs = NULL;
#if DEBUG_LEVEL > 0
		cfstr cfs_atom;
#endif

		// ── DIAGNOSTIC (temporary): which quantity is out of range here?
		// ASan put the BUS at the optres dereference below, on a high address.
		// Three candidates, all raw pointers into reallocatable arrays:
		//   VC->Calc[i].atom -> atoms      (realloc build_rotamers.cpp:136)
		//   FA->num_atm[..]  -> bad index  (rotamer atoms never registered)
		//   atoms[].optres   -> FA->optres (realloc build_rotamers.cpp:308)
		// Report, do not guess. Set FLEXAIDDS_VCF_DIAG=0 to disable.
		static int vcf_diag_hits = 0;
		{
			// getenv ONCE, not per atom per evaluation: this is the CF hot loop.
			static const bool diag = [](){ const char* d = getenv("FLEXAIDDS_VCF_DIAG");
			                              return !(d && d[0] == '0'); }();
			if(diag){
				const atom* abase = atoms;
				const atom* atop  = atoms + FA->atm_cnt + 1;
				const atom* ca    = VC->Calc[i].atom;
				int bad_calc = (ca < abase || ca >= atop);
				int anum = bad_calc ? -1 : ca->number;
				int bad_num = (!bad_calc && (anum < 0 || anum >= MAX_ATOM_NUMBER));
				int az = (bad_calc || bad_num) ? -1 : FA->num_atm[anum];
				int bad_az = (az < 1 || az > FA->atm_cnt);
				int bad_optres = 0;
				if(!bad_az && atoms[az].optres != NULL && FA->optres != NULL){
					const OptRes* olo = FA->optres;
					const OptRes* ohi = FA->optres + FA->num_optres;
					bad_optres = (atoms[az].optres < olo || atoms[az].optres >= ohi);
				}
				if((bad_calc || bad_num || bad_az || bad_optres) && vcf_diag_hits < 6){
					vcf_diag_hits++;
					fprintf(stderr,
					  "[VCF-DIAG] k=%d i=%d | Calc.atom=%p in[%p,%p)=%d | number=%d ok=%d | "
					  "atomzero=%d atm_cnt=%d ok=%d | optres=%p in[%p,%p)=%d num_optres=%d\n",
					  k, i, (const void*)ca, (const void*)abase, (const void*)atop, !bad_calc,
					  anum, !bad_num, az, FA->atm_cnt, !bad_az,
					  (bad_az ? NULL : (const void*)atoms[az].optres),
					  (const void*)FA->optres,
					  (const void*)(FA->optres ? FA->optres + FA->num_optres : NULL),
					  !bad_optres, FA->num_optres);
					fflush(stderr);
				}
				if(bad_calc || bad_num || bad_az || bad_optres) continue;  // skip, do not fault
			}
		}

		// atom from which contacts are calculated
		int atomzero = FA->num_atm[VC->Calc[i].atom->number];
		
		// number of constraints for atomzero
		int nconszero = atoms[atomzero].ncons;
		
		if(atoms[atomzero].optres != NULL)
		{
			// the residue optimizable
			rnum = atoms[atomzero].optres->rnum;
			type = atoms[atomzero].optres->type;
			cfs = &atoms[atomzero].optres->cf;
		}
		else
		{
			continue;
		}
		
		//printf("-------------------------------\nAtom[%4d]=%s in Residue[%4d]\n",VC->Calc[i].atom->number,atoms[FA->num_atm[VC->Calc[i].atom->number]].name,VC->Calc[i].residue->number);
		
		
#if DEBUG_LEVEL > 0
		double com_atm=0.0;
		double Ewall_atm=0.0;
#endif
		
		double radA  = (double)VC->Calc[i].atom->radius;
		double radoA = radA + Rw;
		
		double SAS = 4.0*PI*radoA*radoA;
       		double surfA = SAS;
		
		if(FA->useacs && atoms[atomzero].acs < 0.0){
			// accessible contact surface with solvent/atom		
			// ACS = Total surface area - surface areas of bonded contacts (atoms with a bond/angle between them)
			atoms[atomzero].acs = surfA;
		
			int currindex = VC->ca_index[i];
			
			while(currindex != -1) {
				int atomcont = FA->num_atm[VC->Calc[VC->ca_rec[currindex].atom].atom->number];
				int intramolecular = atoms[atomcont].ofres == atoms[atomzero].ofres;
				
				// get first atom of residue
				int fatm = residue[rnum].fatm[0];
				
				if(intramolecular && residue[rnum].bonded != NULL &&
				   residue[rnum].bonded[atomcont-fatm][atomzero-fatm] >= 0)
				{
					atoms[atomzero].acs -= VC->ca_rec[currindex].area;
				}
				
				currindex = VC->ca_rec[currindex].prev;
			}
			
			if(atoms[atomzero].acs < 0.0){ atoms[atomzero].acs = 0.0f; }
			//printf("after ACS=%.3f\n", ACS);
		}
		
#if DEBUG_LEVEL > 0
		cfs_atom.sas = 0.0;
#endif

		if(atoms[atomzero].ncons > 0){

			for(int j=0;j<atoms[atomzero].ncons;j++){
	
				/*
				  double radC = atoms[atomzero].number==atoms[atomzero].cons[j]->anum1 ? 
				  (double)atoms[FA->num_atm[atoms[atomzero].cons[j]->anum2]].radius:
				  (double)atoms[FA->num_atm[atoms[atomzero].cons[j]->anum1]].radius;
				*/
				
				// maximum penalty value (starting penalty)
				// default value if atoms are not interacting
				//cfs->con += KANGLE*(radA+radC+2.0*Rw);

				if(atoms[atomzero].cons[j]->type == 1){
					cfs->con += KDIST;
				}
				
				//printf("constraint for atom[%d]: %.3f\n", atoms[atomzero].number,cfs->con);
			}
      
			/*
			  printf("default constraint value: %.3f\n",cfs->con);
			  getchar();
			*/
		}


#if DEBUG_LEVEL > 0
		printf("==================================================================================\n");
		printf("ATOM :: RES C RNUM  ANUM  T  RAD ::   COMPL  (W)  DIST   AREA ::     CF.COM     CF.WAL\n");
		printf("----------------------------------------------------------------------------------\n");
		printf("ATOM :: %3s %c %4d %5d %2d %4.2f\n",
		       residue[atoms[atomzero].ofres].name,
		       residue[atoms[atomzero].ofres].chn,
		       residue[atoms[atomzero].ofres].number,
		       atoms[atomzero].number,
		       atoms[atomzero].type,
		       atoms[atomzero].radius);
#endif

	[[maybe_unused]] int contnum = 0;  // number of contacts (excluding bloops away atoms)
		int metal_cn_count = 0;  // coordination number counter for metal atoms
		// Per-ligand-atom satisfaction accumulators for the polar-burial
		// desolvation penalty (FLEXAIDDS_POLAR_DESOLV_WEIGHT). Signed sums over
		// this atom's contacts; |.| taken when forming s_i near cfs->sas below.
		// Only touched when the term is enabled (weight != 0) — zero overhead OFF.
		double pd_hb = 0.0, pd_elec = 0.0, pd_mc = 0.0;
		int currindex = VC->ca_index[i];
		int flat_stack[MAX_CONT];
		std::vector<int> flat_heap;
		int* flat_idx = nullptr;
		int nflat = 0, flat_k = 0;
		const bool use_flat = flexaids::ca_rec_flat_enabled();
		if (use_flat) {
			const int nneed = flexaids::ca_rec_chain_len(VC->ca_index, VC->ca_rec, i);
			if (nneed > MAX_CONT) {
				flat_heap.resize(static_cast<std::size_t>(nneed));
				flat_idx = flat_heap.data();
				nflat = flexaids::flatten_ca_rec(VC->ca_index, VC->ca_rec, i,
				                                flat_idx, nneed);
			} else {
				flat_idx = flat_stack;
				nflat = flexaids::flatten_ca_rec(VC->ca_index, VC->ca_rec, i,
				                                flat_idx, MAX_CONT);
			}
			if (nflat < 0) nflat = 0;
			currindex = (nflat > 0) ? flat_idx[0] : -1;
			flat_k = 1;
		}

		while(currindex != -1) {
			
			double radB  = (double)VC->Calc[VC->ca_rec[currindex].atom].atom->radius;
			// double radoB = radB + Rw;
			// double surfB = 4.0*PI*radoB*radoB;
			
			double rAB   = radA+radB;
			
			//double complementarity = 0.0;
			double area = VC->ca_rec[currindex].area;
			
			struct energy_matrix* energy_matrix = &FA->energy_matrix[(VC->Calc[i].atom->type-1)*FA->ntypes +
										 (VC->Calc[VC->ca_rec[currindex].atom].atom->type-1)];

			//double yval = get_yval(energy_matrix,area/((surfA+surfB)/2.0));
			// always use normalized areas in density functions
			double yval = get_yval(energy_matrix,area/surfA, get_yval_use_lut);
			
			SAS -= area;
			
			// number of contacts counter
			contnum++;

#if DEBUG_LEVEL > 0
			cfs_atom.com  =  0.0;
			cfs_atom.wal  =  0.0;
#endif
			// atom in contact with atom zero
			int atomcont = FA->num_atm[VC->Calc[VC->ca_rec[currindex].atom].atom->number];
			
			int intramolecular = 0;
			int intraresidue = 0;
			if(atoms[atomcont].ofres == atoms[atomzero].ofres){
				intraresidue = 1;
				intramolecular = 1;
				
			}else if(residue[atoms[atomcont].ofres].type == 0 &&
				 residue[atoms[atomzero].ofres].type == 0){

				intramolecular = 1;
			}
			
			// get first atom of residue
			int fatm = residue[rnum].fatm[0];
		
			// is contact atom bonded to atom zero
			// if YES, skip contact atom
			if(intraresidue && residue[rnum].bonded != NULL)
			{
				// always skip atoms forming a bond or angle with each other
				if(residue[rnum].bonded[atomcont-fatm][atomzero-fatm] >= 0)
				{

#if DEBUG_LEVEL > 2
					printf("    (B) %3s %c %4d %5d %2d %4.2f :: %7.4f (%s) %6.2f %6.2f :: %10.3f %10.3f\n",
					       VC->Calc[VC->ca_rec[currindex].atom].residue->name,
					       VC->Calc[VC->ca_rec[currindex].atom].residue->chn,
					       VC->Calc[VC->ca_rec[currindex].atom].residue->number,
					       VC->Calc[VC->ca_rec[currindex].atom].atom->number,
					       VC->Calc[VC->ca_rec[currindex].atom].atom->type,
					       VC->Calc[VC->ca_rec[currindex].atom].atom->radius,
					       
					       yval, energy_matrix->weight ? "Y": "N",
					       VC->ca_rec[currindex].dist,
					       VC->ca_rec[currindex].area,
					       
					       cfs_atom.com, cfs_atom.wal);

#endif
					currindex = flexaids::ca_rec_next(use_flat, currindex, VC->ca_rec,
					                                 flat_idx, nflat, flat_k);
					continue;	  
				}
			}
			
			if(contacts_epoch_mode
			   ? (FA->contacts[VC->Calc[VC->ca_rec[currindex].atom].atom->number] == contacts_epoch_current(FA->contacts))
			   : (FA->contacts[VC->Calc[VC->ca_rec[currindex].atom].atom->number] != 0)){
				//printf("%d already calculated\n",VC->Calc[VC->ca_rec[currindex].atom].atom->number );
				currindex = flexaids::ca_rec_next(use_flat, currindex, VC->ca_rec,
				                                 flat_idx, nflat, flat_k);
				continue;
			}

			// ── FLEXAIDDS_CONTACT_PROFILE (default OFF) ──────────────────────
			// Fold this contact's Voronoi surface into the atom-type-pair
			// profile. Placed HERE, after both `continue`s above, so the
			// counted set is exactly the contact set vcfunction prices:
			//   * intra-residue bond/angle partners have already been skipped
			//     (they are not contacts), and
			//   * the FA->contacts[] already-visited dedup has already fired,
			//     which is what makes each UNORDERED pair counted exactly once.
			// `intramolecular` was computed a few lines above from the same
			// residue/type test the CF uses, so area_inter is precisely the
			// different-molecule (ligand/receptor interface) surface.
			// DELIBERATELY NOT filtered on energy_matrix->weight or on any
			// matrix value: pairs whose epsilon is exactly 0.0 are invisible to
			// CF and are the single most interesting thing this vector can
			// show. Nothing here touches cfs, SAS or any CF channel.
			if(contact_profile_on){
				flexaids::contact_profile::add(
					VC->Calc[i].atom->type,
					VC->Calc[VC->ca_rec[currindex].atom].atom->type,
					area,
					intramolecular != 0);
			}

			// covalently bonded flag
			bool covalent = false;
			
			// number of constraints for contact atom
			int nconscont = atoms[atomcont].ncons;
      			double dist_opt = 0.0;
			
			// do contacting atoms have the same constraint
			constraint* cons = NULL;
			if(nconszero > 0 && nconscont > 0){
				for(int j=0;j<nconszero;j++){
					for(int k=0;k<nconscont;k++){
						if(atoms[atomzero].cons[j]->id == atoms[atomcont].cons[k]->id){
							cons = &FA->constraints[atoms[atomzero].cons[j]->id];
							break;
						}
					}
					if(cons != NULL){break;}
				}
				
				if(cons != NULL){
					
					if(cons->type == 1){
						
						covalent = true;
						dist_opt = cons->bond_len;
						
						cfs->con -= KDIST * GetValueFromGaussian(VC->ca_rec[currindex].dist,dist_opt,cons->max_dist);						
					}
				}
	
				//printf("constraint[%d] applies.\n",cons->id);
			}
			
			//	coorB = VC->Calc[VC->ca_rec[currindex].atom].coor;

			// CHECK IF CLASH
			float clash_distance = permea*rAB;
			if(covalent && permea*dist_opt < permea*rAB){
				clash_distance = permea*dist_opt;
			}
                        
			if (VC->ca_rec[currindex].dist < clash_distance){
				
				// Fast multiplication chain for r⁻¹² (replaces slow pow() calls)
			double d  = VC->ca_rec[currindex].dist;
			double d2 = d * d; double d4 = d2 * d2; double d6 = d4 * d2;
			double inv_d12 = 1.0 / (d6 * d6);
			double cr = permea * rAB;
			double cr2 = cr * cr; double cr4 = cr2 * cr2; double cr6 = cr4 * cr2;
			double inv_cr12 = 1.0 / (cr6 * cr6);
			double Ewall = KWALL * (inv_d12 - inv_cr12);

			// ── Softcore WAL (FLEXAIDDS_SOFTCORE_WAL, default OFF) ─────────────
			// The bare r^-12 wall spikes too steeply just inside the contact
			// radius cr = permea*rAB (= r_min, where Ewall=0). A near-native pose
			// with 0.2-0.4 Å crystal coordinate error can then score WORSE than a
			// decoy: the spike dominates the complementarity term. When enabled,
			// for r < r_softcrit = 0.7*cr we replace r^-12 with a C1-continuous
			// downward-opening parabola that matches BOTH the value V(r_softcrit)
			// and the slope V'(r_softcrit) of the r^-12 form at the transition
			// (no value jump, no kink) and levels off to a finite plateau as
			// r->0 (parabola maximum sits at r=0). This is in ADDITION to the
			// WAL_CONTACT_CAP overflow guard below, which still clamps fitness.
			// softcore_wal / softcore_floor_frac are file-scope statics (hoisted).
			if(softcore_wal){
				const double r_softcrit = 0.7 * cr;
				// ── Hard-floor gate (FLEXAIDDS_SOFTCORE_FLOOR, default 0.5) ────────
				// The parabola plateau can sit below WAL_CONTACT_CAP=50 for deeply
				// buried large-atom pairs, letting catastrophically buried poses score
				// nearly free.  For d < r_hardfloor we revert to the raw r^-12 wall
				// so the existing per-contact cap of 50 applies.  The parabola only
				// operates in the moderate-penetration band [r_hardfloor, r_softcrit).
				// softcore_floor_frac is a file-scope static (hoisted).
				const double r_hardfloor = softcore_floor_frac * cr;
				if(d < r_softcrit){
					if(d >= r_hardfloor){
						// Moderate penetration: C1-continuous parabola (existing logic)
						double rsc2 = r_softcrit * r_softcrit;
						double rsc4 = rsc2 * rsc2; double rsc6 = rsc4 * rsc2;
						double inv_rsc12 = 1.0 / (rsc6 * rsc6);
						double V_sc = KWALL * (inv_rsc12 - inv_cr12);
						double absVp = 12.0 * KWALL * (inv_rsc12 / r_softcrit);
						double u = r_softcrit - d;             // >= 0 inside softcore
						Ewall = V_sc + absVp * u
						        - (absVp / (2.0 * r_softcrit)) * u * u;
					}
					// else: d < r_hardfloor — leave Ewall as hard r^-12; WAL_CONTACT_CAP=50 applies below
				}
			}

			// ── Per-contact wall ceiling (root-cause fix #2) ──────────────────
			// The raw r^-12 wall energy is unbounded as d->0. A single near-clash
			// can fire +586 (1TT1) or +2578 (1M2Z), dwarfing the complementarity
			// term (com ~ -180..-316) and saturating fitness across the entire GA
			// population -> selection gradient collapses -> clone population ->
			// 0 clustering modes. Bounding each contact's contribution to the
			// fitness keeps the penalty differentiable (one bad contact can at
			// most cancel one favorable com pair) so com-driven selection survives.
			// The wall still penalizes clashes by count; it just no longer explodes.
			// NOTE: the *raw* Ewall (not the capped value) is deliberately used for
			// the DEE-elimination threshold below, so intramolecular-clash pruning
			// is unaffected by the cap.
			// Overlap-based soft-core (v43) or legacy capped r^-12 — shared with
			// Vcontacts pre-filter via soft_wall.h.  DEE/intramolecular checks
			// below still use the raw r^-12 Ewall.
			double Ewall_fitness;
			// ── FLEXAIDDS_WAL_CAP_MODE=flex (default legacy) ─────────────────
			// Lift the per-contact ceiling ONLY when this contact involves an
			// atom the GA can actually move (a flexed receptor side chain), so
			// that evict-then-bury stops costing a bounded 50. Rigid-receptor
			// contacts, ligand-intramolecular contacts and cofactor contacts
			// keep the capped path unchanged.
			//
			// The `wal_cap_mode == WAL_CAP_FLEX` test is FIRST and short-circuits,
			// so in the default mode the predicate is never called and this whole
			// block reduces to the two lines it replaced — bit-identical.
			//
			// atomzero is guaranteed to have a non-NULL optres (the outer loop
			// `continue`s otherwise, ~line 417); atomcont may legitimately have a
			// NULL one (rigid receptor atom) and the predicate handles that.
			// FLEXAIDDS_WAL_LEGACY_CAPPED=1 restores the pre-fix capped quadratic.
			static const bool wal_legacy_capped = [] {
				const char* v = std::getenv("FLEXAIDDS_WAL_LEGACY_CAPPED");
				return v && v[0] && std::string(v) != "0";
			}();
			const bool wal_flex_contact =
			    (wal_cap_mode == WAL_CAP_FLEX) &&
			    wal_contact_touches_flexed(atoms, atomzero, atomcont);
			// ── PHYSICAL WALL (default since the CF steric-asymptotics fix) ──
			// The legacy capped-quadratic is retained behind
			// FLEXAIDDS_WAL_LEGACY_CAPPED=1 for A/B and for reproducing any
			// pre-fix number; it is NOT the default because it is non-physical
			// (dE/do == 0 beyond 1.0 A overlap -- see soft_wall.h).
			if (FA->soft_wall_cutoff > 0.0f) {
				if (wal_legacy_capped) {
					Ewall_fitness = soft_wall_fitness_energy(
					    d, cr, FA->soft_wall_cutoff,
					    wal_coercive || wal_flex_contact, wal_stiff);
				} else {
					Ewall_fitness = wall_energy_fitness_physical(
					    d, cr, FA->soft_wall_cutoff, wal_stiff, wal_c1);
				}
				// Both forms retain the explicit finite ceiling for flex contacts.
				if (wal_flex_contact && wal_cap_flex > 0.0 &&
				    Ewall_fitness > wal_cap_flex) {
					Ewall_fitness = wal_cap_flex;
				}
			} else {
				// Preserve Ewall, including any upstream softcore correction.
				// Legacy hard r^-12. Only an EXPLICIT finite FLEXAIDDS_WAL_CAP_FLEX
				// raises the ceiling here; see the wal_cap_flex comment for why
				// this path is never implicitly uncapped.
				const double cap = (wal_flex_contact && wal_cap_flex > 0.0)
				                       ? wal_cap_flex : WAL_CONTACT_CAP;
				Ewall_fitness = (Ewall > cap) ? cap : Ewall;
			}
			// Structural-presence proof. A gate that is set but never reaches a
			// qualifying contact (no flexible side chains selected, i.e.
			// FLEXAIDDS_AUTOFLEX_MAX unset or 0, or output.scored_only-style
			// ligand-only scoring) is a silent no-op — the exact failure shape
			// this project has hit at least eight times. Emit proof on stderr the
			// first few times the lift actually CHANGES a number. Gate-ON only:
			// wal_flex_contact is false in legacy mode, so this costs nothing.
			if (wal_flex_contact && Ewall_fitness > WAL_CONTACT_CAP) {
				static int wal_cap_flex_hits = 0;
				if (wal_cap_flex_hits < 5) {
					wal_cap_flex_hits++;
					fprintf(stderr,
					        "[WAL_CAP] flex contact ceiling lifted: E=%.4f > "
					        "WAL_CONTACT_CAP=%.1f (anum0=%d anum1=%d d=%.4f "
					        "cr=%.4f soft_wall_cutoff=%.3f)\n",
					        Ewall_fitness, WAL_CONTACT_CAP,
					        atoms[atomzero].number, atoms[atomcont].number,
					        d, cr, (double)FA->soft_wall_cutoff);
					fflush(stderr);
				}
			}

			cfs->wal += Ewall_fitness;
			// NOTE: PoseBust clash penalty is NOT computed here. The Vcontacts
			// loop enumerates only Voronoi SURFACE-contact pairs; deep
			// interpenetration pairs are geometrically occluded and never
			// visited, undercounting the true clash ~23x (validated on 1SJ0).
			// The PoseBust term is instead computed by an independent all-pairs
			// cell-list scan once per evaluation (see pb_clash scan after the
			// main loop), matching PoseBusters check_intermolecular_distance.

#if DEBUG_LEVEL > 0
				Ewall_atm += Ewall;
				cfs_atom.wal += Ewall;
#endif
				// ligand intramolecular clash exceeds threshold
				// add an entry in the dee elimination
				if(intramolecular && type == 1 && Ewall > DEE_WALL_THRESHOLD){
					intraclashes.push_back(std::pair<int,int>(atomzero-fatm,atomcont-fatm));
				}
				
				// Treat everything as rigid
				if ( VC->ca_rec[currindex].dist <= dee_clash*rAB ) { cfs->rclash=1; }

			}
			
			
			if( !covalent ){

				if(FA->intramolecular || !intramolecular) {

					double contribution = 0.0;
					if(energy_matrix->weight){
						if(FA->normalize_area){
							contribution = yval*area/surfA;
						}else{
							contribution = yval*area;
						}
					}else{
						contribution = yval;
					}

					if(FA->useacs){
						//printf("USE ACS\n");
						//printf("default contribution=%.3f\n", contribution);
						contribution = contribution * atoms[atomzero].acs/surfA * FA->acsweight;
						//printf("after contribution=%.3f\n", contribution);
					}

					// VCT distance-weighted contacts. Multiply the matrix
					// complementarity by exp(-r/r0) so distal contacts contribute
					// far less than proximal ones — breaking the VCT degeneracy
					// where an off-native pose's distal-arm contacts tie the
					// crystal pose's tight ones. Applied here (before the H-bond /
					// per-type bookkeeping) so every downstream use of contribution
					// sees the weighted value. r_onset = 0 so w(0) = 1.0.
					//
					// Two independent activation paths, both default OFF as a pair
					// and never meant to compound:
					//   (a) env gate FLEXAIDDS_DIST_WEIGHT_CON — r0 from
					//       FLEXAIDDS_CON_R0 (float Å, default 3.5), expf decay.
					//       Same magic-static pattern as the softcore-WAL gate
					//       above (read once, thread-safe, no getenv in the loop).
					//   (b) P9 runner knob FA->vct_dist_weight_r0 > 0 — exp decay
					//       (legacy; config default 4.0 Å).
					// When the env gate is set it takes precedence over (b) so the
					// matrix complementarity is decayed exactly once. r0 <= 0 on
					// the runner knob disables that path (legacy behaviour).
					// dist_weight_con / con_r0 are file-scope statics (hoisted).
					if(dist_weight_con){
						contribution *= expf(-(float)VC->ca_rec[currindex].dist / con_r0);
					}else if(FA->vct_dist_weight_r0 > 0.0){
						double w_r = exp(-VC->ca_rec[currindex].dist /
						                 FA->vct_dist_weight_r0);
						contribution *= w_r;
					}

					// Directional H-bond angular correction (v52: REMOVED).
					// v51 attempted to convert the old sign-error BONUS (contribution<0
					// *(hb_mult-1)<0 * hbond_weight<0 = negative = more attractive for
					// bad geometry) into an explicit frustration penalty via
					// 0.75*lost_attraction. This over-corrected: the VCT grid (0.375Å)
					// means all crystal-pose H-bonds have some angular imperfection, so
					// the penalty accumulated across 20-40 contacts and wiped out the
					// native CF entirely (cf_native(1JD0) collapsed from ~-50 to +0.5).
					// The Gaussian H-bond bonus in compute_hbond_energy() (below) handles
					// directionality correctly and is left intact. This block is a no-op.

					cfs->com += contribution;

					// Lever 2: count this com-contributing contact for the
					// current optimizable residue (intensive normalization below).
					if(FA->vct_normalize_contacts){
						long oi = (long)(atoms[atomzero].optres - FA->optres);
						if(oi >= 0 && oi < (long)FA->num_optres){ vct_ncon[oi]++; }
					}

					// Coulomb electrostatic term (distance-dependent dielectric)
					// Uses RESP charges when available, otherwise standard partial charges.
					{
						double qA = atoms[atomzero].has_resp
						            ? (double)atoms[atomzero].resp_charge
						            : (double)atoms[atomzero].charge;
						double qB = atoms[atomcont].has_resp
						            ? (double)atoms[atomcont].resp_charge
						            : (double)atoms[atomcont].charge;
						if(FA->use_elec && qA != 0.0 && qB != 0.0){
							double dist = VC->ca_rec[currindex].dist;
							if(dist > 0.5){ // avoid singularity
								// E_elec = (332.0637 * qA * qB) / (eps * r)
								// distance-dependent dielectric: eps = dielectric * r
								double E_elec = KCOULOMB * qA * qB / (FA->dielectric * dist * dist);
								cfs->elec += E_elec;
								if(polar_desolv_weight != 0.0){ pd_elec += E_elec; }
							}
						}
					}

					// Angular-dependent hydrogen bond potential (Gaussian bell)
					// v58: search off / rank on — GA skips hbond unless use_hbond_search;
					// post-GA rank re-score sets hbond_rank_rescore with use_hbond_rank.
					if (FA->use_hbond &&
					    ((FA->use_hbond_search && !FA->hbond_rank_rescore) ||
					     (FA->use_hbond_rank && FA->hbond_rank_rescore))) {
						double dist = VC->ca_rec[currindex].dist;
						double E_hb = hbond::compute_hbond_energy(
							atoms, atomzero, atomcont, dist,
							FA->hbond_optimal_dist, FA->hbond_optimal_angle,
							FA->hbond_sigma_dist, FA->hbond_sigma_angle,
							FA->hbond_weight, FA->hbond_salt_bridge_weight);
						cfs->hbond += E_hb;
						if(polar_desolv_weight != 0.0){ pd_hb += E_hb; }
					}

					// Metal ion coordination potential (Gaussian well)
					if (FA->use_metal_coord) {
						double dist = VC->ca_rec[currindex].dist;
						// Charge-aware weight: reduce non-electrostatic component
						// when Coulomb is also active for this pair
						double mc_weight = FA->metal_coord_weight;
						if (FA->use_elec) {
							float mqA = atoms[atomzero].has_resp
							            ? atoms[atomzero].resp_charge
							            : atoms[atomzero].charge;
							float mqB = atoms[atomcont].has_resp
							            ? atoms[atomcont].resp_charge
							            : atoms[atomcont].charge;
							if (mqA != 0.0f && mqB != 0.0f)
								mc_weight *= 0.3;
						}
						double E_mc = metal_coord::compute_metal_coord_energy(
							atoms, atomzero, atomcont, dist,
							mc_weight, FA->metal_coord_sigma);
						cfs->metal_coord += E_mc;
						if(polar_desolv_weight != 0.0){ pd_mc += E_mc; }
						// Track coordination number for CN penalty
						if (E_mc != 0.0) {
							int ta = atoms[atomzero].type;
							int tb = atoms[atomcont].type;
							bool center_is_metal = metal_coord::is_metal_type(ta);
							// Only count if atomzero is the metal (avoid double-counting)
							if (center_is_metal) {
								auto aff = metal_coord::get_donor_affinity(ta, tb);
								if (aff && metal_coord::is_coordinating(dist, aff->ideal_dist))
									metal_cn_count++;
							}
						}
					}

#if DEBUG_LEVEL > 0
					cfs_atom.com += contribution;
#endif

					FA->contributions[(VC->Calc[i].atom->type-1)*FA->ntypes+(VC->Calc[VC->ca_rec[currindex].atom].atom->type-1)] += contribution;
					if((VC->Calc[i].atom->type-1) != (VC->Calc[VC->ca_rec[currindex].atom].atom->type-1))
						FA->contributions[(VC->Calc[VC->ca_rec[currindex].atom].atom->type-1)*FA->ntypes+(VC->Calc[i].atom->type-1)] += contribution;
					
				}
				/*
				  else{
				  printf("skipped intramolecular contact: %d %d\n",
				  atoms[atomzero].number, atoms[atomcont].number); //VC->Calc[VC->ca_rec[currindex].atom].atom->number);
				  } 
				*/
			}
			
			/*
			// generate surface area matrix
			matrix[VC->Calc[i].atom->type][VC->Calc[VC->ca_rec[currindex].atom].atom->type] += area;
			
			if(VC->Calc[i].atom->type != VC->Calc[VC->ca_rec[currindex].atom].atom->type){
			matrix[VC->Calc[VC->ca_rec[currindex].atom].atom->type][VC->Calc[i].atom->type] += area;
			}
			*/
					
#if DEBUG_LEVEL > 0
			printf("        %3s %c %4d %5d %2d %4.2f :: %7.4f (%s) %6.2f %6.2f :: %10.3f %10.3f\n",
			       VC->Calc[VC->ca_rec[currindex].atom].residue->name,
			       VC->Calc[VC->ca_rec[currindex].atom].residue->chn,
			       VC->Calc[VC->ca_rec[currindex].atom].residue->number,
			       VC->Calc[VC->ca_rec[currindex].atom].atom->number,
			       VC->Calc[VC->ca_rec[currindex].atom].atom->type,
			       VC->Calc[VC->ca_rec[currindex].atom].atom->radius,
						
			       yval, energy_matrix->weight ? "Y": "N",
			       VC->ca_rec[currindex].dist,
			       VC->ca_rec[currindex].area,
			       
			       cfs_atom.com, cfs_atom.wal);
			
#endif

			// skip to next contact
			currindex = flexaids::ca_rec_next(use_flat, currindex, VC->ca_rec,
			                                 flat_idx, nflat, flat_k);
		}
		
		//    printf("Atom[%d]=%d has %d contacts\n",VC->Calc[i].,VC->Calc[i].atom->number,contnum);
		//    printf("Atom[%d] COM=[%8.2f]\tWAL=[%8.2f]\n",VC->Calc[i].atomnum,com_atm,Ewall_atm);

		// Metal coordination number penalty: applied after all pairwise
		// contacts are processed. Penalizes deviations from ideal CN.
		if (FA->use_metal_coord && metal_cn_count > 0) {
			const auto* mp = metal_coord::get_metal_params(atoms[atomzero].type);
			if (mp) {
				double E_cn = metal_coord::cn_penalty(
					metal_cn_count, mp->ideal_cn, FA->metal_coord_cn_weight);
				cfs->metal_coord += E_cn;
			}
		}

		if(SAS < 0.0){ SAS = 0.0; }
		cfs->totsas += SAS;   // TRUE live geometric residual — reporting only, unchanged by the gate

		// ── FLEXAIDDS_SOLVATION_REF=crystal ────────────────────────────────
		// Freeze the implicit-solvent reference at the INPUT receptor envelope
		// for the LIGAND-SOLVENT term. SAS_solv is the surface this atom is
		// allowed to price as bulk water; the difference (Vacated) is surface
		// that is only "empty" because a movable side chain left it, and is
		// priced as NOTHING — neither water nor protein. See the definition,
		// the clamps and the bias statement at the top of this file.
		//
		// In `dynamic` mode SAS_solv is initialised from SAS and never touched,
		// so every expression below is the same double it was before: the mode
		// test short-circuits before the ligand test and before the table test.
		double SAS_solv = SAS;
		if(solvation_ref_mode == SOLV_REF_CRYSTAL && type == 1 && !solvref_res.empty()){
			const double vac = solvref_vacated_area(
			        (double)VC->Calc[i].atom->coor[0],
			        (double)VC->Calc[i].atom->coor[1],
			        (double)VC->Calc[i].atom->coor[2],
			        radoA, solvref_atoms, solvref_res);
			if(vac > 0.0){
				SAS_solv = SAS - vac;
				if(SAS_solv < 0.0){ SAS_solv = 0.0; }
				// Structural-presence proof. A gate that is set but never
				// reaches a qualifying atom is a silent no-op — the exact
				// failure shape this project has hit at least eight times.
				// Emit on stderr the first few times the reference freeze
				// actually CHANGES a number. Gate-ON only: unreachable in
				// `dynamic` mode, so it costs nothing by default.
				static int solvref_hits = 0;
				if(solvref_hits < 5){
					solvref_hits++;
					fprintf(stderr,
					        "[SOLV_REF] crystal reference applied: ligand atom %d "
					        "SAS %.4f -> %.4f (vacated %.4f A^2 across %d moved "
					        "side chain(s), %d occluder atoms)\n",
					        VC->Calc[i].atom->number, SAS, SAS_solv, vac,
					        (int)solvref_res.size(), (int)solvref_atoms.size());
					fflush(stderr);
				}
			}
		}

		double contribution = 0.0;
		if(FA->solventterm){
			contribution = (double)FA->solventterm * SAS_solv;
			//printf("SP: multiply ST=%.3f with SAS.area=%.3f\n", (double)FA->solventterm, SAS_solv);
		} else {
			struct energy_matrix* energy_matrix = &FA->energy_matrix[(VC->Calc[i].atom->type-1)*FA->ntypes +
										 (FA->ntypes-1)];
			//printf("type1: %d\ttype2: %d\n", energy_matrix->type1, energy_matrix->type2);
			
			double yval = get_yval(energy_matrix,SAS_solv/surfA, get_yval_use_lut);
			
			if(energy_matrix->weight){
				if(FA->normalize_area){
					contribution = yval * SAS_solv / surfA;
				}else{
					contribution = yval * SAS_solv;
				}
				//printf("Weight: multiply yval=%.3f by SAS.area=%.3f\n", yval, SAS_solv);
			}
			else {
				contribution = yval;
				/*
				  if(VC->Calc[i].type == 3){
				  printf("Density: add yval=%.3f for norm.SAS=%.3f for atom %d\n",
				  yval, SAS/surfA, VC->Calc[i].atomnum);
				  }
				*/
			}
		}
		
		if(FA->useacs){
			contribution = contribution * atoms[atomzero].acs/surfA * FA->acsweight;
		}

		// ── Entropy-ablation hook: FLEXAIDDS_NO_SAS ──────────────────────────
		// The SAS channel (residual solvent-accessible surface scored against the
		// solvent pseudo-type via the MC_st0r5.2_6 density function) is the
		// engine's implicit-desolvation / hydration-shell proxy: burying surface
		// on binding pays a per-atom desolvation cost. Setting FLEXAIDDS_NO_SAS
		// zeroes cfs->sas for every atom, ablating the solvation channel so its
		// contribution to pose ranking can be isolated. Read once (magic static,
		// thread-safe) to avoid a getenv() in the inner per-contact loop.
		// no_sas is a file-scope static (hoisted).
		if(no_sas){ contribution = 0.0; }

		cfs->sas += FA->sas_weight * contribution;

		// ── Polar-burial desolvation penalty (FLEXAIDDS_POLAR_DESOLV_WEIGHT) ──
		// Scoped fix for the com-over-burial CF-inversion. A polar LIGAND atom
		// (type==1 optres) that gets buried without a compensating H-bond /
		// salt-bridge / metal contact pays a desolvation cost, added (>=0) to
		// the SAS channel. H-bond-satisfied polar atoms have s_i -> 1 so the
		// penalty vanishes, protecting deep well-satisfied natives. Skipped
		// entirely when the weight is 0 (default) -> zero behaviour change.
		if(polar_desolv_weight != 0.0 && type == 1){
			double Ptype = polar_desolv_ptype(atoms[atomzero].type);
			if(Ptype > 0.0){
				double b_i = 1.0 - (SAS / surfA);          // buried fraction
				if(b_i < 0.0) b_i = 0.0; else if(b_i > 1.0) b_i = 1.0;
				double sat = (std::fabs(pd_hb) + std::fabs(pd_elec) +
				              std::fabs(pd_mc)) / polar_desolv_eref;
				double s_i = (sat < 1.0) ? sat : 1.0;      // satisfaction, [0,1]
				double penalty = polar_desolv_weight * Ptype * b_i * (1.0 - s_i);
				cfs->sas += penalty;                       // positive = cost
			}
		}

		FA->contributions[(VC->Calc[i].atom->type-1)*FA->ntypes + (FA->ntypes-1)] += contribution;
		FA->contributions[(FA->ntypes-1)*FA->ntypes + (VC->Calc[i].atom->type-1)] += contribution;
		
		FA->contacts[VC->Calc[i].atom->number] =
			contacts_epoch_mode ? contacts_epoch_current(FA->contacts) : 1;

	// Removed type-confused cast of FA->gist_evaluator (allocated as GISTEvaluator*)
	// to unrelated gist::GISTGrid*. GIST water displacement is evaluated below via
	// the typed GISTEvaluator* and routed into cf.gist_desolv.

#if DEBUG_LEVEL > 1
		printf("CF.SAS is %.3f for %d contacts with contribution %.3f\n",
		       SAS, contnum, contribution);
#endif

		(void)contnum;
	}


	// Lever 2: convert CF.com from an extensive (sum-of-contacts) score to an
	// intensive one. The raw com rewards sheer contact count, so a ligand jammed
	// into a tight groove can out-score the native H-bond-driven pose purely by
	// burying more surface. Dividing by the contact count scores the *mean*
	// per-contact complementarity instead; the VCT_NREF rescale keeps the term's
	// magnitude comparable to the SAS/wall channels (a bare 1/N collapses com
	// into the noise floor and lets the orientation-independent SAS baseline win).
	if(FA->vct_normalize_contacts){
		constexpr double VCT_NREF = 100.0;
		for(int j=0; j<FA->num_optres; ++j){
			if(vct_ncon[j] > 0){
				FA->optres[j].cf.com *= VCT_NREF / (double)vct_ncon[j];
			}
		}
	}

	// ── P3: soft lower clamp on the CF.com channel (FLEXAIDDS_COM_FLOOR) ────────
	// Enabler, NOT a standalone accuracy fix (see commit message). The favorable
	// (negative) com term is unbounded below: an overpacked non-native pose can
	// drive com → −∞ and swamp every attractive term (H-bond, metal, elec), so a
	// downstream orientation-aware rescorer (P1) can never out-vote it. This
	// installs a *soft* floor at −F: a strictly monotone, bounded-below squashing
	// of com so the runaway tail is capped while pose order by com is preserved.
	//
	// Transition scale S is fixed at 5 (not F). Using F as the softplus width made
	// the floor perturb healthy com values far above −F (e.g. F=130 rewrote com=0
	// to ~+41). With S=5 the map is near-identity for com ≳ −120 and hard-floors
	// the over-burial tail below ~−140 when F=130.
	//
	//   softfloor(x) = −F + S·softplus((x + F)/S),  softplus(z)=max(z,0)+log1p(e^−|z|)
	//     x ≫ −F  ⇒ softfloor(x) → x      (near-identity; ranking untouched)
	//     x → −∞  ⇒ softfloor(x) → −F     (bounded; no term can swamp the sum)
	//     softfloor′ ∈ (0,1]              (monotone ⇒ rank-preserving)
	//
	// Env-gated, DEFAULT-OFF: unset or F≤0 ⇒ skipped entirely ⇒ bit-identical.
	// FLEXAIDDS_COM_FLOOR=F sets the floor magnitude (kcal/mol-equivalent CF units).
	if(const char* com_floor_env = std::getenv("FLEXAIDDS_COM_FLOOR")){
		const double F = std::atof(com_floor_env);
		if(F > 0.0){
			// Floor at −F; transition scale S << F so near-identity for com >> −F.
			// With S=5: near-identity for com > −120, hard floor for com < −140.
			const double S = 5.0;
			for(int j=0; j<FA->num_optres; ++j){
				double& com = FA->optres[j].cf.com;
				const double z  = (com + F) / S;
				const double az = (z < 0.0) ? -z : z;
				const double softplus = (z > 0.0 ? z : 0.0) + std::log1p(std::exp(-az));
				com = -F + S * softplus;
			}
		}
	}

	// Shannon entropy of contact-type distribution as VCT false-minimum penalty.
	// H = -Σ p_ij log₂(p_ij) over pairwise atom-type contribution matrix.
	// False minima have HIGH entropy (many diffuse type-pair contacts);
	// native sites have LOW entropy (few dominant, specific complementary pairs).
	// Penalty: CF += λ·H demotes false minima relative to native binding mode.
	// contributions[] is distance-weighted (exp(-r/r0) applied in contact loop).
	// Only negative contributions (favorable contacts) define the distribution.
	if (FA->vct_entropy_weight > 0.0) {
		double total_abs = 0.0;
		const int ntypes2 = FA->ntypes * FA->ntypes;
		for (int k = 0; k < ntypes2; ++k) {
			if (FA->contributions[k] < 0.0f)
				total_abs += (double)(-FA->contributions[k]);
		}
		double H = 0.0;
		if (total_abs > 0.0) {
			for (int k = 0; k < ntypes2; ++k) {
				if (FA->contributions[k] < 0.0f) {
					double p = (double)(-FA->contributions[k]) / total_abs;
					if (p > 0.0) H -= p * std::log2(p);
				}
			}
		}
		double entropy_penalty = FA->vct_entropy_weight * H;
		for (int j = 0; j < FA->num_optres; ++j) {
			if (FA->optres[j].type == 1) {  // ligand optres only
				FA->optres[j].cf.entropy += entropy_penalty;
				break;
			}
		}
	}

	// Penalize Freesurf.

	//printf("FREESURF(SAS)=[%8.2f]\n",SAStot);
	//printf("FINAL SUM COM=[%8.2f]\tWAL=[%8.2f]\n",com,Ewall);
  
	//print_surfmat(matrix,"surf.mat");


/*
  #if DEBUG_LEVEL > 0
  printf("\n");
  printf("CF.sum = %.3f\n", cfs->com + cfs->sas + cfs->wal);
  printf("CF.com = %.3f\n", cfs->com);
  printf("CF.sas = %.3f\n", cfs->sas);
  printf("CF.wal = %.3f\n", cfs->wal);
  getchar(); 
  #endif
*/
	//getchar();

	// GIST water displacement scoring (applied once per evaluation).
	// score_ligand() returns positive displaced free energy of unfavorable
	// waters (> 0); in a minimization CF objective, displacing unfavorable
	// water to bulk lowers free energy (ΔG_displace = −ΔG_water < 0).
	if(FA->use_gist && FA->gist_evaluator != NULL){
		const GISTEvaluator* gist =
			static_cast<const GISTEvaluator*>(FA->gist_evaluator);
		double gist_desolv_energy = -gist->score_ligand(atoms, FA);
		// Distribute GIST desolvation energy to first ligand optres
		for(int j=0; j<FA->num_optres; ++j){
			if(FA->optres[j].type == 1){
				FA->optres[j].cf.gist_desolv += gist_desolv_energy;
				FA->optres[j].cf.gist += gist_desolv_energy;
				break;
			}
		}
	}

	// ── PoseBust physical-realism clash penalty — all-pairs cell-list scan ──
	// Computed ONCE per pose evaluation (like GIST above), NOT inside the
	// Vcontacts contact loop. The Vcontacts loop enumerates only Voronoi
	// surface-contact pairs, so deep interpenetration (a ligand atom buried
	// inside receptor atoms) is occluded and undercounts the clash ~23x
	// (validated on 1SJ0: engine raw 3.01 vs all-pairs 70.79). This scan
	// visits EVERY ligand-atom / receptor-atom pair within the max PB vdW-sum
	// cutoff via a uniform spatial grid (cell-list), matching PoseBusters'
	// check_intermolecular_distance semantics: a pair clashes when the
	// interatomic distance d < pb_clash_ratio*(vdw_i+vdw_j) (element vdW radii
	// from posebusters_vdw_radius(), soft_wall.h). Penalty is uncapped and
	// severity-scaled: weight * sum(max(0, cr_pb - d)^p), so a physically
	// impossible interpenetration always out-weighs the unbounded CF.com.
	// OFF unless pb_clash_weight>0.
	//
	// The same receptor cell list also backs the pocket-presence penalty (P1), so
	// the block runs when either term is enabled and each term is gated
	// individually inside. OFF unless pb_clash_weight>0 or pb_pocket_weight>0.
	if (FA->pb_clash_weight > 0.0 || flexaids::pb_pocket_enabled(FA->pb_pocket_weight)) {
		// Partition atoms into rigid-receptor vs movable-ligand (optres != NULL).
		// Ligand atoms are few (tens); receptor atoms are many (thousands) — so
		// build the grid over RECEPTOR atoms and scan each ligand atom's cell nbhd.
		const double PB_MAX_VDW = 2.10;               // max element vdW (I) in soft_wall.h table
		// cell and inv_cell are derived from pb_clash_ratio, which is set once at dock init.
		// They are the same across all evals in a dock session.

		// ── Route A: hoist receptor grid construction out of the eval loop ────
		// The receptor cell-list grid is built once per dock (keyed on atm_cnt +
		// pb_clash_ratio) and reused across all evals.  The CF math is identical;
		// only the grid *construction* moves out of the eval loop.  This is
		// unconditional whenever pb_clash_weight>0 — see the cache comment above.
		if (!pb_cache.matches(FA->atm_cnt, FA->pb_clash_ratio)) {
			// Invalidate and rebuild.
			pb_cache.valid   = false;
			pb_cache.atm_cnt = FA->atm_cnt;
			pb_cache.ratio   = FA->pb_clash_ratio;
			pb_cache.cell    = FA->pb_clash_ratio * 2.0 * PB_MAX_VDW;
			pb_cache.inv_cell= 1.0 / pb_cache.cell;

			pb_cache.rec_idx.clear();
			pb_cache.rec_vdw.clear();
			pb_cache.rec_metal.clear();
			pb_cache.rec_heavy.clear();
			double rmax[3] = {-1e30,-1e30,-1e30};
			pb_cache.rmin[0]=pb_cache.rmin[1]=pb_cache.rmin[2]=1e30;

			for (int ai = 1; ai <= FA->atm_cnt; ++ai) {
				if (atoms[ai].optres == NULL) {
					pb_cache.rec_idx.push_back(ai);
					for (int k=0;k<3;++k){
						double c=atoms[ai].coor[k];
						if(c<pb_cache.rmin[k])pb_cache.rmin[k]=c;
						if(c>rmax[k])rmax[k]=c;
					}
					// Precompute receptor vdW radius (avoids repeated get_element calls in inner loop).
					// Both sides of a pair must draw from the same source, so the cached-field
					// switch applies here too — see the pb_vdw_cached comment above.
					const char* re_raw = get_element(atoms[ai].type);
					while (*re_raw == ' ') ++re_raw;
					pb_cache.rec_vdw.push_back(
						pb_vdw_cached ? atoms[ai].pb_vdw_radius
						              : posebusters_vdw_radius(re_raw, atoms[ai].radius));
					pb_cache.rec_metal.push_back(
						pb_metal_carveout && posebusters_is_coordinating_metal(re_raw) ? 1 : 0);
					// Heavy = not hydrogen. Type 39 ("Du") is FlexAID's dummy/hydrogen
					// tag; "H" covers readers that type hydrogens explicitly.
					pb_cache.rec_heavy.push_back(
						(std::strcmp(re_raw, "H") == 0 || std::strcmp(re_raw, "Du") == 0) ? 0 : 1);
				}
			}
			for (int k=0;k<3;++k){
				pb_cache.dim[k] = std::max(1, (int)((rmax[k]-pb_cache.rmin[k])*pb_cache.inv_cell) + 1);
			}
			pb_cache.grid.clear();
			pb_cache.grid.reserve(pb_cache.rec_idx.size());
			auto cidx_build = [&](int cx,int cy,int cz){
				return (cx*pb_cache.dim[1]+cy)*pb_cache.dim[2]+cz;
			};
			for (int i = 0; i < (int)pb_cache.rec_idx.size(); ++i) {
				int ri = pb_cache.rec_idx[i];
				int cx=(int)((atoms[ri].coor[0]-pb_cache.rmin[0])*pb_cache.inv_cell);
				int cy=(int)((atoms[ri].coor[1]-pb_cache.rmin[1])*pb_cache.inv_cell);
				int cz=(int)((atoms[ri].coor[2]-pb_cache.rmin[2])*pb_cache.inv_cell);
				if(cx<0)cx=0; if(cx>=pb_cache.dim[0])cx=pb_cache.dim[0]-1;
				if(cy<0)cy=0; if(cy>=pb_cache.dim[1])cy=pb_cache.dim[1]-1;
				if(cz<0)cz=0; if(cz>=pb_cache.dim[2])cz=pb_cache.dim[2]-1;
				pb_cache.grid[cidx_build(cx,cy,cz)].push_back(i); // store position in rec_idx, not atom index
			}
			pb_cache.valid = true;
		}

		// Determine whether we're using the cached path or the legacy per-eval path.
		const bool use_cache = pb_cache.valid;

		// Local grid variables: either point at the cache or build fresh (legacy).
		double l_rmin[3]  = { 1e30, 1e30, 1e30};
		double l_rmax[3]  = {-1e30,-1e30,-1e30};
		int    l_dim[3]   = {};
		double l_cell     = FA->pb_clash_ratio * 2.0 * PB_MAX_VDW;
		double l_inv_cell = 1.0 / l_cell;
		std::vector<int> lig_idx;
		lig_idx.reserve(64);
		// Legacy: also collect rec_idx and build grid locally when not using cache.
		std::vector<int>    l_rec_idx;
		std::unordered_map<int,std::vector<int>> l_grid;

		if (!use_cache) {
			// Legacy path: collect receptor atoms, bounding box, and grid (same as before).
			l_rec_idx.reserve(4096);
			for (int ai = 1; ai <= FA->atm_cnt; ++ai) {
				if (atoms[ai].optres != NULL) {
					lig_idx.push_back(ai);
				} else {
					l_rec_idx.push_back(ai);
					for (int k=0;k<3;++k){ double c=atoms[ai].coor[k]; if(c<l_rmin[k])l_rmin[k]=c; if(c>l_rmax[k])l_rmax[k]=c; }
				}
			}
			for (int k=0;k<3;++k){ l_dim[k] = std::max(1, (int)((l_rmax[k]-l_rmin[k])*l_inv_cell) + 1); }
			auto cidx = [&](int cx,int cy,int cz){ return (cx*l_dim[1]+cy)*l_dim[2]+cz; };
			l_grid.reserve(l_rec_idx.size());
			for (int ri : l_rec_idx) {
				int cx=(int)((atoms[ri].coor[0]-l_rmin[0])*l_inv_cell);
				int cy=(int)((atoms[ri].coor[1]-l_rmin[1])*l_inv_cell);
				int cz=(int)((atoms[ri].coor[2]-l_rmin[2])*l_inv_cell);
				if(cx<0)cx=0; if(cx>=l_dim[0])cx=l_dim[0]-1;
				if(cy<0)cy=0; if(cy>=l_dim[1])cy=l_dim[1]-1;
				if(cz<0)cz=0; if(cz>=l_dim[2])cz=l_dim[2]-1;
				l_grid[cidx(cx,cy,cz)].push_back(ri);
			}
		} else {
			// Cached path: only need to collect ligand atoms.
			for (int ai = 1; ai <= FA->atm_cnt; ++ai) {
				if (atoms[ai].optres != NULL) lig_idx.push_back(ai);
			}
		}

		// Select which grid/metadata to use for the scan.
		const double* rmin       = use_cache ? pb_cache.rmin      : l_rmin;
		const int*    dim        = use_cache ? pb_cache.dim        : l_dim;
		const double  inv_cell_s = use_cache ? pb_cache.inv_cell   : l_inv_cell;
		const std::unordered_map<int,std::vector<int>>& grid_ref =
			use_cache ? pb_cache.grid : l_grid;

		if (!lig_idx.empty() && (use_cache ? !pb_cache.rec_idx.empty() : !l_rec_idx.empty())) {
			auto cidx = [&](int cx,int cy,int cz){ return (cx*dim[1]+cy)*dim[2]+cz; };
			if (FA->pb_clash_weight > 0.0) {
			double pb_pen = 0.0;
			long pb_nclash = 0;
			long pb_ncarved = 0;
			for (int li : lig_idx) {
				const double lx=atoms[li].coor[0], ly=atoms[li].coor[1], lz=atoms[li].coor[2];
				// The element string is only needed for the table lookup and the metal
				// test; when the cached radius is in use and the carve-out is off,
				// skip the ~26-branch string compare entirely.
				const char* le_raw = "";
				if (!pb_vdw_cached || pb_metal_carveout) {
					le_raw = get_element(atoms[li].type);
					while (*le_raw == ' ') ++le_raw;
				}
				const double vdw_l = pb_vdw_cached
					? atoms[li].pb_vdw_radius
					: posebusters_vdw_radius(le_raw, atoms[li].radius);
				// Metal carve-out, ligand side: when the ligand atom is itself a
				// coordinating metal every pair it forms is carved out.
				const bool lig_is_metal =
					pb_metal_carveout && posebusters_is_coordinating_metal(le_raw);
				int cx=(int)((lx-rmin[0])*inv_cell_s);
				int cy=(int)((ly-rmin[1])*inv_cell_s);
				int cz=(int)((lz-rmin[2])*inv_cell_s);
				for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy)for(int dz=-1;dz<=1;++dz){
					int nx=cx+dx,ny=cy+dy,nz=cz+dz;
					if(nx<0||ny<0||nz<0||nx>=dim[0]||ny>=dim[1]||nz>=dim[2]) continue;
					auto it=grid_ref.find(cidx(nx,ny,nz));
					if(it==grid_ref.end()) continue;
					for(int pos : it->second){
						double vdw_r;
						int ri;
						bool rec_is_metal;
						if (use_cache) {
							// pos is an index into rec_idx / rec_vdw / rec_metal
							ri    = pb_cache.rec_idx[pos];
							vdw_r = pb_cache.rec_vdw[pos];
							rec_is_metal = (pb_cache.rec_metal[pos] != 0);
						} else {
							// pos is the atom index directly (legacy path)
							ri = pos;
							const char* re_raw = get_element(atoms[ri].type);
							while (*re_raw == ' ') ++re_raw;
							vdw_r = pb_vdw_cached
								? atoms[ri].pb_vdw_radius
								: posebusters_vdw_radius(re_raw, atoms[ri].radius);
							rec_is_metal =
								pb_metal_carveout && posebusters_is_coordinating_metal(re_raw);
						}
						// Metal carve-out: skip the pair if EITHER partner is a
						// coordinating metal. No-op when the carve-out is off, since
						// both flags are then hard-false.
						if (lig_is_metal || rec_is_metal) { ++pb_ncarved; continue; }
						const double ddx=lx-atoms[ri].coor[0];
						const double ddy=ly-atoms[ri].coor[1];
						const double ddz=lz-atoms[ri].coor[2];
						const double d=std::sqrt(ddx*ddx+ddy*ddy+ddz*ddz);
						if(d < 1.0e-6) continue;
						const double cr_pb=FA->pb_clash_ratio*(vdw_l+vdw_r);
						const double o=cr_pb-d;
						if(o>0.0){ pb_pen += std::pow(o, FA->pb_clash_exponent); ++pb_nclash; }
					}
				}
			}
			if (std::getenv("FLEXAIDDS_PB_CLASH_DEBUG")) {
				fprintf(stderr, "[PB_CLASH_DEBUG] lig_atoms=%zu rec_atoms=%zu nclash=%ld ncarved=%ld raw_pen=%.4f cached=%d metal_carveout=%d\n",
					lig_idx.size(),
					use_cache ? pb_cache.rec_idx.size() : l_rec_idx.size(),
					pb_nclash, pb_ncarved, pb_pen, (int)use_cache,
					(int)pb_metal_carveout);
			}
			pb_pen *= FA->pb_clash_weight;
			// Distribute to the first ligand optres (same convention as GIST).
			for(int j=0;j<FA->num_optres;++j){
				if(FA->optres[j].type == 1){ FA->optres[j].cf.pb_clash += pb_pen; break; }
			}
			}  // end pb_clash_weight > 0.0

			// ── P1: pocket-presence soft penalty ──────────────────────────────
			// Catches the "ligand left the pocket" false minimum — the dominant
			// Astex failure class here (1SG0 elected a pose whose centroid sat
			// 29.64 A from the true binding site). PoseBusters reports this
			// post-dock as protein-ligand_maximum_distance; steering on it during
			// the GA search is what stops the population settling there at all.
			//
			// Measure: distance from the ligand centroid to the nearest receptor
			// HEAVY atom. Penalty: a soft quadratic ramp that is exactly zero
			// while the centroid is within pb_pocket_radius, so shallow and
			// surface binders are untouched and only real drift is charged.
			//
			// The nearest-atom search walks the already-hoisted cell list outward
			// in Chebyshev shells and stops as soon as no unscanned cell can hold
			// anything closer ((R-1)*cell >= d_best). For a ligand sitting in the
			// pocket that terminates at shell 0 or 1 — O(1). A drifted pose costs
			// more shells, but those are exactly the poses being penalized and are
			// rare once the term is steering the population.
			if (flexaids::pb_pocket_enabled(FA->pb_pocket_weight)) {
				double sx = 0.0, sy = 0.0, sz = 0.0;
				for (int li : lig_idx) {
					sx += atoms[li].coor[0];
					sy += atoms[li].coor[1];
					sz += atoms[li].coor[2];
				}
				const double n_lig = (double)lig_idx.size();
				const double gx = sx / n_lig, gy = sy / n_lig, gz = sz / n_lig;

				const int ccx = (int)((gx-rmin[0])*inv_cell_s);
				const int ccy = (int)((gy-rmin[1])*inv_cell_s);
				const int ccz = (int)((gz-rmin[2])*inv_cell_s);

				// Enough shells to reach every cell from any centroid, in or out of box.
				const int max_shell = dim[0] + dim[1] + dim[2] +
					std::abs(ccx) + std::abs(ccy) + std::abs(ccz) + 2;
				const double cell_s = use_cache ? pb_cache.cell : l_cell;

				double best_d2 = 1e30;
				for (int R = 0; R <= max_shell; ++R) {
					// No cell at Chebyshev radius R or beyond can beat best_d2 once
					// the inner boundary of this shell is already further away.
					if (best_d2 < 1e29) {
						const double reach = (double)(R-1) * cell_s;
						if (reach > 0.0 && reach*reach >= best_d2) break;
					}
					for(int dx=-R;dx<=R;++dx)for(int dy=-R;dy<=R;++dy)for(int dz=-R;dz<=R;++dz){
						// Shell only — the interior was scanned at radius R-1.
						if (R > 0 && std::abs(dx) != R && std::abs(dy) != R && std::abs(dz) != R)
							continue;
						const int nx=ccx+dx, ny=ccy+dy, nz=ccz+dz;
						if(nx<0||ny<0||nz<0||nx>=dim[0]||ny>=dim[1]||nz>=dim[2]) continue;
						auto it=grid_ref.find(cidx(nx,ny,nz));
						if(it==grid_ref.end()) continue;
						for(int pos : it->second){
							int ri;
							bool heavy;
							if (use_cache) {
								ri    = pb_cache.rec_idx[pos];
								heavy = (pb_cache.rec_heavy[pos] != 0);
							} else {
								ri = pos;
								const char* re_raw = get_element(atoms[ri].type);
								while (*re_raw == ' ') ++re_raw;
								heavy = !(std::strcmp(re_raw,"H")==0 || std::strcmp(re_raw,"Du")==0);
							}
							if (!heavy) continue;
							const double ddx=gx-atoms[ri].coor[0];
							const double ddy=gy-atoms[ri].coor[1];
							const double ddz=gz-atoms[ri].coor[2];
							const double d2=ddx*ddx+ddy*ddy+ddz*ddz;
							if(d2 < best_d2) best_d2 = d2;
						}
					}
				}

				double pocket_pen = 0.0;
				double centroid_d = 0.0;
				if (best_d2 < 1e29) {
					centroid_d = std::sqrt(best_d2);
					const double over = centroid_d - FA->pb_pocket_radius;
					if (over > 0.0) pocket_pen = FA->pb_pocket_weight * over * over;
				}

				if (pb_pocket_debug) {
					fprintf(stderr, "[PB_POCKET] centroid_dist=%.2f pocket_radius=%.2f penalty=%.2f\n",
						centroid_d, FA->pb_pocket_radius, pocket_pen);
				}

				if (pocket_pen != 0.0) {
					// Same attribution convention as pb_clash / GIST: first ligand optres.
					for(int j=0;j<FA->num_optres;++j){
						if(FA->optres[j].type == 1){ FA->optres[j].cf.pb_clash += pocket_pen; break; }
					}
				}
			}
		}
	}

	vc_null_scorable_atoms(VC, FA->atm_cnt_real,
	                       flexaids::rigid_fastpath_requested());

	if(!FA->vindex){ free(VC->box); }
	
	return(0.0);
  
}

// get_yval lives in get_yval.cpp (binary-search scan + opt-in lock-free LUT).

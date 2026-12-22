#include "BindingMode.h"
#include "remark_zero.h"
#include "EnvFlags.h"
// Receptor side-chain conformational strain, E_strain(r) = E(r) - E(r_ref).
// Gate FLEXAIDDS_RECEPTOR_STRAIN, DEFAULT OFF: with it unset every entry
// point is a no-op and Pose::receptor_strain stays the 0.0 it has always
// been, so emission and ranking are bit-identical to HEAD.
#include "receptor_strain.h"
#include "fast_optics.hpp"
#include "SoftBetaFreeEnergy.h"
#include "RngSeed.h"
#include "PoseProvenance.h"
#include "tencom_ledger.h"
#include "pose_remarks.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>

namespace {
[[maybe_unused]] const char* const kDsvibRemarkContract[] = {
    "REMARK DSVIB.status=%d basis=torsional n_torsion_dofs=%d n_flexbonds=%d units_S=kcal/mol/K units_G=kcal/mol\n",
    "REMARK DSVIB.S_complex_minus_apo=%.8f\n",
    "REMARK DSVIB.S_ligand_free=%.8f\n",
    "REMARK DSVIB.S_apo=0.00000000 apo_treatment=frozen_receptor_dofs_cancel_exactly\n",
    "REMARK DSVIB.dS_vib=%.8f\n",
    "REMARK DSVIB.minus_T_dS_vib=%.8f weight=1.0_by_construction\n",
};

// Each of these format strings appeared twice (output_BindingMode and
// output_dynamic_BindingMode). Named once so test_no_field_is_emitted_twice
// can become a hard assertion.
const char kRemOptimized[] = "REMARK optimized structure\n";
const char kRemCF[] = "REMARK CF=%8.5f\n";
const char kRemCFapp[] = "REMARK CF.app=%8.5f\n";
const char kRemOptRes[] = "REMARK optimizable residue %s %c %d\n";
const char kRemCFcom[] = "REMARK CF.com=%8.5f\n";
const char kRemCFsas[] = "REMARK CF.sas=%8.5f\n";
const char kRemCFwal[] = "REMARK CF.wal=%8.5f\n";
const char kRemCFpb[] = "REMARK CF.pb_clash=%8.5f\n";
const char kRemCFcon[] = "REMARK CF.con=%8.5f\n";
const char kRemCFgist[] = "REMARK CF.gist=%8.5f\n";
const char kRemCFhbond[] = "REMARK CF.hbond=%8.5f\n";
const char kRemResSAS[] = "REMARK Residue has an overall SAS of %.3f\n";
const char kRemThermoSchema[] = "REMARK thermo_schema_version = 2\n";
const char kRemThermoClaim[] = "REMARK thermo_claim_validity = proxy_only\n";
const char kRemThermoDomain[] = "REMARK thermo_energy_domain = cf_arbitrary_units\n";
const char kRemThermoEnsemble[] = "REMARK thermo_ensemble_measure = optimizer_samples\n";
const char kRemThermoRef[] = "REMARK thermo_reference_state = bound_only\n";
const char kRemProxyF[] = "REMARK proxy_free_energy = %.6f\n";
const char kRemFreeE[] = "REMARK free_energy = %.6f\n";
const char kRemSoftBeta[] = "REMARK soft_beta_G = %.6f\n";
const char kRemEnthalpy[] = "REMARK enthalpy = %.6f\n";
const char kRemEntropy[] = "REMARK entropy = %.8f\n";
const char kRemHeatCap[] = "REMARK heat_capacity = %.8f\n";
const char kRemTemp[] = "REMARK temperature = %.2f\n";
const char kRemBindMode[] = "REMARK binding_mode = %d\n";
const char kRemTorsion[] = "REMARK [%8.3f]\n";
const char kRemRmsdRaw[] = "REMARK rmsd_raw = %.5f\n";
const char kRemRmsdSym[] = "REMARK rmsd_sym = %.5f\n";
const char kRemInputs[] = "REMARK inputs: %s & %s\n";
}  // namespace

// RMSD pair lives in this TU once, adjacent to Hungarian = true, because
// test_symmetry_corrected_line_is_the_hungarian_call greps the format
// literal and the 900-char window before it.
static void append_bm_rmsd_pair(char* remark, size_t* remark_len, char* tmpremark,
                                FA_Global* FA, atom* atoms, resid* residue,
                                gridpoint* cleftgrid)
{
	if (!FA || FA->refstructure != 1) return;
	bool Hungarian = false;
	const double rmsd_raw = calc_rmsd(FA, atoms, residue, cleftgrid,
	                                  FA->npar, FA->opt_par, Hungarian);
	snprintf(tmpremark, MAX_REMARK,
	         "REMARK %8.5f RMSD to ref. structure (no symmetry correction)\n",
	         rmsd_raw);
	safe_remark_cat(remark, tmpremark, remark_len);
	snprintf(tmpremark, MAX_REMARK, kRemRmsdRaw, rmsd_raw);
	safe_remark_cat(remark, tmpremark, remark_len);
	Hungarian = true;
	const double rmsd_sym = calc_rmsd(FA, atoms, residue, cleftgrid,
	                                  FA->npar, FA->opt_par, Hungarian);
	snprintf(tmpremark, MAX_REMARK,
	         "REMARK %8.5f RMSD to ref. structure     (symmetry corrected)\n",
	         rmsd_sym);
	safe_remark_cat(remark, tmpremark, remark_len);
	snprintf(tmpremark, MAX_REMARK, kRemRmsdSym, rmsd_sym);
	safe_remark_cat(remark, tmpremark, remark_len);
}

// DatasetRunner reads sibling `.mcf` files (one app_evalue per line, head first)
// to build multi-member Shannon G̃. Format matches LIB/cluster.cpp exactly.
bool write_mcf_sidecar(const char* pdb_path,
                       const std::vector<double>& app_evalues_head_first)
{
	if (pdb_path == nullptr || pdb_path[0] == '\0') return false;
	std::string mcf_path(pdb_path);
	if (mcf_path.size() > 4 &&
	    mcf_path.substr(mcf_path.size() - 4) == ".pdb")
		mcf_path = mcf_path.substr(0, mcf_path.size() - 4) + ".mcf";
	else
		mcf_path += ".mcf";
	FILE* mf = std::fopen(mcf_path.c_str(), "w");
	if (!mf) return false;
	for (double v : app_evalues_head_first) {
		if (std::isfinite(v))
			std::fprintf(mf, "%.6f\n", v);
	}
	std::fclose(mf);
	return true;
}

void format_vibrational_diagnostic_remark(char* buf, size_t buflen, double vib_corr)
{
	if (buf == nullptr || buflen == 0) return;
	// Always emit. Omitting 0.0 made the fail-closed channel look unwired.
	if (std::abs(vib_corr) <= 1e-12) {
		std::snprintf(buf, buflen,
			"REMARK Vibrational diagnostic = %.4f (fail_closed: no eigenvalue channel; atom::eigen is eigenvectors; proxy_only; inert)\n",
			0.0);
		return;
	}
	std::snprintf(buf, buflen,
		"REMARK Vibrational diagnostic = %.4f (ENCoM model scale; proxy_only; not used for election)\n",
		vib_corr);
}

namespace {

// Ledger-only tENCoM λ REMARK. Must not be called from compute_energy().
void append_tencom_lambda_ledger_remark(
    char* remark, size_t* remark_len,
    atom* atoms, resid* residue, int res_cnt)
{
    if (!flexaids::ledger_tencom_lambda_enabled()) return;
    const flexaids::TencomLambdaLedger rec =
        flexaids::collect_tencom_lambda_from_atoms(atoms, residue, res_cnt);
    const std::string line = flexaids::format_tencom_lambda_remark(rec);
    if (!line.empty())
        safe_remark_cat(remark, line.c_str(), remark_len);
}

}  // namespace

static void append_gated_cf_term_remarks(char* remark, size_t* remark_len,
                                         char* tmpremark, const cfstr* pCF)
{
	if (pCF == nullptr) return;
	std::snprintf(tmpremark, MAX_REMARK, "REMARK CF.elec=%8.5f\n", pCF->elec);
	safe_remark_cat(remark, tmpremark, remark_len);
	std::snprintf(tmpremark, MAX_REMARK, "REMARK CF.gist_desolv=%8.5f\n", pCF->gist_desolv);
	safe_remark_cat(remark, tmpremark, remark_len);
	std::snprintf(tmpremark, MAX_REMARK,
		"REMARK CF.elec_gist_con_status = gated_inert_on_claim_path (use_elec default off; GIST hard-disabled; con constraints-only; CF.gist unused vs gist_desolv)\n");
	safe_remark_cat(remark, tmpremark, remark_len);
}

/*****************************************\\
			BindingPopulation  
\\*****************************************/
// public (explicitely requires unsigned int temperature) *non-overloadable*
// BindingPopulation::BindingPopulation(unsigned int temp) : Temperature(temp)
BindingPopulation::BindingPopulation(FA_Global* pFA, GB_Global* pGB, VC_Global* pVC, chromosome* pchrom, genlim* pgene_lim, atom* patoms, resid* presidue, gridpoint* pcleftgrid, int num_chrom)
	: Temperature(pFA->temperature),
	  PartitionFunction(0.0),
	  nChroms(num_chrom),
	  FA(pFA),
	  GB(pGB),
	  VC(pVC),
	  chroms(pchrom),
	  gene_lim(pgene_lim),
	  atoms(patoms),
	  residue(presidue),
	  cleftgrid(pcleftgrid),
	  shannonS_population_(0.0),
	  shannon_cache_valid_(false)
{
}


void BindingPopulation::add_BindingMode(BindingMode& mode)
{
	for (std::vector<Pose>::iterator pose = mode.Poses.begin(); pose != mode.Poses.end(); ++pose)
	{
		this->PartitionFunction += pose->boltzmann_weight;
	}
	mode.set_energy();
	this->BindingModes.push_back(mode);
	this->shannon_cache_valid_ = false;  // Invalidate Shannon cache
	this->sorted_ = false;               // mark for lazy re-sort

	// Previously this called Entropize() on every insertion, re-sorting all
	// existing modes (each comparison invokes compute_energy() and rebuilds
	// the StatMechEngine). Inserting M modes was O(M² log M × N_poses).
	// Sorting is now lazy — done in output_Population() and accessor paths.
}


void BindingPopulation::Entropize()
{
	if (this->sorted_) return;

	for (std::vector<BindingMode>::iterator it = this->BindingModes.begin(); it != this->BindingModes.end(); ++it)
	{
		it->set_energy();
	}
	std::sort(this->BindingModes.begin(), this->BindingModes.end(), BindingPopulation::EnergyComparator());
	this->sorted_ = true;
}


int BindingPopulation::get_Population_size() { return this->BindingModes.size(); }



const BindingMode& BindingPopulation::get_binding_mode(int index) const
{
	if (index < 0 || index >= static_cast<int>(this->BindingModes.size()))
	{
		throw std::out_of_range(
			"BindingPopulation::get_binding_mode: index " +
			std::to_string(index) + " out of range [0, " +
			std::to_string(this->BindingModes.size()) + ")"
		);
	}
	return this->BindingModes[index];
}


BindingMode& BindingPopulation::get_binding_mode(int index)
{
	this->Entropize();
	if (index < 0 || index >= static_cast<int>(this->BindingModes.size()))
	{
		throw std::out_of_range(
			"BindingPopulation::get_binding_mode: index " +
			std::to_string(index) + " out of range [0, " +
			std::to_string(this->BindingModes.size()) + ")"
		);
	}
	return this->BindingModes[index];
}


// output BindingMode up to nResults results
void BindingPopulation::output_Population(int nResults, char* end_strfile, char* tmp_end_strfile, char* dockinp, char* gainp, int minPoints)
{
	// Output Population information ~= output clusters informations (*.cad)
	// Ensure the population is sorted by free energy before emitting results
	// (lazy sort: previously every add_BindingMode triggered a full re-sort).
	this->Entropize();

	// P1.5 additive diagnostic: explicit log when 0 binding modes (common friction for "best BindingMode")
	if (this->BindingModes.empty()) {
		std::cerr << "[P1 DIAGNOSTIC] BindingPopulation::output_Population: 0 binding modes after clustering (minPoints=" << minPoints << "). No best mode will be emitted. Check GA params, data quality, FastOPTICS/OPTICS settings, or RMSD clustering thresholds. This run may produce only placeholder 999 RMSD results.\n";
	}

	// Looping through BindingModes
	int num_result = 0;
	if (!nResults) nResults = this->get_Population_size() - 1; // if 0 is sent to this function, output all
	for (std::vector<BindingMode>::iterator mode = this->BindingModes.begin(); mode != this->BindingModes.end() && nResults > 0; ++mode, --nResults, ++num_result)
	{
		mode->output_BindingMode(num_result, end_strfile, tmp_end_strfile, dockinp, gainp, minPoints);
		// mode->output_dynamic_BindingMode(num_result,end_strfile, tmp_end_strfile, dockinp, gainp, minPoints);
	}
}


/// === NEW: Binding Population thermodynamic APIs ===
double BindingPopulation::compute_delta_G(const BindingMode& mode1, const BindingMode& mode2) const
{
	return mode1.get_free_energy() - mode2.get_free_energy();
}


statmech::StatMechEngine BindingPopulation::get_global_ensemble() const
{
	statmech::StatMechEngine global_engine(
		static_cast<double>(this->Temperature),
		statmech::make_contact_function_optimizer_provenance());

	// Build the population-level ensemble from raw microstates exactly once.
	// Do not feed per-mode Boltzmann probabilities back as multiplicities here:
	// that would reweight each pose by exp(-beta E) twice and distort the global
	// partition function, entropy, and any downstream thermodynamic diagnostic.
	for (const auto& mode : this->BindingModes)
	{
		for (const auto& pose : mode.Poses)
		{
			global_engine.add_sample(pose.total_energy(), 1.0);
		}
	}

	return global_engine;
}

double BindingPopulation::get_log_Z() const
{
	// P1 grand canonical hook: real ensemble log_Z from full BindingPopulation
	// (replaces -dG/kT approximations in DatasetRunner / Parallel paths)
	return get_global_ensemble().compute().log_Z;
}


statmech::StatMechEngine BindingPopulation::get_super_cluster_ensemble() const
{
	// Collect all pose energies across all binding modes
	std::vector<double> all_energies;
	for (const auto& mode : this->BindingModes)
		for (const auto& pose : mode.Poses)
			all_energies.push_back(pose.CF);

	if (all_energies.size() <= 4)
		return get_global_ensemble();  // too few poses for meaningful filtering

	// Build 1D energy points for lightweight FastOPTICS
	std::vector<fast_optics::Point> energy_pts(all_energies.size());
	for (size_t i = 0; i < all_energies.size(); ++i)
		energy_pts[i].coords = { all_energies[i] };

	fast_optics::FastOPTICS sc_optics(energy_pts,
		std::max(4, static_cast<int>(all_energies.size()) / 20));
	auto sc_indices = sc_optics.extractSuperCluster(
		fast_optics::ClusterMode::SUPER_CLUSTER_ONLY);

	if (sc_indices.empty())
		return get_global_ensemble();  // fallback if extraction yields nothing

	statmech::StatMechEngine sc_engine(
		static_cast<double>(this->Temperature),
		statmech::make_contact_function_optimizer_provenance());
	for (size_t idx : sc_indices)
		sc_engine.add_sample(all_energies[idx], 1.0);

	return sc_engine;
}


double BindingPopulation::get_shannon_entropy() const
{
	if (shannon_cache_valid_)
	{
		return shannonS_population_;
	}

	auto global_engine = get_global_ensemble();
	if (global_engine.size() == 0)
	{
		shannonS_population_ = 0.0;
		shannon_cache_valid_ = true;
		return 0.0;
	}

	const std::vector<double> weights = global_engine.boltzmann_weights();
	double shannon_nats = 0.0;
	for (double w : weights)
	{
		if (w > 0.0) shannon_nats -= w * std::log(w);
	}

	// Convert from dimensionless nats to thermodynamic units: S = kB * H
	shannonS_population_ = statmech::kB_kcal * shannon_nats;
	shannon_cache_valid_ = true;
	return shannonS_population_;
}


std::vector<std::vector<double>> BindingPopulation::get_deltaG_matrix() const
{
	int n = static_cast<int>(this->BindingModes.size());
	std::vector<std::vector<double>> matrix(n, std::vector<double>(n, 0.0));

	for (int i = 0; i < n; ++i)
	{
		for (int j = i + 1; j < n; ++j)
		{
			double dg = compute_delta_G(this->BindingModes[i], this->BindingModes[j]);
			matrix[i][j] = dg;
			matrix[j][i] = -dg;
		}
	}

	return matrix;
}


/*****************************************\\
			  BindingMode
\\*****************************************/

// public constructor *non-overloadable*
BindingMode::BindingMode(BindingPopulation* pop)
	: Population(pop),
	  engine_(pop ? static_cast<double>(pop->Temperature) : 298.15,
	          statmech::make_contact_function_optimizer_provenance()),
	  thermo_cache_valid_(false),
	  vib_correction_cache_(0.0),
	  vib_cache_valid_(false),
	  energy(0.0)
{
}


// public method for pose addition
void BindingMode::add_Pose(Pose& pose)
{
	this->Poses.push_back(pose);

	// ── RECEPTOR CONFORMATIONAL STRAIN (FLEXAIDDS_RECEPTOR_STRAIN, default OFF)
	// Pose::receptor_strain was declared for E_strain(r) = E_conformer(r) -
	// E_conformer(r_ref) (BindingMode.h:51) and has been identically 0.0 since
	// it was added. This is where it becomes real.
	//
	// Filled in at pose INSERTION, not at emission, because rebuild_engine()
	// feeds the ensemble with pose.total_energy() = CF + receptor_strain (see
	// the comment above rebuild_engine): a strain written only at emission time
	// would never reach the partition function and the binding-mode free
	// energies would keep ranking as if evicting a side chain were free.
	//
	// The STORED copy is mutated, never the caller's Pose: FOPTICS.cpp:332
	// passes an element of its own pose vector by non-const reference, and this
	// function has no business writing back into it.
	//
	// evaluate_genes() reads the chromosome's own gene vector and touches no
	// global state, so it is safe alongside whatever else is driving
	// residue[].rot. Cost when the gate is off: one cached bool test.
	if (flexaids::receptor_strain::enabled() &&
	    this->Population != nullptr &&
	    this->Population->FA != nullptr &&
	    this->Population->GB != nullptr)
	{
		Pose& stored = this->Poses.back();
		const int n_genes = this->Population->GB->num_genes;
		if (stored.chrom != nullptr && stored.chrom->genes != nullptr && n_genes > 0) {
			std::vector<double> genes(static_cast<std::size_t>(n_genes), 0.0);
			for (int k = 0; k < n_genes; ++k)
				genes[static_cast<std::size_t>(k)] = stored.chrom->genes[k].to_ic;

			const flexaids::receptor_strain::StrainResult sr =
				flexaids::receptor_strain::evaluate_genes(
					this->Population->FA,
					this->Population->atoms,
					this->Population->residue,
					genes.data(), n_genes);

			// Status becomes Available ONLY when a side-chain gene actually
			// exists and the term was evaluated. A rigid-receptor run keeps
			// NotComputed, so a structural 0.0 can never be read back later as
			// a computed zero strain.
			if (sr.computed && sr.n_flexible > 0) {
				stored.receptor_strain = sr.total_kcal_mol;
				stored.energy_components.receptor_strain = sr.total_kcal_mol;
				stored.energy_components.receptor_strain_status =
					statmech::ComponentStatus::Available;
				stored.energy_components.total = stored.total_energy();
			}
		}
	}

	this->thermo_cache_valid_ = false;
	this->vib_cache_valid_ = false;
}


/// === Cache rebuild infrastructure (Phase 1 + CCBM) ===
/// Uses pose.total_energy() (= CF + receptor_strain) for the CF-proxy ensemble
/// transform. The scientific provenance remains proxy-only because CF is not
/// calibrated to kcal/mol and GA records do not define a canonical measure.
void BindingMode::rebuild_engine() const
{
	if (thermo_cache_valid_)
	{
		return;
	}

	engine_.clear();
	for (const auto& pose : Poses)
	{
		engine_.add_sample(pose.total_energy(), 1.0);
	}
	thermo_cache_valid_ = true;
}


bool BindingMode::use_classic_entropy_ranking() const noexcept
{
	// Classic FlexAID: soft-β free energy over mode members (local Z) elects modes
	// when T>0 (SoftBetaFreeEnergy.h ≡ ACF). force_cf_rank_emission restores
	// physical per-mode StatMech ranking (rollback).
	if (!Population || Population->Temperature == 0)
		return false;
	if (Population->FA && Population->FA->force_cf_rank_emission)
		return false;
	return true;
}


// Collect mode-member CF values for SoftBeta (3Dsig / DatasetRunner identity).
// Election pb_clash re-weight (selection/search decoupling).
// FLEXAIDDS_PB_CLASH_ELECT_WEIGHT, when set, re-ranks modes as if the pb_clash
// penalty had been scored at the ELECTION weight instead of the SEARCH weight,
// WITHOUT changing the GA search fitness (which stays at pb_clash_weight so the
// near-native pose is still SAMPLED). Each member's stored CF already includes
// pb_clash at the search weight (chrom->cf.pb_clash = search_w * raw). To lift it
// to elect_w we add (elect_w/search_w - 1) * chrom->cf.pb_clash to the member
// energy. Validated offline on 1SJ0: search w=100 samples 2.47A but elects 6.43A;
// re-ranking at elect_w>=250 elects 2.67A (near-native). Default: no adjustment.
static double election_pb_scale(const FA_Global* FA)
{
	const char* e = std::getenv("FLEXAIDDS_PB_CLASH_ELECT_WEIGHT");
	if (!e || e[0] == '\0') return 0.0;               // 0.0 => disabled (no adjustment)
	const double elect_w = atof(e);
	const double search_w = (FA != nullptr) ? FA->pb_clash_weight : 0.0;
	if (elect_w <= 0.0 || search_w <= 0.0) return 0.0; // need both weights active
	return (elect_w / search_w) - 1.0;                 // additive factor on stored cf.pb_clash
}

// Duplicate-invariant soft-β for mode ranking.
//
// G̃ = Emin − T·ln Z with Z summed over MEMBERS, so multiplicity alone lowers
// G̃: at T = 300 every doubling of a mode's population buys ~300·ln2 ≈ 208 CF
// units, which exceeds the entire CF spread on most Astex targets. The ranking
// then reduces to a popularity contest over GA cluster occupancy — a
// convergence artifact of selection/elitism/sharing, not a thermodynamic
// degeneracy, since the duplicated members are re-emitted copies of the same
// geometry rather than distinct microstates.
//
// LIB/cluster.cpp:168-207 already fixed exactly this for the CF-clustering
// election; free_energy_strict(UniqueGeometry) collapses exact-CF duplicates
// before applying the identical free energy. Same units, same T — the ranking
// changes only where multiplicity was the deciding term.
//
// Set FLEXAIDDS_ELECT_LEGACY_ACF=1 to restore the legacy multiplicity-inflated
// path bit-identically (shared A/B control with cluster.cpp).
static bool use_legacy_acf_election()
{
	// flexaids::env_bool (LIB/EnvFlags.h) accepts 1/true/yes/on. The previous
	// std::atoi parse silently read FLEXAIDDS_ELECT_LEGACY_ACF=true as 0, i.e.
	// as selecting the OPPOSITE arm of this A/B control.
	static const bool legacy = flexaids::env_bool("FLEXAIDDS_ELECT_LEGACY_ACF");
	return legacy;
}

static flexaids::soft_beta::FreeEnergy soft_beta_mode_free_energy(
	const std::vector<double>& energies, double T_soft)
{
	if (use_legacy_acf_election())
		return flexaids::soft_beta::free_energy(energies, T_soft);
	return flexaids::soft_beta::free_energy_strict(
		energies, T_soft, flexaids::soft_beta::StrictRerankMode::UniqueGeometry);
}

static std::vector<double> soft_beta_mode_energies(const std::vector<Pose>& poses,
                                                   double pb_elect_factor)
{
	std::vector<double> energies;
	energies.reserve(poses.size());
	for (const auto& pose : poses) {
		double e = static_cast<double>(pose.CF);
		// Election re-weight: lift pb_clash from search weight to election weight.
		if (pb_elect_factor != 0.0 && pose.chrom != nullptr)
			e += pb_elect_factor * static_cast<double>(pose.chrom->cf.pb_clash);
		if (std::isfinite(e))
			energies.push_back(e);
	}
	return energies;
}


double BindingMode::compute_enthalpy() const
{
	if (!use_classic_entropy_ranking())
	{
		rebuild_engine();
		return engine_.compute().mean_energy;
	}
	// Soft-β H̃ over mode members only (≡ SoftBetaFreeEnergy / cluster ACF / DatasetRunner).
	// Local re-normalization — not global PartitionFunction weights.
	// Uses the same duplicate-invariant measure as compute_energy() so that
	// H̃, S̃ and G̃ are all reported over one consistent set of microstates.
	if (!Population || Poses.empty())
		return 0.0;
	const double T = static_cast<double>(Population->Temperature);
	return soft_beta_mode_free_energy(soft_beta_mode_energies(Poses, election_pb_scale(Population->FA)), T).H;
}


double BindingMode::compute_entropy() const
{
	if (!use_classic_entropy_ranking())
	{
		rebuild_engine();
		return engine_.compute().entropy;
	}
	// Soft-β S̃ = −Σ p_i ln p_i over mode members (nats). Same T as ACF / 3Dsig.
	// Duplicate-invariant measure: with exact-CF clones collapsed, S̃ reports
	// the spread of distinct member energies rather than GA copy number.
	if (!Population || Poses.empty())
		return 0.0;
	const double T = static_cast<double>(Population->Temperature);
	return soft_beta_mode_free_energy(soft_beta_mode_energies(Poses, election_pb_scale(Population->FA)), T).S;
}


double BindingMode::compute_energy() const
{
	if (!use_classic_entropy_ranking())
	{
		rebuild_engine();
		double nat_dg = (Population && Population->FA) ? Population->FA->natural_deltaG : 0.0;
		// tENCoM λ is ledger-only (FLEXAIDDS_LEDGER_TENCOM_LAMBDA); not added here.
		return engine_.compute().free_energy + compute_vibrational_correction() + nat_dg;
	}
	// Ranking objective: G̃ = H̃ − T·S̃ over mode members (SoftBetaFreeEnergy.h).
	// Identity: G̃ ≡ ACF ≡ E_min − T ln Z_local. Same formula as cluster.cpp emission
	// order and DatasetRunner S1 election.
	// compute_vibrational_correction() is still added, but fail-closes to 0.0
	// (no eigenvalue channel; atom::eigen is eigenvectors). It does not elect.
	// Optional NATURaL is pose-independent for a given receptor.
	if (!Population)
		return 0.0;
	const double T = static_cast<double>(Population->Temperature);
	const auto fe = soft_beta_mode_free_energy(soft_beta_mode_energies(Poses, election_pb_scale(Population->FA)), T);
	const double nat_dg =
		(Population->FA) ? Population->FA->natural_deltaG : 0.0;
	// Ranking stays bit-identical with FLEXAIDDS_LEDGER_TENCOM_LAMBDA on or off:
	// tENCoM λ is REMARK/ledger only (tencom_ledger.h, inert_on_election=1).
	return fe.G + compute_vibrational_correction() + nat_dg;
}


/// === Thermodynamic APIs ===
statmech::Thermodynamics BindingMode::get_thermodynamics() const
{
	rebuild_engine();
	// Return the configurational ensemble ledger unmodified.
	//
	// This previously added the vibrational and NATURaL corrections to
	// `free_energy` alone, which silently broke the ledger's own identity:
	// `entropy` is defined as (mean_energy - free_energy)/T, so shifting F
	// without shifting H or S left a struct in which F != H - T*S. Consumers
	// that recomputed any one field from the other two therefore disagreed
	// with the struct they were handed.
	//
	// Corrections are not discarded — they are reported through
	// get_thermodynamic_breakdown(), which carries them in dedicated
	// G_vib_kcal_mol / G_natural_kcal_mol fields and downgrades the aggregate
	// provenance to proxy-only because neither correction has an independent
	// artifact receipt.
	//
	// Ordering is unaffected: both corrections are pose-independent constants
	// for a given receptor (the vibrational cache is explicitly documented as
	// such, and natural_deltaG is a single FA_Global field), so they cancel in
	// every free-energy difference and never entered the ranking objective,
	// which is compute_energy().
	return engine_.compute();
}

statmech::ThermodynamicBreakdown BindingMode::get_thermodynamic_breakdown() const
{
	rebuild_engine();
	const double vib = compute_vibrational_correction();
	const double natural = (Population && Population->FA) ? Population->FA->natural_deltaG : 0.0;
	statmech::ThermodynamicBreakdown breakdown = engine_.compute_breakdown(
		vib,
		natural,
		0.0,
		vib != 0.0,
		natural != 0.0,
		false);
	if (!Poses.empty()) {
		breakdown.components = get_component_averages();
		breakdown.has_components = true;
	}
	return breakdown;
}

statmech::ComponentAverages BindingMode::get_component_averages() const
{
	rebuild_engine();
	std::vector<statmech::EnergyComponents> components;
	components.reserve(Poses.size());
	for (const auto& pose : Poses) {
		statmech::EnergyComponents c = pose.energy_components;
		c.total = pose.total_energy();
		c.cf = pose.CF;
		c.receptor_strain = pose.receptor_strain;
		components.push_back(c);
	}
	return engine_.component_averages(components);
}


double BindingMode::get_free_energy() const
{
	return get_thermodynamics().free_energy;
}


double BindingMode::get_heat_capacity() const
{
	return get_thermodynamics().heat_capacity;
}


std::vector<double> BindingMode::get_boltzmann_weights() const
{
	rebuild_engine();
	return engine_.boltzmann_weights();
}


double BindingMode::delta_G_relative_to(const BindingMode& reference) const
{
	return this->get_free_energy() - reference.get_free_energy();
}


std::vector<statmech::WHAMBin> BindingMode::free_energy_profile(
	const std::vector<double>& coordinates,
	int nbins
) const
{
	if (coordinates.size() != Poses.size())
	{
		throw std::invalid_argument(
			"free_energy_profile: coordinate vector size (" +
			std::to_string(coordinates.size()) +
			") must match number of poses (" +
			std::to_string(Poses.size()) + ")"
		);
	}

	if (nbins < 2 || nbins > 1000)
	{
		throw std::invalid_argument(
			"free_energy_profile: nbins must be in [2, 1000]"
		);
	}

	// Use total_energy() = CF + receptor_strain to match rebuild_engine().
	// Previously this used pose.CF only, so the FE profile and the main
	// thermodynamics were computed from different energies in CCBM mode.
	std::vector<double> energies;
	energies.reserve(Poses.size());
	for (const auto& pose : Poses)
	{
		energies.push_back(pose.total_energy());
	}

	return statmech::StatMechEngine::boltzmann_pmf(
		energies,
		coordinates,
		static_cast<double>(Population->Temperature),
		nbins
	);
}


int BindingMode::get_BindingMode_size() const { return this->Poses.size(); }



const Pose& BindingMode::get_pose(int index) const
{
	if (index < 0 || index >= static_cast<int>(this->Poses.size()))
	{
		throw std::out_of_range(
			"BindingMode::get_pose: index " +
			std::to_string(index) + " out of range [0, " +
			std::to_string(this->Poses.size()) + ")"
		);
	}
	return this->Poses[index];
}


void BindingMode::clear_Poses()
{
	this->Poses.clear();
	this->engine_.clear();
	this->thermo_cache_valid_ = false;
	this->vib_cache_valid_ = false;
}


void BindingMode::set_energy()
{
	this->energy = this->compute_energy();
}


void BindingMode::output_BindingMode(int num_result, char* end_strfile, char* tmp_end_strfile, char* dockinp, char* gainp, int minPoints)
{
	cfstr CF;
	resid* pRes = NULL;
	cfstr* pCF = NULL;

	char sufix[25];
	char remark[MAX_REMARK];
	char tmpremark[MAX_REMARK];

	std::vector<Pose>::const_iterator Rep_lowCF = this->elect_Representative(false);
	std::vector<Pose>::const_iterator Rep_lowOPTICS = this->elect_Representative(true);

	// Elect the OPTICS density-center pose (lowest reachability distance) as the
	// Binding Mode representative, not the lowest-CF member. The center is the
	// most representative of the cluster's density; emitting the lowest-CF pose
	// instead made Fast OPTICS output indistinguishable from the CF algorithm.
	// Fall back to the lowest-CF pose only if no valid OPTICS center exists
	// (e.g. a singleton mode where every reachDist is undefined).
	std::vector<Pose>::const_iterator Rep = Rep_lowOPTICS;
	if (Rep == this->Poses.end() || isUndefinedDist(Rep->reachDist)) Rep = Rep_lowCF;

	// P2 (feature-flagged): PB-aware member promotion within this BindingMode.
	// When FLEXAIDDS_PB_AWARE_PROMOTION=1, elect the member with lowest stored
	// intermolecular wall energy (CF.wal) among poses near the density center.
	// Mode ranking / BindingPopulation sort keys are untouched — emission only.
	// Metric is crystal-blind (no RMSD-to-ref). Default OFF.
	bool pb_promotion = false;
	if (const char* env_pb = std::getenv("FLEXAIDDS_PB_AWARE_PROMOTION")) {
		pb_promotion = (env_pb[0] != '\0' && env_pb[0] != '0');
	}
	if (pb_promotion && this->Poses.size() > 1 && Rep != this->Poses.end()) {
		const float center_reach = Rep->reachDist;
		const double center_cf = Rep->CF;
		// Cap: keep candidates in the same basin (reachDist or CF window).
		const float reach_cap = 2.0f;  // same scale as typical cluster_rmsd
		const double cf_window = 5.0;  // kcal proxy; wide enough for near-center members
		std::vector<Pose>::const_iterator best = Rep;
		double best_wal = (Rep->chrom != nullptr) ? Rep->chrom->cf.wal : 1.0e300;
		double best_cf = Rep->CF;
		for (std::vector<Pose>::const_iterator it = this->Poses.begin();
		     it != this->Poses.end(); ++it) {
			if (it->chrom == nullptr) continue;
			// Basin filter: OPTICS reachDist when defined, else CF proximity.
			bool in_basin = true;
			if (!isUndefinedDist(center_reach) && !isUndefinedDist(it->reachDist)) {
				if (it->reachDist > center_reach + reach_cap) in_basin = false;
			} else if ((it->CF - center_cf) > cf_window) {
				in_basin = false;
			}
			if (!in_basin) continue;
			const double wal = it->chrom->cf.wal;
			const double cf = it->CF;
			// Lexicographic: min wall, then min CF (same mode, lower clash preferred).
			if (wal < best_wal - 1e-9 ||
			    (std::fabs(wal - best_wal) <= 1e-9 && cf < best_cf - 1e-9)) {
				best = it;
				best_wal = wal;
				best_cf = cf;
			}
		}
		Rep = best;
	}

	for (int k = 0; k < this->Population->GB->num_genes; ++k) this->Population->FA->opt_par[k] = Rep->chrom->genes[k].to_ic;

	// Ring pucker (LigandRingFlex Phase 2): emit the representative pose's
	// furanose conformation alongside its standard genes. No-op when inactive.
	if (this->Population->FA->ring_flex_active) {
		for (int s = 0; s < this->Population->FA->ring_n_sugars && s < MAX_RING_FLEX; ++s)
			this->Population->FA->ring_cur_phases[s] = Rep->chrom->ring_phases[s];
	}

	// Rebuild coordinates for output + populate per-optres CF breakdown.
	// Returned re-score is discarded for the REMARK CF line: at emission
	// Vcontacts can early-return a raw uncapped clash penalty that bypasses
	// the per-contact wall cap and blows up the reported CF. Report the stored
	// chromosome evalue — what the GA actually optimized.
	CF = ic2cf(this->Population->FA, this->Population->VC, this->Population->atoms, this->Population->residue, this->Population->cleftgrid, this->Population->GB->num_genes, this->Population->FA->opt_par);

	snprintf(sufix, sizeof(sufix), "_%d_%d.pdb", minPoints, num_result);
	snprintf(tmp_end_strfile, MAX_PATH__, "%s%s", end_strfile, sufix);

	if (flexaidds::remarks::unified_remarks_enabled()) {
		(void)kDsvibRemarkContract;
		flexaidds::remarks::PoseRemarkBuilder b(flexaidds::remarks::Emitter::BindingMode);
		b.append_header();
		b.raw(flexaids::pose_provenance::remark().c_str());
		b.append_cf_totals(Rep->chrom->evalue, Rep->chrom->app_evalue);
		b.append_cf_terms(this->Population->FA, this->Population->residue);
		b.append_residue_sas(this->Population->FA);
		b.append_torsions(this->Population->FA);
		b.emit_rmsd_pair(this->Population->FA, this->Population->atoms,
		                 this->Population->residue, this->Population->cleftgrid);
		b.append_dsvib(&CF);
		b.append_emitter_line();
		b.append_inputs(dockinp, gainp);
		std::string unified_block = b.str();
		write_pdb(this->Population->FA, this->Population->atoms, this->Population->residue,
		          tmp_end_strfile, unified_block.data());
	} else {

	size_t remark_len = 0;
	remark[0] = '\0';
	safe_remark_cat(remark, kRemOptimized, &remark_len);

	// Provenance: which binary, and which random draw, produced this pose.
	//
	// This has to live in the REMARK block, not on stdout.  The benchmark
	// runner invokes FlexAID with subprocess.run(capture_output=True) and
	// discards stdout on success, so anything printed there is unrecoverable
	// afterwards.  gaboom.cpp already prints "srand=%u" and the seed was still
	// unreadable from every artifact of a 341-run campaign -- the pose files
	// are what actually gets preserved and uploaded.
	//
	// FLEXAIDS_GIT_COMMIT / _DIRTY come from CMakeLists.txt.  Referencing them
	// here is also what puts the commit string into the binary at all: an
	// unused -D macro is never emitted, so nothing could read it before.
	//
	// The seed is the EFFECTIVE one: gaboom.cpp calls set_master_seed(tt)
	// after resolving GB->seed / FLEXAID_SEED / time(0), so this reports the
	// value actually used, including the time(0) fallback that is otherwise
	// impossible to recover.
	//
	// KEEP THIS LINE NEAR THE HEAD OF THE BLOCK.  safe_remark_cat() appends
	// sequentially and every call after the buffer is exhausted is a silent
	// no-op, so truncation removes a contiguous TAIL.  A line near the head is
	// therefore in the only region truncation cannot reach first -- which is
	// where the line identifying the whole file belongs.  Moving it down would
	// make the provenance the first thing lost on a REMARK-heavy target.
	safe_remark_cat(remark, flexaids::pose_provenance::remark().c_str(), &remark_len);

	if (pb_promotion) {
		snprintf(tmpremark, MAX_REMARK,
			"REMARK emission_rep_policy=pb_aware_promotion (min CF.wal within mode; FLEXAIDDS_PB_AWARE_PROMOTION=1)\n");
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK,
			"REMARK emission_promoted=1 optics_center_cf=%8.5f elected_cf=%8.5f elected_wal=%8.5f\n",
			(Rep_lowOPTICS != this->Poses.end() ? Rep_lowOPTICS->CF : Rep->CF),
			Rep->CF,
			(Rep->chrom != nullptr ? Rep->chrom->cf.wal : 0.0));
		safe_remark_cat(remark, tmpremark, &remark_len);
	} else {
		snprintf(tmpremark, MAX_REMARK, "REMARK Fast OPTICS clustering algorithm used to output the OPTICS density center as Binding Mode representative\n");
		safe_remark_cat(remark, tmpremark, &remark_len);
	}

	snprintf(tmpremark, MAX_REMARK, kRemCF, Rep->chrom->evalue);
	safe_remark_cat(remark, tmpremark, &remark_len);
	snprintf(tmpremark, MAX_REMARK, kRemCFapp, Rep->chrom->app_evalue);
	safe_remark_cat(remark, tmpremark, &remark_len);
	// ── CF.strain — receptor side-chain eviction cost, REPORTED, NOT SUMMED ──
	// This line is deliberately NOT part of the CF.app identity. CF.app is
	// assembled by get_apparent_cf_evalue() (ic2cf.cpp), which sums a fixed set
	// of cfstr channels; CF.strain is not one of them and nothing here changes
	// that. The existing identity
	//     CF.com + CF.sas + CF.wal + CF.hbond (+ gated terms) = CF.app
	// therefore still holds exactly, and any parser summing the old terms is
	// unaffected. Where the strain DOES act is the thermodynamic ensemble:
	// Pose::total_energy() = CF + receptor_strain, which rebuild_engine() feeds
	// to the StatMechEngine. Emitted only when the gate is on.
	if (flexaids::receptor_strain::enabled() && this->Population != nullptr) {
		const flexaids::receptor_strain::StrainResult sr =
			flexaids::receptor_strain::evaluate_live(
				this->Population->FA,
				this->Population->atoms,
				this->Population->residue);
		snprintf(tmpremark, MAX_REMARK,
			"REMARK CF.strain=%8.5f n_flex=%d n_moved=%d n_unresolved=%d T=%.2f "
			"basis=hap2_switch+rotlib_pmax units=kcal/mol excluded_from=CF.app\n",
			sr.total_kcal_mol, sr.n_flexible, sr.n_moved, sr.n_unresolved,
			flexaids::receptor_strain::temperature_K());
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK,
			"REMARK CF.strain_rep=%8.5f status=%s\n",
			Rep->receptor_strain,
			(Rep->energy_components.receptor_strain_status ==
			 statmech::ComponentStatus::Available) ? "computed" : "not_computed");
		safe_remark_cat(remark, tmpremark, &remark_len);
	}
	// Before per-residue CF blocks: those can fill the 5k REMARK cap and
	// silently drop a trailing ledger line (safe_remark_cat is fail-closed).
	if (this->Population && this->Population->FA) {
		append_tencom_lambda_ledger_remark(
			remark, &remark_len,
			this->Population->atoms, this->Population->residue,
			this->Population->FA->res_cnt);
	}

	for (int j = 0; j < this->Population->FA->num_optres; ++j)
	{
		pRes = &this->Population->residue[this->Population->FA->optres[j].rnum];
		pCF = &this->Population->FA->optres[j].cf;

		snprintf(tmpremark, MAX_REMARK, kRemOptRes, pRes->name, pRes->chn, pRes->number);
		safe_remark_cat(remark, tmpremark, &remark_len);

		snprintf(tmpremark, MAX_REMARK, kRemCFcom, pCF->com);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFsas, pCF->sas);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFwal, pCF->wal);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFpb, pCF->pb_clash);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFcon, pCF->con);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFgist, pCF->gist);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFhbond, pCF->hbond);
		safe_remark_cat(remark, tmpremark, &remark_len);
		append_gated_cf_term_remarks(remark, &remark_len, tmpremark, pCF);
		snprintf(tmpremark, MAX_REMARK, kRemResSAS, pCF->totsas);
		safe_remark_cat(remark, tmpremark, &remark_len);
	}

	snprintf(tmpremark, MAX_REMARK, "REMARK Binding Mode:%d Best CF in Binding Mode:%8.5f OPTICS Center (CF):%8.5f Binding Mode Total CF:%8.5f Binding Mode Frequency:%d\n",
		num_result, Rep_lowCF->CF, Rep_lowOPTICS->CF, this->compute_energy(), this->get_BindingMode_size());
	safe_remark_cat(remark, tmpremark, &remark_len);
	{
		double vib_corr = this->compute_vibrational_correction();
		format_vibrational_diagnostic_remark(tmpremark, MAX_REMARK, vib_corr);
		safe_remark_cat(remark, tmpremark, &remark_len);
	}
	// CF-proxy ensemble ledger for plugin / load_results. Legacy numeric field
	// names are preserved for migration, but explicit domain metadata prevents
	// consumers from promoting them to physical thermodynamic claims.
	{
		const statmech::Thermodynamics td = this->get_thermodynamics();
		double T = 300.0;
		if (this->Population && this->Population->FA && this->Population->FA->temperature > 0) {
			T = static_cast<double>(this->Population->FA->temperature);
		} else if (this->Population && this->Population->Temperature > 0) {
			T = static_cast<double>(this->Population->Temperature);
		}
		snprintf(tmpremark, MAX_REMARK, kRemThermoSchema);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemThermoClaim);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemThermoDomain);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemThermoEnsemble);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemThermoRef);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemProxyF, td.free_energy);
		safe_remark_cat(remark, tmpremark, &remark_len);
		// Deprecated compatibility key; see thermo_claim_validity above.
		snprintf(tmpremark, MAX_REMARK, kRemFreeE, td.free_energy);
		safe_remark_cat(remark, tmpremark, &remark_len);
		// Ranking objective (soft-β G̃); independent of the proxy ledger above.
		snprintf(tmpremark, MAX_REMARK, kRemSoftBeta, this->compute_energy());
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemEnthalpy, td.mean_energy);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemEntropy, td.entropy);
		strip_rendered_negzero(tmpremark);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemHeatCap, td.heat_capacity);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemTemp, T);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemBindMode, num_result);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, "REMARK pose_rank = 1\n");
		safe_remark_cat(remark, tmpremark, &remark_len);
	}
	for (int j = 0; j < this->Population->FA->npar; ++j)
	{
		snprintf(tmpremark, MAX_REMARK, kRemTorsion, this->Population->FA->opt_par[j]);
		safe_remark_cat(remark, tmpremark, &remark_len);
	}

	append_bm_rmsd_pair(remark, &remark_len, tmpremark,
		this->Population->FA, this->Population->atoms, this->Population->residue,
		this->Population->cleftgrid);
	snprintf(tmpremark, MAX_REMARK, kRemInputs, dockinp, gainp);
	safe_remark_cat(remark, tmpremark, &remark_len);
	write_pdb(this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark);
	}

	// ── Write member-CF sidecar (.mcf) for DatasetRunner Shannon G̃ ──
	// Same format as cluster.cpp: one app_evalue per line; head first, then
	// remaining finite members. Without this, FO path collapses to S̃=0, G̃=CF.
	{
		std::vector<double> mcf_vals;
		mcf_vals.reserve(this->Poses.size());
		if (Rep != this->Poses.end() && Rep->chrom != nullptr &&
		    std::isfinite(Rep->chrom->app_evalue)) {
			mcf_vals.push_back(Rep->chrom->app_evalue);
		}
		for (std::vector<Pose>::const_iterator it = this->Poses.begin();
		     it != this->Poses.end(); ++it) {
			if (it == Rep) continue;
			if (it->chrom == nullptr) continue;
			if (!std::isfinite(it->chrom->app_evalue)) continue;
			mcf_vals.push_back(it->chrom->app_evalue);
		}
		if (!mcf_vals.empty())
			(void)write_mcf_sidecar(tmp_end_strfile, mcf_vals);
	}
}


void BindingMode::output_dynamic_BindingMode(int num_result, char* end_strfile, char* tmp_end_strfile, char* dockinp, char* gainp, int minPoints)
{
	cfstr CF;
	resid* pRes = NULL;
	cfstr* pCF = NULL;

	char sufix[25];
	char remark[MAX_REMARK];
	char tmpremark[MAX_REMARK];
	int nModel = 1;
	for (std::vector<Pose>::iterator Pose = this->Poses.begin(); Pose != this->Poses.end(); ++Pose, ++nModel)
	{
		for (int k = 0; k < this->Population->GB->num_genes; ++k) this->Population->FA->opt_par[k] = Pose->chrom->genes[k].to_ic;

		// Ring pucker (LigandRingFlex Phase 2): emit each pose's furanose
		// conformation alongside its standard genes. No-op when inactive.
		if (this->Population->FA->ring_flex_active) {
			for (int s = 0; s < this->Population->FA->ring_n_sugars && s < MAX_RING_FLEX; ++s)
				this->Population->FA->ring_cur_phases[s] = Pose->chrom->ring_phases[s];
		}

		// Re-score is discarded for the REMARK CF line (emission clash
		// early-return blows up the raw penalty); report the stored chromosome
		// evalue — what the GA optimized.
		CF = ic2cf(this->Population->FA, this->Population->VC, this->Population->atoms, this->Population->residue, this->Population->cleftgrid, this->Population->GB->num_genes, this->Population->FA->opt_par);

		char* remark_for_write = remark;
		std::string unified_block;
		if (flexaidds::remarks::unified_remarks_enabled()) {
			(void)kDsvibRemarkContract;
			flexaidds::remarks::PoseRemarkBuilder b(flexaidds::remarks::Emitter::BindingMode);
			b.append_header();
			b.append_cf_totals(Pose->chrom->evalue, Pose->chrom->app_evalue);
			b.append_cf_terms(this->Population->FA, this->Population->residue);
			b.append_residue_sas(this->Population->FA);
			b.append_torsions(this->Population->FA);
			b.emit_rmsd_pair(this->Population->FA, this->Population->atoms,
			                 this->Population->residue, this->Population->cleftgrid);
			b.append_dsvib(&CF);
			b.append_emitter_line();
			b.append_inputs(dockinp, gainp);
			unified_block = b.str();
			remark_for_write = unified_block.data();
		} else {

		size_t remark_len = 0;
		remark[0] = '\0';
		safe_remark_cat(remark, kRemOptimized, &remark_len);
		snprintf(tmpremark, MAX_REMARK, "REMARK Fast OPTICS clustering algorithm used to output the lowest OPTICS ordering as Binding Mode representative\n");
		safe_remark_cat(remark, tmpremark, &remark_len);

		snprintf(tmpremark, MAX_REMARK, kRemCF, Pose->chrom->evalue);
		safe_remark_cat(remark, tmpremark, &remark_len);
		snprintf(tmpremark, MAX_REMARK, kRemCFapp, Pose->chrom->app_evalue);
		safe_remark_cat(remark, tmpremark, &remark_len);
		if (this->Population && this->Population->FA) {
			append_tencom_lambda_ledger_remark(
				remark, &remark_len,
				this->Population->atoms, this->Population->residue,
				this->Population->FA->res_cnt);
		}

		for (int j = 0; j < this->Population->FA->num_optres; ++j)
		{
			pRes = &this->Population->residue[this->Population->FA->optres[j].rnum];
			pCF = &this->Population->FA->optres[j].cf;

			snprintf(tmpremark, MAX_REMARK, kRemOptRes, pRes->name, pRes->chn, pRes->number);
			safe_remark_cat(remark, tmpremark, &remark_len);

			snprintf(tmpremark, MAX_REMARK, kRemCFcom, pCF->com);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemCFsas, pCF->sas);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemCFwal, pCF->wal);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemCFpb, pCF->pb_clash);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemCFcon, pCF->con);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemCFgist, pCF->gist);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemCFhbond, pCF->hbond);
			safe_remark_cat(remark, tmpremark, &remark_len);
			append_gated_cf_term_remarks(remark, &remark_len, tmpremark, pCF);
			snprintf(tmpremark, MAX_REMARK, kRemResSAS, pCF->totsas);
			safe_remark_cat(remark, tmpremark, &remark_len);
		}

		{
			double vib_corr = this->compute_vibrational_correction();
			format_vibrational_diagnostic_remark(tmpremark, MAX_REMARK, vib_corr);
			safe_remark_cat(remark, tmpremark, &remark_len);
		}

		// Mode-level ledger + per-pose identity (pose_rank = MODEL index)
		{
			const statmech::Thermodynamics td = this->get_thermodynamics();
			double T = 300.0;
			if (this->Population && this->Population->FA && this->Population->FA->temperature > 0) {
				T = static_cast<double>(this->Population->FA->temperature);
			} else if (this->Population && this->Population->Temperature > 0) {
				T = static_cast<double>(this->Population->Temperature);
			}
			snprintf(tmpremark, MAX_REMARK, "REMARK Binding Mode:%d Best CF in Binding Mode:%8.5f Binding Mode Frequency:%d\n",
				num_result, this->Poses.empty() ? 0.0 : this->Poses.front().CF, this->get_BindingMode_size());
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemThermoSchema);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemThermoClaim);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemThermoDomain);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemThermoEnsemble);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemThermoRef);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemProxyF, td.free_energy);
			safe_remark_cat(remark, tmpremark, &remark_len);
			// Deprecated compatibility key; see thermo_claim_validity above.
			snprintf(tmpremark, MAX_REMARK, kRemFreeE, td.free_energy);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemSoftBeta, this->compute_energy());
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemEnthalpy, td.mean_energy);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemEntropy, td.entropy);
			strip_rendered_negzero(tmpremark);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemHeatCap, td.heat_capacity);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemTemp, T);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, kRemBindMode, num_result);
			safe_remark_cat(remark, tmpremark, &remark_len);
			snprintf(tmpremark, MAX_REMARK, "REMARK pose_rank = %d\n", nModel);
			safe_remark_cat(remark, tmpremark, &remark_len);
		}

		for (int j = 0; j < this->Population->FA->npar; ++j)
		{
			snprintf(tmpremark, MAX_REMARK, kRemTorsion, this->Population->FA->opt_par[j]);
			safe_remark_cat(remark, tmpremark, &remark_len);
		}

		append_bm_rmsd_pair(remark, &remark_len, tmpremark,
			this->Population->FA, this->Population->atoms, this->Population->residue,
			this->Population->cleftgrid);
		snprintf(tmpremark, MAX_REMARK, kRemInputs, dockinp, gainp);
		safe_remark_cat(remark, tmpremark, &remark_len);
		}

		snprintf(sufix, sizeof(sufix), "_%d_MODEL_%d.pdb", minPoints, num_result);
		snprintf(tmp_end_strfile, MAX_PATH__, "%s%s", end_strfile, sufix);
		if (flexaidds::remarks::unified_remarks_enabled()) {
			if (Pose == this->Poses.begin() && Pose + 1 == this->Poses.end())
				write_MODEL_pdb(true, true, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark_for_write);
			else if (Pose == this->Poses.begin())
				write_MODEL_pdb(true, false, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark_for_write);
			else if (Pose + 1 == this->Poses.end())
				write_MODEL_pdb(false, true, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark_for_write);
			else
				write_MODEL_pdb(false, false, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark_for_write);
		} else {
		// Only the first MODEL writes this expanded header. Preserve the
		// complete pre-existing scientific buffer when adding provenance.
		std::string pose_remarks = flexaids::pose_provenance::add_to_remarks(remark);
		if (Pose == this->Poses.begin() && Pose + 1 == this->Poses.end())
		{
			write_MODEL_pdb(true, true, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, pose_remarks.data());
		}
		else if (Pose == this->Poses.begin())
		{
			write_MODEL_pdb(true, false, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, pose_remarks.data());
		}
		else if (Pose + 1 == this->Poses.end())
		{
			write_MODEL_pdb(false, true, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark);
		}
		else
		{
			write_MODEL_pdb(false, false, nModel, this->Population->FA, this->Population->atoms, this->Population->residue, tmp_end_strfile, remark);
		}
		}
	}
}


std::vector<Pose>::const_iterator BindingMode::elect_Representative(bool useOPTICSorder) const
{
	std::vector<Pose>::const_iterator Rep = this->Poses.begin();
	for (std::vector<Pose>::const_iterator it = this->Poses.begin(); it != this->Poses.end(); ++it)
	{
		if (!useOPTICSorder && (Rep->CF - it->CF) > DBL_EPSILON) Rep = it;
		if (useOPTICSorder && it->reachDist < Rep->reachDist && !isUndefinedDist(it->reachDist)) Rep = it;
	}
	return Rep;
}


inline bool const BindingMode::operator<(const BindingMode& rhs) { return (this->get_cached_energy() < rhs.get_cached_energy()); }


/*****************************************\\
				  Pose
\\*****************************************/
Pose::Pose(chromosome* chrom, int index, int iorder, float dist, uint temperature, std::vector<float> vec)
	: chrom_index(index),
	  order(iorder),
	  reachDist(dist),
	  chrom(chrom),
	  CF(chrom->app_evalue),
	  energy_components(),
	  boltzmann_weight(0.0),
	  vPose(vec),
	  model_index(0),
	  model_coords(nullptr),
	  receptor_strain(0.0)
{
	energy_components.total = total_energy();
	energy_components.cf = CF;
	energy_components.hbond = chrom->cf.hbond;
	energy_components.gist = chrom->cf.gist_desolv;
	energy_components.metal = chrom->cf.metal_coord;
	energy_components.water = chrom->cf.gist;
	energy_components.complete = false;
	// Classic FlexAID soft-β: w = exp(−E/T). Physical 1/(kB·T) collapsed ranking
	// entropy to zero on CF magnitudes. PartitionFunction + classic BindingMode F
	// use these weights. Physical ledger uses StatMechEngine (unchanged).
	// Rollback of ranking product is FA->force_cf_rank_emission, not this weight.
	if (temperature > 0) {
		this->boltzmann_weight = std::exp(
			-static_cast<double>(chrom->app_evalue) / static_cast<double>(temperature));
	} else {
		this->boltzmann_weight = 0.0;
	}
}


int chromosome_model_index(const chromosome& chrom, const FA_Global& fa, int num_genes)
{
	if (!fa.multi_model) return 0;
	if (fa.n_models < 1)
		throw std::invalid_argument("multi-model pose requires a positive model count");
	if (fa.n_models == 1) return 0;
	if (!chrom.genes || fa.model_gene_index < 0 || fa.model_gene_index >= num_genes)
		throw std::invalid_argument("multi-model pose has no valid model gene");
	const double value = chrom.genes[fa.model_gene_index].to_ic;
	if (!std::isfinite(value))
		throw std::invalid_argument("multi-model pose has a non-finite model gene");
	// Clamp before integer conversion, including for extreme finite genes.
	return static_cast<int>(std::max(0.0, std::min(
		static_cast<double>(fa.n_models - 1), std::round(value))));
}

Pose Pose::from_chromosome(chromosome* chrom, int index, int iorder, float dist,
                          uint temperature, std::vector<float> coordinates,
                          const FA_Global& fa, int num_genes)
{
	if (!chrom) throw std::invalid_argument("pose requires a chromosome");
	const int model = chromosome_model_index(*chrom, fa, num_genes);
	Pose pose(chrom, index, iorder, dist, temperature, std::move(coordinates));
	pose.model_index = model;
	// app_evalue already includes any evaluator-injected conformer strain.
	// Preserve that score; adding model_strain here would count it twice.
	return pose;
}

Pose::~Pose() {}


inline bool const Pose::operator<(const Pose& rhs)
{
	if (this->order < rhs.order) return true;
	else if (this->order > rhs.order) return false;

	if (this->reachDist < rhs.reachDist) return true;
	else if (this->reachDist > rhs.reachDist) return false;

	if (this->chrom_index < rhs.chrom_index) return true;
	else if (this->chrom_index > rhs.chrom_index) return false;

	return false;
}


/*****************************************\\
     ENCoM vibrational correction (Phase 3)
\\*****************************************/

/*****************************************\\
     CCBM: Conformer-Coupled Binding Modes
\\*****************************************/

/// Helper: compute log-sum-exp of a vector of log-weights for numerical stability.
static double ccbm_log_sum_exp(const std::vector<double>& x) {
	if (x.empty()) return -std::numeric_limits<double>::infinity();
	double mx = *std::max_element(x.begin(), x.end());
	if (mx == -std::numeric_limits<double>::infinity()) return mx;
	double s = 0.0;
	for (double v : x)
		s += std::exp(v - mx);
	return mx + std::log(s);
}

/// Compute the maximum model_index across all poses in this binding mode.
static int ccbm_max_model_index(const std::vector<Pose>& poses) {
	int mx = 0;
	for (const auto& p : poses)
		if (p.model_index > mx) mx = p.model_index;
	return mx;
}

std::vector<double> BindingMode::conformer_populations() const
{
	if (Poses.empty()) return {};

	const double beta = 1.0 / (statmech::kB_kcal * static_cast<double>(Population->Temperature));
	const int n_models = ccbm_max_model_index(Poses) + 1;

	// Compute log-weights per model: ln w(r) = ln Σ_i exp(-β E_total(r,i))
	std::vector<std::vector<double>> model_log_weights(n_models);
	for (const auto& pose : Poses) {
		int r = pose.model_index;
		if (r >= 0 && r < n_models)
			model_log_weights[r].push_back(-beta * pose.total_energy());
	}

	// log Z_r = log-sum-exp of all pose weights for model r
	std::vector<double> log_Z_r(n_models, -std::numeric_limits<double>::infinity());
	for (int r = 0; r < n_models; ++r) {
		if (!model_log_weights[r].empty())
			log_Z_r[r] = ccbm_log_sum_exp(model_log_weights[r]);
	}

	// log Z_total = log-sum-exp over all models
	double log_Z_total = ccbm_log_sum_exp(log_Z_r);

	// p(r) = exp(log_Z_r - log_Z_total)
	std::vector<double> populations(n_models, 0.0);
	for (int r = 0; r < n_models; ++r) {
		if (log_Z_r[r] > -std::numeric_limits<double>::infinity())
			populations[r] = std::exp(log_Z_r[r] - log_Z_total);
	}

	return populations;
}


double BindingMode::receptor_conformational_entropy() const
{
	auto pops = conformer_populations();
	if (pops.empty()) return 0.0;

	// S_receptor = -kB Σ_r p(r) ln p(r)
	double S = 0.0;
	for (double p : pops) {
		if (p > 0.0)
			S -= p * std::log(p);
	}
	return statmech::kB_kcal * S;
}


/// Helper: in-place heavy-atom RMSD over the first coord_len elements
/// (multiple of 3) of flat [x0,y0,z0,...] pose coordinate vectors.
static double ccbm_inplace_rmsd(const std::vector<float>& a,
                                const std::vector<float>& b,
                                std::size_t coord_len) {
	double sum_sq = 0.0;
	for (std::size_t k = 0; k < coord_len; ++k) {
		const double d = static_cast<double>(a[k]) - static_cast<double>(b[k]);
		sum_sq += d * d;
	}
	const double n_atoms = static_cast<double>(coord_len / 3);
	return std::sqrt(sum_sq / n_atoms);
}

/// Shared helper for CCBM mutual information and entropy decomposition.
///
/// Determines ligand state clusters across poses in three ordered modes:
///  1. Geometry mode: if all poses have equal-length vPose matching either pure
///     3D coordinates (L = 3*N, N >= 1) or multi-model FastOPTICS descriptors
///     (L = 3*N + 1, N >= 1, trailing element is scaled model_index), and every
///     element of the coordinate-only slice [0, 3*N) is finite, run
///     deterministic greedy leader clustering by in-place heavy-atom RMSD
///     (cutoff = 1.0 A) on [0, 3*N), independent of model_index.
///  2. Shared-chromosome mode: else if any chrom_index appears across >= 2
///     distinct model_index values, use chrom_index as ligand state ID.
///  3. Fail-closed mode: else (empty/inconsistent/non-finite vPose and all-unique
///     chrom_index values — no ligand-state correspondence across conformers),
///     return I_mutual = 0.0, microstate S_total, conformer marginal S_receptor,
///     and S_ligand = max(0.0, S_total - S_receptor).
static BindingMode::EntropyDecomposition compute_ccbm_entropy_components(
	const std::vector<Pose>& poses, double temperature)
{
	BindingMode::EntropyDecomposition ed{};
	if (poses.empty() || temperature <= 0.0) return ed;

	const double beta = 1.0 / (statmech::kB_kcal * temperature);
	const std::size_t n_poses = poses.size();

	// 1. Compute Boltzmann probabilities p_i over poses using total_energy()
	std::vector<double> log_w(n_poses);
	for (std::size_t i = 0; i < n_poses; ++i)
		log_w[i] = -beta * poses[i].total_energy();

	const double log_Z = ccbm_log_sum_exp(log_w);
	std::vector<double> p_i(n_poses);
	for (std::size_t i = 0; i < n_poses; ++i)
		p_i[i] = std::exp(log_w[i] - log_Z);

	auto shannon_entropy = [](const auto& dist) -> double {
		double H = 0.0;
		for (const auto& [_, p] : dist) {
			if (p > 0.0)
				H -= p * std::log(p);
		}
		return statmech::kB_kcal * H;
	};

	// 2. Determine ligand cluster ID lig_id[i]
	// Accept pure coordinates (3*N) and multi-model FastOPTICS joint-space
	// descriptors (3*N + 1) where the trailing scalar encodes model_index.
	const std::size_t ref_len = poses[0].vPose.size();
	std::size_t coord_len = 0;
	if (ref_len >= 3 && ref_len % 3 == 0) {
		coord_len = ref_len;
	} else if (ref_len >= 4 && ref_len % 3 == 1) {
		coord_len = ref_len - 1;
	}
	bool use_geometry_clustering = (coord_len >= 3);
	if (use_geometry_clustering) {
		for (std::size_t i = 0; i < n_poses; ++i) {
			if (poses[i].vPose.size() != ref_len) {
				use_geometry_clustering = false;
				break;
			}
			for (std::size_t k = 0; k < coord_len; ++k) {
				if (!std::isfinite(poses[i].vPose[k])) {
					use_geometry_clustering = false;
					break;
				}
			}
			if (!use_geometry_clustering) break;
		}
	}

	std::vector<int> lig_id;
	bool clustered = false;

	if (use_geometry_clustering) {
		constexpr double rmsd_cutoff = static_cast<double>(1.0f);
		lig_id.resize(n_poses);
		std::vector<std::size_t> leaders;
		for (std::size_t i = 0; i < n_poses; ++i) {
			int assigned = -1;
			for (std::size_t c = 0; c < leaders.size(); ++c) {
				if (ccbm_inplace_rmsd(poses[i].vPose, poses[leaders[c]].vPose, coord_len) <= rmsd_cutoff) {
					assigned = static_cast<int>(c);
					break;
				}
			}
			if (assigned < 0) {
				assigned = static_cast<int>(leaders.size());
				leaders.push_back(i);
			}
			lig_id[i] = assigned;
		}
		clustered = true;
	} else {
		bool has_shared_chrom_across_models = false;
		std::map<int, int> first_model_for_chrom;
		for (const auto& p : poses) {
			auto [it, inserted] = first_model_for_chrom.emplace(p.chrom_index, p.model_index);
			if (!inserted && it->second != p.model_index) {
				has_shared_chrom_across_models = true;
				break;
			}
		}
		if (has_shared_chrom_across_models) {
			lig_id.resize(n_poses);
			for (std::size_t i = 0; i < n_poses; ++i)
				lig_id[i] = poses[i].chrom_index;
			clustered = true;
		}
	}

	// 3. Compute joint and marginal Shannon entropies and mutual information
	if (clustered) {
		std::map<std::pair<int, int>, double> p_joint_2d;
		std::map<int, double> p_receptor;
		std::map<int, double> p_ligand;
		for (std::size_t i = 0; i < n_poses; ++i) {
			const int r = poses[i].model_index;
			const int l = lig_id[i];
			p_joint_2d[{r, l}] += p_i[i];
			p_receptor[r] += p_i[i];
			p_ligand[l] += p_i[i];
		}

		ed.S_total    = shannon_entropy(p_joint_2d);
		ed.S_receptor = shannon_entropy(p_receptor);
		ed.S_ligand   = shannon_entropy(p_ligand);
		ed.I_mutual   = std::max(0.0, ed.S_ligand + ed.S_receptor - ed.S_total);
	} else {
		// Fail closed: no ligand-state correspondence across conformers
		double H_total = 0.0;
		std::map<int, double> p_receptor;
		for (std::size_t i = 0; i < n_poses; ++i) {
			if (p_i[i] > 0.0)
				H_total -= p_i[i] * std::log(p_i[i]);
			p_receptor[poses[i].model_index] += p_i[i];
		}
		ed.S_total    = statmech::kB_kcal * H_total;
		ed.S_receptor = shannon_entropy(p_receptor);
		ed.S_ligand   = std::max(0.0, ed.S_total - ed.S_receptor);
		ed.I_mutual   = 0.0;
	}

	return ed;
}


double BindingMode::ligand_receptor_mutual_information() const
{
	if (!Population) return 0.0;
	return compute_ccbm_entropy_components(Poses, static_cast<double>(Population->Temperature)).I_mutual;
}


BindingMode::EntropyDecomposition BindingMode::decompose_entropy() const
{
	EntropyDecomposition ed = Population
		? compute_ccbm_entropy_components(Poses, static_cast<double>(Population->Temperature))
		: EntropyDecomposition{};

	// Vibrational correction from ENCoM modes (if available)
	ed.S_vibrational = 0.0;
	if (Population && Population->FA && Population->FA->normal_modes) {
		double T = static_cast<double>(Population->Temperature);
		double vib_corr = compute_vibrational_correction();
		if (T > 0.0 && std::abs(vib_corr) > 1e-12)
			ed.S_vibrational = -vib_corr / T;  // correction = -T*S_vib, so S_vib = -correction/T
	}

	return ed;
}


double BindingMode::compute_vibrational_correction() const
{
	static std::once_flag vib_failclosed_logged;
	std::call_once(vib_failclosed_logged, [] {
		std::fprintf(stderr,
			"[TENCOM] BindingMode vib correction disabled (fail_closed: no eigenvalue channel; atom::eigen is eigenvectors)\n");
	});

	// ── Entropy-ablation hook: FLEXAIDDS_NO_TENCOM ───────────────────────────
	// Zeroes the tENCoM/ENCoM vibrational free-energy correction (-T·S_vib).
	// NOTE: this correction is derived from the *receptor* elastic-network
	// normal modes (atoms[0].eigen) and is cached pose-independently, so it is
	// an identical additive constant across every binding mode of a given
	// receptor — it cannot change intra-receptor pose ranking and is therefore a
	// structural NULL on RMSD success by construction. This arm exists to
	// confirm that null empirically (it can only shift the reported predicted_dG
	// column, not which pose is emitted).
	static const bool no_tencom = flexaids::env_bool("FLEXAIDDS_NO_TENCOM");
	if (no_tencom) return 0.0;

	if (!this->Population->FA->normal_modes) return 0.0;

	// Return cached value if still valid
	if (this->vib_cache_valid_) return this->vib_correction_cache_;

	// ── Fail closed: no valid eigenvalue channel exists ──────────────────────
	// This path previously read atoms[0].eigen[m][0] as if it were the m-th
	// eigenvalue. It is not. `atom::eigen` (flexaid.h) stores normal-mode
	// eigenVECTORS: assign_eigen.cpp allocates eigen[m] as three floats holding
	// the x/y/z displacement components, and it only ever populates real atoms
	// (its residue loop starts at index 1). Atom index 0 is a sentinel whose
	// eigen pointer is explicitly NULL (read_pdb.cpp:38), so the old guard made
	// this function return 0.0 for every production run; the nonzero branch was
	// reachable only from a fabricated test layout that allocated one float on
	// atom 0. Reinterpreting an eigenvector x-component as an eigenvalue would
	// invent a vibrational entropy the model never computed.
	//
	// Until a real eigenvalue channel is wired into *ranking*, this
	// correction is unavailable and must be zero. The real tENCoM λ spectrum
	// is written to the thermodynamic REMARK/ledger only, behind
	// FLEXAIDDS_LEDGER_TENCOM_LAMBDA (default OFF), tagged inert_on_election.
	// Do not feed that ledger into this function — ranking must stay 0.0 here.
	this->vib_correction_cache_ = 0.0;
	this->vib_cache_valid_ = true;
	return 0.0;
}

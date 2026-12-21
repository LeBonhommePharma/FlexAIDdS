// FLEXAID HEADER FILE

#ifndef FLEXAID_H
#define FLEXAID_H

#ifdef _WIN32

#ifndef _CRT_SECURE_NO_WARNINGS
#define _CRT_SECURE_NO_WARNINGS
#endif

// MSVC does not support __restrict__ (GCC/Clang extension); map to __restrict
#ifndef __restrict__
#define __restrict__ __restrict
#endif

#endif

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <math.h>
#include <time.h>
#include <vector>
// #include <string>
#include <sstream>
#include <iostream>
#include <iterator>
#include <algorithm>
#include <utility>
#include "ThermodynamicEngine.h"
#include <map>
#include <cstdint>
#include <climits>

#include "flexaid_exception.h"

//const int endian_t = 1;
//#define IS_BIG_ENDIAN() ( ( *(char *) &endian_t ) == 0 ) // cross-platform development

#define MAX_ENERGY_POINTS 5000      // probability function distribution
#define MAX_CONTRIBUTIONS 10
#define MAX_FLAG__ 3
#define MAX_SHORTEST_PATH 25        // max number of atom to reach any atom of the same molecule
#define MAX_PATH__ 255              // max size of path length
#define MAX_REMARK 5000             // max size of comment length

// Safe remark buffer append: prevents buffer overflow in remark accumulation.
// Usage: safe_remark_cat(remark, tmpremark, &remark_len);
static inline void safe_remark_cat(char* remark, const char* src, size_t* cur_len) {
    size_t src_len = strlen(src);
    size_t avail = (MAX_REMARK - 1) > *cur_len ? (MAX_REMARK - 1) - *cur_len : 0;
    if (src_len > 0 && src_len <= avail) {
        memcpy(remark + *cur_len, src, src_len + 1);
        *cur_len += src_len;
    }
}
#define MAX_NUM_RES 250             // max number of residues allowed 
#define MAX_NUM_MODES 5             // max number of normal modes
#define MAX_NUM_ATM 10000           // max number of atoms allowed 
#define MAX_ATM_HET 200             // max number of atoms in het groups allowed
#define MAX_RING_FLEX 16            // max non-aromatic/sugar rings per ligand (LigandRingFlex Phase 2)
//#define MAX_FLEX_BONDS 20           // max number of flexible bonds for het groups
#define MAX_ATOM_NUMBER 100000      // Max PDB atom number for contacts/num_atm arrays
// FA_Global::contacts layout — see the epoch helpers further down in this file:
//   [0 .. MAX_ATOM_NUMBER-1] : per-atom "already visited this eval" stamps
//   [CONTACTS_EPOCH_SLOT]    : the epoch counter that stamps them
// EVERY allocator of a contacts buffer must allocate CONTACTS_BUFFER_SIZE ints,
// zero-initialized (epoch 0 == "this buffer has never been stamped").
#define CONTACTS_EPOCH_SLOT  MAX_ATOM_NUMBER
#define CONTACTS_BUFFER_SIZE (MAX_ATOM_NUMBER + 1)
#define MAX_GRID_POINTS 1000        // Total number of points to anchor ligand
#define MAX_NORMAL_GRID 5000        // max number of grid points in normal grid
#define MAX_SPHERE_POINTS 610       // Total number of points in atom surface sphere 
#define MAX_OPT_RES 1               // max number of residues to be optimized 
#define POLYHEDRON_PENALTY 1e6f     // skipped individuals WAL term penaly
#define CLASH_THRESHOLD 1e4         // individuals that do not pass the clash filter of Vcontacts
#define MBNDS 4                     // max number of cov bonds an atom can have 
#define MAX_BONDED 20               // max number of bonded atom list
#define MAX_PAR 100                 // max number of parameters for simplex optimization, not used at the moment

// ── FLEXAIDDS_CONTACTS_EPOCH: epoch / stamp-buffer pairing invariant ─────────
//
// FA_Global::contacts holds a per-atom "already visited this eval" flag.  In the
// default (legacy) path vcfunction() memsets the whole array every evaluation.
// Under FLEXAIDDS_CONTACTS_EPOCH that O(MAX_ATOM_NUMBER) memset is replaced by
// an O(1) epoch bump: a slot stamped with the *current* epoch means "visited",
// any other value means "unset".
//
// INVARIANT (mirrors LIB/Vcontacts.cpp:1816 box_stamp/box_epoch):
//   1. the epoch counter and the buffer it stamps share a lifetime;
//   2. the counter is strictly monotonic with respect to its OWN buffer;
//   3. any reset of the counter is accompanied by zeroing that buffer.
//
// The counter therefore lives INSIDE the buffer (slot CONTACTS_EPOCH_SLOT) and
// NOT in FA_Global.  This is load-bearing, not stylistic:
//
//   FA_Global is shallow-copied per worker thread, and that copy is REFRESHED
//   at every generation boundary (LIB/gaboom.cpp `tl_fa[t] = *FA;`) while the
//   stamp buffer it is re-pointed at (ParEvalWS::tl_contacts) is allocated ONCE
//   and stays resident across generations.  A counter stored in FA_Global was
//   rewound by that refresh while the buffer still held the previous
//   generation's high-water stamps, so stale stamps aliased live epoch values,
//   contacts were silently treated as already-visited and skipped, and CF came
//   out wrong with no error and no diagnostic.
//
//   Keeping the counter in the buffer makes that entire class of bug
//   unrepresentable: a struct copy carries the pointer, so the counter can
//   never be separated from the stamps it guards, and zeroing the buffer
//   necessarily zeroes the counter.
//
// Regression coverage: tests/test_contacts_epoch.cpp.

// Begin a new evaluation on `contacts`; returns the epoch to stamp with.
inline int contacts_epoch_begin(int* contacts)
{
	int& epoch = contacts[CONTACTS_EPOCH_SLOT];
	// Wraparound guard.  An int epoch could in principle repeat a stale stamp
	// after ~2^31 evals (never reached in one restart, but this keeps
	// arbitrarily long campaigns correct).  Per invariant 3 the rewind zeroes
	// the stamps as well, so no stale stamp can survive it.
	if(epoch >= INT_MAX - 1){
		memset(contacts, 0, CONTACTS_BUFFER_SIZE*sizeof(int));
		epoch = 0;
	}
	return ++epoch;
}

// Epoch currently stamping `contacts` (0 == never stamped).
inline int contacts_epoch_current(const int* contacts)
{
	return contacts[CONTACTS_EPOCH_SLOT];
}
#define MAX_ROTLIBSIZE 500
#define MAXFLXSC 100
#define MAX_CLOSE_DIST 10
#define RMSD_THRESHOLD 2.0

// Stiff wall potential (original FlexAID clash penalty = 1e6).
// constexpr = type-safe, no preprocessor expansion into parameter lists.
constexpr float KWALL = 1.0e6f;
#define KANGLE   1.0e2
#define KDIST    1.0e3
#define DEE_WALL_THRESHOLD 50.0

#define PI 3.141592
#define E  2.718281
#define Rw 1.4f

#define NEW(p,type)     if ((p=(type *) malloc (sizeof(type))) == NULL) { \
		throw FlexAIDException("Out of Memory allocating " #type);	\
	}

#define FREE(p)         if (p) { free ((char *) p); p = NULL; }


#define ADD( head, p )  if ( head )  {		\
		p->next = head;			\
		p->prev = head->prev;		\
		head->prev = p;			\
		p->prev->next = p;		\
	}					\
	else {					\
		head = p;			\
		head->next = head->prev = p;	\
	}

/*
  #define DELETE( head, p ) if ( head )  { \
  if ( head == head->next ) \
  head = NULL;  \
  else if ( p == head ) \
  head = head->next; \
  s                                p->next->prev = p->prev;  \
  p->prev->next = p->next;  \
  FREE( p ); \
  }
*/

typedef unsigned int uint;

struct cf_str{  // Complementarity Function value structure
	double com;    // complementarity value
	double con;    // constraint value
	double wal;    // wall term
	double sas;    // solvent accessibility surface
	double elec;   // electrostatic (Coulomb) energy
	double gist;   // GIST water displacement score
	double hbond;  // angular-dependent hydrogen bond energy
	double gist_desolv; // GIST grid-based desolvation energy
	double metal_coord; // metal ion coordination energy (Morse potential)
	double h_rep;  // tENCoM vibrational-mode Shannon entropy H(ω) (nats; diagnostic + CF when tencom_weight > 0)
	double entropy;// Shannon contact-type distribution penalty (kcal/mol; vct_entropy_weight * H_bits)

	// ── thermodynamic ligand vibrational entropy of binding (FLEXAIDDS_DSVIB) ──
	// DISTINCT FROM h_rep ABOVE IN EVERY RESPECT THAT MATTERS. h_rep is the
	// dimensionless 32-bin Shannon entropy of the log-frequency spectrum of a
	// CARTESIAN ligand ANM, and it needs a fitted tencom_weight to enter a CF at
	// all. These are the classical-harmonic S_vib of the ligand's own TORSIONAL
	// (dihedral) DOFs, in kcal mol^-1 K^-1, and minus_T_dsvib enters the CF with
	// weight 1 BY CONSTRUCTION -- it is already a free energy in kcal/mol.
	//
	// dsvib_s_field is the complex term in the rigid-receptor limit: the ligand's
	// torsional spectrum in the static field of the receptor heavy atoms. With
	// autoflex_max = 0 no receptor internal coordinate is a search variable, so
	// the receptor DOFs are frozen in both states, contribute no mode to either
	// spectrum, and S_vib(complex) - S_vib(apo) reduces exactly to this. The apo
	// term is therefore not a separate number here and is emitted as 0 with its
	// reason recorded, NOT silently omitted.
	//
	// UNITS ARE kcal mol^-1 K^-1 for the entropies and kcal mol^-1 for the -T dS
	// product. NOT nats: the engine's Shannon quantities (h_rep, cf.entropy's
	// H_bits) are information measures in nats/bits and do not mix with these.
	double dsvib_s_field;  // S_vib(ligand torsional | rigid receptor field), kcal/mol/K
	double dsvib_s_free;   // S_vib(ligand torsional | vacuum),               kcal/mol/K
	double dsvib_ds;       // dS_vib = s_field - s_free,                      kcal/mol/K
	double minus_T_dsvib;  // -T * dS_vib,                                    kcal/mol
	int    dsvib_ndof;     // M dihedral DOFs the spectra were built over (identical in both states)
	// The engine's OWN flexible-bond count, FA->nflexbonds, carried alongside
	// dsvib_ndof so the two can be compared from the emitted pose file rather
	// than trusted. They are equal BY CONSTRUCTION since the DOF set is built
	// from the engine's flexbond gene range (ic2cf.cpp), not re-perceived; this
	// field is the assertion that says so in the output. A difference means the
	// construction broke and status is set to 7.
	int    dsvib_nflex;
	// 0 = gate off (never computed)      1 = ok
	// 2 = rigid ligand with zero torsional DOFs (empty sum)
	// 3 = mode-count mismatch between the two states (cancellation precondition violated)
	// 4 = a model did not build            5 = no run temperature available
	// 6 = the engine's flexbond gene range is not readable as rotatable bonds
	//     (a gene with typ!=2 or bnd<0, or an endpoint outside the ligand span)
	// 7 = assembled M != FA->nflexbonds -- the by-construction equality broke
	int    dsvib_status;
	double pb_clash;// PoseBust-basis physical-realism clash penalty (uncapped, severity-scaled; pb_clash_weight * Σ overlap^p). 0 unless FLEXAIDDS_PB_CLASH_WEIGHT set.
	double totsas; // overall sas of molecule
	int   rclash; // flag that shows whether the residue is making steric clashes

	// Legacy shim (old cffunction wrote to this)
	double nor;  // normalization / overlap term (kept for source compatibility)
};
typedef struct cf_str cfstr;

struct grid_point_struct{ //fixed points in space internal coordinates
	int   index;   // index needed to sort in order of distance
	int   number;  // grid point C atom number
	float coor[3]; // coordinates of one intersection of the grid
	float dis;     // distance to PCG + (1,0,0)
	float ang;     // angle to PCG
	float dih;     // dihedral angle to PCG
};
typedef struct grid_point_struct gridpoint;

struct OptRes_struct{
	int     rnum;      // internal residue number
	int     type;      // type 0: protein - 1: ligand
	int     tot;       // number of atoms in res
	cfstr   cf;        // cf value
};
typedef struct OptRes_struct OptRes;

struct energy_values {
	float x;
	float y;
	struct energy_values* next_value;
};

struct energy_matrix {
	int type1;
	int type2;
	int weight;        // weights surface in contact vs. probability functions
	struct energy_values* energy_values;
	/* A2 perf: pre-flattened piecewise-linear curve (weight==0 only).
	   flat_x[0..flat_n-1]: x breakpoints sorted ascending.
	   flat_y[0..flat_n-1]: y values at each breakpoint.
	   flat_slope[0..flat_n-2]: precomputed (y[i+1]-y[i])/(x[i+1]-x[i]).
	   flat_x, flat_y, flat_slope share one contiguous malloc (flat_x base).
	   NULL when weight==1 (single-scalar; energy_values->y used directly). */
	int    flat_n;
	float* flat_x;
	float* flat_y;
	float* flat_slope;
};

struct constraint_str{
	int  rnum1;
	int  rnum2;
	char rnam1[5];
	char rnam2[5];
	char chn1;
	char chn2;
	int  anum1;
	int  anum2;
	int  inum1;
	int  inum2;
    
	float max_ang;    // threshold critical angle value
	float max_dist;   // threshold critical distance value

	int  id;          // constraint id
	int  type;        // type of constraint 0: interaction - 1:covalent bond
	float bond_len;   // minimal distance between 2 atoms before WAL term is calculated

	float interaction_factor;
	int   force_interaction;
};
typedef struct constraint_str constraint;

struct optmap_struct{  // optimization residues structure
	int typ; // type of atom to be optimized
	int atm; // number of atom to be optimized
	int bnd; // which flexible bond needs to be optimized
};
typedef struct optmap_struct optmap;

struct atom_struct{  // atom structure
	float  coor[3];     // processing coordinates
	float* coor_ref;    // reference coordinates
	float  coor_ori[3]; // original coordinates

	int    number;  // atom number according to PDB file
	float  radius;  // atomic radius
	double pb_vdw_radius; // cached PoseBusters vdW radius (posebusters_vdw_radius(element, radius));
	                      // precomputed once in update_optres() so the pb_clash hot loop in
	                      // Vcontacts.cpp reads it instead of the per-atom element string-compare.
	int    type;    // atom type
	int    bond[7]; // atom number (not according to PDB) of covalently bonded atoms, bond[0] gives the total
	int    ofres;   // residue number to which an atom belongs.
	char   recs;    // flag which labels an atom as flexible or rigid
	float  dis;     // distance from rec[0] atom
	float  ang;     // angle between atom, rec[0] and rec[1]
	float  dih;     // dihedral between atom, rec[0], rec[1] and rec[2]
	float  shift;   // gives the angle shift from that of rec[3]'s atom
	float  acs;     // accessible contact surface
	float  charge;  // partial atomic charge (e.g. RESP from MOL2)
	int    ncons;   // number of constraint for atoms
	int    isbb;    // atom is a backbone atom
	int    graph;   // id of graph atom belongs to (ligands only)
	uint8_t type256; // 256-class atom type (atom_typing_256.h encoding)

	optmap* par;    // if this atom defines a variable (translational/rotational or dihedrals)
	constraint** cons; // points to constraint , if NULL no constraint to atom
	OptRes* optres;  // pointer to optimised residue list
	float** eigen;   // eigen vectors

	int    rec[4];  // atom number to be used when reconstructing the atom coordinates from internal coordinates
	char   name[5]; // atom name
	char   element[3]; // element name

	// ── PTM / RESP charge support ──
	float  resp_charge;   // RESP partial charge (0.0 = not assigned; uses type-based scoring)
	int    has_resp;       // flag: 1 if resp_charge was explicitly set, 0 otherwise
	int    is_ptm;         // flag: 1 if this atom was added by PTM attachment
	int    ptm_parent;     // atom number of the attachment point (valid when is_ptm=1)

	// ── Virtual-H donor geometry (recipe for directional H-bond angle term) ──
	// Set once per complex in top.cpp after type256 population. Reconstruction
	// reads live neighbor coords at scoring time, so the vH tracks GA moves of
	// flexible donors (side chains, ligand) without desync. See DonorGeom enum
	// and build_virtual_H() in hbond_potential.h.
	uint8_t vH_kind;      // DonorGeom: 0=VHG_NONE (no recipe / explicit H present)
	uint8_t vH_n;         // number of virtual H this donor carries (1 or 2)
	int     vH_nbr[2];    // heavy-neighbor atom indices for reconstruction (-1=unused)
};
typedef struct atom_struct atom;

struct residue_struct{   // residue structure
	char  name[4];  // residue name
	char  chn;      // chain name
	char  ins;      // insertion
	int   number;   // residue number according to PDB
	int*  fatm;     // number of first atom for a given rotamer of given residue
	int*  latm;     // number of last atom for a given rotamer of given residue
	int** bonded;   // bonded list of atoms (i x j matrix)
	char*** shortpath;  // shortest path of atoms (i x j matrix)
	int*** shortflex; // list of flexible bonds between 2 atoms following the shortest path
	int   type;     // labels residues as protein or ligand residues
	int   fdih;     // number of flexible bonds
	int*  bond;     // atoms whose rec[3] defines each flexible bond
	int*  gpa;      // global positioning atoms
	int   ter;      // if residue is a terminating residue
	int   trot;     // total number of rotamers
	int   rot;      // specific rotamer number, 0 is PDB
};
typedef struct residue_struct resid;

struct flexible_sc_struct{ // flexible side chain structure
	char  name[4];  // residue name
	char  chn;      // chain name
	int   num;      // residue PDB number
	int   inum;     // internal residue number
	float prob;     // prob of changing conformation

	int   cflag;    // used to skip side-chains when all neighbours are rigid
	int*  close;    // list of internal residue numbers that will need to be tested for clash
	int   nclose;   // number of element in list
};
typedef struct flexible_sc_struct flxsc;

/*
  class DEELig_Node {
  public:
  void DEELig_Node(void);
  private:
  struct deelig_node_struct* parent;
  std::map<int, struct deelig_node_struct*> childs;
  };
*/

struct deelig_node_struct{
	struct deelig_node_struct* parent;
	std::map<int, struct deelig_node_struct*> childs;
};
//typedef struct deelig_node_struct deelig_node;

struct RotLib_struct{ // Rotamer library entry records
	char  res[4];  // residue name
	int   nid;     // numeric id of rotamer
	char  name[9]; // rotamer name
	int   tot;     // total number of residue of that type
	int   obs;     // number of observations
	float pro;     // rotamer probability
	int   nchi;    // number of dihedral angles
	float chi[4];  // values of dihedral angles
	int   numrng;  // number of ranges
	float lowr[4][2]; // low-bound values in range
	float hghr[4][2]; // high-bound values in range
	float gaus[4][2]; // positive~negative 1/2Width 1/2Height for Gaussian-Poisson rotamer dist
};
typedef struct RotLib_struct rot;


typedef struct sphere_struct sphere;
struct sphere_struct {
	float radius;
	float center[3];
	sphere* prev;
};


typedef struct FlexDEE_Node_struct sFlexDEE_Node;
typedef sFlexDEE_Node* psFlexDEE_Node;

struct FlexDEE_Node_struct {
	int* rotlist;
  
	psFlexDEE_Node first;
	psFlexDEE_Node last;

	psFlexDEE_Node next;
	psFlexDEE_Node prev;
};


// Forward declaration for the ring-pucker side-channel (LigandRingFlex Phase 2).
// Stored by pointer in FA_Global to avoid a circular include (LigandRingFlex.h
// pulls in flexaid.h) and to keep FA_Global trivially memset-zeroable.
namespace ligand_ring_flex { struct RingFlexGenes; }

struct FA_Global_struct{
	optmap* map_par;                 // array of structure of mapping of optimization parameters

	int map_par_flexbond_first_index; // index in array of first flexbond map par
	optmap* map_par_flexbond_first;  // first map representing the flexible bonds
	optmap* map_par_flexbond_last;   // last map representing the flexible bonds

	int map_par_sidechain_first_index; // index in array of first flexbond map par
	optmap* map_par_sidechain_first; // first map representing the side-chain rotamers
	optmap* map_par_sidechain_last;  // last map representing the side-chain rotamers

 	double*  opt_par;                // optimization parameters  
	struct deelig_node_struct* deelig_root_node;   // termination criteria for ligand flexible
	int   deelig_flex;

	int    npar;                         // number of parameters
	int*  num_atm;                       // PDB num --> internal num mapping
	float* contributions;                // contributions of interactions from the complexe
	
	//atom  ori_ligatm[100];               // array to carry original atomic coordinates of ligand
	//int   num_ligatm;                    // number of atoms in original ligand
    
	//atom  atoms[MAX_NUM_ATM];            // array of atom structure
	int   atm_cnt;                       // total number of atoms including all rotamers
	int   atm_cnt_real;                  // total number of atoms real
	int   nflexbonds;                    // number of ligand flexible bonds
	
	int   normalize_area;                // normalize contact areas as a function of total surface area
	int   useacs;                        // normalize interactions by accessible contact surface
	float acsweight;                     // weighting factor
	
	int   is_protein;                    // PDBNAM is a protein molecule
	resid* resligand;                    // pointer to the ligand
	//int   is_nucleicacid;              // PDBNAM is a DNA/RNA molecule

	float ori[3];                        // coordinates of center of geometry of protein (PCG)
	float maxdst;                        // max distance from a protein atom to PCG 
	float cluster_rmsd;                  // rmsd between poses when clustering
	char  clustering_algorithm[3];
	bool  use_super_cluster;             // use SUPER_CLUSTER_ONLY mode for faster clustering
	bool  use_tqcm;                      // TurboQuant compressed contact matrix scoring
	bool  use_tqens;                     // TurboQuant ensemble compression for partition function
	bool  use_tqnn;                      // TurboQuant compressed NN for FastOPTICS
	uint temperature;					 // temperature parameter
	double beta;						 // Metropolis ß parament == 1/T *may be worth trying 1/kT*
	// When true: restore pre-classic-entropy emission (P3b cd9004d) — rank-0 = lowest CF.
	// When false (default) and temperature > 0: classic FlexAID ACF / BindingMode F ranking.
	// Revert product path: set force_cf_rank_emission = true (JSON or FLEXAIDDS_FORCE_CF_RANK_EMISSION=1).
	bool  force_cf_rank_emission;
	double dsf_Tm_K;                     // DSF/TSA melting temperature (K); 0.0 = not provided
	double dsf_delta_Hm;                 // enthalpy at Tm from ITC/DSF (kcal/mol); 0.0 = not provided
	float permeability;                  // allow permeability or not between atoms
	float rotamer_permeability;          // rotamer acceptance vdw permeability
	float soft_wall_cutoff;              // overlap soft-core radius (Å); 0.0 = legacy hard r^-12 wall
	float intermolecular_clash_ratio;    // hard d/(r_i+r_j) exclusion; 0.0 disables
	int   intramolecular;                // consider intramolecular forces (ligand only)
	float solventterm;                   // solvent penalty term
	double sas_weight;                   // SAS desolvation penalty multiplier (default 1.0)
	double pb_clash_weight;              // PoseBust physical-realism clash penalty weight (0.0=off,default). Severity-scaled + UNCAPPED so it can overcome unbounded CF.com overpacking, unlike WAL_CONTACT_CAP-bounded wall. FLEXAIDDS_PB_CLASH_WEIGHT.
	double pb_clash_exponent;            // overlap penalty exponent p (default 3.0; steep tail, smooth onset). FLEXAIDDS_PB_CLASH_EXP.
	double pb_clash_ratio;               // PoseBusters clash cutoff as fraction of summed element vdW radii (default 0.75 = PoseBusters intermolecular default). FLEXAIDDS_PB_CLASH_RATIO.
	double pb_pocket_weight;             // PoseBust pocket-presence penalty weight (0.0=off,default). Soft quadratic ramp on the ligand centroid's distance to the nearest receptor heavy atom, penalizing "the ligand left the pocket" false minima (1SG0 elected a pose 29.64 A from the true site). FLEXAIDDS_PB_POCKET_WEIGHT.
	double pb_pocket_radius;             // Pocket-presence free radius in A (default 6.0). No penalty while the centroid is within this distance of the receptor; beyond it the penalty grows as weight*(d-radius)^2. FLEXAIDDS_PB_POCKET_RADIUS.
	float intrafraction;                 // intramolecular fraction interaction

	int   use_elec;                      // enable Coulomb electrostatic scoring
	float dielectric;                    // distance-dependent dielectric constant (default 4.0)

	// Wave 3.4 memetic local refine (default 0). Only set when BOTH
	// FLEXAIDDS_MEMETIC=1 and FLEXAIDDS_WALL_PILOT_PASS=1 (after W2 wall oracle PASS).
	// Consumers must check use_memetic before any post-GA local CF minimization.
	int   use_memetic;
	// Set by gaboom after GA when use_memetic==1 (0 if never armed). Proves the
	// real enable flag was read on the GA path (not warn-only theater).
	int   memetic_armed_at_gen;

	// P9: VCT distance-weighted contacts. Each contact's matrix complementarity
	// score is multiplied by exp(-r/r0) before accumulation, so distal contacts
	// (e.g. a halogen arm at ~12 Å) contribute far less than proximal ones (~3.5
	// Å), breaking the VCT degeneracy that lets off-native poses tie the crystal.
	// r0 in Å; <= 0 disables the weighting (legacy equal-weight behaviour).
	double vct_dist_weight_r0;           // distance-decay length scale (default 7.0)
	int    vct_normalize_contacts;       // 1 = divide CF.com by contact count (intensive score); 0 = extensive (default)
	double vct_entropy_weight;           // Shannon contact-type entropy penalty weight λ (0.0=off; λ*H_bits added to CF)

	int   use_gist;                      // enable GIST water displacement scoring
	char  gist_dg_file[MAX_PATH__];      // path to GIST free-energy .dx file
	char  gist_dens_file[MAX_PATH__];    // path to GIST density .dx file
	double gist_weight;                  // weight for GIST term (default 1.0)
	float gist_dg_cutoff;                // free-energy cutoff (kcal/mol, default 1.0)
	float gist_rho_cutoff;               // density cutoff (relative to bulk, default 4.8)
	float gist_divisor;                  // Gaussian sigma = radius/divisor (default 2.0)
	void* gist_evaluator;               // GISTEvaluator* (cast in vcfunction.cpp)

	int    use_hbond;                    // enable directional H-bond scoring
	int    use_hbond_search;             // include H-bond in GA fitness evaluation
	int    use_hbond_rank;               // include H-bond in post-GA rank re-score
	int    hbond_rank_rescore;           // transient: set during rank re-score pass
	double hbond_weight;                 // energy weight (kcal/mol), default -2.5
	double hbond_optimal_dist;           // D-A distance (Å), default 2.8
	double hbond_optimal_angle;          // D-H...A angle (°), default 180
	double hbond_sigma_dist;             // Gaussian width distance (Å), default 0.4
	double hbond_sigma_angle;            // Gaussian width angle (°), default 30
	double hbond_salt_bridge_weight;     // salt bridge weight (kcal/mol), default -5.0

	int    use_metal_coord;              // enable metal ion coordination scoring
	double metal_coord_weight;           // global weight multiplier (default 1.0)
	double metal_coord_sigma;            // Gaussian width parameter (default 0.45 A)
	double metal_coord_cn_weight;        // CN deviation penalty weight (default 0.5 kcal/mol per CN^2)

	float tencom_weight;                 // tENCoM H_rep CF penalty weight (0.0–2.0; default 0.0 = off)

	// ── FLEXAIDDS_DSVIB: thermodynamic ligand -T*dS_vib inside the objective ──
	// A SEPARATE GATE FROM tencom_weight ON PURPOSE. tencom_weight multiplies the
	// dimensionless Cartesian Shannon h_rep and means something else; overloading
	// it would make one number select two different physics. 0 = off (default),
	// 1 = use the experimental sum of CF and the modeled -T*dS_vib. The
	// CF scale is uncalibrated, so the result is still a scoring proxy.
	int   dsvib_mode;
	// Run temperature in K for the -T*dS product, captured from the run's own
	// configuration (the same value that reaches "REMARK temperature"), NEVER a
	// literal in the scoring path. 0 means "not established" and the term refuses
	// to compute rather than assuming 300.
	float dsvib_T_K;

	constraint* constraints;             // list of constraints
	int num_constraints;                 // constraints counter
	float interaction_factor;            // interaction constraint factor
	int force_interaction;               // forces interaction although complementarity is negative
  
	int   max_results;                   // maximum result file(s) generated after GA.
	bool   htpmode;						 // high throughput mode that writes a minimal amount of files

	//resid residue[MAX_NUM_RES];          // array of residues structure
	int   res_cnt;                       // total number of residues
	int   exclude_het;                   // exclude HET groups when calculating CF
	int   remove_water;                  // exclude water molecules (HET=HOH)
	int   keep_ions;                     // retain metal ions even when exclude_het=1
	int   keep_structural_waters;        // retain low-B-factor crystallographic waters
	float structural_water_bfactor_max;  // B-factor cutoff for structural waters (Å²)
	int   output_range;                  // outputs Sphere or Grid file(s)

	int     bloops;                      // exclude interactions with atoms n bloops away (exclude dis-ang preferably)
	OptRes* optres;                      // residues optimised (side-chains + ligand) for which CF needs to be calculated
	int     num_optres;                  // total number of residues optimised

	int   rotobs;                        // use rotamer observations, otherwise default Lovell's LIBrary
	int   rotout;                        // output rotamers in rotamers.pdb as pdb models
	
	int   num_het;                       // number of hetero groups read
	int   num_het_atm;                   // number of hetero atoms
	int   num_grd;                       // number of vertices in the grid of the cleft
	int   het_res[2];                    // table of residue number for each HET group 
	int   opt_grid;                      // flag determining whether to partition/splice the grid during GA
  
	int   nmov[2];                       // the next three items are used to determine
	int*  mov[2];                        // in which order to rebuilt atoms that are
	int   nors;                          // flexible
	int   opt_res[2];                    // list of residue numbers being optimized
  
	float spacer_length;                 // space length between intersections of the grid
  
	//atom* atoms_rmsd;                    // atoms to calculate rmsd
	//resid res_rmsd[2];                   // residues to calculate rmsd
	//int   natoms_rmsd;                   // number of atoms in atoms_rmsd
	//int   hrnum;

	int output_scored_only;              // ouptuts the ligand coordinates only in the results file
	int score_ligand_only;              // scores the ligand only despite sidechains are enabled.

	char vcontacts_self_consistency[6];  // A --> B and B --> A contacts self consistency
	char vcontacts_planedef;             // plane definition for vcontacts
    
	int   nrg_suite;                     // flag indicating if nrg_suite is enabled
	int   nrg_suite_timeout;             // specifies the maximum time for the suite to update the visuals (in seconds)
	int   translational;                 // flag indicating if translation degrees of freedom are enabled
	int   refstructure;                  // reference structure for rmsd calculation
  
	int* contacts;                       // matrix used for not calculating the same interaction twice.
	                                     // CONTACTS_BUFFER_SIZE ints, zero-initialized. Slot
	                                     // CONTACTS_EPOCH_SLOT carries the FLEXAIDDS_CONTACTS_EPOCH
	                                     // counter — do NOT add an epoch field to this struct: it is
	                                     // shallow-copied per thread and re-snapshotted every
	                                     // generation, which rewinds any counter stored here while the
	                                     // stamp buffer stays resident. See contacts_epoch_begin().
	struct energy_matrix* energy_matrix;        // potential energy parameters
	int   ntypes;	                     // number of atom types
	int   tspoints;                      // actual number of sphere points
	//long long seed_ini;                // initial seed for random num generator
	int   recalci;                       // recalculations counter (VCT)
	int   skipped;                       // atoms skipped due to faliures in generating the polyhedron
	int   clashed;                       // skipped individuals due to steric clashes
	int   omit_buried;                   // skip buried atoms in the Vcontacts procedure
	int   assume_folded;                 // assume receptor is fully folded — skip NATURaL co-translational/co-transcriptional chain growth
	int   enable_natural;                // opt-in DualAssembly growth (default 0). --natural / FLEXAIDDS_NATURAL=1 / advanced.enable_natural=true
	double natural_deltaG;              // NATURaL co-translational ΔG (kcal/mol); 0.0 unless enable_natural and growth actually ran
	int   vindex;                        // use indexed boxes and atoms in Vcontacts index_proteins

	// ── Legacy compatibility shims (for cffunction / spfunction / old scoring paths) ──
	// These members were removed during refactoring. Adding them back as shims allows
	// the legacy scoring functions to compile while the main modern paths use energy_matrix etc.
	// TODO: fully migrate cffunction/spfunction to the new structures.
	struct legacy_bondlist_entry {
		int num;
		int tot;
		int nbr[MAX_BONDED];
	};
	legacy_bondlist_entry* bondlist;     // was array of bonded hetero-atom info
	float** energy;                      // was 2D energy table [type][type] (now energy_matrix)
	double nor;                          // legacy normalization / overlap term written into cfstr

	//rot    rotamer[MAX_ROTLIBSIZE];       // array of rotamer library rotamers OR observed rotamer list
	int    rotlibsize;                    // number of rotamers
	flxsc* flex_res;                      // list of flexible residues
	int    nflxsc;                        // number of flexible residues defined and found within the protein
	int    nflxsc_real;                   // number of flex. resi that have at least one accepted rotameric conformation
	int    pbloops;                       // Number of different binding site conformations generated

	int    useflexdee;                    // use dead-end elimination for flexible side-chains
	float  dee_clash;
	psFlexDEE_Node psFlexDEENode;         // starting Node in DEAD_END_ELIMINATION for side-chains  
	int    FlexDEE_Nodes;                 // number of Nodes  

	//int    normal_mode;                        // flag that enables normal mode
	int      normal_modes;                       // Number of Normal Modes combined   
	int      supernode;                          // flag for activation supernode mode
	int      normal_nodes;                       // Number of Nodes (C,CA,N atoms)
	int      normal_grid_points;                 // Number of grid points in normal grid

	float**  normal_grid;                        // 2-dimensional grid containing amplitudes of eigenvectors
	float**  eigenvector;                        // 2-dimensional grid containing eigen vectors
	int      num_eigen;
	
	double normalindex_min;                // boundaries of IC for normal mode in GA
	double normalindex_max;                // ...

	double*  del_opt_par;         // delta optimization parameters
	double*  min_opt_par;         // min value optimization parameters
	double*  max_opt_par;         // max value optimization parameters
	int*     map_opt_par;         // parameter needs to be mapped to an array

	double delta_angstron;               // delta in angstrons for optimization or move of distances
	double delta_angle;                  // delta in degrees for optimization or move of bond angle
	double delta_dihedral;               // delta in degrees for optimization or move of dihedral angle
	double delta_flexible;               // delta in degrees for optimization or move of flexible dihedrals (ligands)
	double delta_index;                  // delta in integer for optimization of indexes for spheres

	float sphere[MAX_SPHERE_POINTS][3];  // coordinates of the unit sphere

	char  metopt[3];                     // string for defining optimization method GA or other.
	char  bpkenm[3];                     // string for defining binding pocket enumeration (XS or PB).
	char  complf[4];                     // string for defining complementarity function (SPH or VCT)
	char  rngopt[7];                     // range of search
	resid rngres;                        // residue structure when search is around a given residue
	float rngcen[3];                     // coordinates of point around search is made
	float rngrad;                        // radius of search around point/residue
	float globalmin[3];                  // minimum coordinate value for protein atoms
	float globalmax[3];                  // maximum coordinate value for protein atoms
	float maxwidth;                      // maxwidth from min and max global coor of all protein atoms
	double dis_min,ang_min,dih_min;       // min values of distance, angle and dihedral
	double dis_max,ang_max,dih_max;       // max values of distance, angle and dihedral
	double index_min,index_max;           // max values of indexes of fixed spheres into space

	char  stp[2];                        // string for pausing output, NULL 

	char  rrgfile[MAX_PATH__];             // filename for reading initial pop for GA.

	char  base_path[MAX_PATH__];           // path leading to the executable of FlexAID
	char  dependencies_path[MAX_PATH__];   // path leading to dependencies files (e.g. AMINO.def, radii.dat, scr_bin.dat, ...)
	// if dependencies path is not set, dependencies will be searched in base_path unless forced

	char  state_path[MAX_PATH__];          // path leading to files .pause, .stop, .abort
	char  temp_path[MAX_PATH__];           // path where target.pdb is written, range files (grid/sphere), defaults to working dir

	// minimums used for dynamic allocation
	int    MIN_NUM_ATOM;
	int    MIN_NUM_RESIDUE;
	int    MIN_ROTAMER_LIBRARY_SIZE;
	int    MIN_ROTAMER;
	int    MIN_FLEX_BONDS;
	int    MIN_CLEFTGRID_POINTS;
	int    MIN_PAR;
	int    MIN_OPTRES;
	int    MIN_FLEX_RESIDUE;
	int    MIN_NORMAL_GRID_POINTS;
	int    MIN_CONSTRAINTS;

	// ── MIF + Grid Prioritization ──
	float*  mif_energies;          // parallel array [num_grd], MIF energy per grid point
	int*    mif_sorted;            // grid indices sorted by energy (ascending)
	double* mif_cdf;               // Boltzmann CDF for sampling
	int     mif_count;             // entries in sorted/cdf (= num_grd - 1)
	int     mif_enabled;           // 1 if MIF-weighted init is active
	float   mif_temperature;       // Boltzmann temperature (default 300K)
	float   grid_prio_percent;     // top-K% to keep (default 100 = no filtering)

	// ── Reference Ligand Seeding ──
	char    reflig_file[MAX_PATH__]; // path to reference ligand PDB/MOL2
	float   reflig_seed_fraction;    // fraction of population to seed (default 0.25)
	int     reflig_pose_seed_enabled; // 1 = also copy reference orientation/torsions
	int     reflig_k_nearest;        // K nearest grid points (default 10)
	int*    reflig_nearest_grid;     // K nearest grid point indices (1-based)
	int     reflig_nearest_count;    // actual count found
	int     reflig_hetatm_fallback;  // 1 = use INPLIG HETATM as fallback (default 1)

	// ── Auto-Flex Binding Residues ──
	int     autoflex_enabled;        // 1 = auto-flex key binding residues (default 1)
	int     autoflex_max;            // max residues to auto-flex (default 5)
	int     autoflex_metal_shrink;   // 0 = BACKFILL a metal-excluded slot from the
	                                 //     ranking (constant gene count, but a weak
	                                 //     residue may take the slot);
	                                 // 1 = SHRINK: a metal-excluded slot is consumed
	                                 //     and left EMPTY (only strong residues flex,
	                                 //     but num_genes then varies with metal content)

	// ── Multi-Model / Conformer-Coupled Binding Modes (CCBM) ──
	bool    multi_model;             // true when MULTIMODEL ON
	int     n_models;                // number of receptor conformer models (≥1)
	int     model_gene_index;        // index of the model-selection gene in chromosome
	std::vector<std::vector<float>> model_coords;  // model_coords[model_idx][atom_idx*3+{0,1,2}]
	std::vector<double>             model_strain;  // strain energy per model (kcal/mol)

	// (GIST evaluator and H-bond fields are declared above, near use_gist/use_hbond)

	// ── Coarse-init pocket scan (autonomous / blinded mode) ──────────────────
	// Pre-screens a coarse grid over the binding cleft at gen-0 to provide
	// physics-grounded (VCT-scored) seed chromosomes instead of pure randoms.
	// Results are stored here so gaboom.cpp can inject them before the RANDOM loop.
	bool    coarse_init_enabled;
	float   coarse_init_grid_step;   // neighbourhood radius to expand candidates (Å), default 3.0
	int     coarse_init_n_seeds;     // top-N seeds to keep and inject, default 25
	int     coarse_init_n_orient;    // low-discrepancy orientation/torsion samples per grid point, default 64
	int*    coarse_seeds_grid;       // [coarse_seeds_count] pre-screened grid indices
	float*  coarse_seeds_genes;      // [coarse_seeds_count * (num_genes-1)] IC values for genes 1..N-1
	int     coarse_seeds_count;      // actual filled count after scan (0 before scan runs)

	// ── Ring pucker flexibility (LigandRingFlex Phase 2; FLEXAIDDS_RING_FLEX) ──
	// Side-channel GA genes for non-aromatic ring conformers and furanose sugar
	// pucker. These do NOT pass through map_par/opt_par (npar is unchanged); the
	// variable per-chromosome state lives as POD arrays on chromosome_struct and
	// is loaded into ring_cur_phases[] right before each ic2cf evaluation.
	int    ring_flex_active;             // 0 = off (default); set when env on AND rings exist
	ligand_ring_flex::RingFlexGenes* ring_flex_template; // detected ring topology (heap; one per complex)
	int    ring_n_sugars;                // cached furanose pucker-gene count (== template->sugar_phases.size())
	float  ring_cur_phases[MAX_RING_FLEX]; // current chromosome's sugar pucker phases (deg), read by ic2cf

	// ── ThermodynamicEngine: G_bind = H_vct + TdS_shannon − TdS_vib ──
	bool              thermo_engine_enabled;  // default false; zero cost when off
	float             thermo_T_eff;           // kT at 298K = 0.596 kcal/mol (Sippl inverse-Boltzmann reference)
	float             thermo_tencom_scale;    // tENCoM term scale (default 1.0)
	float             H_rep_bound_complex;    // tENCoM of bound complex (written per pose)
	float             H_rep_receptor_ref;     // receptor-only tENCoM reference
	float             H_rep_ligand_ref;       // ligand-free tENCoM reference
	float             thermo_report_T;        // reporting-only T for I_ES/regime/CF_r2s (default 21.0 = kT_ISMB, ISMB 2017 calibration); independent of thermo_T_eff, never feeds G_bind/CF scoring
	ThermoResult      thermo_result;          // populated after GA when enabled
	ThermodynamicEngine* thermo_engine;       // nullptr when disabled
};
typedef struct FA_Global_struct FA_Global;


//-----------------------------------------------------------------------------------------
// PROTOTYPES:
//-----------------------------------------------------------------------------------------
float  assign_radius(char atm[]);                                  // assigns atomic radii
void   assign_radii(atom* atoms,resid* residue,int atmcnt);      // overrides default radii from FlexAID
void   assign_radii_types(FA_Global* FA, atom* atoms, resid* residue); // sets radius using the SYBYL types

// NEW GEOMETRY INLINE FUNCTIONS
float  dihedral(const float *,const float *,const float *,const float *);
float *cross_prod(float *, const float *, const float *);
float  dot_prod(const float *, const float *);
void   vec_sub(float *, const float *, const float *);
float  angle(const float *, const float *, const float *);
float  distance(const float *, const float *);
float  distance2(const float *, const float *);
float  zero(float, float, float);
float  dihang(float a[],float b[], float c[], float d[]);  // calculates dihedral angles
float  bndang(float a[],float b[], float c[]);             // calculates bond angles
float  sqrdist(const float * __restrict__ a, const float * __restrict__ b);  // calculates square distance
float  dist(const float * __restrict__ a, const float * __restrict__ b);    // calculates distance
float  distance_n(float a[], float b[], int n);            // calculates distance, n-dimensional
int    spfunction(FA_Global* FA,atom* atoms,resid*);                                // CF-SPHERE function

void   read_coor(FA_Global* FA,atom** atoms,resid** residue,char line[], char res_numold[]);          // reads PDB coordinates
void   read_conect(FA_Global* FA,atom** atoms,char line[]);                           // reads CONECT field for ligand
void   read_pdb(FA_Global* FA,atom** atoms,resid** residue, char* pdb_name);                          // reads PDB file and acts accordingly
void   read_grid(FA_Global* FA,gridpoint** cleftgrid,char file[]);                             // reads cleft sphere file
void   read_normalgrid(FA_Global* FA,char file[]);                       // reads normal mode grid file
void   read_eigen(FA_Global* FA,char file[]);                            // reads normal mode grid file
void   assign_eigen(FA_Global* FA,atom* atoms,resid* residue,int rescnt, int nmodes);  // assigns vector to atoms structure
void   alter_mode(atom *atoms, resid* residue, float *grid,int res_cnt, int nmodes);  // alter the backbone of the protein using normal mode

void   wif083(FA_Global* FA);                                            // generates surface points for cffunction
void   residue_conect(FA_Global* FA,atom* atoms,resid* residue,char file[]);                    // assigns covalent bonds for protein atoms
void   assign_types(FA_Global* FA,atom* atoms,resid* residue,char file[]);                      // assigns atom types for protein atoms
void   buildprob();                                        // build the rotamer probability list used as a roulette wheel
void   build_rotamers(FA_Global* FA,atom** atoms,resid* residue,rot* rotamer);         // build rotamer atoms in atoms structure
void   calc_cleftic(FA_Global* FA,gridpoint* cleftgrid);                                      // calculates dis, ang and dih for each dot(sphere) of the binding site
void   buildlist(FA_Global* FA,atom* atoms,resid* residue,int rnum, int bnum, int *tot, int lout[]);// creates list of atoms that need to be rebuilt
// Rebuild Cartesian coordinates from internal coordinates.
// Returns true on full success. On singular/non-finite frames returns false and
// leaves no silently-stale success path (failed atoms get NaN coordinates).
bool   buildcc(FA_Global* FA,atom* atoms,int tot,int list[]);
void   buildic(FA_Global* FA,atom* atoms,resid* residue,int rnum);                   // creates internal coordinates from cartesian.
void   add2_optimiz_vec(FA_Global* FA,atom* atoms,resid* residue,int val[], char chain, const char* extras);            // adds atoms that need to be optimized
int    validate_map_par_pointers(FA_Global* FA, atom* atoms, int atm_cnt, const char* where); // loud check: captured map_par pointers inside the live array
void   reserve_optres(FA_Global* FA, int need);  // grow FA->optres BEFORE atoms[].optres pointers are taken
void   reserve_par(FA_Global* FA, int need);     // grow map_par/opt_par capacity BEFORE taking pointers into them
void   realloc_par(FA_Global* FA, int* MIN_PAR); // reallocs memory for par in add2 function
void   read_lig(FA_Global* FA,atom** atoms,resid** residue,char ligfile[]);                           // reads ligands
void   read_input(FA_Global* FA,atom** atoms,resid** residue,rot** rotamer,gridpoint** cleftgrid,char input_file[]);                      // reads input file
void   print_surfmat(FA_Global* FA,float matrix[9][9], char* filename);
void   create_rebuild_list(FA_Global* FA,atom* atoms,resid* residue);                               // calls buildlist
void   bondedlist(atom* atoms,int anum, int nloops, int* nlist_ptr, int* blist, int* nnbr); // determines bonded atoms for cffunction
void   assign_shift(atom* atoms,resid* residue,int rnum, int natm, int *list, int **fdihlist);      // assigns shift atoms internally
int    write_pdb(FA_Global* FA,atom *atoms,resid* residue,char outfile[], char remark[]);           // writes PDB files
int    write_MODEL_pdb(bool isFirst, bool isLast, int nModel, FA_Global* FA,atom *atoms, resid* residue,char outfile[], char remark[]); // write multi-MODEL PDB files as result
void   write_contributions(FA_Global* FA, FILE* outfile_ptr, bool positive);
const char* get_element(int type);
void   write_grid(FA_Global* FA, const gridpoint* cleftgrid,char filename[]);                        // writes starting grid to PDB viewable format with 'grid' ext. PYTHON function
void   calc_center(FA_Global* FA,atom* atoms,resid* residue);            // calculates center of geometry of protein
float  calc_rmsd(FA_Global* FA,atom* atoms,resid* residue, gridpoint* cleftgrid, int npar, const double* icv, bool Hungarian);       // calculates rmsd
float  calc_Hungarian_RMSD(FA_Global* FA, atom* atoms, resid* residue, gridpoint* cleftgrid,int npar, const double* icv); 			// Hungarian algorithm for RMSD calculation
void   Hungarian(float** matrix, float** matrix_original, int** matrix_cases, int* unique_atom_type, int* row_count, int* column_count, int* row_assigned, int* column_assigned, int* matrix_match, int nTypes, int num_het_atoms);
int    Hungarian_assign_jobs(float** matrix, float** matrix_original, int** matrix_cases, int* unique_atom_type, int* row_count, int* column_count, int* row_assigned, int* column_assigned, int* matrix_match, int nTypes, int num_het_atoms);
void   Hungarian_reset_match(int* matrix_match, int nTypes);
void   Hungarian_reset_assigned_row(int* row_assigned, int nTypes);
void   Hungarian_reset_assigned_column(int* column_assigned, int nTypes);
void   Hungarian_reset_row_count(int* row_count, int nTypes);
void   Hungarian_reset_column_count(int* column_count, int nTypes);
void   Hungarian_reset_case(int** matrix_case, int nTypes);
void   Hungarian_update_matrix(float** matrix, int** matrix_case, int nTypes);
void   Hungarian_draw_line(float** matrix, float** matrix_original, int** matrix_case, int* row_count, int* column_count, int* row_assigned, int* column_assigned, int* matrix_match, int nTypes);
void   Hungarian_reduce_matrix(float** matrix, float** matrix_original, int nTypes);
void   ic_bounds(FA_Global* FA, char* rngopt);              // determines internal coordinates bounds for GA opt.
void   buildic_point(FA_Global* FA,float coor[],float *dis, float *ang, float *dih); // builds IC for one atom
void   buildcc_point(FA_Global* FA,float coor[], float dis, float ang, float dih);   // builds CC for one atom
int    read_rmsdst(FA_Global* FA,atom* atoms,resid* residue,char rmsdst_file[]);       // reads ref. structure input
void   write_sphere(FA_Global* FA,char filename[]);                                    // build sphere file 
void   read_rotlib(FA_Global* FA,rot** rotamer,char* libfile);                         // reads rotamer library
void   read_rotobs(FA_Global* FA,rot** rotamer,char* rotobsfile);                         // reads rotamer observation file
void   read_constraints(FA_Global* FA,atom* atoms, resid* residue, char* constfile);                         // reads constraints file
void   read_emat(FA_Global* FA, char* scr_bin_file);                 // reads interaction matrix
sphere* read_spheres(char filename[]);                               // reads the list of spheres from a cleft
gridpoint* generate_grid(FA_Global* FA, sphere* spheres, atom* atoms, resid* residue);            // builds the grid from loccen/locclf
void   assign_constraint_threshold(FA_Global* FA,atom* atoms,constraint* cons,int ncons);      // pre-calculate critical values

int    assign_constraint(FA_Global* FA,atom* atoms, resid* residue,constraint* cons);                         // assign constraint to atoms structure
void   update_constraint(atom* atoms, int index, constraint* cons);                                            // add new constraint in atoms structure
void   shortest_path(resid* residue, int tot, atom* atoms);
void   assign_shortflex(resid* residue, int tot, int fdih, atom* atoms);
void   update_bonded(resid* residue, int tot, int nlist, int* list, int* nbr);   // update bonded matrix for residue
// Teardown for the three resid-owned matrices allocated above. Each takes the
// same tot its allocator received (natm, i.e. latm[0]-fatm[0]+1) and is safe on
// a NULL residue or an already-freed member. Not called from the docking path
// yet: read_lig allocates these per residue and nothing released them, which is
// the whole 193896-byte LeakSanitizer report on linux-gcc-asan / clang-asan.
void   free_shortpath(resid* residue, int tot);
void   free_shortflex(resid* residue, int tot);
void   free_bonded(resid* residue, int tot);
// Sole owner of the per-residue teardown order (LIB/free_resid.cpp). Safe on a
// slot with only fatm/latm allocated, so callers loop from 0 with no special
// case. Derives natm from fatm/latm, so it must run before those are freed.
void   free_resid(resid* residue);
// ── Rotamer-gene index guard ────────────────────────────────────────────────
// The GA carries side-chain rotamer choice as a REAL-VALUED gene bounded
// [0, trot] (add2_optimiz_vec.cpp:44). Every consumer then indexes
// residue[].fatm[idx] / latm[idx] with it. Two ways that faults:
//   1. ic2cf.cpp cast the gene with (uint). A gene pushed below zero by
//      mutation or crossover makes (uint)(negative float) UNDEFINED -- in
//      practice a huge index and an immediate SIGSEGV on fatm[idx].
//   2. an index above trot reads an entry whose atoms were rolled back by the
//      rigid-clash rejection path (build_rotamers.cpp:214-215).
// Measured before this guard: 1R55/1R58/1HQ2 died with exit 139 (SIGSEGV) at
// >=2 flexible residues and GA population >=400, while population 100 and the
// rigid arm were clean -- the signature of an out-of-range draw whose
// probability rises with the number of mutation events.
// The clamp is identity on every in-range value, so it cannot change a correct
// evaluation. It REPORTS rather than silently hiding: a clamp firing means a
// gene left its own declared bounds, which is a real defect upstream.
int    rot_gene_index(double gene, const resid* res, const char* site);  // clamped rotamer index
void   update_optres(atom* atoms, resid* residue, int atm_cnt, OptRes* optres_ptr,int num_optres); // update atoms structure with optres pointers
void   set_intprob(flxsc* flex_res);                                         // sets internal probability for rotamer change
int    number_of_dihedrals(char res[]);                      // determines number of dihedral bonds for residues
void   read_flexscfile(FA_Global* FA,resid* residue,rot** rotamer,char flexsclines[][MAX_PATH__], int nlines, char* rotlib, char* rotobs);                        // reads flexible residues list
int    check_clash(FA_Global* FA,atom* atoms,resid* residue,int res_cnt,int total, int list[]);   // checks if there are clashes with rigid residues
void   build_close(FA_Global* FA, resid** residue, atom** atoms);

int  dee_pivot(psFlexDEE_Node psFlexDEEInsertNode,psFlexDEE_Node* psFlexDEENode, int sta, int end, int pivot, int pos, int num_rot);         // recursives through DEE list to add item in sorted way
void dee_first(psFlexDEE_Node Node, psFlexDEE_Node FirstNode);       // sets first record for all items
void dee_last(psFlexDEE_Node Node, psFlexDEE_Node LastNode);         // sets last record for all items
void dee_print(psFlexDEE_Node psFlexDEENode, int num_rot);           // prints DEE sorted list
int  cmp_FlexDEE_Nodes(psFlexDEE_Node Node1, psFlexDEE_Node Node2, int num_rot); // compares the DEE list between items

void compute_ligand_dsvib(const FA_Global* FA, const atom* atoms, cfstr* cf);
double get_apparent_cf_evalue(cfstr* cf);
double get_cf_evalue(cfstr* cf, FA_Global* FA = nullptr);

double GetValueFromGaussian(double x,double max,double zero);

void modify_pdb(char* infile, char* outfile, int exclude_het, int remove_water, int is_protein,
                int keep_ions=1, int keep_structural_waters=1,
                float structural_water_bfactor_max=20.0f); // reorder protein atoms in PDB file
int rna_structure(char* infile);
int get_NextLine(char lines[][100], int nlines);
int is_rna_structure(char* infile);
int is_natural_amino(char* res);
int is_natural_nucleic(char* res);
void rewrite_residue2(char lines[][100], int nlines, int* wrote, FILE* outfile_ptr); // rewrite ordered residue

double get_yval(struct energy_matrix* energy_matrix, double area);

/*
  #ifdef __cplusplus
  }
  #endif
*/

#endif // include guard 

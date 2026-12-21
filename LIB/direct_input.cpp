// direct_input.cpp — Direct PDB/MOL2 input pipeline (no .inp files)
//
// Copyright 2024-2026 Louis-Philippe Morency / NRGlab, Universite de Montreal
// SPDX-License-Identifier: Apache-2.0

#include "direct_input.h"
#include "fileio.h"
#include "Mol2Reader.h"
#include "CleftDetector.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <random>
#include "temp_dir.h"

// ── external prototypes (declared in flexaid.h) ──
// read_pdb, modify_pdb, calc_center, residue_conect, assign_types,
// assign_radii_types, read_emat, detect_cleft, write_cleft_spheres,
// generate_grid, calc_cleftic, ic_bounds, add2_optimiz_vec, update_optres,
// rna_structure

int setup_direct_input(FA_Global* FA, GB_Global* GB, VC_Global* VC,
                       atom** atoms, resid** residue,
                       rot** rotamer, gridpoint** cleftgrid,
                       const char* receptor_pdb, const char* ligand_mol2)
{
    int k;
    char emat[MAX_PATH__];
    char deftyp[MAX_PATH__];
    char tmpprotname[MAX_PATH__];

    // ─── 1. Interaction matrix ────────────────────────────────────────
    const char* emat_base = (FA->dependencies_path[0] != '\0')
        ? FA->dependencies_path : FA->base_path;
#ifdef _WIN32
    const int emat_len = std::snprintf(emat, sizeof(emat), "%s\\MC_st0r5.2_6.dat", emat_base);
#else
    const int emat_len = std::snprintf(emat, sizeof(emat), "%s/MC_st0r5.2_6.dat", emat_base);
#endif
    if (emat_len < 0 || static_cast<std::size_t>(emat_len) >= sizeof(emat)) {
        fprintf(stderr, "ERROR: interaction matrix path too long (max %zu bytes): %s\n",
                sizeof(emat) - 1, emat_base);
        return 1;
    }
    printf("interaction matrix is <%s>\n", emat);
    read_emat(FA, emat);

    // ─── 2. Determine if RNA ──────────────────────────────────────────
    if (rna_structure(const_cast<char*>(receptor_pdb))) {
        printf("target molecule is a RNA structure\n");
        FA->is_protein = 0;
    }

    // ─── 3. Type definitions ──────────────────────────────────────────
    const char* deftyp_base = (FA->dependencies_path[0] != '\0')
        ? FA->dependencies_path : FA->base_path;
    const char* deftyp_file = FA->is_protein ? "AMINO.def" : "NUCLEOTIDES.def";
#ifdef _WIN32
    const int deftyp_len = std::snprintf(deftyp, sizeof(deftyp), "%s\\%s", deftyp_base, deftyp_file);
#else
    const int deftyp_len = std::snprintf(deftyp, sizeof(deftyp), "%s/%s", deftyp_base, deftyp_file);
#endif
    if (deftyp_len < 0 || static_cast<std::size_t>(deftyp_len) >= sizeof(deftyp)) {
        fprintf(stderr, "ERROR: type definition path too long (max %zu bytes): %s/%s\n",
                sizeof(deftyp) - 1, deftyp_base, deftyp_file);
        return 1;
    }
    printf("definition of types is <%s>\n", deftyp);

    // ─── 4. Read receptor PDB ─────────────────────────────────────────
    // modify_pdb cleans and reorders the PDB; write to a temp file.
    int random_num = static_cast<int>(std::random_device{}() % 900000 + 100000);
    const std::string tmpdir = flexaids::temp_dir();
    const int tmp_len = std::snprintf(tmpprotname, sizeof(tmpprotname),
                                      "%s/flexaid_tmp_%d.pdb", tmpdir.c_str(), random_num);
    if (tmp_len < 0 || static_cast<std::size_t>(tmp_len) >= sizeof(tmpprotname)) {
        fprintf(stderr, "ERROR: temporary receptor path too long (max %zu bytes): %s\n",
                sizeof(tmpprotname) - 1, tmpdir.c_str());
        return 1;
    }

    printf("read PDB file <%s>\n", receptor_pdb);
    modify_pdb(const_cast<char*>(receptor_pdb), tmpprotname,
               FA->exclude_het, FA->remove_water, FA->is_protein,
               FA->keep_ions, FA->keep_structural_waters, FA->structural_water_bfactor_max);
    read_pdb(FA, atoms, residue, tmpprotname);
    remove(tmpprotname);

    // Count real atoms per residue (read_pdb() already finalized latm[0] = FA->atm_cnt)
    for (k = 1; k <= FA->res_cnt; k++) {
        FA->atm_cnt_real += (*residue)[k].latm[0] - (*residue)[k].fatm[0] + 1;
    }

    calc_center(FA, *atoms, *residue);

    if (FA->is_protein) {
        residue_conect(FA, *atoms, *residue, deftyp);
    }
    assign_types(FA, *atoms, *residue, deftyp);

    // ─── 5. Read ligand MOL2 ──────────────────────────────────────────
    printf("read ligand MOL2 <%s>\n", ligand_mol2);
    if (!read_mol2_ligand(FA, atoms, residue, ligand_mol2)) {
        fprintf(stderr, "ERROR: failed to read ligand MOL2: %s\n", ligand_mol2);
        return 1;
    }

    // ─── 6. Assign radii ─────────────────────────────────────────────
    assign_radii_types(FA, *atoms, *residue);
    printf("radii are now assigned\n");

    // Recalculate global bounds to include ligand atoms
    calc_center(FA, *atoms, *residue);

    // ─── 7. Auto-detect binding cleft ────────────────────────────────
    printf("AUTO binding-site detection (CleftDetector) ...\n");

    sphere* spheres = detect_cleft(*atoms, *residue,
                                   FA->atm_cnt_real, FA->res_cnt);
    if (spheres == NULL) {
        fprintf(stderr, "ERROR: AUTO cleft detection found no cavities.\n");
        return 1;
    }

    // Write detected spheres for inspection
    char auto_sph[MAX_PATH__];
    const char* sph_base = (FA->temp_path[0] != '\0') ? FA->temp_path : ".";
#ifdef _WIN32
    const int sph_len = std::snprintf(auto_sph, sizeof(auto_sph), "%s\\auto_cleft.sph", sph_base);
#else
    const int sph_len = std::snprintf(auto_sph, sizeof(auto_sph), "%s/auto_cleft.sph", sph_base);
#endif
    if (sph_len < 0 || static_cast<std::size_t>(sph_len) >= sizeof(auto_sph)) {
        fprintf(stderr, "ERROR: auto_cleft.sph path too long (max %zu bytes): %s\n",
                sizeof(auto_sph) - 1, sph_base);
        while (spheres != NULL) {
            sphere* prev = spheres->prev;
            free(spheres);
            spheres = prev;
        }
        return 1;
    }
    write_cleft_spheres(spheres, auto_sph);
    printf("detected cleft written to %s\n", auto_sph);

    // ─── 8. Generate grid ────────────────────────────────────────────
    strcpy(FA->rngopt, "locclf");
    *cleftgrid = generate_grid(FA, spheres, *atoms, *residue);
    calc_cleftic(FA, *cleftgrid);

    // Free spheres linked-list
    while (spheres != NULL) {
        sphere* prev = spheres->prev;
        free(spheres);
        spheres = prev;
    }

    // ─── 9. IC bounds ────────────────────────────────────────────────
    ic_bounds(FA, FA->rngopt);

    // ─── 10. Set up optimization vectors for the ligand ──────────────
    // In direct mode, there are no OPTIMZ lines from .inp, so we
    // set up the ligand residue as the optimization target.
    // The ligand is always the last residue added.
    {
        int opt[2];
        char chain = ' ';

        // Add the ligand het residue (opt[0]=residue number, opt[1]=0 for ligand)
        opt[0] = FA->resligand->number;
        opt[1] = 0;

        // ── CONSISTENCY FIX, third call site. top.cpp:2669 and read_input.cpp:653
        // call reserve_par(FA, MAX_PAR) before their first add2_optimiz_vec(); this
        // path -- the same ""/"SC"/"NM" sequence -- did not. Added for parity.
        //
        // READ THE NEXT PARAGRAPH BEFORE COPYING THE JUSTIFICATION FROM top.cpp.
        // That comment says the dangling pointer is atoms[].par, "dereferenced in
        // populate_chromosomes()". MEASURED AT HEAD, and this is why the text here
        // differs: atoms[].par is ASSIGNED 8 times (add2_optimiz_vec.cpp:71/136/
        // 164/176/187/215) and NULL-initialised 5 times, and is DEREFERENCED
        // ZERO times anywhere in LIB. A stale atoms[].par therefore cannot fault --
        // nothing ever reads it. The exit-139 crash on 1R55/1R58 was localised by
        // ASan to atoms[].optres, a DIFFERENT array with a DIFFERENT realloc site:
        // dereferenced at vcfunction.cpp:796-798 (->rnum, ->type, ->cf) and
        // GISTEvaluator.cpp:206, relocated by build_rotamers.cpp:308, as
        // vcfunction.cpp:748 itself records. The map_par narrative in top.cpp is
        // not the crash mechanism.
        //
        // SO WHAT THIS LINE ACTUALLY BUYS: uniform map_par lifetime across all
        // three setup paths, removing a live difference between them. It is cheap
        // (MAX_PAR * sizeof(optmap) once, flexaid.h:83, against a largest observed
        // gene count of 17 on Astex-85) and it cannot regress behaviour, since
        // reserving before any pointer exists is what the other two sites already
        // do. It is NOT a crash fix, and it should not be described as one.
        //
        // STILL OPEN on this path, and NOT addressed here:
        //   (a) reserve_optres. update_optres() is called below at the end of this
        //       function, and FA->optres is the array that actually carries a
        //       dereferenced pointer. Whether this path needs the optres
        //       reservation is UNVERIFIED.
        //   (b) FA->resligand, dereferenced on the line above, is a raw pointer
        //       into the reallocatable residue array (assigned Mol2Reader.cpp:265,
        //       SdfReader.cpp:538, read_lig.cpp:141 as &(*residue)[FA->res_cnt])
        //       and is never re-pinned. Same class, unaudited.
        //
        // Provenance: the missing reservation was found by external code audit.
        // reserve_par / reserve_optres / atoms_with_optres appear in ZERO of this
        // tree's test files, so no test could have caught it. The companion
        // reservation regression test is tests/test_par_reservation.cpp.
        reserve_par(FA, MAX_PAR);
        add2_optimiz_vec(FA, *atoms, *residue, opt, chain, "");

        // Side-chain and normal-mode finalization
        add2_optimiz_vec(FA, *atoms, *residue, opt, chain, "SC");
        add2_optimiz_vec(FA, *atoms, *residue, opt, chain, "NM");
    }

    // ─── 11. Update optres pointers in atom structs ──────────────────
    update_optres(*atoms, *residue, FA->atm_cnt, FA->optres, FA->num_optres);

    printf("Direct input pipeline complete: %d atoms, %d residues, %d grid points\n",
           FA->atm_cnt, FA->res_cnt, FA->num_grd);

    return 0;
}

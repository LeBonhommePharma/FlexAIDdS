// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "TargetServer.h"
#include "gaboom.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace target {

// One record per child and ligand. A missing ensemble must never become
// log_Z=0, which is a valid partition with unit mass.
inline void register_ensemble(TargetServer& server, const std::string& ligand,
                              const statmech::StatMechEngine& ensemble, int modes)
{
    if (ligand.empty() || modes <= 0 || ensemble.size() == 0) return;
    if (ensemble.temperature() != server.temperature())
        throw std::invalid_argument("Grand ensemble and target temperatures differ");
    if (ensemble.size() > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("Grand ensemble exceeds session size limit");
    auto session = server.create_session(ligand);
    session.log_Z = ensemble.compute().log_Z;
    if (!std::isfinite(session.log_Z))
        throw std::domain_error("Grand ensemble requires a finite log_Z");
    session.n_poses = static_cast<int>(ensemble.size());
    session.completed = true;
    server.register_result(session);
    std::printf("[GRAND] log_Z=%.17g ligand=%s n_modes=%d conc=%.17g temperature_K=%.17g claim_validity=proxy_only\n",
                session.log_Z, ligand.c_str(), modes, session.conc_M, ensemble.temperature());
}

// CF and DP have no BindingPopulation. Use the same raw pose measure as
// BindingPopulation::get_global_ensemble(), including each retained pose
// exactly once irrespective of representative election or the output cap.
inline void register_cluster_population(TargetServer* server, const std::string& ligand,
                                        const chromosome* poses, int count, int modes, double temperature)
{
    if (!server || ligand.empty() || count <= 0 || modes <= 0) return;
    statmech::StatMechEngine ensemble(temperature,
        statmech::make_contact_function_optimizer_provenance());
    for (int i = 0; i < count; ++i) {
        if (!std::isfinite(poses[i].app_evalue))
            throw std::domain_error("Non-finite CF in grand ensemble");
        ensemble.add_sample(poses[i].app_evalue);
    }
    register_ensemble(*server, ligand, ensemble, modes);
}

}  // namespace target

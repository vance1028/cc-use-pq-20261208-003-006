#pragma once

#include "replay/run.hpp"

namespace thermal {

// Requires both plans to describe the same specimen and run calendar on
// possibly different grids: identical physical dimensions, time step, zone
// and patch physical coverage, material properties and phase loads. Grid
// ratios may differ per direction and cell boundaries need not align.
// Anything else is rejected with a diagnostic.
void require_compatible(const Plan& before, const Plan& after);

struct RemapResult {
    std::vector<double> field;
    std::vector<double> zone_target;  // per-zone inventory of the source field (J)
    std::vector<double> zone_error;   // per-zone inventory residual after conservation (J)
};

// Conservative remapping of a temperature field onto a compatible grid. Each
// new cell samples the source cell containing its centre; a bounded
// correction then restores every zone's heat inventory without letting any
// cell leave the value range its zone had before the migration.
RemapResult remap_field(const Plan& from_plan, const Mesh& from_mesh,
                        const std::vector<double>& source,
                        const Plan& to_plan, const Mesh& to_mesh);

// Validates the state under its original plan, remaps the field onto the new
// plan's grid and records the migration so later audits keep the original
// interpretation of the pre-migration history.
ReplayState migrate_state(const Plan& from_plan, const Mesh& from_mesh, ReplayState state,
                          const Plan& to_plan, const Mesh& to_mesh);

}

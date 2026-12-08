#include "replay/migrate.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace thermal {
namespace {

bool balanced(long double error, long double scale) {
    return std::abs(error) <= 2e-8L * scale + 1e-8L;
}

}  // namespace

void require_compatible(const Plan& before, const Plan& after) {
    const auto& a = before.grid;
    const auto& b = after.grid;
    if (a.width != b.width || a.height != b.height || a.depth != b.depth) {
        throw std::runtime_error("migration changes the specimen dimensions");
    }
    if (before.step != after.step) {
        throw std::runtime_error("migration changes the time step");
    }
    if (before.zones.size() != after.zones.size()) {
        throw std::runtime_error("migration changes the zone set");
    }
    for (std::size_t z = 0; z < before.zones.size(); ++z) {
        const auto& x = before.zones[z];
        const auto& y = after.zones[z];
        if (x.name != y.name) {
            throw std::runtime_error("migration changes the zone set");
        }
        if (x.kx != y.kx || x.ky != y.ky || x.capacity != y.capacity ||
            x.initial != y.initial || x.limit != y.limit) {
            throw std::runtime_error("migration changes material properties of zone " + x.name);
        }
        // Zone boundaries coincide physically exactly when the cell-index
        // fractions agree, which integer cross-multiplication decides.
        if (x.x0 * b.nx != y.x0 * a.nx || x.x1 * b.nx != y.x1 * a.nx ||
            x.y0 * b.ny != y.y0 * a.ny || x.y1 * b.ny != y.y1 * a.ny) {
            throw std::runtime_error("migration changes the physical coverage of zone " + x.name);
        }
    }
    if (before.patches.size() != after.patches.size()) {
        throw std::runtime_error("migration changes the patch set");
    }
    for (std::size_t p = 0; p < before.patches.size(); ++p) {
        const auto& x = before.patches[p];
        const auto& y = after.patches[p];
        if (x.name != y.name || x.side != y.side) {
            throw std::runtime_error("migration changes the patch set");
        }
        const auto la = a.length(x.side);
        const auto lb = b.length(x.side);
        if (x.begin * lb != y.begin * la || x.end * lb != y.end * la) {
            throw std::runtime_error("migration changes the physical coverage of patch " + x.name);
        }
    }
    if (before.phases.size() != after.phases.size() || before.phase_ends != after.phase_ends) {
        throw std::runtime_error("migration changes the phase calendar");
    }
    for (std::size_t p = 0; p < before.phases.size(); ++p) {
        const auto& x = before.phases[p];
        const auto& y = after.phases[p];
        if (x.name != y.name || x.duration != y.duration || x.sources != y.sources ||
            x.boundaries.size() != y.boundaries.size()) {
            throw std::runtime_error("migration changes the phase calendar");
        }
        for (std::size_t w = 0; w < x.boundaries.size(); ++w) {
            const auto& u = x.boundaries[w];
            const auto& v = y.boundaries[w];
            if (u.kind != v.kind || u.value != v.value || u.coefficient != v.coefficient) {
                throw std::runtime_error("migration changes the phase calendar");
            }
        }
    }
}

RemapResult remap_field(const Plan& from_plan, const Mesh& from_mesh,
                        const std::vector<double>& source,
                        const Plan& to_plan, const Mesh& to_mesh) {
    if (source.size() != from_plan.grid.size()) {
        throw std::logic_error("remap source does not match its grid");
    }
    RemapResult result;
    auto& field = result.field;
    field.resize(to_plan.grid.size());
    result.zone_target = zone_inventory(from_plan, from_mesh, source);
    result.zone_error.assign(from_plan.zones.size(), 0);

    // Value range of each material zone before the migration; the remapped
    // field must stay inside it so no spurious extrema appear.
    std::vector<double> low(from_plan.zones.size(), HUGE_VAL);
    std::vector<double> high(from_plan.zones.size(), -HUGE_VAL);
    for (std::size_t i = 0; i < source.size(); ++i) {
        const auto z = from_plan.cell_zones[i];
        low[z] = std::min(low[z], source[i]);
        high[z] = std::max(high[z], source[i]);
    }

    // Cell centres are mapped with exact integer ratios, so every new cell
    // lands in a source cell of the same material zone even when the grids
    // do not align.
    const auto& from = from_plan.grid;
    const auto& to = to_plan.grid;
    for (std::size_t j = 0; j < to.ny; ++j) {
        const auto oj = ((2 * j + 1) * from.ny) / (2 * to.ny);
        for (std::size_t i = 0; i < to.nx; ++i) {
            const auto oi = ((2 * i + 1) * from.nx) / (2 * to.nx);
            const auto at = to.index(i, j);
            const auto sampled = from.index(oi, oj);
            if (from_plan.cell_zones[sampled] != to_plan.cell_zones[at]) {
                throw std::logic_error("remap cell escaped its material zone");
            }
            field[at] = source[sampled];
        }
    }

    // Restore each zone's inventory by distributing the residual in
    // proportion to the headroom left inside the recorded range. The factor
    // never exceeds one in exact arithmetic, so the bounds hold; clamping
    // only absorbs floating-point round-off.
    std::vector<std::vector<std::size_t>> zone_cells(from_plan.zones.size());
    for (std::size_t i = 0; i < field.size(); ++i) {
        zone_cells[to_plan.cell_zones[i]].push_back(i);
    }
    for (std::size_t z = 0; z < from_plan.zones.size(); ++z) {
        const auto& cells = zone_cells[z];
        const long double target = result.zone_target[z];
        long double current = 0;
        const auto measure = [&] {
            long double total = 0;
            for (const auto i : cells) {
                total += static_cast<long double>(to_mesh.capacities[i]) *
                         (static_cast<long double>(field[i]) - reference_temperature);
            }
            return total;
        };
        for (int pass = 0; pass < 4; ++pass) {
            current = measure();
            const long double error = target - current;
            if (error == 0) {
                break;
            }
            long double room = 0;
            for (const auto i : cells) {
                const double head = error > 0 ? high[z] - field[i] : field[i] - low[z];
                room += static_cast<long double>(to_mesh.capacities[i]) * head;
            }
            if (room <= 0) {
                if (balanced(error, std::abs(target) + std::abs(current))) {
                    break;
                }
                throw std::runtime_error("migration cannot keep the inventory of zone " +
                                         from_plan.zones[z].name + " within its recorded range");
            }
            const long double scale = error / room;
            for (const auto i : cells) {
                const double head = error > 0 ? high[z] - field[i] : field[i] - low[z];
                const auto adjusted = static_cast<double>(
                    static_cast<long double>(field[i]) + scale * head);
                field[i] = std::min(high[z], std::max(low[z], adjusted));
            }
        }
        current = measure();
        const long double residual = target - current;
        if (!balanced(residual, std::abs(target) + std::abs(current))) {
            throw std::runtime_error("migration cannot conserve the inventory of zone " +
                                     from_plan.zones[z].name);
        }
        result.zone_error[z] = static_cast<double>(std::abs(residual));
    }
    for (const double value : field) {
        if (!std::isfinite(value) || value <= 0) {
            throw std::runtime_error("migration produced a non-physical temperature");
        }
    }
    return result;
}

ReplayState migrate_state(const Plan& from_plan, const Mesh& from_mesh, ReplayState state,
                          const Plan& to_plan, const Mesh& to_mesh) {
    require_compatible(from_plan, to_plan);
    validate_history(from_plan, from_mesh, state.field, state.next_phase, state.history,
                     state.migrations);
    Migration migration;
    migration.from_identity = from_plan.identity;
    migration.from_nx = from_plan.grid.nx;
    migration.from_ny = from_plan.grid.ny;
    migration.phases = state.next_phase;
    auto remapped = remap_field(from_plan, from_mesh, state.field, to_plan, to_mesh);
    migration.zone_target = std::move(remapped.zone_target);
    migration.zone_error = std::move(remapped.zone_error);
    state.field = std::move(remapped.field);
    state.migrations.push_back(std::move(migration));
    validate_history(to_plan, to_mesh, state.field, state.next_phase, state.history,
                     state.migrations);
    return state;
}

}

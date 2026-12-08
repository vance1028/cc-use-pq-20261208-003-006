#include "tests/support.hpp"

#include "audit/report.hpp"
#include "replay/checkpoint.hpp"
#include "replay/migrate.hpp"

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <vector>

namespace {
using namespace fixture;
using namespace thermal;

// Two-material specimen split along x at a fraction both grids can represent.
Plan split_plan(std::size_t nx, std::size_t ny, std::size_t split) {
    Plan p;
    p.grid = {nx, ny, 0.6, 0.4, 0.02};
    p.step = 500;
    p.zones = {{"core", 0, split, 0, ny, 4, 2, 900000, 300, 390},
               {"shell", split, nx, 0, ny, 12, 9, 700000, 295, 395}};
    p.patches = {{"west", Side::west, 0, ny}, {"east", Side::east, 0, ny},
                 {"base_core", Side::south, 0, split}, {"base_shell", Side::south, split, nx},
                 {"roof", Side::north, 0, nx}};
    p.phases = {{"heat", 1500, {8000, 500}, std::vector<Boundary>(5)},
                {"soak", 1000, {0, 0}, std::vector<Boundary>(5)},
                {"rest", 700, {0, 0}, std::vector<Boundary>(5)}};
    validate_plan(p);
    return p;
}

// Single-material slab for corner and single-cell grids.
Plan slab(std::size_t nx, std::size_t ny) {
    Plan p;
    p.grid = {nx, ny, 0.3, 0.3, 0.1};
    p.step = 400;
    p.zones = {{"block", 0, nx, 0, ny, 5, 5, 1000, 300, 600}};
    p.patches = {{"w", Side::west, 0, ny}, {"e", Side::east, 0, ny},
                 {"s", Side::south, 0, nx}, {"n", Side::north, 0, nx}};
    p.phases = {{"warm", 800, {0}, {{}, {}, {BoundaryKind::flux, 3000, 0}, {}}},
                {"again", 800, {0}, {{}, {}, {BoundaryKind::flux, 3000, 0}, {}}},
                {"calm", 800, {0}, std::vector<Boundary>(4)}};
    validate_plan(p);
    return p;
}

// Independent per-zone heat inventory, recomputed from plan geometry.
double zone_inventory_of(const Plan& p, const std::vector<double>& field, std::size_t zone) {
    long double sum = 0;
    for (std::size_t i = 0; i < field.size(); ++i) {
        if (p.cell_zones[i] == zone) {
            sum += static_cast<long double>(p.grid.dx()) * p.grid.dy() * p.grid.depth *
                   p.zones[zone].capacity * (static_cast<long double>(field[i]) - 273.15);
        }
    }
    return static_cast<double>(sum);
}

std::string checkpoint_of(const Plan& plan, const ReplayState& state) {
    std::ostringstream out;
    write_checkpoint(out, plan, state);
    return out.str();
}

std::string with_checksum(std::string body) {
    std::ostringstream out;
    out << body << "checksum " << std::hex << std::setw(16) << std::setfill('0') << checksum(body)
        << '\n';
    return out.str();
}

std::string checkpoint_body(const std::string& bytes) {
    const auto marker = bytes.rfind("checksum ");
    check(marker != std::string::npos, "checkpoint checksum trailer");
    return bytes.substr(0, marker);
}

ReplayState restore(const Plan& plan, const Mesh& mesh, const std::string& data) {
    std::istringstream input(data);
    return read_checkpoint(input, plan, mesh);
}

std::string report_of(void (*writer)(std::ostream&, const Plan&, const ReplayState&),
                      const Plan& plan, const ReplayState& state) {
    std::ostringstream out;
    writer(out, plan, state);
    return out.str();
}

std::vector<std::string> fields_of(const std::string& csv, const std::string& prefix) {
    std::istringstream lines(csv);
    for (std::string line; std::getline(lines, line);) {
        if (line.compare(0, prefix.size(), prefix) == 0) {
            std::vector<std::string> fields;
            std::istringstream row(line);
            for (std::string field; std::getline(row, field, ',');) {
                fields.push_back(field);
            }
            return fields;
        }
    }
    throw std::runtime_error("missing csv row: " + prefix);
}

void uniform_field_survives_remap_exactly() {
    auto coarse = split_plan(6, 4, 4);
    auto fine = split_plan(9, 6, 6);
    for (auto* p : {&coarse, &fine}) {
        for (auto& zone : p->zones) {
            zone.initial = 320;
        }
        validate_plan(*p);
    }
    const auto coarse_mesh = build_mesh(coarse);
    const auto fine_mesh = build_mesh(fine);
    const auto source = start(coarse).field;
    auto state = migrate_state(coarse, coarse_mesh, start(coarse), fine, fine_mesh);
    check(state.migrations.size() == 1 && state.migrations[0].phases == 0 &&
          state.migrations[0].from_nx == 6 && state.migrations[0].from_ny == 4,
          "migration record at cursor zero");
    check(state.field == std::vector<double>(fine.grid.size(), 320),
          "uniform field remaps exactly");
    for (std::size_t z = 0; z < coarse.zones.size(); ++z) {
        const double target = zone_inventory_of(coarse, source, z);
        near(zone_inventory_of(fine, state.field, z), target, 1e-9 * std::abs(target),
             "uniform zone inventory");
        check(state.migrations[0].zone_error[z] <= 1e-9 * std::abs(target) + 1e-9,
              "recorded migration error is small");
        near(state.migrations[0].zone_target[z], target, 1e-12 * (1 + std::abs(target)),
             "recorded target inventory");
    }
}

void zone_constant_fields_map_to_matching_cells() {
    auto coarse = split_plan(6, 4, 4);
    auto fine = split_plan(9, 6, 6);
    const auto coarse_mesh = build_mesh(coarse);
    const auto fine_mesh = build_mesh(fine);
    auto state = migrate_state(coarse, coarse_mesh, start(coarse), fine, fine_mesh);
    for (std::size_t i = 0; i < state.field.size(); ++i) {
        near(state.field[i], fine.zones[fine.cell_zones[i]].initial, 1e-9,
             "every cell samples its own material zone");
    }
}

void doubled_grid_maps_centres_to_source_cells() {
    auto coarse = split_plan(6, 4, 4);
    const auto coarse_mesh = build_mesh(coarse);
    auto state = start(coarse);
    replay_until(coarse, coarse_mesh, state, 1);
    const auto source = state.field;
    auto fine = split_plan(12, 8, 8);
    const auto fine_mesh = build_mesh(fine);
    auto migrated = migrate_state(coarse, coarse_mesh, state, fine, fine_mesh);
    // Each coarse cell is sampled by exactly 2x2 fine cells, so the sampled
    // inventory already matches and the values pass through unchanged.
    for (std::size_t j = 0; j < fine.grid.ny; ++j) {
        for (std::size_t i = 0; i < fine.grid.nx; ++i) {
            const auto oi = ((2 * i + 1) * coarse.grid.nx) / (2 * fine.grid.nx);
            const auto oj = ((2 * j + 1) * coarse.grid.ny) / (2 * fine.grid.ny);
            near(migrated.field[fine.grid.index(i, j)], source[coarse.grid.index(oi, oj)], 1e-9,
                 "exact centre mapping on a doubled grid");
        }
    }
}

void interface_field_conserves_each_zone() {
    auto coarse = split_plan(6, 4, 4);
    const auto coarse_mesh = build_mesh(coarse);
    auto state = start(coarse);
    replay_until(coarse, coarse_mesh, state, 1);
    const auto source = state.field;
    std::vector<double> low(coarse.zones.size(), 1e9), high(coarse.zones.size(), -1e9);
    for (std::size_t i = 0; i < source.size(); ++i) {
        const auto z = coarse.cell_zones[i];
        low[z] = std::min(low[z], source[i]);
        high[z] = std::max(high[z], source[i]);
    }
    check(low[0] < high[0] && low[1] < high[1], "source field is not uniform");

    auto fine = split_plan(9, 6, 6);
    const auto fine_mesh = build_mesh(fine);
    auto migrated = migrate_state(coarse, coarse_mesh, state, fine, fine_mesh);
    for (std::size_t z = 0; z < coarse.zones.size(); ++z) {
        const double target = zone_inventory_of(coarse, source, z);
        near(zone_inventory_of(fine, migrated.field, z), target, 1e-9 * std::abs(target),
             "zone inventory conserved across the interface");
        check(migrated.migrations[0].zone_error[z] <= 1e-9 * std::abs(target) + 1e-9,
              "recorded residual matches the achieved conservation");
    }
    for (std::size_t i = 0; i < migrated.field.size(); ++i) {
        const auto z = fine.cell_zones[i];
        check(migrated.field[i] >= low[z] - 1e-9 && migrated.field[i] <= high[z] + 1e-9,
              "no spurious extrema outside the pre-migration zone range");
    }
    replay_until(fine, fine_mesh, migrated, 2);
    for (std::size_t z = 0; z < coarse.zones.size(); ++z) {
        near(migrated.history[1].zones[z].heat.start, migrated.history[0].zones[z].heat.end,
             1e-9 * std::abs(migrated.history[0].zones[z].heat.end),
             "inventory chain across the migration boundary");
    }
}

void hotspots_keep_their_original_grid() {
    auto coarse = split_plan(6, 4, 4);
    auto fine = split_plan(9, 6, 6);
    for (auto* p : {&coarse, &fine}) {
        p->phases[0].sources = {0, 0};
        p->phases[0].boundaries[4] = {BoundaryKind::flux, 2000, 0};
        validate_plan(*p);
    }
    const auto coarse_mesh = build_mesh(coarse);
    auto state = start(coarse);
    replay_until(coarse, coarse_mesh, state, 1);
    const auto hot = state.history[0].zones[0].hottest_cell;
    check(hot / coarse.grid.nx == 3, "top-row hotspot on the coarse grid");

    const auto fine_mesh = build_mesh(fine);
    auto migrated = migrate_state(coarse, coarse_mesh, state, fine, fine_mesh);
    replay_until(fine, fine_mesh, migrated, 2);

    const auto summary = report_of(write_summary, fine, migrated);
    const auto heat = fields_of(summary, "heat,0,1500,core,");
    check(heat[12] == std::to_string(hot % 6) && heat[13] == "3" && heat[19] == "6x4",
          "coarse-era hotspot keeps coarse indices and mesh tag");
    // The reported indices must locate the hotspot inside the core zone's
    // physical coverage on the coarse grid, not the fine one.
    const double px = (hot % 6 + 0.5) * coarse.grid.dx();
    const double py = (hot / 6 + 0.5) * coarse.grid.dy();
    near((std::stod(heat[12]) + 0.5) * coarse.grid.dx(), px, 0, "hotspot physical x");
    near((std::stod(heat[13]) + 0.5) * coarse.grid.dy(), py, 0, "hotspot physical y");
    check(px < 0.4 && py > 0.3, "hotspot physical position sits in the core zone");
    const auto soak = fields_of(summary, "soak,1500,2500,core,");
    const auto fine_hot = migrated.history[1].zones[0].hottest_cell;
    check(soak[12] == std::to_string(fine_hot % 9) && soak[13] == std::to_string(fine_hot / 9) &&
          soak[19] == "9x6", "fine-era hotspot uses the new grid");

    const auto patches = report_of(write_wall_report, fine, migrated);
    check(!fields_of(patches, "heat,roof,north,0,6,flux,").empty() &&
          !fields_of(patches, "soak,roof,north,0,9,insulated,").empty(),
          "patch faces rescale to each era grid");
    check(fields_of(patches, "heat,roof,north,0,6,flux,")[7] == "6x4" &&
          fields_of(patches, "soak,roof,north,0,9,insulated,")[7] == "9x6",
          "patch rows carry their era mesh");

    const auto migrations = report_of(write_migrations, fine, migrated);
    check(!fields_of(migrations, "0,").empty(), "migration audit row present");
    const auto row = fields_of(migrations, "0,");
    check(row[3] == "6x4" && row[4] == "9x6" && row[5] == "1" && row[6] == "core",
          "migration audit records both grids and the zone");
}

void incompatible_plans_are_rejected() {
    auto coarse = split_plan(6, 4, 4);
    const auto coarse_mesh = build_mesh(coarse);
    auto state = start(coarse);
    replay_until(coarse, coarse_mesh, state, 1);
    auto attempt = [&](Plan fine, const std::string& diagnostic) {
        validate_plan(fine);
        const auto fine_mesh = build_mesh(fine);
        rejects([&] { migrate_state(coarse, coarse_mesh, state, fine, fine_mesh); }, diagnostic);
    };
    attempt(split_plan(7, 5, 5), "physical coverage of zone core");  // 2/3 not representable
    auto wide = split_plan(9, 6, 6);
    wide.grid.width = 1.2;
    attempt(wide, "specimen dimensions");
    auto deep = split_plan(9, 6, 6);
    deep.grid.depth = 0.03;
    attempt(deep, "specimen dimensions");
    auto fast = split_plan(9, 6, 6);
    fast.step = 250;
    attempt(fast, "time step");
    auto dense = split_plan(9, 6, 6);
    dense.zones[0].capacity = 900001;
    attempt(dense, "material properties of zone core");
    auto warmer = split_plan(9, 6, 6);
    warmer.zones[1].initial = 296;
    attempt(warmer, "material properties of zone shell");
    auto renamed = split_plan(9, 6, 6);
    renamed.zones[0].name = "battery";
    attempt(renamed, "zone set");
    auto shifted = split_plan(9, 6, 5);
    attempt(shifted, "physical coverage of zone core");
    auto renamed_patch = split_plan(9, 6, 6);
    renamed_patch.patches[0].name = "w";
    attempt(renamed_patch, "patch set");
    auto stretched = split_plan(9, 6, 6);
    stretched.patches[2].end += 1;
    stretched.patches[3].begin += 1;
    attempt(stretched, "physical coverage of patch base_core");
    auto longer = split_plan(9, 6, 6);
    longer.phases[0].duration = 1501;
    attempt(longer, "phase calendar");
    auto stronger = split_plan(9, 6, 6);
    stronger.phases[0].sources[0] = 8001;
    attempt(stronger, "phase calendar");
    auto convection = split_plan(9, 6, 6);
    convection.phases[1].boundaries[4] = {BoundaryKind::flux, 5, 0};
    attempt(convection, "phase calendar");
}

void frozen_history_is_not_reinterpreted() {
    auto coarse = split_plan(8, 8, 4);
    auto fine = split_plan(4, 4, 2);
    coarse.identity = 0x8a8a8a8a;
    fine.identity = 0x4b4b4b4b;
    for (auto* p : {&coarse, &fine}) {
        p->phases[0].boundaries[4] = {BoundaryKind::flux, 3000, 0};
        validate_plan(*p);
    }
    const auto coarse_mesh = build_mesh(coarse);
    auto state = start(coarse);
    replay_until(coarse, coarse_mesh, state, 1);
    check(state.history[0].zones[0].hottest_cell >= 16,
          "coarse hotspot index exceeds the fine grid size");

    const auto fine_mesh = build_mesh(fine);
    auto migrated = migrate_state(coarse, coarse_mesh, state, fine, fine_mesh);
    const auto bytes = checkpoint_of(fine, migrated);
    check(bytes.compare(0, 20, "thermal-checkpoint 2") == 0, "migrated checkpoint is version 2");
    // Reloading must not reinterpret the frozen frame through the fine grid.
    auto loaded = restore(fine, fine_mesh, bytes);
    check(checkpoint_of(fine, loaded) == bytes, "migration checkpoint bytes round trip");
    replay_until(fine, fine_mesh, loaded, 2);
    const auto stopped = checkpoint_of(fine, loaded);
    auto resumed = restore(fine, fine_mesh, stopped);
    replay_until(fine, fine_mesh, resumed, 3);
    auto direct = migrated;
    replay_until(fine, fine_mesh, direct, 3);
    check(checkpoint_of(fine, resumed) == checkpoint_of(fine, direct),
          "stop and resume after migration matches an uninterrupted run");
    check(report_of(write_summary, fine, resumed) == report_of(write_summary, fine, direct),
          "reports match after resuming a migrated run");

    rejects([&] { restore(coarse, coarse_mesh, bytes); }, "different plan");
    const auto coarse_bytes = checkpoint_of(coarse, state);
    rejects([&] { restore(fine, fine_mesh, coarse_bytes); }, "different plan");
    const auto body = checkpoint_body(bytes);
    rejects([&] {
        restore(fine, fine_mesh, with_checksum(replace_once(body, " 8 8 1\n", " 8 8 3\n")));
    }, "invalid migration record");
    rejects([&] {
        restore(fine, fine_mesh, with_checksum(replace_once(body, " 8 8 1\n", " 0 8 1\n")));
    }, "invalid migration record");
}

void chained_migrations_keep_era_positions() {
    auto first = split_plan(4, 4, 2);
    const auto first_mesh = build_mesh(first);
    auto state = start(first);
    replay_until(first, first_mesh, state, 1);
    auto second = split_plan(6, 6, 3);
    const auto second_mesh = build_mesh(second);
    state = migrate_state(first, first_mesh, state, second, second_mesh);
    replay_until(second, second_mesh, state, 2);
    auto third = split_plan(8, 8, 4);
    const auto third_mesh = build_mesh(third);
    state = migrate_state(second, second_mesh, state, third, third_mesh);
    replay_until(third, third_mesh, state, 3);
    check(state.migrations.size() == 2, "two migration records");
    check(frame_grid(state, third.grid, 0) == std::make_pair<std::size_t, std::size_t>(4, 4) &&
          frame_grid(state, third.grid, 1) == std::make_pair<std::size_t, std::size_t>(6, 6) &&
          frame_grid(state, third.grid, 2) == std::make_pair<std::size_t, std::size_t>(8, 8),
          "each phase keeps its own grid");
    const auto summary = report_of(write_summary, third, state);
    check(fields_of(summary, "heat,0,1500,core,")[19] == "4x4" &&
          fields_of(summary, "soak,1500,2500,core,")[19] == "6x6" &&
          fields_of(summary, "rest,2500,3200,core,")[19] == "8x8",
          "summary tags every era");
    const auto migrations = report_of(write_migrations, third, state);
    check(!fields_of(migrations, "0,").empty() && !fields_of(migrations, "1,").empty(),
          "both migrations audited");
    check(fields_of(migrations, "0,")[3] == "4x4" && fields_of(migrations, "0,")[4] == "6x6" &&
          fields_of(migrations, "1,")[3] == "6x6" && fields_of(migrations, "1,")[4] == "8x8",
          "audit chains the grids");
    const auto bytes = checkpoint_of(third, state);
    check(checkpoint_of(third, restore(third, third_mesh, bytes)) == bytes,
          "chained migration checkpoint round trips");
}

void single_cell_grids_and_corners_remap() {
    auto one = slab(1, 1);
    const auto one_mesh = build_mesh(one);
    auto state = start(one);
    replay_until(one, one_mesh, state, 1);
    const double source_value = state.field[0];
    auto three = slab(3, 3);
    const auto three_mesh = build_mesh(three);
    state = migrate_state(one, one_mesh, state, three, three_mesh);
    for (double value : state.field) {
        near(value, source_value, 1e-9, "single source cell fills the grid");
    }
    replay_until(three, three_mesh, state, 2);
    // Volume-weighted mean of the 3x3 field must land in the single new cell.
    long double mean = 0;
    for (double value : state.field) {
        mean += value;
    }
    mean /= state.field.size();
    auto back = slab(1, 1);
    const auto back_mesh = build_mesh(back);
    const double before_min = *std::min_element(state.field.begin(), state.field.end());
    const double before_max = *std::max_element(state.field.begin(), state.field.end());
    state = migrate_state(three, three_mesh, state, back, back_mesh);
    check(state.field.size() == 1, "collapsed to one cell");
    near(state.field[0], static_cast<double>(mean), 1e-6, "single cell takes the mean inventory");
    check(state.field[0] >= before_min && state.field[0] <= before_max,
          "collapsed cell stays inside the source range");
    replay_until(back, back_mesh, state, 3);
    check(state.migrations.size() == 2 && state.migrations[0].from_nx == 1 &&
          state.migrations[1].from_nx == 3, "corner grids recorded in order");
}

}

int main() {
    return fixture::run([] {
        uniform_field_survives_remap_exactly();
        zone_constant_fields_map_to_matching_cells();
        doubled_grid_maps_centres_to_source_cells();
        interface_field_conserves_each_zone();
        hotspots_keep_their_original_grid();
        incompatible_plans_are_rejected();
        frozen_history_is_not_reinterpreted();
        chained_migrations_keep_era_positions();
        single_cell_grids_and_corners_remap();
    });
}

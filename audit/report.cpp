#include "audit/report.hpp"
#include "replay/checkpoint.hpp"

#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace fs = std::filesystem;
namespace {

void numeric_format(std::ostream& out) {
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
}

std::string hex_identity(std::uint64_t value) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::hex << std::setw(16) << std::setfill('0') << value;
    return out.str();
}

std::string mesh_tag(std::size_t nx, std::size_t ny) {
    return std::to_string(nx) + 'x' + std::to_string(ny);
}

// Face indices of a patch on the grid a history phase was recorded with.
// Compatible plans share the physical segment, so the index rescales exactly.
std::size_t era_index(std::size_t index, Side side, const Grid& current,
                      const std::pair<std::size_t, std::size_t>& era) {
    const auto era_length = (side == Side::west || side == Side::east) ? era.second : era.first;
    const auto scaled = index * era_length;
    const auto length = current.length(side);
    if (scaled % length != 0) {
        throw std::logic_error("recorded patch does not align with its grid");
    }
    return scaled / length;
}

using Writer = void (*)(std::ostream&, const Plan&, const ReplayState&);

void write_file(const fs::path& directory, const char* name, Writer writer,
                const Plan& plan, const ReplayState& state) {
    std::ofstream out(directory / name, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    writer(out, plan, state);
    out.close();
}

class BundleStaging {
public:
    explicit BundleStaging(fs::path destination) : destination_(std::move(destination)) {
        if (destination_.filename().empty() || destination_.filename() == "." ||
            destination_.filename() == "..") {
            throw std::runtime_error("output must name a new bundle directory");
        }
        require_absent();
        stage_ = destination_;
        stage_ += ".pending";
        if (!fs::create_directory(stage_)) {
            throw std::runtime_error("pending output already exists: " + stage_.string());
        }
    }

    BundleStaging(const BundleStaging&) = delete;
    BundleStaging& operator=(const BundleStaging&) = delete;

    ~BundleStaging() {
        if (!committed_) {
            std::error_code ignored;
            fs::remove_all(stage_, ignored);
        }
    }

    const fs::path& path() const noexcept { return stage_; }

    void commit() {
        require_absent();
        fs::rename(stage_, destination_);
        committed_ = true;
    }

private:
    void require_absent() const {
        if (fs::symlink_status(destination_).type() != fs::file_type::not_found) {
            throw std::runtime_error("output already exists: " + destination_.string());
        }
    }

    fs::path destination_;
    fs::path stage_;
    bool committed_{};
};

}

void write_summary(std::ostream& out, const Plan& plan, const ReplayState& state) {
    numeric_format(out);
    out << "phase,begin_ms,end_ms,zone,steps,initial_inventory_J,final_inventory_J,generated_J,"
        << "boundary_in_J,exchange_in_J,balance_error_J,peak_K,peak_x,peak_y,peak_at_ms,"
        << "first_over_ms,cell_s_over,max_iterations,max_residual_W,mesh\n";
    for (std::size_t p = 0; p < state.history.size(); ++p) {
        const auto& phase = state.history[p];
        const auto era = frame_grid(state, plan.grid, p);
        for (std::size_t z = 0; z < phase.zones.size(); ++z) {
            const auto& zone = phase.zones[z];
            const auto& heat = zone.heat;
            out << plan.phases[p].name << ',' << phase.begin << ',' << phase.end << ','
                << plan.zones[z].name << ',' << phase.steps << ',' << heat.start << ',' << heat.end << ','
                << heat.generated << ',' << heat.boundary << ',' << heat.exchange << ',' << heat.error()
                << ',' << zone.maximum << ',' << zone.hottest_cell % era.first
                << ',' << zone.hottest_cell / era.first << ',' << zone.maximum_at << ',';
            if (zone.first_over >= 0) {
                out << zone.first_over;
            }
            out << ',' << static_cast<double>(zone.cell_ms_over) / 1000.0 << ','
                << phase.max_iterations << ',' << phase.max_residual << ','
                << mesh_tag(era.first, era.second) << '\n';
        }
    }
}

void write_wall_report(std::ostream& out, const Plan& plan, const ReplayState& state) {
    numeric_format(out);
    out << "phase,patch,side,face_start,face_end,condition,incoming_J,mesh\n";
    for (std::size_t p = 0; p < state.history.size(); ++p) {
        const auto era = frame_grid(state, plan.grid, p);
        for (std::size_t b = 0; b < plan.patches.size(); ++b) {
            const auto& patch = plan.patches[b];
            out << plan.phases[p].name << ',' << patch.name << ',' << side_name(patch.side)
                << ',' << era_index(patch.begin, patch.side, plan.grid, era)
                << ',' << era_index(patch.end, patch.side, plan.grid, era) << ','
                << boundary_name(plan.phases[p].boundaries[b].kind) << ','
                << state.history[p].patch_heat[b] << ',' << mesh_tag(era.first, era.second) << '\n';
        }
    }
}

void write_field(std::ostream& out, const Plan& plan, const ReplayState& state) {
    numeric_format(out);
    out << "time_ms,x_index,y_index,x_m,y_m,zone,temperature_K\n";
    const auto time = state.history.empty() ? 0 : state.history.back().end;
    for (std::size_t i = 0; i < state.field.size(); ++i) {
        const auto x = i % plan.grid.nx;
        const auto y = i / plan.grid.nx;
        out << time << ',' << x << ',' << y << ',' << (x + 0.5) * plan.grid.dx() << ','
            << (y + 0.5) * plan.grid.dy() << ',' << plan.zones[plan.cell_zones[i]].name << ','
            << state.field[i] << '\n';
    }
}

void write_migrations(std::ostream& out, const Plan& plan, const ReplayState& state) {
    numeric_format(out);
    out << "migration,from_plan,to_plan,from_mesh,to_mesh,phases_completed,zone,"
        << "target_inventory_J,inventory_error_J\n";
    for (std::size_t m = 0; m < state.migrations.size(); ++m) {
        const auto& migration = state.migrations[m];
        const auto last = m + 1 == state.migrations.size();
        const auto to_identity = last ? plan.identity : state.migrations[m + 1].from_identity;
        const auto to_nx = last ? plan.grid.nx : state.migrations[m + 1].from_nx;
        const auto to_ny = last ? plan.grid.ny : state.migrations[m + 1].from_ny;
        for (std::size_t z = 0; z < plan.zones.size(); ++z) {
            out << m << ',' << hex_identity(migration.from_identity) << ','
                << hex_identity(to_identity) << ','
                << mesh_tag(migration.from_nx, migration.from_ny) << ','
                << mesh_tag(to_nx, to_ny) << ',' << migration.phases << ','
                << plan.zones[z].name << ',' << migration.zone_target[z] << ','
                << migration.zone_error[z] << '\n';
        }
    }
}

void publish_bundle(const fs::path& destination, const Plan& plan, const ReplayState& state) {
    BundleStaging stage(destination);
    write_file(stage.path(), "summary.csv", write_summary, plan, state);
    write_file(stage.path(), "patches.csv", write_wall_report, plan, state);
    write_file(stage.path(), "field.csv", write_field, plan, state);
    if (!state.migrations.empty()) {
        write_file(stage.path(), "migration.csv", write_migrations, plan, state);
    }
    write_file(stage.path(), "checkpoint.txt", write_checkpoint, plan, state);
    stage.commit();
}

}

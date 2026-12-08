#pragma once

#include "audit/ledger.hpp"

#include <utility>

namespace thermal {

struct ReplayState {
    std::size_t next_phase{};
    std::vector<double> field;
    std::vector<PhaseSummary> history;
    std::vector<Migration> migrations;  // grid switches, oldest first
};

ReplayState start(const Plan& plan);
void replay_until(const Plan& plan, const Mesh& mesh, ReplayState& state, std::size_t stop_after);
std::size_t find_stop(const Plan& plan, const std::string& phase);

// Grid (nx, ny) on which a recorded history phase was computed.
std::pair<std::size_t, std::size_t> frame_grid(const ReplayState& state, const Grid& current,
                                               std::size_t phase);

}

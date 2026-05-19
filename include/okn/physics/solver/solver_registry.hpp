#pragma once

#include <okn/physics/solver/solver_pgs.hpp>
#include <memory>
#include <string>
#include <unordered_map>

namespace okn::physics {

class SolverRegistry {
public:
    void register_solver(const std::string& name, std::unique_ptr<ISolver> solver);
    auto select(const std::string& name) -> ISolver*;

    static auto default_pgs() -> std::unique_ptr<PgsSolver>;

private:
    std::unordered_map<std::string, std::unique_ptr<ISolver>> solvers_;
};

} // namespace okn::physics

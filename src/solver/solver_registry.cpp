#include <okn/physics/solver/solver_registry.hpp>

namespace okn::physics {

void SolverRegistry::register_solver(const std::string& name, std::unique_ptr<ISolver> solver) {
    solvers_[name] = std::move(solver);
}

auto SolverRegistry::select(const std::string& name) -> ISolver* {
    auto it = solvers_.find(name);
    if (it != solvers_.end()) {
        return it->second.get();
    }
    return nullptr;
}

auto SolverRegistry::default_pgs() -> std::unique_ptr<PgsSolver> {
    return std::make_unique<PgsSolver>();
}

} // namespace okn::physics

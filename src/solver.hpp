#pragma once

#include "assembler.hpp"

#include <dolfinx/fem/Function.h>
#include <petscksp.h>

#include <memory>
#include <string>

namespace poisson_fem
{

struct SolverResult
{
  std::shared_ptr<dolfinx::fem::Function<PetscScalar>> solution;
  PetscInt iterations = 0;
  KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
  std::string reason_name;
  std::string ksp_type;
  std::string pc_type;
  double residual_norm = 0.0;
  double solve_time_seconds = 0.0;
  double minimum = 0.0;
  double maximum = 0.0;
  double maximum_boundary_value = 0.0;
};

SolverResult solve_poisson_system(AssembledSystem& system,
                                  const P1Space& p1,
                                  const BoundaryConditions& bcs);

} // namespace poisson_fem

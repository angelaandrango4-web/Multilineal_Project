#include "solver.hpp"

#include <dolfinx/la/petsc.h>
#include <petscmat.h>
#include <petscvec.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>

namespace
{
void check_petsc(PetscErrorCode code, const char* operation)
{
  if (code != PETSC_SUCCESS)
    throw std::runtime_error(std::string("PETSc falló en ") + operation
                             + " con código " + std::to_string(code));
}
} // namespace

namespace poisson_fem
{

SolverResult solve_poisson_system(AssembledSystem& system,
                                  const P1Space& p1,
                                  const BoundaryConditions& bcs)
{
  if (!p1.space || bcs.conditions.empty())
    throw std::invalid_argument("No se puede resolver sin espacio P1 y BCs.");

  SolverResult result;
  result.solution
      = std::make_shared<dolfinx::fem::Function<PetscScalar>>(p1.space);
  dolfinx::la::petsc::Vector b(
      dolfinx::la::petsc::create_vector_wrap(system.rhs), false);
  dolfinx::la::petsc::Vector x(
      dolfinx::la::petsc::create_vector_wrap(*result.solution->x()), false);

  KSP ksp = nullptr;
  PC pc = nullptr;
  check_petsc(KSPCreate(p1.space->mesh()->comm(), &ksp), "KSPCreate");
  check_petsc(KSPSetOperators(ksp, system.matrix.mat(), system.matrix.mat()),
              "KSPSetOperators");
  check_petsc(KSPSetType(ksp, KSPCG), "KSPSetType(CG)");
  check_petsc(KSPGetPC(ksp, &pc), "KSPGetPC");
  check_petsc(PCSetType(pc, PCJACOBI), "PCSetType(Jacobi)");
  check_petsc(KSPSetTolerances(ksp, 1.0e-10, PETSC_DEFAULT, PETSC_DEFAULT,
                              PETSC_DEFAULT),
              "KSPSetTolerances");
  check_petsc(KSPSetOptionsPrefix(ksp, "poisson_"),
              "KSPSetOptionsPrefix");
  check_petsc(KSPSetFromOptions(ksp), "KSPSetFromOptions");

  const auto start = std::chrono::steady_clock::now();
  check_petsc(KSPSolve(ksp, b.vec(), x.vec()), "KSPSolve");
  const double local_time = std::chrono::duration<double>(
                                std::chrono::steady_clock::now() - start)
                                .count();
  MPI_Allreduce(&local_time, &result.solve_time_seconds, 1, MPI_DOUBLE,
                MPI_MAX, p1.space->mesh()->comm());

  check_petsc(KSPGetIterationNumber(ksp, &result.iterations),
              "KSPGetIterationNumber");
  check_petsc(KSPGetConvergedReason(ksp, &result.reason),
              "KSPGetConvergedReason");
  const char* reason_name = nullptr;
  check_petsc(KSPGetConvergedReasonString(ksp, &reason_name),
              "KSPGetConvergedReasonString");
  result.reason_name = reason_name ? reason_name : "desconocida";
  KSPType ksp_type = nullptr;
  PCType pc_type = nullptr;
  check_petsc(KSPGetType(ksp, &ksp_type), "KSPGetType");
  check_petsc(PCGetType(pc, &pc_type), "PCGetType");
  result.ksp_type = ksp_type ? ksp_type : "desconocido";
  result.pc_type = pc_type ? pc_type : "desconocido";

  Vec residual = nullptr;
  check_petsc(VecDuplicate(b.vec(), &residual), "VecDuplicate(residuo)");
  check_petsc(MatMult(system.matrix.mat(), x.vec(), residual),
              "MatMult(KU)");
  check_petsc(VecAYPX(residual, -1.0, b.vec()), "VecAYPX(F-KU)");
  PetscReal residual_norm = 0.0;
  check_petsc(VecNorm(residual, NORM_2, &residual_norm),
              "VecNorm(F-KU)");
  result.residual_norm = residual_norm;
  check_petsc(VecDestroy(&residual), "VecDestroy(residuo)");

  PetscReal minimum = 0.0;
  PetscReal maximum = 0.0;
  check_petsc(VecMin(x.vec(), nullptr, &minimum), "VecMin(U)");
  check_petsc(VecMax(x.vec(), nullptr, &maximum), "VecMax(U)");
  result.minimum = minimum;
  result.maximum = maximum;
  result.solution->x()->scatter_fwd();

  double local_boundary_max = 0.0;
  const auto values = result.solution->x()->array();
  for (const auto& bc : bcs.conditions)
  {
    const auto [dofs, owned_end] = bc.dof_indices();
    for (std::int32_t i = 0; i < owned_end; ++i)
      local_boundary_max
          = std::max(local_boundary_max, std::abs(values[dofs[i]]));
  }
  MPI_Allreduce(&local_boundary_max, &result.maximum_boundary_value, 1,
                MPI_DOUBLE, MPI_MAX, p1.space->mesh()->comm());

  check_petsc(KSPDestroy(&ksp), "KSPDestroy");
  if (result.reason <= 0)
    throw std::runtime_error("El solver PETSc no convergió: "
                             + result.reason_name);
  if (result.maximum_boundary_value > 1.0e-12)
    throw std::runtime_error("Los DOFs de Dirichlet no permanecieron en cero.");
  return result;
}

} // namespace poisson_fem

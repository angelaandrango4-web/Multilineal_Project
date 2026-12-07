#pragma once

#include "function_space.hpp"

#include <dolfinx/fem/DirichletBC.h>
#include <dolfinx/mesh/MeshTags.h>
#include <petscsystypes.h>

#include <cstdint>
#include <vector>

namespace poisson_fem
{

struct BoundaryConditions
{
  std::vector<dolfinx::fem::DirichletBC<PetscScalar>> conditions;
  std::int64_t inner_dofs = 0;
  std::int64_t outer_dofs = 0;
  std::int64_t constrained_dofs = 0;
  std::int64_t free_dofs = 0;
};

BoundaryConditions create_homogeneous_boundary_conditions(
    const P1Space& p1,
    const dolfinx::mesh::MeshTags<std::int32_t>& facet_tags);

} // namespace poisson_fem

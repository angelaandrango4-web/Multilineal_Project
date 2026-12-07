#pragma once

#include "boundary_conditions.hpp"

#include <dolfinx/la/Vector.h>
#include <dolfinx/la/petsc.h>
#include <petscsystypes.h>

#include <cstdint>
#include <filesystem>
#include <optional>

namespace poisson_fem
{

struct AlgebraicSystemInfo
{
  std::int64_t matrix_rows = 0;
  std::int64_t matrix_columns = 0;
  std::int64_t vector_size = 0;
  std::int64_t matrix_nonzeros = 0;
  bool reference_compared = false;
  double matrix_difference_norm = 0.0;
  double vector_difference_norm = 0.0;
};

struct AssembledSystem
{
  dolfinx::la::petsc::Matrix matrix;
  dolfinx::la::Vector<PetscScalar> rhs;
  AlgebraicSystemInfo info;

  AssembledSystem(dolfinx::la::petsc::Matrix&& matrix,
                  dolfinx::la::Vector<PetscScalar>&& rhs,
                  AlgebraicSystemInfo info);
  AssembledSystem(AssembledSystem&&) = default;
  AssembledSystem& operator=(AssembledSystem&&) = default;
  AssembledSystem(const AssembledSystem&) = delete;
  AssembledSystem& operator=(const AssembledSystem&) = delete;
};

AssembledSystem assemble_poisson_system(
    const P1Space& p1, const BoundaryConditions& boundary_conditions,
    const std::optional<std::filesystem::path>& reference_prefix
    = std::nullopt);

} // namespace poisson_fem

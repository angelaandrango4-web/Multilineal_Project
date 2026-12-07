#pragma once

#include "exact_solution.hpp"
#include "mesh_loader.hpp"

#include <dolfinx/fem/Function.h>
#include <petscsystypes.h>

#include <cstddef>
#include <filesystem>

namespace poisson_fem
{

struct ExportResult
{
  std::filesystem::path xdmf_path;
  std::filesystem::path profile_csv_path;
  std::size_t profile_points = 0;
  std::size_t evaluable_profile_points = 0;
};

ExportResult export_visualization_results(
    const AnnulusMesh& annulus, const P1Space& p1,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution,
    const NodalErrors& nodal_errors,
    const std::filesystem::path& visualization_directory,
    const std::filesystem::path& profile_csv_path,
    std::size_t profile_points = 201);

} // namespace poisson_fem

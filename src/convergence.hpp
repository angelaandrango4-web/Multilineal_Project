#pragma once

#include <mpi.h>

#include <array>
#include <filesystem>
#include <string>

namespace poisson_fem
{

struct ConvergenceLevel
{
  std::filesystem::path mesh_path;
  double target_h;
  std::string label;
};

void run_convergence_study(
    const std::array<ConvergenceLevel, 4>& levels,
    const std::filesystem::path& csv_path, MPI_Comm comm);

} // namespace poisson_fem

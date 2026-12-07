#pragma once

#include <mpi.h>

#include <cstdint>
#include <filesystem>

namespace poisson_fem
{

struct GeneratedMeshInfo
{
  std::int64_t vertices = 0;
  std::int64_t triangles = 0;
  std::int64_t inner_facets = 0;
  std::int64_t outer_facets = 0;
};

GeneratedMeshInfo generate_annulus_mesh_cpp(
    double target_h, const std::filesystem::path& output_stem, MPI_Comm comm);

} // namespace poisson_fem

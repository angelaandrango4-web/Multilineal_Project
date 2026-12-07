#pragma once

#include <mpi.h>

#include <dolfinx/mesh/Mesh.h>
#include <dolfinx/mesh/MeshTags.h>

#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace poisson_fem
{

struct AnnulusMesh
{
  std::shared_ptr<dolfinx::mesh::Mesh<double>> mesh;
  dolfinx::mesh::MeshTags<std::int32_t> cell_tags;
  dolfinx::mesh::MeshTags<std::int32_t> facet_tags;
};

AnnulusMesh load_annulus_mesh(const std::filesystem::path& xdmf_path,
                              MPI_Comm comm);

struct MeshStatistics
{
  double target_h = 0.0;
  std::int64_t vertices = 0;
  std::int64_t triangles = 0;
  std::int64_t inner_facets = 0;
  std::int64_t outer_facets = 0;
  double h_min = 0.0;
  double h_max = 0.0;
  double mesh_area = 0.0;
  double exact_area = 0.0;
  double absolute_area_error = 0.0;
  double relative_area_error_percent = 0.0;
  int topological_dimension = 0;
  int geometric_dimension = 0;
  bool connected = false;
  std::int64_t euler_characteristic = 0;
};

MeshStatistics validate_annulus_mesh(const std::filesystem::path& xdmf_path,
                                     double target_h, MPI_Comm comm);

void print_statistics(const std::filesystem::path& xdmf_path,
                      const MeshStatistics& stats);

void write_statistics_csv(const std::filesystem::path& csv_path,
                          const std::vector<MeshStatistics>& statistics);

} // namespace poisson_fem

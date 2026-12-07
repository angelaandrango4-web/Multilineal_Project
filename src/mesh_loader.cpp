#include "mesh_loader.hpp"

#include <dolfinx/common/IndexMap.h>
#include <dolfinx/fem/CoordinateElement.h>
#include <dolfinx/io/XDMFFile.h>
#include <dolfinx/mesh/Mesh.h>
#include <dolfinx/mesh/MeshTags.h>
#include <dolfinx/mesh/Topology.h>
#include <dolfinx/mesh/cell_types.h>
#include <dolfinx/mesh/utils.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace
{
constexpr std::int32_t inner_tag = 1;
constexpr std::int32_t outer_tag = 2;
constexpr std::int32_t domain_tag = 3;
constexpr double inner_radius = 0.5;
constexpr double outer_radius = 1.0;
constexpr double pi = 3.141592653589793238462643383279502884;

std::int64_t sum_int64(std::int64_t local, MPI_Comm comm)
{
  std::int64_t global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT64_T, MPI_SUM, comm);
  return global;
}

double sum_double(double local, MPI_Comm comm)
{
  double global = 0.0;
  MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, comm);
  return global;
}

std::int64_t count_owned_tag(const dolfinx::mesh::MeshTags<std::int32_t>& tags,
                             std::int32_t value, std::int32_t owned)
{
  const auto indices = tags.indices();
  const auto values = tags.values();
  std::int64_t count = 0;
  for (std::size_t i = 0; i < indices.size(); ++i)
    count += indices[i] < owned && values[i] == value;
  return count;
}

bool globally_connected(const dolfinx::mesh::Mesh<double>& mesh, MPI_Comm comm)
{
  const auto topology = mesh.topology();
  const int tdim = topology->dim();
  const auto cell_map = topology->index_map(tdim);
  const auto vertex_map = topology->index_map(0);
  const auto c_to_v = topology->connectivity(tdim, 0);
  if (!cell_map || !vertex_map || !c_to_v)
    throw std::runtime_error("No se pudo construir la conectividad celda-vértice.");

  const auto global_vertices = vertex_map->global_indices();
  const int owned_cells = cell_map->size_local();
  std::vector<std::int64_t> local_cells;
  local_cells.reserve(static_cast<std::size_t>(owned_cells) * 3);
  for (int c = 0; c < owned_cells; ++c)
  {
    const auto vertices = c_to_v->links(c);
    if (vertices.size() != 3)
      throw std::runtime_error("Se encontró una celda que no es triangular.");
    for (const std::int32_t vertex : vertices)
      local_cells.push_back(global_vertices.at(vertex));
  }

  int rank = 0;
  int size = 0;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  const int local_count = static_cast<int>(local_cells.size());
  std::vector<int> counts(size);
  MPI_Gather(&local_count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);

  std::vector<int> offsets(size, 0);
  int total_count = 0;
  if (rank == 0)
  {
    for (int i = 0; i < size; ++i)
    {
      offsets[i] = total_count;
      total_count += counts[i];
    }
  }
  std::vector<std::int64_t> all_cells(rank == 0 ? total_count : 0);
  MPI_Gatherv(local_cells.data(), local_count, MPI_INT64_T, all_cells.data(),
              counts.data(), offsets.data(), MPI_INT64_T, 0, comm);

  int connected = 1;
  if (rank == 0)
  {
    const int number_of_cells = total_count / 3;
    std::vector<int> parent(number_of_cells);
    std::iota(parent.begin(), parent.end(), 0);
    const auto root = [&parent](int cell)
    {
      while (parent[cell] != cell)
      {
        parent[cell] = parent[parent[cell]];
        cell = parent[cell];
      }
      return cell;
    };
    const auto unite = [&parent, &root](int a, int b)
    {
      a = root(a);
      b = root(b);
      if (a != b)
        parent[b] = a;
    };

    std::unordered_map<std::int64_t, int> first_cell;
    for (int cell = 0; cell < number_of_cells; ++cell)
    {
      for (int j = 0; j < 3; ++j)
      {
        const std::int64_t vertex = all_cells[3 * cell + j];
        const auto [iterator, inserted] = first_cell.emplace(vertex, cell);
        if (!inserted)
          unite(cell, iterator->second);
      }
    }

    int components = 0;
    for (int cell = 0; cell < number_of_cells; ++cell)
      components += root(cell) == cell;
    connected = components == 1;
  }
  MPI_Bcast(&connected, 1, MPI_INT, 0, comm);
  return connected == 1;
}
} // namespace

namespace poisson_fem
{

AnnulusMesh load_annulus_mesh(const std::filesystem::path& xdmf_path,
                              MPI_Comm comm)
{
  if (!std::filesystem::is_regular_file(xdmf_path))
    throw std::runtime_error("No existe el archivo XDMF: " + xdmf_path.string());

  dolfinx::fem::CoordinateElement<double> coordinate_element(
      dolfinx::mesh::CellType::triangle, 1);
  dolfinx::io::XDMFFile file(comm, xdmf_path, "r");
  auto mesh = std::make_shared<dolfinx::mesh::Mesh<double>>(
      file.read_mesh(coordinate_element,
                     dolfinx::mesh::GhostMode::shared_facet, "annulus"));

  auto topology = mesh->topology_mutable();
  const int tdim = topology->dim();
  const int fdim = tdim - 1;
  topology->create_entities(fdim);
  topology->create_connectivity(tdim, 0);
  topology->create_connectivity(tdim, fdim);
  topology->create_connectivity(fdim, tdim);
  topology->create_connectivity(fdim, 0);

  auto cell_tags = file.read_meshtags(*mesh, "cell_tags", std::nullopt,
                                      "/Xdmf/Domain");
  auto facet_tags = file.read_meshtags(*mesh, "facet_tags", std::nullopt,
                                       "/Xdmf/Domain");
  file.close();
  return {std::move(mesh), std::move(cell_tags), std::move(facet_tags)};
}

MeshStatistics validate_annulus_mesh(const std::filesystem::path& xdmf_path,
                                     double target_h, MPI_Comm comm)
{
  AnnulusMesh loaded = load_annulus_mesh(xdmf_path, comm);
  auto& mesh = *loaded.mesh;
  auto& cell_tags = loaded.cell_tags;
  auto& facet_tags = loaded.facet_tags;
  auto topology = mesh.topology_mutable();
  const int tdim = topology->dim();
  const int fdim = tdim - 1;
  topology->create_entities(fdim);
  topology->create_connectivity(tdim, 0);
  topology->create_connectivity(tdim, fdim);
  topology->create_connectivity(fdim, tdim);
  topology->create_connectivity(fdim, 0);

  const auto cell_map = topology->index_map(tdim);
  const auto facet_map = topology->index_map(fdim);
  const auto vertex_map = topology->index_map(0);
  if (!cell_map || !facet_map || !vertex_map)
    throw std::runtime_error("La malla no contiene los mapas de índices esperados.");

  MeshStatistics stats;
  stats.target_h = target_h;
  stats.vertices = vertex_map->size_global();
  stats.triangles = cell_map->size_global();
  stats.topological_dimension = tdim;
  stats.geometric_dimension = mesh.geometry().dim();
  stats.exact_area = pi * (outer_radius * outer_radius
                           - inner_radius * inner_radius);

  if (topology->cell_type() != dolfinx::mesh::CellType::triangle
      || mesh.geometry().cmaps().front().degree() != 1 || tdim != 2
      || stats.geometric_dimension != 2)
    throw std::runtime_error("La malla no es triangular lineal 2D/2D.");
  if (cell_tags.dim() != tdim || facet_tags.dim() != fdim)
    throw std::runtime_error("Las dimensiones de MeshTags son incorrectas.");

  const std::int32_t owned_cells = cell_map->size_local();
  const std::int32_t owned_facets = facet_map->size_local();
  stats.inner_facets = sum_int64(
      count_owned_tag(facet_tags, inner_tag, owned_facets), comm);
  stats.outer_facets = sum_int64(
      count_owned_tag(facet_tags, outer_tag, owned_facets), comm);
  const std::int64_t tagged_cells = sum_int64(
      count_owned_tag(cell_tags, domain_tag, owned_cells), comm);

  std::int64_t invalid_cell_tags_local = 0;
  for (std::size_t i = 0; i < cell_tags.indices().size(); ++i)
    invalid_cell_tags_local += cell_tags.indices()[i] < owned_cells
                               && cell_tags.values()[i] != domain_tag;
  std::int64_t invalid_facet_tags_local = 0;
  for (std::size_t i = 0; i < facet_tags.indices().size(); ++i)
    invalid_facet_tags_local += facet_tags.indices()[i] < owned_facets
                                && facet_tags.values()[i] != inner_tag
                                && facet_tags.values()[i] != outer_tag;

  const auto f_to_c = topology->connectivity(fdim, tdim);
  std::int64_t boundary_facets_local = 0;
  for (std::int32_t facet = 0; facet < owned_facets; ++facet)
    boundary_facets_local += f_to_c->num_links(facet) == 1;
  const std::int64_t boundary_facets = sum_int64(boundary_facets_local, comm);

  std::vector<std::int32_t> cells(owned_cells);
  std::iota(cells.begin(), cells.end(), 0);
  const auto [cell_geometry, cell_shape]
      = dolfinx::mesh::entities_to_geometry(mesh, tdim, cells, false);
  if (cell_shape[1] != 3)
    throw std::runtime_error("Las celdas no tienen tres nodos geométricos.");

  const auto coordinates = mesh.geometry().x();
  double local_area = 0.0;
  double local_h_min = std::numeric_limits<double>::infinity();
  double local_h_max = 0.0;
  double local_min_vertex_radius = std::numeric_limits<double>::infinity();
  std::int64_t degenerate_local = 0;
  for (std::int32_t cell = 0; cell < owned_cells; ++cell)
  {
    std::array<std::array<double, 2>, 3> point{};
    for (int i = 0; i < 3; ++i)
    {
      const std::int32_t geometry_index = cell_geometry[3 * cell + i];
      point[i] = {coordinates[3 * geometry_index],
                  coordinates[3 * geometry_index + 1]};
      local_min_vertex_radius
          = std::min(local_min_vertex_radius,
                     std::hypot(point[i][0], point[i][1]));
    }
    const double signed_double_area
        = (point[1][0] - point[0][0]) * (point[2][1] - point[0][1])
          - (point[1][1] - point[0][1]) * (point[2][0] - point[0][0]);
    const double area = 0.5 * std::abs(signed_double_area);
    local_area += area;
    degenerate_local += area <= 1e-14;

    for (int edge = 0; edge < 3; ++edge)
    {
      const auto& a = point[edge];
      const auto& b = point[(edge + 1) % 3];
      const double length = std::hypot(a[0] - b[0], a[1] - b[1]);
      local_h_min = std::min(local_h_min, length);
      local_h_max = std::max(local_h_max, length);
    }
  }
  MPI_Allreduce(&local_h_min, &stats.h_min, 1, MPI_DOUBLE, MPI_MIN, comm);
  MPI_Allreduce(&local_h_max, &stats.h_max, 1, MPI_DOUBLE, MPI_MAX, comm);
  stats.mesh_area = sum_double(local_area, comm);
  stats.absolute_area_error = std::abs(stats.exact_area - stats.mesh_area);
  stats.relative_area_error_percent
      = 100.0 * stats.absolute_area_error / stats.exact_area;

  double global_min_vertex_radius = 0.0;
  MPI_Allreduce(&local_min_vertex_radius, &global_min_vertex_radius, 1,
                MPI_DOUBLE, MPI_MIN, comm);

  double local_inner_radius_error = 0.0;
  double local_outer_radius_error = 0.0;
  for (const auto& [tag, radius] :
       {std::pair{inner_tag, inner_radius}, std::pair{outer_tag, outer_radius}})
  {
    std::vector<std::int32_t> owned_tagged_facets;
    for (const std::int32_t facet : facet_tags.find(tag))
      if (facet < owned_facets)
        owned_tagged_facets.push_back(facet);
    const auto [facet_geometry, facet_shape]
        = dolfinx::mesh::entities_to_geometry(mesh, fdim,
                                              owned_tagged_facets, false);
    if (!owned_tagged_facets.empty() && facet_shape[1] != 2)
      throw std::runtime_error("Una faceta de frontera no es lineal.");
    double& error = tag == inner_tag ? local_inner_radius_error
                                     : local_outer_radius_error;
    for (const std::int32_t geometry_index : facet_geometry)
      error = std::max(error,
                       std::abs(std::hypot(coordinates[3 * geometry_index],
                                           coordinates[3 * geometry_index + 1])
                                - radius));
  }
  double inner_radius_error = 0.0;
  double outer_radius_error = 0.0;
  MPI_Allreduce(&local_inner_radius_error, &inner_radius_error, 1,
                MPI_DOUBLE, MPI_MAX, comm);
  MPI_Allreduce(&local_outer_radius_error, &outer_radius_error, 1,
                MPI_DOUBLE, MPI_MAX, comm);

  stats.connected = globally_connected(mesh, comm);
  stats.euler_characteristic
      = stats.vertices - facet_map->size_global() + stats.triangles;

  const std::int64_t degenerate = sum_int64(degenerate_local, comm);
  const std::int64_t invalid_cell_tags
      = sum_int64(invalid_cell_tags_local, comm);
  const std::int64_t invalid_facet_tags
      = sum_int64(invalid_facet_tags_local, comm);
  if (tagged_cells != stats.triangles || invalid_cell_tags != 0
      || invalid_facet_tags != 0
      || stats.inner_facets + stats.outer_facets != boundary_facets
      || stats.inner_facets == 0 || stats.outer_facets == 0
      || inner_radius_error > 1e-10 || outer_radius_error > 1e-10
      || global_min_vertex_radius < inner_radius - 1e-10
      || degenerate != 0 || !stats.connected
      || stats.euler_characteristic != 0)
    throw std::runtime_error(
        "Falló la validación de etiquetas, radios, conectividad o topología anular.");

  return stats;
}

void print_statistics(const std::filesystem::path& xdmf_path,
                      const MeshStatistics& stats)
{
  std::cout << std::setprecision(12)
            << "\n=== " << xdmf_path.filename().string() << " ===\n"
            << "h objetivo: " << stats.target_h << '\n'
            << "Vértices globales: " << stats.vertices << '\n'
            << "Triángulos globales: " << stats.triangles << '\n'
            << "Dimensión topológica / geométrica: "
            << stats.topological_dimension << " / "
            << stats.geometric_dimension << '\n'
            << "Facetas interiores / exteriores: " << stats.inner_facets
            << " / " << stats.outer_facets << '\n'
            << "h mínimo / máximo efectivo: " << stats.h_min << " / "
            << stats.h_max << '\n'
            << "Área malla / exacta: " << stats.mesh_area << " / "
            << stats.exact_area << '\n'
            << "Error absoluto / relativo (%): "
            << stats.absolute_area_error << " / "
            << stats.relative_area_error_percent << '\n'
            << "Conexa: sí; característica de Euler: "
            << stats.euler_characteristic << '\n'
            << "Etiquetas y agujero central: válidos\n";
}

void write_statistics_csv(const std::filesystem::path& csv_path,
                          const std::vector<MeshStatistics>& statistics)
{
  std::filesystem::create_directories(csv_path.parent_path());
  std::ofstream output(csv_path);
  if (!output)
    throw std::runtime_error("No se pudo crear " + csv_path.string());
  output << "target_h,vertices,triangles,inner_facets,outer_facets,h_min,h_max,"
            "mesh_area,exact_area,absolute_area_error,"
            "relative_area_error_percent\n";
  output << std::setprecision(16);
  for (const MeshStatistics& stats : statistics)
    output << stats.target_h << ',' << stats.vertices << ',' << stats.triangles
           << ',' << stats.inner_facets << ',' << stats.outer_facets << ','
           << stats.h_min << ',' << stats.h_max << ',' << stats.mesh_area
           << ',' << stats.exact_area << ',' << stats.absolute_area_error
           << ',' << stats.relative_area_error_percent << '\n';
}

} // namespace poisson_fem

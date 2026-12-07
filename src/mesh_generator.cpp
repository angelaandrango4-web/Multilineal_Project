#include "mesh_generator.hpp"

#include <dolfinx/fem/CoordinateElement.h>
#include <dolfinx/io/XDMFFile.h>
#include <dolfinx/io/cells.h>
#include <dolfinx/mesh/MeshTags.h>
#include <dolfinx/mesh/Topology.h>
#include <dolfinx/mesh/utils.h>
#include <gmsh.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace
{
class GmshSession
{
public:
  GmshSession() { gmsh::initialize(); }
  ~GmshSession()
  {
    if (gmsh::isInitialized())
      gmsh::finalize();
  }
  GmshSession(const GmshSession&) = delete;
  GmshSession& operator=(const GmshSession&) = delete;
};

std::pair<int, int> classify_boundary_curves(const gmsh::vectorpair& curves)
{
  int inner_curve = -1;
  int outer_curve = -1;
  for (const auto& [dim, tag] : curves)
  {
    if (dim != 1)
      continue;
    double xmin, ymin, zmin, xmax, ymax, zmax;
    gmsh::model::getBoundingBox(dim, tag, xmin, ymin, zmin, xmax, ymax, zmax);
    const double radius = std::max({std::abs(xmin), std::abs(ymin),
                                    std::abs(xmax), std::abs(ymax)});
    if (std::abs(radius - 0.5) < 1e-6)
      inner_curve = tag;
    else if (std::abs(radius - 1.0) < 1e-6)
      outer_curve = tag;
  }
  if (inner_curve < 0 || outer_curve < 0)
    throw std::runtime_error("Gmsh no identificó las dos circunferencias.");
  return {inner_curve, outer_curve};
}
} // namespace

namespace poisson_fem
{

GeneratedMeshInfo generate_annulus_mesh_cpp(
    double target_h, const std::filesystem::path& output_stem, MPI_Comm comm)
{
  int mpi_size = 0;
  MPI_Comm_size(comm, &mpi_size);
  if (mpi_size != 1)
    throw std::runtime_error(
        "La generación Gmsh se ejecuta en serie; la malla exportada sí puede "
        "leerse posteriormente con MPI.");
  if (!(target_h > 0.0) || !std::isfinite(target_h))
    throw std::invalid_argument("El tamaño objetivo h debe ser positivo.");

  std::filesystem::create_directories(output_stem.parent_path());
  GmshSession session;
  gmsh::option::setNumber("General.Terminal", 1);
  gmsh::model::add("annulus");

  const int outer_disk = gmsh::model::occ::addDisk(0, 0, 0, 1.0, 1.0);
  const int inner_disk = gmsh::model::occ::addDisk(0, 0, 0, 0.5, 0.5);
  gmsh::vectorpair annulus;
  std::vector<gmsh::vectorpair> entity_map;
  gmsh::model::occ::cut({{2, outer_disk}}, {{2, inner_disk}}, annulus,
                        entity_map, -1, true, true);
  gmsh::model::occ::synchronize();
  if (annulus.size() != 1 || annulus.front().first != 2)
    throw std::runtime_error("La diferencia booleana no produjo una superficie.");
  const int surface = annulus.front().second;

  gmsh::vectorpair boundary;
  gmsh::model::getBoundary({{2, surface}}, boundary, true, false, false);
  const auto [inner_curve, outer_curve] = classify_boundary_curves(boundary);
  gmsh::model::addPhysicalGroup(1, {inner_curve}, 1, "inner_boundary");
  gmsh::model::addPhysicalGroup(1, {outer_curve}, 2, "outer_boundary");
  gmsh::model::addPhysicalGroup(2, {surface}, 3, "annular_domain");

  const int angular_nodes
      = static_cast<int>(std::ceil(2.0 * std::numbers::pi / target_h)) + 1;
  gmsh::model::mesh::setTransfiniteCurve(inner_curve, angular_nodes);
  gmsh::model::mesh::setTransfiniteCurve(outer_curve, angular_nodes);
  gmsh::option::setNumber("Mesh.ElementOrder", 1);
  gmsh::option::setNumber("Mesh.MshFileVersion", 4.1);
  gmsh::option::setNumber("Mesh.MeshSizeFromPoints", 0);
  gmsh::option::setNumber("Mesh.MeshSizeFromCurvature", 0);
  gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
  gmsh::option::setNumber("Mesh.MeshSizeMin", target_h);
  gmsh::option::setNumber("Mesh.MeshSizeMax", target_h);
  gmsh::option::setNumber("Mesh.Algorithm", 6);
  gmsh::model::mesh::generate(2);
  gmsh::write(output_stem.string() + ".msh");

  std::vector<std::size_t> node_tags;
  std::vector<double> node_coordinates;
  std::vector<double> parametric_coordinates;
  gmsh::model::mesh::getNodes(node_tags, node_coordinates,
                              parametric_coordinates, -1, -1, false, false);
  if (node_coordinates.size() != 3 * node_tags.size())
    throw std::runtime_error("Gmsh devolvió coordenadas inconsistentes.");

  std::unordered_map<std::size_t, std::int64_t> node_to_index;
  node_to_index.reserve(node_tags.size());
  std::vector<double> x(2 * node_tags.size());
  for (std::size_t i = 0; i < node_tags.size(); ++i)
  {
    node_to_index.emplace(node_tags[i], static_cast<std::int64_t>(i));
    x[2 * i] = node_coordinates[3 * i];
    x[2 * i + 1] = node_coordinates[3 * i + 1];
  }

  std::vector<int> element_types;
  std::vector<std::vector<std::size_t>> element_tags;
  std::vector<std::vector<std::size_t>> element_nodes;
  gmsh::model::mesh::getElements(element_types, element_tags, element_nodes,
                                 2, surface);
  const auto triangle_type = std::ranges::find(element_types, 2);
  if (triangle_type == element_types.end())
    throw std::runtime_error("Gmsh no generó triángulos lineales tipo 2.");
  const std::size_t type_index
      = std::distance(element_types.begin(), triangle_type);
  const auto& gmsh_cells = element_nodes.at(type_index);
  if (gmsh_cells.size() % 3 != 0)
    throw std::runtime_error("Conectividad triangular Gmsh inconsistente.");

  std::vector<std::int64_t> raw_cells(gmsh_cells.size());
  std::ranges::transform(gmsh_cells, raw_cells.begin(),
                         [&node_to_index](std::size_t tag)
                         { return node_to_index.at(tag); });
  const std::vector<std::uint16_t> permutation
      = dolfinx::io::cells::perm_gmsh(dolfinx::mesh::CellType::triangle, 3);
  std::vector<std::int64_t> cells = dolfinx::io::cells::apply_permutation(
      raw_cells, {raw_cells.size() / 3, 3}, permutation);

  dolfinx::fem::CoordinateElement<double> coordinate_element(
      dolfinx::mesh::CellType::triangle, 1);
  auto mesh = dolfinx::mesh::create_mesh(
      comm, std::span<const std::int64_t>(cells), coordinate_element, x,
      {node_tags.size(), 2}, dolfinx::mesh::GhostMode::shared_facet);
  mesh.name = "annulus";
  auto topology = mesh.topology_mutable();
  topology->create_entities(1);
  topology->create_connectivity(1, 2);
  topology->create_connectivity(2, 1);

  auto radial_marker = [](double radius)
  {
    return [radius](auto points)
    {
      std::vector<std::int8_t> marker(points.extent(1), false);
      for (std::size_t p = 0; p < points.extent(1); ++p)
        marker[p] = std::abs(std::hypot(points(0, p), points(1, p)) - radius)
                    < 1e-10;
      return marker;
    };
  };
  std::vector<std::int32_t> inner_facets
      = dolfinx::mesh::locate_entities_boundary(mesh, 1, radial_marker(0.5));
  std::vector<std::int32_t> outer_facets
      = dolfinx::mesh::locate_entities_boundary(mesh, 1, radial_marker(1.0));
  std::vector<std::pair<std::int32_t, std::int32_t>> tagged_facets;
  tagged_facets.reserve(inner_facets.size() + outer_facets.size());
  for (std::int32_t facet : inner_facets)
    tagged_facets.emplace_back(facet, 1);
  for (std::int32_t facet : outer_facets)
    tagged_facets.emplace_back(facet, 2);
  std::ranges::sort(tagged_facets);
  std::vector<std::int32_t> facet_indices;
  std::vector<std::int32_t> facet_values;
  for (const auto& [facet, value] : tagged_facets)
  {
    facet_indices.push_back(facet);
    facet_values.push_back(value);
  }
  dolfinx::mesh::MeshTags<std::int32_t> facet_tags(
      topology, 1, std::move(facet_indices), std::move(facet_values));
  facet_tags.name = "facet_tags";

  const auto cell_map = topology->index_map(2);
  std::vector<std::int32_t> cell_indices(cell_map->size_local());
  std::iota(cell_indices.begin(), cell_indices.end(), 0);
  std::vector<std::int32_t> cell_values(cell_indices.size(), 3);
  dolfinx::mesh::MeshTags<std::int32_t> cell_tags(
      topology, 2, std::move(cell_indices), std::move(cell_values));
  cell_tags.name = "cell_tags";

  dolfinx::io::XDMFFile xdmf(comm, output_stem.string() + ".xdmf", "w");
  xdmf.write_mesh(mesh);
  xdmf.write_meshtags(cell_tags, mesh.geometry(),
                      "/Xdmf/Domain/Grid/Geometry");
  xdmf.write_meshtags(facet_tags, mesh.geometry(),
                      "/Xdmf/Domain/Grid/Geometry");
  xdmf.close();

  return {mesh.geometry().index_map()->size_global(), cell_map->size_global(),
          static_cast<std::int64_t>(inner_facets.size()),
          static_cast<std::int64_t>(outer_facets.size())};
}

} // namespace poisson_fem

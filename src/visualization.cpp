#include "visualization.hpp"

#include <dolfinx/geometry/BoundingBoxTree.h>
#include <dolfinx/geometry/utils.h>
#include <dolfinx/io/XDMFFile.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
std::shared_ptr<dolfinx::fem::Function<PetscScalar>> make_field(
    const poisson_fem::P1Space& p1, std::string name,
    std::span<const PetscScalar> values)
{
  auto field
      = std::make_shared<dolfinx::fem::Function<PetscScalar>>(p1.space);
  if (field->x()->array().size() != values.size())
    throw std::runtime_error("Tamaño nodal incompatible al crear " + name);
  std::ranges::copy(values, field->x()->array().begin());
  field->x()->scatter_fwd();
  field->name = std::move(name);
  return field;
}

std::pair<std::size_t, std::size_t> write_radial_profile(
    const dolfinx::mesh::Mesh<double>& mesh,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution,
    const std::filesystem::path& csv_path, std::size_t number_of_points)
{
  if (number_of_points < 2)
    throw std::invalid_argument("El perfil radial requiere al menos dos puntos.");
  int mpi_size = 0;
  MPI_Comm_size(mesh.comm(), &mpi_size);
  if (mpi_size != 1)
    throw std::runtime_error(
        "La exportación del perfil radial se ejecuta actualmente en serie.");

  std::vector<double> points(3 * number_of_points, 0.0);
  for (std::size_t i = 0; i < number_of_points; ++i)
    points[3 * i]
        = 0.5 + 0.5 * static_cast<double>(i) / (number_of_points - 1);

  const int tdim = mesh.topology()->dim();
  dolfinx::geometry::BoundingBoxTree<double> tree(mesh, tdim, 1.0e-12);
  const std::span<const double> point_span(points);
  const auto candidates
      = dolfinx::geometry::compute_collisions(tree, point_span);
  const auto collisions
      = dolfinx::geometry::compute_colliding_cells(mesh, candidates,
                                                   point_span);
  std::vector<std::int32_t> cells(number_of_points, -1);
  for (std::size_t i = 0; i < number_of_points; ++i)
  {
    const auto links = collisions.links(i);
    if (!links.empty())
      cells[i] = links.front();
  }

  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<PetscScalar> numerical_values(number_of_points, nan);
  numerical_solution.eval(points, {number_of_points, 3}, cells,
                          numerical_values, {number_of_points, 1}, 1.0e-10,
                          10);

  std::filesystem::create_directories(csv_path.parent_path());
  std::ofstream csv(csv_path);
  if (!csv)
    throw std::runtime_error("No se pudo crear " + csv_path.string());
  csv << "r,u_numerical,u_exact,absolute_error\n"
      << std::setprecision(16);
  std::size_t evaluable = 0;
  for (std::size_t i = 0; i < number_of_points; ++i)
  {
    const double radius = points[3 * i];
    const double exact = poisson_fem::exact_value(radius, 0.0);
    csv << radius << ',';
    if (cells[i] >= 0 && std::isfinite(numerical_values[i]))
    {
      csv << numerical_values[i] << ',' << exact << ','
          << std::abs(exact - numerical_values[i]) << '\n';
      ++evaluable;
    }
    else
      csv << "nan," << exact << ",nan\n";
  }
  return {number_of_points, evaluable};
}
} // namespace

namespace poisson_fem
{

ExportResult export_visualization_results(
    const AnnulusMesh& annulus, const P1Space& p1,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution,
    const NodalErrors& nodal_errors,
    const std::filesystem::path& visualization_directory,
    const std::filesystem::path& profile_csv_path,
    std::size_t profile_points)
{
  if (!annulus.mesh || !p1.space)
    throw std::invalid_argument("Malla o espacio P1 nulos al exportar.");
  const auto numerical_values = numerical_solution.x()->array();
  if (nodal_errors.exact_values.size() != numerical_values.size()
      || nodal_errors.absolute_errors.size() != numerical_values.size())
    throw std::invalid_argument("Los campos nodales tienen tamaños incompatibles.");

  std::vector<PetscScalar> exact(nodal_errors.exact_values.begin(),
                                 nodal_errors.exact_values.end());
  std::vector<PetscScalar> absolute(nodal_errors.absolute_errors.begin(),
                                    nodal_errors.absolute_errors.end());
  std::vector<PetscScalar> signed_error(numerical_values.size());
  for (std::size_t i = 0; i < signed_error.size(); ++i)
    signed_error[i] = exact[i] - numerical_values[i];

  auto u_numerical
      = make_field(p1, "u_numerical", numerical_values);
  auto u_exact = make_field(p1, "u_exact", exact);
  auto absolute_error = make_field(p1, "absolute_error", absolute);
  auto signed_error_field
      = make_field(p1, "signed_error", signed_error);

  std::filesystem::create_directories(visualization_directory);
  const std::filesystem::path xdmf_path
      = visualization_directory / "poisson_fields.xdmf";
  dolfinx::io::XDMFFile output(annulus.mesh->comm(), xdmf_path, "w");
  output.write_mesh(*annulus.mesh);
  output.write_meshtags(annulus.cell_tags, annulus.mesh->geometry(),
                        "/Xdmf/Domain/Grid/Geometry");
  output.write_meshtags(annulus.facet_tags, annulus.mesh->geometry(),
                        "/Xdmf/Domain/Grid/Geometry");
  output.write_function(*u_numerical, 0.0);
  output.write_function(*u_exact, 0.0);
  output.write_function(*absolute_error, 0.0);
  output.write_function(*signed_error_field, 0.0);
  output.close();

  const auto [total_points, evaluable_points] = write_radial_profile(
      *annulus.mesh, numerical_solution, profile_csv_path, profile_points);
  return {xdmf_path, profile_csv_path, total_points, evaluable_points};
}

} // namespace poisson_fem

#include "exact_solution.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace poisson_fem
{

double exact_value(double x, double y)
{
  const double r2 = x * x + y * y;
  return (r2 - 0.25) * (1.0 - r2);
}

std::array<double, 2> exact_gradient(double x, double y)
{
  const double factor = 2.5 - 4.0 * (x * x + y * y);
  return {x * factor, y * factor};
}

NodalErrors compute_nodal_errors(
    const P1Space& p1,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution)
{
  if (!p1.space)
    throw std::invalid_argument("El espacio P1 no puede ser nulo.");
  const std::vector<double> coordinates
      = p1.space->tabulate_dof_coordinates(false);
  const auto values = numerical_solution.x()->array();
  if (coordinates.size() != 3 * values.size())
    throw std::runtime_error("Coordenadas y valores nodales incompatibles.");

  NodalErrors result;
  result.exact_values.resize(values.size());
  result.absolute_errors.resize(values.size());
  const std::int32_t owned
      = p1.space->dofmap()->index_map->size_local()
        * p1.space->dofmap()->index_map_bs();
  double local_maximum = 0.0;
  for (std::size_t i = 0; i < values.size(); ++i)
  {
    result.exact_values[i]
        = exact_value(coordinates[3 * i], coordinates[3 * i + 1]);
    result.absolute_errors[i]
        = std::abs(values[i] - result.exact_values[i]);
    if (i < static_cast<std::size_t>(owned))
      local_maximum = std::max(local_maximum, result.absolute_errors[i]);
  }
  MPI_Allreduce(&local_maximum, &result.maximum, 1, MPI_DOUBLE, MPI_MAX,
                p1.space->mesh()->comm());
  return result;
}

} // namespace poisson_fem

#include "error_analysis.hpp"

#include "exact_solution.hpp"

#include <basix/finite-element.h>
#include <basix/indexing.h>
#include <basix/mdspan.hpp>
#include <basix/quadrature.h>

#include <array>
#include <cmath>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace poisson_fem
{

ErrorNorms compute_error_norms(
    const P1Space& p1,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution,
    int quadrature_degree)
{
  if (!p1.space || quadrature_degree < 8)
    throw std::invalid_argument(
        "El análisis requiere un espacio P1 y cuadratura de grado >= 8.");

  const auto rule = basix::quadrature::get_default_rule(
      basix::cell::type::triangle, quadrature_degree);
  auto [points, weights] = basix::quadrature::make_quadrature<double>(
      rule, basix::cell::type::triangle, basix::polyset::type::standard,
      quadrature_degree);
  basix::md::mdspan<const double,
                    basix::md::dextents<std::size_t, 2>> X(
      points.data(), weights.size(), 2);
  basix::FiniteElement<double> element = basix::create_element<double>(
      basix::element::family::P, basix::cell::type::triangle, 1,
      basix::element::lagrange_variant::unset,
      basix::element::dpc_variant::unset, false);
  const auto tab_shape = element.tabulate_shape(1, weights.size());
  std::vector<double> tabulated(
      std::accumulate(tab_shape.begin(), tab_shape.end(), std::size_t(1),
                      std::multiplies<>()));
  basix::md::mdspan<double,
                    basix::md::dextents<std::size_t, 4>> basis(
      tabulated.data(), tab_shape);
  element.tabulate(1, X, basis);

  const auto mesh = p1.space->mesh();
  const auto cell_map = mesh->topology()->index_map(mesh->topology()->dim());
  const std::int32_t local_cells = cell_map->size_local();
  const auto geometry_dofmap = mesh->geometry().dofmaps().front();
  const auto geometry_x = mesh->geometry().x();
  const auto function_dofmap = p1.space->dofmap()->map();
  const auto coefficients = numerical_solution.x()->array();
  if (geometry_dofmap.extent(1) != 3 || function_dofmap.extent(1) != 3)
    throw std::runtime_error("Se esperaban triángulos lineales P1.");

  double local_l2_squared = 0.0;
  double local_h1_semi_squared = 0.0;
  for (std::int32_t cell = 0; cell < local_cells; ++cell)
  {
    std::array<double, 3> x{};
    std::array<double, 3> y{};
    std::array<double, 3> u{};
    for (std::size_t i = 0; i < 3; ++i)
    {
      const std::int32_t geometry_dof = geometry_dofmap(cell, i);
      x[i] = geometry_x[3 * geometry_dof];
      y[i] = geometry_x[3 * geometry_dof + 1];
      u[i] = coefficients[function_dofmap(cell, i)];
    }
    const double j00 = x[1] - x[0];
    const double j01 = x[2] - x[0];
    const double j10 = y[1] - y[0];
    const double j11 = y[2] - y[0];
    const double det_j = j00 * j11 - j01 * j10;
    const double abs_det_j = std::abs(det_j);
    if (abs_det_j <= 1.0e-15)
      throw std::runtime_error("Triángulo degenerado al calcular errores.");

    std::array<std::array<double, 2>, 3> physical_gradients{};
    for (std::size_t i = 0; i < 3; ++i)
    {
      const double dxi = basis(basix::indexing::idx(1, 0), 0, i, 0);
      const double deta = basis(basix::indexing::idx(0, 1), 0, i, 0);
      physical_gradients[i][0] = (j11 * dxi - j10 * deta) / det_j;
      physical_gradients[i][1] = (-j01 * dxi + j00 * deta) / det_j;
    }
    std::array<double, 2> numerical_gradient{};
    for (std::size_t i = 0; i < 3; ++i)
    {
      numerical_gradient[0] += u[i] * physical_gradients[i][0];
      numerical_gradient[1] += u[i] * physical_gradients[i][1];
    }

    for (std::size_t q = 0; q < weights.size(); ++q)
    {
      const double xi = points[2 * q];
      const double eta = points[2 * q + 1];
      const double physical_x = x[0] + j00 * xi + j01 * eta;
      const double physical_y = y[0] + j10 * xi + j11 * eta;
      double numerical_value = 0.0;
      for (std::size_t i = 0; i < 3; ++i)
        numerical_value += u[i] * basis(0, q, i, 0);
      const double value_error
          = numerical_value - exact_value(physical_x, physical_y);
      const auto exact_grad = exact_gradient(physical_x, physical_y);
      const double gradient_error_x
          = numerical_gradient[0] - exact_grad[0];
      const double gradient_error_y
          = numerical_gradient[1] - exact_grad[1];
      local_l2_squared
          += abs_det_j * weights[q] * value_error * value_error;
      local_h1_semi_squared
          += abs_det_j * weights[q]
             * (gradient_error_x * gradient_error_x
                + gradient_error_y * gradient_error_y);
    }
  }

  std::array<double, 2> local{local_l2_squared, local_h1_semi_squared};
  std::array<double, 2> global{};
  MPI_Allreduce(local.data(), global.data(), 2, MPI_DOUBLE, MPI_SUM,
                mesh->comm());
  ErrorNorms result;
  result.l2 = std::sqrt(global[0]);
  result.h1_seminorm = std::sqrt(global[1]);
  result.h1 = std::sqrt(global[0] + global[1]);
  result.quadrature_degree = quadrature_degree;
  return result;
}

} // namespace poisson_fem

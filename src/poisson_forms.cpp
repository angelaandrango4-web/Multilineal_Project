#include "poisson_forms.hpp"

#include <basix/finite-element.h>
#include <basix/mdspan.hpp>
#include <basix/quadrature.h>
#include <dolfinx/fem/Form.h>
#include <dolfinx/fem/Function.h>

#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

namespace poisson_fem
{

PoissonForms create_poisson_forms(const P1Space& p1)
{
  using T = PetscScalar;
  if (!p1.space)
    throw std::invalid_argument("El espacio P1 no puede ser nulo.");

  auto mesh = p1.space->mesh();
  const auto cell_map = mesh->topology()->index_map(2);
  std::vector<std::int32_t> cells(cell_map->size_local());
  std::iota(cells.begin(), cells.end(), 0);

  // Cuadratura Basix exacta para el integrando cúbico f*N_i.
  constexpr int quadrature_degree = 3;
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
  const auto tab_shape = element.tabulate_shape(0, weights.size());
  std::vector<double> tabulated(
      std::accumulate(tab_shape.begin(), tab_shape.end(), std::size_t(1),
                      std::multiplies<>()));
  basix::md::mdspan<double,
                    basix::md::dextents<std::size_t, 4>> basis(
      tabulated.data(), tab_shape);
  element.tabulate(0, X, basis);
  std::vector<double> phi(weights.size() * 3);
  for (std::size_t q = 0; q < weights.size(); ++q)
    for (std::size_t i = 0; i < 3; ++i)
      phi[3 * q + i] = basis(0, q, i, 0);

  auto stiffness_kernel
      = [](T* A, const T*, const T*, const double* x, const int*,
           const std::uint8_t*, void*)
  {
    const double x0 = x[0], y0 = x[1];
    const double x1 = x[3], y1 = x[4];
    const double x2 = x[6], y2 = x[7];
    const double detJ
        = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    if (std::abs(detJ) <= 1e-15)
      throw std::runtime_error("Triángulo degenerado en kernel de rigidez.");
    const double area = 0.5 * std::abs(detJ);
    const std::array<std::array<double, 2>, 3> gradients = {{
        {{(y1 - y2) / detJ, (x2 - x1) / detJ}},
        {{(y2 - y0) / detJ, (x0 - x2) / detJ}},
        {{(y0 - y1) / detJ, (x1 - x0) / detJ}},
    }};
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        A[3 * i + j]
            = area * (gradients[i][0] * gradients[j][0]
                      + gradients[i][1] * gradients[j][1]);
  };

  auto load_kernel
      = [points = std::move(points), weights = std::move(weights),
         phi = std::move(phi)](T* b, const T*, const T*, const double* x,
                               const int*, const std::uint8_t*, void*)
  {
    const double x0 = x[0], y0 = x[1];
    const double x1 = x[3], y1 = x[4];
    const double x2 = x[6], y2 = x[7];
    const double detJ = std::abs(
        (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0));
    std::ranges::fill(std::span<T, 3>(b, 3), T(0));
    for (std::size_t q = 0; q < weights.size(); ++q)
    {
      const double xi = points[2 * q];
      const double eta = points[2 * q + 1];
      const double physical_x = x0 + (x1 - x0) * xi + (x2 - x0) * eta;
      const double physical_y = y0 + (y1 - y0) * xi + (y2 - y0) * eta;
      const double source
          = 16.0 * (physical_x * physical_x + physical_y * physical_y) - 5.0;
      for (std::size_t i = 0; i < 3; ++i)
        b[i] += detJ * weights[q] * source * phi[3 * q + i];
    }
  };

  std::map bilinear_integrals{
      std::pair{std::tuple{dolfinx::fem::IntegralType::cell, 0, 0},
                dolfinx::fem::integral_data<T>(stiffness_kernel, cells,
                                               std::vector<int>{})}};
  std::map linear_integrals{
      std::pair{std::tuple{dolfinx::fem::IntegralType::cell, 0, 0},
                dolfinx::fem::integral_data<T>(load_kernel, cells,
                                               std::vector<int>{})}};

  dolfinx::fem::Form<T> a({p1.space, p1.space}, bilinear_integrals, mesh,
                           {}, {}, false, {});
  dolfinx::fem::Form<T> L({p1.space}, linear_integrals, mesh, {}, {}, false,
                           {});
  return {std::move(a), std::move(L)};
}

} // namespace poisson_fem

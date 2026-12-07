#include "function_space.hpp"

#include <basix/finite-element.h>
#include <dolfinx/fem/FiniteElement.h>
#include <dolfinx/fem/utils.h>

#include <stdexcept>

namespace poisson_fem
{

P1Space create_p1_space(
    const std::shared_ptr<dolfinx::mesh::Mesh<double>>& mesh)
{
  if (!mesh)
    throw std::invalid_argument("La malla del espacio P1 no puede ser nula.");

  auto basix_element = basix::create_element<double>(
      basix::element::family::P, basix::cell::type::triangle, 1,
      basix::element::lagrange_variant::unset,
      basix::element::dpc_variant::unset, false);
  auto finite_element = std::make_shared<dolfinx::fem::FiniteElement<double>>(
      basix_element);
  auto V = std::make_shared<dolfinx::fem::FunctionSpace<double>>(
      dolfinx::fem::create_functionspace<double>(mesh, finite_element));

  const auto dofmap = V->dofmap();
  const auto index_map = dofmap->index_map;
  if (!index_map || dofmap->index_map_bs() != 1)
    throw std::runtime_error("El espacio escalar P1 no tiene el mapa esperado.");

  return {std::move(V), index_map->size_global() * dofmap->index_map_bs()};
}

} // namespace poisson_fem

#include "boundary_conditions.hpp"

#include <dolfinx/fem/DirichletBC.h>

#include <algorithm>
#include <functional>
#include <stdexcept>

namespace
{
std::int64_t count_owned_dofs(const std::vector<std::int32_t>& dofs,
                              std::int32_t owned, MPI_Comm comm)
{
  std::int64_t local = std::ranges::count_if(
      dofs, [owned](std::int32_t dof) { return dof < owned; });
  std::int64_t global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT64_T, MPI_SUM, comm);
  return global;
}
} // namespace

namespace poisson_fem
{

BoundaryConditions create_homogeneous_boundary_conditions(
    const P1Space& p1,
    const dolfinx::mesh::MeshTags<std::int32_t>& facet_tags)
{
  constexpr std::int32_t inner_tag = 1;
  constexpr std::int32_t outer_tag = 2;
  if (!p1.space || facet_tags.dim() != 1)
    throw std::invalid_argument("Espacio P1 o etiquetas de faceta inválidos.");

  auto topology = p1.space->mesh()->topology_mutable();
  std::vector<std::int32_t> inner_facets = facet_tags.find(inner_tag);
  std::vector<std::int32_t> outer_facets = facet_tags.find(outer_tag);
  std::vector<std::int32_t> inner_dofs
      = dolfinx::fem::locate_dofs_topological(
          *topology, *p1.space->dofmap(), facet_tags.dim(), inner_facets);
  std::vector<std::int32_t> outer_dofs
      = dolfinx::fem::locate_dofs_topological(
          *topology, *p1.space->dofmap(), facet_tags.dim(), outer_facets);

  std::vector<std::int32_t> all_dofs = inner_dofs;
  all_dofs.insert(all_dofs.end(), outer_dofs.begin(), outer_dofs.end());
  std::ranges::sort(all_dofs);
  all_dofs.erase(std::unique(all_dofs.begin(), all_dofs.end()), all_dofs.end());

  const auto dofmap = p1.space->dofmap();
  const std::int32_t owned
      = dofmap->index_map->size_local() * dofmap->index_map_bs();
  const MPI_Comm comm = p1.space->mesh()->comm();

  BoundaryConditions result;
  result.inner_dofs = count_owned_dofs(inner_dofs, owned, comm);
  result.outer_dofs = count_owned_dofs(outer_dofs, owned, comm);
  result.constrained_dofs = count_owned_dofs(all_dofs, owned, comm);
  result.free_dofs = p1.total_dofs - result.constrained_dofs;
  result.conditions.emplace_back(PetscScalar(0), inner_dofs, p1.space);
  result.conditions.emplace_back(PetscScalar(0), outer_dofs, p1.space);

  if (result.inner_dofs == 0 || result.outer_dofs == 0
      || result.constrained_dofs > p1.total_dofs)
    throw std::runtime_error("No se localizaron correctamente los DOFs de frontera.");
  return result;
}

} // namespace poisson_fem

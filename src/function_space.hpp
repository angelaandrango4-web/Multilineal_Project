#pragma once

#include <dolfinx/fem/FunctionSpace.h>
#include <dolfinx/mesh/Mesh.h>

#include <cstdint>
#include <memory>

namespace poisson_fem
{

struct P1Space
{
  std::shared_ptr<dolfinx::fem::FunctionSpace<double>> space;
  std::int64_t total_dofs = 0;
};

P1Space create_p1_space(
    const std::shared_ptr<dolfinx::mesh::Mesh<double>>& mesh);

} // namespace poisson_fem

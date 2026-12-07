#pragma once

#include "function_space.hpp"

#include <dolfinx/fem/Function.h>
#include <petscsystypes.h>

namespace poisson_fem
{

struct ErrorNorms
{
  double l2 = 0.0;
  double h1_seminorm = 0.0;
  double h1 = 0.0;
  int quadrature_degree = 0;
};

ErrorNorms compute_error_norms(
    const P1Space& p1,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution,
    int quadrature_degree = 8);

} // namespace poisson_fem

#pragma once

#include "function_space.hpp"

#include <dolfinx/fem/Function.h>
#include <petscsystypes.h>

#include <array>
#include <vector>

namespace poisson_fem
{

double exact_value(double x, double y);
std::array<double, 2> exact_gradient(double x, double y);

struct NodalErrors
{
  std::vector<double> exact_values;
  std::vector<double> absolute_errors;
  double maximum = 0.0;
};

NodalErrors compute_nodal_errors(
    const P1Space& p1,
    const dolfinx::fem::Function<PetscScalar>& numerical_solution);

} // namespace poisson_fem

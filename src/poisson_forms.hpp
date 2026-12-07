#pragma once

#include "function_space.hpp"

#include <dolfinx/fem/Form.h>
#include <petscsystypes.h>

namespace poisson_fem
{

struct PoissonForms
{
  dolfinx::fem::Form<PetscScalar> bilinear;
  dolfinx::fem::Form<PetscScalar> linear;
};

PoissonForms create_poisson_forms(const P1Space& p1);

} // namespace poisson_fem

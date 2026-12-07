#include "assembler.hpp"

#include "poisson_forms.hpp"

#include <dolfinx/fem/assembler.h>
#include <dolfinx/fem/petsc.h>
#include <dolfinx/la/Vector.h>
#include <dolfinx/la/petsc.h>
#include <petscmat.h>
#include <petscvec.h>
#include <petscviewer.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace
{
void check_petsc(PetscErrorCode code, const char* operation)
{
  if (code != PETSC_SUCCESS)
    throw std::runtime_error(std::string("PETSc falló en ") + operation
                             + " con código " + std::to_string(code));
}

std::pair<double, double> compare_with_reference(
    Mat matrix, Vec vector, const std::filesystem::path& prefix,
    MPI_Comm comm)
{
  const std::string matrix_path = prefix.string() + "_K.dat";
  const std::string vector_path = prefix.string() + "_F.dat";
  if (!std::filesystem::is_regular_file(matrix_path)
      || !std::filesystem::is_regular_file(vector_path))
    throw std::runtime_error("No existen los archivos PETSc de referencia.");

  PetscViewer viewer = nullptr;
  Mat reference_matrix = nullptr;
  Mat difference_matrix = nullptr;
  Vec reference_vector = nullptr;
  Vec difference_vector = nullptr;

  check_petsc(MatCreate(comm, &reference_matrix), "MatCreate(reference)");
  check_petsc(MatSetFromOptions(reference_matrix),
              "MatSetFromOptions(reference)");
  check_petsc(PetscViewerBinaryOpen(comm, matrix_path.c_str(), FILE_MODE_READ,
                                    &viewer),
              "PetscViewerBinaryOpen(reference K)");
  check_petsc(MatLoad(reference_matrix, viewer), "MatLoad(reference K)");
  check_petsc(PetscViewerDestroy(&viewer), "PetscViewerDestroy(reference K)");
  check_petsc(MatDuplicate(matrix, MAT_COPY_VALUES, &difference_matrix),
              "MatDuplicate(K)");
  check_petsc(MatAXPY(difference_matrix, -1.0, reference_matrix,
                      DIFFERENT_NONZERO_PATTERN),
              "MatAXPY(K-reference)");
  PetscReal matrix_norm = 0.0;
  check_petsc(MatNorm(difference_matrix, NORM_FROBENIUS, &matrix_norm),
              "MatNorm(K-reference)");

  check_petsc(VecCreate(comm, &reference_vector), "VecCreate(reference)");
  check_petsc(VecSetFromOptions(reference_vector),
              "VecSetFromOptions(reference)");
  check_petsc(PetscViewerBinaryOpen(comm, vector_path.c_str(), FILE_MODE_READ,
                                    &viewer),
              "PetscViewerBinaryOpen(reference F)");
  check_petsc(VecLoad(reference_vector, viewer), "VecLoad(reference F)");
  check_petsc(PetscViewerDestroy(&viewer), "PetscViewerDestroy(reference F)");
  check_petsc(VecDuplicate(vector, &difference_vector), "VecDuplicate(F)");
  check_petsc(VecCopy(vector, difference_vector), "VecCopy(F)");
  check_petsc(VecAXPY(difference_vector, -1.0, reference_vector),
              "VecAXPY(F-reference)");
  PetscReal vector_norm = 0.0;
  check_petsc(VecNorm(difference_vector, NORM_2, &vector_norm),
              "VecNorm(F-reference)");

  MatDestroy(&difference_matrix);
  MatDestroy(&reference_matrix);
  VecDestroy(&difference_vector);
  VecDestroy(&reference_vector);
  return {matrix_norm, vector_norm};
}
} // namespace

namespace poisson_fem
{

AssembledSystem::AssembledSystem(dolfinx::la::petsc::Matrix&& matrix,
                                 dolfinx::la::Vector<PetscScalar>&& rhs,
                                 AlgebraicSystemInfo info)
    : matrix(std::move(matrix)), rhs(std::move(rhs)), info(info)
{
}

AssembledSystem assemble_poisson_system(
    const P1Space& p1, const BoundaryConditions& boundary_conditions,
    const std::optional<std::filesystem::path>& reference_prefix)
{
  using T = PetscScalar;
  if (!p1.space || boundary_conditions.conditions.empty())
    throw std::invalid_argument("No se puede ensamblar sin espacio P1 y BCs.");

  PoissonForms forms = create_poisson_forms(p1);
  auto& a = forms.bilinear;
  auto& L = forms.linear;
  dolfinx::la::petsc::Matrix A(
      dolfinx::fem::petsc::create_matrix(a), false);
  dolfinx::la::Vector<T> b(
      L.function_spaces()[0]->dofmap()->index_map,
      L.function_spaces()[0]->dofmap()->index_map_bs());

  std::vector<std::reference_wrapper<
      const dolfinx::fem::DirichletBC<T>>> bc_refs;
  for (const auto& bc : boundary_conditions.conditions)
    bc_refs.emplace_back(std::cref(bc));

  check_petsc(MatZeroEntries(A.mat()), "MatZeroEntries");
  dolfinx::fem::assemble_matrix(
      dolfinx::la::petsc::Matrix::set_block_fn(A.mat(), ADD_VALUES), a,
      bc_refs);
  check_petsc(MatAssemblyBegin(A.mat(), MAT_FLUSH_ASSEMBLY),
              "MatAssemblyBegin(MAT_FLUSH_ASSEMBLY)");
  check_petsc(MatAssemblyEnd(A.mat(), MAT_FLUSH_ASSEMBLY),
              "MatAssemblyEnd(MAT_FLUSH_ASSEMBLY)");
  dolfinx::fem::set_diagonal<T>(
      dolfinx::la::petsc::Matrix::set_fn(A.mat(), INSERT_VALUES), *p1.space,
      bc_refs);
  check_petsc(MatAssemblyBegin(A.mat(), MAT_FINAL_ASSEMBLY),
              "MatAssemblyBegin(MAT_FINAL_ASSEMBLY)");
  check_petsc(MatAssemblyEnd(A.mat(), MAT_FINAL_ASSEMBLY),
              "MatAssemblyEnd(MAT_FINAL_ASSEMBLY)");

  std::ranges::fill(b.array(), T(0));
  dolfinx::fem::assemble_vector(b.array(), L);
  std::vector<std::optional<std::reference_wrapper<
      const dolfinx::fem::Form<T>>>> form_refs{std::cref(a)};
  std::vector<std::vector<std::reference_wrapper<
      const dolfinx::fem::DirichletBC<T>>>> bcs_by_form{bc_refs};
  dolfinx::fem::apply_lifting(b.array(), std::move(form_refs), bcs_by_form,
                              {}, T(1));
  b.scatter_rev(std::plus<T>());
  for (const auto& bc : boundary_conditions.conditions)
    bc.set(b.array(), std::nullopt);

  dolfinx::la::petsc::Vector petsc_b(
      dolfinx::la::petsc::create_vector_wrap(b), false);
  PetscInt rows = 0;
  PetscInt columns = 0;
  PetscInt vector_size = 0;
  MatInfo matrix_info{};
  check_petsc(MatGetSize(A.mat(), &rows, &columns), "MatGetSize");
  check_petsc(VecGetSize(petsc_b.vec(), &vector_size), "VecGetSize");
  check_petsc(MatGetInfo(A.mat(), MAT_GLOBAL_SUM, &matrix_info), "MatGetInfo");

  AlgebraicSystemInfo result{
      rows, columns, vector_size,
      static_cast<std::int64_t>(std::llround(matrix_info.nz_used))};
  if (reference_prefix)
  {
    std::tie(result.matrix_difference_norm, result.vector_difference_norm)
        = compare_with_reference(A.mat(), petsc_b.vec(), *reference_prefix,
                                 p1.space->mesh()->comm());
    result.reference_compared = true;
  }
  return {std::move(A), std::move(b), result};
}

} // namespace poisson_fem

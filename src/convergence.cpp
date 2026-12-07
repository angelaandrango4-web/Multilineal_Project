#include "convergence.hpp"

#include "assembler.hpp"
#include "boundary_conditions.hpp"
#include "error_analysis.hpp"
#include "exact_solution.hpp"
#include "function_space.hpp"
#include "mesh_loader.hpp"
#include "solver.hpp"

#include <petscmat.h>

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
void check_petsc(PetscErrorCode code, const char* operation)
{
  if (code != PETSC_SUCCESS)
    throw std::runtime_error(std::string("PETSc falló en ") + operation
                             + " con código " + std::to_string(code));
}

bool validate_spd_with_cholesky(Mat matrix, MPI_Comm comm)
{
  int mpi_size = 0;
  MPI_Comm_size(comm, &mpi_size);
  if (mpi_size != 1)
    throw std::runtime_error(
        "La validación Cholesky del estudio se ejecuta en serie.");

  PetscBool available = PETSC_FALSE;
  check_petsc(MatGetFactorAvailable(matrix, MATSOLVERPETSC,
                                    MAT_FACTOR_CHOLESKY, &available),
              "MatGetFactorAvailable(Cholesky)");
  if (!available)
    throw std::runtime_error(
        "PETSc no dispone de Cholesky disperso para este tipo de matriz.");

  IS row_ordering = nullptr;
  IS column_ordering = nullptr;
  Mat factor = nullptr;
  MatFactorInfo info;
  MatFactorInfoInitialize(&info);
  check_petsc(MatGetOrdering(matrix, MATORDERINGND, &row_ordering,
                             &column_ordering),
              "MatGetOrdering");
  check_petsc(MatGetFactor(matrix, MATSOLVERPETSC, MAT_FACTOR_CHOLESKY,
                          &factor),
              "MatGetFactor(Cholesky)");
  PetscErrorCode symbolic
      = MatCholeskyFactorSymbolic(factor, matrix, row_ordering, &info);
  PetscErrorCode numeric = symbolic == PETSC_SUCCESS
                               ? MatCholeskyFactorNumeric(factor, matrix, &info)
                               : symbolic;
  MatFactorError factor_error = MAT_FACTOR_NOERROR;
  if (numeric == PETSC_SUCCESS)
    check_petsc(MatFactorGetError(factor, &factor_error),
                "MatFactorGetError");
  MatDestroy(&factor);
  ISDestroy(&row_ordering);
  ISDestroy(&column_ordering);
  return numeric == PETSC_SUCCESS && factor_error == MAT_FACTOR_NOERROR;
}

double experimental_order(double previous_error, double current_error,
                          double previous_h, double current_h)
{
  if (!(previous_error > 0.0 && current_error > 0.0
        && previous_h > current_h))
    return std::numeric_limits<double>::quiet_NaN();
  return std::log(previous_error / current_error)
         / std::log(previous_h / current_h);
}

struct Row
{
  std::string level;
  poisson_fem::MeshStatistics mesh;
  std::int64_t dofs = 0;
  std::int64_t constrained_dofs = 0;
  std::int64_t free_dofs = 0;
  double l2 = 0.0;
  double h1_seminorm = 0.0;
  double h1 = 0.0;
  double nodal_max = 0.0;
  double residual = 0.0;
  PetscInt iterations = 0;
  double assembly_time = 0.0;
  double solve_time = 0.0;
  double boundary_max = 0.0;
  bool symmetric = false;
  bool positive_definite = false;
  bool solver_converged = false;
  bool hole_preserved = false;
  double l2_order = std::numeric_limits<double>::quiet_NaN();
  double h1_seminorm_order = std::numeric_limits<double>::quiet_NaN();
  double h1_order = std::numeric_limits<double>::quiet_NaN();
  double nodal_order = std::numeric_limits<double>::quiet_NaN();
  double geometry_order = std::numeric_limits<double>::quiet_NaN();
};
} // namespace

namespace poisson_fem
{

void run_convergence_study(
    const std::array<ConvergenceLevel, 4>& levels,
    const std::filesystem::path& csv_path, MPI_Comm comm)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  std::vector<Row> rows;
  rows.reserve(levels.size());

  for (const auto& level : levels)
  {
    Row row;
    row.level = level.label;
    row.mesh = validate_annulus_mesh(level.mesh_path, level.target_h, comm);
    AnnulusMesh loaded = load_annulus_mesh(level.mesh_path, comm);
    const P1Space p1 = create_p1_space(loaded.mesh);
    const BoundaryConditions bcs
        = create_homogeneous_boundary_conditions(p1, loaded.facet_tags);

    const auto assembly_start = std::chrono::steady_clock::now();
    AssembledSystem system = assemble_poisson_system(p1, bcs);
    const double local_assembly_time
        = std::chrono::duration<double>(std::chrono::steady_clock::now()
                                        - assembly_start)
              .count();
    MPI_Allreduce(&local_assembly_time, &row.assembly_time, 1, MPI_DOUBLE,
                  MPI_MAX, comm);

    PetscBool symmetric = PETSC_FALSE;
    check_petsc(MatIsSymmetric(system.matrix.mat(), 1.0e-12, &symmetric),
                "MatIsSymmetric");
    row.symmetric = symmetric == PETSC_TRUE;
    if (!row.symmetric)
      throw std::runtime_error("La matriz ensamblada no es simétrica en "
                               + level.label);
    row.positive_definite
        = validate_spd_with_cholesky(system.matrix.mat(), comm);
    if (!row.positive_definite)
      throw std::runtime_error("Falló Cholesky: matriz no SPD en "
                               + level.label);

    const SolverResult solution = solve_poisson_system(system, p1, bcs);
    const NodalErrors nodal
        = compute_nodal_errors(p1, *solution.solution);
    const ErrorNorms errors
        = compute_error_norms(p1, *solution.solution, 8);

    row.dofs = p1.total_dofs;
    row.constrained_dofs = bcs.constrained_dofs;
    row.free_dofs = bcs.free_dofs;
    row.l2 = errors.l2;
    row.h1_seminorm = errors.h1_seminorm;
    row.h1 = errors.h1;
    row.nodal_max = nodal.maximum;
    row.residual = solution.residual_norm;
    row.iterations = solution.iterations;
    row.solve_time = solution.solve_time_seconds;
    row.boundary_max = solution.maximum_boundary_value;
    row.solver_converged = solution.reason > 0;
    row.hole_preserved = row.mesh.euler_characteristic == 0
                         && row.mesh.inner_facets > 0 && row.mesh.connected;
    if (!row.solver_converged || row.boundary_max > 1.0e-12
        || !row.hole_preserved)
      throw std::runtime_error(
          "Falló una validación algebraica o topológica en " + level.label);

    if (!rows.empty())
    {
      const Row& previous = rows.back();
      if (!(row.l2 < previous.l2
            && row.h1_seminorm < previous.h1_seminorm
            && row.h1 < previous.h1
            && row.nodal_max < previous.nodal_max
            && row.mesh.absolute_area_error
                   < previous.mesh.absolute_area_error))
        throw std::runtime_error(
            "Los errores no disminuyen monótonamente en " + level.label);
      row.l2_order = experimental_order(previous.l2, row.l2,
                                         previous.mesh.h_max, row.mesh.h_max);
      row.h1_seminorm_order
          = experimental_order(previous.h1_seminorm, row.h1_seminorm,
                               previous.mesh.h_max, row.mesh.h_max);
      row.h1_order = experimental_order(previous.h1, row.h1,
                                         previous.mesh.h_max, row.mesh.h_max);
      row.nodal_order
          = experimental_order(previous.nodal_max, row.nodal_max,
                               previous.mesh.h_max, row.mesh.h_max);
      row.geometry_order
          = experimental_order(previous.mesh.absolute_area_error,
                               row.mesh.absolute_area_error,
                               previous.mesh.h_max, row.mesh.h_max);
    }
    rows.push_back(row);

    if (rank == 0)
      std::cout << "Convergencia " << level.label << ": L2=" << row.l2
                << ", |e|H1=" << row.h1_seminorm
                << ", iteraciones=" << row.iterations << '\n';
  }

  if (rank != 0)
    return;
  std::filesystem::create_directories(csv_path.parent_path());
  std::ofstream csv(csv_path);
  if (!csv)
    throw std::runtime_error("No se pudo crear " + csv_path.string());
  csv << "level,target_h,h_min,h_max,vertices,triangles,total_dofs,"
         "constrained_dofs,free_dofs,mesh_area,exact_area,area_error,"
         "area_relative_error_percent,l2_error,l2_order,h1_seminorm_error,"
         "h1_seminorm_order,h1_error,h1_order,nodal_max_error,nodal_order,"
         "geometry_order,residual,iterations,assembly_time_seconds,"
         "solve_time_seconds,boundary_max,symmetric,positive_definite,"
         "solver_converged,hole_preserved\n"
      << std::setprecision(16);
  for (const Row& row : rows)
    csv << row.level << ',' << row.mesh.target_h << ',' << row.mesh.h_min
        << ',' << row.mesh.h_max << ',' << row.mesh.vertices << ','
        << row.mesh.triangles << ',' << row.dofs << ','
        << row.constrained_dofs << ',' << row.free_dofs << ','
        << row.mesh.mesh_area << ',' << row.mesh.exact_area << ','
        << row.mesh.absolute_area_error << ','
        << row.mesh.relative_area_error_percent << ',' << row.l2 << ','
        << row.l2_order << ',' << row.h1_seminorm << ','
        << row.h1_seminorm_order << ',' << row.h1 << ',' << row.h1_order
        << ',' << row.nodal_max << ',' << row.nodal_order << ','
        << row.geometry_order << ',' << row.residual << ',' << row.iterations
        << ',' << row.assembly_time << ',' << row.solve_time << ','
        << row.boundary_max << ',' << row.symmetric << ','
        << row.positive_definite << ',' << row.solver_converged << ','
        << row.hole_preserved << '\n';
  std::cout << "CSV de convergencia escrito en " << csv_path << '\n';
}

} // namespace poisson_fem

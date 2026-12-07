#include "assembler.hpp"
#include "boundary_conditions.hpp"
#include "convergence.hpp"
#include "error_analysis.hpp"
#include "exact_solution.hpp"
#include "function_space.hpp"
#include "mesh_generator.hpp"
#include "mesh_loader.hpp"
#include "manual_validation.hpp"
#include "solver.hpp"
#include "visualization.hpp"

#include <dolfinx/common/version.h>
#include <dolfinx/common/log.h>
#include <dolfinx/mesh/generation.h>
#include <dolfinx/mesh/Topology.h>

#include <mpi.h>
#include <petscsys.h>

#include <array>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
void verify_environment(int rank, int size)
{
  char petsc_version[256]{};
  const PetscErrorCode version_error
      = PetscGetVersion(petsc_version, sizeof(petsc_version));
  if (version_error != PETSC_SUCCESS)
    throw std::runtime_error("No se pudo consultar la versión de PETSc.");

  constexpr std::array<std::array<double, 2>, 2> corners
      = {{{0.0, 0.0}, {1.0, 1.0}}};
  constexpr std::array<std::int64_t, 2> subdivisions = {4, 4};
  auto mesh = dolfinx::mesh::create_rectangle(
      MPI_COMM_WORLD, corners, subdivisions,
      dolfinx::mesh::CellType::triangle);
  const auto topology = mesh.topology();
  const auto cell_map = topology->index_map(topology->dim());
  const auto vertex_map = topology->index_map(0);
  if (!cell_map || !vertex_map)
    throw std::runtime_error("DOLFINx no creó los mapas de índices esperados.");

  if (rank == 0)
    std::cout << "=== Verificación del entorno Poisson FEM ===\n"
              << "Procesos MPI: " << size << '\n'
              << "DOLFINx: " << DOLFINX_VERSION_STRING << '\n'
              << "PETSc: " << petsc_version << '\n'
              << "Malla de prueba: cuadrado unidad, triángulos 4 x 4\n"
              << "Dimensión topológica: " << topology->dim() << '\n'
              << "Celdas globales: " << cell_map->size_global() << '\n'
              << "Vértices globales: " << vertex_map->size_global() << '\n'
              << "Estado: DOLFINx, PETSc y MPI funcionan correctamente.\n";
}

std::string result_level_from_stem(const std::string& stem)
{
  for (const std::string candidate : {"h020", "h010", "h005", "h0025"})
    if (stem.find(candidate) != std::string::npos)
      return candidate;
  const std::size_t h_position = stem.rfind('h');
  return h_position == std::string::npos ? stem : stem.substr(h_position);
}
} // namespace

int main(int argc, char* argv[])
{
  if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
  {
    std::cerr << "Error: no se pudo inicializar MPI.\n";
    return 1;
  }

  // PETSc no debe interpretar las opciones propias de este programa
  // (--mesh, --all); MPI ya fue inicializado explícitamente.
  const PetscErrorCode petsc_error = PetscInitializeNoArguments();
  if (petsc_error != PETSC_SUCCESS)
  {
    std::cerr << "Error: PetscInitialize devolvió el código " << petsc_error << ".\n";
    MPI_Finalize();
    return 1;
  }

  int rank = 0;
  int size = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  int exit_code = 0;
  try
  {
    spdlog::set_level(spdlog::level::warn);
    const std::filesystem::path executable
        = std::filesystem::weakly_canonical(argv[0]);
    const std::filesystem::path project_dir
        = executable.parent_path().parent_path();

    if (argc == 1 || std::string(argv[1]) == "--environment")
      verify_environment(rank, size);
    else if (std::string(argv[1]) == "--mesh")
    {
      if (argc < 3)
        throw std::runtime_error("Uso: poisson_fem --mesh archivo.xdmf [h]");
      const double target_h = argc >= 4 ? std::stod(argv[3]) : 0.0;
      const auto stats = poisson_fem::validate_annulus_mesh(
          argv[2], target_h, MPI_COMM_WORLD);
      if (rank == 0)
        poisson_fem::print_statistics(argv[2], stats);
    }
    else if (std::string(argv[1]) == "--all")
    {
      const std::array<std::pair<const char*, double>, 4> levels = {{
          {"annulus_h020.xdmf", 0.20},
          {"annulus_h010.xdmf", 0.10},
          {"annulus_h005.xdmf", 0.05},
          {"annulus_h0025.xdmf", 0.025},
      }};
      std::vector<poisson_fem::MeshStatistics> all_statistics;
      for (const auto& [filename, target_h] : levels)
      {
        const auto path = project_dir / "mesh" / "generated" / filename;
        auto stats = poisson_fem::validate_annulus_mesh(
            path, target_h, MPI_COMM_WORLD);
        if (rank == 0)
          poisson_fem::print_statistics(path, stats);
        all_statistics.push_back(stats);
      }
      if (rank == 0)
      {
        const auto csv = project_dir / "results" / "mesh_statistics.csv";
        poisson_fem::write_statistics_csv(csv, all_statistics);
        std::cout << "\nCSV escrito en " << csv.string() << '\n';
      }
    }
    else if (std::string(argv[1]) == "--assemble")
    {
      const std::filesystem::path mesh_path
          = argc >= 3 ? std::filesystem::path(argv[2])
                      : project_dir / "mesh" / "generated"
                            / "annulus_h010.xdmf";
      poisson_fem::AnnulusMesh loaded
          = poisson_fem::load_annulus_mesh(mesh_path, MPI_COMM_WORLD);
      const poisson_fem::P1Space p1
          = poisson_fem::create_p1_space(loaded.mesh);
      const poisson_fem::BoundaryConditions bcs
          = poisson_fem::create_homogeneous_boundary_conditions(
              p1, loaded.facet_tags);
      std::optional<std::filesystem::path> reference;
      const auto reference_prefix
          = project_dir / "results" / "ffcx_reference";
      if (mesh_path.filename() == "annulus_h010.xdmf"
          && std::filesystem::is_regular_file(
              reference_prefix.string() + "_K.dat")
          && std::filesystem::is_regular_file(
              reference_prefix.string() + "_F.dat"))
        reference = reference_prefix;
      const poisson_fem::AssembledSystem assembled
          = poisson_fem::assemble_poisson_system(p1, bcs, reference);
      const poisson_fem::AlgebraicSystemInfo& system = assembled.info;

      if (rank == 0)
      {
        std::cout << "\n=== Sistema algebraico KU = F ensamblado ===\n"
                  << "Malla: " << mesh_path.filename().string() << '\n'
                  << "Elemento: Lagrange P1 escalar (triángulo)\n"
                  << "DOFs totales: " << p1.total_dofs << '\n'
                  << "DOFs frontera interior: " << bcs.inner_dofs << '\n'
                  << "DOFs frontera exterior: " << bcs.outer_dofs << '\n'
                  << "DOFs restringidos: " << bcs.constrained_dofs << '\n'
                  << "DOFs libres: " << bcs.free_dofs << '\n'
                  << "Matriz K: " << system.matrix_rows << " x "
                  << system.matrix_columns << '\n'
                  << "Vector F: " << system.vector_size << '\n'
                  << "Entradas no nulas de K: "
                  << system.matrix_nonzeros << '\n'
                  << "Condiciones de Dirichlet: aplicadas\n"
                  << "Estado: ensamblado, no resuelto.\n";
        if (system.reference_compared)
          std::cout << "||K_cpp-K_ffcx||_F: "
                    << system.matrix_difference_norm << '\n'
                    << "||F_cpp-F_ffcx||_2: "
                    << system.vector_difference_norm << '\n';
      }
    }
    else if (std::string(argv[1]) == "--solve")
    {
      const std::filesystem::path mesh_path
          = argc >= 3 ? std::filesystem::path(argv[2])
                      : project_dir / "mesh" / "generated"
                            / "annulus_h010.xdmf";
      poisson_fem::AnnulusMesh loaded
          = poisson_fem::load_annulus_mesh(mesh_path, MPI_COMM_WORLD);
      const poisson_fem::P1Space p1
          = poisson_fem::create_p1_space(loaded.mesh);
      const poisson_fem::BoundaryConditions bcs
          = poisson_fem::create_homogeneous_boundary_conditions(
              p1, loaded.facet_tags);
      std::optional<std::filesystem::path> reference;
      const auto reference_prefix
          = project_dir / "results" / "ffcx_reference";
      if (mesh_path.filename() == "annulus_h010.xdmf"
          && std::filesystem::is_regular_file(
              reference_prefix.string() + "_K.dat")
          && std::filesystem::is_regular_file(
              reference_prefix.string() + "_F.dat"))
        reference = reference_prefix;
      poisson_fem::AssembledSystem system
          = poisson_fem::assemble_poisson_system(p1, bcs, reference);
      const poisson_fem::SolverResult solution
          = poisson_fem::solve_poisson_system(system, p1, bcs);
      const poisson_fem::NodalErrors nodal_errors
          = poisson_fem::compute_nodal_errors(p1, *solution.solution);
      const poisson_fem::ErrorNorms error_norms
          = poisson_fem::compute_error_norms(p1, *solution.solution, 8);

      if (rank == 0)
      {
        std::cout << std::scientific << std::setprecision(12)
                  << "\n=== Solución FEM de Poisson ===\n"
                  << "Malla: " << mesh_path.filename().string() << '\n'
                  << "Dimensión del sistema: "
                  << system.info.matrix_rows << " x "
                  << system.info.matrix_columns << '\n'
                  << "DOFs totales/libres: " << p1.total_dofs << "/"
                  << bcs.free_dofs << '\n'
                  << "Solver/precondicionador: " << solution.ksp_type << "/"
                  << solution.pc_type << '\n'
                  << "Razón de convergencia: " << solution.reason_name
                  << " (" << static_cast<int>(solution.reason) << ")\n"
                  << "Iteraciones: " << solution.iterations << '\n'
                  << "Residuo verdadero ||F-KU||_2: "
                  << solution.residual_norm << '\n'
                  << "Tiempo de solución (máx. MPI): "
                  << solution.solve_time_seconds << " s\n"
                  << "Mínimo/máximo de u_h: " << solution.minimum << "/"
                  << solution.maximum << '\n'
                  << "Máximo |u_h| en DOFs de frontera: "
                  << solution.maximum_boundary_value << '\n'
                  << "Error nodal máximo: " << nodal_errors.maximum << '\n'
                  << "Error L2: " << error_norms.l2 << '\n'
                  << "Seminorma de error H1: "
                  << error_norms.h1_seminorm << '\n'
                  << "Norma de error H1: " << error_norms.h1 << '\n'
                  << "Cuadratura triangular: grado "
                  << error_norms.quadrature_degree << '\n'
                  << "Dominio de integración: anillo poligonal de la malla.\n";
      }
    }
    else if (std::string(argv[1]) == "--export")
    {
      const std::filesystem::path mesh_path
          = argc >= 3 ? std::filesystem::path(argv[2])
                      : project_dir / "mesh" / "generated"
                            / "annulus_h010.xdmf";
      poisson_fem::AnnulusMesh loaded
          = poisson_fem::load_annulus_mesh(mesh_path, MPI_COMM_WORLD);
      const poisson_fem::P1Space p1
          = poisson_fem::create_p1_space(loaded.mesh);
      const poisson_fem::BoundaryConditions bcs
          = poisson_fem::create_homogeneous_boundary_conditions(
              p1, loaded.facet_tags);
      poisson_fem::AssembledSystem system
          = poisson_fem::assemble_poisson_system(p1, bcs);
      const poisson_fem::SolverResult solution
          = poisson_fem::solve_poisson_system(system, p1, bcs);
      const poisson_fem::NodalErrors nodal_errors
          = poisson_fem::compute_nodal_errors(p1, *solution.solution);
      const poisson_fem::ErrorNorms error_norms
          = poisson_fem::compute_error_norms(p1, *solution.solution, 8);

      const std::string level
          = result_level_from_stem(mesh_path.stem().string());
      const auto visualization_directory
          = project_dir / "results" / "visualization" / level;
      const auto profile_path
          = project_dir / "results" / "profiles"
            / ("profile_" + level + ".csv");
      const poisson_fem::ExportResult exported
          = poisson_fem::export_visualization_results(
              loaded, p1, *solution.solution, nodal_errors,
              visualization_directory, profile_path);

      if (rank == 0)
        std::cout << "\n=== Resultados de visualización exportados ===\n"
                  << "Malla: " << mesh_path.filename().string() << '\n'
                  << "Campos: u_numerical, u_exact, absolute_error, "
                     "signed_error\n"
                  << "XDMF: " << exported.xdmf_path.string() << '\n'
                  << "Perfil radial CSV: "
                  << exported.profile_csv_path.string() << '\n'
                  << "Puntos evaluables: "
                  << exported.evaluable_profile_points << "/"
                  << exported.profile_points << '\n'
                  << std::scientific << std::setprecision(12)
                  << "Error nodal máximo: " << nodal_errors.maximum << '\n'
                  << "Error L2: " << error_norms.l2 << '\n'
                  << "Seminorma H1: " << error_norms.h1_seminorm << '\n'
                  << "Norma H1: " << error_norms.h1 << '\n'
                  << "Residuo ||F-KU||_2: " << solution.residual_norm << '\n'
                  << "Iteraciones: " << solution.iterations << '\n'
                  << "Nota: u_exact exportada es la interpolación nodal P1; "
                     "las normas integrales usan la función analítica.\n";
    }
    else if (std::string(argv[1]) == "--convergence")
    {
      const std::array<poisson_fem::ConvergenceLevel, 4> levels = {{
          {project_dir / "mesh" / "generated" / "annulus_h020.xdmf",
           0.20, "h020"},
          {project_dir / "mesh" / "generated" / "annulus_h010.xdmf",
           0.10, "h010"},
          {project_dir / "mesh" / "generated" / "annulus_h005.xdmf",
           0.05, "h005"},
          {project_dir / "mesh" / "generated" / "annulus_h0025.xdmf",
           0.025, "h0025"},
      }};
      poisson_fem::run_convergence_study(
          levels, project_dir / "results" / "convergence"
                      / "convergence.csv",
          MPI_COMM_WORLD);
    }
    else if (std::string(argv[1]) == "--manual-validation")
    {
      if (size != 1)
        throw std::runtime_error(
            "La validación manual independiente se ejecuta en serie.");
      if (rank == 0)
        poisson_fem::validate_manual_mesh(
            project_dir / "results" / "validation"
                        / "manual_comparison.csv");
    }
    else if (std::string(argv[1]) == "--generate-mesh")
    {
      if (argc != 4)
        throw std::runtime_error(
            "Uso: poisson_fem --generate-mesh h ruta_sin_extensión");
      const double target_h = std::stod(argv[2]);
      const auto info = poisson_fem::generate_annulus_mesh_cpp(
          target_h, argv[3], MPI_COMM_WORLD);
      if (rank == 0)
        std::cout << "Malla C++ generada: " << argv[3] << '\n'
                  << "Vértices: " << info.vertices << '\n'
                  << "Triángulos: " << info.triangles << '\n'
                  << "Facetas interior/exterior: " << info.inner_facets
                  << "/" << info.outer_facets << '\n';
    }
    else
      throw std::runtime_error(
          "Opciones: --environment, --mesh archivo.xdmf [h], --all, "
          "--assemble [archivo.xdmf], --solve [archivo.xdmf], "
          "--export [archivo.xdmf], --convergence, --manual-validation, "
          "--generate-mesh h ruta");
  }
  catch (const std::exception& error)
  {
    if (rank == 0)
      std::cerr << "Error durante la verificación: " << error.what() << '\n';
    exit_code = 1;
  }

  const PetscErrorCode finalize_error = PetscFinalize();
  if (finalize_error != PETSC_SUCCESS)
  {
    if (rank == 0)
      std::cerr << "Error: PetscFinalize devolvió el código " << finalize_error << ".\n";
    exit_code = 1;
  }

  if (MPI_Finalize() != MPI_SUCCESS)
  {
    std::cerr << "Error: no se pudo finalizar MPI.\n";
    exit_code = 1;
  }
  return exit_code;
}
#include "mesh_loader.hpp"


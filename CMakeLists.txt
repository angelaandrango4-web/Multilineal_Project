cmake_minimum_required(VERSION 3.21)

project(PoissonAnnularFEM VERSION 0.3.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Tipo de compilación" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

find_package(MPI REQUIRED COMPONENTS CXX)
find_package(PkgConfig REQUIRED)
pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc)
# Desactivar la búsqueda opcional de intérprete; Basix se localiza con CMake.
set(CMAKE_DISABLE_FIND_PACKAGE_Python3 TRUE)
find_package(DOLFINX 0.11 CONFIG REQUIRED)
find_package(gmsh CONFIG REQUIRED)

include(CheckCXXSymbolExists)
set(CMAKE_REQUIRED_INCLUDES ${PETSC_INCLUDE_DIRS})
check_cxx_symbol_exists(PETSC_USE_COMPLEX petscsystypes.h PETSC_SCALAR_COMPLEX)
check_cxx_symbol_exists(PETSC_USE_REAL_DOUBLE petscsystypes.h PETSC_REAL_DOUBLE)
if(PETSC_SCALAR_COMPLEX)
  message(FATAL_ERROR "Este proyecto requiere la variante real de PETSc/DOLFINx.")
elseif(NOT PETSC_REAL_DOUBLE)
  message(FATAL_ERROR "Este proyecto requiere PETSc real de doble precisión.")
endif()

add_executable(poisson_fem
  src/main.cpp
  src/mesh_generator.cpp
  src/mesh_loader.cpp
  src/function_space.cpp
  src/boundary_conditions.cpp
  src/poisson_forms.cpp
  src/assembler.cpp
  src/solver.cpp
  src/exact_solution.cpp
  src/error_analysis.cpp
  src/visualization.cpp
  src/convergence.cpp
  src/manual_validation.cpp
)

target_link_libraries(poisson_fem
  PRIVATE
    dolfinx
    MPI::MPI_CXX
    PkgConfig::PETSC
    gmsh::shared
)

target_compile_options(poisson_fem PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall;-Wextra;-Wpedantic>
)

message(STATUS "DOLFINx encontrado: ${DOLFINX_VERSION}")
message(STATUS "PETSc encontrado mediante pkg-config: ${PETSC_VERSION}")
message(STATUS "Tipo de compilación: ${CMAKE_BUILD_TYPE}")

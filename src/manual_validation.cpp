#include "manual_validation.hpp"

#include <basix/quadrature.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace
{
using Matrix4 = std::array<std::array<double, 4>, 4>;
using Vector4 = std::array<double, 4>;

Vector4 solve_4x4(Matrix4 matrix, Vector4 rhs)
{
  for (std::size_t column = 0; column < 4; ++column)
  {
    std::size_t pivot = column;
    for (std::size_t row = column + 1; row < 4; ++row)
      if (std::abs(matrix[row][column]) > std::abs(matrix[pivot][column]))
        pivot = row;
    if (std::abs(matrix[pivot][column]) < 1.0e-14)
      throw std::runtime_error("Sistema manual singular.");
    std::swap(matrix[pivot], matrix[column]);
    std::swap(rhs[pivot], rhs[column]);
    for (std::size_t row = column + 1; row < 4; ++row)
    {
      const double factor = matrix[row][column] / matrix[column][column];
      for (std::size_t j = column; j < 4; ++j)
        matrix[row][j] -= factor * matrix[column][j];
      rhs[row] -= factor * rhs[column];
    }
  }
  Vector4 solution{};
  for (int row = 3; row >= 0; --row)
  {
    double value = rhs[row];
    for (std::size_t j = row + 1; j < 4; ++j)
      value -= matrix[row][j] * solution[j];
    solution[row] = value / matrix[row][row];
  }
  return solution;
}

double frobenius_difference(const Matrix4& a, const Matrix4& b)
{
  double squared = 0.0;
  for (std::size_t i = 0; i < 4; ++i)
    for (std::size_t j = 0; j < 4; ++j)
      squared += (a[i][j] - b[i][j]) * (a[i][j] - b[i][j]);
  return std::sqrt(squared);
}

double l2_difference(const Vector4& a, const Vector4& b)
{
  double squared = 0.0;
  for (std::size_t i = 0; i < 4; ++i)
    squared += (a[i] - b[i]) * (a[i] - b[i]);
  return std::sqrt(squared);
}
} // namespace

namespace poisson_fem
{

void validate_manual_mesh(const std::filesystem::path& csv_path)
{
  constexpr std::array<std::array<double, 2>, 12> points = {{
      {{1.0, 0.0}}, {{0.0, 1.0}}, {{-1.0, 0.0}}, {{0.0, -1.0}},
      {{0.75, 0.0}}, {{0.0, 0.75}}, {{-0.75, 0.0}}, {{0.0, -0.75}},
      {{0.5, 0.0}}, {{0.0, 0.5}}, {{-0.5, 0.0}}, {{0.0, -0.5}},
  }};
  constexpr std::array<std::array<int, 3>, 16> cells = {{
      {{0, 1, 4}}, {{1, 4, 5}}, {{4, 5, 8}}, {{5, 8, 9}},
      {{2, 1, 6}}, {{1, 6, 5}}, {{6, 5, 10}}, {{5, 10, 9}},
      {{2, 3, 6}}, {{3, 6, 7}}, {{6, 7, 10}}, {{7, 10, 11}},
      {{0, 3, 4}}, {{3, 4, 7}}, {{4, 7, 8}}, {{7, 8, 11}},
  }};
  constexpr std::array<int, 4> free_nodes = {4, 5, 6, 7};

  std::array<std::array<double, 12>, 12> global_matrix{};
  std::array<double, 12> global_vector{};
  constexpr int quadrature_degree = 3;
  const auto rule = basix::quadrature::get_default_rule(
      basix::cell::type::triangle, quadrature_degree);
  const auto [quadrature_points, weights]
      = basix::quadrature::make_quadrature<double>(
          rule, basix::cell::type::triangle,
          basix::polyset::type::standard, quadrature_degree);

  for (const auto& cell : cells)
  {
    const auto& p0 = points[cell[0]];
    const auto& p1 = points[cell[1]];
    const auto& p2 = points[cell[2]];
    const double j00 = p1[0] - p0[0];
    const double j01 = p2[0] - p0[0];
    const double j10 = p1[1] - p0[1];
    const double j11 = p2[1] - p0[1];
    const double det_j = j00 * j11 - j01 * j10;
    const double area = 0.5 * std::abs(det_j);
    if (area <= 1.0e-14)
      throw std::runtime_error("Triángulo degenerado en la malla manual.");
    const std::array<std::array<double, 2>, 3> gradients = {{
        {{(p1[1] - p2[1]) / det_j, (p2[0] - p1[0]) / det_j}},
        {{(p2[1] - p0[1]) / det_j, (p0[0] - p2[0]) / det_j}},
        {{(p0[1] - p1[1]) / det_j, (p1[0] - p0[0]) / det_j}},
    }};
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        global_matrix[cell[i]][cell[j]]
            += area * (gradients[i][0] * gradients[j][0]
                       + gradients[i][1] * gradients[j][1]);

    for (std::size_t q = 0; q < weights.size(); ++q)
    {
      const double xi = quadrature_points[2 * q];
      const double eta = quadrature_points[2 * q + 1];
      const double x = p0[0] + j00 * xi + j01 * eta;
      const double y = p0[1] + j10 * xi + j11 * eta;
      const double source = 16.0 * (x * x + y * y) - 5.0;
      const std::array<double, 3> basis = {1.0 - xi - eta, xi, eta};
      for (std::size_t i = 0; i < 3; ++i)
        global_vector[cell[i]]
            += std::abs(det_j) * weights[q] * source * basis[i];
    }
  }

  Matrix4 computed_matrix{};
  Vector4 computed_vector{};
  for (std::size_t i = 0; i < 4; ++i)
  {
    computed_vector[i] = global_vector[free_nodes[i]];
    for (std::size_t j = 0; j < 4; ++j)
      computed_matrix[i][j]
          = global_matrix[free_nodes[i]][free_nodes[j]];
  }
  const Vector4 computed_solution
      = solve_4x4(computed_matrix, computed_vector);

  const Matrix4 reference_matrix = {{
      {{38.0 / 3.0, -1.0 / 3.0, 0.0, -1.0 / 3.0}},
      {{-1.0 / 3.0, 38.0 / 3.0, -1.0 / 3.0, 0.0}},
      {{0.0, -1.0 / 3.0, 38.0 / 3.0, -1.0 / 3.0}},
      {{-1.0 / 3.0, 0.0, -1.0 / 3.0, 38.0 / 3.0}},
  }};
  const Vector4 reference_vector = {3.0 / 8.0, 1.0 / 8.0,
                                    3.0 / 8.0, 1.0 / 8.0};
  const Vector4 reference_solution = {29.0 / 960.0, 11.0 / 960.0,
                                      29.0 / 960.0, 11.0 / 960.0};

  const double matrix_difference
      = frobenius_difference(computed_matrix, reference_matrix);
  const double vector_difference
      = l2_difference(computed_vector, reference_vector);
  const double solution_difference
      = l2_difference(computed_solution, reference_solution);

  std::filesystem::create_directories(csv_path.parent_path());
  std::ofstream csv(csv_path);
  if (!csv)
    throw std::runtime_error("No se pudo crear " + csv_path.string());
  csv << "quantity,row,column,computed,manual,difference\n"
      << std::setprecision(16);
  for (std::size_t i = 0; i < 4; ++i)
    for (std::size_t j = 0; j < 4; ++j)
      csv << "K," << i + 5 << ',' << j + 5 << ','
          << computed_matrix[i][j] << ',' << reference_matrix[i][j] << ','
          << computed_matrix[i][j] - reference_matrix[i][j] << '\n';
  for (std::size_t i = 0; i < 4; ++i)
  {
    csv << "F," << i + 5 << ",," << computed_vector[i] << ','
        << reference_vector[i] << ','
        << computed_vector[i] - reference_vector[i] << '\n';
    csv << "U," << i + 5 << ",," << computed_solution[i] << ','
        << reference_solution[i] << ','
        << computed_solution[i] - reference_solution[i] << '\n';
  }
  csv << "norm_K,,," << matrix_difference << ",0," << matrix_difference
      << "\nnorm_F,,," << vector_difference << ",0," << vector_difference
      << "\nnorm_U,,," << solution_difference << ",0,"
      << solution_difference << '\n';

  std::cout << std::setprecision(12)
            << "\n=== Validación de la malla manual de 12 nodos ===\n"
            << "Orden de DOFs libres: P5, P6, P7, P8\n"
            << "||K_cpp-K_manual||_F = " << matrix_difference << '\n'
            << "||F_cpp-F_manual||_2 = " << vector_difference << '\n'
            << "||U_cpp-U_manual||_2 = " << solution_difference << '\n'
            << "U computacional = [" << computed_solution[0] << ", "
            << computed_solution[1] << ", " << computed_solution[2] << ", "
            << computed_solution[3] << "]\n"
            << "CSV: " << csv_path << '\n';
}

} // namespace poisson_fem

#pragma once

#include <filesystem>

namespace poisson_fem
{

void validate_manual_mesh(const std::filesystem::path& csv_path);

} // namespace poisson_fem

#include <MMG/triplet_physics.hpp>
#include <cstddef>

extern "C" void mmg_triplet_physics_batch(const double* coordinates,
                                          std::size_t count, double* output) {
  for (std::size_t row = 0; row < count; ++row) {
    std::array<std::array<double, 3>, 3> points;
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        points[i][j] = coordinates[9 * row + 3 * i + j];
    const auto values = mmg_triplet_physics<double>(points);
    for (std::size_t i = 0; i < 4; ++i) output[4 * row + i] = values[i];
  }
}

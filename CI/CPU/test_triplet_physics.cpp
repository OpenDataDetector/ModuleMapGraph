#include <MMG/triplet_physics.hpp>
#include <cassert>
#include <cmath>

int main() {
  using Point = std::array<double, 3>;
  auto line = mmg_triplet_physics<double>({Point{10, 2, 1}, Point{20, 2, 3}, Point{30, 2, 5}});
  assert(std::abs(line[0] + 2) < 1e-12);
  assert(line[1] == 0 && std::abs(line[3]) < 1e-12);
  std::array<Point, 3> points;
  for (int i = 0; i < 3; ++i) {
    double t = 0.1 * (i + 1);
    points[i] = {100 * std::sin(t), 100 * (1 - std::cos(t)), 20 * t};
  }
  auto circle = mmg_triplet_physics<double>(points);
  assert(std::abs(circle[0]) < 1e-10);
  assert(std::abs(circle[1] - 0.01) < 1e-12);
  assert(std::abs(circle[2]) < 1e-12);
  assert(std::abs(circle[3]) < 1e-12);
  points[1] = points[0];
  for (auto value : mmg_triplet_physics<double>(points)) assert(std::isnan(value));
  const double inf = std::numeric_limits<double>::infinity();
  std::array<double, 8> bounds{-inf,inf,-inf,inf,-inf,inf,-inf,inf};
  assert(mmg_accept_triplet_physics(circle, bounds.data()));
  for (int j = 0; j < 4; ++j) {
    bounds[2*j] = bounds[2*j+1] = circle[j];
    assert(mmg_accept_triplet_physics(circle, bounds.data()));
    bounds[2*j] = std::nextafter(circle[j], inf);
    assert(!mmg_accept_triplet_physics(circle, bounds.data()));
    assert(mmg_accept_triplet_physics(mmg_triplet_physics<double>(points), bounds.data()));
    bounds[2*j] = -inf;
    bounds[2*j+1] = inf;
  }
}

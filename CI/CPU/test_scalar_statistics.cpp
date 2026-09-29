#include <MMG/scalar_statistics.hpp>
#include <cassert>
#include <cmath>
#include <limits>

int main() {
  MMGScalarStatistics<double> a, b;
  a.add(1); a.add(3);
  b.add(5); b.add(std::numeric_limits<double>::quiet_NaN());
  a.merge(b);
  assert(a.count == 3 && a.min == 1 && a.max == 5);
  assert(a.sum == 9 && a.sumSq == 35);
  const auto bounds = a.bounds(1);
  assert(std::abs(bounds[0] - (3 - std::sqrt(8.0 / 3))) < 1e-12);
  assert(std::abs(bounds[1] - (3 + std::sqrt(8.0 / 3))) < 1e-12);
  for (int n : {0, 2, 3, 4}) {
    assert(a.bounds(n)[0] == 1 && a.bounds(n)[1] == 5);
  }
  MMGScalarStatistics<double> empty;
  assert(std::isinf(empty.bounds(4)[0]) && empty.bounds(4)[0] < 0);
  assert(std::isinf(empty.bounds(4)[1]) && empty.bounds(4)[1] > 0);
  a.merge(empty);
  assert(a.count == 3 && a.sum == 9);
  MMGScalarStatistics<double> tail;
  for (int i = 0; i < 99; ++i) tail.add(0);
  tail.add(100);
  for (int n : {2, 3, 4}) {
    assert(tail.bounds(n)[0] == 0);
    assert(std::abs(tail.bounds(n)[1] - (1 + n * std::sqrt(99.0))) < 1e-12);
  }
}

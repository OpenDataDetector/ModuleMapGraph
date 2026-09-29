#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

template <class T> struct MMGScalarStatistics {
  std::uint64_t count = 0;
  T min = std::numeric_limits<T>::infinity();
  T max = -std::numeric_limits<T>::infinity();
  T sum = 0;
  T sumSq = 0;

  void add(T value) {
    if (!std::isfinite(value)) return;
    ++count;
    min = std::min(min, value);
    max = std::max(max, value);
    sum += value;
    sumSq += value * value;
  }

  void merge(const MMGScalarStatistics& other) {
    count += other.count;
    min = std::min(min, other.min);
    max = std::max(max, other.max);
    sum += other.sum;
    sumSq += other.sumSq;
  }

  std::array<T, 2> bounds(T n) const {
    if (!count) return {-std::numeric_limits<T>::infinity(),
                         std::numeric_limits<T>::infinity()};
    if (n <= 0) return {min, max};
    const T mean = sum / count;
    const T rms = std::sqrt(std::max(T(0), sumSq / count - mean * mean));
    return {std::max(min, mean - n * rms), std::min(max, mean + n * rms)};
  }
};

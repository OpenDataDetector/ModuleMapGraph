#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#define MMG_TRIPLET_PHYSICS_INFERENCE 1
#ifdef __CUDACC__
#define MMG_PHYSICS_HD __host__ __device__
#else
#define MMG_PHYSICS_HD
#endif

// Order: signed circle d0, curvature, beamspot curvature difference, z residual.
template <class T>
MMG_PHYSICS_HD std::array<T, 4> mmg_triplet_physics(const std::array<std::array<T, 3>, 3>& p) {
  const T nan = std::numeric_limits<T>::quiet_NaN();
  const std::array<T, 4> invalid{nan, nan, nan, nan};
  for (const auto& point : p)
    for (T value : point)
      if (!std::isfinite(value)) return invalid;
  const T ax = p[1][0] - p[0][0], ay = p[1][1] - p[0][1];
  const T bx = p[2][0] - p[1][0], by = p[2][1] - p[1][1];
  const T cx = p[2][0] - p[0][0], cy = p[2][1] - p[0][1];
  const T la = std::hypot(ax, ay), lb = std::hypot(bx, by), lc = std::hypot(cx, cy);
  if (std::min(la, std::min(lb, lc)) <= 1e-9) return invalid;
  const T determinant = ax * cy - ay * cx;
  const T curvature = 2 * determinant / (la * lb * lc);
  T d0, s12 = la, s23 = lb;
  if (std::abs(curvature) < 1e-12) {
    d0 = (ay * p[0][0] - ax * p[0][1]) / la;
  } else {
    const T aa = ax * ax + ay * ay, cc = cx * cx + cy * cy;
    const T ox = (aa * cy - cc * ay) / (2 * determinant);
    const T oy = (ax * cc - cx * aa) / (2 * determinant);
    const T x = p[0][0] + ox, y = p[0][1] + oy;
    const T radius = std::hypot(ox, oy), sign = curvature > 0 ? 1 : -1;
    d0 = sign * (p[0][0] * p[0][0] + p[0][1] * p[0][1]
                  - 2 * (x * p[0][0] + y * p[0][1])) / (radius + std::hypot(x, y));
    auto arc = [&](int i, int j) {
      const T ux = p[i][0] - x, uy = p[i][1] - y;
      const T vx = p[j][0] - x, vy = p[j][1] - y;
      return sign * std::atan2(ux * vy - uy * vx, ux * vx + uy * vy) * radius;
    };
    s12 = arc(0, 1); s23 = arc(1, 2);
    if (s12 <= 0 || s23 <= 0) return invalid;
  }
  std::array<T, 2> beam;
  for (int i = 0; i < 2; ++i) {
    const T denominator = std::hypot(p[i][0], p[i][1])
        * std::hypot(p[i+1][0], p[i+1][1]) * (i == 0 ? la : lb);
    if (denominator <= 1e-9) return invalid;
    beam[i] = 2 * (p[i][0] * p[i+1][1] - p[i][1] * p[i+1][0]) / denominator;
  }
  return {d0, curvature, beam[0] - beam[1],
          p[1][2] - (p[0][2] + s12 / (s12 + s23) * (p[2][2] - p[0][2]))};
}

// Non-finite physics retains the established fail-open policy, per feature.
template <class T>
MMG_PHYSICS_HD bool mmg_accept_triplet_physics(const std::array<T, 4>& values,
                                               const T* bounds) {
  for (int j = 0; j < 4; ++j)
    if (std::isfinite(values[j]) &&
        !(values[j] >= bounds[2*j] && values[j] <= bounds[2*j+1])) return false;
  return true;
}

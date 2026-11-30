#pragma once

#include "nbody.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace nbody::octree {

using Point = std::array<double, 3>;

struct Cube {
    Point center{};
    double half = 0;
};

// Poziva se samo za neprazan skup tijela.
inline Cube bounding_cube(const Bodies& bodies) {
    Cube cube;
    const std::array axes = {&bodies.x, &bodies.y, &bodies.z};
    for (int axis = 0; axis < 3; ++axis) {
        const auto [minimum, maximum] = std::minmax_element(axes[axis]->begin(), axes[axis]->end());
        cube.center[axis] = double(*minimum) / 2 + double(*maximum) / 2;
        cube.half = std::max(cube.half, std::max(std::abs(double(*minimum) - cube.center[axis]),
                                                std::abs(double(*maximum) - cube.center[axis])));
    }
    if (cube.half > 0) cube.half = std::nextafter(cube.half, std::numeric_limits<double>::infinity());
    if (!std::isfinite(2 * cube.half)) throw std::invalid_argument("Prostorni opseg stabla je prevelik");
    return cube;
}

inline Cube child_cube(const Cube& parent, int octant) {
    const double half = parent.half / 2;
    return {{parent.center[0] + (octant & 1 ? half : -half),
             parent.center[1] + (octant & 2 ? half : -half),
             parent.center[2] + (octant & 4 ? half : -half)}, half};
}

inline int octant(const Bodies& bodies, std::size_t i, const Point& center) {
    return int(bodies.x[i] >= center[0]) | (int(bodies.y[i] >= center[1]) << 1)
         | (int(bodies.z[i] >= center[2]) << 2);
}

inline std::array<std::size_t, 9> partition(const Bodies& bodies, const Point& center,
    std::vector<std::size_t>& order, std::vector<std::size_t>& scratch, std::size_t begin, std::size_t end) {
    std::array<std::size_t, 8> counts{};
    for (auto k = begin; k < end; ++k) ++counts[octant(bodies, order[k], center)];
    std::array<std::size_t, 9> offsets{};
    offsets[0] = begin;
    for (int child = 0; child < 8; ++child) offsets[child + 1] = offsets[child] + counts[child];
    auto cursor = offsets;
    for (auto k = begin; k < end; ++k) {
        const auto i = order[k];
        scratch[cursor[octant(bodies, i, center)]++] = i;
    }
    std::copy(scratch.begin() + begin, scratch.begin() + end, order.begin() + begin);
    return offsets;
}

} // namespace nbody::octree

#pragma once

#include <algorithm>
#include <cmath>

namespace view3d {
struct Vec3 { double x = 0, y = 0, z = 0; };
struct Camera {
    Vec3 target;
    double yaw = 0.65, pitch = 0.38, distance = 6, radius = 1;
};
struct Viewport { double left, top, width, height; };
struct Point { double x, y, depth; };

// Orbit the view around target. This transform never modifies the physics.
inline Vec3 camera_space(Vec3 p, const Camera& camera) {
    const double x = p.x - camera.target.x, y = p.y - camera.target.y, z = p.z - camera.target.z;
    const double cy = std::cos(camera.yaw), sy = std::sin(camera.yaw);
    const double cp = std::cos(camera.pitch), sp = std::sin(camera.pitch);
    const double horizontal = cy * x - sy * z;
    const double forward = sy * x + cy * z;
    return {horizontal, cp * y - sp * forward, sp * y + cp * forward};
}

// Positive world/camera Z approaches the eye. Reject the near plane before
// perspective division, including non-finite states and zero-size viewports.
inline bool project(Vec3 p, const Camera& camera, const Viewport& viewport, Point& result) {
    const auto q = camera_space(p, camera);
    const double depth = camera.distance - q.z;
    if (!(viewport.width > 0 && viewport.height > 0) ||
        !std::isfinite(q.x) || !std::isfinite(q.y) || !std::isfinite(depth) ||
        depth <= std::max(1e-8, camera.radius * 0.01)) return false;
    const double focal = 0.9 * std::min(viewport.width, viewport.height);
    result = {viewport.left + viewport.width / 2 + focal * q.x / depth,
              viewport.top + viewport.height / 2 - focal * q.y / depth, depth};
    return std::isfinite(result.x) && std::isfinite(result.y);
}
} // namespace view3d

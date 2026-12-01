#include "view3d.h"
#include <iostream>
#include <limits>
#include <stdexcept>

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
bool close(double a, double b) { return std::abs(a - b) < 1e-9; }

int main() {
    try {
        using namespace view3d;
        Camera c;
        c.yaw = c.pitch = 0; c.distance = 5;
        const Viewport v{20, 30, 800, 600};
        Point p{}, near{}, far{};
        require(project({}, c, v, p) && close(p.x, 420) && close(p.y, 330), "Target must project to viewport center");
        require(project({1, 0, 1}, c, v, near) && project({1, 0, -1}, c, v, far)
            && near.x > far.x && near.depth < far.depth, "Perspective must distinguish near and far Z");
        c.yaw = std::acos(-1.0) / 2;
        require(project({0, 0, 1}, c, v, p) && p.x < 420, "Yaw must reveal the Z axis");
        c.yaw = 0; c.pitch = std::acos(-1.0) / 2;
        require(project({0, 0, 1}, c, v, p) && p.y > 330, "Pitch must reveal depth vertically");
        c.pitch = 0; c.target = {4, -2, 7};
        require(project({5, -2, 8}, c, v, p) && close(p.x, near.x) && close(p.y, near.y), "Translation of target and point must preserve projection");
        c.target = {};
        require(!project({0, 0, 5}, c, v, p) && !project({0, 0, 6}, c, v, p)
            && !project({std::numeric_limits<double>::infinity(), 0, 0}, c, v, p)
            && !project({}, c, {0, 0, 0, 0}, p), "Invalid and behind-camera points must be clipped");
        std::cout << "PASS: 6 3D camera scenarios\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << "FAIL: " << e.what() << '\n'; return 1; }
}

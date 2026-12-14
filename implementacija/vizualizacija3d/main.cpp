#include "../src/nbody.h"
#include "view3d.h"
#include <windows.h>
#include <windowsx.h>
#include <omp.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr double dt = 0.001;
constexpr int steps_per_frame = 2, panel_width = 300;
constexpr std::size_t max_bodies = 10000;
enum Control { count_id = 101, seed_id, distribution_id, backend_id, threads_id, fmm_order_id, theta_id, gravity_id,
    leaf_capacity_id, start_id, reset_id, fit_id, random_id, orbit_id, perspective_id, xy_id, xz_id, status_id };
constexpr const wchar_t* labels[] = {
    L"Direct - osnovna", L"Direct - blokovska", L"Direct - SIMD", L"Direct - OpenMP",
    L"Direct - OpenMP + SIMD", L"Barnes-Hut - osnovna", L"Barnes-Hut - optimizovana",
    L"Barnes-Hut - OpenMP", L"Barnes-Hut - SIMD", L"Barnes-Hut - OpenMP + SIMD",
    L"FMM - osnovna", L"FMM - optimizovana", L"FMM - OpenMP",
    L"FMM - SIMD", L"FMM - OpenMP + SIMD"};
static_assert(std::size(labels) == nbody::backends.size());

struct App {
    HWND window = nullptr;
    HFONT font = nullptr, heading = nullptr;
    HBRUSH panel_brush = nullptr;
    double dpi = 1, compute_ms = 0;
    nbody::Bodies bodies;
    nbody::Acceleration acceleration;
    nbody::Config config;
    nbody::Backend backend = nbody::Backend::bh_openmp;
    view3d::Camera camera;
    view3d::Vec3 lower{-1, -1, -1}, upper{1, 1, 1};
    int logical = std::max(1, omp_get_num_procs()), physical = 0, threads = 1;
    std::uint64_t steps = 0;
    std::size_t tree_leaves = 0;
    bool running = false, dirty = false, clustered = false, orbit = true, dragging = false;
    POINT mouse{};
    std::chrono::steady_clock::time_point last_tick;
};

int px(const App& a, double x) { return int(std::lround(x * a.dpi)); }
HWND control(const App& a, int id) { return GetDlgItem(a.window, id); }
int core_count() {
    DWORD bytes = 0;
    GetLogicalProcessorInformationEx(RelationProcessorCore, nullptr, &bytes);
    if (GetLastError() != ERROR_INSUFFICIENT_BUFFER || !bytes) return 0;
    std::vector<unsigned char> buffer(bytes);
    if (!GetLogicalProcessorInformationEx(RelationProcessorCore,
        reinterpret_cast<PSYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX>(buffer.data()), &bytes)) return 0;
    int count = 0;
    for (DWORD offset = 0; offset < bytes;) {
        const auto* entry = reinterpret_cast<const SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(buffer.data() + offset);
        if (entry->Size == 0) return 0;
        ++count; offset += entry->Size;
    }
    return count;
}
std::wstring text(HWND field) {
    std::wstring value(GetWindowTextLengthW(field) + 1, L'\0');
    GetWindowTextW(field, value.data(), int(value.size()));
    value.resize(value.size() - 1);
    return value;
}
std::uint64_t integer(HWND field) {
    const auto value = text(field);
    if (value.empty() || !std::all_of(value.begin(), value.end(), [](wchar_t c) { return c >= L'0' && c <= L'9'; }))
        throw std::invalid_argument("Unesite nenegativan cijeli broj.");
    return std::stoull(value);
}
nbody::Backend selected_backend(const App& a) {
    const auto index = SendMessageW(control(a, backend_id), CB_GETCURSEL, 0, 0);
    if (index < 0 || std::size_t(index) >= nbody::backends.size()) throw std::invalid_argument("Odaberite izvedbu.");
    return nbody::backends[std::size_t(index)];
}
void update_controls(const App& a) {
    for (int id : {count_id, seed_id, distribution_id, backend_id, random_id, gravity_id})
        EnableWindow(control(a, id), !a.running);
    const auto backend = selected_backend(a);
    EnableWindow(control(a, threads_id), !a.running && nbody::parallel(backend));
    EnableWindow(control(a, fmm_order_id), !a.running && nbody::fmm_backend(backend));
    EnableWindow(control(a, theta_id), !a.running && nbody::barnes_hut_backend(backend));
    EnableWindow(control(a, leaf_capacity_id),
        !a.running && (nbody::barnes_hut_backend(backend) || nbody::fmm_backend(backend)));
    SetWindowTextW(control(a, start_id), a.running ? L"Pauziraj simulaciju" : L"Pokreni simulaciju");
}
void update_status(const App& a) {
    std::wostringstream s;
    s << (a.running ? L"POKRENUTO" : a.dirty ? L"PRIMIJENI POSTAVKE" : L"PAUZIRANO")
      << L" | G=" << std::setprecision(4) << a.config.gravity
      << L"\nTijela: " << a.bodies.size() << L"   Niti: " << a.threads << L" / " << a.logical
      << L"\nKoraci: " << a.steps << L"   t: " << std::fixed << std::setprecision(3) << a.steps * dt
      << L"\nProračun: " << std::setprecision(2) << a.compute_ms << L" ms/korak";
    if (a.tree_leaves)
        s << L"\nListovi: " << a.tree_leaves << L"   Kapacitet: " << a.config.leaf_capacity;
    if (a.bodies.size()) {
        const auto z = std::minmax_element(a.bodies.z.begin(), a.bodies.z.end());
        s << L"\nZ: " << *z.first << L" ... " << *z.second;
    }
    SetWindowTextW(control(a, status_id), s.str().c_str());
}
void fit_view(App& a, bool remember_bounds = false) {
    if (!a.bodies.size()) return;
    const std::array<const std::vector<nbody::Real>*, 3> axes{&a.bodies.x, &a.bodies.y, &a.bodies.z};
    std::array<double, 3> low{}, high{};
    for (int k = 0; k < 3; ++k) {
        const auto range = std::minmax_element(axes[k]->begin(), axes[k]->end());
        low[k] = *range.first; high[k] = *range.second;
    }
    a.camera.target = {low[0] / 2 + high[0] / 2, low[1] / 2 + high[1] / 2, low[2] / 2 + high[2] / 2};
    double radius = 0.2;
    for (std::size_t i = 0; i < a.bodies.size(); ++i) {
        const double x = double(a.bodies.x[i]) - a.camera.target.x;
        const double y = double(a.bodies.y[i]) - a.camera.target.y;
        const double z = double(a.bodies.z[i]) - a.camera.target.z;
        radius = std::max(radius, std::hypot(x, y, z));
    }
    a.camera.radius = radius * 1.08;
    a.camera.distance = a.camera.radius * 3.6;
    if (remember_bounds) {
        a.lower = {low[0], low[1], low[2]}; a.upper = {high[0], high[1], high[2]};
    }
    InvalidateRect(a.window, nullptr, FALSE);
}
void reset(App& a) {
    const auto n = integer(control(a, count_id)), seed = integer(control(a, seed_id));
    if (!n || n > max_bodies) throw std::invalid_argument("Broj tijela mora biti 1..10000.");
    const auto backend = selected_backend(a);
    const auto threads = nbody::parallel(backend) ? integer(control(a, threads_id)) : 1;
    if (!threads || threads > std::uint64_t(a.logical)) throw std::invalid_argument("Broj niti prelazi broj dostupnih logickih procesora.");
    auto config = a.config;
    const auto gravity_text = text(control(a, gravity_id));
    std::size_t gravity_used = 0;
    double gravity = 0;
    try { gravity = std::stod(gravity_text, &gravity_used); }
    catch (const std::exception&) { throw std::invalid_argument("G mora biti konacan broj >= 0. Koristite decimalnu tacku."); }
    const auto stored_gravity = nbody::Real(gravity);
    if (gravity_used != gravity_text.size() || !std::isfinite(gravity) || gravity < 0 ||
        !std::isfinite(stored_gravity) || (gravity > 0 && stored_gravity == 0))
        throw std::invalid_argument("G mora biti konacan broj >= 0, predstavljiv u preciznosti programa.");
    config.gravity = stored_gravity;
    if (nbody::barnes_hut_backend(backend) || nbody::fmm_backend(backend)) {
        const auto capacity = integer(control(a, leaf_capacity_id));
        if (capacity == 0 || capacity > max_bodies)
            throw std::invalid_argument("Kapacitet lista mora biti 1..10000.");
        config.leaf_capacity = std::size_t(capacity);
    }
    if (nbody::barnes_hut_backend(backend)) {
        const auto value = text(control(a, theta_id));
        std::size_t used = 0;
        const double theta = std::stod(value, &used);
        if (used != value.size() || !std::isfinite(theta) || theta < 0 || theta > 1)
            throw std::invalid_argument("Theta mora biti 0..1. Koristite decimalnu tacku.");
        config.theta = nbody::Real(theta);
    }
    if (nbody::fmm_backend(backend)) {
        const auto order = integer(control(a, fmm_order_id));
        if (order < 1 || order > 6) throw std::invalid_argument("Red razvoja FMM-a mora biti 1..6.");
        config.fmm_order = std::size_t(order);
    }
    const bool clustered = SendMessageW(control(a, distribution_id), CB_GETCURSEL, 0, 0) == 1;
    // Preserve X, Y and Z from the common generator: this is a full 3D state.
    auto bodies = nbody::initial_state(std::size_t(n), seed, clustered ? "clustered" : "uniform");
    omp_set_num_threads(int(threads));
    int actual_threads = 1;
    if (nbody::parallel(backend)) {
        #pragma omp parallel
        {
            #pragma omp single
            actual_threads = omp_get_num_threads();
        }
    }
    nbody::Acceleration acceleration;
    nbody::SolverTiming timing;
    nbody::accelerations(bodies, acceleration, config, backend, &timing);
    a.bodies = std::move(bodies); a.acceleration = std::move(acceleration);
    a.config = config; a.backend = backend; a.threads = actual_threads; a.clustered = clustered;
    a.tree_leaves = timing.tree_leaves;
    a.running = a.dirty = false; a.steps = 0; a.compute_ms = 0;
    fit_view(a, true); update_controls(a); update_status(a);
}
void advance(App& a) {
    const auto begin = std::chrono::steady_clock::now();
    nbody::SolverTiming timing;
    for (int k = 0; k < steps_per_frame; ++k)
        nbody::step(a.bodies, a.acceleration, a.config, a.backend, dt,
            k + 1 == steps_per_frame ? &timing : nullptr);
    a.compute_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - begin).count() / steps_per_frame;
    for (const auto* values : {&a.bodies.x, &a.bodies.y, &a.bodies.z, &a.bodies.vx, &a.bodies.vy, &a.bodies.vz})
        for (auto value : *values) if (!std::isfinite(value))
            throw std::runtime_error("Simulacija je izasla iz numerickog opsega. Resetujte stanje.");
    a.steps += steps_per_frame;
    a.tree_leaves = timing.tree_leaves;
    update_status(a);
}
COLORREF blend(COLORREF a, COLORREF b, double t) {
    t = std::clamp(t, 0.0, 1.0);
    return RGB(int(GetRValue(a) + (GetRValue(b) - GetRValue(a)) * t),
        int(GetGValue(a) + (GetGValue(b) - GetGValue(a)) * t),
        int(GetBValue(a) + (GetBValue(b) - GetBValue(a)) * t));
}
void paint(const App& a) {
    PAINTSTRUCT info;
    HDC screen = BeginPaint(a.window, &info);
    RECT client{}; GetClientRect(a.window, &client);
    const int width = client.right, height = client.bottom, left = px(a, panel_width);
    if (width <= left || height <= 0) { EndPaint(a.window, &info); return; }
    HDC dc = CreateCompatibleDC(screen);
    HBITMAP bitmap = CreateCompatibleBitmap(screen, width, height);
    if (!dc || !bitmap) {
        if (bitmap) DeleteObject(bitmap);
        if (dc) DeleteDC(dc);
        EndPaint(a.window, &info); return;
    }
    const auto old_bitmap = SelectObject(dc, bitmap);
    FillRect(dc, &client, a.panel_brush);
    SelectObject(dc, GetStockObject(DC_BRUSH)); SelectObject(dc, GetStockObject(DC_PEN));
    const COLORREF background = RGB(9, 16, 29);
    RECT canvas{left, 0, width, height}; SetDCBrushColor(dc, background);
    FillRect(dc, &canvas, HBRUSH(GetStockObject(DC_BRUSH)));
    SelectObject(dc, a.font); SetBkMode(dc, TRANSPARENT);
    const view3d::Viewport viewport{double(left + px(a, 20)), double(px(a, 64)),
        double(width - left - px(a, 40)), double(height - px(a, 132))};
    const int saved = SaveDC(dc);
    IntersectClipRect(dc, left + px(a, 8), px(a, 60), width - px(a, 8), height - px(a, 60));
    const auto line = [&](view3d::Vec3 from, view3d::Vec3 to, COLORREF color) {
        view3d::Point p{}, q{};
        if (!view3d::project(from, a.camera, viewport, p) || !view3d::project(to, a.camera, viewport, q)) return;
        if (std::max({std::abs(p.x), std::abs(p.y), std::abs(q.x), std::abs(q.y)}) > 1e6) return;
        SetDCPenColor(dc, color); MoveToEx(dc, int(p.x), int(p.y), nullptr); LineTo(dc, int(q.x), int(q.y));
    };
    // Grid and box describe the initial region, never a physical boundary.
    const view3d::Vec3 center{(a.lower.x + a.upper.x) / 2, (a.lower.y + a.upper.y) / 2, (a.lower.z + a.upper.z) / 2};
    const double extent = std::max({a.upper.x - a.lower.x, a.upper.z - a.lower.z, 0.4}) * 0.6;
    for (int k = -5; k <= 5; ++k) {
        const double offset = extent * k / 5;
        const auto color = k == 0 ? RGB(41, 66, 89) : RGB(24, 39, 57);
        line({center.x + offset, a.lower.y, center.z - extent}, {center.x + offset, a.lower.y, center.z + extent}, color);
        line({center.x - extent, a.lower.y, center.z + offset}, {center.x + extent, a.lower.y, center.z + offset}, color);
    }
    std::array<view3d::Vec3, 8> corners{};
    for (int k = 0; k < 8; ++k) corners[k] = {k & 1 ? a.upper.x : a.lower.x,
        k & 2 ? a.upper.y : a.lower.y, k & 4 ? a.upper.z : a.lower.z};
    for (int k = 0; k < 8; ++k)
        for (int axis : {1, 2, 4}) if (!(k & axis)) line(corners[k], corners[k | axis], RGB(49, 69, 93));

    struct Particle { view3d::Point point; std::size_t index; };
    std::vector<Particle> particles; particles.reserve(a.bodies.size());
    for (std::size_t i = 0; i < a.bodies.size(); ++i) {
        view3d::Point p{};
        if (view3d::project({a.bodies.x[i], a.bodies.y[i], a.bodies.z[i]}, a.camera, viewport, p))
            particles.push_back({p, i});
    }
    std::sort(particles.begin(), particles.end(), [](const auto& p, const auto& q) { return p.point.depth > q.point.depth; });
    SelectObject(dc, GetStockObject(NULL_PEN));
    for (const auto& particle : particles) {
        const auto p = particle.point;
        if (p.x < left - 16 || p.x > width + 16 || p.y < 40 || p.y > height - 40) continue;
        const double depth_scale = a.camera.radius * 3.6 / p.depth;
        const int r = std::max(1, int(std::lround(std::clamp((a.bodies.size() > 2000 ? 1.7 : 2.6) * a.dpi * depth_scale, 1.0, 10.0 * a.dpi))));
        const double z_color = 0.5 + 0.5 * (double(a.bodies.z[particle.index]) - a.camera.target.z) / a.camera.radius;
        const auto base = a.clustered && particle.index % 2 ? RGB(255, 182, 104)
            : blend(RGB(85, 218, 234), RGB(166, 151, 255), z_color);
        const double light = std::clamp(0.75 + (a.camera.distance - p.depth) / (3 * a.camera.radius), 0.3, 1.0);
        const auto color = blend(background, base, light);
        const int x = int(p.x), y = int(p.y);
        SetDCBrushColor(dc, blend(background, color, 0.22));
        Ellipse(dc, x - r - 2, y - r - 2, x + r + 3, y + r + 3);
        SetDCBrushColor(dc, color); Ellipse(dc, x - r, y - r, x + r + 1, y + r + 1);
    }
    RestoreDC(dc, saved);
    // The orientation gizmo stays visible even when all bodies leave the view.
    SelectObject(dc, GetStockObject(DC_PEN));
    const int gx = left + px(a, 50), gy = height - px(a, 92), length = px(a, 30);
    const std::array<view3d::Vec3, 3> directions{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    const COLORREF colors[]{RGB(255, 119, 124), RGB(113, 224, 168), RGB(116, 170, 255)};
    auto orientation = a.camera; orientation.target = {};
    for (int k = 0; k < 3; ++k) {
        const auto q = view3d::camera_space(directions[k], orientation);
        const int x = gx + int(q.x * length), y = gy - int(q.y * length);
        SetDCPenColor(dc, colors[k]); MoveToEx(dc, gx, gy, nullptr); LineTo(dc, x, y);
        SetTextColor(dc, colors[k]); const wchar_t axis = L'X' + k; TextOutW(dc, x + 3, y - 7, &axis, 1);
    }
    SetTextColor(dc, RGB(229, 237, 249));
    RECT title{left + px(a, 24), px(a, 20), width - px(a, 20), px(a, 46)};
    DrawTextW(dc, L"Gravitaciona simulacija / 3D prostor", -1, &title, DT_LEFT | DT_SINGLELINE);
    SetTextColor(dc, RGB(151, 171, 194));
    RECT hint{left + px(a, 24), height - px(a, 44), width - px(a, 12), height - px(a, 8)};
    DrawTextW(dc, L"Povuci mišem: rotacija  |  Točak: zum  |  Okvir: početni opseg\nX / Y / Z fizika  |  dt = 0.001  |  2 koraka po osvježavanju", -1, &hint, DT_LEFT);
    BitBlt(screen, 0, 0, width, height, dc, 0, 0, SRCCOPY);
    SelectObject(dc, old_bitmap); DeleteObject(bitmap); DeleteDC(dc); EndPaint(a.window, &info);
}
HWND child(App& a, const wchar_t* kind, const wchar_t* caption, DWORD style,
           int id, int x, int y, int width, int height) {
    HWND h = CreateWindowExW(std::wstring(kind) == L"EDIT" ? WS_EX_CLIENTEDGE : 0, kind, caption,
        WS_CHILD | WS_VISIBLE | style, px(a, x), px(a, y), px(a, width), px(a, height),
        a.window, reinterpret_cast<HMENU>(INT_PTR(id)), GetModuleHandleW(nullptr), nullptr);
    if (!h) throw std::runtime_error("Nije moguce napraviti kontrolu.");
    SendMessageW(h, WM_SETFONT, WPARAM(a.font), TRUE); return h;
}
void create_controls(App& a) {
    const auto title = child(a, L"STATIC", L"N-body 3D", 0, 0, 22, 14, 256, 34);
    SendMessageW(title, WM_SETFONT, WPARAM(a.heading), TRUE);
    child(a, L"STATIC", L"Perspektiva / CPU paralelizacija", 0, 0, 22, 50, 256, 20);
    const auto cpu = L"Jezgre: " + (a.physical ? std::to_wstring(a.physical) : L"?") + L"   Logički: " + std::to_wstring(a.logical);
    child(a, L"STATIC", cpu.c_str(), 0, 0, 22, 74, 256, 18);
    const auto threads = L"Broj CPU niti (1-" + std::to_wstring(a.logical) + L")";
    const wchar_t* fields[]{L"Broj tijela (1-10000)", L"Seed početnog stanja", L"Početni raspored",
        L"Implementacija", threads.c_str(), L"Theta (Barnes-Hut)"};
    for (int k = 0; k < 6; ++k) child(a, L"STATIC", fields[k], 0, 0, 22, 100 + 44 * k, k >= 4 ? 122 : 256, 18);
    child(a, L"STATIC", L"Red FMM-a (1-6)", 0, 0, 154, 276, 124, 18);
    child(a, L"STATIC", L"Gravitacija (G)", 0, 0, 154, 320, 124, 18);
    child(a, L"EDIT", L"1024", ES_NUMBER | WS_TABSTOP, count_id, 22, 118, 256, 26);
    child(a, L"EDIT", L"42", ES_NUMBER | WS_TABSTOP, seed_id, 22, 162, 188, 26);
    child(a, L"BUTTON", L"Novi", WS_TABSTOP, random_id, 218, 162, 60, 26);
    const auto dist = child(a, L"COMBOBOX", L"", CBS_DROPDOWNLIST | WS_VSCROLL | WS_TABSTOP, distribution_id, 22, 206, 256, 180);
    for (auto label : {L"Ravnomjerno / 3D kocka", L"Dva 3D klastera"}) SendMessageW(dist, CB_ADDSTRING, 0, LPARAM(label));
    SendMessageW(dist, CB_SETCURSEL, 0, 0);
    const auto backend = child(a, L"COMBOBOX", L"", CBS_DROPDOWNLIST | WS_VSCROLL | WS_TABSTOP, backend_id, 22, 250, 256, 320);
    for (auto label : labels) SendMessageW(backend, CB_ADDSTRING, 0, LPARAM(label));
    const auto index = std::find(nbody::backends.begin(), nbody::backends.end(), a.backend) - nbody::backends.begin();
    SendMessageW(backend, CB_SETCURSEL, index, 0);
    child(a, L"EDIT", std::to_wstring(std::min(4, a.logical)).c_str(), ES_NUMBER | WS_TABSTOP, threads_id, 22, 294, 122, 26);
    child(a, L"EDIT", std::to_wstring(a.config.fmm_order).c_str(), ES_NUMBER | WS_TABSTOP, fmm_order_id, 154, 294, 124, 26);
    child(a, L"EDIT", L"0.5", WS_TABSTOP, theta_id, 22, 338, 122, 26);
    child(a, L"EDIT", L"1", WS_TABSTOP, gravity_id, 154, 338, 124, 26);
    child(a, L"STATIC", L"Kapacitet lista", 0, 0, 22, 375, 122, 18);
    child(a, L"EDIT", std::to_wstring(a.config.leaf_capacity).c_str(), ES_NUMBER | WS_TABSTOP,
        leaf_capacity_id, 154, 368, 124, 26);
    child(a, L"BUTTON", L"Pokreni simulaciju", BS_DEFPUSHBUTTON | WS_TABSTOP, start_id, 22, 400, 256, 30);
    child(a, L"BUTTON", L"Resetuj", WS_TABSTOP, reset_id, 22, 436, 122, 26);
    child(a, L"BUTTON", L"Uklopi 3D", WS_TABSTOP, fit_id, 154, 436, 124, 26);
    child(a, L"BUTTON", L"Perspektiva", WS_TABSTOP, perspective_id, 22, 468, 122, 26);
    child(a, L"BUTTON", L"XY", WS_TABSTOP, xy_id, 154, 468, 58, 26);
    child(a, L"BUTTON", L"XZ", WS_TABSTOP, xz_id, 220, 468, 58, 26);
    const auto orbit = child(a, L"BUTTON", L"Automatska rotacija", BS_AUTOCHECKBOX | WS_TABSTOP, orbit_id, 22, 498, 256, 20);
    SendMessageW(orbit, BM_SETCHECK, BST_CHECKED, 0);
    child(a, L"STATIC", L"", 0, status_id, 22, 522, 256, 120);
}
LRESULT CALLBACK window_proc(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* a = reinterpret_cast<App*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        a = static_cast<App*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        a->window = window; SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(a));
    }
    if (!a) return DefWindowProcW(window, message, wparam, lparam);
    try {
        switch (message) {
        case WM_CREATE:
            a->physical = core_count(); a->dpi = GetDpiForWindow(window) / 96.0;
            a->font = CreateFontW(-px(*a, 14), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
                OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, DEFAULT_PITCH, L"Segoe UI");
            a->heading = CreateFontW(-px(*a, 27), 0, 0, 0, FW_SEMIBOLD, FALSE, FALSE, FALSE, DEFAULT_CHARSET,
                OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS, CLEARTYPE_QUALITY, DEFAULT_PITCH, L"Segoe UI");
            a->panel_brush = CreateSolidBrush(RGB(245, 247, 251));
            create_controls(*a); reset(*a); a->last_tick = std::chrono::steady_clock::now();
            if (!SetTimer(window, 1, 16, nullptr)) throw std::runtime_error("Nije moguce pokrenuti tajmer.");
            return 0;
        case WM_COMMAND: {
            const int id = LOWORD(wparam);
            if (HIWORD(wparam) == BN_CLICKED) {
                if (id == start_id) {
                    if (!a->running && a->dirty) reset(*a);
                    a->running = !a->running; update_controls(*a); update_status(*a);
                } else if (id == reset_id) reset(*a);
                else if (id == fit_id) fit_view(*a);
                else if (id == orbit_id) a->orbit = SendMessageW(control(*a, orbit_id), BM_GETCHECK, 0, 0) == BST_CHECKED;
                else if (id == perspective_id || id == xy_id || id == xz_id) {
                    a->camera.yaw = id == perspective_id ? 0.65 : 0;
                    a->camera.pitch = id == perspective_id ? 0.38 : id == xz_id ? std::acos(-1.0) / 2 : 0;
                    if (id != perspective_id) { a->orbit = false; SendMessageW(control(*a, orbit_id), BM_SETCHECK, BST_UNCHECKED, 0); }
                    fit_view(*a);
                } else if (id == random_id) {
                    std::random_device random;
                    SetWindowTextW(control(*a, seed_id), std::to_wstring((std::uint64_t(random()) << 32) | random()).c_str());
                }
            } else if (id >= count_id && id <= leaf_capacity_id && (HIWORD(wparam) == EN_CHANGE || HIWORD(wparam) == CBN_SELCHANGE)) {
                a->dirty = true;
                if (control(*a, start_id)) { update_controls(*a); update_status(*a); }
            }
            InvalidateRect(window, nullptr, FALSE); return 0;
        }
        case WM_TIMER: {
            const auto now = std::chrono::steady_clock::now();
            const double elapsed = std::clamp(std::chrono::duration<double>(now - a->last_tick).count(), 0.0, 0.25);
            a->last_tick = now;
            if (a->running) {
                advance(*a);
                if (a->orbit && !a->dragging) a->camera.yaw = std::remainder(a->camera.yaw + elapsed * 0.15, 2 * std::acos(-1.0));
                InvalidateRect(window, nullptr, FALSE);
            }
            return 0;
        }
        case WM_LBUTTONDOWN:
            if (GET_X_LPARAM(lparam) >= px(*a, panel_width)) {
                a->dragging = true; a->mouse = {GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
                a->orbit = false; SendMessageW(control(*a, orbit_id), BM_SETCHECK, BST_UNCHECKED, 0); SetCapture(window);
            }
            return 0;
        case WM_MOUSEMOVE:
            if (a->dragging) {
                const POINT p{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
                a->camera.yaw += (p.x - a->mouse.x) * 0.008 / a->dpi;
                a->camera.pitch = std::clamp(a->camera.pitch + (p.y - a->mouse.y) * 0.008 / a->dpi, -1.55, 1.55);
                a->mouse = p; InvalidateRect(window, nullptr, FALSE);
            }
            return 0;
        case WM_LBUTTONUP:
            if (a->dragging) { a->dragging = false; ReleaseCapture(); }
            return 0;
        case WM_CAPTURECHANGED: a->dragging = false; return 0;
        case WM_MOUSEWHEEL: {
            POINT p{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)}; ScreenToClient(window, &p);
            if (p.x >= px(*a, panel_width)) {
                a->camera.distance = std::clamp(a->camera.distance * std::pow(0.85, GET_WHEEL_DELTA_WPARAM(wparam) / 120.0),
                    a->camera.radius * 0.1, a->camera.radius * 1e5);
                InvalidateRect(window, nullptr, FALSE);
            }
            return 0;
        }
        case WM_PAINT: paint(*a); return 0;
        case WM_ERASEBKGND: return 1;
        case WM_CTLCOLORSTATIC:
            SetTextColor(HDC(wparam), RGB(34, 49, 70)); SetBkColor(HDC(wparam), RGB(245, 247, 251));
            return LRESULT(a->panel_brush);
        case WM_SIZE: InvalidateRect(window, nullptr, FALSE); return 0;
        case WM_GETMINMAXINFO: {
            RECT work{}; SystemParametersInfoW(SPI_GETWORKAREA, 0, &work, 0);
            auto* limits = reinterpret_cast<MINMAXINFO*>(lparam);
            limits->ptMinTrackSize = {std::min(px(*a, 940), int(work.right - work.left)), std::min(px(*a, 710), int(work.bottom - work.top))};
            return 0;
        }
        case WM_DESTROY: KillTimer(window, 1); PostQuitMessage(0); return 0;
        }
    } catch (const std::exception& e) {
        a->running = false;
        if (control(*a, start_id)) { update_controls(*a); update_status(*a); }
        MessageBoxA(window, e.what(), "N-body 3D - provjerite postavke", MB_OK | MB_ICONWARNING);
        if (message == WM_CREATE) return -1;
        return 0;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}
} // namespace

int WINAPI WinMain(HINSTANCE instance, HINSTANCE, LPSTR, int show) {
    SetProcessDPIAware(); omp_set_dynamic(0);
    App app;
    WNDCLASSW cls{}; cls.lpfnWndProc = window_proc; cls.hInstance = instance;
    cls.hCursor = LoadCursorW(nullptr, IDC_ARROW); cls.lpszClassName = L"NBodySimulation3D";
    if (!RegisterClassW(&cls)) return 1;
    RECT work{}; SystemParametersInfoW(SPI_GETWORKAREA, 0, &work, 0);
    const int width = std::min(1320, int(work.right - work.left) - 24), height = std::min(850, int(work.bottom - work.top) - 24);
    HWND window = CreateWindowExW(0, cls.lpszClassName, L"N-body CPU - 3D simulacija",
        WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN, work.left + 12, work.top + 12, width, height,
        nullptr, nullptr, instance, &app);
    if (window) ShowWindow(window, show);
    MSG message{}; int result = 0;
    if (window) while ((result = GetMessageW(&message, nullptr, 0, 0)) > 0) {
        if (!IsDialogMessageW(window, &message)) { TranslateMessage(&message); DispatchMessageW(&message); }
    }
    DeleteObject(app.font); DeleteObject(app.heading); DeleteObject(app.panel_brush);
    return !window || result == -1 ? 1 : int(message.wParam);
}

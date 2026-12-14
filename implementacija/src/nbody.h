#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <vector>

namespace nbody {

// Real određuje preciznost stanja i izlaznih ubrzanja. NBODY_DOUBLE bira FP64.
// FP64 referenca i unutrašnji proračun FMM-a koriste double u oba builda.
#ifdef NBODY_DOUBLE
using Real = double;
#else
using Real = float;
#endif

enum class Backend { sequential, blocked, simd, openmp, openmp_simd,
    bh_sequential, bh_optimized, bh_openmp, bh_simd, bh_openmp_simd,
    fmm_sequential, fmm_optimized, fmm_openmp, fmm_simd, fmm_openmp_simd };
constexpr std::array backends = {Backend::sequential, Backend::blocked,
    Backend::simd, Backend::openmp, Backend::openmp_simd,
    Backend::bh_sequential, Backend::bh_optimized, Backend::bh_openmp,
    Backend::bh_simd, Backend::bh_openmp_simd,
    Backend::fmm_sequential, Backend::fmm_optimized, Backend::fmm_openmp,
    Backend::fmm_simd, Backend::fmm_openmp_simd};

// Direct koristi velicine blokova. Hijerarhijske metode dijele granice podjele,
// ali imaju nezavisne kriterije aproksimacije. Vrijednost 0 iskljucuje aproksimaciju.
struct Config {
    Real gravity = 1;
    Real epsilon = Real(0.01);
    std::size_t target_block = 32;
    std::size_t source_block = 256;
    Real theta = Real(0.5);
    std::size_t leaf_capacity = 8;
    std::size_t max_depth = 32;
    std::size_t fmm_order = 4;
    Real fmm_separation = Real(0.5);
};

// Za Barnes-Hut i FMM odvajamo pripremu stabla od racunanja sila. Vremena su zidna,
// a ukupno vrijeme javnog poziva dodatno uključuje pripremu izlaza i validaciju.
struct SolverTiming {
    double tree_seconds = 0;
    double force_seconds = 0;
    std::size_t tree_nodes = 0;
    std::size_t tree_depth = 0;
    std::size_t tree_leaves = 0;
    std::size_t fmm_m2l_pairs = 0;
    std::size_t fmm_p2p_pairs = 0;
    double fmm_m2l_seconds = 0;
};

// Odvojeni nizovi olakšavaju uzastopno čitanje položaja i SIMD obradu.
// Brzine se mijenjaju u integratoru, a solver samo čita položaje i mase.
struct Bodies {
    std::vector<Real> x, y, z;
    std::vector<Real> vx, vy, vz;
    std::vector<Real> mass;

    explicit Bodies(std::size_t count = 0);
    std::size_t size() const { return mass.size(); }
};

struct Acceleration {
    std::vector<Real> x, y, z;
};

// Referenca uvijek sabira u double preciznosti, čak i u FP32 programu.
// Tako se mjeri greška sile bez uvođenja generičkih struktura podataka.
struct Reference {
    std::vector<double> x, y, z;
};

struct Error {
    double relative_l2 = 0;
    double max_absolute = 0;
};

std::string_view name(Backend backend);
Backend parse_backend(std::string_view value);
bool parallel(Backend backend);
bool barnes_hut_backend(Backend backend);
bool fmm_backend(Backend backend);
void validate(const Bodies& bodies, const Config& config);
Bodies initial_state(std::size_t count, std::uint64_t seed, std::string_view distribution);

// Ove funkcije imaju iste ulaze i izlaze. Poziv accelerations() prvo
// provjerava ulaz i priprema izlazne nizove, pa bira traženu verziju.
void sequential(const Bodies&, Acceleration&, const Config&);
void blocked(const Bodies&, Acceleration&, const Config&);
void simd(const Bodies&, Acceleration&, const Config&);
void openmp(const Bodies&, Acceleration&, const Config&);
void openmp_simd(const Bodies&, Acceleration&, const Config&);
void barnes_hut(const Bodies&, Acceleration&, const Config&, Backend, SolverTiming* = nullptr);
void fmm(const Bodies&, Acceleration&, const Config&, Backend, SolverTiming* = nullptr);
void accelerations(const Bodies&, Acceleration&, const Config&, Backend, SolverTiming* = nullptr);

Reference reference_forces(const Bodies&, const Config&);
Error compare(const Acceleration&, const Reference&);
void step(Bodies&, Acceleration&, const Config&, Backend, double dt, SolverTiming* = nullptr);
double energy(const Bodies&, const Config&);
std::array<double, 3> momentum(const Bodies&);

} // namespace nbody

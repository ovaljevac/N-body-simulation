#include "src/nbody.h"

#include <omp.h>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

// Profilisati jednu izvedbu po procesu. Ispravnost se prethodno provjerava
// nbody_tests i nbody_bench programima, izvan profilisanog procesa.
static std::size_t integer(const std::string& text) {
    std::size_t result{};
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), result);
    if (error != std::errc{} || end != text.data() + text.size())
        throw std::invalid_argument("Neispravan cijeli broj");
    return result;
}

static double cpu_seconds() {
#ifdef _WIN32
    FILETIME created{}, exited{}, kernel{}, user{};
    if (!GetProcessTimes(GetCurrentProcess(), &created, &exited, &kernel, &user))
        throw std::runtime_error("GetProcessTimes nije uspio");
    const auto ticks = [](FILETIME t) {
        return (std::uint64_t(t.dwHighDateTime) << 32) | t.dwLowDateTime;
    };
    return double(ticks(kernel) + ticks(user)) * 1e-7;
#else
    return 0; // CPU metrika je trenutno podrzana samo za Windows.
#endif
}

int main(int argc, char** argv) {
    try {
        std::size_t n = 8192, steps = 0;
        int threads = 4;
        double duration = 12;
        std::string distribution = "uniform", mode = "force";
        auto backend = nbody::Backend::sequential;
        nbody::Config config;
        for (int i = 1; i < argc; ++i) {
            const std::string key = argv[i];
            if (key == "--help") {
                std::cout << "nbody_profile --backend NAME --n N --threads P --seconds S\n"
                          << " --steps K (umjesto trajanja) --distribution uniform|clustered\n"
                          << " --mode force|simulate --theta T --leaf-capacity L\n"
                          << " --fmm-order 1..6 --fmm-separation S (0 <= S < 1)\n"
                          << "Seed=42, dt=0.001, FP32/FP64 se bira pri build-u.\n";
                return 0;
            }
            if (++i == argc) throw std::invalid_argument("Nedostaje vrijednost opcije");
            const std::string value = argv[i];
            if (key == "--backend") backend = nbody::parse_backend(value);
            else if (key == "--n") n = integer(value);
            else if (key == "--steps") steps = integer(value);
            else if (key == "--threads") {
                const auto p = integer(value);
                if (p == 0 || p > 1024) throw std::invalid_argument("Neispravan broj niti");
                threads = int(p);
            }
            else if (key == "--seconds" || key == "--theta" || key == "--fmm-separation") {
                std::size_t used{};
                const double number = std::stod(value, &used);
                if (used != value.size() || !std::isfinite(number))
                    throw std::invalid_argument("Neispravan realan broj");
                if (key == "--seconds") duration = number;
                else if (key == "--theta") config.theta = nbody::Real(number);
                else config.fmm_separation = nbody::Real(number);
            }
            else if (key == "--leaf-capacity") config.leaf_capacity = integer(value);
            else if (key == "--fmm-order") config.fmm_order = integer(value);
            else if (key == "--distribution") distribution = value;
            else if (key == "--mode") mode = value;
            else throw std::invalid_argument("Nepoznata opcija " + key);
        }
        if (n == 0 || duration <= 0 || (mode != "force" && mode != "simulate"))
            throw std::invalid_argument("Neispravna velicina, trajanje ili rezim");
        omp_set_dynamic(0);
        omp_set_num_threads(threads);
        int actual_threads = 1;
        #pragma omp parallel reduction(max:actual_threads)
        actual_threads = omp_get_num_threads();
        auto bodies = nbody::initial_state(n, 42, distribution);
        nbody::Acceleration acceleration;
        nbody::accelerations(bodies, acceleration, config, backend);
        nbody::SolverTiming timing;
        double tree = 0, force = 0, fmm_m2l = 0;
        std::size_t iterations = 0;
        const double cpu_start = cpu_seconds();
        const auto start = std::chrono::steady_clock::now();
        double elapsed = 0;
        do {
            if (mode == "force") nbody::accelerations(bodies, acceleration, config, backend, &timing);
            else nbody::step(bodies, acceleration, config, backend, 0.001, &timing);
            tree += timing.tree_seconds;
            force += timing.force_seconds;
            fmm_m2l += timing.fmm_m2l_seconds;
            ++iterations;
            elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        } while (steps ? iterations < steps : elapsed < duration);
        const double cpu = cpu_seconds() - cpu_start;
        double checksum = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (!std::isfinite(acceleration.x[i]) || !std::isfinite(acceleration.y[i]) ||
                !std::isfinite(acceleration.z[i])) throw std::runtime_error("Nekonacno ubrzanje");
            checksum += double(i + 1) * (double(acceleration.x[i]) + acceleration.y[i] + acceleration.z[i]);
        }
        std::cout << "backend,n,threads,distribution,mode,iterations,wall_seconds,cpu_seconds,average_active_cores,seconds_per_step,tree_seconds_per_step,force_seconds_per_step,checksum,fmm_m2l_seconds_per_step\n"
                  << std::setprecision(17) << nbody::name(backend) << ',' << n << ','
                  << (nbody::parallel(backend) ? actual_threads : 1) << ',' << distribution << ',' << mode << ','
                  << iterations << ',' << elapsed << ',' << cpu << ',' << cpu / elapsed << ','
                  << elapsed / iterations << ',' << tree / iterations << ',' << force / iterations << ',' << checksum
                  << ',' << fmm_m2l / iterations << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Greska: " << error.what() << '\n';
        return 1;
    }
}

#include "nbody.h"
#include "octree.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace nbody {
namespace {

// Čvorovi su u jednom nizu, redom roditelj pa njegova podstabla. Raspon
// begin/end opisuje članove u order, a next preskače cijelo podstablo.
struct Node {
    std::size_t begin = 0, end = 0, next = 0;
    double width = 0;
    Real mass = 0, x = 0, y = 0, z = 0;
    bool leaf = true;
};

// order cuva prostorni redoslijed izvornih indeksa, rank daje obratno mapiranje.
// scratch sluzi samo podjeli pri gradnji; izlaz uvijek koristi izvorni indeks.
struct Tree {
    std::vector<Node> nodes;
    std::vector<std::array<std::size_t, 8>> children;
    bool store_children = false;
    std::vector<std::size_t> order, rank, scratch;
    // SIMD izvori su u istom prostornom poretku kao order. Priprema se
    // ukljucuje u tree_seconds i potrebna je samo SIMD izvedbama.
    std::vector<Real> x, y, z, mass;
    std::size_t depth = 0, leaves = 0;
};

std::size_t build_node(Tree& tree, const Bodies& bodies, const Config& config,
                       std::size_t begin, std::size_t end,
                       const octree::Cube& cube, std::size_t depth) {
    const auto index = tree.nodes.size();
    tree.nodes.emplace_back();
    if (tree.store_children) tree.children.emplace_back();
    tree.depth = std::max(tree.depth, depth);
    Node node;
    node.begin = begin;
    node.end = end;
    node.width = 2 * cube.half;

    // Masa i centar mase pripremaju se u double preciznosti, a zatim čuvaju
    // u Real kao ostali fizički podaci. Pomjerena suma smanjuje gubitak cifara.
    const auto anchor = tree.order[begin];
    double mass = 0, x = 0, y = 0, z = 0;
    bool coincident = true;
    for (auto k = begin; k < end; ++k) {
        const auto i = tree.order[k];
        const double m = bodies.mass[i];
        mass += m;
        x += m * (double(bodies.x[i]) - bodies.x[anchor]);
        y += m * (double(bodies.y[i]) - bodies.y[anchor]);
        z += m * (double(bodies.z[i]) - bodies.z[anchor]);
        coincident = coincident && bodies.x[i] == bodies.x[anchor]
            && bodies.y[i] == bodies.y[anchor] && bodies.z[i] == bodies.z[anchor];
    }
    node.mass = Real(mass);
    node.x = Real(double(bodies.x[anchor]) + x / mass);
    node.y = Real(double(bodies.y[anchor]) + y / mass);
    node.z = Real(double(bodies.z[anchor]) + z / mass);
    if (!std::isfinite(node.mass) || !std::isfinite(node.x) ||
        !std::isfinite(node.y) || !std::isfinite(node.z)) {
        throw std::invalid_argument("Masa ili centar mase stabla prelazi numericki opseg");
    }

    // Svaki izvor ulazi u tačno jedan oktant. Jednake pozicije i maksimalna
    // dubina završavaju kao višestruki list, umjesto beskonačnog dijeljenja.
    if (end - begin > config.leaf_capacity && depth < config.max_depth && !coincident && cube.half > 0) {
        const auto offsets = octree::partition(bodies, cube.center, tree.order, tree.scratch, begin, end);
        node.leaf = false;
        for (int child = 0; child < 8; ++child) {
            if (offsets[child] == offsets[child + 1]) continue;
            const auto child_index = build_node(tree, bodies, config, offsets[child], offsets[child + 1],
                                                octree::child_cube(cube, child), depth + 1);
            if (tree.store_children) tree.children[index][child] = child_index;
        }
    }
    tree.leaves += node.leaf;
    node.next = tree.nodes.size();
    tree.nodes[index] = node;
    return index;
}

// Korijenska kocka obuhvata sve tri ose, pa se gradi zajednicko stablo.
// Mala ekspanzija granice cuva krajnje tacke, a rank se popunjava nakon podjele.
Tree build_tree(const Bodies& bodies, const Config& config, bool simd_sources, bool store_children) {
    Tree tree;
    tree.store_children = store_children;
    tree.order.resize(bodies.size());
    tree.rank.resize(bodies.size());
    tree.scratch.resize(bodies.size());
    std::iota(tree.order.begin(), tree.order.end(), 0);
    if (bodies.size() == 0) return tree;
    build_node(tree, bodies, config, 0, bodies.size(), octree::bounding_cube(bodies), 0);
    for (std::size_t k = 0; k < tree.order.size(); ++k) tree.rank[tree.order[k]] = k;
    if (simd_sources) {
        tree.x.resize(bodies.size()); tree.y.resize(bodies.size());
        tree.z.resize(bodies.size()); tree.mass.resize(bodies.size());
        for (std::size_t k = 0; k < tree.order.size(); ++k) {
            const auto i = tree.order[k];
            tree.x[k] = bodies.x[i]; tree.y[k] = bodies.y[i];
            tree.z[k] = bodies.z[i]; tree.mass[k] = bodies.mass[i];
        }
    }
    return tree;
}

bool accept(const Node& node, const Tree& tree, const Bodies& bodies, std::size_t target, Real theta) {
    // Čvor koji sadrži cilj uvijek otvaramo: njegova ukupna masa uključuje
    // i cilj. Članstvo se provjerava indeksom, bez nepouzdanih poređenja granica.
    const auto rank = tree.rank[target];
    if (theta == 0 || (rank >= node.begin && rank < node.end)) return false;
    const double dx = double(node.x) - bodies.x[target];
    const double dy = double(node.y) - bodies.y[target];
    const double dz = double(node.z) - bodies.z[target];
    // Ovo je width/distance < theta bez dodatnog korijena. Geometrijska
    // udaljenost bira aproksimaciju; epsilon se koristi tek u fizickoj sili.
    return node.width * node.width < double(theta) * theta * (dx * dx + dy * dy + dz * dz);
}

// Ista gravitaciona formula vazi za pojedinacni izvor i prihvacenu grupu.
// Grupa daje ukupnu masu i centar mase, uz isti epsilon kao Direct proracun.
void add_force(const Bodies& bodies, std::size_t target, Real x, Real y, Real z,
               Real mass, const Config& config, Real& ax, Real& ay, Real& az) {
    const Real dx = x - bodies.x[target], dy = y - bodies.y[target], dz = z - bodies.z[target];
    const Real inverse = Real(1) / std::sqrt(dx * dx + dy * dy + dz * dz + config.epsilon * config.epsilon);
    const Real factor = config.gravity * mass * inverse * inverse * inverse;
    ax += dx * factor;
    ay += dy * factor;
    az += dz * factor;
}

// U listu nema grupne aproksimacije: sabiraju se pojedinacna djelovanja.
// Preskacemo vlastiti indeks, ali razlicita tijela na istoj poziciji ostaju izvori.
void leaf_force(const Node& node, const Tree& tree, const Bodies& bodies, std::size_t target,
                const Config& config, Real& ax, Real& ay, Real& az) {
    for (auto k = node.begin; k < node.end; ++k) {
        const auto source = tree.order[k];
        if (source == target) continue;
        add_force(bodies, target, bodies.x[source], bodies.y[source], bodies.z[source],
                  bodies.mass[source], config, ax, ay, az);
    }
}

// Vektorizuju se nezavisne interakcije unutar jednog lista, nad uzastopnim
// SoA izvorima. Obilazak i kriterij otvaranja ostaju isti kao u bh_optimized.
void leaf_range_simd(const Tree& tree, std::size_t begin, std::size_t end,
                     Real xi, Real yi, Real zi, const Config& config,
                     Real& ax, Real& ay, Real& az) {
    const Real* x = tree.x.data(); const Real* y = tree.y.data();
    const Real* z = tree.z.data(); const Real* mass = tree.mass.data();
    const Real epsilon2 = config.epsilon * config.epsilon;
    Real sx = 0, sy = 0, sz = 0;
    #pragma omp simd reduction(+:sx,sy,sz)
    for (std::size_t k = begin; k < end; ++k) {
        const Real dx = x[k] - xi, dy = y[k] - yi, dz = z[k] - zi;
        const Real inverse = Real(1) / std::sqrt(dx * dx + dy * dy + dz * dz + epsilon2);
        const Real factor = config.gravity * mass[k] * inverse * inverse * inverse;
        sx += dx * factor; sy += dy * factor; sz += dz * factor;
    }
    ax += sx; ay += sy; az += sz;
}

void leaf_force_simd(const Node& node, const Tree& tree, const Bodies& bodies, std::size_t target,
                     const Config& config, Real& ax, Real& ay, Real& az) {
    const auto rank = tree.rank[target];
    const Real xi = bodies.x[target], yi = bodies.y[target], zi = bodies.z[target];
    // Vlastiti izvor izostavljamo prije SIMD petlje; rubni i kratki listovi
    // time ne trebaju maskirano grananje, a razlicite poklopljene tacke ostaju.
    if (rank >= node.begin && rank < node.end) {
        leaf_range_simd(tree, node.begin, rank, xi, yi, zi, config, ax, ay, az);
        leaf_range_simd(tree, rank + 1, node.end, xi, yi, zi, config, ax, ay, az);
    } else {
        leaf_range_simd(tree, node.begin, node.end, xi, yi, zi, config, ax, ay, az);
    }
}

// Osnovni obilazak prati osam djece rekurzivno. Listovi se računaju direktno,
// a prihvaćeni udaljeni čvor daje jedno djelovanje iz svog centra mase.
void recursive_force(std::size_t index, const Tree& tree, const Bodies& bodies, std::size_t target,
                     const Config& config, Real& ax, Real& ay, Real& az) {
    const auto& node = tree.nodes[index];
    if (node.leaf) {
        leaf_force(node, tree, bodies, target, config, ax, ay, az);
    } else if (accept(node, tree, bodies, target, config.theta)) {
        add_force(bodies, target, node.x, node.y, node.z, node.mass, config, ax, ay, az);
    } else {
        for (auto child : tree.children[index]) {
            if (child != 0) recursive_force(child, tree, bodies, target, config, ax, ay, az);
        }
    }
}

// Optimizovani obilazak ne koristi rekurziju ni pomoćni stek. Otvaranje ide
// na sljedeći čvor; prihvaćanje/list ide na next, iza cijelog podstabla.
void iterative_force(const Tree& tree, const Bodies& bodies, std::size_t target,
                     const Config& config, Real& ax, Real& ay, Real& az, bool simd_leaves = false) {
    std::size_t index = 0;
    while (index < tree.nodes.size()) {
        const auto& node = tree.nodes[index];
        if (node.leaf) {
            // Kraci list od cetiri izvora nema ni puni 128-bitni FP32 vektor;
            // scalarna putanja izbjegava cijenu pripreme i SIMD redukcije.
            if (simd_leaves && node.end - node.begin >= 4)
                leaf_force_simd(node, tree, bodies, target, config, ax, ay, az);
            else leaf_force(node, tree, bodies, target, config, ax, ay, az);
            index = node.next;
        } else if (accept(node, tree, bodies, target, config.theta)) {
            add_force(bodies, target, node.x, node.y, node.z, node.mass, config, ax, ay, az);
            index = node.next;
        } else {
            ++index;
        }
    }
}

} // namespace

// Svaki poziv ponovo gradi stablo trenutnih polozaja. Sve izvedbe dijele
// tu gradnju i kriterij otvaranja; razlikuju se obilaskom i raspodjelom ciljeva.
void barnes_hut(const Bodies& bodies, Acceleration& acceleration, const Config& config,
                Backend backend, SolverTiming* timing) {
    const auto start = std::chrono::steady_clock::now();
    const bool simd = backend == Backend::bh_simd || backend == Backend::bh_openmp_simd;
    const auto tree = build_tree(bodies, config, simd, backend == Backend::bh_sequential);
    const auto built = std::chrono::steady_clock::now();
    if (backend == Backend::bh_sequential) {
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            Real ax = 0, ay = 0, az = 0;
            recursive_force(0, tree, bodies, i, config, ax, ay, az);
            acceleration.x[i] = ax;
            acceleration.y[i] = ay;
            acceleration.z[i] = az;
        }
    } else if (backend == Backend::bh_optimized) {
        // Bliski ciljevi obicno citaju slicne cvorove, sto pomaze kesu.
        // Upis preko izvornog i zadrzava rezultat u istom poretku kao Bodies.
        for (auto i : tree.order) {
            Real ax = 0, ay = 0, az = 0;
            iterative_force(tree, bodies, i, config, ax, ay, az);
            acceleration.x[i] = ax;
            acceleration.y[i] = ay;
            acceleration.z[i] = az;
        }
    } else if (backend == Backend::bh_simd) {
        for (auto i : tree.order) {
            Real ax = 0, ay = 0, az = 0;
            iterative_force(tree, bodies, i, config, ax, ay, az, true);
            acceleration.x[i] = ax; acceleration.y[i] = ay; acceleration.z[i] = az;
        }
    } else if (backend == Backend::bh_openmp_simd) {
        #pragma omp parallel for schedule(static)
        for (std::size_t k = 0; k < tree.order.size(); ++k) {
            const auto i = tree.order[k];
            Real ax = 0, ay = 0, az = 0;
            iterative_force(tree, bodies, i, config, ax, ay, az, true);
            acceleration.x[i] = ax; acceleration.y[i] = ay; acceleration.z[i] = az;
        }
    } else {
        // Stablo je već završeno i sve niti ga samo čitaju. Prostorno bliski
        // ciljevi dijele se statički, a svaka nit upisuje svoj izlazni element.
        #pragma omp parallel for schedule(static)
        for (std::size_t k = 0; k < tree.order.size(); ++k) {
            const auto i = tree.order[k];
            Real ax = 0, ay = 0, az = 0;
            iterative_force(tree, bodies, i, config, ax, ay, az);
            acceleration.x[i] = ax;
            acceleration.y[i] = ay;
            acceleration.z[i] = az;
        }
    }
    const auto finished = std::chrono::steady_clock::now();
    if (timing) {
        timing->tree_seconds = std::chrono::duration<double>(built - start).count();
        timing->force_seconds = std::chrono::duration<double>(finished - built).count();
        timing->tree_nodes = tree.nodes.size();
        timing->tree_depth = tree.depth;
        timing->tree_leaves = tree.leaves;
    }
}

} // namespace nbody

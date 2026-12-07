#include "nbody.h"
#include "octree.h"

#include <chrono>
#include <functional>
#include <utility>

namespace nbody {
namespace {

using octree::Point;
using Clock = std::chrono::steady_clock;
constexpr int max_degree = 7; // potencijal reda p+1 daje ubrzanje reda p
constexpr int max_terms = (max_degree + 1) * (max_degree + 2) * (max_degree + 3) / 6;
using Coefficients = std::array<double, max_terms>;
using Exponent = std::array<int, 3>;

Point difference(const Point& a, const Point& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

Point position(const Bodies& bodies, std::size_t i) {
    return {bodies.x[i], bodies.y[i], bodies.z[i]};
}

Point scaled(Point v, double divisor) {
    for (double& value : v) value /= divisor;
    return v;
}

double length(const Point& v) {
    return std::hypot(v[0], v[1], v[2]);
}

struct Term {
    Exponent power;
    int degree;
    std::array<int, 3> first, second;
};

struct Translation {
    int a, b, sum;
    double binomial;
};

int choose(int n, int k) {
    int value = 1;
    for (int j = 1; j <= k; ++j) value = value * (n + 1 - j) / j;
    return value;
}

struct Expansion {
    std::vector<Term> terms;
    std::vector<Translation> translations;
    std::vector<std::size_t> row_offsets;

    explicit Expansion(int degree) {
        int index[max_degree + 1][max_degree + 1][max_degree + 1]{};
        for (int n = 0; n <= degree; ++n) {
            for (int x = 0; x <= n; ++x) {
                for (int y = 0; y <= n - x; ++y) {
                    const int z = n - x - y;
                    index[x][y][z] = int(terms.size());
                    terms.push_back({{x, y, z}, n,
                        {x ? index[x - 1][y][z] : -1, y ? index[x][y - 1][z] : -1, z ? index[x][y][z - 1] : -1},
                        {x > 1 ? index[x - 2][y][z] : -1, y > 1 ? index[x][y - 2][z] : -1, z > 1 ? index[x][y][z - 2] : -1}});
                }
            }
        }
        for (int a = 0; a < int(terms.size()); ++a) {
            row_offsets.push_back(translations.size());
            const auto [x, y, z] = terms[a].power;
            for (int b = 0; b < int(terms.size()) && terms[a].degree + terms[b].degree <= degree; ++b) {
                const auto [i, j, k] = terms[b].power;
                translations.push_back({a, b, index[x + i][y + j][z + k],
                    double(choose(x+i, i) * choose(y+j, j) * choose(z+k, k))});
            }
        }
        row_offsets.push_back(translations.size());
    }
};

std::array<double, max_degree + 1> powers(double x) {
    std::array<double, max_degree + 1> result{1};
    for (int i = 1; i <= max_degree; ++i) result[i] = x * result[i - 1];
    return result;
}

Coefficients monomials(const Expansion& expansion, const Point& v) {
    const auto x = powers(v[0]), y = powers(v[1]), z = powers(v[2]);
    Coefficients result{};
    for (std::size_t i = 0; i < expansion.terms.size(); ++i) {
        const auto [a, b, c] = expansion.terms[i].power;
        result[i] = x[a] * y[b] * z[c];
    }
    return result;
}

struct Cell {
    octree::Cube cube;
    std::array<std::size_t, 8> children{};
    std::size_t begin = 0, end = 0, parent = 0;
    double radius = 0;
    bool leaf = true;
    std::vector<std::size_t> far, near;
};

struct Tree {
    std::vector<Cell> cells;
    std::vector<std::vector<std::size_t>> levels;
    std::vector<std::size_t> order;
    std::size_t leaves = 0;
};

struct Sources {
    std::vector<double> x, y, z, mass;

    void pack(const Bodies& bodies, const std::vector<std::size_t>& order) {
        x.resize(order.size()); y.resize(order.size()); z.resize(order.size()); mass.resize(order.size());
        for (std::size_t k = 0; k < order.size(); ++k) {
            const auto i = order[k];
            x[k] = bodies.x[i]; y[k] = bodies.y[i]; z[k] = bodies.z[i]; mass[k] = bodies.mass[i];
        }
    }
};

std::size_t build_cell(Tree& tree, const Bodies& bodies, const Config& config,
    std::vector<std::size_t>& scratch, const octree::Cube& cube,
    std::size_t begin, std::size_t end, std::size_t parent, std::size_t depth) {
    const auto id = tree.cells.size();
    tree.cells.emplace_back();
    if (tree.levels.size() == depth) tree.levels.emplace_back();
    tree.levels[depth].push_back(id);
    Cell cell;
    cell.cube = cube;
    cell.begin = begin;
    cell.end = end;
    cell.parent = parent;
    const auto first = position(bodies, tree.order[begin]);
    bool coincident = true;
    double max_squared = 0;
    for (auto k = begin; k < end; ++k) {
        const auto point = position(bodies, tree.order[k]);
        coincident = coincident && point == first;
        if (cube.half > 0) {
            const auto [x, y, z] = scaled(difference(point, cube.center), cube.half);
            max_squared = std::max(max_squared, x*x + y*y + z*z);
        }
    }
    cell.radius = cube.half * std::sqrt(max_squared);
    if (end - begin > config.leaf_capacity && depth < config.max_depth && !coincident && cube.half / 2 > 0) {
        cell.leaf = false;
        const auto offsets = octree::partition(bodies, cube.center, tree.order, scratch, begin, end);
        for (int child = 0; child < 8; ++child) {
            if (offsets[child] == offsets[child + 1]) continue;
            cell.children[child] = build_cell(tree, bodies, config, scratch, octree::child_cube(cube, child),
                offsets[child], offsets[child + 1], id, depth + 1);
        }
    }
    tree.leaves += cell.leaf;
    tree.cells[id] = std::move(cell);
    return id;
}

// Svaki uredjeni par raspona ili se prihvata cijeli ili se dijeli po jednoj
// strani. Time svaki par tijela pripada jednoj udaljenoj ili bliskoj interakciji.
void interactions(Tree& tree, std::size_t target, std::size_t source, double separation) {
    auto& t = tree.cells[target];
    const auto& s = tree.cells[source];
    if ((t.end <= s.begin || s.end <= t.begin) &&
        t.radius + s.radius < separation * length(difference(t.cube.center, s.cube.center))) {
        t.far.push_back(source);
    } else if (t.leaf && s.leaf) {
        t.near.push_back(source);
    } else if (s.leaf || (!t.leaf && t.cube.half >= s.cube.half)) {
        for (auto child : t.children) if (child) interactions(tree, child, source, separation);
    } else {
        for (auto child : s.children) if (child) interactions(tree, target, child, separation);
    }
}

void p2m(const Expansion& expansion, const Tree& tree, const Cell& cell, const Bodies& bodies,
         Coefficients& multipole) {
    for (auto k = cell.begin; k < cell.end; ++k) {
        const auto i = tree.order[k];
        const auto u = scaled(difference(cell.cube.center, position(bodies, i)), cell.cube.half);
        const auto terms = monomials(expansion, u);
        for (std::size_t j = 0; j < expansion.terms.size(); ++j) multipole[j] += bodies.mass[i] * terms[j];
    }
}

void m2m(const Expansion& expansion, const Tree& tree, const Cell& cell,
         const std::vector<Coefficients>& multipoles, Coefficients& parent) {
    for (auto child : cell.children) {
        if (!child) continue;
        const auto& cube = tree.cells[child].cube;
        const auto shift = monomials(expansion, scaled(difference(cell.cube.center, cube.center), cell.cube.half));
        const auto ratio = powers(cube.half / cell.cube.half);
        for (const auto& term : expansion.translations) {
            parent[term.sum] += term.binomial * shift[term.b] * ratio[expansion.terms[term.a].degree]
                * multipoles[child][term.a];
        }
    }
}

// Taylor u bezdimenzijskom pomaku w: k(w) = (1 + 2*(R/d)*w + w*w)^(-1/2)/d.
// Identitet Q (w.grad k) = -(k/2) (w.grad Q) daje koeficijente po rastucem redu.
Coefficients kernel(const Expansion& expansion, const Point& r, double distance) {
    const auto unit = scaled(r, distance);
    Coefficients result{1 / distance};
    for (std::size_t i = 1; i < expansion.terms.size(); ++i) {
        const auto& term = expansion.terms[i];
        double linear = 0, quadratic = 0;
        for (int axis = 0; axis < 3; ++axis) {
            if (term.first[axis] >= 0) linear += unit[axis] * result[term.first[axis]];
            if (term.second[axis] >= 0) quadratic += result[term.second[axis]];
        }
        result[i] = -((2 * term.degree - 1) * linear + (term.degree - 1) * quadratic) / term.degree;
    }
    return result;
}

// Jednak pomak daje isti kernel unutar poziva sa fiksnim epsilon. Ograniceni
// cache po niti izbjegava brave i zadrzava isti redoslijed sabiranja.
struct KernelCache {
    struct Entry {
        Point displacement;
        Coefficients coefficients;
        double distance;
        bool valid = false;
    };
    std::array<Entry, 64> entries;

    static void fill(Entry& entry, const Expansion& expansion, const Point& displacement, double epsilon) {
        entry.displacement = displacement;
        entry.distance = std::hypot(length(displacement), epsilon);
        entry.coefficients = kernel(expansion, displacement, entry.distance);
        entry.valid = true;
    }

    const Entry& get(const Expansion& expansion, const Point& displacement, double epsilon) {
        std::size_t hash = 0;
        for (double coordinate : displacement) {
            hash ^= std::hash<double>{}(coordinate) + 0x9e3779b9U + (hash << 6) + (hash >> 2);
        }
        auto& entry = entries[hash % entries.size()];
        if (!entry.valid || entry.displacement != displacement) {
            fill(entry, expansion, displacement, epsilon);
        }
        return entry;
    }
};

void m2l(const Expansion& expansion, const Cell& target, const Cell& source,
         const Coefficients& multipole, Coefficients& local, double epsilon, KernelCache* cache) {
    const auto r = difference(target.cube.center, source.cube.center);
    KernelCache::Entry fresh;
    if (!cache) KernelCache::fill(fresh, expansion, r, epsilon);
    const auto& entry = cache ? cache->get(expansion, r, epsilon) : fresh;
    const double d = entry.distance;
    const auto t = powers(target.cube.half / d), s = powers(source.cube.half / d);
    Coefficients scaled_source{};
    for (std::size_t i = 0; i < expansion.terms.size(); ++i)
        scaled_source[i] = s[expansion.terms[i].degree] * multipole[i];
    // Konstanta lokalnog potencijala nema gradijent ni nakon L2L prenosa.
    for (std::size_t a = 1; a < expansion.terms.size(); ++a) {
        double sum = 0;
        for (auto i = expansion.row_offsets[a]; i < expansion.row_offsets[a + 1]; ++i) {
            const auto& term = expansion.translations[i];
            sum += term.binomial * entry.coefficients[term.sum] * scaled_source[term.b];
        }
        local[a] += sum * t[expansion.terms[a].degree];
    }
}

void l2l(const Expansion& expansion, const Cell& parent, const Cell& child,
         const Coefficients& parent_local, Coefficients& child_local) {
    const auto shift = monomials(expansion, scaled(difference(child.cube.center, parent.cube.center), parent.cube.half));
    const auto ratio = powers(child.cube.half / parent.cube.half);
    for (const auto& term : expansion.translations) {
        child_local[term.a] += term.binomial * shift[term.b] * ratio[expansion.terms[term.a].degree]
            * parent_local[term.sum];
    }
}

Point l2p(const Expansion& expansion, const Cell& target, const Coefficients& local, const Point& point) {
    Point acceleration{};
    const auto terms = monomials(expansion, scaled(difference(point, target.cube.center), target.cube.half));
    for (std::size_t j = 1; j < expansion.terms.size(); ++j) {
        const auto& term = expansion.terms[j];
        for (int axis = 0; axis < 3; ++axis) {
            if (term.first[axis] >= 0)
                acceleration[axis] += local[j] * term.power[axis] * terms[term.first[axis]];
        }
    }
    return scaled(acceleration, target.cube.half);
}

void p2p(const Tree& tree, const Cell& source, const Bodies& bodies, std::size_t i,
         const Point& point, double epsilon2, Point& acceleration) {
    for (auto k = source.begin; k < source.end; ++k) {
        const auto j = tree.order[k];
        if (i == j) continue;
        const auto [x, y, z] = difference(position(bodies, j), point);
        const double inverse = 1 / std::sqrt(x*x + y*y + z*z + epsilon2);
        const double factor = (double(bodies.mass[j]) * inverse) * inverse;
        acceleration[0] += (x * inverse) * factor;
        acceleration[1] += (y * inverse) * factor;
        acceleration[2] += (z * inverse) * factor;
    }
}

// Izvorni podaci su u prostornom redoslijedu, a raspon je bez vlastitog indeksa.
void p2p_simd_range(const Sources& sources, std::size_t begin, std::size_t end,
                   const Point& target, double epsilon2, Point& acceleration) {
    const auto [xi, yi, zi] = target;
    const double* x = sources.x.data(); const double* y = sources.y.data();
    const double* z = sources.z.data(); const double* mass = sources.mass.data();
    double ax = 0, ay = 0, az = 0;
    #pragma omp simd reduction(+:ax,ay,az)
    for (std::size_t j = begin; j < end; ++j) {
        const double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
        const double inverse = 1 / std::sqrt(dx*dx + dy*dy + dz*dz + epsilon2);
        const double factor = (mass[j] * inverse) * inverse;
        ax += (dx * inverse) * factor;
        ay += (dy * inverse) * factor;
        az += (dz * inverse) * factor;
    }
    acceleration[0] += ax; acceleration[1] += ay; acceleration[2] += az;
}

void p2p_simd(const Sources& sources, const Cell& source, std::size_t target_rank,
              const Point& target, double epsilon2, Point& acceleration) {
    if (source.begin <= target_rank && target_rank < source.end) {
        p2p_simd_range(sources, source.begin, target_rank, target, epsilon2, acceleration);
        p2p_simd_range(sources, target_rank + 1, source.end, target, epsilon2, acceleration);
    } else {
        p2p_simd_range(sources, source.begin, source.end, target, epsilon2, acceleration);
    }
}

} // namespace

void fmm(const Bodies& bodies, Acceleration& acceleration, const Config& config, Backend backend, SolverTiming* timing) {
    if (config.fmm_order == 0 || config.fmm_order >= max_degree ||
        !std::isfinite(config.fmm_separation) || config.fmm_separation < 0 || config.fmm_separation >= 1) {
        throw std::invalid_argument("FMM zahtijeva red 1..6 i kriterij razdvajanja u [0,1)");
    }
    if (bodies.size() == 0) return;

    const auto start = Clock::now();
    const bool threaded = parallel(backend);
    const bool vectorized = backend == Backend::fmm_simd || backend == Backend::fmm_openmp_simd;
    const bool reuse_kernel = backend != Backend::fmm_sequential;
    Tree tree;
    tree.order.resize(bodies.size());
    std::iota(tree.order.begin(), tree.order.end(), 0);
    {
        std::vector<std::size_t> scratch(bodies.size());
        build_cell(tree, bodies, config, scratch, octree::bounding_cube(bodies), 0, bodies.size(), 0, 0);
    }
    if (config.fmm_separation > 0) {
        interactions(tree, 0, 0, config.fmm_separation);
    } else {
        // Tacan rezim koristi jedan izvorni raspon po listu, bez kvadratne liste.
        for (auto& cell : tree.cells) if (cell.leaf) cell.near.push_back(0);
    }
    Sources sources;
    if (vectorized) sources.pack(bodies, tree.order);
    const auto built = Clock::now();
    const bool has_far = std::any_of(tree.cells.begin(), tree.cells.end(),
        [](const Cell& cell) { return !cell.far.empty(); });
    const Expansion expansion(int(config.fmm_order) + 1);
    std::vector<Coefficients> multipoles(has_far ? tree.cells.size() : 0);
    std::vector<Coefficients> locals(has_far ? tree.cells.size() : 0);
    const double epsilon2 = double(config.epsilon) * config.epsilon;
    Clock::time_point m2l_begin, m2l_end;

    #pragma omp parallel if(threaded)
    {
        KernelCache cache;
        if (has_far) {
            for (auto level = tree.levels.rbegin(); level != tree.levels.rend(); ++level) {
                #pragma omp for schedule(static)
                for (std::size_t at = 0; at < level->size(); ++at) {
                    const auto id = (*level)[at];
                    const auto& cell = tree.cells[id];
                    if (cell.leaf) p2m(expansion, tree, cell, bodies, multipoles[id]);
                    else m2m(expansion, tree, cell, multipoles, multipoles[id]);
                }
            }
            if (timing) {
                #pragma omp single
                m2l_begin = Clock::now();
            }
            #pragma omp for schedule(dynamic, 8)
            for (std::size_t id = 0; id < tree.cells.size(); ++id) {
                const auto& target = tree.cells[id];
                for (auto source : target.far) {
                    m2l(expansion, target, tree.cells[source], multipoles[source], locals[id],
                        config.epsilon, reuse_kernel ? &cache : nullptr);
                }
            }
            if (timing) {
                #pragma omp master
                m2l_end = Clock::now();
            }
            for (std::size_t depth = 1; depth < tree.levels.size(); ++depth) {
                const auto& level = tree.levels[depth];
                #pragma omp for schedule(static)
                for (std::size_t at = 0; at < level.size(); ++at) {
                    const auto id = level[at];
                    const auto parent = tree.cells[id].parent;
                    l2l(expansion, tree.cells[parent], tree.cells[id], locals[parent], locals[id]);
                }
            }
        }
        #pragma omp for schedule(dynamic, 8)
        for (std::size_t id = 0; id < tree.cells.size(); ++id) {
            const auto& target = tree.cells[id];
            if (!target.leaf) continue;
            for (auto k = target.begin; k < target.end; ++k) {
                const auto i = tree.order[k];
                const auto point = position(bodies, i);
                Point value{};
                if (has_far) value = l2p(expansion, target, locals[id], point);
                for (auto source : target.near) {
                    const auto& cell = tree.cells[source];
                    if (vectorized && cell.end - cell.begin >= 4)
                        p2p_simd(sources, cell, k, point, epsilon2, value);
                    else
                        p2p(tree, cell, bodies, i, point, epsilon2, value);
                }
                acceleration.x[i] = Real(config.gravity * value[0]);
                acceleration.y[i] = Real(config.gravity * value[1]);
                acceleration.z[i] = Real(config.gravity * value[2]);
            }
        }
    }
    if (timing) {
        timing->tree_seconds = std::chrono::duration<double>(built - start).count();
        timing->force_seconds = std::chrono::duration<double>(Clock::now() - built).count();
        timing->tree_nodes = tree.cells.size();
        timing->tree_depth = tree.levels.size() - 1;
        timing->tree_leaves = tree.leaves;
        if (has_far) timing->fmm_m2l_seconds = std::chrono::duration<double>(m2l_end - m2l_begin).count();
        for (const auto& cell : tree.cells) {
            timing->fmm_m2l_pairs += cell.far.size();
            timing->fmm_p2p_pairs += cell.near.size();
        }
    }
}

} // namespace nbody

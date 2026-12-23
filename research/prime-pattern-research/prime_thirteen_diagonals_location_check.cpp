// Independent step-first enumeration for the eight diagonal reconstructions.
// A, B, C are the low, middle and high bits of the image number.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for this census.
#endif

namespace {
constexpr int limit = 536838145, fixed_step = 30030, first = 14933623;
using Cell = std::pair<int, int>;  // zero-based row and signed offset
using Image = std::set<Cell>;
using Library = std::array<Image, 32>;
using Histogram = std::array<std::uint64_t, 32>;

bool prime(int n) {
    if (n < 2) return false;
    for (int t = 2; t*t <= n; ++t)
        if (n % t == 0) return false;
    return true;
}

std::array<Image, 8> images() {
    Image base;
    for (int r = 0; r < 13; ++r)
        for (int x = -6; x <= 6; ++x)
            if (prime(first + fixed_step*r + x)) base.emplace(r, x);

    auto diagonals = [](const Image& cells) {
        std::array<int, 50> counts{};
        for (auto [r, x] : cells) {
            ++counts[r+x+6];
            ++counts[25+r-x+6];
        }
        return counts;
    };

    std::array<Image, 8> all;
    for (int id = 0; id < 8; ++id) {
        Image& s = all[id];
        s = base;
        auto exchange = [&](Cell u, Cell v, Cell w, Cell z) {
            assert(s.count(u) && s.count(v) && !s.count(w) && !s.count(z));
            s.erase(u);
            s.erase(v);
            s.insert(w);
            s.insert(z);
        };
        if (id & 1) exchange({0,0}, {12,0}, {6,-6}, {6,6});
        if (id & 2) exchange({2,4}, {10,0}, {4,6}, {8,-2});
        if (id & 4) exchange({3,0}, {11,4}, {5,-2}, {9,6});
        assert(s.size() == 35 && diagonals(s) == diagonals(base));
        for (int j = 0; j < id; ++j) assert(s != all[j]);
    }
    return all;
}

Image orient(const Image& image, int op) {
    Image transformed;
    for (auto [row, offset] : image) {
        int y = row - 6, x = offset;
        if (op & 4) std::swap(x, y);
        if (op & 1) x = -x;
        if (op & 2) y = -y;
        transformed.emplace(y + 6, x);
    }
    return transformed;
}

using Projections = std::array<int, 50>;

int line(Cell cell, int sign) {
    auto [r, x] = cell;
    return sign > 0 ? r+6+x : 25+r+6-x;
}

Projections project(const Image& s) {
    Projections totals{};
    for (Cell cell : s) {
        ++totals[line(cell, 1)];
        ++totals[line(cell, -1)];
    }
    return totals;
}

std::set<Image> reconstruct(const Projections& target, int a, int d) {
    Image required, free;
    for (int r = 0; r < 13; ++r)
        for (int x = -6; x <= 6; ++x)
            if (std::gcd(a + r*d + x, 6) == 1) free.emplace(r, x);
    while (true) {
        const auto before = free.size();
        const auto used = project(required), available = project(free);
        for (int k = 0; k < 50; ++k) {
            const int need = target[k] - used[k];
            if (need < 0 || need > available[k]) return {};
            if (!available[k] || (need && need < available[k])) continue;
            for (auto it = free.begin(); it != free.end(); ) {
                if (line(*it, k < 25 ? 1 : -1) == k) {
                    if (need) required.insert(*it);
                    it = free.erase(it);
                } else {
                    ++it;
                }
            }
            // Refresh both projections after a forced line.
            break;
        }
        if (before == free.size()) break;
    }
    assert(free.size() <= 12);
    std::set<Image> found;
    for (int bits = 0; bits < (1 << free.size()); ++bits) {
        Image s = required;
        int j = 0;
        for (Cell cell : free)
            if (bits & (1 << j++)) s.insert(cell);
        if (project(s) == target) found.insert(s);
    }
    return found;
}

Library oriented_images() {
    const auto base = images();
    Library out;
    for (int op = 0; op < 8; ++op) {
        const auto target = project(orient(base[0], op));
        // Four occupied corners. Starts 7,8,9 imply a corner equal
        // to 1,14,15 respectively. Hence no exceptions at 2 or 3.
        for (int k : {0, 24, 25, 49}) assert(target[k] == 1);
        std::set<Image> found, expected;
        for (int a = 0; a < 6; ++a) {
            for (int d = 0; d < 6; ++d) {
                const auto solutions = reconstruct(target, a, d);
                found.insert(solutions.begin(), solutions.end());
            }
        }
        if (op < 4) {
            for (int i = 0; i < 8; ++i) {
                out[8*op+i] = orient(base[i], op);
                expected.insert(out[8*op+i]);
            }
        }
        assert(found == expected);
        std::cout << "Orientation " << op << " reconstructed " << found.size() << "\n";
    }
    return out;
}

bool clear(const Image& image, int a, int d, int p, bool skip_top) {
    for (auto [r, x] : image) {
        if (skip_top && r == 0) continue;
        if ((a + r*d + x) % p == 0) return false;
    }
    return true;
}

std::vector<int> initial_residues(const Image& image) {
    // Off the first row all values are >= 7+13-6 = 14, so none
    // can equal a tested divisor here. No step assumption is needed.
    for (int p : {2, 3, 5, 7})
        for (int d = 1; d < p; ++d)
            for (int a = 0; a < p; ++a)
                assert(!clear(image, a, d, p, true));

    std::vector<int> starts;
    for (int a = 0; a < 210; ++a) {
        bool allowed = true;
        for (int p : {2, 3, 5, 7})
            if (!clear(image, a, 0, p, true)) allowed = false;
        if (allowed) starts.push_back(a);
    }
    assert(starts.size() == 2);
    if (starts.front() == 17) {
        assert((starts == std::vector<int>{17, 107}));
        // After a horizontal reflection a=17 can put small primes in
        // the first row. Some later mark is a proper multiple of 11
        // for every step. The ordinary lift at 11 rejects a=17.
        for (int d = 0; d < 11; ++d) assert(!clear(image, 17, d, 11, true));
    } else {
        assert((starts == std::vector<int>{103, 193}));
    }
    // Hence even the least mark is >= 97. The initial tests through
    // 61 are exact without equality corrections; 1 is also impossible.
    for (int a : starts)
        for (int p : {2, 3, 5, 7}) assert(clear(image, a, 0, p, false));
    return starts;
}

struct Placement {
    int id, a, d;
};

struct Stage {
    Histogram all{}, fixed{}, smaller{};
    void count(Placement v) {
        ++all[v.id];
        if (v.d == fixed_step) ++fixed[v.id];
        if (v.d < fixed_step) ++smaller[v.id];
    }
};

std::uint64_t total(const Histogram& h) {
    return std::accumulate(h.begin(), h.end(), std::uint64_t{0});
}

struct Census {
    std::array<Stage, 62> early{};
    std::vector<Placement> fixed19, all61;

    void scan(int id, const Image& image) {
        const auto starts = initial_residues(image);
        // For each actual step, only lift the first coordinate. The
        // progression period is 210*11*13*17*23. Test 19 separately.
        std::array<std::vector<std::vector<unsigned char>>, 62> ok;
        for (int p = 11; p <= 61; ++p) {
            if (!prime(p)) continue;
            ok[p].resize(p);
            for (int d = 0; d < p; ++d)
                for (int a = 0; a < p; ++a)
                    ok[p][d].push_back(clear(image, a, d, p, false));
        }

        std::vector<int> current, next;
        for (int d = 210; 7+12*d+6 <= limit; d += 210) {
            const int last = limit - 12*d - 6;
            current = starts;
            int period = 210;
            for (int p : {11, 13, 17, 23}) {
                const auto& good = ok[p][d % p];
                next.clear();
                for (int r : current) {
                    // Extend the nonnegative representative in every
                    // possible way. Subsequent lifts only increase a.
                    for (int a = r; a < p*period && a <= last; a += period)
                        if (good[a % p]) next.push_back(a);
                }
                current.swap(next);
                period *= p;
                if (current.empty()) break;
                if (p == 17 && d == fixed_step) {
                    for (int r : current)
                        for (int a = r; a <= last; a += period)
                            if (ok[19][d % 19][a % 19]) fixed19.push_back({id, a, d});
                }
            }
            const auto& pass19 = ok[19][d % 19];
            for (int r : current) {
                for (int a = r; a <= last; a += period) {
                    if (!pass19[a % 19]) continue;
                    const Placement v{id, a, d};
                    early[23].count(v);
                    for (int p : {29, 31, 37, 41, 43, 47, 53, 59, 61}) {
                        if (!ok[p][d % p][a % p]) break;
                        early[p].count(v);
                        if (p == 61) all61.push_back(v);
                    }
                }
            }
        }
    }
};

std::uint64_t subtotal(const Histogram& h, int op) {
    if (op == -1) return total(h);
    const auto first_cell = h.begin() + 8*op;
    return std::accumulate(first_cell, first_cell + 8, std::uint64_t{0});
}

void print_stage(int p, const Stage& counts) {
    std::cout << p << " pooled " << total(counts.all) << " identity " << subtotal(counts.all, 0)
              << " fixed " << subtotal(counts.fixed, 0) << " smaller " << subtotal(counts.smaller, 0)
              << " H V HV";
    for (int op = 1; op < 4; ++op) std::cout << " " << subtotal(counts.all, op);
    std::cout << " pooled_fixed " << total(counts.fixed) << " pooled_smaller " << total(counts.smaller);
    std::cout << "\n";
}

void check_tail(const Library& pictures, const Census& census,
                const std::vector<Placement>& seeds, int cutoff) {
    // Start afresh, dividing the actual 35 values. Equality with the
    // prime under test is allowed throughout. A single nontrivial
    // divisor suffices to exclude a placement at this cutoff.
    const bool fixed = cutoff == 19;
    std::vector<Placement> live = seeds, next;
    assert(live.size() > 1);
    Stage previous;
    for (Placement v : live) previous.count(v);
    std::cout << (fixed ? "Fixed" : "Free") << " step, starting cutoff " << cutoff << "\n";
    for (int p = 2; p*p <= limit; ++p) {
        if (!prime(p)) continue;
        next.clear();
        Stage survivors;
        for (Placement v : live) {
            assert(v.a >= 7 && v.d >= 13 && v.a + 12*v.d + 6 <= limit);
            bool pass = true;
            for (auto [r, x] : pictures[v.id]) {
                const int n = v.a + r*v.d + x;
                if (n <= 1 || (n != p && n % p == 0)) {
                    pass = false;
                    break;
                }
            }
            if (pass) {
                next.push_back(v);
                survivors.count(v);
            }
        }
        if (p <= cutoff) assert(next.size() == seeds.size());
        // A replay starting at 61 only contains the survivors at 61.
        if (p >= cutoff && p >= 23 && p <= 61) {
            if (fixed) assert(survivors.all == census.early[p].fixed);
            else assert(survivors.all == census.early[p].all);
        }
        if (p >= cutoff && (p <= 251 || live.size() != next.size())) print_stage(p, survivors);
        for (int op = -1; op < 4; ++op) {
            const auto old = subtotal(previous.all, op), now = subtotal(survivors.all, op);
            if (now > 1 || old == now) continue;
            std::cout << "Orientation " << op << " at " << p << " reduced from " << old
                      << " to " << now << "\n";
            for (Placement v : live) {
                if (op >= 0 && v.id/8 != op) continue;
                std::cout << "orientation " << v.id/8 << " image " << v.id%8
                          << " a " << v.a << " D " << v.d;
                for (auto [r, x] : pictures[v.id]) {
                    const int n = v.a + r*v.d + x;
                    if (n != p && n % p == 0)
                        std::cout << " blocked (" << r << "," << x << ")=" << n << "=" << p << "*" << n/p;
                }
                std::cout << "\n";
            }
        }
        previous = survivors;
        live.swap(next);
        // Go beyond 251 only if competitors remain. The final test below
        // uses independent trial division through each square root.
        if (live.size() == 1 && p >= 251) break;
    }
    assert(live.size() == 1);
    for (Placement v : live) {
        std::cout << "Survivor image " << v.id << " a " << v.a << " D " << v.d << "\n";
        for (auto [r, x] : pictures[v.id]) assert(prime(v.a + r*v.d + x));
    }
    assert(std::any_of(live.begin(), live.end(), [](Placement v) {
        return v.id == 0 && v.a == first && v.d == fixed_step;
    }));
}
} // namespace

int main() {
    const auto pictures = oriented_images();
    Census census;
    for (int id = 0; id < 32; ++id) census.scan(id, pictures[id]);
    for (int p = 23; p < 61; ++p)
        if (prime(p)) print_stage(p, census.early[p]);
    check_tail(pictures, census, census.fixed19, 19);
    check_tail(pictures, census, census.all61, 61);
}

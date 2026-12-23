// Bound fixed 12-pixel rankings, then compare the two learned rankings
// with random mask permutations shared by all evaluation millions.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

#ifdef NDEBUG
#error Enable certificate and input checks.
#endif

namespace {
constexpr unsigned million = 1'000'000, first = 391, last = 450;
constexpr unsigned step = 30'030, low = first*million - 6*step;
constexpr unsigned high = last*million, mask_count = 1 << 12;
constexpr int64_t scale = 1'000'000'000;
using Order = std::array<unsigned, mask_count>;

struct Cell {
    unsigned count = 0, failures = 0;
};

struct Group {
    std::array<Cell, mask_count> cells{};
    std::array<unsigned, 65> early_hits{};
    unsigned count = 0, through64 = 0, passes = 0;
};
using Panel = std::array<std::vector<Group>, 2>;

bool prime_padding(unsigned p) {
    for (unsigned d = 3; d*d <= p; d += 2)
        if (p % d == 0) return false;
    return true;
}

Panel load(const std::filesystem::path& directory) {
    constexpr unsigned historical = 4'847'601, prize = 5'914'770;
    assert(file_size(directory/"records.bin") == 7*(historical+prize));
    assert(file_size(directory/"more.bin") == prize);
    std::ifstream records(directory/"records.bin", std::ios::binary);
    std::ifstream more(directory/"more.bin", std::ios::binary);
    records.seekg(7*historical);
    struct Row {
        uint32_t p;
        unsigned char density, hit;
    };
    std::vector<Row> rows;
    rows.reserve(2'700'000);
    // Mark every prime neighbor, including exponents failing through 32.
    std::vector<bool> prime((high + 6*step - low)/2);
    unsigned previous = 333*million, eligible = 0;
    for (unsigned i = 0; i < prize; ++i) {
        unsigned char record[7];
        records.read(reinterpret_cast<char*>(record), sizeof(record));
        const unsigned hit = more.get();
        assert(records && more && hit <= 128 && record[6] == (hit <= 32 ? hit : 0));
        static_assert(std::endian::native == std::endian::little);
        uint32_t p;
        std::memcpy(&p, record, sizeof(p));
        assert(p > previous && p < high && (p & 1));
        previous = p;
        if (p >= low) prime[(p-low)/2] = true;
        if (record[6]) continue;
        ++eligible;
        if (p >= first*million) rows.push_back({p, record[4], static_cast<unsigned char>(hit)});
    }
    assert(eligible == 5'107'068);
    for (unsigned p = high + 1; p < high + 6*step; p += 2)
        prime[(p-low)/2] = prime_padding(p);

    Panel panel;
    for (auto& groups : panel) groups.resize(last-first);
    for (const auto& [p, density, hit] : rows) {
        unsigned mask = 0;
        for (unsigned j = 0; j < 13; ++j) {
            if (j == 6) continue;
            const unsigned neighbor = p - 6*step + j*step;
            if (prime[(neighbor-low)/2]) mask |= 1U << (j < 6 ? j : j-1);
        }
        assert(std::popcount(mask) == density);
        auto& g = panel[(p%4)/2][p/million-first];
        ++g.count;
        g.through64 += hit == 0 || hit > 64;
        if (hit && hit <= 64) ++g.early_hits[hit];
        g.passes += hit == 0;
        ++g.cells[mask].count;
        g.cells[mask].failures += hit != 0;
    }
    return panel;
}

struct Fraction {
    int64_t num, den;

    Fraction reduced() const {
        const auto divisor = std::gcd(num, den);
        return {num/divisor, den/divisor};
    }
    long double value() const { return static_cast<long double>(num)/den; }
};

std::ostream& operator<<(std::ostream& out, Fraction x) {
    return out << x.num << '/' << x.den;
}

constexpr int64_t ticks = 10'000;
struct Frontier {
    long double failures_per_fraction = std::numeric_limits<long double>::infinity();
    unsigned binding = 0;
};
using Curve = std::vector<Frontier>;

// Sweep all budgets using the same ratio ordering as the exact quarter proof.
// Each mask enters the fully selected prefix at most once. Keep integers until
// the division by f, including when a quota lands exactly on a mask boundary.
void accumulate(Curve& curve, const Group& g, unsigned m, const Order& order,
                const std::array<int64_t, mask_count>& failures) {
    int64_t used = 0, full = 0;
    unsigned cursor = 0;
    for (int64_t tick = 1; tick <= ticks; ++tick) {
        const int64_t target = tick*g.count;
        while (ticks*(used + g.cells[order[cursor]].count) < target) {
            const unsigned i = order[cursor++];
            used += g.cells[i].count;
            full += failures[i];
        }
        const unsigned cut = order[cursor];
        const int64_t b = g.cells[cut].count;
        const int64_t numerator = ticks*b*full + (target - ticks*used)*failures[cut];
        const long double ratio = static_cast<long double>(numerator)/(tick*b);
        if (ratio < curve[tick].failures_per_fraction) curve[tick] = {ratio, m};
    }
}

// All fixed scores, including uniform cutoff ties, produce nested
// inclusion vectors. If g has the smallest one, its cost against D
// lower-bounds total failures across all groups of this residue.
Fraction minimum(const std::vector<Group>& groups, unsigned residue, Curve& curve) {
    std::array<int64_t, mask_count> failures{};
    for (const auto& g : groups)
        for (unsigned i = 0; i < mask_count; ++i)
            failures[i] += g.cells[i].failures;

    unsigned common_clean = 0, seen_clean = 0;
    std::vector<unsigned> clean_counts(groups.size());
    for (unsigned i = 0; i < mask_count; ++i) {
        if (failures[i]) continue;
        unsigned present = 0;
        for (unsigned m = 0; m < groups.size(); ++m) {
            const auto count = groups[m].cells[i].count;
            present += count != 0;
            clean_counts[m] += count;
        }
        common_clean += present == groups.size();
        seen_clean += present > 0;
    }
    std::cout << "residue=" << residue << " common_zero_failure_masks=" << common_clean
              << " observed_clean_masks=" << seen_clean
              << " min_clean_count=" << *std::min_element(clean_counts.begin(), clean_counts.end()) << '\n';

    Fraction best{0, 1}, price{0, 1};
    unsigned binding = 0;
    for (unsigned m = 0; m < groups.size(); ++m) {
        const auto& g = groups[m];
        const auto& cells = g.cells;
        Order order;
        unsigned size = 0;
        for (unsigned i = 0; i < mask_count; ++i)
            if (cells[i].count) order[size++] = i;
        std::sort(order.begin(), order.begin()+size, [&](unsigned a, unsigned b) {
            return failures[a]*cells[b].count < failures[b]*cells[a].count;
        });
        accumulate(curve, g, first + m, order, failures);
        // Remaining quota in quarter units. At most one fractional mask.
        unsigned remaining = g.count, cursor = 0;
        int64_t full = 0;
        while (remaining > 4*cells[order[cursor]].count) {
            const auto i = order[cursor++];
            remaining -= 4*cells[i].count;
            full += failures[i];
        }
        const unsigned cut = order[cursor];
        const int64_t a = failures[cut], b = cells[cut].count;
        const Fraction cost{4*b*full + a*remaining, 4*b};
        // Dual at price a/b. For every x in [0,1], D*x is at least
        // (a/b)*n*x - max((a/b)*n - D, 0), including zero-size masks.
        int64_t dual = a*g.count;
        for (unsigned i = 0; i < mask_count; ++i)
            dual -= 4*std::max<int64_t>(0, a*cells[i].count - b*failures[i]);
        assert(dual == cost.num);
        if (!binding || __int128(cost.num)*best.den < __int128(best.num)*cost.den) {
            best = cost.reduced();
            binding = first + m;
            price = Fraction{a, b}.reduced();
        }
    }
    assert(std::abs(curve[ticks/4].failures_per_fraction - 4*best.value()) < 1e-8L);
    std::cout << "residue=" << residue << " binding_million=" << binding
              << " min_failures=" << best << " (" << best.value() << ")"
              << " dual_price=" << price << " certificates=" << groups.size() << '\n';
    return best;
}

// Each bin is a tie class. Priorities run from best to worst.
template<size_t N>
long double yield(unsigned count, const std::array<Cell, N>& bins,
                  const std::array<unsigned, N>& priorities) {
    unsigned remaining = count, failures = 0;
    for (unsigned i : priorities) {
        const auto& bin = bins[i];
        if (4*bin.count >= remaining)
            return count/4.L - failures - (remaining*1.L*bin.failures)/(4*bin.count);
        remaining -= 4*bin.count;
        failures += bin.failures;
    }
    std::abort();
}

void extension(const Panel& panel, const std::array<Curve, 2>& curves,
               int64_t count, Fraction ceiling) {
    Fraction feasible{1, 1};
    unsigned limiting_million = 0, limiting_residue = 0;
    std::array<long double, 65> direct{};
    long double burden = 0;
    for (unsigned r = 0; r < panel.size(); ++r) {
        for (unsigned m = 0; m < panel[r].size(); ++m) {
            const auto& g = panel[r][m];
            if (g.through64*feasible.den < g.count*feasible.num) {
                feasible = Fraction{g.through64, g.count}.reduced();
                limiting_million = first + m;
                limiting_residue = 1 + 2*r;
            }
            burden += static_cast<long double>(g.count)*(g.through64-g.passes)/g.through64;
            unsigned remaining = g.count;
            for (unsigned k = 32; k <= 64; ++k) {
                remaining -= g.early_hits[k];
                direct[k] += static_cast<long double>(g.count)*g.passes/(4*remaining);
            }
            assert(remaining == g.through64);
        }
    }
    const int64_t last_tick = ticks*feasible.num/feasible.den;
    std::cout << "max_fraction=" << feasible << " (" << feasible.value() << ")"
              << " max_tick=" << last_tick << " million=" << limiting_million
              << " residue=" << limiting_residue << " direct_failures_per_fraction=" << burden
              << " direct_failure_rate=" << burden/count << '\n';

    int64_t crossing = 0;
    for (int64_t t = 1; t <= last_tick; ++t) {
        const auto ratio = curves[0][t].failures_per_fraction + curves[1][t].failures_per_fraction;
        if (!crossing && ratio > burden) crossing = t;
        if (crossing) assert(ratio > burden);
    }
    assert(crossing > 1);
    for (int64_t t : {crossing-1, crossing}) {
        const auto& a = curves[0][t];
        const auto& b = curves[1][t];
        const auto ratio = a.failures_per_fraction + b.failures_per_fraction;
        std::cout << "tick=" << t << " binding_millions=" << a.binding << ',' << b.binding
                  << " min_failures_per_fraction=" << ratio << " min_failure_rate=" << ratio/count
                  << " pass_ceiling=" << (count-ratio)*t/ticks
                  << " direct_passes=" << (count-burden)*t/ticks
                  << " direct_pass_lead=" << (ratio-burden)*t/ticks << '\n';
    }
    unsigned k = 32;
    while (k <= 64 && direct[k] <= ceiling.value()) ++k;
    assert(k <= 64);
    std::cout << "first_k_above_ceiling=" << k << " quarter_passes=" << direct[k];
    if (k > 32) std::cout << " previous_quarter_passes=" << direct[k-1];
    std::cout << '\n';
}

long double controls(const Panel& panel) {
    int64_t count = 0, passed = 0, direct_floor = 0;
    long double direct = 0, density = 0;
    std::array<unsigned, 13> descending;
    std::iota(descending.rbegin(), descending.rend(), 0U);
    for (const auto& groups : panel) {
        for (const auto& g : groups) {
            assert(g.count && g.count <= million/4 && 4*g.through64 >= g.count);
            count += g.count;
            passed += g.passes;
            const int64_t product = int64_t(g.count)*g.passes;
            direct += static_cast<long double>(product)/(4*g.through64);
            direct_floor += static_cast<int64_t>((__int128(product)*scale)/(4*g.through64));
            std::array<Cell, 13> bins{};
            for (unsigned i = 0; i < mask_count; ++i) {
                auto& bin = bins[std::popcount(i)];
                bin.count += g.cells[i].count;
                bin.failures += g.cells[i].failures;
            }
            density += yield(g.count, bins, descending);
        }
    }
    std::cout << "eligible=" << count << " quota=" << count/4.L
              << " uniform=" << passed/4.L << " direct64=" << direct
              << " density=" << density << '\n';
    std::array<Curve, 2> curves{Curve(ticks+1), Curve(ticks+1)};
    const auto a = minimum(panel[0], 1, curves[0]), b = minimum(panel[1], 3, curves[1]);
    // Each denominator divides four times a mask size (at most 10^6).
    // Cancel the shared 4 before multiplying the quotas and failure costs.
    const auto den = std::lcm(std::lcm(a.den, b.den), int64_t{4});
    const auto num = count*(den/4) - a.num*(den/a.den) - b.num*(den/b.den);
    const auto ceiling = Fraction{num, den}.reduced();
    const bool below = __int128(ceiling.num)*scale < __int128(direct_floor)*ceiling.den;
    std::cout << "pass_ceiling=" << ceiling << " (" << ceiling.value() << ")"
              << " direct_floor=" << Fraction{direct_floor, scale}
              << " certified_below_direct=" << below << '\n';
    extension(panel, curves, count, ceiling);
    return direct;
}

void permutations(const Panel& panel, long double direct) {
    constexpr long double trained = 607119.8522289915L, shuffled = 607241.5618929651L;
    std::mt19937_64 rng(20261223173ULL);
    std::array<long double, 4095> results{};
    unsigned reach_trained = 0, reach_shuffled = 0, reach_direct = 0;
    for (auto& result : results) {
        for (const auto& groups : panel) {
            Order order;
            std::iota(order.begin(), order.end(), 0U);
            std::shuffle(order.begin(), order.end(), rng);
            for (const auto& g : groups) result += yield(g.count, g.cells, order);
        }
        reach_trained += result >= trained;
        reach_shuffled += result >= shuffled;
        reach_direct += result >= direct;
    }
    std::sort(results.begin(), results.end());
    std::cout << "draws=" << results.size() << " >=trained=" << reach_trained
              << " >=shuffled=" << reach_shuffled << " >=direct64=" << reach_direct
              << " min=" << results.front() << " median=" << results[results.size()/2]
              << " max=" << results.back() << '\n';
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: order-ranks COVERAGE_DIRECTORY\n";
        return 2;
    }
    std::cout << std::fixed << std::setprecision(10);
    const auto panel = load(argv[1]);
    const auto direct = controls(panel);
    permutations(panel, direct);
}

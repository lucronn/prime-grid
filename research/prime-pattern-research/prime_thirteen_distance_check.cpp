// Count every relabelled table within 12 directed errors of the saved line and all eight maxima.
// Build with clang++ -std=c++17 -O2, then run from the research directory.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using Number = std::uint64_t;
constexpr int n = 13, all = (1 << n) - 1, radius = 12;
using Row = std::array<int, n>;

int size_of(int mask) { return __builtin_popcount(mask); }
int bit(int i) { return 1 << i; }
int edges(int n_vertices) { return n_vertices * (n_vertices - 1) / 2; }

int euler_bit(Number base, Number modulus) {
    Number result = 1;
    for (Number k = modulus / 2; k; k >>= 1) {
        if (k & 1) result = __uint128_t(result) * base % modulus;
        base = __uint128_t(base) * base % modulus;
    }
    assert(result == 1 || result == modulus - 1);
    return result != 1;
}

struct Table {
    Row out{}, in{};
    int clique = 0;
    Table(Number first, Number step) {
        for (int i = 0; i < n; ++i) {
            Number p = first + i * step;
            if (p % 4 == 3) clique |= bit(i);
            for (int j = 0; j < n; ++j)
                if (i != j && euler_bit(first + j * step, p)) {
                    out[i] |= bit(j);
                    in[j] |= bit(i);
                }
        }
        for (int i = 0; i < n; ++i) {
            int asymmetric = (clique & bit(i)) ? clique ^ bit(i) : 0;
            assert((out[i] ^ in[i]) == asymmetric);
        }
    }

    int code() const {
        constexpr int rows[]{0,0,0,0,0,0,2,2,1}, cols[]{1,2,3,5,7,11,0,3,3};
        int id = 0;
        for (int k = 0; k < 9; ++k)
            if (out[rows[k]] & bit(cols[k])) id |= bit(k);
        return id;
    }
};

std::array<int, radius + 1> same{}, other{};
long long nodes = 0;

struct Search {
    const Table& original;
    const Table& target;
    int group; // Names assigned to the rival clique.
    int mandatory;
    Row order{}, image{}, forced_peers{};

    // Bound future flips on pairs incident to i, separately inside and
    // outside the rival clique. Every asymmetric/symmetric change costs
    // exactly one flip. The two directed counts give another lower bound.
    int residual(int i, int k, int names, int slots) const {
        int extra = 0;
        for (int part : {group, all ^ group}) {
            int src = names & part;
            int dst = slots & (part == group ? target.clique : all ^ target.clique);
            int out = size_of(src & original.out[i]) - size_of(dst & target.out[k]);
            int in = size_of(src & original.in[i]) - size_of(dst & target.in[k]);
            int fixed = size_of(src & forced_peers[i]);
            extra += std::max(0, std::abs(out) + std::abs(in) - fixed);
        }
        return extra;
    }

    void record(int distance) const {
        Row inverse{};
        int actual = 0;
        std::string changed;
        for (int i = 0; i < n; ++i) {
            inverse[image[i]] = i;
            for (int j = 0; j < n; ++j) {
                bool before = original.out[i] & bit(j);
                bool after = target.out[image[i]] & bit(image[j]);
                if (before == after) continue;
                ++actual;
                changed += " " + std::to_string(i + 1) + ">" + std::to_string(j + 1);
            }
        }
        assert(actual == distance);
        if (image[0] > image[n-1]) return; // One representative per reversal.
        bool unchanged = std::is_sorted(image.begin(), image.end());
        ++(unchanged ? same : other)[distance];
        if (original.code() != 19) return;
        std::cout << distance << " flips, code " << target.code() << ", names";
        for (int i : inverse) std::cout << ' ' << i + 1;
        std::cout << '\n';
        if (distance && distance < radius) std::cout << "row>column" << changed << '\n';
    }

    void assign(int depth, int names, int slots, int budget) {
        ++nodes;
        if (!names) return record(radius - budget);
        int i = order[depth];
        names ^= bit(i);
        int candidates = slots & ((group & bit(i)) ? target.clique : all ^ target.clique);
        for (; candidates; candidates &= candidates - 1) {
            int k = __builtin_ctz(candidates);
            int left = budget;
            image[i] = k;
            for (int pos = 0; pos < depth; ++pos) {
                int j = order[pos];
                if (forced_peers[i] & bit(j)) continue;
                bool before = original.out[i] & bit(j);
                bool after = target.out[k] & bit(image[j]);
                if (before != after) left -= 2; // Both directions change.
            }
            if (left < 0) continue;
            int free_slots = slots ^ bit(k);
            int bound = 0;
            for (int pos = 0; pos <= depth && bound <= left; ++pos) {
                int j = order[pos];
                bound += residual(j, image[j], names, free_slots);
            }
            if (bound <= left) assign(depth + 1, names, free_slots, left);
        }
    }

    void run() {
        int budget = radius - mandatory;
        Row choices{};
        int sum = 0;
        for (int i = 0; i < n; ++i) {
            int asymmetric = (group & bit(i)) ? group ^ bit(i) : 0;
            forced_peers[i] = asymmetric ^ original.out[i] ^ original.in[i];
            int best = budget + 1;
            for (int k = 0; k < n; ++k) {
                if (bool(group & bit(i)) != bool(target.clique & bit(k))) continue;
                int need = residual(i, k, all ^ bit(i), all ^ bit(k));
                best = std::min(need, best);
                choices[i] += need <= budget;
            }
            sum += best;
            if (best > budget || sum > 2 * budget) return; // Each pair counted twice.
        }
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
            return choices[i] < choices[j];
        });
        assign(0, all, all, budget);
    }
};

int main() {
    std::ifstream csv("prime_thirteen_residues.csv");
    std::string header;
    std::getline(csv, header);
    assert(header == "code,first,step");
    std::vector<Table> tables;
    for (int code = 0; code < 512; ++code) {
        Number first, step;
        int id;
        char comma;
        csv >> id >> comma >> first >> comma >> step;
        assert(csv && id == code);
        tables.emplace_back(first, step);
        assert(tables.back().code() == code);
    }
    assert(tables[19].out == Table(14933623, 30030).out);
    for (int id : {19, 18, 25, 50, 230, 281, 461, 486, 493}) {
        same.fill(0);
        other.fill(0);
        nodes = 0;
        int groups = 0;
        const auto& original = tables[id];
        int size = size_of(original.clique);
        for (const auto& target : tables) {
            for (int group = 0; group <= all; ++group) {
                if (size_of(group) != size_of(target.clique)) continue;
                int fixed = edges(size) + edges(size_of(group)) - 2 * edges(size_of(group & original.clique));
                if (fixed > radius) continue;
                ++groups;
                Search search{original, target, group, fixed};
                search.run();
            }
        }
        std::cout << "Code " << id << ", " << groups << " groups, " << nodes << " nodes\n";
        for (int d = 0; d <= radius; ++d) {
            assert(same[d] == (d == 0 || d == 4 || d == 12));
            int expected = 0;
            if (id == 19 && d == 10) expected = 2;
            if (id == 19 && d == 12) expected = 6;
            assert(other[d] == expected);
        }
    }
}

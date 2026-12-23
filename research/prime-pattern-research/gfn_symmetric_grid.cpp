// Exact low-band census using the common prime factors on both sides.
#include "../eff-prime-search/quartet_pairs.h"

#include <algorithm>
#include <array>
#include <iostream>
#include <vector>

using quartet_pairs::ScaledProduct;
using quartet_pairs::Wide;
using quartet_pairs::Word;
using quartet_pairs::bucket;
using quartet_pairs::require;

constexpr int axis_count = GFN_AXES;
constexpr int seed_count = GFN_SEEDS;
constexpr int tile = 128;
using Seeds = std::array<Word, seed_count>;

struct Axis {
    Word base;
    int size;
    std::array<int, 8> factors;

    Word evaluate(const Seeds& values, const ScaledProduct& multiply) const {
        Word result = values[factors[0]];
        for (int j = 1; j < size; ++j) result = multiply(result, values[factors[j]]);
        return result;
    }
};

void invert(Seeds& powers, Word one, const ScaledProduct& multiply) {
    std::array<Word, 2*tile> tree;
    for (int start = 0; start < seed_count; start += tile) {
        const int count = std::min(tile, seed_count-start);
        for (int i = 0; i < count; ++i) tree[count+i] = powers[start+i];
        for (int i = count-1; i; --i) tree[i] = multiply(tree[2*i], tree[2*i+1]);
        Word inverse = one, base = tree[1];
        for (Word e = 2*(multiply.q >> 24)-1; e; e >>= 1) {
            if (e & 1) inverse = multiply(inverse, base);
            base = multiply(base, base);
        }
        require(multiply(tree[1], inverse) == one, "root check");
        tree[1] = inverse;
        for (int i = 1; i < count; ++i) {
            Word left = tree[2*i];
            tree[2*i] = multiply(tree[i], tree[2*i+1]);
            tree[2*i+1] = multiply(tree[i], left);
        }
        for (int i = 0; i < count; ++i) powers[start+i] = tree[count+i];
    }
}

void scan(const Seeds& seeds, const std::array<Axis, axis_count>& axes, Word q) {
    const ScaledProduct multiply(q);
    const Word one = (Wide(1) << 64) % q;
    Seeds powers;
    for (int i = 0; i < seed_count; ++i) {
        Word value = seeds[i]*one % q;
        for (int j = 0; j < 23; ++j) value = multiply(value, value);
        powers[i] = value;
    }
    std::array<Word, axis_count> keys;
    std::array<int, quartet_pairs::buckets> head;
    std::array<int, axis_count> links;
    head.fill(-1);
    for (int i = axis_count-1; i >= 0; --i) {
        keys[i] = axes[i].evaluate(powers, multiply);
        const int slot = bucket(keys[i]);
        links[i] = head[slot];
        head[slot] = i;
    }
    invert(powers, one, multiply);
    std::vector<uint32_t> hits;
    for (int j = 1; j < axis_count; ++j) {
        const Word target = q-multiply(powers[0], axes[j].evaluate(powers, multiply));
        for (int i = head[bucket(target)]; i >= 0 && i < j; i = links[i]) {
            if (keys[i] != target) continue;
            Word direct = (2*axes[i].base*axes[j].base) % q;
            for (int step = 0; step < 23; ++step) direct = Wide(direct)*direct % q;
            require(direct == q-1, "direct check");
            hits.push_back(j*axis_count+i);
        }
    }
    const uint32_t count = hits.size();
    std::cout.write(reinterpret_cast<const char*>(&count), sizeof(count));
    if (count) std::cout.write(reinterpret_cast<const char*>(hits.data()), count*sizeof(uint32_t));
}

int main() {
    Seeds seeds;
    for (auto& p : seeds) require(bool(std::cin >> p) && p <= 5000, "prime seed");
    require(seeds[0] == 2, "scale");
    std::array<Axis, axis_count> axes;
    for (auto& axis : axes) {
        require(bool(std::cin >> axis.base >> axis.size), "input");
        require(axis.size >= 2 && axis.size <= int(axis.factors.size()), "length");
        Word value = 1;
        for (int j = 0; j < axis.size; ++j) {
            int& i = axis.factors[j];
            require(bool(std::cin >> i) && i > 0 && i < seed_count, "index");
            value *= seeds[i];
        }
        require(value == axis.base && value <= 672810, "factorization");
    }
    Word q, previous = 0;
    int count = 0;
    while (std::cin >> q) {
        require(q > previous && q < (Word(1) << 40) && q % (1 << 24) == 1, "progression");
        scan(seeds, axes, q);
        previous = q;
        ++count;
    }
    require(count == 4882 && std::cin.eof() && std::cout, "incomplete census");
}

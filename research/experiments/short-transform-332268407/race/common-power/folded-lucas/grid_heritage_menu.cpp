// Test N(a,b)=1+(2^40 a b)^(2^22) against one whole trial-prime interval.
#include "grid_affine_word_residues.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <gmpxx.h>
#include <iostream>
#include <vector>

using grid::Residues;
using grid::Word;
using Index = std::uint16_t;
constexpr Word degree = Word(1) << 22;
constexpr Word minimum_base = Word(1) << 40;

struct Product {
    Index left, right;
};

struct Menu {
    std::vector<Word> primes;
    std::vector<Product> products;
    std::vector<Index> leaves;
    std::vector<Word> powers, prefix;

    Menu() {
        unsigned atoms, nodes, count;
        std::cin >> atoms >> nodes >> count;
        assert(std::cin && atoms && count && atoms + nodes < 65535);
        primes.resize(atoms);
        products.resize(nodes);
        leaves.resize(count);
        powers.resize(atoms + nodes);
        prefix.resize(atoms);
        for (auto& p : primes) std::cin >> p;
        unsigned end = atoms;
        for (auto& pair : products) {
            std::cin >> pair.left >> pair.right;
            assert(pair.left < end && pair.right < end);
            ++end;
        }
        for (auto& index : leaves) {
            std::cin >> index;
            assert(index < end);
        }
        assert(std::cin);
    }

    void evaluate(const Residues& mod, bool inverse) {
        // All inputs here are units. Invert all right generators with a single power.
        const auto count = primes.size();
        for (std::size_t i = 0; i < count; ++i) {
            Word x = mod.multiply(primes[i], mod.scale);
            for (unsigned j = 0; j < 22; ++j) x = mod.multiply(x, x);
            powers[i] = x;
        }
        if (inverse) {
            Word total = mod.one;
            for (std::size_t i = 0; i < count; ++i) {
                prefix[i] = total;
                total = mod.multiply(total, powers[i]);
            }
            Word reciprocal = mod.power(total, mod.p-2);
            for (std::size_t i = count; i-- > 0;) {
                Word next = mod.multiply(reciprocal, powers[i]);
                powers[i] = mod.multiply(reciprocal, prefix[i]);
                reciprocal = next;
            }
        }
        auto next = count;
        for (auto [a, b] : products) powers[next++] = mod.multiply(powers[a], powers[b]);
    }

    std::vector<Word> values() const {
        auto result = primes;
        for (auto pair : products) result.push_back(result[pair.left]*result[pair.right]);
        return result;
    }
};

struct Screen {
    Menu rows, columns;
    std::vector<std::uint32_t> witness;
    static constexpr unsigned buckets = 16384;
    std::array<Index,buckets> heads{};
    std::vector<Index> links;
    Word hits = 0;

    Screen() : witness(rows.leaves.size()*columns.leaves.size()), links(rows.leaves.size()) {}

    static unsigned bucket(Word x) {
        return (x * 0x9e3779b97f4a7c15ull) >> 50;
    }

    void trial(Word q, std::uint32_t index) {
        assert(q > 1048576 && q < (Word(1)<<46) && (q-1)%(2*degree) == 0);
        Residues mod(q);
        rows.evaluate(mod, false);
        columns.evaluate(mod, true);
        // a^D = -(2^40)^(-D) b^(-D). Scale the shorter list.
        const Word two = mod.multiply(2, mod.scale);
        const Word target = q-mod.power(two, (q-1)-(40*degree)%(q-1));
        heads.fill(0);
        for (std::size_t i = 0; i < rows.leaves.size(); ++i) {
            Word val = rows.powers[rows.leaves[i]];
            auto& head = heads[bucket(val)];
            links[i] = head;
            head = Index(i+1);
        }
        for (std::size_t j = 0; j < columns.leaves.size(); ++j) {
            Word val = mod.multiply(target, columns.powers[columns.leaves[j]]);
            for (Index entry = heads[bucket(val)]; entry; entry = links[entry-1]) {
                const auto i = entry-1;
                if (rows.powers[rows.leaves[i]] == val) {
                    ++hits;
                    auto& cell = witness[i*columns.leaves.size()+j];
                    if (!cell) cell = index;
                }
            }
        }
    }

    // Reference loop for one q. Its squares use the complete base for each cell.
    void direct(Word q) const {
        Residues mod(q);
        const Word shift = mod.multiply(minimum_base % q, mod.scale);
        const auto left = rows.values();
        const auto right = columns.values();
        std::size_t cell = 0;
        for (auto i : rows.leaves) {
            const Word hi = mod.multiply(shift, mod.multiply(left[i], mod.scale));
            for (auto j : columns.leaves) {
                Word x = mod.multiply(hi, mod.multiply(right[j], mod.scale));
                for (unsigned k = 0; k < 22; ++k) x = mod.multiply(x, x);
                assert((x == q-mod.one) == (witness[cell] == 1));
                ++cell;
            }
        }
    }

    void verify(const std::vector<Word>& primes) const {
        auto before = std::clock();
        const auto left = rows.values();
        const auto right = columns.values();
        std::size_t cell = 0, rejected = 0;
        mpz_class base, q, result;
        for (auto i : rows.leaves) {
            for (auto j : columns.leaves) {
                const auto id = witness[cell++];
                if (!id) continue;
                base = static_cast<unsigned long>(left[i]*right[j]);
                base <<= 40;
                q = static_cast<unsigned long>(primes.at(id-1));
                mpz_powm_ui(result.get_mpz_t(), base.get_mpz_t(), degree, q.get_mpz_t());
                assert(result == q-1);
                ++rejected;
            }
        }
        std::cerr << "GMP checked, CPU s " << rejected << ' '
                  << double(std::clock()-before)/CLOCKS_PER_SEC << '\n';
    }
};

int main() {
    Screen screen;
    Word q;
    std::vector<Word> primes;
    while (std::cin >> q) primes.push_back(q);
    assert(std::cin.eof() && !primes.empty() && primes.size() <= UINT32_MAX);
    std::uint32_t index = 0;
    double direct_seconds = 0;
    const auto start = std::clock();
    for (Word q : primes) {
        screen.trial(q, ++index);
        if (index == 1) {
            auto before = std::clock();
            screen.direct(q);
            direct_seconds = double(std::clock()-before)/CLOCKS_PER_SEC;
        }
    }
    const double elapsed = double(std::clock()-start)/CLOCKS_PER_SEC-direct_seconds;
    std::cerr << "Trials, incidences, shared CPU s, direct first-prime CPU s "
              << index << ' ' << screen.hits << ' ' << elapsed << ' ' << direct_seconds << '\n';
    screen.verify(primes);
    std::cout.write(reinterpret_cast<const char*>(screen.witness.data()),
                    screen.witness.size()*sizeof(screen.witness[0]));
    return std::cout ? 0 : 1;
}

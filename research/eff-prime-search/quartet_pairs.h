#pragma once
#include <gmpxx.h>

#include <array>
#include <chrono>
#include <cstdint>
#include <stdexcept>

namespace quartet_pairs {
using Word = unsigned long;
static_assert(sizeof(Word) == 8);
using Index = uint32_t;
using Wide = unsigned __int128;
using Clock = std::chrono::steady_clock;
constexpr int count = 120;
constexpr int buckets = 1 << 14;
constexpr int pairs = count * (count-1) / 2;
using Axis = std::array<Word, count>;

inline void require(bool ok, const char* text) {
    if (!ok) throw std::runtime_error(text);
}

// Colexicographic order gives one dense slot per strictly increasing tuple.
constexpr Index two(Index j) { return j * (j-1) / 2; }
constexpr Index three(Index k) { return two(k) * (k-2) / 3; }
constexpr Index four(Index l) { return three(l) * (l-3) / 4; }
static_assert(four(count) == 8214570);

constexpr Index rank(Index pair, Index k, Index l) { return four(l)+three(k)+pair; }

struct Powers {
    Axis forward, inverse;

    Powers(const Axis& values, Word q) : forward(values) {
        // Invert all axis powers with one modular inversion and prefix products.
        Word product = 1;
        for (int i = 0; i < count; ++i) {
            inverse[i] = product;
            product = Wide(product)*forward[i] % q;
        }
        const mpz_class all(product), modulus(q);
        mpz_class reciprocal;
        require(mpz_invert(reciprocal.get_mpz_t(), all.get_mpz_t(), modulus.get_mpz_t()),
                "axis is not a unit");
        product = reciprocal.get_ui();
        for (int i = count-1; i >= 0; --i) {
            inverse[i] = Wide(product)*inverse[i] % q;
            product = Wide(product)*forward[i] % q;
        }
        require(product == 1, "failed inversion");
    }
};

inline int bucket(Word key) {
    return (key * 0x9e3779b97f4a7c15ULL) >> 50;
}

// Return x*y/2^64 modulo q. The same unit multiplies both sides of
// the equality, so the input powers and inverses need no conversion.
// With u=q-1 divisible by 2^21, u^4 vanishes modulo 2^64.
struct ScaledProduct {
    Word q, neg_inverse;

    explicit ScaledProduct(Word prime) : q(prime) {
        const Word u = q-1;
        neg_inverse = u - u*u + u*u*u - 1;
        require(neg_inverse*q == ~Word(0), "invalid Montgomery inverse");
    }

    Word operator()(Word x, Word y) const {
        const Wide z = Wide(x)*y;
        const Word adjust = Word(z)*neg_inverse;
        const Word t = (z + Wide(adjust)*q) >> 64;
        return t >= q ? t-q : t;
    }
};

struct Search {
    std::array<int, buckets> head;
    std::array<int, pairs> next;
    std::array<Word, pairs> keys;

    // At k the table holds all pairs i<j<k, including repeated keys.
    template<class Hit>
    void join(const Powers& powers, Word q, Hit hit, bool positive = false) {
        const ScaledProduct product(q);
        head.fill(-1);
        for (int k = 2; k < count-1; ++k) {
            const int j = k-1;
            for (int i = 0; i < j; ++i) {
                const Word key = product(powers.forward[i], powers.forward[j]);
                const int slot = two(j)+i;
                const int h = bucket(key);
                keys[slot] = key;
                next[slot] = head[h];
                head[h] = slot;
            }
            for (int l = k+1; l < count; ++l) {
                const Word reciprocal = product(powers.inverse[k], powers.inverse[l]);
                const Word target = positive ? reciprocal : q - reciprocal;
                for (int slot = head[bucket(target)]; slot >= 0; slot = next[slot]) {
                    if (keys[slot] == target) hit(slot, k, l);
                }
            }
        }
    }

    // Timing control. Reuse the identical powers, inverses and pair products
    // but do all 8,214,570 comparisons for each sampled q.
    template<class Hit>
    void scan(const Powers& powers, Word q, Hit hit) {
        for (int j = 1; j < count-2; ++j) {
            for (int i = 0; i < j; ++i) {
                keys[two(j)+i] = Wide(powers.forward[i])*powers.forward[j] % q;
            }
        }
        for (int l = 3; l < count; ++l) {
            for (int k = 2; k < l; ++k) {
                const Word target = q - Wide(powers.inverse[k])*powers.inverse[l] % q;
                for (Index slot = 0; slot < two(k); ++slot) {
                    if (keys[slot] == target) hit(slot, k, l);
                }
            }
        }
    }
};

}  // namespace quartet_pairs

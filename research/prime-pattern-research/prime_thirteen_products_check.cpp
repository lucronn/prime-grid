// Independent CRT wheel and joint trial division of the thirteen ordinary rows.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error Retain the arithmetic checks
#endif

using Word = std::uint64_t;
constexpr int step = 30030;
constexpr int period = 4*step;
constexpr int wheel = 17*19*23*29;
constexpr Word stride = Word(period)*wheel;
constexpr int cut = 2039;

struct Prime {
    unsigned p, inverse, blocked;

    // For p > 13 there is at most one multiple among the thirteen rows.
    unsigned row(Word start) const {
        return (start % p) * inverse % p;
    }

    bool accepts(Word start) const {
        unsigned i = row(start);
        return i >= 13 || !(blocked & (1u << i));
    }
};

struct Slice {
    unsigned p;
    std::vector<Word> flags;

    explicit Slice(const Prime& test) : p(test.p), flags(p) {
        // Build a sliding 64-start window for each phase of this prime.
        // As k runs down through p-1,...,0, k*stride visits every residue.
        Word keep = 0;
        for (int k = int(p)+62; k >= 0; --k) {
            Word start = k*stride;
            keep = (keep << 1) | test.accepts(start);
            if (k < int(p)) flags[start % p] = keep;
        }
    }
};

void trial(Word start, const std::vector<Prime>& primes) {
    // Report every dividing prime through sqrt(largest row), once. The
    // remaining cofactor on each row is one or a single larger prime.
    std::array<unsigned, 13*11> factors;  // 17^12 exceeds the upper bound.
    int used = 0;
    for (const auto& test : primes) {
        if (Word(test.p)*test.p > start+12*step) break;
        unsigned i = test.row(start);
        if (i >= 13) continue;
        if (test.blocked & (1u << i)) return;
        assert((start+i*step) % test.p == 0);
        assert(used < int(factors.size()));
        factors[used++] = test.p;
    }
    std::cout << start;
    for (int k = 0; k < used; ++k) std::cout << ' ' << factors[k];
    std::cout << '\n';
}

int main() {
    std::ios::sync_with_stdio(false);
    Word limit;
    int count;
    std::cin >> limit >> count;
    assert(0 < limit && limit+12*step <= 100000000000000ULL && count > 4);
    std::array<Word, 180> bases;
    for (auto& base : bases) {
        std::cin >> base;
        assert(base < stride && base % wheel == 0);
    }
    std::vector<Prime> primes(count);
    std::vector<Slice> sieves;
    for (auto& test : primes) {
        std::cin >> test.p >> test.inverse >> test.blocked;
        assert(std::cin && test.p > 13 && (Word(test.inverse)*step+1) % test.p == 0);
        if (test.p > 29 && test.p <= cut && test.blocked) sieves.emplace_back(test);
    }
    assert(std::is_sorted(primes.begin(), primes.end(),
                          [](const Prime& a, const Prime& b){ return a.p < b.p; }));
    assert(primes[0].p * primes[1].p * primes[2].p * primes[3].p == wheel);
    for (Word offset = 0; offset < stride; offset += period) {
        if (!std::all_of(primes.begin(), primes.begin()+4,
                         [offset](const Prime& q){ return q.accepts(offset); })) continue;
        // base fixes the Jacobi class, offset fixes the four wheel residues.
        for (Word base : bases) {
            for (Word first = (base+offset) % stride; first <= limit; first += 64*stride) {
                Word last = std::min<Word>(63, (limit-first)/stride);
                Word flags = ~Word(0) >> (63-last);
                for (const auto& sieve : sieves) {
                    flags &= sieve.flags[first % sieve.p];
                    if (!flags) break;
                }
                for (; flags; flags &= flags-1)
                    trial(first + stride*__builtin_ctzll(flags), primes);
            }
        }
    }
}

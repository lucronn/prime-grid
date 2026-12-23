// Trial division of Phi_10((d*2^49)^(2^20)) on a short interval of d.
// Read increasing trial primes and emit one little-endian bit per position.
#include <bit>
#include <cassert>
#include <cstdlib>
#include <cstdio>
#include <ctime>
#include <vector>

using U = unsigned long long;
using Wide = unsigned __int128;
constexpr U lo = 1234208654, hi = 1267207312;
constexpr U M = 1 << 20, order = 10*M;
constexpr U width = hi-lo+1;
static_assert(std::endian::native == std::endian::little);

U power(U x, U n, U q) {
    U result = 1;
    while (n) {
        if (n & 1) result = Wide(result)*x % q;
        x = Wide(x)*x % q;
        n >>= 1;
    }
    return result;
}

// For prime q, project to the subgroup of order 10M and exclude its
// maximal proper subgroups. The two prime divisors of 10M are 2 and 5.
U generator(U q) {
    for (U a = 2; a < q; ++a) {
        U y = power(a, (q-1)/order, q);
        if (power(y, order/2, q) == q-1 && power(y, order/5, q) != 1)
            return y;
    }
    std::abort();
}

struct Progression {
    U step, q, reciprocal;
    Progression(U multiplier, U prime) :
        step(multiplier), q(prime), reciprocal((Wide(step) << 64)/prime) {}

    U advance(U x) const {
        // With 0 <= x < q < 2^35, rounding the reciprocal down loses
        // less than q/2^64. One subtraction repairs any missing unit.
        U multiple = (Wide(x)*reciprocal) >> 64;
        U rem = x*step - multiple*q;
        return rem >= q ? rem-q : rem;
    }
};

struct Sieve {
    std::vector<unsigned char> bits = std::vector<unsigned char>((width+7)/8);
    U hits = 0, removed = 0, positions = 0;

    Sieve() {
        for (U i = 0; i < width; ++i) {
            U r = (lo+i)%11;
            if (r != 3 && r != 5 && r != 6 && r != 8) continue;
            bits[i/8] |= 1u << (i%8);
            ++positions;
        }
        assert(positions == 11999513);
    }

    void strike(U i, U q) {
        if (i >= width) return;
        U r = (lo+i)%11;
        if (r != 3 && r != 5 && r != 6 && r != 8) return;
        ++hits;
        // Independent evaluation of the defining polynomial, using exact
        // integer remainders and the original d, for every incidence.
        U x = (Wide(lo+i) << 49)%q;
        for (int k = 0; k < 20; ++k) x = Wide(x)*x % q;
        U square = Wide(x)*x % q;
        assert((Wide(square+q-x)*(square+1)+1)%q == 0);
        unsigned bit = 1u << (i%8);
        if (bits[i/8] & bit) {
            ++removed;
            bits[i/8] &= ~bit;
        }
    }

    void trial(U q) {
        assert(q > width && q < (1ull<<35) && (q-1)%order == 0);
        U g = generator(q), start = lo%q;
        U inv = power(2, q-1-49, q);
        assert((Wide(inv) << 49)%q == 1);
        Progression orbit(power(g, 10, q), q);
        for (int a : {1, 3, 7, 9}) {
            U initial = Wide(power(g, a, q))*inv % q;
            U d = initial;
            // Each half-orbit gives the second half by negation.
            for (U j = 0; j < M/2; ++j) {
                U i = d+q-start;
                U opposite = 2*q-d-start;
                strike(i >= q ? i-q : i, q);
                strike(opposite >= q ? opposite-q : opposite, q);
                d = orbit.advance(d);
            }
            assert(d == q-initial);
        }
    }
};

int main() {
    std::clock_t start = std::clock();
    Sieve sieve;
    U previous = 0, q = 0;
    int count = 0;
    while (std::scanf("%llu", &q) == 1) {
        assert(q > previous);
        sieve.trial(q);
        previous = q;
        ++count;
    }
    assert(std::feof(stdin) && count == 343);
    std::fprintf(stderr, "Trial primes %d, incidences %llu, removed %llu, left %llu, CPU %.3fs\n",
                 count, sieve.hits, sieve.removed, sieve.positions-sieve.removed,
                 double(std::clock()-start)/CLOCKS_PER_SEC);
    size_t bytes = std::fwrite(sieve.bits.data(), 1, sieve.bits.size(), stdout);
    return bytes == sieve.bits.size() ? 0 : 1;
}

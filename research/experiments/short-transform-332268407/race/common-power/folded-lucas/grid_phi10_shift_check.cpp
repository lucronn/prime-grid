// Independent raw survivor mask for Phi_10((d*2^49)^(2^20)).
// Build with clang++ -std=c++17 -O3 and pass the packed mask as argv[1].
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iterator>
#include <vector>

#ifdef NDEBUG
#error This checker requires assertions
#endif

using Word = unsigned long long;
using Wide = __uint128_t;

constexpr Word low = 1'234'208'654, high = 1'267'207'312;
constexpr Word center = (low+high)/2, radius = (high-low)/2;
constexpr Word width = high-low+1, M = 1ull << 20;
constexpr Word bound = 1ull << 35;
constexpr Word baby_count = 1024, giant_count = M/(2*baby_count);
static_assert(width == 2*radius+1 && baby_count*giant_count == M/2);

bool prime(Word q) {
    // All inputs are odd and below 2^35. Trial division is enough here.
    for (Word p = 3; p*p <= q; p += 2) {
        if (q % p == 0) return false;
    }
    return true;
}

Word power(Word x, Word exponent, Word q) {
    Word value = 1;
    while (exponent) {
        if (exponent & 1) value = Wide(value)*x % q;
        x = Wide(x)*x % q;
        exponent >>= 1;
    }
    return value;
}

// Obtain roots of orders 2M and 5 independently. The odd powers of
// the first times the four nonidentity powers of the second exhaust
// the elements of exact order 10M, by coprimality.
Word dyadic_root(Word q) {
    for (Word a = 2; a < q; ++a) {
        Word u = power(a, (q-1)/(2*M), q);
        if (power(u, M, q) == q-1) return u;
    }
    std::abort();
}

Word fifth_root(Word q) {
    for (Word a = 2; a < q; ++a) {
        Word v = power(a, (q-1)/5, q);
        if (v != 1) {
            assert(power(v, 5, q) == 1);
            return v;
        }
    }
    std::abort();
}

// With R=2^42, q-1 is a multiple of 2^21, hence q*(q-2)=-1 mod R.
// Babies carry a factor R and giants are ordinary residues. Cancel R
// exactly in the product. Its quotient is below q+q^2/R < 2q.
constexpr Word radix = 1ull << 42;

Word unscaled_product(Word baby, Word giant, Word q) {
    Wide product = Wide(baby)*giant;
    Word correction = (Word(product)*(q-2)) & (radix-1);
    Word result = (product + Wide(correction)*q) >> 42;
    return result >= q ? result-q : result;
}

struct Sieve {
    std::vector<unsigned char> alive = std::vector<unsigned char>((width+7)/8);
    Word positions = 0, hits = 0, removed = 0;

    Sieve() {
        for (Word residue : {3, 5, 6, 8}) {
            Word first = (residue+11-low%11) % 11;
            for (Word i = first; i < width; i += 11) {
                alive[i/8] |= 1u << (i%8);
                ++positions;
            }
        }
        assert(positions == 11'999'513);
    }

    void strike(Word residue, Word middle, Word q) {
        // Circular distance from the midpoint tests membership even when
        // the interval crosses zero modulo q. At most one lift is possible.
        Word distance = residue >= middle ? residue-middle : middle-residue;
        if (distance > radius && q-distance > radius) return;
        Word d = (high/q)*q+residue;
        if (d > high) d -= q;
        assert(low <= d && d <= high && d%q == residue);
        Word r = d % 11;
        if (r != 3 && r != 5 && r != 6 && r != 8) return;

        // Direct Horner evaluation with the original d and integer division,
        // independent of the split-root construction and product reducer.
        Word x = (Wide(d) << 49) % q;
        for (int bit = 0; bit < 20; ++bit) x = Wide(x)*x % q;
        Word value = 1;
        for (int j = 1; j <= 4; ++j) {
            value = (Wide(value)*x + (j % 2 ? q-1 : 1)) % q;
        }
        assert(value == 0);
        ++hits;
        Word index = d-low;
        unsigned mask = 1u << (index%8);
        unsigned char &byte = alive[index/8];
        if (byte & mask) {
            byte &= ~mask;
            ++removed;
        }
    }

    void check_prime(Word q) {
        assert(q > width && q < bound && (q-1) % (10*M) == 0);
        assert(((q*(q-2)+1) & (radix-1)) == 0);
        Word u = dyadic_root(q), v = fifth_root(q);
        Word inv_shift = power((q+1)/2, 49, q);
        assert((Wide(inv_shift) << 49) % q == 1);
        Word middle = center % q;
        Word step = Wide(u)*u % q;
        Word jump = power(step, baby_count, q);
        std::array<Word, baby_count> babies;
        babies[0] = radix % q;
        for (Word i = 1; i < baby_count; ++i) {
            babies[i] = Wide(babies[i-1])*step % q;
        }
        // d = 2^-49 * u^(2*(i+1024*j)+1) * v^a.
        // Its negative accounts for the other half of the dyadic powers.
        for (int a = 1; a <= 4; ++a) {
            Word scale = Wide(inv_shift)*power(v, a, q) % q;
            Word start = Wide(u)*scale % q;
            Word giant = start;
            for (Word j = 0; j < giant_count; ++j) {
                for (Word baby : babies) {
                    Word d = unscaled_product(baby, giant, q);
                    strike(d, middle, q);
                    strike(q-d, middle, q);
                }
                giant = Wide(giant)*jump % q;
            }
            assert(giant == q-start);
        }
    }

    bool compare(const char *path) const {
        std::ifstream input(path, std::ios::binary);
        if (!input) {
            std::fprintf(stderr, "Cannot open %s\n", path);
            return false;
        }
        std::vector<unsigned char> reference(std::istreambuf_iterator<char>(input), {});
        if (input.bad() || reference.size() != alive.size()) {
            std::fprintf(stderr, "Expected %zu mask bytes, read %zu\n",
                         alive.size(), reference.size());
            return false;
        }
        for (Word i = 0; i < alive.size(); ++i) {
            if (reference[i] == alive[i]) continue;
            unsigned difference = reference[i] ^ alive[i];
            Word offset = 8*i + __builtin_ctz(difference);
            std::fprintf(stderr, "First mismatch at offset %llu (d=%llu)\n", offset, low+offset);
            return false;
        }
        std::printf("All %zu bytes agree with %s\n", alive.size(), path);
        return true;
    }
};

int main(int argc, char **argv) {
    if (argc != 2) {
        std::fprintf(stderr, "Usage: grid_phi10_shift_check raw_survivors.bits\n");
        return 2;
    }
    auto started = std::clock();
    Sieve sieve;
    Word count = 0, first = 0, last = 0;
    for (Word q = 10*M+1; q < bound; q += 10*M) {
        if (!prime(q)) continue;
        if (count++ == 0) first = q;
        last = q;
        sieve.check_prime(q);
    }
    std::printf("Primes %llu (%llu ... %llu), positions %llu, strikes %llu, "
                "removed %llu, survivors %llu\n", count, first, last, sieve.positions,
                sieve.hits, sieve.removed, sieve.positions-sieve.removed);
    bool match = sieve.compare(argv[1]);
    std::printf("CPU seconds %.3f\n", double(std::clock()-started)/CLOCKS_PER_SEC);
    return match ? 0 : 1;
}

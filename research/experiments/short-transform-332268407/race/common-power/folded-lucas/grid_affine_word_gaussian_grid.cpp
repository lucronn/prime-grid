// Periodic trial division for the four rotations of one Gaussian parent.
#include <cstdint>
#include <cstddef>

namespace {
using Word = std::uint64_t;
using Cell = std::uint32_t;
constexpr Word real = 90107176919498753ULL;
constexpr Word imag = 1ULL << 55;

Word initial(Word h, Word p) {
    Word x = 1, power = 2;
    while (h) {
        if (h & 1) x = __uint128_t(x)*power % p;
        power = __uint128_t(power)*power % p;
        h >>= 1;
    }
    return x;
}
}

// Each zero-initialized table row holds a period and two one-based hits
// for each of the eight tracks. The repeated x ends a complete cycle.
extern "C" int gaussian_rows(const Cell* primes, std::size_t count,
                             Word start, Cell* table) {
    if (!primes || !table || start%4 != 1) return -1;
    for (std::size_t i = 0; i < count; ++i) {
        const Word p = primes[i];
        if (p < 2 || p > (1ULL << 18)) return -2;
        const Word a = real % p, b = imag % p;
        if (p == 2 || (p%4 == 3 && a != 0)) continue;
        const Word norm = (a*a+b*b) % p;
        if (!norm) return -3;
        const Word first = initial(start, p);
        Word x = first;
        Cell* row = table+17*i;
        Cell length = 0;
        do {
            const Word square = norm*x*x;
            const Word aa = 2*a*x, bb = 2*b*x;
            // The four signed arguments are -x, 2x, 4x, -8x.
            // Add multiples of p before subtracting unsigned terms.
            const Word first_shift = 1+square+2*p*x;
            const Word fourth_shift = 1+64*square+16*p*x;
            const Word values[] = {
                first_shift-aa, first_shift-bb,
                1+4*square+2*aa, 1+4*square+2*bb,
                1+16*square+4*aa, 1+16*square+4*bb,
                fourth_shift-8*aa, fourth_shift-8*bb
            };
            ++length;
            for (int branch = 0; branch < 8; ++branch) {
                if (values[branch] % p) continue;
                Cell* hits = row+1+2*branch;
                if (hits[1]) return -4;
                if (hits[0] == 0) hits[0] = length;
                else hits[1] = length;
            }
            x = 16*x % p;
        } while (x != first && length < p);
        if (length == p) return -5;
        row[0] = length;
    }
    return 0;
}

// For equal h the common odd divisors must divide real-imag. Only one
// prime in that difference exceeds the trial cutoff. Test all shifts
// at that prime using the linear and quadratic terms as two recurrences.
extern "C" Word shared_columns(Word start, Word length) {
    constexpr Word p = 792879992677ULL;
    const Word first = initial(start, p);
    const Word x = __uint128_t(first)*(real % p) % p;
    Word linear = 2*x % p;
    Word square = __uint128_t(2)*x*x % p;
    Word common = 0;
    for (Word j = 0; j < length; ++j) {
        const Word signed_term = ((start+j) & 2) ? linear : p-linear;
        common += (1+square+signed_term) % p == 0;
        linear = 2*linear % p;
        square = 4*square % p;
    }
    return common;
}

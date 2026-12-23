// Recover the dense-row root for each archived divisor. No prime interval scan.
#include <array>
#include <cassert>
#include <cstdint>

using Word = std::uint64_t;
constexpr Word exponent = 332192807;
constexpr Word stride = 960;
constexpr Word trial_limit = 71582789;

static Word inverse_power(Word p) {
    Word result = 1;
    for (int bit = 28; bit >= 0; --bit) {
        result = (static_cast<unsigned __int128>(result) * result) % p;
        if ((exponent >> bit) & 1) result = (result + (result & 1) * p) >> 1;
    }
    return result;
}

// The known shifts are h=-2^(-332192807). Zero requests a direct calculation.
// Lift h-32 into the single multiple of 960 below 960p, then divide exactly.
extern "C" void dense_roots(Word count, const Word* primes, Word* shifts) {
    std::array<Word, stride> negative_inverse{};
    for (Word a = 1; a < stride; a += 2)
        for (Word b = 1; b < stride; b += 2)
            if ((a * b + 1) % stride == 0) negative_inverse[a] = b;
    for (Word i = 0; i < count; ++i) {
        const Word p = primes[i];
        assert(p > trial_limit && p < (Word(1) << 54) && negative_inverse[p % stride]);
        const Word h = shifts[i] ? shifts[i] % p : p - inverse_power(p);
        const Word delta = h >= 32 ? h - 32 : h + p - 32;
        const Word k = ((delta % stride) * negative_inverse[p % stride]) % stride;
        const Word value = delta + k * p;
        assert(value % stride == 0 && value / stride < p);
        shifts[i] = value / stride;
    }
}

// One pass over x² + y² ≡ 5 (mod 32768) for all Prime Grid diagonal pixels.
#include <array>
#include <cstdint>

namespace {
constexpr uint32_t stride = 32768;
constexpr uint32_t half = stride / 2;

static bool proth(uint64_t n) {
    uint64_t x = 3;
    uint64_t r = 1;
    for (uint64_t e = (n-1)/2; e; e >>= 1) {
        if (e & 1) r = (r*x) % n;
        x = x*x % n;
    }
    return r == n-1;
}

static bool candidate(uint32_t k) {
    // Keep m odd and odd part 5 mod 6.
    return k != 0 && k % 3 == 2 && (__builtin_ctz(k) % 2 == 0);
}

static bool eligible(uint32_t offset, uint32_t k) {
    if (offset == 1) return candidate(k);
    return k > 0 && (offset + stride*k) % 24 == 17;
}

static uint32_t first_multiple(uint32_t divisor, uint32_t offset) {
    // An odd d is its own inverse modulo 8. Three doublings give 24 bits.
    uint32_t inverse = divisor;
    for (int i = 0; i < 3; ++i) inverse *= 2 - divisor*inverse;
    uint64_t product = uint64_t(divisor) * ((offset*inverse) % stride);
    return (product-offset) / stride;
}
}

extern "C" void separate(uint8_t *result) {
    result[0] = 0;
    for (uint32_t k = 1; k < stride; ++k) {
        result[k] = candidate(k) && k % 5 != 3 && proth(1 + k*stride);
    }
}

// Sieve the same progression through 251, including construction of the roots.
extern "C" void screened(uint8_t *result) {
    std::array<bool, 252> composite{};
    for (uint32_t k = 0; k < stride; ++k) result[k] = 1;
    for (uint32_t p = 3; p <= 251; p += 2) {
        if (composite[p]) continue;
        for (uint32_t i = p*p; i <= 251; i += 2*p) composite[i] = true;
        for (uint32_t k = first_multiple(p, 1); k < stride; k += p) result[k] = 0;
    }
    result[0] = 0;
    for (uint32_t k = 1; k < stride; ++k)
        result[k] = result[k] && candidate(k) && k % 5 != 3 && proth(1 + k*stride);
}

extern "C" void shared(uint8_t *result, uint8_t *parity) {
    // For each odd square class u ≡ 1 mod 8 there is a unique odd s < 8192
    // with 9s² ≡ u mod 32768. All positive roots are ±s modulo 16384.
    std::array<uint16_t, stride/8> roots;
    for (uint32_t s = 1; s < half/2; s += 2) roots[9*s*s % stride / 8] = s;
    for (uint32_t k = 0; k < stride; ++k) parity[k] = 0;
    constexpr uint64_t limit = 5ull*(1 + (stride-1)*stride);
    for (uint64_t y = 2; y*y < limit; y += 4) {
        if (y % 3 == 0) continue;
        const uint32_t s = roots[(5 - y*y) % stride / 8];
        for (uint32_t a : {s, half-s}) {
            for (uint64_t x = 3*a; x*x + y*y <= limit; x += 3*half) {
                const uint32_t index = (x*x + y*y - 5)/stride;
                if (index % 5 == 0) parity[index/5] ^= 1;
            }
        }
    }
    result[0] = 0;
    for (uint32_t k = 1; k < stride; ++k) {
        result[k] = parity[k] && candidate(k) && k % 5 != 3 && proth(1 + k*stride);
    }
}

// A complete reference sieve for the same line, including multiples of 5.
extern "C" void full_sieve(uint32_t offset, uint8_t *result) {
    std::array<bool, stride> composite{};
    for (uint32_t k = 0; k < stride; ++k) result[k] = eligible(offset, k);
    for (uint32_t p = 3; p < stride; p += 2) {
        if (composite[p]) continue;
        for (uint32_t i = p*p; i < stride; i += 2*p) composite[i] = true;
        for (uint32_t k = first_multiple(p, offset); k < stride; k += p) result[k] = 0;
    }
}

// Count x² + y² = n with x odd, y positive even, then remove square multiples.
// All possible n are 17 mod 24, hence any square divisor leaves cofactor >= 17.
extern "C" void square_sieve(uint32_t offset, uint8_t *result, uint8_t *parity) {
    // Precondition: 1 <= offset < stride and offset = 1 mod 8.
    std::array<uint16_t, stride/8> roots;
    for (uint32_t x = 1; x < half/2; x += 2) roots[(x*x % stride)/8] = x;
    for (uint32_t k = 0; k < stride; ++k) parity[k] = 0;
    const uint32_t limit = offset + (stride-1)*stride;
    for (uint32_t y = 4; y < stride; y += 4) {
        if (y % 3 == 0) continue;
        const uint32_t s = roots[((offset - y*y) % stride)/8];
        for (uint32_t x : {s, half-s, half+s, stride-s}) {
            uint32_t n = x*x + y*y;
            if (n <= limit) parity[n/stride] ^= 1;
        }
    }
    for (uint32_t k = 0; k < stride; ++k) result[k] = parity[k] && eligible(offset, k);
    for (uint32_t s = 5; s*s <= limit/17; s += 2) {
        if (s % 3 == 0) continue;
        uint32_t square = s*s;
        for (uint32_t k = first_multiple(square, offset); k < stride; k += square)
            result[k] = 0;
    }
}

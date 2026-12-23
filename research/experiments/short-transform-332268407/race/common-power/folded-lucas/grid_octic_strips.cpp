// Project the prime pixels in the 65,520 wheel to octic input positions.
// Input: sorted native uint32 primes. Output: newly eliminated (j, p) pairs.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

using Word = std::uint64_t;
constexpr Word R = 41524074, first = 134217731, count = 28758602;
constexpr Word limit = 1048575, last = 536838145;
constexpr Word layer_limit = 8ULL * 16320 * 32767;

Word power(Word base, Word exponent, Word p) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = result * base % p;
        base = base * base % p;
        exponent >>= 1;
    }
    return result;
}

struct Radicals {
    Word s, c, omega;
};

Radicals radicals(Word p) {
    const Word k = p / 48;
    if (p % 48 == 7) {
        const Word z = power(16, k, p);
        const Word s = 4 * power(z, 3, p) % p;
        Word omega = s * z % p;
        if (omega == 1) {
            Word root = power(p - 3, (p + 1) / 4, p);
            omega = (root - 1) * ((p + 1) / 2) % p;
        }
        return {s, power((s + p - 2) % p, (p + 1) / 4, p), omega};
    }
    assert(p % 48 == 1);
    Word z = 0, u = 0;
    for (Word b = 5; b < p; ++b) {
        z = power(b, k, p);
        u = power(z, 3, p);
        if (power(u, 8, p) == p - 1) break;
    }
    Word omega = power(z, 16, p);
    for (Word b = 2; omega == 1; ++b)
        omega = power(b, (p - 1) / 3, p);
    Word s = (power(u, 6, p) + p - u * u % p) % p;
    Word c = (power(u, 3, p) + power(u, 5, p)) % p;
    return {s, c, omega};
}

std::array<Word, 8> positions(Word p) {
    const auto [s, c, omega] = radicals(p);
    assert(s * s % p == 2 && (c * c + 2) % p == s);
    assert((omega * omega + omega + 1) % p == 0);
    // For each p mod 14, (1 + k*p)/14 is the inverse of 14.
    static constexpr unsigned multiplier[] = {0, 13, 0, 9, 0, 11, 0, 0, 0, 3, 0, 5, 0, 1};
    const Word inv = (1 + p * multiplier[p % 14]) / 14;
    assert(14 * inv % p == 1);
    const Word shift = p - first * inv % p;
    const Word scale = power((p + 1) / 2, R, p) * inv % p * inv % p;
    std::array<Word, 8> offsets;
    int index = 0;
    for (Word a : {s, p - s}) {
        const Word h = a == s ? c : (1 + s) * c % p;
        for (Word w : {omega, p - 1 - omega}) {
            const Word r = p - a * w % p;
            const Word y = h * (p - 1 - w) % p;
            // Keep both factors below p so the products fit for 32-bit primes.
            const Word term = (a + 2*p - r - 2) % p;
            const Word factor = scale * term % p * ((3 + a) % p) % p;
            offsets[index++] = (shift + factor * ((r + y) % p)) % p;
            offsets[index++] = (shift + factor * ((r + p - y) % p)) % p;
        }
    }
    std::sort(offsets.begin(), offsets.end());
    assert(std::adjacent_find(offsets.begin(), offsets.end()) == offsets.end());
    return offsets;
}

int main() {
    const auto start = std::clock();
    std::vector<unsigned char> alive(count, 1);
    std::uint32_t pixel;
    Word previous = 7, survivors = count, used = 0;
    while (std::fread(&pixel, sizeof pixel, 1, stdin) == 1) {
        const Word p = pixel;
        assert(previous < p && p <= layer_limit);
        if (previous <= last && p > last) {
            assert(used == 3523477 && survivors == 6072399);
        }
        if (previous <= limit && p > limit) {
            assert(survivors == 8803028);
            if (std::fwrite(alive.data(), 1, count, stdout) != count) return 1;
        }
        previous = p;
        ++used;
        for (Word offset : positions(p)) {
            for (Word j = offset; j < count; j += p) {
                if (!alive[j]) continue;
                alive[j] = 0;
                --survivors;
                if (p > limit) {
                    const std::uint32_t hit[] = {static_cast<std::uint32_t>(j), pixel};
                    if (std::fwrite(hit, sizeof hit, 1, stdout) != 1) return 1;
                }
            }
        }
    }
    assert(used >= 3523477 && std::feof(stdin));
    std::fprintf(stderr, "Survivors %llu, CPU seconds %.3f\n",
                 static_cast<unsigned long long>(survivors),
                 double(std::clock() - start) / CLOCKS_PER_SEC);
    return std::fflush(stdout) != 0;
}

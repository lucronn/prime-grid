// CPU control for the 1:1K:10:512:101 table at the crossover exponent.
#include "mersenne_table_native.cuh"

#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error The layout control requires assertions.
#endif

namespace {
constexpr unsigned exponent = 389151821;
constexpr unsigned words = 10u << 20;
constexpr unsigned pairs = words / 2;
constexpr unsigned width = 1024;
constexpr unsigned lines = pairs / width;
constexpr unsigned lanes = 128;
constexpr unsigned binaryHeight = lines / 5;
constexpr unsigned binaryLength = width * binaryHeight;
static_assert(sizeof(unsigned) == 4 && exponent / words == 37);
static_assert(binaryLength % 5 == 1 && words < (1u << 24));

// Oracle: the physical line is the simultaneous residue mod 5 and mod 1024.
// The logical digit boundaries are ceil(k*p/N), including the final endpoint.
unsigned column(unsigned pair) { return pair / binaryHeight % width; }
unsigned line(unsigned pair) { return pair % lines; }

unsigned boundary(unsigned k) {
    return (uint64_t(k) * exponent + words - 1) / words;
}

bool big(unsigned k) { return boundary(k + 1) - boundary(k) == 38; }

// Low halves of PRPLL's cl/weight.cl counters. The field rotation and
// the inverse normalization live only in the upper 32 bits.
constexpr uint64_t fraction = (__uint128_t(exponent % words) << 64) / words - 1;
constexpr unsigned hi = fraction >> 32;
constexpr unsigned lo = unsigned(fraction);

unsigned step(unsigned distance) {
    return distance * hi + unsigned((uint64_t(distance) * lo) >> 32);
}

unsigned pfaPair(unsigned x, unsigned g) {
    const unsigned q = x * binaryHeight + g % binaryHeight;
    return q + binaryLength * ((g % 5 + 5 - q % 5) % 5);
}

unsigned combo(unsigned pair) {
    // comboFracBits subtracts one, then pfaComboOfPair adds 0xffffffff.
    return step(2 * pair) - 2;
}

unsigned comboI(unsigned lane, unsigned i, unsigned g) {
    const unsigned first = pfaPair(lane, g);
    if (i == 0) return combo(first);
    const unsigned stride = lanes * binaryHeight;
    const unsigned rowStep = (5 - i * (stride % 5) % 5) % 5;
    const unsigned delta = i * stride + binaryLength * rowStep;
    // pfaComboStep adds N words back to a negative distance on a row wrap.
    assert((first + delta) % pairs == pfaPair(lane + i * lanes, g));
    return combo(first) + step(2 * delta);
}

void checkLayout() {
    unsigned lowBig = 0, highBig = 0, previousBig = 0, rounded = 0;
    for (unsigned j = 0; j < pairs; ++j) {
        const unsigned x = column(j), g = line(j);
        const unsigned prev = j == 0 ? pairs - 1 : j - 1;
        assert(pfaPair(x, g) == j);
        assert(table_native::previousX(x, g) == column(prev));
        assert(table_native::previousLine(g) == line(prev));

        const unsigned entrance = combo(j);
        const unsigned fused = comboI(x % lanes, x / lanes, g);
        assert((entrance < hi) == big(2 * prev + 1));
        for (unsigned counter : {entrance, fused}) {
            const unsigned after = counter + hi;
            assert((after <= hi) == big(2 * j));
            assert((after >= 0u - hi) == big(2 * j + 1));
        }
        previousBig += entrance < hi;
        lowBig += fused + hi <= hi;
        highBig += fused + hi >= 0u - hi;
        rounded += fused != entrance;
    }
    assert(lowBig + highBig == exponent % words && previousBig == highBig);
    std::cout << pairs << " pairs, big low/high/predecessor " << lowBig << "/"
              << highBig << "/" << previousBig << ", distinct counters " << rounded << "\n";
}

void checkPacking() {
    // Encode the logical digit number in three successive byte planes.
    // A single plane could hide an alias between indices 256 apart.
    std::vector<unsigned> packed(words / 4);
    for (unsigned shift : {0u, 8u, 16u}) {
        unsigned pos = 0;
        for (unsigned high : {0u, 1u}) {
            for (unsigned g = 0; g < lines; ++g) {
                for (unsigned half : {0u, 1u}) {
                    for (unsigned lane = 0; lane < lanes; ++lane) {
                        unsigned value = 0;
                        for (unsigned byte = 0; byte < 4; ++byte) {
                            const unsigned x = lane + lanes * (4 * half + byte);
                            const unsigned k = 2 * pfaPair(x, g) + high;
                            value |= ((k >> shift) & 255u) << (8 * byte);
                        }
                        packed[pos++] = value;
                    }
                }
            }
        }
        assert(pos == packed.size());
        for (unsigned k = 0; k < words; ++k) {
            const unsigned x = column(k / 2), g = line(k / 2);
            const unsigned actual = table_native::threshold(packed.data(), x, g, k % 2);
            assert(actual == ((k >> shift) & 255u));
        }
    }
    std::cout << words << " unique packed threshold bytes\n";
}

void checkEntrance() {
    unsigned cases = 0;
    for (bool wide : {false, true}) {
        const long long base = 1ll << (37 + wide);
        for (unsigned t = 0; t < 256; ++t) {
            // Both sides of every nine-bit boundary, including +/- half
            // and the redundant high words that carryB can leave behind.
            for (int bin = -512; bin <= 512; ++bin) {
                for (int delta : {-1, 0, 1}) {
                    const long long y = bin * (base / 512) + delta;
                    if (y <= -base || y >= base) continue;
                    const long long numerator = 512 * y + (2 * t + 1) * base;
                    const long long denominator = 512 * base;
                    const int expected = int(numerator / denominator) - (numerator % denominator < 0);
                    const int own = table_native::shift(y, wide, t);
                    assert(own == expected);
                    for (int incoming : {-1, 0, 1}) {
                        const auto d = table_native::recode(y, wide, own, incoming);
                        assert(d + base * expected == y + incoming);
                        assert(-base < d && d < base);
                        ++cases;
                    }
                }
            }
        }
    }
    std::cout << cases << " signed entrance cases\n";
}

void checkWrap() {
    // With just the last high digit at a signed half, the first low digit
    // must pick up ±1. An unsigned comparison alone loses the negative case.
    const bool lastBig = big(words-1);
    const long long half = 1ll << (36+lastBig);
    for (int sign : {-1, 1}) {
        const auto t = sign < 0 ? 0u : 255u;
        const int end = table_native::shift(sign*half, lastBig, t);
        assert(end == sign);
        assert(table_native::recode(sign*half, lastBig, end, 0) == -sign*half);
        assert(table_native::recode(0, big(0), 0, end) == sign);
    }
}

void checkSplits() {
    // Force exact ties and their neighbors. Random full-width products
    // almost never land on a specific 28- or 29-bit boundary.
    using Wide = __int128_t;
    unsigned cases = 0;
    for (bool wide : {false, true}) {
        const Wide base = Wide(1) << (37 + wide);
        for (unsigned t = 0; t < 256; ++t) {
            const Wide tie = (511-2*t)*(base/512);
            for (int sign : {-1, 1}) {
                for (unsigned shift : {0u, 17u, 54u}) {
                    const Wide multiple = sign*(Wide(1) << shift);
                    for (int d : {-1, 0, 1}) {
                        const Wide x = multiple*base + tie + d;
                        auto check = [&](table_native::Split result) {
                            assert(result.carry == multiple + (d >= 0));
                            assert(result.digit == x - base*result.carry);
                            ++cases;
                        };
                        check(table_native::split(uint64_t(x), int64_t(x >> 32), wide, t));
                        if (shift < 54) check(table_native::splitLow(int64_t(x), wide, t));
                    }
                }
            }
        }
    }
    std::cout << cases << " signed split boundary cases\n";
}
}  // namespace

int main() {
    checkLayout();
    checkPacking();
    checkEntrance();
    checkWrap();
    checkSplits();
}

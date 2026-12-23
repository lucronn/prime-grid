// Independent radix-two CPU control for the signed, pre-scaled convolution.
#include "scaled-weights.h"
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <vector>

constexpr size_t n = 1u << 24;
constexpr size_t p = 332268407;
constexpr size_t bytes = (p + 7) / 8;
using Words = std::vector<uint64>;

std::vector<uint8> read_value(const char* path) {
    std::ifstream file(path, std::ios::binary);
    std::vector<uint8> data(bytes);
    if (!file.read(reinterpret_cast<char*>(data.data()), bytes) || file.peek() != EOF)
        throw std::runtime_error("unexpected input size");
    std::reverse(data.begin(), data.end());
    data.resize(bytes + 3);
    return data;
}

uint64 digit(const std::vector<uint8>& data, size_t bit, unsigned width) {
    const auto ptr = data.data() + bit / 8;
    uint32 word = ptr[0] | uint32(ptr[1]) << 8 | uint32(ptr[2]) << 16 | uint32(ptr[3]) << 24;
    return (word >> (bit % 8)) & ((1u << width) - 1);
}

// Forward decimation in frequency, inverse decimation in time. The two
// transforms share bit-reversed order. The inverse here is unnormalized.
void transform(Words& a, bool inverse) {
    Words twiddle(n / 2);
    for (int level = 0; level < 24; ++level) {
        const size_t half = size_t(1) << (inverse ? level : 23 - level);
        uint64 root = mod_root_nth(2 * half);
        if (inverse) root = mod_invert(root);
        twiddle[0] = 1;
        for (size_t i = 1; i < half; ++i) twiddle[i] = mod_mul(twiddle[i - 1], root);
        for (size_t start = 0; start < n; start += 2 * half) {
            for (size_t i = 0; i < half; ++i) {
                const auto x = a[start + i], y = a[start + i + half];
                if (inverse) {
                    const auto z = mod_mul(y, twiddle[i]);
                    a[start + i] = mod_add(x, z);
                    a[start + i + half] = mod_sub(x, z);
                } else {
                    a[start + i] = mod_add(x, y);
                    a[start + i + half] = mod_mul(mod_sub(x, y), twiddle[i]);
                }
            }
        }
    }
}

int main() {
    Words weights(2 * n), a(n);
    std::vector<uint8> widths(n);
    scaled_weights(n, p, weights.data(), widths.data());
    const auto slot = [](size_t i) { return 2 * ((i % 4) * (n / 4) + i / 4); };
    const auto source = read_value("prp-verified-4151.bin");
    const auto expected = read_value("gmp-after-1.bin");
    size_t bit = 0;
    uint64 incoming = digit(source, p - 1, 1);
    for (size_t i = 0; i < n; ++i) {
        const uint64 d = digit(source, bit, widths[i]);
        const uint64 high = d >> (widths[i] - 1);
        const auto centered = mod_sub(d + incoming, high << widths[i]);
        a[i] = mod_mul(centered, weights[slot(i)]);
        incoming = high;
        bit += widths[i];
    }
    if (bit != p) return 1;
    transform(a, false);
    // Marin's folded last stage returns n/2 times a convolution. The full
    // CPU transform returns n, so halve each frequency-domain square here.
    for (auto& x : a) x = mod_half(mod_sqr(x));
    transform(a, true);
    for (size_t i = 0; i < n; ++i) a[i] = mod_mul(a[i], weights[slot(i) + 1]);
    // One pass finds the wraparound carry. Start the second with it and
    // check closure as well as every mixed-radix digit against GMP.
    int64_t carry = 0;
    for (int pass = 0; pass < 2; ++pass) {
        const int64_t start = carry;
        bit = 0;
        for (size_t i = 0; i < n; ++i) {
            const int64_t coefficient = a[i] <= MOD_P / 2 ? int64_t(a[i]) : -int64_t(MOD_P - a[i]);
            const int64_t total = coefficient + carry;
            const uint64 actual = uint64(total) & ((1ull << widths[i]) - 1);
            carry = total >> widths[i];
            if (pass && actual != digit(expected, bit, widths[i])) {
                std::fprintf(stderr, "GMP mismatch at bit %zu\n", bit);
                return 1;
            }
            bit += widths[i];
        }
        if (pass && carry != start) return 1;
    }
    std::printf("PASS scaled square 4151..4152: %zu bits match GMP, carry closed\n", bit);
}

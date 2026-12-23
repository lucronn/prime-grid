#include "marin/ibdwt.h"
#include "scaled-weights.h"
#include <chrono>
#include <cstdio>
#include <vector>

using Clock = std::chrono::steady_clock;
constexpr size_t n = 1u << 24;
constexpr uint32 exponent = 332268407;

int main() {
    std::vector<uint64> original(2 * n), scaled(2 * n);
    std::vector<uint8> widths(n), new_widths(n);
    const auto start = Clock::now();
    ibdwt::weights_widths(n, exponent, original.data(), widths.data());
    const auto middle = Clock::now();
    scaled_weights(n, exponent, scaled.data(), new_widths.data());
    const auto end = Clock::now();
    const uint64 scale = mod_invert(n / 2);
    for (size_t i = 0; i < n; ++i) {
        if (widths[i] != new_widths[i] ||
            mod_mul(scaled[2 * i], n / 2) != original[2 * i] ||
            mod_mul(scaled[2 * i + 1], scale) != original[2 * i + 1] ||
            mod_mul(scaled[2 * i], scaled[2 * i + 1]) != 1) {
            std::fprintf(stderr, "width or weight mismatch at %zu\n", i);
            return 1;
        }
    }
    // Check the entire scaled product/decoding path on a spread of terms,
    // against a separate integer calculation of the wrap and bit position.
    const auto slot = [](size_t i) { return 2 * ((i % 4) * (n / 4) + i / 4); };
    const auto bit = [](size_t i) { return (i * exponent + n - 1) / n; };
    for (size_t i = 0; i < n; ++i) {
        const size_t j = (i * 48271 + 53) % n;
        const size_t k = (i + j) % n;
        const size_t shift = bit(i) + bit(j) - bit(i + j);
        const uint64 product = mod_mul(scaled[slot(i)], scaled[slot(j)]);
        const uint64 decoded = mod_mul(mod_mul(product, n / 2), scaled[slot(k) + 1]);
        if (shift > 1 || decoded != (1ull << shift)) {
            std::fprintf(stderr, "term mismatch at %zu, %zu\n", i, j);
            return 1;
        }
    }
    std::printf("{\"exponent\":%u,\"full_weight_pairs\":%zu,\"widths\":%zu,"
                "\"product_terms\":%zu,\"original_setup_s\":%.6f,\"scaled_setup_s\":%.6f}\n",
                exponent, n, n, n, std::chrono::duration<double>(middle-start).count(),
                std::chrono::duration<double>(end-middle).count());
}

// Join two rectangular product tables at the single forbidden residue.
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {
using U = std::uint32_t;
using Wide = std::uint64_t;

U power(U x, U e, U p) {
    U y = 1;
    while (e > 0) {
        if (e & 1) y = Wide(y) * x % p;
        x = Wide(x) * x % p;
        e >>= 1;
    }
    return y;
}
}

// Each input row contains p, -2^(-m) mod p, then the four small axes.
// A bit at (i,j) is cleared when the corresponding grid entry is composite.
extern "C" void strike(const U* data, std::size_t count, U a, U b, U c, U e,
                       std::uint8_t* bits) {
    const U width = c * e;
    assert(width % 8 == 0 && count > 0);
    const std::size_t stride = 2 + a + b + c + e;
    std::vector<int> head(data[(count - 1) * stride]);
    std::vector<int> next(width);
    std::vector<U> lhs(c), rhs(e);
    for (std::size_t k = 0; k < count; ++k, data += stride) {
        const U p = data[0];
        assert(p > 2 && p <= head.size());
        const U* x = data + 2;
        const U* y = x + a;
        const U* z = y + b;
        const U* w = z + c;
        for (U i = 0; i < c; ++i) lhs[i] = Wide(data[1]) * power(z[i], p - 2, p) % p;
        for (U j = 0; j < e; ++j) rhs[j] = power(w[j], p - 2, p);

        std::fill_n(head.begin(), p, -1);
        for (U i = 0; i < c; ++i) {
            for (U j = 0; j < e; ++j) {
                U target = Wide(lhs[i]) * rhs[j] % p;
                if (!target) continue;  // A zero column cannot give -1.
                const U col = i * e + j;
                next[col] = head[target];
                head[target] = col;
            }
        }
        for (U i = 0; i < a; ++i) {
            for (U j = 0; j < b; ++j) {
                const U r = Wide(x[i]) * y[j] % p;
                auto* row = bits + (i * b + j) * (width / 8);
                for (int col = head[r]; col >= 0; col = next[col]) {
                    row[col / 8] &= ~(1u << (col % 8));
                }
            }
        }
    }
}

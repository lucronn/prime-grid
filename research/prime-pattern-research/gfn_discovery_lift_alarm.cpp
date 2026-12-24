// Independent modular oracle. Use the same root convention as gfn_dither_ntt.h
// but stop at eight coefficients, and allow just one subtree of the full square.
#include "gfn_dither_ntt.h"
#include <cassert>

namespace {
using namespace dither_ntt::detail;
using U = uint32_t;
using Wide = uint64_t;

U twist(const std::vector<Twiddle>& table, U width, U index, U q) {
    if (width == 1) return q-1;
    const U positive = table[(width+index)/2].value;
    return index & 1 ? q-positive : positive;
}

void octet(U* row, U root, U q) {
    // At most eight products of residues, each smaller than (1,104,000,000)^2.
    Wide product[15] = {};
    for (int i = 0; i < 8; ++i) {
        product[i+i] += Wide(row[i])*row[i];
        for (int j = 0; j < i; ++j)
            product[i+j] += 2*Wide(row[i])*row[j];
    }
    for (int i = 0; i < 7; ++i)
        row[i] = U((product[i] + (product[i+8]%q)*root) % q);
    row[7] = U(product[7]%q);
}
} // namespace

// x has n/width canonical coefficients already folded modulo X^(n/width)-t.
extern "C" void branch_square(U* x, U n, U q, U width, U t) {
    const U leaves = n/8;
    assert(n >= 8 && n <= (1<<21) && !(n & (n-1)));
    assert(q < 1104000000 && (q-1)%(2*leaves) == 0);
    assert(width && width <= leaves && !(width & (width-1)));
    const U root = root_of_order(2*leaves, q);
    std::vector<Twiddle> table(leaves);
    table[0] = Twiddle::make(1, q);
    for (U groups = 1; groups < leaves; groups *= 2) {
        const auto factor = Twiddle::make(power(root, leaves/(2*groups), q), q);
        for (U i = 0; i < groups; ++i)
            table[groups+i] = Twiddle::make(factor.multiply(table[i].value, q), q);
    }
    U selected = 0;
    while (selected < width && twist(table, width, selected, q) != t)
        ++selected;
    assert(selected < width);
    for (U count = width; count < leaves; count *= 2) {
        const U half = n/(2*count);
        for (U block = 0; block < count/width; ++block) {
            const Twiddle w = table[count+selected*(count/width)+block];
            U* row = x+2*half*block;
            for (U i = 0; i < half; ++i) {
                const U a = row[i], b = w.multiply(row[i+half], q);
                row[i] = add(a, b, q);
                row[i+half] = subtract(a, b, q);
            }
        }
    }
    const U packets = leaves/width;
    for (U i = 0; i < packets; ++i)
        octet(x+8*i, twist(table, leaves, selected*packets+i, q), q);
    for (U count = leaves/2; count >= width; count /= 2) {
        const U half = n/(2*count);
        for (U block = 0; block < count/width; ++block) {
            const Twiddle mirror = table[2*count-1-selected*(count/width)-block];
            U* row = x+2*half*block;
            for (U i = 0; i < half; ++i) {
                const U a = row[i], b = row[i+half];
                row[i] = add(a, b, q);
                row[i+half] = mirror.multiply(subtract(b, a, q), q);
            }
        }
    }
    const auto normalize = Twiddle::make(power(packets, q-2, q), q);
    for (U j = 0; j < n/width; ++j)
        x[j] = normalize.multiply(x[j], q);
}

// Reduced grids: merge one descending square stream and eight ascending ones.
// The caller keeps all endpoints, including one step of overshoot, below 2^61.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <numeric>
#include <queue>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;

struct Term {
    Word residue;
    Word coordinate;
    Index block;
    Index form;

    bool operator>(const Term& other) const { return residue > other.residue; }
};

using Heap = std::priority_queue<Term, std::vector<Term>, std::greater<Term>>;

static Word root(Word n) {
    Word x = std::sqrt(double(n));
    while (x * x > n) --x;
    while ((x + 1) * (x + 1) <= n) ++x;
    return x;
}

// block j contains the exponents in [j*stride, (j+1)*stride).
extern "C" Word overlap(Word first, Word step, Index length, const Index* forms,
                        std::uint8_t* masks, std::uint8_t* parity, Word* counters) {
    const Word top = 4 * (first + step * (length - 1));
    const Word stride = 4 * step;
    Heap left, right;
    Word terms = 0;
    std::fill(masks, masks + length, 0);
    std::fill(parity, parity + length, 0);
    std::fill(counters, counters + 9, 0);
    for (Index j = 0; j < length; ++j) {
        const Word base = j * stride;
        const Word x = root(top - base);
        if (x && top - base - x * x < stride)
            left.push({top - base - x * x, x, j, 0});
        for (Index f = 0; f < 8; ++f) {
            const Word d = forms[f];
            const Word y = base ? root((base - 1) / d) + 1 : 1;
            const Word v = d * y * y;
            if (v <= top && v - base < stride)
                right.push({v - base, y, j, f});
        }
    }
    std::vector<Term> tied;
    while (!left.empty() && !right.empty()) {
        const Word key = std::min(left.top().residue, right.top().residue);
        tied.clear();
        while (!left.empty() && left.top().residue == key) {
            Term row = left.top();
            left.pop();
            ++terms;
            tied.push_back(row);
            row.residue += 2 * row.coordinate - 1;
            if (--row.coordinate && row.residue < stride) left.push(row);
        }
        while (!right.empty() && right.top().residue == key) {
            Term col = right.top();
            right.pop();
            ++terms;
            for (const auto& row : tied) {
                if (row.block < col.block) continue;
                const Index i = length - 1 - (row.block - col.block);
                if (col.form == 0 && row.coordinate % 4 == 2) {
                    ++counters[8];  // All original pairs, odd first coordinate.
                    parity[i] ^= 1;
                }
                if (std::gcd(row.coordinate, col.coordinate) <= 2) {
                    masks[i] |= std::uint8_t(1u << col.form);
                    ++counters[col.form];
                }
            }
            col.residue += forms[col.form] * (2 * col.coordinate + 1);
            ++col.coordinate;
            if (col.residue < stride && col.block * stride + col.residue <= top)
                right.push(col);
        }
    }
    return terms;
}

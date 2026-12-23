// Scaled, single-pass calculation of the four power sums in grid_affine_parity.py.
#include <cstdint>
#include <numeric>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;

static Index multiply(Index a, Index b, Index polynomial) {
    Index product = 0;
    while (b) {
        if (b & 1) product ^= a;
        b >>= 1;
        a <<= 1;
        if (a & (1u << 26)) a ^= polynomial;
    }
    return product;
}

struct Entry {
    Word residue;
    Index y;
    Index previous;
};

// Python restricts the maximum label and stride to below 2^62.
// Positive odd y <= sqrt(last)/2 gives fewer than 2^30 entries.
extern "C" void aggregate(Word first, Word step, Word last, Index ymax,
                          Index polynomial, Index* sums) {
    Index slots = 1;
    while (slots < ymax) slots <<= 1;
    std::vector<Index> head(slots, 0);
    std::vector<Entry> entries;
    entries.reserve((ymax+1)/2+1);
    entries.push_back({0, 0, 0});
    // All remainders share three low bits. Mix both halves of the quotient.
    auto bucket = [slots](Word residue) {
        Word key = (residue >> 3) * 0x9e3779b97f4a7c15ULL;
        return Index(key ^ (key >> 32)) & (slots-1);
    };
    for (Word y = 1; y <= ymax; y += 2) {
        Word residue = 4*y*y % step;
        Index slot = bucket(residue);
        entries.push_back({residue, Index(y), head[slot]});
        head[slot] = Index(entries.size()-1);
    }
    Word offset = first % step;
    for (Word x = 1; x*x <= last; x += 2) {
        Word target = (offset+step-x*x % step) % step;
        for (Index j = head[bucket(target)]; j; j = entries[j].previous) {
            if (entries[j].residue != target) continue;
            Word y = entries[j].y;
            Word norm = x*x+4*y*y;
            if (norm < first || norm > last || std::gcd(x, y) != 1) continue;
            Index label = Index((norm-first)/step);
            Index square = multiply(label, label, polynomial);
            Index cube = multiply(label, square, polynomial);
            sums[0] ^= 1;
            sums[1] ^= label;
            sums[2] ^= cube;
            sums[3] ^= multiply(cube, square, polynomial);
        }
    }
}

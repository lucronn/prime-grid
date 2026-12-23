// Small integer benchmark. The two paths share the exact same divisor list.
#include <cstdint>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;

// Pairs of trial divisors and their contributions. All labels are 1 mod r,
// 5 mod 8, and coprime to the screen and to the offset b dividing the wheel.
struct Term {
    Index d;
    Index weight;
};

extern "C" void extract(const Term* terms, Index count, Word center, Index width,
                        const Index* offsets, Index size, Index r,
                        bool grouped, Index* result) {
    if (!grouped) {
        for (Index j = 0; j < size; ++j) {
            Word n = center / offsets[j] + 1;
            for (Index i = 0; i < count; ++i) {
                const auto [d, weight] = terms[i];
                if (Word(d)*d >= n) break;
                if (n % d == 0) result[j] = (result[j]+weight) % r;
            }
        }
        return;
    }

    // b | center. The label 1+center/b is divisible by d exactly when
    // b = -center mod d. Only the smaller divisor in each pair contributes.
    std::vector<Index> lookup(width+1, size);
    for (Index j = 0; j < size; ++j) lookup[offsets[j]] = j;
    for (Index i = 0; i < count; ++i) {
        const auto [d, weight] = terms[i];
        for (Word b = d-center%d; b <= width; b += d) {
            const Index j = lookup[b];
            if (j < size && Word(d)*d <= center/b) {
                result[j] = (result[j]+weight) % r;
            }
        }
    }
}

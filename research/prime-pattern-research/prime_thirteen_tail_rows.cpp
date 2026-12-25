#include <array>
#include <cstddef>
#include <cstdint>

using Word = std::uint32_t;

// All residues are strictly below p <= 200,000,000.
static Word subtract(Word left, Word right, Word p) {
    return left >= right ? left - right : left + p - right;
}

struct Bucket {
    Word stamp;
    Word rows;
};

static Word key(Word residue) {
    return (residue >> 8) & 1023;
}

// Inputs: distinct increasing primes, the two normalized starting residues,
// and the A and B steps in horizontal units. At most 2*14*13 hits per prime.
// Output: (prime, site) pairs in that order. Both methods visit a row once.
extern "C" std::size_t collect_rows(
    const Word* data, std::size_t count, Word* output, int indexed
) {
    std::array<Bucket, 1024> table{};
    std::size_t hits = 0;
    for (std::size_t j = 0; j < count; ++j) {
        const Word* row = data + 5*j;
        const Word p = row[0], step_a = row[3], step_b = row[4];
        std::array<Word, 13> shifts;
        Word offset = 0;
        for (Word b = 0; b < 13; ++b) {
            shifts[b] = offset;
            if (indexed) {
                auto enter = [&](Word slot) {
                    auto& bucket = table[slot];
                    if (bucket.stamp != p) bucket = {p, 0};
                    bucket.rows |= 1u << b;
                };
                enter(key(offset));
                // x in [0,12] crosses at most one ordinary boundary.
                // If it crosses p, also cover the start of the circle.
                if (key(offset + 12) != key(offset)) enter(key(offset + 12));
                if (offset + 12 >= p) enter(0);
            }
            offset += step_b;
            if (offset >= p) offset -= p;
        }
        for (Word board = 0; board < 2; ++board) {
            Word start = row[board+1];
            for (Word a = 0; a < 14; ++a) {
                auto check = [&](Word b) {
                    Word x = subtract(start, shifts[b], p);
                    if (x < 13) {
                        output[2*hits] = p;
                        output[2*hits+1] = board*2366 + (13*a+b)*13 + x;
                        ++hits;
                    }
                };
                if (indexed) {
                    const auto& bucket = table[key(start)];
                    if (bucket.stamp == p) {
                        for (Word mask = bucket.rows; mask; mask &= mask-1) {
                            check(static_cast<Word>(__builtin_ctz(mask)));
                        }
                    }
                } else {
                    for (Word b = 0; b < 13; ++b) check(b);
                }
                start = subtract(start, step_a, p);
            }
        }
    }
    return hits;
}

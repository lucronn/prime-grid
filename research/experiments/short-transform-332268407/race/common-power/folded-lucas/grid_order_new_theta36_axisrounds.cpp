// Reduced two-round prime selector. The common stride shares one table per round.
#include "grid_order_new_theta36_circle.cpp"

static inline Index shift_tag(Index value) {
    // Multiply by z modulo (z^9+z^4+1)(z^13+z^4+z^3+z+1).
    return (value << 1) ^ ((value >> 21) ? 0x4217abU : 0);
}

template<bool weighted>
static Index sweep(const Word* starts, Index rows, Word d, Index width, const Index* seeds) {
    const Word top = *std::max_element(starts, starts+rows) + d*(width-1);
    std::vector<Index> table(d);
    std::vector<Index> tags(rows, 1);
    if constexpr (weighted) std::copy_n(seeds, rows, tags.begin());

    Word x = root(24*top+1);
    if (x % 2 == 0) --x;
    if (x % 3 == 0) x -= 2;
    Word delta = x % 6 == 1 ? 2 : 4;
    Word y = 1, b = 0;
    Word previous = width-1, power = 0;
    Index score = 0;
    for (;;) {
        const Word a = (x*x-1)/24;
        while (b <= top-a) {
            if constexpr (weighted) {
                while (power < b/d) {
                    for (auto& tag : tags) tag = shift_tag(tag);
                    ++power;
                }
            }
            const Word residue = b % d;
            for (Index i = 0; i < rows; ++i) {
                // A carry in the sum a+b increments the slot number.
                const bool carry = residue > starts[i];
                const Word key = starts[i] + (carry ? d : 0) - residue;
                const Index value = tags[i];
                table[key] ^= weighted && carry ? shift_tag(value) : value;
            }
            y += 2;
            b = (y*y-1)/2;
        }
        if constexpr (weighted) {
            while (previous > a/d) {
                score = shift_tag(score);
                --previous;
            }
        }
        score ^= table[a%d];
        if (x == 1) return score;
        x -= delta;
        delta = 6-delta;
    }
}

// A null seed vector requests the single pilot bit.
extern "C" Index read_group(const Word* starts, Index rows, Word d, Index width,
                            const Index* seeds) {
    if (!d || d > (1U << 23) || !rows || rows > 256 || !width ||
        Word(rows)*width > 4185601 || *std::max_element(starts, starts+rows) >= d)
        return 1U << 22;
    if (seeds) return sweep<true>(starts, rows, d, width, seeds);
    return sweep<false>(starts, rows, d, width, nullptr);
}

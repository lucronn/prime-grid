// All parity decisions on a reduced line from one period of each coordinate.
#include "grid_order_new_theta36_axisprefix.cpp"

static void cumulative_xor(Word* bits, Index words) {
    Word carry = 0;
    for (Index i = 0; i < words; ++i) {
        Word v = bits[i];
        for (int shift = 1; shift < 64; shift *= 2) v ^= v << shift;
        bits[i] = v ^ carry;
        carry = Word(0) - (bits[i] >> 63);
    }
}

// Output bit i equals the parity on [0,i]. The caller supplies ceil(width/64) words.
extern "C" int period_prefix(Word start, Word d, Index width, Word* bits) {
    if (!d || start >= d || d > (1U << 21) || !width || width > (1U << 25))
        return 0;
    const Index words = (width+63)/64;
    std::fill(bits, bits+words, 0);

    // The positive odd y values above a residue are |y0+2td| with 0<y0<=d.
    std::vector<Index> head(d), next((d+1)/2);
    for (Word y = 1; y <= d; y += 2) {
        const Word residue = (y*y-1)/2 % d;
        next[y/2] = head[residue];
        head[residue] = y;
    }

    // Use exactly one sign of x, the one congruent to 1 mod 6.
    const Word repeats = d % 2 ? 1 : 2;
    const Word period = repeats*d;
    std::vector<Index> offsets;
    for (Word t = 0; t < period; ++t) {
        const Word x = std::abs(1+6*(std::int64_t(t)-std::int64_t(period/2)));
        const Word a = (x*x-1)/24;
        const Word need = start+d-a%d;
        for (Word y = head[need < d ? need : need-d]; y; y = next[y/2]) {
            const Word first = (a+(y*y-1)/2)/d;
            if (first >= width) continue;

            // For y=d the two signs enumerate the same lifts. Otherwise
            // merge their offsets in increasing order, stopping at the line end.
            offsets.clear();
            offsets.push_back(0);
            for (Word j = 1; ; ++j) {
                if (y < d) {
                    const Word low = 2*j*(j*d-y);
                    if (first+low >= width) break;
                    offsets.push_back(low);
                }
                const Word high = 2*j*(j*d+y);
                if (first+high >= width) break;
                offsets.push_back(high);
            }
            const auto row = [&](Word base) {
                for (Index offset : offsets) {
                    const Word slot = base+offset;
                    if (slot >= width) break;
                    bits[slot/64] ^= Word(1) << (slot%64);
                }
            };
            row(first);
            for (Word i = 1; ; ++i) {
                const Word low = first+repeats*i*(3*period*i-x)/2;
                if (low >= width) break;
                row(low);
                const Word high = first+repeats*i*(3*period*i+x)/2;
                if (high >= width) break;
                row(high);
            }
        }
    }
    cumulative_xor(bits, words);
    if (width%64) bits[words-1] &= (Word(1) << (width%64))-1;
    return 1;
}

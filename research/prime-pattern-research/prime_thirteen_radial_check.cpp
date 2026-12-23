// Independent replay. Emit the surviving k values as native little-endian
// uint64_t records. Arguments are the inclusive upper bound, anchor index
// and inclusive lower bound.
#include <algorithm>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <vector>

#if __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error This replay emits native little-endian records
#endif

using Word = std::uint64_t;
constexpr Word stride = 30030;
constexpr Word period = 17 * 19 * 23 * 37;
constexpr int bound = 719;

// Test the actual twelve terms without solving any linear congruences.
bool survives(Word anchor, Word k, Word q) {
    const Word step = stride * k;
    for (int j = 1; j <= 12; ++j)
        if ((anchor + step * j) % q == 0) return false;
    return true;
}

struct Cycle {
    int prime;
    std::vector<int> start;
    std::vector<Word> masks;
};

Cycle make_cycle(Word anchor, int q) {
    // For k = period*t, the divisibility tests repeat after q positions.
    std::vector<unsigned char> live(q);
    for (int t = 0; t < q; ++t) live[t] = survives(anchor, period * t, q);
    Cycle cycle{q, std::vector<int>(q, -1), std::vector<Word>(2 * q)};
    // Walk 64 positions at a time. Since q divides neither 64 nor the
    // period, each possible starting residue occurs exactly once. Duplicate
    // the mask cycle so a shifted q-word slice is always contiguous.
    int t = 0;
    for (int i = 0; i < q; ++i) {
        const auto residue = (period * t) % q;
        assert(cycle.start[residue] == -1);
        cycle.start[residue] = i;
        Word mask = 0;
        for (int bit = 0; bit < 64; ++bit) {
            mask |= Word(live[t]) << bit;
            if (++t == q) t = 0;
        }
        cycle.masks[i] = cycle.masks[i + q] = mask;
    }
    return cycle;
}

bool number(const char* arg, Word& result) {
    const auto end = arg + std::strlen(arg);
    const auto parsed = std::from_chars(arg, end, result);
    return parsed.ec == std::errc{} && parsed.ptr == end;
}

int main(int argc, char** argv) {
    Word limit, index, lower;
    if (argc != 4 || !number(argv[1], limit) || limit > 50'000'000'000ULL ||
        !number(argv[2], index) || index > 12 || !number(argv[3], lower) ||
        lower < 1 || lower > limit) {
        std::fprintf(stderr, "Usage: %s max_k_inclusive anchor_index_0_to_12 min_k_inclusive\n", argv[0]);
        return 2;
    }
    const Word anchor = 14933623 + stride * index;
    if (std::gcd(anchor, stride) != 1) return 0;
    std::vector<Cycle> cycles;
    bool composite[bound + 1]{};
    for (int q = 2; q <= bound; ++q) {
        if (composite[q]) continue;
        for (int n = q * q; n <= bound; n += q) composite[n] = true;
        if (stride % q && period % q) cycles.push_back(make_cycle(anchor, q));
    }

    // Every k has a unique representation first + period*t with
    // lower <= first < lower + period and t >= 0, including wrap residues.
    std::vector<Word> live(1 + (limit - lower) / (64 * period));
    for (Word first = lower; first <= std::min(limit, lower + period - 1); ++first) {
        if (!survives(anchor, first, 17) || !survives(anchor, first, 19) ||
            !survives(anchor, first, 23) || !survives(anchor, first, 37)) continue;
        const int words = 1 + (limit - first) / (64 * period);
        std::fill_n(live.begin(), words, ~Word(0));
        for (const auto& cycle : cycles) {
            const int q = cycle.prime;
            const Word* masks = cycle.masks.data() + cycle.start[first % q];
            for (int pos = 0; pos < words; pos += q) {
                const int count = std::min(q, words - pos);
                for (int i = 0; i < count; ++i) live[pos + i] &= masks[i];
            }
        }
        for (int i = 0; i < words; ++i) {
            for (Word bits = live[i]; bits; bits &= bits - 1) {
                const Word k = first + period * (64 * i + __builtin_ctzll(bits));
                if (k <= limit && std::fwrite(&k, sizeof k, 1, stdout) != 1) return 1;
            }
        }
    }
    return std::fflush(stdout) == 0 ? 0 : 1;
}

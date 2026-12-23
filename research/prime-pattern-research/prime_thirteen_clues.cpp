// Exhaust choices of up to 17 positive comparisons on the original grid
// or enumerate up to 18 in a larger prefix with --reach.
// The Python driver has verified the singleton and two doubleton constraints
// used to split the search, and the offsets in the row-major kernel list.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for this census.
#endif

using Mask = std::uint64_t;
using Choices = __uint128_t;
constexpr int offsets[] = {0,5,9,14,21,26,32,37,44,48,53,57,63,66};
constexpr int all = (1 << 13) - 1;
constexpr int forced_rows = (1 << 1) | (1 << 12);
constexpr int max_limit = 18;

int weight(Mask m) { return __builtin_popcountll(m); }

struct Rival {
    Mask start, low, high;
};
static_assert(sizeof(Rival) == 24);

struct Level {
    std::vector<Mask> required;
    // A choice bit is indexed by the subset selected in this row, 0..127.
    Choices intersects[128]{};
    Choices permitted[max_limit+1]{};
    int shift, local_mask, minimum;

    void prepare(Mask row, bool already_used) {
        minimum = already_used ? 0 : 1;
        shift = row ? __builtin_ctzll(row) : 0;
        local_mask = int(row >> shift);
        assert(local_mask < 128 && !(local_mask & (local_mask+1)));
        std::fill_n(intersects, 128, 0);
        std::fill_n(permitted, max_limit+1, 0);
        for (int m = 0; m <= local_mask; ++m) {
            if (weight(m) < minimum) continue;
            Choices bit = Choices(1) << m;
            for (int extra = weight(m)-minimum; extra <= max_limit; ++extra)
                permitted[extra] |= bit;
            for (int other = 1; other <= local_mask; ++other)
                if (m & other) intersects[other] |= bit;
        }
    }

    Choices allowed(Mask selected, int extra) {
        Choices viable = permitted[extra];
        for (std::size_t i = 0; i < required.size(); ++i) {
            Mask rival = required[i];
            if (selected & rival) continue;
            viable &= intersects[(rival >> shift) & local_mask];
            if (!viable) {
                // Keep a recently decisive constraint near the front.
                std::swap(required[i], required[i % 8]);
                break;
            }
        }
        return viable;
    }
};

struct Search {
    std::array<Mask,13> rows{};
    std::array<std::vector<Mask>,all+1> buckets;
    std::array<int,all+1> contained{};
    std::array<Level,13> levels;
    int depth = 0;
    Mask visits = 0;
    Mask solutions = 0;
    bool use65;
    int limit;

    // Bit 8 is mandatory. Either use bit 65, or omit it and use 63 and 64.
    // After removing the fixed decisions each branch fits in one word.
    Search(const char* path, bool use65, int limit) : use65(use65), limit(limit) {
        int next = 0;
        for (int i = 0; i < 13; ++i) {
            for (int k = offsets[i]; k < offsets[i+1]; ++k) {
                if (k == 8 || k == 65 || (!use65 && k >= 63)) continue;
                rows[i] |= Mask(1) << next++;
            }
        }
        assert(next == (use65 ? 64 : 62));
        std::ifstream file(path, std::ios::binary);
        Rival r;
        int total = 0;
        while (file.read(reinterpret_cast<char*>(&r), sizeof(r))) {
            ++total;
            assert(r.low < (Mask(1) << 63) && r.high < 8);
            if ((r.low & 256) || (r.high & (use65 ? 4 : 3))) continue;
            Mask loss = (r.low & 255) | ((r.low >> 9) << 8);
            if (use65) loss |= (r.high & 3) << 62;
            int support = 0;
            for (int i = 0; i < 13; ++i)
                if (loss & rows[i]) support |= 1 << i;
            buckets[support].push_back(loss);
            ++contained[support];
        }
        assert(total >= 803911 && file.eof() && !file.gcount());
        for (int i = 0; i < 13; ++i)
            for (int s = 0; s <= all; ++s)
                if (s & (1 << i)) contained[s] += contained[s ^ (1 << i)];
        if (limit == 17) {
            assert(total == 803911);
            assert(contained[all] == (use65 ? 219606 : 174644));
        }
    }

    int next_row(int remaining) const {
        // Affects runtime only. Prefer rows that bring in many constraints.
        int best = -1;
        double score = -1;
        for (int i = 0; i < 13; ++i) {
            if (!(remaining & (1 << i))) continue;
            int count = contained[(all ^ remaining) | (1 << i)];
            int options = (forced_rows & (1 << i)) ? 1 : weight(rows[i]);
            double priority = (count + 1.0) / options;
            if (priority > score) {
                best = i;
                score = priority;
            }
        }
        return best;
    }

    void arrange(int active) {
        Mask enabled = 0;
        for (int i = 0; i < 13; ++i)
            if (active & (1 << i)) enabled |= rows[i];
        depth = 0;
        int remaining = active;
        while (remaining) {
            int i = next_row(remaining);
            auto& level = levels[depth++];
            level.prepare(rows[i], forced_rows & (1 << i));
            // A rival becomes due on the last active row where it fails.
            // Earlier and excluded rows can be any subset of 'decided'.
            int decided = all ^ remaining;
            std::array<std::vector<Mask>,65> by_size;
            for (int s = decided; ; s = (s-1) & decided) {
                for (Mask rival : buckets[s | (1 << i)])
                    by_size[weight(rival & enabled)].push_back(rival);
                if (!s) break;
            }
            level.required.clear();
            for (const auto& group : by_size)
                level.required.insert(level.required.end(), group.begin(), group.end());
            remaining ^= 1 << i;
        }
    }

    void visit(int pos, Mask selected, int extra) {
        ++visits;
        if (pos == depth) {
            ++solutions;
            if (limit == 18) {
                Mask low = (selected & 255) | 256 | (((selected >> 8) << 9) & ((Mask(1)<<63)-1));
                Mask high = use65 ? 4 | (selected >> 62) : 3;
                assert(weight(low) + weight(high) == 18);
                std::cout << "List " << low << " " << high << "\n";
            }
            return;
        }
        auto& level = levels[pos];
        Choices choices = level.allowed(selected, extra);
        while (choices) {
            int subset = Mask(choices) ? __builtin_ctzll(Mask(choices))
                                       : 64 + __builtin_ctzll(Mask(choices >> 64));
            choices &= choices-1;
            int cost = weight(subset) - level.minimum;
            visit(pos+1, selected | (Mask(subset) << level.shift), extra-cost);
        }
    }

    void solve() {
        int groups[14]{};
        for (int active = 0; active <= all; ++active) {
            if ((active & forced_rows) != forced_rows || contained[all ^ active]) continue;
            int extra = limit - weight(active) - int(!use65);
            if (extra < 0) continue;
            ++groups[weight(active)];
            arrange(active);
            visit(0, 0, extra);
        }
        std::cout << (use65 ? "With" : "Without") << " (13,6), supports by size";
        for (int i = 0; i <= 13; ++i)
            if (groups[i]) std::cout << " " << i << "=" << groups[i];
        std::cout << ", nodes " << visits << ", solutions " << solutions << std::endl;
        if (limit == 17) assert(solutions == 0);
    }
};

int main(int argc, char** argv) {
    assert(argc == 2 || (argc == 3 && std::string(argv[2]) == "--reach"));
    for (bool use65 : {true, false}) {
        Search search(argv[1], use65, argc == 2 ? 17 : 18);
        search.solve();
    }
}

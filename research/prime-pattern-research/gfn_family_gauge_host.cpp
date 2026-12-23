// Replay the complete middle of B and its one-root variant on a single CPU thread.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>
#include <type_traits>
#include "gfn_gauge_b.cuh"
#include "gfn_gauge_new.cuh"

#ifdef NDEBUG
#error Build with assertions enabled.
#endif

namespace {
namespace b = gauge_b::detail;
namespace g = gauge_new::detail;
using oriented::Root;
using oriented::S;
using Image = std::array<S, 4096>;
using Registers = std::array<std::array<S, 16>, 256>;

struct Counts {
    int fields = 0, swaps = 0, blocks = 0, cases = 0;
    int aliases = 0, stale = 0, damaged = 0;
};

// Simulate the barrier by completing all stores before the first load.
template<bool New, int From, int To>
void exchange(Registers& x, bool rotated = false) {
    using Tile = std::conditional_t<New, g::TileWord, b::TileWord>;
    Tile scratch[1088];
    for (int lane = 0; lane < 256; ++lane) {
        int mask = 0;
        if constexpr (To == 256)
            mask = New ? g::inverse_mask(lane / 16) : b::inverse_mask(lane / 16);
        if constexpr (New) g::store_middle<From>(x[lane].data(), scratch, lane, mask);
        else b::store_middle<From>(x[lane].data(), scratch, lane, mask);
    }
    for (int lane = 0; lane < 256; ++lane) {
        int mask = 0;
        if constexpr (From == 256)
            mask = New ? g::forward_mask(lane / 16) : b::forward_mask(lane / 16);
        if constexpr (To == 1 && !New) mask = (lane & 2) * 4;
        if constexpr (New && To == 256)
            g::load_middle<256>(x[lane].data(), scratch, lane, 0, rotated);
        else if constexpr (New) g::load_middle<To>(x[lane].data(), scratch, lane, mask);
        else b::load_middle<To>(x[lane].data(), scratch, lane, mask);
    }
}

template<class Bank>
Image middle(const Image& input, S q, const Bank* bank, int row, bool rotated = true) {
    constexpr bool New = std::is_same_v<Bank, gauge_new::Bank>;
    Registers x;
    Image output;
    // Only one physical row is present, so compact the global stride to 256.
    const int read = New ? g::forward_mask(row) : b::forward_mask(row);
    const int write = New ? g::inverse_mask(row) : b::inverse_mask(row);
    for (int lane = 0; lane < 256; ++lane) {
        const int u = New ? g::outer_lane(lane) : b::outer_lane(lane);
        for (int i = 0; i < 16; ++i) x[lane][i] = input[u + 256 * (i ^ read)];
        if constexpr (New) g::run<false, 4, 512>(x[lane].data(), q, bank, row);
        else b::run<false, 4, 512>(x[lane].data(), q, bank, row);
    }
    exchange<New, 256, 16>(x);
    for (int lane = 0; lane < 256; ++lane) {
        const int sub = row * 16 + lane / 16;
        if constexpr (New) g::run<false, 4, 8192>(x[lane].data(), q, bank, sub);
        else b::run<false, 4, 8192>(x[lane].data(), q, bank, sub);
    }
    exchange<New, 16, 1>(x);
    for (int lane = 0; lane < 256; ++lane) {
        const int start = row * 256 + lane;
        auto* data = x[lane].data();
        if constexpr (New) {
            g::run<false, 1, 131072>(data, q, bank, start);
            g::terminal(data, q, bank, start);
        } else {
            b::run<false, 1, 131072>(data, q, bank, start);
            b::terminal(data, q, bank, start);
        }
    }
    exchange<New, 1, 16>(x);
    for (int lane = 0; lane < 256; ++lane) {
        const int sub = row * 16 + lane / 16;
        if constexpr (New) g::run<true, 4, 8192>(x[lane].data(), q, bank, sub, lane);
        else b::run<true, 4, 8192>(x[lane].data(), q, bank, sub);
    }
    exchange<New, 16, 256>(x, rotated);
    for (int lane = 0; lane < 256; ++lane) {
        if constexpr (New) g::run<true, 4, 512>(x[lane].data(), q, bank, row);
        else b::run<true, 4, 512>(x[lane].data(), q, bank, row);
        const int u = New ? g::outer_lane(lane) : b::outer_lane(lane);
        for (int i = 0; i < 16; ++i) output[u + 256 * (i ^ write)] = x[lane][i];
    }
    return output;
}

int changed_nodes(const gauge_b::Bank* original, const gauge_new::Bank* trial, int row) {
    int count = 0;
    for (int sub = (row - 512) * 16; sub < (row - 511) * 16; ++sub) {
        const auto prior = b::layer_roots<false, 8192, 1>(original, 8192 + sub);
        const auto twin = trial->gauge[2 * 8192 + sub];
        for (int side = 0; side < 2; ++side) {
            const Root before = prior.group[side], after = side ? twin.b : twin.a;
            const int sign = before.value == after.value ? 1 : -1;
            assert(after.value == sign * std::int64_t(before.value));
            assert(after.quotient == sign * std::int64_t(before.quotient));
            count += sign == -1;
        }
    }
    return count;
}

int differences(const Image& expected, const Image& actual, S q, int row, Counts* good) {
    int bad = 0;
    for (int i = 0; i < 4096; ++i) {
        if (expected[i] == actual[i]) continue;
        if ((std::int64_t(expected[i]) - actual[i]) % q == 0) {
            if (good) ++good->aliases;
        } else {
            if (good) {
                std::fprintf(stderr, "q=%d row=%d outer=%d word=%d B=%d new=%d\n",
                             q, row, i % 256, i / 256, expected[i], actual[i]);
                std::abort();
            }
            ++bad;
        }
    }
    return bad;
}

void check(const Image& input, S q, int row, const gauge_b::Bank* original,
           gauge_new::Bank* trial, Counts& counts, bool controls = false) {
    const auto expected = middle(input, q, original, row);
    differences(expected, middle(input, q, trial, row), q, row, &counts);
    ++counts.cases;
    if (!controls) return;

    const int stale = differences(expected, middle(input, q, trial, row, false), q, row, nullptr);
    // Flip the sign of a multiplier by negating both limbs of its encoding.
    auto& root = trial->gauge[8 * 8192 + (row - 512) * 16].a;
    const auto saved = root;
    assert(root.value != INT32_MIN && root.quotient != INT32_MIN);
    root = {-root.value, -root.quotient};
    const auto wrong = middle(input, q, trial, row);
    root = saved;
    const int damaged = differences(expected, wrong, q, row, nullptr);
    assert(stale > 0 && damaged > 0);
    counts.stale += stale;
    counts.damaged += damaged;
}
} // namespace

int main(int argc, char** argv) {
    const bool full = argc == 2 && !std::strcmp(argv[1], "--all");
    if (argc != 1 && !full) return 2;
    auto original = std::make_unique<gauge_b::Bank>();
    auto trial = std::make_unique<gauge_new::Bank>();
    std::mt19937 rng(20261223);
    Counts counts;
    for (S q = 1'103'626'241; q >= 810'024'961; q -= 1 << 19) {
        int d = 3;
        while (d * d <= q && q % d) d += 2;
        if (d * d <= q) continue;
        b::make_roots(original.get(), q);
        g::make_roots(trial.get(), q);
        std::array<bool, 512> seen{};
        for (int block = 0; block < 512; ++block) {
            const int physical = b::physical_row(block), row = b::row_start(physical);
            assert(physical == g::physical_row(block) && row == g::row_start(physical));
            assert(row >= 512 && row < 1024 && !seen[row - 512]);
            seen[row - 512] = true;
            const int swaps = changed_nodes(original.get(), trial.get(), row);
            if (!full && !swaps && block % 73 != 0) continue;
            counts.swaps += swaps;
            ++counts.blocks;
            Image input;
            for (S& v : input) v = S(std::int64_t(rng() % (2u * q + 1)) - q);
            check(input, q, row, original.get(), trial.get(), counts, block == 0);
            if (block == 0) {
                const S edge[] = {-q, -q + 1, -q / 2, -1, 0, 1, q / 2, q - 1, q};
                for (S& v : input) v = edge[rng() % 9];
                check(input, q, row, original.get(), trial.get(), counts);
                input.fill(0);
                input[0] = 1;
                input[4095] = -1;
                check(input, q, row, original.get(), trial.get(), counts);
            }
        }
        ++counts.fields;
    }
    assert(counts.fields == 64 && counts.swaps == 98);
    std::printf("Fields %d, d14 exchanges %d, blocks %d, cases %d, words %d, aliases %d\n",
                counts.fields, counts.swaps, counts.blocks, counts.cases, 4096 * counts.cases,
                counts.aliases);
    std::printf("Incorrect residues with stale transpose %d, damaged multiplier %d\n",
                counts.stale, counts.damaged);
}

// Read little-endian counts, uint64 draws, then (uint32 p, uint32 r) exclusions.
// Write one accepted byte per draw, preserving its original order.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <numeric>
#include <string_view>
#include <vector>

struct Rule {
    uint32_t p;
    uint32_t r;
};

static_assert(std::endian::native == std::endian::little && sizeof(Rule) == 8);

static uint64_t inverse_odd(uint64_t p) {
    // An odd p is its own inverse modulo eight. Each step doubles precision.
    uint64_t x = p;
    for (int bits = 3; bits < 64; bits *= 2) {
        x *= 2 - p*x;
    }
    return x;
}

class Screen {
    std::vector<uint64_t> values;
    std::vector<uint32_t> original;
    std::vector<uint8_t> accepted;
    size_t remaining;
    uint64_t tests = 0;

    template<typename Predicate>
    void exclude(Predicate hit) {
        tests += remaining;
        size_t i = 0;
        while (i < remaining) {
            if (!hit(values[i])) {
                ++i;
                continue;
            }
            accepted[original[i]] = 0;
            --remaining;
            values[i] = values[remaining];
            original[i] = original[remaining];
        }
    }

public:
    explicit Screen(uint32_t count)
        : values(count), original(count), accepted(count, 1), remaining(count) {
        std::iota(original.begin(), original.end(), 0);
    }

    bool read_draws() {
        return std::fread(values.data(), sizeof(uint64_t), remaining, stdin) == remaining;
    }

    void apply(Rule rule) {
        const uint64_t r = rule.r;
        if (rule.p == 2) {
            exclude([=](uint64_t t) { return (t & 1) == r; });
            return;
        }
        const uint64_t inverse = inverse_odd(rule.p);
        const uint64_t last = (UINT64_MAX-r) / rule.p;
        // t = r + p*k for some 0 <= k <= last iff the unique solution
        // k modulo 2^64 lies in that interval. All wraparound is unsigned.
        exclude([=](uint64_t t) { return (t-r)*inverse <= last; });
    }

    void report(double elapsed) const {
        std::fprintf(stderr, "%llu tests, %zu accepted, %.6f CPU seconds\n",
                     static_cast<unsigned long long>(tests), remaining, elapsed);
    }

    bool write_mask() const {
        return std::fwrite(accepted.data(), 1, accepted.size(), stdout) == accepted.size();
    }
};

int main(int argc, char** argv) {
    const bool benchmark = argc == 2 && std::string_view(argv[1]) == "--benchmark";
    if (argc != 1 && !benchmark) {
        return 1;
    }
    uint32_t counts[2];
    if (std::fread(counts, sizeof(uint32_t), 2, stdin) != 2) {
        return 2;
    }
    Screen screen(counts[0]);
    if (!screen.read_draws()) {
        return 2;
    }
    const auto start = std::clock();
    std::array<Rule, 4096> block;
    uint32_t previous = 1;
    size_t left = counts[1];
    while (left) {
        const size_t size = std::min(left, block.size());
        if (std::fread(block.data(), sizeof(Rule), size, stdin) != size) {
            return 2;
        }
        for (size_t i = 0; i < size; ++i) {
            const Rule rule = block[i];
            if (rule.p <= previous || (rule.p != 2 && !(rule.p & 1)) || rule.r >= rule.p) {
                return 3;
            }
            screen.apply(rule);
            previous = rule.p;
        }
        left -= size;
    }
    if (benchmark) {
        screen.report(double(std::clock()-start)/CLOCKS_PER_SEC);
    }
    return screen.write_mask() ? 0 : 4;
}

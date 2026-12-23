// Mark a complete affine strip. The wire format matches grid_reciprocal_star_sieve.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string_view>
#include <vector>

struct Rule {
    uint32_t p;
    uint32_t root;
};

static_assert(std::endian::native == std::endian::little && sizeof(Rule) == 8);

constexpr uint32_t length = 1U << 28;
constexpr uint32_t half = length / 2;
constexpr uint32_t block = 1U << 19;
constexpr uint32_t cutoff = 1U << 14;

int main(int argc, char** argv) {
    const bool benchmark = argc == 2 && std::string_view(argv[1]) == "--benchmark";
    if (argc != 1 && !benchmark) return 1;
    uint32_t counts[2];
    if (std::fread(counts, sizeof(uint32_t), 2, stdin) != 2 || !counts[1]) return 2;
    std::vector<uint64_t> draws(counts[0]);
    if (std::fread(draws.data(), sizeof(uint64_t), draws.size(), stdin) != draws.size()) return 2;
    for (auto t : draws) {
        if (t >= length) return 3;
    }
    const auto started = std::clock();
    Rule first;
    if (std::fread(&first, sizeof(Rule), 1, stdin) != 1 || first.p != 2 || first.root > 1)
        return 3;
    // For odd p, the surviving parity contains one of root and root + p.
    // Store t = parity + 2k at bit k, and cross off every p-th bit.
    const uint32_t parity = 1 - first.root;
    std::vector<uint64_t> live(half/64, UINT64_MAX);
    std::vector<Rule> small;
    uint64_t marks = 0;
    auto strike = [&](uint32_t start, uint32_t p, uint32_t end) {
        for (uint32_t k = start; k < end; k += p) {
            live[k/64] &= ~(uint64_t{1} << (k%64));
            ++marks;
        }
    };
    Rule buffer[4096];
    uint32_t previous = 2;
    size_t left = counts[1]-1;
    while (left) {
        const size_t count = std::min(left, std::size(buffer));
        if (std::fread(buffer, sizeof(Rule), count, stdin) != count) return 2;
        for (size_t i = 0; i < count; ++i) {
            auto [p, root] = buffer[i];
            if (p <= previous || p >= length || !(p & 1) || root >= p) return 3;
            previous = p;
            if ((root & 1) != parity) root += p;
            root /= 2;
            if (p < cutoff) small.push_back({p, root});
            else strike(root, p, half);
        }
        left -= count;
    }
    // Keep the working set for the most frequent strikes in a single cache block.
    for (uint32_t start = 0; start < half; start += block) {
        for (auto [p, root] : small) {
            const uint32_t offset = (root + p - start%p)%p;
            strike(start + offset, p, start + block);
        }
    }
    std::vector<uint8_t> accepted(draws.size());
    for (size_t i = 0; i < draws.size(); ++i) {
        const uint32_t t = draws[i];
        accepted[i] = (t & 1) == parity && ((live[t/128] >> ((t/2)%64)) & 1);
    }
    if (benchmark) {
        uint64_t kept = 0;
        for (auto word : live) kept += std::popcount(word);
        std::fprintf(stderr, "%llu strikes, %llu positions retained, %.6f CPU seconds\n",
                     static_cast<unsigned long long>(marks), static_cast<unsigned long long>(kept),
                     double(std::clock()-started)/CLOCKS_PER_SEC);
    }
    return std::fwrite(accepted.data(), 1, accepted.size(), stdout) == accepted.size() ? 0 : 4;
}

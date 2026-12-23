// Certified lower bounds for convolutions of a packed binary support.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

using Weight = std::uint16_t;
constexpr unsigned scale = 65535;
constexpr unsigned bits = 26;
constexpr unsigned size = 1u << bits;

template<unsigned Flip, unsigned Denominator>
void bound(const std::vector<unsigned char>& mask, std::vector<Weight>& heat) {
    static_assert(Flip > 0 && 2*Flip <= Denominator);
    static_assert(Denominator <= 65535);  // Products and sums fit unsigned 32 bits.
    constexpr unsigned keep = Denominator - Flip;
    for (unsigned i = 0; i < size; ++i) {
        heat[i] = ((mask[i / 8] >> (i % 8)) & 1) * scale;
    }
    for (unsigned step = 1; step < size; step *= 2) {
        for (unsigned first = 0; first < size; first += 2*step) {
            for (unsigned i = first; i < first + step; ++i) {
                const unsigned a = heat[i], b = heat[i+step];
                heat[i] = (keep*a + Flip*b) / Denominator;
                heat[i+step] = (Flip*a + keep*b) / Denominator;
            }
        }
    }
    const auto minimum = std::min_element(heat.begin(), heat.end());
    std::printf("%u %u %u %td\n", Flip, Denominator,
                static_cast<unsigned>(*minimum), minimum - heat.begin());
    std::fflush(stdout);
}

// Joint histogram of rounded heat and the maximum count of distance-one deletions.
void profile(const std::vector<unsigned char>& mask, const std::vector<Weight>& heat) {
    const auto eligible = [&](unsigned i) {
        return (mask[i / 8] >> (i % 8)) & 1;
    };
    constexpr unsigned max_misses = 12;
    std::vector<std::array<unsigned, max_misses+1>> counts(scale + 1);
    for (unsigned i = 0; i < size; ++i) {
        if (!eligible(i)) continue;
        unsigned neighbors = 0;
        for (unsigned bit = 0; bit < bits; ++bit) neighbors += eligible(i ^ (1u << bit));
        ++counts[heat[i]][std::min(max_misses, neighbors)];
    }
    for (unsigned i = 0; i <= scale; ++i) {
        for (unsigned j = 0; j <= max_misses; ++j) {
            if (counts[i][j]) std::printf("%u %u %u\n", i, j, counts[i][j]);
        }
    }
}

int main(int argc, char** argv) {
    std::vector<unsigned char> mask(size / 8);
    if (std::fread(mask.data(), 1, mask.size(), stdin) != mask.size()) return 1;
    if (std::fgetc(stdin) != EOF) return 1;
    std::vector<Weight> heat(size);
    if (argc == 2 && std::strcmp(argv[1], "--profile") == 0) {
        bound<3, 20>(mask, heat);
        profile(mask, heat);
        bound<4, 25>(mask, heat);
        profile(mask, heat);
        bound<33, 200>(mask, heat);
        profile(mask, heat);
        bound<1, 5>(mask, heat);
        profile(mask, heat);
        return 0;
    }
    bound<1, 4>(mask, heat);
    bound<2, 9>(mask, heat);
    bound<1, 5>(mask, heat);
    return 0;
}

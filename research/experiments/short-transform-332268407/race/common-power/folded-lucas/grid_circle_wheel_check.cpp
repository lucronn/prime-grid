// Replay each wheel record one position at a time, independently of floor sums.
#include <array>
#include <cstdint>
#include <iostream>

using Wide = __uint128_t;
constexpr Wide scale = Wide{1} << 96;
constexpr unsigned width = 32'767;

constexpr Wide decimal(const char* digits) {
    Wide value = 0;
    while (*digits) value = 10 * value + static_cast<unsigned>(*digits++ - '0');
    return value;
}

constexpr Wide a = decimal("27316578716724837514014821603");
constexpr Wide b = decimal("40554129064354329600526300431");
static_assert(a < scale && b < scale);

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    while (std::cin >> std::ws && !std::cin.eof()) {
        std::uint32_t d;
        std::uint64_t base, step, wrap;
        std::array<std::uint64_t, 255> shifts;
        if (!(std::cin >> d >> base >> step >> wrap) || d < 2 ||
            base >= d || step >= d || wrap >= d) return 1;
        for (auto& shift : shifts) {
            if (!(std::cin >> shift) || shift >= d) return 1;
        }

        // At position i, low = (a + i*b) mod 2^96. Its carry increments k_i.
        const std::uint64_t delta[] = {step, (step + d - wrap) % d};
        Wide low = a;
        auto residue = base;
        unsigned i = 0;
        for (auto shift : shifts) {
            const auto target = shift == 0 ? 0 : d - shift;
            for (unsigned j = 0; j < width; ++j, ++i) {
                if (residue == target) std::cout << d << ' ' << i << '\n';
                low += b;
                residue += delta[low >= scale];
                if (residue >= d) residue -= d;
                low &= scale - 1;
            }
        }
    }
    return std::cin.eof() ? 0 : 1;
}

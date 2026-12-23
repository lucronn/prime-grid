// Maximum number of eligible labels in a residue class, for each small row product.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

int main(int argc, char** argv) {
    std::vector<std::uint32_t> moduli{1};
    for (int i = 1; i < argc; ++i) {
        auto q = std::stoul(argv[i]);
        auto size = moduli.size();
        for (std::size_t j = 0; j < size; ++j) {
            if (q * moduli[j] <= 65536)
                moduli.push_back(q * moduli[j]);
        }
    }
    std::vector<std::uint8_t> mask(1 << 23);
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size()))
        return 1;
    std::vector<std::uint32_t> labels;
    for (std::uint32_t i = 0; i < mask.size(); ++i) {
        unsigned bits = mask[i];
        while (bits) {
            labels.push_back(8*i + __builtin_ctz(bits));
            bits &= bits-1;
        }
    }
    // Group smaller moduli under a larger multiple to reuse each histogram.
    std::sort(moduli.begin(), moduli.end(), std::greater<>());
    std::vector<std::uint32_t> bins;
    while (!moduli.empty()) {
        const auto d = moduli.front();
        bins.assign(d, 0);
        for (auto label : labels)
            ++bins[label % d];
        for (auto& q : moduli) {
            if (d % q) continue;
            std::uint32_t largest = 0;
            for (std::uint32_t r = 0; r < q; ++r) {
                std::uint32_t sum = 0;
                for (auto k = r; k < d; k += q)
                    sum += bins[k];
                largest = std::max(largest, sum);
            }
            std::cout << q << ' ' << largest << '\n';
            q = 0;
        }
        moduli.erase(std::remove(moduli.begin(), moduli.end(), 0), moduli.end());
    }
}

// Direct progression sieve for (2^53 D)^(2^22) + 1. Output the first
// rejecting progression index for each eligible D, or zero for survivors.
#include "../eff-prime-search/quartet_pairs.h"

#include <iostream>
#include <vector>

using quartet_pairs::ScaledProduct;
using quartet_pairs::Wide;
using quartet_pairs::Word;
using quartet_pairs::require;

int main() {
    unsigned low, high, bits;
    size_t count;
    require(bool(std::cin >> low >> high >> bits >> count), "missing range");
    require(75'000'000 <= low && low <= high && high <= 91'000'000, "radix");
    require(bits >= 32 && bits <= 40 && count > 0, "screen depth");

    std::vector<unsigned> bases;
    if (bits == 32) {
        for (unsigned d = low; d <= high; d += 2) {
            if (d % 3 != 0) bases.push_back(d);
        }
    } else {
        bases.resize(count);
        for (auto& d : bases) {
            require(bool(std::cin >> d) && d >= low && d <= high && d%2 && d%3, "sample");
        }
    }
    require(bases.size() == count, "inventory size");
    std::vector<uint32_t> rejected(count);
    Word q, previous = 0;
    while (std::cin >> q) {
        require(q > previous && q < (Word(1) << bits) && q > 1 && ((q-1) % (1 << 23)) == 0,
                "prime order");
        previous = q;
        const ScaledProduct multiply(q);
        const Word one = (Wide(1) << 64) % q;
        // One Montgomery multiply converts D into D*2^53 in Montgomery form.
        const Word seed = ((Wide(1) << 117) % q) * one % q;
        for (size_t i = 0; i < count; ++i) {
            if (rejected[i]) continue;
            Word x = multiply(bases[i], seed);
            for (int j = 0; j < 22; ++j) x = multiply(x, x);
            if (x == q-one) rejected[i] = (q-1) >> 23;
        }
    }
    require(std::cin.eof() && previous > (Word(1) << (bits-1)), "prime input ended early");
    std::cout.write(reinterpret_cast<const char*>(rejected.data()), rejected.size()*sizeof(uint32_t));
    require(bool(std::cout), "incomplete record");
}

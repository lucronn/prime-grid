// Complete rectangular joins for progression primes through 44 bits.
#include "../eff-prime-search/quartet_pairs.h"

#include <array>
#include <iostream>
#include <string_view>
#include <vector>

using quartet_pairs::Word;
using quartet_pairs::Wide;
using quartet_pairs::ScaledProduct;
using quartet_pairs::bucket;
using quartet_pairs::require;

template<size_t rows, size_t cols>
void scan(const std::array<Word, rows>& x, const std::array<Word, cols>& y, Word q, Word scale) {
    const Word k = q >> 24;
    require(q == 1 + (k << 24), "progression");
    const ScaledProduct multiply(q);
    const Word one = (Wide(1) << 64) % q;
    auto power = [&](Word value) {
        // A scaled right key times the Montgomery unit can need 66 bits.
        Word z = Wide(value) * one % q;
        for (int i = 0; i < 23; ++i) z = multiply(z, z);
        return z;
    };

    std::array<Word, cols> powers, prefix, keys;
    Word all = one;
    for (size_t j = 0; j < cols; ++j) {
        prefix[j] = all;
        powers[j] = power(scale * y[j]);
        all = multiply(all, powers[j]);
    }
    // Every factor is a 2^23-th power at a prime position.
    Word inverse = one;
    Word base = all;
    for (Word exponent = 2*k-1; exponent; exponent >>= 1) {
        if (exponent & 1) inverse = multiply(inverse, base);
        base = multiply(base, base);
    }
    require(multiply(inverse, all) == one, "root inverse");
    std::array<int, quartet_pairs::buckets> heads;
    std::array<int, cols> links;
    heads.fill(-1);
    for (int j = int(cols)-1; j >= 0; --j) {
        keys[j] = q - multiply(inverse, prefix[j]);
        inverse = multiply(inverse, powers[j]);
        const int h = bucket(keys[j]);
        links[j] = heads[h];
        heads[h] = j;
    }
    require(inverse == one, "batch descent");
    std::vector<uint32_t> hits;
    for (size_t i = 0; i < rows; ++i) {
        const Word key = power(x[i]);
        for (int j = heads[bucket(key)]; j >= 0; j = links[j]) {
            if (keys[j] != key) continue;
            // Independent division-based verification on the whole base.
            Word z = (scale * x[i] * y[j]) % q;
            for (int step = 0; step < 23; ++step) z = Wide(z)*z % q;
            require(z == q-1, "direct check failed");
            hits.push_back(i*cols+j);
        }
    }
    const uint32_t count = hits.size();
    std::cout.write(reinterpret_cast<const char*>(&count), sizeof(count));
    if (count) std::cout.write(reinterpret_cast<const char*>(hits.data()), count*sizeof(uint32_t));
}

template<size_t rows, size_t cols>
void census(Word scale, Word left_limit, Word right_limit, Word previous, int expected,
            Word upper = Word(1) << 40) {
    std::array<Word, rows> x;
    std::array<Word, cols> y;
    for (Word& value : x) require(bool(std::cin >> value) && value < left_limit, "left");
    for (Word& value : y) require(bool(std::cin >> value) && value < right_limit, "right");
    Word q;
    int count = 0;
    while (std::cin >> q) {
        require(previous < q && q < upper, "bounds");
        scan(x, y, q, scale);
        previous = q;
        ++count;
    }
    require(count == expected && std::cin.eof() && std::cout, "incomplete census");
}

int main(int argc, char** argv) {
    if (argc == 1) {
        census<3700, 2926>(256, 68300, 54009, Word(1) << 32, 4858);
    } else if (argc == 2 && std::string_view(argv[1]) == "--shift-four") {
        census<2400, 2400>(16, 247390, 228726, Word(1) << 24, 4882);
    } else if (argc == 2 && std::string_view(argv[1]) == "--shift-four-transfer") {
        census<2400, 2400>(16, 247390, 228726, Word(1) << 40, 13820, Word(1) << 42);
    } else if (argc == 2 && std::string_view(argv[1]) == "--shift-four-holdout") {
        census<2400, 2400>(16, 247390, 228726, Word(1) << 42, 52869, Word(1) << 44);
    } else if (argc == 2 && std::string_view(argv[1]) == "--shift-seven") {
        census<3290, 3290>(128, 94002, 80013, Word(1) << 24, 4882);
    } else {
        require(argc == 2 && std::string_view(argv[1]) == "--disjoint", "unknown census");
        census<2399, 2399>(2, 659274, 686496, Word(1) << 24, 4882);
    }
}

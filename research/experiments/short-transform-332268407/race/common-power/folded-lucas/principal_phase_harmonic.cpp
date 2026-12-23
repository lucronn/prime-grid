// Direct sum of i^(-3) for 1 <= i <= (p-1)/2 using one inverse per block.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <ctime>

using Word = std::uint64_t;

template<Word p>
Word harmonic() {
    constexpr Word block = 4096;
    constexpr Word last = (p-1)/2;
    Word prefix[block+1] = {1};
    Word total = 0;
    for (Word left = 1; left <= last; left += block) {
        Word count = std::min(block, last-left+1);
        for (Word j = 0; j < count; ++j)
            prefix[j+1] = prefix[j]*(left+j) % p;

        Word inverse = 1;
        Word base = prefix[count];
        for (Word power = p-2; power; power >>= 1) {
            if (power & 1)
                inverse = inverse*base % p;
            base = base*base % p;
        }
        for (Word j = count; j > 0; --j) {
            Word reciprocal = inverse*prefix[j-1] % p;
            inverse = inverse*(left+j-1) % p;
            total += reciprocal*reciprocal % p * reciprocal % p;
        }
    }
    return total % p;
}

template<Word p>
void check() {
    static_assert(p < (Word(1) << 32), "Residue products must fit in a word");
    auto start = std::clock();
    auto result = harmonic<p>();
    double seconds = double(std::clock()-start)/CLOCKS_PER_SEC;
    std::printf("p=%u H=%u CPU=%.6fs\n", unsigned(p), unsigned(result), seconds);
}

int main() {
    check<127>();
    check<65537>();
    check<337223773>();
    check<332268407>();
}

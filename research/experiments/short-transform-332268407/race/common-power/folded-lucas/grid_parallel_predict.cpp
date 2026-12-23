// Emit sign and zero masks for the two probes on each shared grid diagonal.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Word = uint64_t;
constexpr Word side = 1024;
constexpr Word v0 = 402653185;

Word mulmod(Word x, Word y, Word modulus) {
    return __uint128_t(x) * y % modulus;
}

Word binary_power(Word exponent, Word modulus) {
    Word x = 2, value = 1;
    while (exponent) {
        if (exponent & 1)
            value = mulmod(value, x, modulus);
        exponent >>= 1;
        x = mulmod(x, x, modulus);
    }
    return value;
}

int jacobi(Word a, Word n) {
    assert((n & 1) && a < n);
    int sign = 1;
    while (a) {
        unsigned count = __builtin_ctzll(a);
        if ((count & 1) && ((n & 7) == 3 || (n & 7) == 5))
            sign = -sign;
        a >>= count;
        if ((a & n & 3) == 3)
            sign = -sign;
        Word remainder = n % a;
        n = a;
        a = remainder;
    }
    return n == 1 ? sign : 0;
}

struct Bits {
    uint32_t negative = 0, zero = 0;

    void record(int sign, int bit) {
        if (sign < 0)
            negative |= uint32_t(1) << bit;
        if (sign == 0)
            zero |= uint32_t(1) << bit;
    }
};

int main(int argc, char** argv) {
    assert(argc == 2);
    Word m = std::strtoul(argv[1], nullptr, 10);
    assert(m >= 44 && m % 2 == 0);
    std::vector<uint32_t> live(side*side);
    live.resize(std::fread(live.data(), sizeof(uint32_t), live.size(), stdin));
    assert(!std::ferror(stdin) && !live.empty());
    std::vector<Bits> output(live.size());
    int bit = 0;
    for (int swap = 0; swap < 2; ++swap) {
        for (Word a = 1 + swap; a <= 8; ++a) {
            Word base = swap ? a*a*v0 + 1 : a*a + v0;
            Word count = (a*a + 1)*(side - 1) + 1;
            std::vector<Word> modulus(count), step(count);
            for (Word k = 0; k < count; ++k) {
                Word d = base + 6*k;
                modulus[k] = d >> __builtin_ctzll(d);
                assert(modulus[k] > 0 && modulus[k] < (1ULL << 35));
                step[k] = binary_power(m/2, modulus[k]);
            }
            for (size_t i = 0; i < live.size(); ++i) {
                Word x = live[i]/side, y = live[i]%side;
                assert(x < side);
                Word index = swap ? a*a*y + x : a*a*x + y;
                Word u = swap ? v0 + 6*y : 1 + 6*x;
                Word d = modulus[index];
                Word shift = mulmod(step[index], a*u, d);
                output[i].record(jacobi((1 + shift) % d, d), bit);
                output[i].record(jacobi((d + 1 - shift) % d, d), bit + 1);
            }
            bit += 2;
        }
    }
    assert(bit == 30);
    static_assert(sizeof(Bits) == 2*sizeof(uint32_t));
    size_t written = std::fwrite(output.data(), sizeof(Bits), output.size(), stdout);
    return written != output.size();
}

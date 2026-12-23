// Low coefficients of R(z) R(z^3)^power as a binary polynomial.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Word = uint64_t;

static void add_shifted(std::vector<Word>& out, const std::vector<Word>& in,
                        unsigned shift, unsigned length) {
    Word* dst = out.data() + shift/64;
    const Word* src = in.data();
    unsigned b = shift%64;
    if (b == 0) {
        for (unsigned j = 0; j < length; ++j) dst[j] ^= src[j];
        return;
    }
    dst[0] ^= src[0] << b;
    for (unsigned j = 1; j < length; ++j) {
        dst[j] ^= (src[j] << b) | (src[j-1] >> (64-b));
    }
    dst[length] ^= src[length-1] >> (64-b);
}

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    unsigned bits = std::stoul(argv[1]);
    unsigned power = std::stoul(argv[2]);
    if (!bits || bits%64 || bits > (1u << 28) || power >= (1u << 24)) return 1;
    unsigned size = bits/64;
    std::vector<Word> value(size+1), next(size+1);
    value[0] = 1;
    // Process the largest shifts first. The initial word contains only 1.
    unsigned length = 1;
    for (int i = 23; i >= -1; --i) {
        if (i >= 0 && (power >> i & 1) == 0) continue;
        std::fill(next.begin(), next.end(), 0);
        for (uint64_t a = 1; ; ++a) {
            if (a%3 == 0) continue;
            uint64_t shift = i < 0 ? a*a/3 : (a*a-1) << i;
            if (shift >= bits) break;
            add_shifted(next, value, shift, std::min(length, size-unsigned(shift/64)));
        }
        length = size;
        value.swap(next);
    }
    std::cout.write(reinterpret_cast<const char*>(value.data()), size*sizeof(Word));
    return std::cout ? 0 : 1;
}

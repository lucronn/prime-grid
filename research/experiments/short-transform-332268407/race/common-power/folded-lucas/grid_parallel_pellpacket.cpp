// Decode the low word of T mod N_a from shifted windows of its base-A digits.
#include <algorithm>
#include <cstddef>
#include <cstdint>

using Word = std::uint64_t;
using Wide = unsigned __int128;

// h and coefficient have i+1 fractional words and one integer word.
// Compute a*(coefficient-h) modulo 2^64, dropping the lowest word.
template <int I>
static void horner(Word* h, const Word* packet, Word a) {
    constexpr int offset = 1 + (I - 1) * (I + 4) / 2;
    Wide carry = 0;
    Word borrow = 0;
    for (int k = 0; k < I + 2; ++k) {
        const Wide sub = Wide(h[k]) + borrow;
        const Word digit = packet[offset + k] - Word(sub);
        borrow = Wide(packet[offset + k]) < sub;
        const Wide next = Wide(digit) * a + carry;
        if (k > 0) h[k - 1] = Word(next);
        carry = next >> 64;
    }
    if constexpr (I > 1) horner<I - 1>(h, packet, a);
}

template <int D>
static Word evaluate(const Word* packet, const Word* labels, std::size_t count, Word* output) {
    Word closest = UINT64_MAX;
    for (std::size_t i = 0; i < count; ++i) {
        Word h[D + 2] = {};
        horner<D>(h, packet, labels[i]);
        closest = std::min(closest, std::min(h[0], ~h[0]));
        output[i] = packet[0] - h[1];
    }
    return closest;
}

extern "C" Word low_words(int degree, const Word* packet, const Word* labels,
                          std::size_t count, Word* output) {
    switch (degree) {
        case 1: return evaluate<1>(packet, labels, count, output);
        case 2: return evaluate<2>(packet, labels, count, output);
        case 5: return evaluate<5>(packet, labels, count, output);
        default: return 0;
    }
}

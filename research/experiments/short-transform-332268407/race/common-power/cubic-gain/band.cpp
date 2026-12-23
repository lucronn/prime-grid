#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

// Enumerate q = 1 + m*j in the next band, and evaluate X^2-X+1 for the
// original 94 values of w. Print every hit, even if a smaller factor exists.
using Word = std::uint64_t;
using Wide = __uint128_t;
constexpr Word low = Word{1} << 36;
constexpr Word high = Word{1} << 46;
constexpr Word m = 12U << 19;
constexpr Word start = (low-1)/m+1;
constexpr Word stop = (high-1)/m+1;

Word power(Word x, Word e, Word modulus) {
    Word y = 1;
    while (e) {
        if (e & 1) y = Wide(y)*x % modulus;
        x = Wide(x)*x % modulus;
        e >>= 1;
    }
    return y;
}

std::vector<char> sieve() {
    std::vector<char> eligible(stop-start, 1);
    std::vector<char> small((1U << 23)+1, 1);
    for (Word p = 2; p < small.size(); ++p) {
        if (!small[p]) continue;
        for (Word j = p*p; j < small.size(); j += p) small[j] = 0;
        if (p <= 3) continue;
        // q exceeds 2^36, so q cannot equal any crossing prime.
        Word inverse = power(m % p, p-2, p);
        Word offset = (2*p-inverse-start%p) % p;
        for (Word i = offset; i < eligible.size(); i += p) eligible[i] = 0;
    }
    return eligible;
}

struct Montgomery {
    Word q, inverse = 1, one, square;

    explicit Montgomery(Word prime) : q(prime) {
        for (int i = 0; i < 6; ++i) inverse *= 2-q*inverse;
        one = (Wide(1) << 64) % q;
        square = Wide(one)*one % q;
    }

    Word mul(Word a, Word b) const {
        // Subtract a multiple of q with identical low word. Inputs to
        // reduction are below q*2^64, so one subtraction gives [0,q).
        Wide product = Wide(a)*b;
        Word multiplier = Word(product)*inverse;
        Word value = Word(product >> 64)+q-Word((Wide(multiplier)*q) >> 64);
        return value >= q ? value-q : value;
    }
};

int main() {
    std::array<Word, 94> bases{};
    for (Word& w : bases) {
        if (!(std::cin >> w)) return 2;
    }
    auto eligible = sieve();
    Word count = 0;
    for (Word i = 0; i < eligible.size(); ++i) {
        if (!eligible[i]) continue;
        const Word q = (start+i)*m+1;
        ++count;
        Montgomery ring(q);
        const Word multiplier = ring.mul(power(3, 149U << 19, q), ring.square);
        std::array<Word, 94> values;
        for (unsigned j = 0; j < values.size(); ++j)
            values[j] = ring.mul(bases[j], ring.square);
        for (int bit = 0; bit < 20; ++bit)
            for (Word& value : values) value = ring.mul(value, value);
        for (unsigned j = 0; j < values.size(); ++j) {
            Word x = ring.mul(values[j], multiplier);
            Word sum = ring.mul(x, x) + ring.one;
            if (sum == x || sum == x+q)
                std::cout << bases[j] << ' ' << q << '\n';
        }
    }
    std::cout << 0 << ' ' << count << '\n';
}

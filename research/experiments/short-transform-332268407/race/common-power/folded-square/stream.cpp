// Exact parity of unitary divisor pairs. Parameters use at most 52 bits.
// Replay with stream.py, which independently checks every returned bit.
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

using Word = std::uint64_t;

// An odd number is its own inverse modulo 8. Each update doubles
// the number of known low bits, so three updates reach 24 and four 48.
static Word inverse(Word a) {
    Word x = a;
    for (int i=0; i<4; ++i)
        x *= 2-a*x;
    return x;
}

int main() {
    constexpr unsigned m = 26;
    constexpr Word scale = Word{1} << m;
    constexpr Word first = (Word{1} << 24)+1;
    constexpr Word count = Word{1} << 21;
    constexpr Word last = first+6*(count-1);
    constexpr Word upper = last*scale-1;
    static_assert(first%6==5 && last<scale && upper<(Word{1}<<52), "check block");
    std::vector<std::uint8_t> parity(count/8, 0xff);
    Word divisors = 0, pairs = 0, coprime = 0;
    for (Word a=5; a*a<upper; a+=2) {
        if (a%3==0) continue;
        ++divisors;
        const Word b0 = (-inverse(a)) & (scale-1);
        const Word k0 = (a*b0+1) >> m;
        Word start = k0;
        if (start < first)
            start += ((first-start+a-1)/a)*a;
        // Solve the remaining mod-6 condition in the progression.
        // a is a unit modulo 6 and its own inverse there.
        start += ((5+6-start%6)*(a%6)%6)*a;
        for (Word k=start; k<=last; k+=6*a) {
            const Word b = b0+((k-k0)/a)*scale;
            if (b<=a) continue;
            ++pairs;
            if (std::gcd(a,b)!=1) continue;
            ++coprime;
            const Word index = (k-first)/6;
            parity[index/8] ^= 1u << (index%8);
        }
    }
    std::fprintf(stderr,"%llu %llu %llu\n",static_cast<unsigned long long>(divisors),
                 static_cast<unsigned long long>(pairs),static_cast<unsigned long long>(coprime));
    return std::fwrite(parity.data(),1,parity.size(),stdout)==parity.size() ? 0 : 1;
}

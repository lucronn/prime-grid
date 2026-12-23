// Prime lines with 13 terms, positive step divisible by 49, last <= H.
// The exceptional start 13 is handled in prime_thirteen_exchanges_first.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

using Word = std::uint64_t;
using Number = long long;
constexpr int width = 30030;
using Columns = std::array<int,64>;

struct Strike {
    int prime, inverse;
};

std::vector<Strike> primes(Number high) {
    int limit = 1;
    while (Number(limit)*limit < high) ++limit;
    std::vector<bool> composite(limit+1);
    std::vector<Strike> result;
    for (int p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        if (p <= limit/p)
            for (int k = p*p; k <= limit; k += p) composite[k] = true;
        if (p <= 13) continue;
        Number inv = 1, factor = width;
        for (int n = p-2; n; n >>= 1) {
            if (n&1) inv = inv*factor % p;
            factor = factor*factor % p;
        }
        assert((width*inv) % p == 1);
        result.push_back({p,int(inv)});
    }
    return result;
}

void enumerate(Number high, const Columns &columns, const std::vector<Strike> &strikes) {
    const int size = int(high/width)+1;
    std::vector<Word> data(size,~Word(0));
    for (int c = 0; c < 64; ++c) {
        const Word keep = ~(Word(1)<<c);
        int start = columns[c];
        if (start == 1) data[0] &= keep;
        if (start+Number(size-1)*width > high) data.back() &= keep;
        for (const auto &[p,inv] : strikes) {
            int i = int((p-start%p)*Number(inv)%p);
            if (start+Number(i)*width == p) i += p;
            for (; i < size; i += p) data[i] &= keep;
        }
    }
    // Each bit refers to a different column, each word to a row.
    for (int s = 7; 12*s < size; s += 7) {
        for (int i = 0; i+12*s < size; ++i) {
            auto line = data.data()+i;
            Word bits = line[0] & line[s] & line[2*s] & line[3*s] & line[4*s] & line[5*s];
            if (!bits) continue;
            bits &= line[6*s] & line[7*s] & line[8*s] & line[9*s]
                  & line[10*s] & line[11*s] & line[12*s];
            while (bits) {
                int c = __builtin_ctzll(bits);
                std::printf("%lld %d\n",Number(i)*width+columns[c],s*width);
                bits &= bits-1;
            }
        }
    }
}

int main(int argc, char **argv) {
    assert(argc == 2);
    Number high = std::atoll(argv[1]);
    assert(high >= 536838145 && high <= (1LL<<33));
    const auto strikes = primes(high);
    Columns columns{};
    int count = 0;
    for (int c = 1; c < width; ++c) {
        if (std::gcd(c,width) != 1) continue;
        columns[count%64] = c;
        if (++count % 64 == 0) enumerate(high,columns,strikes);
    }
    assert(count == 5760);
}

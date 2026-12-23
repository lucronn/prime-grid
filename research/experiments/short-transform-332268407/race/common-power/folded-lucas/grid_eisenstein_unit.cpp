// Enumerate the odd b for which (3*b*b+1)/4 divides the chosen lcm.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr Word cutoff = 9'000'000;
constexpr Word limit = 1U << 28;

struct Roots {
    Word prime;
    Word step;
    Word first;
    Word second;
};

Wide initial_root(Word p) {
    // A nontrivial cube root w gives (2w+1)^2 = -3.
    for (Wide base=2; base<p; ++base) {
        Wide w = 1;
        Wide value = base;
        for (Word n=(p-1)/3; n; n >>= 1) {
            if (n & 1) w = w*value % p;
            value = value*value % p;
        }
        if (w != 1) return (2*w+1)*((2*p+1)/3) % p;
    }
    std::abort();
}

std::vector<Roots> progressions() {
    std::vector<bool> composite(cutoff+1);
    std::vector<Roots> rows;
    for (Word p=2; p<=cutoff; ++p) {
        if (composite[p]) continue;
        if (p <= cutoff/p) {
            for (Word j=p*p; j<=cutoff; j+=p) composite[j] = true;
        }
        if (p%3 != 1) continue;
        Wide b = initial_root(p);
        for (Word step=p; ; step*=p) {
            Wide norm = 3*b*b+1;
            assert(b < step && norm%step == 0);
            // b = 2i+1. Negating b sends i to -1-i.
            Word i = (b-1)*((step+1)/2) % step;
            rows.push_back({p, step, i, step-1-i});
            if (step > cutoff/p) break;
            // The inverse of -6b modulo p is b/2.
            Wide carry = ((norm/step) % p)*(b%p) % p;
            if (carry & 1) carry += p;
            b += (carry/2)*step;
        }
    }
    return rows;
}

int main() {
    std::ios::sync_with_stdio(false);
    auto rows = progressions();
    constexpr Word block = 1U << 19;
    std::vector<Wide> divisor(block);
    std::vector<Word> accepted;
    for (Word start=0; start<limit/2; start+=block) {
        std::fill(divisor.begin(), divisor.end(), 1);
        for (auto& row : rows) {
            auto apply = [&](Word& i) {
                for (; i<block; i+=row.step) divisor[i] *= row.prime;
                i -= block;
            };
            apply(row.first);
            apply(row.second);
        }
        accepted.clear();
        for (Word i=0; i<block; ++i) {
            Wide b = 2*(start+i)+1;
            if (divisor[i] == (3*b*b+1)/4) accepted.push_back(Word(b));
        }
        std::cout.write(reinterpret_cast<const char*>(accepted.data()), accepted.size()*sizeof(Word));
    }
    return std::cout ? 0 : 1;
}

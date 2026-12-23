// Reduced-size E^13 coefficient reader and independent segmented sieve.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;

// Polynomial basis in F_(2^52). The multiplier is the residue of x.
static inline Word advance(Word a) {
    return (a << 1) ^ ((a >> 51) ? 0x1421c215087085ULL : 0);
}

static Word root(Word n) {
    Word r = std::sqrt(double(n));
    while ((r+1)*(r+1) <= n) ++r;
    while (r*r > n) --r;
    return r;
}

// For positive odd y, b=(y^2-1)/2. For x coprime to 6, a=(x^2-1)/24.
// Return the sum of u^floor((a+b)/d) with a+b <= top and a+b = top mod d.
extern "C" Word prefix(Word top, Word d) {
    std::vector<Word> buckets(d);
    const Word target = top % d;
    Word y = 1, y_power = 1, y_exponent = 0;
    Word score = 0, previous = top/d;
    Word x = root(24*top+1);
    if (x % 2 == 0) --x;
    for (;;) {
        if (x % 3 != 0) {
            Word a = (x*x-1)/24;
            while ((y*y-1)/2 <= top-a) {
                Word b = (y*y-1)/2;
                while (y_exponent < b/d) {
                    y_power = advance(y_power);
                    ++y_exponent;
                }
                buckets[b%d] ^= y_power;
                y += 2;
            }
            while (previous > a/d) {
                score = advance(score);
                --previous;
            }
            Word residue = a % d;
            Word value = buckets[(target+d-residue)%d];
            score ^= residue > target ? advance(value) : value;
        }
        if (x == 1) break;
        x -= 2;
    }
    return score;
}

// Match at most two returned field elements against the fixed address list.
extern "C" void addresses(Word first, Word second, Index length, Index* locations) {
    Word tag = 1;
    locations[0] = locations[1] = length;
    for (Index i = 0; i < length; ++i) {
        if (tag == first) locations[0] = i;
        if (tag == second) locations[1] = i;
        tag = advance(tag);
    }
}

struct Strike {
    Index prime, offset;
};

// Find the position of the last multiple before scanning backwards.
static Index start_at(Word last, Word step, Index p) {
    Word inverse = 1, base = step % p;
    for (Index e = p-2; e; e >>= 1) {
        if (e & 1) inverse = inverse*base % p;
        base = base*base % p;
    }
    return (last % p)*inverse % p;
}

// Independent check. Each prime p^e contributes e+1 to the divisor count.
// On labels 13 mod 24 the tag is retained exactly when tau(n) = 2 mod 4.
extern "C" Word check_marks(Word first, Word step, Index length, Index* counts,
                            std::uint8_t* marks) {
    const Word last = first + step*(length-1);
    const Index limit = root(last);
    std::vector<bool> composite(limit+1, false);
    std::vector<Strike> strikes;
    for (Index p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        for (Word j = Word(p)*p; j <= limit; j += p) composite[j] = true;
        if (step % p) strikes.push_back({p, start_at(last, step, p)});
        else if (first % p == 0) strikes.push_back({p, 0});
    }
    constexpr Index capacity = 1 << 18;
    std::vector<Word> remaining(capacity);
    std::vector<std::uint8_t> divisors(capacity);
    Word value = 0;
    counts[0] = counts[1] = 0;
    for (Index base = 0; base < length; base += capacity) {
        Index size = std::min(capacity, length-base);
        for (Index j = 0; j < size; ++j) {
            remaining[j] = last-step*(base+j);
            divisors[j] = 1;
        }
        for (auto& strike : strikes) {
            Index p = strike.prime, hop = step % p ? p : 1;
            Index j = strike.offset;
            for (; j < size; j += hop) {
                Word n = remaining[j]/p;
                Index multiplicity = 1;
                while (n % p == 0) {
                    n /= p;
                    ++multiplicity;
                }
                remaining[j] = n;
                // Keep tau modulo four and a flag distinguishing tau=2 from 6,10,...
                Index count = divisors[j]*(multiplicity+1);
                divisors[j] = count < 4 ? count : 4+(count % 4);
            }
            strike.offset = j-size;
        }
        for (Index j = 0; j < size; ++j) {
            Index count = divisors[j]*(remaining[j] > 1 ? 2 : 1);
            value = advance(value);
            if (marks) marks[length-1-base-j] = count % 4 == 2;
            if (count % 4 == 2) {
                value ^= 1;
                ++counts[1];
            }
            if (count == 2) ++counts[0];
        }
    }
    return value;
}

extern "C" Word check(Word first, Word step, Index length, Index* counts) {
    return check_marks(first, step, length, counts, nullptr);
}

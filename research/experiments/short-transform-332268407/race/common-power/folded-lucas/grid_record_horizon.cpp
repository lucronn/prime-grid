// Check every possible prime factor in the visualizer's range, one segment at a time.
#include <algorithm>
#include <cstdint>
#include <vector>

using Word = uint64_t;

static Word power(Word a, Word exponent, Word q) {
    Word value = 1;
    while (exponent) {
        if (exponent & 1) value = value * a % q;
        a = a * a % q;
        exponent >>= 1;
    }
    return value;
}

static Word sqrt_two(Word q) {
    if (q % 8 == 7) return power(2, (q + 1)/4, q);
    // For q = 1 (mod 8), w of order eight gives (w - w^3)^2 = 2.
    Word odd = q - 1;
    while (odd % 2 == 0) odd /= 2;
    for (Word base = 2; base < q; ++base) {
        Word w = power(base, odd, q);
        Word square = w*w % q;
        while (square != 1 && square != q-1) {
            Word fourth = square*square % q;
            if (fourth == q-1) return (w+q-w*square%q) % q;
            w = square;
            square = fourth;
        }
    }
    return 0;
}

template<class Visit>
static int visit_primes(Word cutoff, Word top, Visit visit) {
    if (top >= (1ULL << 30) || cutoff < 1 || cutoff > top) return 1;
    std::vector<Word> small;
    for (Word n = 2; n*n <= top; ++n) {
        bool prime = true;
        for (Word d : small) {
            if (d*d > n) break;
            if (n%d == 0) {
                prime = false;
                break;
            }
        }
        if (prime) small.push_back(n);
    }
    constexpr Word block = 1 << 18;
    std::vector<uint8_t> composite(block);
    for (Word lo = cutoff+1; lo <= top; lo += block) {
        Word hi = std::min(lo+block, top+1);
        std::fill(composite.begin(), composite.end(), 0);
        for (Word d : small) {
            if (d*d >= hi) break;
            Word start = std::max(d*d, ((lo+d-1)/d)*d);
            for (Word v = start; v < hi; v += d) composite[v-lo] = 1;
        }
        for (Word q = lo; q < hi; ++q) {
            if (composite[q-lo]) continue;
            int result = visit(q);
            if (result) return result;
        }
    }
    return 0;
}

extern "C" int scan(uint8_t* flags, Word length, Word base, Word gap,
                    Word p, Word s, Word cutoff, Word top, Word* counts,
                    uint32_t* hits, Word capacity) {
    if (base%6 != 3 || s%2 != 1) return 1;
    return visit_primes(cutoff, top, [&](Word q) {
        ++counts[0];
        if (q%8 != 1 && q%8 != 7) return 0;
        ++counts[1];
        Word denom = power(2, (s+1)/2, q) * (power(2, p, q) + q-1) % q;
        if (denom == 0) return 0;  // N is -1 mod q when q divides 2^p-1.
        Word root = sqrt_two(q)*power(denom, q-2, q) % q;
        Word check = denom*root % q;
        if (check*check % q != 2) return 2;
        if (gap % q == root || gap % q == q-root) {
            ++counts[2];
            counts[4] = q;
        }
        for (Word r : {root, q-root}) {
            // Keep the unique member of r mod q with label 3 mod 6.
            Word label = r + q*((9-r%6)*(q%6)%6);
            Word step = 6*q;
            Word offset = (label+step-base%step) % step;
            if (offset%6 != 0) return 3;
            for (Word i = offset/6; i < length; i += q) {
                if (flags[i] == 2) {
                    Word j = counts[3]++;
                    if (j >= capacity) return 4;
                    hits[2*j] = base + 6*i;
                    hits[2*j+1] = q;
                }
                flags[i] = 0;
            }
        }
        return 0;
    });
}

// Index i corresponds to v = i - radius. The inverse powers allow us to
// solve (v + 2^-j)^2 = 2 a^2 (1 - 2^-p)^2 directly modulo each prime.
extern "C" int strip(uint8_t* flags, Word radius, Word a, Word p, Word j,
                     Word cutoff, Word top, Word* counts) {
    if (cutoff < 2 || p%2 != 1 || j < p || radius >= (1ULL << 31)) return 1;
    return visit_primes(cutoff, top, [&](Word q) {
        ++counts[0];
        bool split = q%8 == 1 || q%8 == 7;
        // For odd p, all prime factors of 2^p-1 are split.
        if (!split && a%q) return 0;
        Word inv_two = (q+1)/2;
        Word center = q-power(inv_two, j, q);
        Word offset = 0;
        if (split) {
            ++counts[1];
            Word scale = (a%q)*(q+1-power(inv_two, p, q)) % q;
            offset = scale*sqrt_two(q) % q;
            if (offset*offset % q != 2*scale*scale % q) return 2;
        }
        auto strike = [&](Word residue) {
            for (Word i = (radius+residue)%q; i <= 2*radius; i += q) flags[i] = 0;
        };
        strike(center+offset);
        if (offset) strike(center+q-offset);
        else ++counts[2];
        return 0;
    });
}

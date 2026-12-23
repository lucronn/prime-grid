// Exact quotient signatures for every possible large prime in a short lift.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>

using Word = std::uint64_t;
constexpr int bound = 16259998;
constexpr int digits = 64;
constexpr Word top = Word(1) << 63;

struct Entry {
    Word bits;
    int value;
};

static unsigned char composite[bound+1];
static unsigned char nonsquare[digits][402];
static int moduli[digits];
static Entry keys[1100000];
static Word minus_one, three;

int power(int x, int e, int p) {
    int z = 1;
    for (; e; e >>= 1) {
        if (e & 1) z = z*x % p;
        x = x*x % p;
    }
    return z;
}

void prepare() {
    for (int p = 2; p*p <= bound; ++p)
        if (!composite[p])
            for (int n = p*p; n <= bound; n += p)
                composite[n] = 1;

    int idx = 0;
    for (int p = 5; p <= 401 && idx < digits; ++p) {
        if (composite[p]) continue;
        moduli[idx] = p;
        auto tab = nonsquare[idx];
        std::fill(tab+1, tab+p, 1);
        for (int x = 1; 2*x < p; ++x)
            tab[x*x % p] = 0;
        for (int a = 1; a < p; ++a)
            assert(power(a, (p-1)/2, p) == (tab[a] ? p-1 : 1));
        minus_one = (minus_one << 1) | tab[p-1];
        three = (three << 1) | tab[3];
        ++idx;
    }
    assert(idx == digits && minus_one >> 62 == 1 && three >> 62 == 3);
}

Word raw(int n) {
    Word z = 0;
    for (int j = 0; j < digits; ++j)
        z = (z << 1) | nonsquare[j][n % moduli[j]];
    return z;
}

Word pivot(Word z) {
    if (z & top) z ^= three;
    if (z & (top >> 1)) z ^= minus_one;
    return z;
}

Word orient(int n) {
    switch (n % 8) {
        case 1: return 0;
        case 3: return three;
        case 5: return three ^ minus_one;
        default: assert(n % 8 == 7); return minus_one;
    }
}

void check_value(int n) {
    if (n == 1) return;
    assert(n > 4096 && n <= bound);
    for (int a = 2; a*a <= n; ++a) assert(n % a);
}

void certify(int count, bool use_eight) {
    std::sort(keys, keys+count, [](const Entry& a, const Entry& b) {
        return a.bits < b.bits;
    });
    int matched = -1, a = 0, b = 0;
    for (int j = 1; j < count; ++j) {
        Word diff = keys[j].bits ^ keys[j-1].bits;
        assert(diff);
        const int shared = __builtin_clzll(diff);
        if (shared > matched) {
            matched = shared;
            a = keys[j-1].value;
            b = keys[j].value;
        }
    }
    assert(matched >= 16 && matched < digits);
    check_value(a);
    check_value(b);
    int hits = 0;
    for (int sign : {-3, -1, 1, 3}) {
        if (use_eight && (std::int64_t(a)*b*sign-1) % 8) continue;
        int j = 0;
        for (; j < digits; ++j) {
            const int p = moduli[j];
            const int value = (a % p)*(b % p) % p * (sign+p) % p;
            if (power(value, (p-1)/2, p) != 1) break;
        }
        assert(j <= matched);
        if (j == matched) {
            ++hits;
            std::printf("eight=%d, first passing length %d, primes %d -> %d, alias %d %d sign %d\n",
                        use_eight, j+1, moduli[j-1], moduli[j], a, b, sign);
        }
    }
    assert(hits == 1);
}

int agree_with_one(int n) {
    const Word twist = orient(n);
    for (int j = 0; j < digits; ++j) {
        const bool flip = (twist & (top >> j)) != 0;
        if (nonsquare[j][n % moduli[j]] != flip) return j;
    }
    return digits;
}

void rectangle(int limit, int height, int predicted, int witness) {
    constexpr int block = 32768;
    unsigned char marked[block];
    int longest = -1, ties = 0, total = 0;
    for (int start = limit+1; start <= height; start += 2*block) {
        int end = std::min(height+1, start+2*block);
        std::fill(marked, marked+block, 0);
        for (int p = 3; p*p < end; p += 2) {
            if (composite[p]) continue;
            int first = std::max(p*p, ((start+p-1)/p)*p);
            if (first % 2 == 0) first += p;
            for (int n = first; n < end; n += 2*p)
                marked[(n-start)/2] = 1;
        }
        for (int n = start; n < end; n += 2) {
            if (marked[(n-start)/2]) continue;
            ++total;
            const int matched = agree_with_one(n);
            if (matched > longest) {
                longest = matched;
                ties = 0;
            }
            if (matched == longest) ++ties;
        }
    }
    assert(longest == predicted && witness > limit && witness <= height);
    for (int d = 2; d*d <= witness; ++d) assert(witness % d);
    assert(agree_with_one(witness) == longest);
    for (int twist : {-3, -1, 1, 3}) {
        if ((twist*witness-1) % 8) continue;
        for (int j = 0; j <= longest; ++j) {
            const int p = moduli[j];
            int a = (twist*witness % p+p) % p;
            assert(power(a, (p-1)/2, p) == (j == longest ? p-1 : 1));
        }
        std::printf("L=%d Y=%d primes=%d longest=%d ties=%d passing=%d witness=%d twist=%d\n",
                    limit, height, total, longest, ties, moduli[longest], witness, twist);
    }
}

int main() {
    prepare();
    int count = 0;
    keys[count++] = {pivot(raw(1)), 1};
    for (int n = 4097; n <= bound; n += 2) {
        if (composite[n]) continue;
        assert(count < 1100000);
        keys[count++] = {pivot(raw(n)), n};
    }
    std::printf("entries %d, largest test prime %d\n", count, moduli[digits-1]);
    certify(count, false);
    for (int j = 0; j < count; ++j) {
        const int n = keys[j].value;
        const Word corrections = orient(n);
        // Reconstruct both eliminated bits from the residues at 5 and 7.
        const Word omitted = (Word(nonsquare[0][n % 5]) << 63)
                           | (Word(nonsquare[1][n % 7]) << 62);
        keys[j].bits ^= omitted ^ pivot(omitted) ^ corrections;
    }
    certify(count, true);
    rectangle(4096, bound, 16, 8687197);
    rectangle(8192, 1 << 26, 19, 54291163);
}

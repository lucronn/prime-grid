// Compare a norm-coordinate sieve with prime-by-prime modular square roots.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {
using Word = uint64_t;
constexpr Word low = Word{1} << 24;
constexpr Word high = Word{1} << 25;
constexpr Word size = Word{1} << 26;
constexpr Word first = 3073;
constexpr Word height = 166096403;
constexpr Word exponent = 2 * height + 1;

Word power(Word base, Word n, Word p) {
    Word result = 1;
    for (; n; n >>= 1) {
        if (n & 1) result = result * base % p;
        base = base * base % p;
    }
    return result;
}

// Solve a*c = -1 mod b. Return b if the inverse does not exist.
Word negative_inverse(Word a, Word b) {
    Word r = b, next = a % b;
    int64_t t = 0, coefficient = 1;
    while (next) {
        const int64_t quotient = r / next;
        const Word remainder = r % next;
        const int64_t replacement = t - quotient * coefficient;
        r = next;
        next = remainder;
        t = coefficient;
        coefficient = replacement;
    }
    if (r != 1) return b;
    return (int64_t(b) - t) % int64_t(b);
}

Word inverse_shift(Word d) {
    Word result = 1;
    for (Word bit = Word{1} << 27; bit; bit >>= 1) {
        result = result * result % d;
        if (height & bit) result = (result + (result & 1) * d) >> 1;
    }
    return result;
}

Word start_index(Word s, Word d) {
    const Word raw = (s + d - first) % d;
    // d is its own inverse mod 6.
    const Word correction = (6 - (raw % 6) * (d % 6) % 6) % 6;
    return (raw + correction * d) / 6;
}

void verify_witness(Word i, Word d) {
    const Word s = first + 6 * i;
    const Word scale = 29 * power(2, exponent, d) % d;
    assert((scale * (s * s % d) + 1) % d == 0);
}

Word square_root(Word a, Word p) {
    if (power(a, (p - 1) / 2, p) != 1) return 0;
    Word odd = p - 1;
    unsigned order = 0;
    while (!(odd & 1)) {
        odd >>= 1;
        ++order;
    }
    Word root = power(a, (odd + 1) / 2, p);
    Word residue = power(a, odd, p);
    if (residue == 1) return root;
    Word z = 2;
    while (power(z, (p - 1) / 2, p) != p - 1) ++z;
    Word generator = power(z, odd, p);
    while (residue != 1) {
        unsigned j = 0;
        Word test = residue;
        while (test != 1) {
            test = test * test % p;
            ++j;
        }
        assert(j < order);
        const Word step = power(generator, Word{1} << (order - j - 1), p);
        root = root * step % p;
        generator = step * step % p;
        residue = residue * generator % p;
        order = j;
    }
    return root;
}
} // namespace

extern "C" void norm_sieve(unsigned char *live) {
    Word entries = 0, roots = 0, hits = 0, fresh = 0, used = 0;
    for (Word g : {1, 29}) {
        const Word h = 58 / g;
        for (Word x = 1; g * x * x < high; x += 2) {
            const Word b = g * x;
            for (Word y = 1; b * x + h * y * y < high; ++y) {
                const Word d = b * x + h * y * y;
                if (d <= low) continue;
                ++entries;
                if (d % 29 == 0 || d % 31 == 0 || d % 37 == 0 || d % 47 == 0) continue;
                const Word c = negative_inverse(h * y, b);
                if (c == b) continue;
                const Word r = (y + c * d) / b;
                assert(r < d && (1 + 58 * r * r) % d == 0);
                ++roots;
                const Word s = r * inverse_shift(d) % d;
                bool has_new = false;
                for (Word root : {s, d - s}) {
                    for (Word i = start_index(root, d); i < size; i += d) {
                        ++hits;
                        if (!live[i]) continue;
                        verify_witness(i, d);
                        if (fresh == 0) std::printf("First norm witness i=%llu d=%llu\n",
                            (unsigned long long)i, (unsigned long long)d);
                        has_new = true;
                        live[i] = 0;
                        ++fresh;
                    }
                }
                used += has_new;
            }
        }
    }
    std::printf("Norm entries, valid pairs, hits, fresh, contributing pairs: "
                "%llu %llu %llu %llu %llu\n", (unsigned long long)entries,
                (unsigned long long)roots, (unsigned long long)hits,
                (unsigned long long)fresh, (unsigned long long)used);
    std::fflush(stdout);
}

extern "C" void prime_sieve(unsigned char *live) {
    std::vector<bool> crossed(high / 2);
    for (Word p = 3; p * p < high; p += 2) {
        if (crossed[p / 2]) continue;
        for (Word j = p * p; j < high; j += 2 * p) crossed[j / 2] = true;
    }
    Word primes = 0, split = 0, hits = 0, fresh = 0, used = 0;
    for (Word p = low + 1; p < high; p += 2) {
        if (crossed[p / 2]) continue;
        ++primes;
        const Word a = 29 * power(2, exponent, p) % p;
        const Word root = square_root(p - power(a, p - 2, p), p);
        if (!root) continue;
        ++split;
        const Word inv6 = power(6, p - 2, p);
        bool has_new = false;
        for (Word s : {root, p - root}) {
            const Word start = (p + s - first) * inv6 % p;
            for (Word i = start; i < size; i += p) {
                ++hits;
                if (!live[i]) continue;
                const Word slope = (first + 6 * i) % p;
                assert((a * slope % p * slope + 1) % p == 0);
                has_new = true;
                live[i] = 0;
                ++fresh;
            }
        }
        used += has_new;
    }
    std::printf("Band primes, split, hits, fresh, contributing primes: "
                "%llu %llu %llu %llu %llu\n", (unsigned long long)primes,
                (unsigned long long)split, (unsigned long long)hits,
                (unsigned long long)fresh, (unsigned long long)used);
    std::fflush(stdout);
}

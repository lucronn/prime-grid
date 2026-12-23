// One binary progression per denominator for each of the four residue classes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>

using Word = std::uint32_t;
using Wide = std::uint64_t;

static Word floor_parity(Wide count, Wide slope, Wide offset, Wide modulus) {
    Word result = 0;
    for (;;) {
        // n(n-1)/2 has the parity of the second bit of n.
        if (count & 2) result ^= (slope / modulus) & 1;
        if (count & 1) result ^= (offset / modulus) & 1;
        slope %= modulus;
        offset %= modulus;
        const Wide end = slope * count + offset;
        if (end < modulus) return result;
        count = end / modulus;
        offset = end % modulus;
        std::swap(slope, modulus);
    }
}

extern "C" Word progression(Word first, Word stride, Word count) {
    Word answer = (count & 1) << 25;
    if (count <= 512) {
        for (Word i = 0; i < count; ++i) answer ^= first + stride * i;
    } else {
        for (Word weight = 1; weight < (1u << 25); weight <<= 1) {
            answer |= weight * floor_parity(count, stride, first, weight);
        }
    }
    return answer;
}

// Return 2^-q modulo an odd d. Every division by two is an exact shift.
static Word inverse_power(Word q, Word d) {
    Wide v = 1;
    for (Word bit = 1u << (31 - __builtin_clz(q)); bit; bit >>= 1) {
        v = v * v % d;
        if (q & bit) v = (v + d * (v & 1)) >> 1;
    }
    return v;
}

// Count the smaller divisor in every pair with smaller member <= limit.
// At full exponent d*d < N_0 for the whole requested strip.
extern "C" Wide contract(Word q, Word length, Word limit, Word* words) {
    assert(q && q % 4 == 0 && length && length <= (1u << 27));
    assert(limit && limit <= (1u << 27));
    std::array<Word, 30> correction{};
    for (Word r = 1; r < 30; ++r) {
        for (Word t = 1; t < 30; ++t) {
            if ((r * t + 1) % 30 == 0) correction[r] = t;
        }
    }
    Wide visits = 0;
    for (Word d = 1; d <= limit; d += 2) {
        const Word c = correction[d % 30];
        if (!c) continue;
        // j solves 1 + 2^q (1 + 30 j) = 0 mod d.
        const Wide inverse = inverse_power(q, d);
        const Wide step = (1 + Wide(c) * d) / 30;
        Wide j = ((d - 1 - inverse) * step) % d;
        const Wide floor = q >= 56 ? 0 : (Wide(d) * d - 1) >> q;
        const Wide low = (floor + 29) / 30;
        if (j < low) j += (low - j + d - 1) / d * d;
        if (j >= length) continue;
        visits += (length - 1 - j) / d + 1;
        for (Word offset = 0; offset < 4 && j < length; ++offset, j += d) {
            const Word count = (length - 1 - j) / (4 * d) + 1;
            words[j & 3] ^= progression(j >> 2, d, count);
        }
    }
    return visits;
}

// Independent check of the exterior at prize size. Use positive powers,
// extended Euclid and a direct loop over labels without class progressions.
extern "C" Wide exterior_check(Word q, Word length, Word limit, Word* words) {
    assert(q >= 56 && q % 4 == 0 && length && length <= (1u << 27));
    assert(limit && limit <= (1u << 27));
    Wide visits = 0;
    for (Word d = 1; d <= limit; ++d) {
        if (std::gcd(d, 30u) != 1) continue;
        Wide power = 1;
        Wide base = 2;
        for (Word exponent = q; exponent; exponent >>= 1) {
            if (exponent & 1) power = power * base % d;
            base = base * base % d;
        }
        std::int64_t a = 30 * power % d;
        std::int64_t b = d;
        std::int64_t u = 1;
        std::int64_t v = 0;
        while (b != 0) {
            const auto quotient = a / b;
            a -= quotient * b;
            u -= quotient * v;
            std::swap(a, b);
            std::swap(u, v);
        }
        assert(a == 1);
        const Wide root = ((d + u) * (d - ((1 + power) % d))) % d;
        assert((1 + power * (1 + 30 * root)) % d == 0);
        for (Word j = root; j < length; j += d) {
            words[j % 4] ^= (1u << 25) | (j / 4);
            ++visits;
        }
    }
    return visits;
}

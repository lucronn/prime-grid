// Bounded replay of the parity product at A + i B. All inputs fit in machine words.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <new>
#include <vector>

namespace {
using Integer = std::int64_t;
using Word = std::uint64_t;
using Index = std::uint32_t;
using Flags = std::vector<std::uint8_t>;
using IsPrime = int (*)(unsigned long);

Integer root(Integer n) {
    Integer r = static_cast<Integer>(std::sqrt(static_cast<double>(n)));
    if (r*r > n) --r;
    if ((r+1)*(r+1) <= n) ++r;
    return r;
}

struct Line {
    Integer first, step, last;
    Index length;

    Flags parity(bool moving) const {
        // Each list holds every odd x in [1,2B) giving this square modulo B.
        std::vector<Index> head(step), next(2*step);
        for (Integer x = 1; x < 2*step; x += 2) {
            Integer residue = x*x % step;
            next[x] = head[residue];
            head[residue] = x;
        }
        Flags flags(length);
        auto row = [&](Integer shift, Integer minimum) {
            Integer residue = (first-shift) % step;
            if (residue < 0) residue += step;
            if (!head[residue]) return;
            const Integer bound = std::max(Integer(0), first-shift-1);
            const Integer low = std::max(minimum, root(bound)+1);
            const Integer block = (low-1)/(2*step)*(2*step);
            for (Index r = head[residue]; r; r = next[r]) {
                Integer x = block+r;
                if (x < low) x += 2*step;
                for (; x*x <= last-shift; x += 2*step)
                    flags[(x*x+shift-first)/step] ^= 1;
            }
        };
        for (Integer y = 1; 4*y*y <= last; ++y)
            row(4*y*y, 1);
        for (Integer y = 1; 2*y*y <= last; y += 2) {
            row(2*y*y, 1);
            if (2*y*y < first) row(-2*y*y, 1);
            else if (moving) row(-2*y*y, 2*y+1);
        }
        return flags;
    }

    // On B=1 or B prime, A=1 mod B, clear either prime or prime-square multiples.
    // With a screen, only the positions surviving it will be read.
    Flags primes(bool correct_parity, Integer screen) const {
        const Integer radius = root(last);
        Flags composite(radius+1);
        Flags flags = correct_parity ? parity(true) : Flags(length, 1);
        if (first == 2) flags[0] = 1;
        std::vector<Integer> inverse(step);
        if (step > 1) inverse[1] = 1;
        for (Integer i = 2; i < step; ++i)
            inverse[i] = step-(step/i)*inverse[step%i]%step;
        for (Integer p = 2; p <= radius; ++p) {
            if (composite[p]) continue;
            for (Integer k = p*p; k <= radius; k += p) composite[k] = 1;
            if (p == step || p <= screen) continue;
            const Integer divisor = correct_parity ? p*p : p;
            const Integer low = (std::max(first, p*p)+divisor-1)/divisor;
            Integer residue = inverse[p%step];
            if (correct_parity) residue = residue*residue % step;
            Integer cofactor = low+(residue+step-low%step)%step;
            const bool odd_only = p > 2 && step % 2;
            if (odd_only && cofactor % 2 == 0) cofactor += step;
            if (cofactor > last/divisor) continue;
            const Integer increment = odd_only ? 2*divisor : divisor;
            for (Integer i = (divisor*cofactor-first)/step; i < length; i += increment)
                flags[i] = 0;
        }
        return flags;
    }
};
} // namespace

// Return the XOR and expose all sampled bits so a collision cannot hide an error.
extern "C" Word evaluate(Integer first, Integer step, Index length, int mode, Index screen, IsPrime prime,
                         const Index *indices, const Word *tags, Index count, std::uint8_t *bits) {
    if (first < 2 || first >= (1LL << 44) || step < 1 || step > (1 << 20)
        || !length || length > (1 << 24) || !prime || !indices || !tags || !bits)
        return UINT64_MAX;
    const Line line{first, step, first+step*(length-1), length};
    if (line.last >= (1LL << 44)) return UINT64_MAX;
    Flags flags;
    try {
        switch (mode) {
        case 0: flags = line.parity(false); break;
        case 1: flags = line.parity(true); break;
        case 2:
        case 4:
            if ((first-1)%step || (step > 1 && !prime(step))) return UINT64_MAX;
            flags = line.primes(mode == 4, screen);
            break;
        case 3: break; // Direct machine-word FLINT primality at sampled indices only.
        default: return UINT64_MAX;
        }
    } catch (const std::bad_alloc&) {
        return UINT64_MAX;
    }
    Word result = 0;
    for (Index k = 0; k < count; ++k) {
        if (indices[k] >= length) return UINT64_MAX;
        bits[k] = mode == 3 ? prime(first+step*indices[k]) : flags[indices[k]];
        if (bits[k]) result ^= tags[k];
    }
    return result;
}

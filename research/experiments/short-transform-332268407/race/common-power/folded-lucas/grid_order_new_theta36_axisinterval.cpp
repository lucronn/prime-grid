// Small, single-thread comparison on odd reduced progressions.
// The caller supplies positive A, even B, gcd(A,B)=1 and last < 2^44.
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <new>
#include <numeric>
#include <vector>

namespace {
using Int = std::int64_t;
using Bytes = std::vector<std::uint8_t>;

Int root(Int n) {
    Int s = Int(std::sqrt(double(n)));
    if (s*s > n) --s;
    if ((s+1)*(s+1) <= n) ++s;
    return s;
}

Int inverse(Int a, Int m) {
    Int u = 1, v = 0, b = m;
    while (b) {
        Int quotient = a/b;
        a -= quotient*b;
        std::swap(a, b);
        u -= quotient*v;
        std::swap(u, v);
    }
    return a == 1 ? (u % m + m) % m : 0;
}

struct Query {
    Int first, step, last;
    std::vector<Int> inv;
    Query(Int start, Int stride, Int end)
        : first(start), step(stride), last(end), inv(step) {
        for (Int i = 1; i < step; i += 2) inv[i] = inverse(i, step);
    }

    // Count rows with uv <= x and uv in the target class. The optional
    // diagonal restores the signed square convention of the positive series.
    Int pairs(Int x, Int target, bool diagonal) const {
        Int parity = 0;
        const Int end = root(x);
        for (Int u = 1; u <= end; u += 2) {
            const Int inverse_u = inv[u % step];
            if (!inverse_u) continue;
            const Int v = target * inverse_u % step;
            parity ^= (x/u + step - v)/step - (u + step - v)/step;
            if (diagonal && u % 4 == 3 && u % step == v) parity ^= 1;
        }
        return parity & 1;
    }

    Int answer(int mode) const {
        const Int target = first % step;
        if (mode == 0)
            return pairs(last, target, true) ^ pairs(first-1, target, true);

        const Int end = root(last);
        Bytes composite(end+1), squarefree(mode == 1 ? end+1 : 0, 1);
        Bytes prime(mode == 2 ? 1+(last-first)/step : 0, 1);
        if (mode == 2 && first == 1) prime.front() = 0;
        Int parity = 0;
        for (Int p = 3; p <= end; p += 2) {
            if (composite[p]) continue;
            for (Int i = p*p; i <= end; i += 2*p) composite[i] = 1;
            const Int inverse_p = inv[p % step];
            if (!inverse_p) continue;
            if (mode == 1) {
                for (Int i = p*p; i <= end; i += 2*p*p) squarefree[i] = 0;
                // Remove the proper prime powers in the interval.
                for (Int power = p*p; power <= last; power *= p) {
                    if (power >= first && power % step == target) parity ^= 1;
                    if (power > last/p) break;
                }
            } else {
                // Compare against a direct sieve on exactly the requested indices.
                const Int minimum = std::max(p, (first+p-1)/p);
                const Int class_v = target * inverse_p % step;
                const Int v = minimum + (class_v + step - minimum % step) % step;
                for (Int n = p*v; n <= last; n += step*p) prime[(n-first)/step] = 0;
            }
        }
        if (mode == 2) return std::accumulate(prime.begin(), prime.end(), Int(0));
        for (Int d = 1; d <= end; d += 2) {
            const Int inverse_d = inv[d % step];
            if (!squarefree[d] || !inverse_d) continue;
            const Int residue = target * inverse_d % step * inverse_d % step;
            parity ^= pairs(last/(d*d), residue, false);
            parity ^= pairs((first-1)/(d*d), residue, false);
        }
        return parity;
    }
};
} // namespace

extern "C" Int parity_interval(Int first, Int step, Int last, int mode) {
    if (first < 1 || first > last || last >= (1LL << 44)
            || step < 2 || step > (1LL << 16) || step % 2
            || std::gcd(first, step) != 1 || (last-first) % step
            || mode < 0 || mode > 2
            || (mode == 2 && (last-first)/step >= (1LL << 25)))
        return -1;
    try {
        return Query(first, step, last).answer(mode);
    } catch (const std::bad_alloc&) {
        return -1;
    }
}

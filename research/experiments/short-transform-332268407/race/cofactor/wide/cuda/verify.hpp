#pragma once
#include "common.hpp"

#include <array>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

namespace audit_detail {
// For x,y < q < 2^78, splitting y at 40 bits keeps both unreduced
// expressions below 2^119. Use ordinary integer remainders on the host.
inline Big multiply(Big x, Big y, Big q) {
    constexpr Big radix = Big(1) << 40;
    Big upper = (x * (y >> 40)) % q;
    return ((upper << 40) + x * (y & (radix - 1))) % q;
}
} // namespace audit_detail

inline void audit_power(U p, const Sample& value) {
    const Big q = 2 * Big(p) * value.k + 1;
    const Big inverse = (Big(value.high) << 32) + value.low;
    require(q > 1 && q < (Big(1) << 78), "modulus range");
    require(value.low < (W(1) << 32) && inverse < q, "residue range");

    // Compute the forward power independently. The modulus may be composite.
    Big power = 1;
    for (U bit = U(1) << 31; bit; bit >>= 1) {
        power = audit_detail::multiply(power, power, q);
        if (p & bit) {
            power += power;
            if (power >= q) power -= q;
        }
    }
    if (audit_detail::multiply(power, inverse, q) != 1)
        require(false, "incorrect GPU residue at k=" + std::to_string(value.k));
}

inline void audit_block(U p, const Block& b, U count, const Sample* values,
                        const std::vector<U>& primes) {
    const U m = U(b.packed >> 32);
    const U length = U(b.packed);
    require(m && length && length <= width && count <= length, "invalid audit block");
    const Big last = Big(b.start) + W(wheel) * (length - 1);
    require(m * last <= std::numeric_limits<W>::max(), "audit index overflow");

    // The wheel preserves r and q modulo its primes and q modulo 8.
    const Big stride = 2 * Big(p) * m;
    const Big first = stride * b.start + 1;
    require((first % 8 == 1 || first % 8 == 7) &&
            std::gcd(U(first % wheel), wheel) == 1 &&
            std::gcd(U(b.start % wheel), wheel) == 1, "invalid wheel class");

    std::array<unsigned char, width> seen{};
    for (U j = 0; j < count; ++j) {
        const W k = values[j].k;
        const W r = k / m;
        require(k % m == 0 && r >= b.start && (r - b.start) % wheel == 0, "off-grid index");
        const W i = (r - b.start) / wheel;
        require(i < length && !seen[i], "invalid or repeated offset");
        seen[i] = 1;
        audit_power(p, values[j]);
    }

    // Check every candidate, including positions the GPU discarded.
    for (U i = 0; i < length; ++i) {
        const W r = b.start + W(wheel) * i;
        const Big q = stride * r + 1;
        bool keep = true;
        for (U s : primes) {
            if (r % s == 0 || q % s == 0) {
                keep = false;
                break;
            }
        }
        require(keep == bool(seen[i]), "sieve mismatch");
    }
}

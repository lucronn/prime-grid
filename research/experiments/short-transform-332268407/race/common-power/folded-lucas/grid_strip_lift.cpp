// Two independent progressions for the prime divisors above 65535.
#include <cassert>
#include <cstdint>
#include <vector>

using U = uint64_t;
using I = int64_t;

static U power(U x, U exponent, U m) {
    U value = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1)
            value = static_cast<__uint128_t>(value) * x % m;
        x = static_cast<__uint128_t>(x) * x % m;
    }
    return value;
}

// This form only uses moduli below 2^24.
static U small_power(U x, U exponent, U p) {
    U value = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1)
            value = value * x % p;
        x = x * x % p;
    }
    return value;
}

static I inverse(I x, I modulus) {
    I a = modulus, u = 0, v = 1;
    while (x) {
        I q = a / x, next = a % x, next_v = u - q * v;
        a = x;
        x = next;
        u = v;
        v = next_v;
    }
    assert(a == 1);
    return u < 0 ? u + modulus : u;
}

static U square_root(U a, U p) {
    if (p % 4 == 3)
        return small_power(a, (p + 1) / 4, p);
    unsigned bits = __builtin_ctzll(p - 1);
    U odd = (p - 1) >> bits;
    U nonresidue = 3;
    while (small_power(nonresidue, (p - 1) / 2, p) != p - 1)
        ++nonresidue;
    U c = small_power(nonresidue, odd, p);
    U root = small_power(a, (odd + 1) / 2, p);
    U rem = small_power(a, odd, p);
    while (rem != 1) {
        U v = rem;
        unsigned index = 0;
        while (v != 1) {
            v = v * v % p;
            ++index;
            assert(index < bits);
        }
        U b = small_power(c, U(1) << (bits - index - 1), p);
        root = root * b % p;
        c = b * b % p;
        rem = rem * c % p;
        bits = index;
    }
    assert(root * root % p == a);
    return root;
}

// The first column supplies the split primes. Return two
// signed roots modulo p^2 and two independent nonnegative roots modulo p.
extern "C" void prepare(I rows[][5], int n, U low, U high, U r, U b, U e) {
    assert(low == 65535 && high < (U(1) << 24) && b == 27 && 2*r + 2*b + 1 == e);
    std::vector<bool> composite(high + 1);
    int index = 0;
    for (U p = 2; p <= high; ++p) {
        if (composite[p])
            continue;
        for (U t = p*p; t <= high; t += p)
            composite[t] = true;
        if (p <= low || (p % 8 != 1 && p % 8 != 7))
            continue;
        assert(index < n && rows[index][0] == I(p));
        I *row = rows[index++];
        U m = p*p;
        U a = square_root(2, p);
        U err = (a*a - 2) / p;
        U lifted = a + p * ((p - err) * inverse(2*a, p) % p);
        U offset = (static_cast<__uint128_t>(lifted) << b) % m;
        U scale = power(2, r, m);
        U center = m - inverse(scale, m);
        U target = power(2, e, m);
        for (int side = 0; side < 2; ++side) {
            U root = (center + (side ? m - offset : offset)) % m;
            U value = (1 + static_cast<__uint128_t>(scale) * root) % m;
            assert(static_cast<__uint128_t>(value) * value % m == target);
            row[1 + side] = root <= m / 2 ? I(root) : I(root) - I(m);
        }
        U w = square_root(small_power(2, e, p), p);
        U inv = small_power(2, p - 1 - r % (p - 1), p);
        row[3] = (w - 1) * inv % p;
        row[4] = (p - w - 1) * inv % p;
        assert(row[3] != row[4]);
    }
    assert(index == n);
}

extern "C" void strike(const I rows[][5], int n, I first, I count, uint8_t *flags) {
    // The low bits record square divisibility and valuation one. Python
    // checks all square cases for higher powers with unbounded integers.
    for (int k = 0; k < n; ++k) {
        const I *row = rows[k];
        I p = row[0], inv = inverse(12, p);
        for (int side = 1; side <= 2; ++side) {
            I root = row[side];
            I start = ((root - first) % p * inv % p + p) % p;
            for (I i = start; i < count; i += p)
                flags[i] |= (first + 12*i == root ? 1 : 2);
        }
    }
    // Count distinct prime divisors independently. Walk signed labels by
    // steps of p until the chosen class modulo twelve is reached.
    for (int k = 0; k < n; ++k) {
        const I *row = rows[k];
        I p = row[0];
        for (int side = 3; side <= 4; ++side) {
            I distance = (row[side] - first) % p;
            while (distance % 12)
                distance += p;
            for (I i = distance / 12; i < count; i += p) {
                assert(flags[i] < 248);
                flags[i] += 8;
            }
        }
    }
}

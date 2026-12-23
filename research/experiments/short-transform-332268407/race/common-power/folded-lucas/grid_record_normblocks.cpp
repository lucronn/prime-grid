// Construct a second primitive norm representation for each saved divisor.
// A pair of coefficients denotes low + high * 2^166096393.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstdio>

using I = int64_t;
using Wide = __int128_t;
constexpr I shift = I(1) << 27;
constexpr I exponent = 166096393;

struct Pair {
    I x;
    I y;
};

struct Witness {
    Pair low;
    Pair high;
};

static I inverse_power(I p) {
    I a = (p + 1)/2, result = 1;
    for (I n = exponent; n; n >>= 1) {
        if (n & 1) result = result*a % p;
        a = a*a % p;
    }
    return result;
}

static Pair norm_point(I p, I j, I inverse_t) {
    // w = -(j + T^-1)/2^27. Recover u/v congruent to w with |u| < v < sqrt(p).
    I w = (2*p - j%p - inverse_t) % p;
    for (int i = 0; i < 27; ++i) w = (w + (w%2)*p)/2;
    assert(w*w % p == 2);
    I older = p, remainder = w;
    I previous = 0, v = 1;
    while (remainder*remainder > p) {
        I q = older/remainder;
        I next = older - q*remainder;
        I next_v = previous - q*v;
        older = remainder;
        remainder = next;
        previous = v;
        v = next_v;
    }
    assert(remainder*remainder - 2*v*v == -p);
    assert((remainder-w*v) % p == 0);
    return {remainder, v};
}

static int sign(I high, I low) {
    I value = high ? high : low;
    return (value > 0) - (value < 0);
}

static Pair rotate(Pair point, I direction) {
    return {3*point.x - 4*direction*point.y, 3*point.y - 2*direction*point.x};
}

static int reduce(Witness &a) {
    int steps = 0;
    while (true) {
        int side = sign(a.high.x, a.low.x);
        assert(side && sign(a.high.y, a.low.y) > 0);
        int outside = sign(side*a.high.x - a.high.y, side*a.low.x - a.low.y);
        assert(outside != 0);
        if (outside < 0) {
            a.high.x *= side;
            a.low.x *= side;
            return steps;
        }
        ++steps;
        assert(steps <= 7);
        a.low = rotate(a.low, side);
        a.high = rotate(a.high, side);
    }
}

static Wide norm(Pair point) {
    return Wide(point.x)*point.x - 2*Wide(point.y)*point.y;
}

extern "C" void check_blocks(const int32_t records[][2], int length, I examples[][4]) {
    I largest = 0;
    int counts[8] = {};
    for (int index = 0; index < length; ++index) {
        I j = records[index][0], p = records[index][1];
        assert(std::abs(j) <= 189812531 && p > 16777215 && p <= 536838145);
        I inverse_t = inverse_power(p);
        auto [u, v] = norm_point(p, j, inverse_t);
        I a = u*u + 2*v*v, b = 2*u*v;
        Witness result = {{a, b}, {a*j + 2*b*shift, b*j + a*shift}};
        ++counts[reduce(result)];
        auto [x, y] = result.low;
        auto [s, t] = result.high;
        I scale = p*p;
        assert(norm(result.low) == scale);
        assert(Wide(x)*s - 2*Wide(y)*t == Wide(scale)*j);
        assert(norm(result.high) == Wide(scale)*(j*j-2*shift*shift));
        assert((x%p*inverse_t + s) % p == 0);
        assert((y%p*inverse_t + t) % p == 0);
        assert(x%p || y%p);
        largest = std::max({largest, std::abs(x), std::abs(y), std::abs(s), std::abs(t)});
        if (index < 8) {
            examples[index][0] = x;
            examples[index][1] = y;
            examples[index][2] = s;
            examples[index][3] = t;
        }
    }
    assert(largest < (I(1)<<58));
    std::printf("Checked %d new points, largest coefficient %lld, steps", length, (long long)largest);
    for (int count : counts) std::printf(" %d", count);
    std::printf("\n");
    std::fflush(stdout);
}

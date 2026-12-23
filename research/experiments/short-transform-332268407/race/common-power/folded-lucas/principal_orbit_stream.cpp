// Compare a batched parity calculation with independent Proth tests.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <stdexcept>
#include <iostream>
#include <numeric>
#include <vector>

using u64 = std::uint64_t;
using Wide = unsigned __int128;
using Mask = std::vector<std::uint8_t>;

static Mask sieve(int m, int h, unsigned limit) {
    Mask live(u64{1} << h);
    for (u64 k = 2; k < live.size(); k += 3) live[k] = 1;
    std::vector<bool> composite(limit+1);
    for (unsigned p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        for (u64 j = u64{p}*p; j <= limit; j += p) composite[j] = true;
        if (p < 5) continue;
        unsigned root = p-1;
        for (int j = 0; j < m; ++j) root = (root + (root % 2)*p)/2;
        for (u64 k = root; k < live.size(); k += p) {
            if (1+(k << m) != p) live[k] = 0;
        }
    }
    return live;
}

// y is a positive multiple of 4. The selected root is 1 modulo 4.
static u64 inverse_root(u64 value) {
    u64 r = 1;
    for (int i = 0; i < 4; ++i) r = (r*(3-value*r*r)) >> 1;
    return r;
}

static u64 coordinate_limit(int m, int h) {
    // First excluded coordinate for any label, including even h.
    const u64 maximum = 1+(((u64{1} << h)-1) << m);
    u64 low = 0;
    u64 high = u64{1} << ((m+h+1)/2);
    while (high-low > 1) {
        const u64 mid = (high+low)/2;
        if (mid*mid <= maximum) low = mid;
        else high = mid;
    }
    return high;
}

static Mask stream(int m, int h, const Mask& live) {
    assert(9 <= m && m <= 31 && m % 2 && 2 <= h && h <= m);
    const u64 width = coordinate_limit(m,h);
    const u64 period = u64{1} << (m-1);
    const u64 step = 3 * (u64{1} << ((m+1)/2));
    Mask out(live.size());
    for (u64 y0 = 4; y0 < std::min(step, width); y0 += 4) {
        if (y0 % 3 == 0) continue;
        const u64 value = 1-y0*y0;
        const u64 inverse = inverse_root(value);
        u64 root = (value*inverse) & (period-1);
        const u64 increment = (-y0*step*inverse) & (period-1);
        for (u64 y = y0; y < width; y += step) {
            const u64 offset = y*y-1;
            for (u64 x0 : {root, period-root}) {
                for (u64 x = x0; x < width; x += period) {
                    const u64 k = (x*x+offset) >> m;
                    if (k < live.size() && live[k] && std::gcd(x,y) == 1) out[k] ^= 1;
                }
            }
            root = (root+increment) & (period-1);
        }
    }
    return out;
}

struct Montgomery {
    u64 n;
    u64 negative_inverse;
    u64 one;

    explicit Montgomery(u64 modulus) : n(modulus), negative_inverse(1) {
        for (int i = 0; i < 6; ++i) negative_inverse *= 2-n*negative_inverse;
        negative_inverse = -negative_inverse;
        one = (-n) % n;
    }

    u64 multiply(u64 a, u64 b) const {
        const Wide product = Wide(a)*b;
        const u64 correction = u64(product)*negative_inverse;
        const u64 reduced = u64((product+Wide(correction)*n) >> 64);
        return reduced >= n ? reduced-n : reduced;
    }

    bool proth(int m, u64 k) const {
        const u64 three = 3*one % n;
        u64 value = three;
        for (int bit = int(std::bit_width(k))-2; bit >= 0; --bit) {
            value = multiply(value, value);
            if (k & (u64{1} << bit)) value = multiply(value, three);
        }
        for (int i = 1; i < m; ++i) value = multiply(value, value);
        return value == n-one;
    }
};

static Mask direct(int m, const Mask& live) {
    Mask out(live.size());
    for (u64 k = 2; k < live.size(); k += 3) {
        if (live[k]) out[k] = Montgomery(1+(k << m)).proth(m, k);
    }
    return out;
}

static bool trial_prime(u64 n) {
    for (u64 i = 3; i*i <= n; i += 2) {
        if (n % i == 0) return false;
    }
    return true;
}

static void controls() {
    u64 comparisons = 0;
    for (int m = 9; m <= 15; m += 2) {
        for (int h = 2; h <= m; ++h) {
            const Mask live = sieve(m,h,3);
            const Mask found = stream(m,h,live);
            assert(found == direct(m,live));
            for (u64 k = 2; k < live.size(); k += 3) {
                assert(bool(found[k]) == trial_prime(1+(k << m)));
                ++comparisons;
            }
        }
    }
    std::cout << "trial-division checks " << comparisons << '\n';
}

static void bench(int m, int h, unsigned limit) {
    const Mask live = sieve(m,h,limit);
    std::array<double, 3> batch_ms{}, direct_ms{};
    unsigned count = 0;
    for (int trial = 0; trial < 3; ++trial) {
        const auto start = std::clock();
        const Mask found = stream(m,h,live);
        const auto mid = std::clock();
        const Mask truth = direct(m,live);
        const auto finish = std::clock();
        if (found != truth) throw std::runtime_error("Parity and Proth masks disagree");
        count = std::count(found.begin(), found.end(), 1);
        batch_ms[trial] = 1000.*(mid-start)/CLOCKS_PER_SEC;
        direct_ms[trial] = 1000.*(finish-mid)/CLOCKS_PER_SEC;
    }
    std::sort(batch_ms.begin(), batch_ms.end());
    std::sort(direct_ms.begin(), direct_ms.end());
    std::cout << m << ' ' << h << ' ' << limit << ' '
              << std::count(live.begin(), live.end(), 1) << ' ' << count << ' '
              << batch_ms[1] << ' ' << direct_ms[1] << ' '
              << direct_ms[1]/batch_ms[1] << '\n';
}

int main() {
    controls();
    std::cout << "m h sieve live primes stream_ms direct_ms ratio\n";
    for (int m : {15, 17, 19, 21}) {
        for (unsigned limit : {3, 1024}) bench(m,m,limit);
    }
    for (int m : {19, 23, 27, 31}) bench(m,15,1024);
    for (int m : {17, 19, 25, 31}) bench(m,16,1024);
}

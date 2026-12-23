// Independent exact integer endpoints for N=X^4+tX^3+vX^2+1, X=2^a.
#include "prime_norm_window_wheel_quarticgmp.hpp"
#include <cassert>
#include <cstdio>
#include <random>

namespace {
using quartic_gmp::Integer;
constexpr int n = 3 << 19, count = 4*n;
#if defined(QUARTIC_INNER) && !defined(QUARTIC_CONFIRM)
constexpr int a = 83052291, t = 1, v = -72;
constexpr int steps[] = {1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
constexpr uint64_t seed = 20261220534ULL;
#elif defined(QUARTIC_PAIR_V)
constexpr int a = 83056058, t = 1, v = QUARTIC_PAIR_V, steps[] = {6,1,3,1,1,6,1,1};
static_assert(v == -235 || v == -238);
constexpr uint64_t seed = 20261220493ULL+a;
#elif defined(QUARTIC_STRESS)
constexpr int a = 83050879, t = -1, v = 239, steps[] = {6,1,3,1,1,6,1,1};
constexpr uint64_t seed = 20261220492ULL;
#else
constexpr int a = 83048220;
#ifdef QUARTIC_CONFIRM
constexpr int t = -1, v = 1, steps[] = {1,3,6,1,1,1,3,1,6,1,1,1,1,3,1,1};
#ifdef QUARTIC_CHAIN
constexpr uint64_t seed = 20261220678ULL;
#else
constexpr uint64_t seed = 20261220491ULL;
#endif
#elif defined(QUARTIC_OUTER)
constexpr int t = 1, v = -7, steps[] = {1,3,1,1,1,1,1,1};
constexpr uint64_t seed = 20261220490ULL;
#else
constexpr int t = -1, v = 1, steps[] = {1,3,3,1};
constexpr uint64_t seed = 20261220488ULL;
#endif
#endif
using Digits = std::vector<std::int64_t>;

int bits(int j) {
    auto pos = [](int k) { return (int64_t(k)*a+n-1)/n; };
    return int(pos(j+1)-pos(j));
}

// Directly reduce by N using rounded multiples of X^4 until |z| <= X^4/2.
void reduce(mpz_ptr z) {
    Integer q, tail;
    while (mpz_sizeinbase(z, 2) >= 4*a) {
        if (mpz_tstbit(z, 4*a-1)) {
            mpz_cdiv_q_2exp(q.value, z, 4*a);
            mpz_cdiv_r_2exp(z, z, 4*a);
        } else {
            mpz_fdiv_q_2exp(q.value, z, 4*a);
            mpz_fdiv_r_2exp(z, z, 4*a);
        }
        if (!mpz_sgn(q.value)) break;
        quartic_gmp::tail(tail.value, q.value, a, t, v);
        mpz_sub(z, z, tail.value);
    }
}

void square(mpz_ptr z, int scale) {
    Integer low, term;
    mpz_mul(z, z, z);
    mpz_mul_ui(z, z, scale);
    reduce(z);
    // X^2 divides z-low*N. The desired quotient is floor(z/X^2)
    // minus low*(X^2+tX+v).
    mpz_fdiv_r_2exp(low.value, z, 2*a);
    mpz_fdiv_q_2exp(z, z, 2*a);
    if (v < 0) mpz_addmul_ui(z, low.value, -v);
    else mpz_submul_ui(z, low.value, v);
    mpz_mul_2exp(term.value, low.value, a);
    if (t < 0) mpz_add(z, z, term.value);
    else mpz_sub(z, z, term.value);
    mpz_mul_2exp(term.value, term.value, a);
    mpz_sub(z, z, term.value);
    reduce(z);
}

int unpack(mpz_srcptr value, Digits& digits) {
    Integer low;
    mpz_fdiv_r_2exp(low.value, value, 4*a);
    int carry = 0;
    std::size_t offset = 0;
    for (int j = 0; j < count; ++j) {
        unsigned shift = offset%64;
        unsigned width = bits(j);
        uint64_t word = mpz_getlimbn(low.value, offset/64) >> shift;
        if (shift+width > 64) word |= mpz_getlimbn(low.value, offset/64+1) << (64-shift);
        int64_t base = int64_t(1) << width;
        int64_t digit = (word & (base-1))+carry;
        carry = digit >= base/2;
        digits[j] = digit-carry*base;
        offset += width;
    }
    int top = carry-(mpz_sgn(value)<0);
    Integer check;
    quartic_gmp::pack(check.value, digits, top, a);
    assert(mpz_cmp(check.value, value) == 0 && top == 0);
    return top;
}
}

int main() {
    std::mt19937_64 random(seed);
    random.discard(count);
    Digits digits(count);
#ifdef QUARTIC_CHAIN
    // Each balanced digit has consecutive values covering its radix.
    // Thus the top-zero interval is [all minima, all minima + X^4).
    Integer lower, upper;
    for (int j = 0; j < count; ++j)
        digits[j] = -(int64_t(1) << (bits(j)-1));
    quartic_gmp::pack(lower.value, digits, 0, a);
    mpz_setbit(upper.value, 4*a);
    mpz_add(upper.value, upper.value, lower.value);
#endif
    for (int j = 0; j < count; ++j) {
        int64_t base = int64_t(1) << bits(j);
        digits[j] = int64_t(random() & (base-1))-base/2;
    }
    int64_t half = int64_t(1) << (bits(count-1)-1);
    digits.back() = t == 1 ? -half : half-1;
#ifdef QUARTIC_PAIR_V
    // The threshold recoding preserves this original integer. Both rows
    // start at the same negative high digit and carry zero before recoding.
    for (int block = 0; block < 4; ++block)
        digits[block*n] = (block%2 ? 1 : -1)*(int64_t(1) << 46);
#elif defined(QUARTIC_STRESS)
    for (int block = 0; block < 4; ++block)
        digits[block*n] = (block < 2 ? -1 : 1)*(int64_t(1) << 46);
#endif
    Integer z;
    quartic_gmp::pack(z.value, digits, 0, a);
    constexpr int period = int(sizeof(steps)/sizeof(steps[0]));
#ifdef QUARTIC_CHAIN
    constexpr int total = 96;
    static_assert(period == 16 && a == 83048220 && t == -1 && v == 1);
#else
    constexpr int total = period;
#endif
    for (int step = 1; step <= total; ++step) {
        square(z.value, steps[(step-1)%period]);
#ifdef QUARTIC_CHAIN
        assert(mpz_cmp(z.value, lower.value) >= 0 && mpz_cmp(z.value, upper.value) < 0);
        if (step > 2 && step != total) continue;
#endif
        int top = unpack(z.value, digits);
        if (step > 2 && step != total) continue;
        if (std::fwrite(digits.data(), sizeof(digits[0]), count, stdout) != count ||
            std::fwrite(&top, sizeof(top), 1, stdout) != 1) return 1;
    }
}

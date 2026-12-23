// Compare exact scalar quartic strikes to a certified 16-lane coarse screen.
#include <arm_neon.h>
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

typedef __uint128_t u128;
enum { FIRST = 83048202 };
#ifdef DUAL_SIGNS
// The period census uses at most eight roots per signed row, plus
// padding. Longer timing strips may revisit a short period many times.
#ifndef DUAL_HIT_LIMIT
#define DUAL_HIT_LIMIT 8192
#endif
enum { LENGTH = 1 << 20, LIMIT = DUAL_HIT_LIMIT, RADIUS = 239, STRIKE_BITS = 10 };
#elif defined(DENSE_PANEL)
enum { LENGTH = 1 << 20, LIMIT = 8192, RADIUS = 239, STRIKE_BITS = 9 };
#else
enum { LENGTH = 1 << 21, LIMIT = 4096, RADIUS = 63, STRIKE_BITS = 7 };
#endif

typedef struct {
    uint64_t p, reciprocal;
    uint32_t neg_inverse;
    int log_p;
} Field;

typedef struct {
    int count, kept, wrong, boundary;
    uint32_t hit[LIMIT];
} Result;

#if defined(DUAL_SIGNS) && defined(QUARTICSTRIP_LIBRARY)
__attribute__((unused))
#endif
static uint64_t now(void) {
    struct timespec t;
    assert(clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) == 0);
    return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;
}

static uint64_t power(uint64_t a, uint64_t k, uint64_t p) {
    uint64_t r = 1;
    while (k) {
        if (k & 1) r = (u128)r*a%p;
        a = (u128)a*a%p;
        k >>= 1;
    }
    return r;
}

static Field field(uint64_t p) {
    int log_p = 63-__builtin_clzll(p);
    uint32_t inv = 1;
    for (int i = 0; i < 5; ++i) inv *= 2-(uint32_t)p*inv;
    assert(inv*(uint32_t)p == 1);
    return (Field){p, ((u128)1 << (64+log_p))/p, -inv, log_p};
}

// The truncated reciprocal underestimates by at most one quotient unit.
static inline uint64_t fraction(uint64_t r, Field f, int bits) {
    uint64_t q = ((u128)r*f.reciprocal) >> (64+f.log_p-bits);
    return q+((r << bits)-q*f.p >= f.p);
}

static inline uint64_t advance(uint64_t r, uint64_t prefix, int bits, int shift,
                               uint64_t p) {
    return (r << shift)-(prefix >> (bits-shift))*p;
}

static inline uint64_t retreat(uint64_t r, Field f) {
    uint32_t add = (uint32_t)r*f.neg_inverse;
    return (r+(u128)add*f.p) >> 32;
}

static inline void record(Result *out, int index, int t, uint64_t r, uint64_t p) {
    if (r > RADIUS && r < p-RADIUS) return;
    int v = r <= RADIUS ? (int)r : -(int)(p-r);
#ifdef DUAL_SIGNS
    // All starts are even, so the local exponent parity determines s.
    int s = (index & 1) ? -t : t;
    // Keep v+s congruent to 0 or -1 modulo 3, including negative v.
    if ((v+s-1)%3 == 0 || (v >= -3 && v <= 0) || v == 2) return;
    int code = (v+RADIUS) | ((s == 1) << 9);
#else
#ifdef BOTH_PARITIES
    if (v == -1 || (v+((index & 1) ? -t : t))%3) return;
    if (v == 2 || v == -2) return;
#else
    if (!(v & 1) || v == -1 || (v+((index & 1) ? -t : t))%3) return;
#endif
    int code = v+RADIUS;
#endif
    assert(out->count < LIMIT);
    out->hit[out->count++] = ((uint32_t)index << STRIKE_BITS)+code;
}

static inline void exact(Result *out, int j, uint64_t p, uint64_t z,
                         uint64_t inverse, uint64_t y) {
    uint64_t center = 2*p-z-inverse;
    if (center >= p) center -= p;
    uint64_t plus = center+p-y;
    if (plus >= p) plus -= p;
    uint64_t minus = center+y;
    if (minus >= p) minus -= p;
    record(out, j, 1, plus, p);
    record(out, j, -1, minus, p);
}

static void scalar(uint64_t p, uint64_t first, int length, Result *out) {
#ifdef DUAL_SIGNS
    assert(!(first & 1) && (p & 1) && p > 2*RADIUS && p < (UINT64_C(1) << 61));
#endif
    uint64_t y = power(2, first, p), z = (u128)y*y%p;
    uint64_t inverse = power((p+1)/2, 2*first, p);
    for (int j = 0; j < length; ++j) {
        exact(out, j, p, z, inverse, y);
        y *= 2;
        if (y >= p) y -= p;
        z *= 4;
        if (z >= 2*p) z -= 2*p;
        if (z >= p) z -= p;
        inverse = (inverse+((-inverse*p)&3)*p)/4;
    }
    assert(y == power(2, first+length, p));
    assert((u128)inverse*z%p == 1 && z == (u128)y*y%p);
}

static inline uint8x16_t windows(uint64_t prefix, uint8x16_t shifts) {
    uint8x16_t bytes = vreinterpretq_u8_u64(vdupq_n_u64(prefix));
    uint8x16_t index = vshrq_n_u8(shifts, 3);
    uint8x16_t low = vqtbl1q_u8(bytes, index);
    uint8x16_t high = vqtbl1q_u8(bytes, vaddq_u8(index, vdupq_n_u8(1)));
    int8x16_t amount = vreinterpretq_s8_u8(vandq_u8(shifts, vdupq_n_u8(7)));
    return vorrq_u8(vshlq_u8(low, vnegq_s8(amount)),
                    vshlq_u8(high, vsubq_s8(vdupq_n_s8(8), amount)));
}

static inline uint8x16_t mask(uint8x16_t sum, uint8x16_t y, int strict) {
    uint8x16_t plus = vaddq_u8(vaddq_u8(sum, y), vdupq_n_u8(3));
    uint8x16_t minus = vaddq_u8(vsubq_u8(sum, y), vdupq_n_u8(2));
    return vcltq_u8(vminq_u8(plus, minus), vdupq_n_u8(strict ? 3 : 4));
}

static inline uint64_t packed(uint8x16_t lanes) {
    return vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(lanes), 4)), 0);
}

static void filtered(uint64_t p, uint64_t first, int length, Result *out, int validate) {
#ifdef DUAL_SIGNS
    assert(!(first & 1) && !(length & 15));
    assert((p & 1) && p > 256*RADIUS && p < (UINT64_C(1) << 61));
#endif
    const uint8x16_t lane = {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15};
    const uint8x16_t rev = vsubq_u8(vdupq_n_u8(15), lane);
    Field f = field(p);
    uint64_t y = power(2, first, p), z = (u128)y*y%p;
    uint64_t inverse = power((p+1)/2, 2*(first+15), p);
    for (int j = 0; j < length; j += 16) {
        uint64_t a = fraction(z, f, 38);
        uint64_t b = fraction(inverse, f, 38);
        uint64_t c = fraction(y, f, 23);
        uint8x16_t z8 = windows(a, vaddq_u8(rev, rev));
        uint8x16_t i8 = windows(b, vaddq_u8(lane, lane));
        uint8x16_t y8 = windows(c, rev);
        uint8x16_t sum = vaddq_u8(z8, i8);
        uint64_t bits = packed(mask(sum, y8, 0));
        uint64_t wrong = 0, strict = 0;
        if (validate) {
            assert(a == ((u128)z << 38)/p && b == ((u128)inverse << 38)/p);
            assert(c == ((u128)y << 23)/p);
            uint8x16_t backwards = windows(b, vaddq_u8(rev, rev));
            wrong = packed(mask(vaddq_u8(z8, backwards), y8, 0));
            strict = packed(mask(sum, y8, 1));
        }
        while (bits) {
            int k = __builtin_ctzll(bits)/4;
            uint64_t selected = UINT64_C(15) << (4*k);
            bits &= ~selected;
            int before = out->count;
            exact(out, j+k, p, advance(z, a, 38, 2*k, p),
                  advance(inverse, b, 38, 30-2*k, p), advance(y, c, 23, k, p));
            if (validate && before != out->count) {
                out->wrong += !(wrong & selected);
                out->boundary += !(strict & selected);
            }
            ++out->kept;
        }
        z = advance(z, a, 38, 32, p);
        y = advance(y, c, 23, 16, p);
        inverse = retreat(inverse, f);
    }
    assert(y == power(2, first+length, p));
    assert(z == (u128)y*y%p && inverse == power((p+1)/2, 2*(first+length+15), p));
}

#ifndef QUARTICSTRIP_LIBRARY
int main(void) {
    uint64_t p, first;
    int row = 0;
    while (scanf("%" SCNu64 " %" SCNu64, &p, &first) == 2) {
        assert(!(first & 1));
#ifdef DUAL_SIGNS
        assert(p > 256*RADIUS && p < (UINT64_C(1) << 61) && (p&1));
#else
        assert(p > 256*RADIUS && p < (UINT64_C(1) << 58) && (p&1));
#endif
        int control = first != FIRST;
        int small = control || p < (1 << 20);
        int length = control ? 16 : (small ? 65536 : LENGTH);
        for (int trial = 0; trial < (small ? 1 : 3); ++trial) {
            Result outputs[2] = {0};
            uint64_t elapsed[2];
            for (int i = 0; i < 2; ++i) {
                int mode = (i+trial+row)&1;
                uint64_t start = now();
                if (mode) filtered(p, first, length, &outputs[mode], small);
                else scalar(p, first, length, &outputs[mode]);
                elapsed[mode] = now()-start;
            }
            Result *ref = outputs, *test = outputs+1;
            assert(test->count == ref->count);
            assert(!memcmp(test->hit, ref->hit, test->count*sizeof(uint32_t)));
            printf("%" PRIu64 " %d %" PRIu64 " %" PRIu64 " %d %d %d %d",
                   p, trial, elapsed[0], elapsed[1], test->kept,
                   test->wrong, test->boundary, test->count);
            for (int i = 0; i < test->count; ++i) printf(" %u", test->hit[i]);
            putchar('\n');
        }
        ++row;
    }
}
#endif


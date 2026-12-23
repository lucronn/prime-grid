// Ordered prime-search exclusions on the 633 signed quartic rows.
#define DUAL_SIGNS
#define QUARTICSTRIP_LIBRARY
#define DUAL_HIT_LIMIT (2*LENGTH)
#include "prime_norm_window_wheel_quarticstrip.c"

enum { PREFIX_BITS = 48 };

// Each offset is the low bit of the requested 16-bit word. Round up
// to the next byte, then shift the loaded pair to omit the lost bits.
static inline uint16x8_t words(uint64_t prefix, uint16x8_t offsets) {
    uint16x8_t index = vshrq_n_u16(vaddq_u16(offsets, vdupq_n_u16(7)), 3);
    uint16x8_t pair = vaddq_u16(vmulq_n_u16(index, 257), vdupq_n_u16(256));
    int16x8_t shift = vreinterpretq_s16_u16(vsubq_u16(vshlq_n_u16(index, 3), offsets));
    uint8x16_t bytes = vreinterpretq_u8_u64(vdupq_n_u64(prefix));
    uint8x16_t selected = vqtbl1q_u8(bytes, vreinterpretq_u8_u16(pair));
    return vshlq_u16(vreinterpretq_u16_u8(selected), shift);
}

static inline uint16x8_t uncertainty(uint16x8_t offsets) {
    uint16x8_t shift = vandq_u16(vsubq_u16(vdupq_n_u16(0), offsets), vdupq_n_u16(7));
    return vshlq_u16(vdupq_n_u16(1), vreinterpretq_s16_u16(shift));
}

static inline uint16x8_t word_candidates(uint64_t a, uint64_t b, uint64_t c,
                                         uint16x8_t lane, uint16_t pad, int tight) {
    uint16x8_t top = vdupq_n_u16(32);
    uint16x8_t twice = vaddq_u16(lane, lane);
    uint16x8_t z_offsets = vsubq_u16(top, twice);
    uint16x8_t i_offsets = vaddq_u16(vdupq_n_u16(2), twice);
    uint16x8_t y_offsets = vsubq_u16(top, lane);
    uint16x8_t z = words(a, z_offsets);
    uint16x8_t inverse = words(b, i_offsets);
    uint16x8_t y = words(c, y_offsets);
    uint16x8_t common = vaddq_u16(uncertainty(z_offsets), uncertainty(i_offsets));
    uint16x8_t spread = uncertainty(y_offsets);
    if (tight) {
        common = vdupq_n_u16(2);
        spread = vdupq_n_u16(1);
    }
    uint16x8_t biased = vaddq_u16(common, vdupq_n_u16(pad));
    uint16x8_t sum = vaddq_u16(vaddq_u16(z, inverse), biased);
    uint16x8_t plus = vaddq_u16(vaddq_u16(sum, y), spread);
    uint16x8_t minus = vsubq_u16(sum, y);
    uint16x8_t limit = vaddq_u16(vaddq_u16(biased, spread), vdupq_n_u16(pad));
    return vcleq_u16(vminq_u16(plus, minus), limit);
}

static inline uint64_t word_bits(uint64_t a, uint64_t b, uint64_t c,
                                 uint16_t pad, int tight) {
    const uint16x8_t first = {0,1,2,3,4,5,6,7};
    uint16x8_t last = vaddq_u16(first, vdupq_n_u16(8));
    uint16x8_t left = word_candidates(a, b, c, first, pad, tight);
    uint16x8_t right = word_candidates(a, b, c, last, pad, tight);
    uint8x16_t flags = vuzp1q_u8(vreinterpretq_u8_u16(left), vreinterpretq_u8_u16(right));
    return packed(flags);
}

// The prefix underestimates. The implied quotient at any used shift
// is exact or one low. Canonicalize before recording hits and restarting.
static inline uint64_t word_advance(uint64_t r, uint64_t prefix, int shift, uint64_t p) {
    uint64_t next = advance(r, prefix, PREFIX_BITS, shift, p);
    return next >= p ? next-p : next;
}

static inline uint64_t word_prefix(uint64_t r, uint64_t reciprocal, int norm_shift) {
    return ((u128)(r << norm_shift)*reciprocal) >> 64;
}

static void word_scan(uint64_t p, uint64_t first, int length, Result *out) {
    assert(!(first & 1) && !(length & 15) && length > 0 && length <= LENGTH);
    assert((p & 1) && p > 256*RADIUS && p < (UINT64_C(1) << 61));
    Field f = field(p);
    int norm_shift = f.log_p < PREFIX_BITS ? PREFIX_BITS-f.log_p : 0;
    uint64_t reciprocal = ((u128)1 << (64+PREFIX_BITS-norm_shift))/p;
    uint16_t pad = p > (1 << 26) ? 0 : (65536*RADIUS+p-1)/p;
    uint64_t y = power(2, first, p), z = (u128)y*y%p;
    uint64_t inverse = power((p+1)/2, 2*(first+15), p);
    for (int j = 0; j < length; j += 16) {
        uint64_t a = word_prefix(z, reciprocal, norm_shift);
        uint64_t b = word_prefix(inverse, reciprocal, norm_shift);
        uint64_t c = word_prefix(y, reciprocal, norm_shift);
        uint64_t bits = word_bits(a, b, c, pad, 0);
#ifdef WORD_VALIDATE
        uint64_t wrong = word_bits(b, a, c, pad, 0);
        uint64_t tight = word_bits(a, b, c, pad, 1);
        assert(a <= ((u128)z << 48)/p && a+1 >= ((u128)z << 48)/p);
        assert(b <= ((u128)inverse << 48)/p && b+1 >= ((u128)inverse << 48)/p);
        assert(c <= ((u128)y << 48)/p && c+1 >= ((u128)y << 48)/p);
#endif
        while (bits) {
            int k = __builtin_ctzll(bits)/4;
            uint64_t selected = UINT64_C(15) << (4*k);
            bits &= ~selected;
#ifdef WORD_VALIDATE
            int before = out->count;
#endif
            exact(out, j+k, p, word_advance(z, a, 2*k, p),
                  word_advance(inverse, b, 30-2*k, p), word_advance(y, c, k, p));
#ifdef WORD_VALIDATE
            if (out->count > before) {
                int hits = out->count-before;
                if (!(wrong & selected)) out->wrong += hits;
                if (!(tight & selected)) out->boundary += hits;
            }
#endif
            ++out->kept;
        }
        z = word_advance(z, a, 32, p);
        y = word_advance(y, c, 16, p);
        inverse = retreat(inverse, f);
    }
    assert(y == power(2, first+length, p));
    assert(z == (u128)y*y%p && inverse == power((p+1)/2, 2*(first+length+15), p));
}

#ifndef QUARTICWORD_LIBRARY
static Result reference, output;

static void compare(uint64_t p, uint64_t first, int length, int lead) {
    reference.count = 0;
    scalar(p, first, length, &reference);
    printf("%" PRIu64 " %" PRIu64 " %d %d %d", p, first, length, lead, reference.count);
    for (int visit = 0; visit < 4; ++visit) {
        int use_words = lead ^ (visit == 1 || visit == 2);
        output.count = output.kept = output.wrong = output.boundary = 0;
        uint64_t start = now();
        if (use_words) word_scan(p, first, length, &output);
        else filtered(p, first, length, &output, 0);
        uint64_t elapsed = now()-start;
        assert(output.count == reference.count);
        assert(!memcmp(output.hit, reference.hit, output.count*sizeof(uint32_t)));
        printf(" %" PRIu64 " %d", elapsed, output.kept);
#ifdef WORD_VALIDATE
        if (use_words) printf(" %d %d", output.wrong, output.boundary);
#endif
    }
#ifdef WORD_VALIDATE
    for (int k = 0; k < reference.count; ++k) printf(" %u", reference.hit[k]);
#endif
    putchar('\n');
}

int main(void) {
    uint64_t p, first;
    int length, lead, status;
    while ((status = scanf("%" SCNu64 " %" SCNu64 " %d %d", &p, &first, &length, &lead)) == 4) {
        if (lead != 0 && lead != 1) return 1;
        if (length <= 0 || length > LENGTH || (length & 15)) return 1;
        if (first > UINT64_MAX/2-length-15 || (first & 1)) return 1;
        if (p <= 256*RADIUS || !(p & 1) || p >= (UINT64_C(1) << 61)) return 1;
        compare(p, first, length, lead);
    }
    return status == EOF && !ferror(stdin) ? 0 : 1;
}
#endif

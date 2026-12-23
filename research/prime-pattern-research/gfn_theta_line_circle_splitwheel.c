/* Low-memory prime segment and outward-rounded products for the split wheel. */
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { BASE = 1 << 25, LAST = 70000000, BLOCK = 1 << 17, ROOT = 8400 };
typedef __uint128_t wide;
typedef struct {
    wide lo, hi;
    int shift;
} Product;

static void times(Product *value, uint32_t factor) {
    wide lower = value->lo * factor;
    wide upper = value->hi * factor;
    uint64_t top = (uint64_t)(upper >> 64);
    int cut = top ? 64 - __builtin_clzll(top) - 32 : 0;
    if (cut < 0) cut = 0;
    value->lo = lower >> cut;
    value->hi = (upper + (((wide)1 << cut) - 1)) >> cut;
    value->shift += cut;
    assert(value->lo > 0 && value->lo <= value->hi && value->hi <= ((wide)1 << 96));
}

static int bits(wide value) {
    uint64_t top = (uint64_t)(value >> 64);
    return top ? 128 - __builtin_clzll(top) : 64 - __builtin_clzll((uint64_t)value);
}

static int length(Product value) {
    assert(bits(value.lo) == bits(value.hi));
    return value.shift + bits(value.hi);
}

static void show(const char *name, Product value) {
    printf("%s %d %" PRIx64 "%016" PRIx64 " %" PRIx64 "%016" PRIx64 "\n",
           name, value.shift, (uint64_t)(value.lo >> 64), (uint64_t)value.lo,
           (uint64_t)(value.hi >> 64), (uint64_t)value.hi);
}

int main(void) {
    static unsigned char small[ROOT], segment[BLOCK];
    assert((uint32_t)ROOT * ROOT > LAST);
    for (int p = 3; p*p < ROOT; p += 2) {
        if (!small[p]) {
            for (int m = p*p; m < ROOT; m += 2*p) small[m] = 1;
        }
    }
    Product base = {1, 1, 0}, split = base, split_minus = base;
    Product inert = base, inert_minus = base, inert_plus = base;
    Product added = base, added_minus = base;
    Product follow = base, follow_minus = base;
    Product inert_follow = base, inert_follow_minus = base;
    int base_count = 0, ns = 0, ni = 0, last_split = 0, next_split = 0;
    int extra = 0, inert_extra = 0;
    uint64_t reciprocal = 0;
    for (uint32_t start = 5; start <= LAST; start += 2*BLOCK) {
        memset(segment, 0, sizeof(segment));
        uint32_t end = start + 2*BLOCK;
        if (end > LAST) end = LAST+1;
        for (uint32_t p = 3; p*p < end; p += 2) {
            if (small[p]) continue;
            uint32_t first = ((start+p-1)/p)*p;
            if (first < p*p) first = p*p;
            if (!(first & 1)) first += p;
            for (uint32_t i = (first-start)/2; i < BLOCK; i += p) segment[i] = 1;
        }
        for (uint32_t p = start; p < end; p += 2) {
            if (segment[(p-start)/2]) continue;
            if (p < BASE) {
                times(&base, p);
                ++base_count;
            }
            if (next_split) {
                ++extra;
                if (inert_extra < 497 && (p % 8 == 3 || p % 8 == 5)) {
                    ++inert_extra;
                    times(&inert_follow, p);
                    times(&inert_follow_minus, p-1);
                    if (inert_extra == 496) {
                        show("i496", inert_follow);
                        show("i496_minus", inert_follow_minus);
                    }
                    if (inert_extra == 497) {
                        show("i497", inert_follow);
                        show("i497_minus", inert_follow_minus);
                        printf("last_inert 0 %x %x\n", p, p);
                    }
                }
                if (extra <= 497) {
                    times(&follow, p);
                    times(&follow_minus, p-1);
                    if (extra == 496) {
                        show("n496", follow);
                        show("n496_minus", follow_minus);
                    }
                    if (extra == 497) {
                        show("n497", follow);
                        show("n497_minus", follow_minus);
                        printf("last_added 0 %x %x\n", p, p);
                    }
                }
                continue;
            }
            if (p % 8 == 1 || p % 8 == 7) {
                Product updated = split;
                times(&updated, p);
                if (p > BASE && length(updated) > length(base)) {
                    next_split = p;
                    show("beyond", updated);
                    ++extra;
                    times(&follow, p);
                    times(&follow_minus, p-1);
                    continue;
                }
                split = updated;
                times(&split_minus, p-1);
                ++ns;
                last_split = p;
            } else {
                times(&inert, p);
                times(&inert_minus, p-1);
                times(&inert_plus, p+1);
                reciprocal += ((uint64_t)1 << 60)/p;
                ++ni;
            }
            if (p > BASE) {
                times(&added, p);
                times(&added_minus, p-1);
            }
        }
    }
    assert(next_split > last_split && last_split > BASE && inert_extra == 497);
    show("base", base);
    show("split", split);
    show("split_minus", split_minus);
    show("inert", inert);
    show("inert_minus", inert_minus);
    show("inert_plus", inert_plus);
    show("added", added);
    show("added_minus", added_minus);
    printf("counts %d %d %d %d %d %d %" PRIu64 "\n",
           base_count, ns, ni, last_split, next_split, extra, reciprocal);
}

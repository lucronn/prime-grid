// Segmented census for the shared rectangle. All brackets round outwards.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { BASE = 1 << 21, TARGET = BASE-2, CAP = 1 << 27,
       BLOCK = 1 << 18, ROOT = 1 << 14 };
typedef unsigned __int128 wide;
typedef uint64_t u64;
static const u64 scale = UINT64_C(1) << 56;
static unsigned char composite[ROOT], block[BLOCK/2];

struct width {
    u64 lo, hi;
    unsigned shift;
};

static void extend(struct width *w, unsigned p) {
    wide lower = (wide)w->lo*p;
    wide upper = (wide)w->hi*p;
    unsigned excess = 0;
    if (upper >> 62) {
        excess = 64-__builtin_clzll((u64)(upper >> 62));
    }
    w->lo = lower >> excess;
    w->hi = (upper+(((wide)1 << excess)-1)) >> excess;
    w->shift += excess;
}

static unsigned bits(struct width w) {
    assert(w.lo && __builtin_clzll(w.lo) == __builtin_clzll(w.hi));
    return w.shift+64-__builtin_clzll(w.lo);
}

int main(int argc, char **argv) {
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--full"))) {
        fputs("usage: wheel [--full]\n", stderr);
        return 2;
    }
    const unsigned target = TARGET + (argc == 2);
    for (unsigned p = 3; p*p < ROOT; p += 2) {
        if (composite[p]) continue;
        for (unsigned j = p*p; j < ROOT; j += 2*p) composite[j] = 1;
    }
    struct width wheel = {1, 1, 0}, guards = {1, 1, 0};
    u64 lo = 2*scale, hi = lo, mass = 0, survival = scale;
    unsigned count = 1, total = 0, last = 0, first = 0;
    for (unsigned start = 0; start < CAP && total < target; start += BLOCK) {
        unsigned end = start+BLOCK;
        memset(block, 0, sizeof block);
        if (!start) block[0] = 1;
        for (unsigned p = 3; p*p < end; p += 2) {
            if (composite[p]) continue;
            unsigned j = (start+p-1)/p*p;
            if (j < p*p) j = p*p;
            if (!(j & 1)) j += p;
            for (; j < end; j += 2*p) block[(j-start)/2] = 1;
        }
        for (unsigned p = start+1; p < end && total < target; p += 2) {
            if (block[(p-start)/2]) continue;
            if (p > BASE) {
                if (p % 3 != 2) continue;
                unsigned location = BASE-1+total;
                assert(p > location);
                if (!total) first = p;
                ++total;
                last = p;
                extend(&guards, p);
                mass += (scale+p-1)/p;
                survival = (wide)survival*(p-1)/p;
            } else {
                ++count;
            }
            extend(&wheel, p);
            assert(hi < 64*scale);
            lo = (wide)lo*p/(p-1);
            hi = ((wide)hi*p+p-2)/(p-1);
        }
        if (end == BASE/2) {
            assert(count == 82025 && bits(wheel) == 1510927);
            printf("prefix %u %u\n", count, bits(wheel));
        }
        if (end == BASE) printf("base %u %u\n", count, bits(wheel));
    }
    assert(total == target);
    printf("guards %u %u %u %u\n", total, first, last, bits(guards));
    printf("combined %u %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           bits(wheel), lo, hi, mass, survival);
    return 0;
}

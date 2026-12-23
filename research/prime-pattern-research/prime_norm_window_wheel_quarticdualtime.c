// stdin: release count, cumulative ends in 4096-exponent bins, then primes.
// stdout: time p trial hits scalar_ns vector_ns split0_ns split1_ns ...
#define DUAL_SIGNS
#define QUARTICSTRIP_LIBRARY
// A short period can repeat across the strip. Touch only the actual hits.
#define DUAL_HIT_LIMIT (2*LENGTH)
#include "prime_norm_window_wheel_quarticstrip.c"

enum { BIN = 4096, MAX_RELEASES = LENGTH/BIN };
static int releases, ends[MAX_RELEASES];
static Result simple, whole, combined, piece;

static void split_scan(uint64_t p, uint64_t elapsed[]) {
    int offset = 0;
    for (int i = 0; i < releases; ++i) {
        uint64_t start = now();
        piece.count = piece.kept = 0;
        filtered(p, FIRST+offset, ends[i]-offset, &piece, 0);
        assert(combined.count+piece.count <= LIMIT);
        for (int k = 0; k < piece.count; ++k) {
            combined.hit[combined.count++] = piece.hit[k]+((uint32_t)offset << STRIKE_BITS);
        }
        combined.kept += piece.kept;
        elapsed[i] = now()-start;
        offset = ends[i];
    }
}

// Verify the decoded sign and original polynomial outside the timed section.
static void check_hits(uint64_t p, int length) {
    assert(simple.count == whole.count && simple.count == combined.count);
    assert(whole.kept == combined.kept);
    size_t bytes = simple.count*sizeof(uint32_t);
    assert(!memcmp(simple.hit, whole.hit, bytes));
    assert(!memcmp(simple.hit, combined.hit, bytes));
    for (int k = 0; k < simple.count; ++k) {
        uint32_t code = simple.hit[k];
        int j = code >> STRIKE_BITS;
        int s = (code & 512) ? 1 : -1;
        int v = (int)(code & 511)-RADIUS;
        assert(j < length && v <= RADIUS && (v < -3 || v > 0) && v != 2);
        assert((v+s)%3 == 0 || (v+s+1)%3 == 0);
        int t = ((FIRST+j)&1) ? -s : s;
        uint64_t x = power(2, FIRST+j, p);
        uint64_t square = (u128)x*x%p;
        uint64_t factor = square+(t == 1 ? x : p-x)+p-RADIUS+(code & 511);
        assert(((u128)square*factor+1)%p == 0);
    }
}

static void timing(uint64_t p, int ordinal) {
    int length = ends[releases-1];
    int passes = p <= (1 << 18) ? 1 : 3;
    for (int trial = 0; trial < passes; ++trial) {
        simple.count = whole.count = combined.count = 0;
        whole.kept = combined.kept = 0;
        uint64_t scalar_ns = 0, vector_ns = 0, split_ns[MAX_RELEASES];
        // Each method runs first once in three passes. Reverse the cycle
        // for alternate primes to balance which method follows which.
        for (int i = 0; i < 3; ++i) {
            int method = (trial+((ordinal&1) ? 2-i : i))%3;
            if (method == 0) {
                uint64_t start = now();
                scalar(p, FIRST, length, &simple);
                scalar_ns = now()-start;
            } else if (method == 1) {
                uint64_t start = now();
                filtered(p, FIRST, length, &whole, 0);
                vector_ns = now()-start;
            } else {
                split_scan(p, split_ns);
            }
        }
        check_hits(p, length);
        printf("time %" PRIu64 " %d %d %" PRIu64 " %" PRIu64,
               p, trial, whole.count, scalar_ns, vector_ns);
        for (int i = 0; i < releases; ++i) printf(" %" PRIu64, split_ns[i]);
        putchar('\n');
    }
}

int main(void) {
    if (scanf("%d", &releases) != 1 || releases < 1 || releases > MAX_RELEASES) return 1;
    for (int i = 0; i < releases; ++i) {
        int bin;
        if (scanf("%d", &bin) != 1 || bin < 1 || bin > MAX_RELEASES) return 1;
        ends[i] = bin*BIN;
        if (i && ends[i] <= ends[i-1]) return 1;
    }
    uint64_t p;
    int ordinal = 0, status;
    while ((status = scanf("%" SCNu64, &p)) == 1) {
        if (!(p&1) || p <= 256*RADIUS || p >= (UINT64_C(1) << 61)) return 1;
        timing(p, ordinal++);
    }
    return status == EOF && !ferror(stdin) ? 0 : 1;
}

/* Full raw runs of distinct labels 17 + 72*n. No primality labels. */
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { BLOCKS = 8, PASSES = 5, MAX_B = 1024, MAX_N = 1 << 25, WIDE_STEP = 12289 };
enum Method { WALK, SHARED, CUBE, PADDED, SWEEP, SWEEP_PADDED, METHODS };
typedef struct { int first, step, size; } Block;
typedef struct { int parity, rank, calls; } Answer;
static uint64_t bits[MAX_N/64];
static volatile unsigned digest;

static uint64_t cpu_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) != 0) abort();
    return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;
}

static int last(Block b) {
    return b.first+(b.size-1)*b.step;
}

static Block quarter(Block b, int j) {
    b.size /= 4;
    b.first += j*b.size*b.step;
    return b;
}

static int bit(int i) {
    return (bits[i/64] >> (i%64)) & 1;
}

/* The only possible positive x are 3 mod 6. The only possible positive
   y are 2 or -2 mod 18. Check these independently in main. */
static int walk_count(int n) {
    int label = 17+72*n, count = 0;
    int x = (int)sqrt((double)label);
    x -= (x-3)%6;
    for (int y = 2; 2*y*y < label; y += y%18 == 2 ? 14 : 4) {
        int target = label-2*y*y;
        while (x*x > target) x -= 6;
        count += x*x == target;
    }
    return count;
}

static void clear_table(int top) {
    assert(top < MAX_N);
    memset(bits, 0, (top/64+1)*sizeof(*bits));
}

/* (x^2-9)/72 is a triangular number when x = 6j+3. */
static void squares(int top) {
    clear_table(top);
    for (int i = 0, gap = 1; i <= top; i += gap++)
        bits[i/64] |= UINT64_C(1) << (i%64);
}

static int table_count(int n) {
    int count = 0;
    for (int y = 2; 2*y*y <= 72*n+8; y += y%18 == 2 ? 14 : 4)
        count += bit(n-(2*y*y-8)/72);
    return count;
}

static int parity(const int *counts, int size) {
    int value = 0;
    for (int i = 0; i < size; ++i) value ^= counts[i];
    return value & 1;
}

static Answer individual(Block b, enum Method mode, int *counts) {
    if (mode == SHARED) squares(last(b));
    for (int i = 0; i < b.size; ++i) {
        int n = b.first+i*b.step;
        counts[i] = mode == SHARED ? table_count(n) : walk_count(n);
    }
    if (!parity(counts, b.size)) return (Answer){0, -1, 1};
    int index = 0;
    for (int width = b.size/4; width; width /= 4) {
        for (int j = 0; j < 3; ++j) {
            if (parity(counts+index, width)) break;
            index += width;
        }
    }
    return (Answer){1, index, 1};
}

/* S(z) Q(z) over F2 contributes its square at doubled indices. For the
   left factor store only the residue class 9 mod 72. For the doubled
   factor enumerate the allowed positive y directly. */
static int coefficient(Block b, int use_or) {
    int shifts[32] = {0}, terms = 1, top = last(b);
    for (int power = 1; power < b.size; power *= 4) {
        for (int j = 0; j < terms; ++j)
            shifts[terms+j] = shifts[j]+power*b.step;
        terms *= 2;
    }
    assert(terms*terms == b.size);
    clear_table(top);
    for (int j = 0; j < terms; ++j) {
        for (int i = shifts[j], gap = 1; i <= top; i += gap++) {
            uint64_t mask = UINT64_C(1) << (i%64);
            if (use_or) bits[i/64] |= mask;
            else bits[i/64] ^= mask;
        }
    }
    int value = 0;
    for (int y = 2; 2*y*y <= 72*top+8; y += y%18 == 2 ? 14 : 4) {
        int target = top-(2*y*y-8)/72;
        for (int j = 0; j < terms && 2*shifts[j] <= target; ++j)
            value ^= bit(target-2*shifts[j]);
    }
    return value;
}

/* A contiguous progression needs the parity of just one residue class
   in a moving interval of triangular numbers. */
static int sweep(Block b) {
    assert(b.step <= WIDE_STEP);
    int top = last(b), bound = (int)sqrt(36.0*top+4);
    int y = bound-bound%18;
    if (bound%18 >= 16) y += 16;
    else if (bound%18 >= 2) y += 2;
    else y -= 2;
    int low = 0, high = 0, low_gap = 1, high_gap = 1;
    unsigned residues = 0, value = 0;
    uint64_t classes[(WIDE_STEP+63)/64];
    if (b.step > 32) memset(classes, 0, (b.step+63)/64*sizeof(*classes));
    for (; y > 0; y -= y%18 == 2 ? 4 : 14) {
        int shift = (2*y*y-8)/72;
        if (b.step > 32) {
            while (high <= top-shift) {
                int r = high%b.step;
                classes[r/64] ^= UINT64_C(1) << (r%64);
                high += high_gap++;
            }
            while (low < b.first-shift) {
                int r = low%b.step;
                classes[r/64] ^= UINT64_C(1) << (r%64);
                low += low_gap++;
            }
            int r = (top-shift)%b.step;
            value ^= (classes[r/64] >> (r%64)) & 1;
            continue;
        }
        while (high <= top-shift) {
            residues ^= 1u << (high%b.step);
            high += high_gap++;
        }
        while (low < b.first-shift) {
            residues ^= 1u << (low%b.step);
            low += low_gap++;
        }
        value ^= (residues >> ((top-shift)%b.step)) & 1;
    }
    return (int)value;
}

static Answer descend(Block b, int padded, int use_sweep) {
    int value = use_sweep ? sweep(b) : coefficient(b, 0);
    int calls = 1, index = 0;
    if (!value && !padded) return (Answer){0, -1, calls};
    while (b.size > 1) {
        int j;
        for (j = 0; j < 3; ++j) {
            Block child = quarter(b, j);
            int part = use_sweep ? sweep(child) : coefficient(child, 0);
            ++calls;
            if (padded) value ^= part;
            else if (part) break;
        }
        b = quarter(b, j);
        index += j*b.size;
    }
    /* On the padded path the XOR telescopes to the final rank's parity. */
    return (Answer){value, index, calls};
}

static int compare(const void *left, const void *right) {
    double a = *(const double *)left, b = *(const double *)right;
    return (a > b)-(a < b);
}

static void stats(double *values) {
    qsort(values, PASSES, sizeof(double), compare);
    printf(" %.4f/%.4f/%.4f", values[0], values[PASSES/2], values[PASSES-1]);
}

static void run(int origin, int depth) {
    Block blocks[BLOCKS];
    Answer reference[BLOCKS];
    int counts[MAX_B], check[MAX_B];
    int odds = 0, changed = 0, calls = 0, maximum = 0, marked = 0, repeated = 0;
    int size = 1 << (2*depth);
    for (int k = 0; k < BLOCKS; ++k) {
        Block b = {origin+8192*(8*(depth-2)+k), 1+2*(k%4), size};
        blocks[k] = b;
        assert(last(b) < b.first+8192);
        Answer walk = individual(b, WALK, counts);
        Answer table = individual(b, SHARED, check);
        assert(memcmp(counts, check, size*sizeof(*counts)) == 0);
        for (int i = 0; i < size; ++i) {
            marked += counts[i] & 1;
            repeated += counts[i] > 1;
        }
        Answer cube = descend(b, 0, 0), padded = descend(b, 1, 0);
        Answer small = descend(b, 0, 1), full = descend(b, 1, 1);
        assert(small.parity == cube.parity && small.rank == cube.rank && small.calls == cube.calls);
        assert(full.parity == padded.parity && full.rank == padded.rank && full.calls == padded.calls);
        assert(table.parity == walk.parity && cube.parity == walk.parity);
        assert(table.rank == walk.rank && cube.rank == walk.rank);
        if (cube.parity) assert(counts[cube.rank] & 1);
        assert(padded.calls == 1+3*depth && padded.rank == size-1);
        assert(padded.parity == (counts[size-1] & 1));
        assert(cube.calls <= padded.calls);
        changed += coefficient(b, 1) != walk.parity;
        odds += walk.parity;
        calls += cube.calls;
        if (maximum < cube.calls) maximum = cube.calls;
        reference[k] = walk;
    }
    printf("H %d B %d odd %d calls %d max %d OR_diff %d marked %d multiple %d\n",
           origin, size, odds, calls, maximum, changed, marked, repeated);
    double us[METHODS][PASSES], speed[PASSES], padded_speed[PASSES];
    double sweep_speed[PASSES], sweep_padded_speed[PASSES];
    for (int pass = 0; pass < PASSES; ++pass) {
        for (int order = 0; order < METHODS; ++order) {
            enum Method mode = (order+pass+depth)%METHODS;
            Answer answers[BLOCKS];
            uint64_t begin = cpu_ns();
            for (int k = 0; k < BLOCKS; ++k) {
                Block b = blocks[k];
                int padded = mode == PADDED || mode == SWEEP_PADDED;
                answers[k] = mode < CUBE ? individual(b, mode, check) : descend(b, padded, mode >= SWEEP);
            }
            us[mode][pass] = (cpu_ns()-begin)/(1000.0*BLOCKS);
            for (int k = 0; k < BLOCKS; ++k) {
                Answer a = answers[k];
                digest += (unsigned)(a.parity+a.rank+a.calls);
                if (mode != PADDED && mode != SWEEP_PADDED) {
                    assert(reference[k].rank == a.rank);
                    assert(reference[k].parity == a.parity);
                }
            }
        }
        speed[pass] = us[SHARED][pass]/us[CUBE][pass];
        padded_speed[pass] = us[SHARED][pass]/us[PADDED][pass];
        sweep_speed[pass] = us[CUBE][pass]/us[SWEEP][pass];
        sweep_padded_speed[pass] = us[PADDED][pass]/us[SWEEP_PADDED][pass];
    }
    printf("us walk shared cube padded sweep sweep_padded");
    for (int i = 0; i < METHODS; ++i) stats(us[i]);
    printf("\npaired shared/cube shared/padded");
    stats(speed);
    stats(padded_speed);
    printf("\npaired cube/sweep padded_cube/padded_sweep");
    stats(sweep_speed);
    stats(sweep_padded_speed);
    puts("");
}

static void wide_run(int origin, int depth) {
    Block blocks[2];
    Answer expected[2][2];
    int counts[MAX_B], size = 1 << (2*depth);
    for (int k = 0; k < 2; ++k) {
        Block b = {origin+16*depth+k, WIDE_STEP, size};
        blocks[k] = b;
        int label = 17+72*last(b);
        assert(72*b.step > 19*sqrt((double)label));
        expected[0][k] = individual(b, WALK, counts);
        expected[1][k] = (Answer){counts[size-1]&1, size-1, 1+3*depth};
        for (int padded = 0; padded < 2; ++padded) {
            Answer cube = descend(b, padded, 0);
            assert(cube.parity == expected[padded][k].parity && cube.rank == expected[padded][k].rank);
            if (padded) assert(cube.calls == 1+3*depth);
            expected[padded][k].calls = cube.calls;
        }
    }
    printf("H %d B %d end %d odds %d calls %d\n", origin, size, 17+72*last(blocks[1]),
           expected[0][0].parity+expected[0][1].parity, expected[0][0].calls+expected[0][1].calls);
    for (int padded = 0; padded < 2; ++padded) {
        double us[2][3], ratio[3];
        for (int pass = 0; pass < 3; ++pass) {
            for (int order = 0; order < 2; ++order) {
                int use_sweep = order ^ ((pass+depth+padded)&1);
                Answer answers[2];
                uint64_t begin = cpu_ns();
                for (int k = 0; k < 2; ++k) answers[k] = descend(blocks[k], padded, use_sweep);
                us[use_sweep][pass] = (cpu_ns()-begin)/2000.0;
                for (int k = 0; k < 2; ++k) {
                    Answer ref = expected[padded][k], a = answers[k];
                    assert(a.parity == ref.parity && a.rank == ref.rank && a.calls == ref.calls);
                    digest += (unsigned)(a.parity+a.rank+a.calls);
                }
            }
            ratio[pass] = us[0][pass]/us[1][pass];
        }
        for (int i = 0; i < 2; ++i) qsort(us[i], 3, sizeof(double), compare);
        qsort(ratio, 3, sizeof(double), compare);
        printf("padded %d cube_us %.3f sweep_us %.3f paired %.4f/%.4f/%.4f\n",
               padded, us[0][1], us[1][1], ratio[0], ratio[1], ratio[2]);
    }
}

int main(int argc, char **argv) {
    for (int x = 0; x < 72; ++x) {
        for (int y = 0; y < 72; ++y) {
            int admissible = x%6 == 3 && (y%18 == 2 || y%18 == 16);
            assert(((x*x+2*y*y)%72 == 17) == admissible);
        }
    }
    if (argc == 2 && strcmp(argv[1], "--wide") == 0) {
        for (int depth = 3; depth <= 5; ++depth) wide_run(1 << 20, depth);
        for (int depth = 3; depth <= 5; ++depth) wide_run(1 << 24, depth);
    } else {
        assert(argc == 1);
        for (int depth = 2; depth <= 5; ++depth) run(16384, depth);
        for (int depth = 2; depth <= 5; ++depth) run(524288, depth);
    }
    printf("digest %u\n", digest);
    return 0;
}

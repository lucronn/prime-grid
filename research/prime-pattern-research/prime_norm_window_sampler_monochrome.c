/* Rank sums on synthetic sorted pairs of signed log-coordinate lists. */
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef __uint128_t Wide;
enum { UNIT = 1u << 24, MOD_MASK = (1u << 26)-1, WIDTH = 32767, MAX_COUNT = 16384 };
static const Wide cutoff = ((Wide)(UNIT-1) << 64) + UINT64_C(16093112180956765264);

typedef struct {
    uint64_t frac;
    uint32_t whole, sign;
} Entry;

typedef struct {
    Wide slope, shift;
} Seed;

typedef struct {
    uint64_t key[2];
    uint32_t link[2], sign;
} Node;

typedef struct {
    uint32_t head[2], sum[2];
} Bucket;

typedef struct {
    uint64_t visits, ties, pairs;
} Stats;

/* The pilot reuses these buffers across slots. */
static Entry left_list[MAX_COUNT], right_list[MAX_COUNT];
static Node nodes[MAX_COUNT+1];
static Bucket bins[MAX_COUNT+1];
static uint32_t scores[WIDTH+1];
static uint64_t random_state = 1847;

static uint64_t synthetic_word(void) {
    random_state ^= random_state << 13;
    random_state ^= random_state >> 7;
    random_state ^= random_state << 17;
    return random_state;
}

static Wide synthetic_wide(void) {
    Wide high = synthetic_word();
    return (high << 64) | synthetic_word();
}

static void make_list(Entry *list, uint32_t n) {
    list[0] = (Entry){0, 0, 1};
    for (uint32_t i = 1; i < n; ++i) {
        list[i].whole = (uint32_t)((uint64_t)i*UNIT/n);
        list[i].frac = synthetic_word();
        list[i].sign = (synthetic_word() & 1) ? 1 : UINT32_MAX;
    }
}

static inline Wide value(Entry point) {
    return ((Wide)point.whole << 64) | point.frac;
}

static inline uint64_t phase(Seed seed, uint64_t ordinal) {
    return (uint64_t)((seed.shift+ordinal*seed.slope) >> 64);
}

static inline uint32_t bucket(uint64_t key, uint32_t width, unsigned shift) {
    return width-(uint32_t)(key >> shift);
}

static inline void insert(Node *point, uint32_t id, int which, uint32_t width, unsigned shift) {
    uint32_t j = bucket(point->key[which], width, shift);
    point->link[which] = bins[j].head[which];
    bins[j].head[which] = id;
    for (; j <= width; j += j & -j)
        bins[j].sum[which] += point->sign;
}

/* Sum signs for full higher buckets and then resolve the one boundary bucket. */
static inline uint32_t carry(uint64_t addend, int which, uint32_t width,
                             unsigned shift, Stats *stats) {
    if (addend == 0)
        return 0;
    uint64_t threshold = -addend;
    uint32_t j = bucket(threshold, width, shift);
    uint32_t total = 0;
    for (uint32_t k = j-1; k; k &= k-1)
        total += bins[k].sum[which];
    for (uint32_t id = bins[j].head[which]; id; id = nodes[id].link[which]) {
        ++stats->visits;
        if (nodes[id].key[which] == threshold)
            ++stats->ties;
        if (nodes[id].key[which] >= threshold)
            total += nodes[id].sign;
    }
    return total;
}

static uint32_t evaluate(uint32_t slot, const Entry *a, uint32_t na, Seed sa,
                         const Entry *b, uint32_t nb, Seed sb, Stats *stats) {
    assert(na >= nb && nb >= 1 && nb <= MAX_COUNT);
    unsigned bits = 1;
    while ((1u << bits) < nb)
        ++bits;
    uint32_t width = 1u << bits;
    unsigned shift = 64-bits;
    memset(bins, 0, (width+1)*sizeof(*bins));
    uint32_t signed_count = 0, signed_constant = 0, answer = 0, j = 0;
    uint64_t base = (uint64_t)slot << 36;
    for (uint32_t end = na; end > 0; --end) {
        uint32_t i = end-1;
        Wide av = value(a[i]);
        while (j < nb && av+value(b[j]) <= cutoff) {
            uint64_t word = phase(sb, base+j);
            Node *point = &nodes[j+1];
            point->key[0] = word-b[j].frac;
            point->key[1] = word;
            point->sign = b[j].sign;
            signed_count += point->sign;
            signed_constant -= point->sign*(b[j].whole+(word < b[j].frac));
            insert(point, j+1, 0, width, shift);
            insert(point, j+1, 1, width, shift);
            ++j;
        }
        stats->pairs += j;
        uint64_t word = phase(sa, base+i);
        uint32_t part = signed_count*(UNIT-a[i].whole-(word < a[i].frac))+signed_constant;
        part += carry(word-a[i].frac, 0, width, shift, stats);
        part -= carry(word, 1, width, shift, stats);
        answer += a[i].sign*part;
    }
    return answer & MOD_MASK;
}

static uint32_t direct(uint32_t slot, uint32_t na, uint32_t nb, Seed sa, Seed sb) {
    uint32_t sum = 0;
    uint64_t base = (uint64_t)slot << 36;
    for (uint32_t i = 0; i < na; ++i) {
        for (uint32_t j = 0; j < nb; ++j) {
            Entry a = left_list[i], b = right_list[j];
            Wide combined = value(a)+value(b);
            if (combined > cutoff)
                continue;
            uint64_t offset = phase(sa, base+i)+phase(sb, base+j);
            Wide raw = ((Wide)UNIT << 64)-combined+offset;
            sum += a.sign*b.sign*(uint32_t)(raw >> 64);
        }
    }
    return sum & MOD_MASK;
}

static void verify(void) {
    Stats stats = {0};
    for (uint32_t i = 0; i < 512; ++i) {
        uint32_t na = 1+synthetic_word()%128, nb = 1+synthetic_word()%na;
        Seed sa = {synthetic_wide(), synthetic_wide()};
        Seed sb = {synthetic_wide(), synthetic_wide()};
        make_list(left_list, na);
        make_list(right_list, nb);
        if (i % 4 == 0) {
            /* Include exact threshold and carry equality controls. */
            sa = (Seed){0, (Wide)1 << 127};
            sb = sa;
            if (na > 1)
                left_list[na-1] = (Entry){(uint64_t)cutoff, UNIT-1, 1};
        }
        uint32_t result = evaluate(i, left_list, na, sa, right_list, nb, sb, &stats);
        assert(result == direct(i, na, nb, sa, sb));
    }
    assert(stats.ties > 0);
    printf("controls=512 contributing=%" PRIu64 " ties=%" PRIu64 "\n", stats.pairs, stats.ties);
}

static void run(uint32_t slots, uint32_t count) {
    Seed sa = {synthetic_wide(), synthetic_wide()};
    Seed sb = {synthetic_wide(), synthetic_wide()};
    Stats stats = {0};
    uint32_t checksum = 0, root = 0;
    clock_t start = clock();
    for (uint32_t i = 0; i < slots; ++i) {
        make_list(left_list, count);
        make_list(right_list, count);
        scores[i] = evaluate(i, left_list, count, sa, right_list, count, sb, &stats);
        uint32_t sign = ((i*8343u+465u) & WIDTH) < 16384 ? 1 : UINT32_MAX;
        root += sign*scores[i];
        checksum ^= scores[i] + 31*checksum;
    }
    double seconds = (double)(clock()-start)/CLOCKS_PER_SEC;
    uint32_t admit = ((root+UNIT/2) >> 24) & 1;
    printf("size=%u slots=%u inputs=%" PRIu64 " pairs=%" PRIu64 " visits=%" PRIu64
           " cpu=%.6f checksum=%08x root=%u admission=%u\n",
           count, slots, (uint64_t)slots*2*count, stats.pairs, stats.visits, seconds,
           checksum, root & MOD_MASK, admit);
}

int main(int argc, char **argv) {
    verify();
    if (argc == 2 && strcmp(argv[1], "--row") == 0) {
        run(WIDTH, 2340);
    } else {
        assert(argc == 1);
        for (uint32_t n = 32; n <= MAX_COUNT; n *= 8)
            run(524288/n, n);
    }
    return 0;
}

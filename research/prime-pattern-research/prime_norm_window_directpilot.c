/* Direct record and byte-flag measurements, with a packed progression oracle. */
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { RUNS = 5, BINS = 6, CAPACITY = 130000, SEED = 1<<14,
       WINDOW = 1<<19, MAX_FLAGS = 1<<25, TILE = 4<<20, SMALL_BINS = 3 };

typedef struct {
    uint32_t p, offset;
} Record;

_Static_assert(sizeof(Record) == 8, "Direct records must use eight bytes");

typedef struct {
    int first, end, visits;
    uint64_t time[RUNS], hits[RUNS];
} Bin;

typedef struct {
    uint64_t skipped, reactivated, wrong, duplicate, visits, marks;
} Counts;

static unsigned char composite[SEED], scratch[WINDOW];
static Record records[CAPACITY];
static uint32_t origin[CAPACITY];
static uint64_t expanded[256];

static uint64_t cpu_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t)) abort();
    return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;
}

static uint64_t seed = UINT64_C(0x9e3779b97f4a7c15);

static uint32_t residue(uint32_t prime) {
    uint64_t x = prime+seed;
    x = (x ^ (x >> 30))*UINT64_C(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27))*UINT64_C(0x94d049bb133111eb);
    return (x ^ (x >> 31))%prime;
}

static void prepare(void) {
    for (uint32_t p = 2; p*p < SEED; ++p) {
        if (composite[p]) continue;
        for (uint32_t n = p*p; n < SEED; n += p) composite[n] = 1;
    }
    for (unsigned k = 0; k < 256; ++k) {
        unsigned char bytes[8];
        for (int j = 0; j < 8; ++j) bytes[j] = (k>>j)&1;
        memcpy(&expanded[k], bytes, 8);
    }
}

static int append(int used, uint32_t low, uint32_t high, int count) {
    assert(high > low && high-low <= WINDOW && high <= 1u<<27);
    memset(scratch, 0, high-low);
    for (uint32_t p = 2; p*p < high; ++p) {
        if (composite[p]) continue;
        uint32_t n = ((low+p-1)/p)*p;
        if (n < p*p) n = p*p;
        for (; n < high; n += p) scratch[n-low] = 1;
    }
    int first = used;
    for (uint32_t p = low; p < high; ++p) {
        if (scratch[p-low]) continue;
        assert(p > 13 && used < CAPACITY && (!used || p > records[used-1].p));
        records[used] = (Record){p, residue(p)};
        ++used;
        if (used-first == count) break;
    }
    assert(count < 0 || used-first == count);
    return used;
}

static int groups(Bin *bins, uint32_t length, uint32_t limit, int sample) {
    /* The first two samples keep the original windows. The four cache
       boundary samples use separate windows with starts given in KiB. */
    static const uint32_t starts[BINS][3] = {
        {0, 0, 0}, {16, 32, 48}, {128, 384, 768}, {1536, 4096, 6144},
        {9216, 12800, 18432}, {24576, 49152, 77824}
    };
    uint32_t edges[] = {17, 1024, 1<<16, 1<<20, 1<<23, length, limit};
    const int sizes[] = {0, 64, 1024, 8192, 16384, 16384};
    int used = 0;
    for (int k = 0; k < BINS; ++k) {
        bins[k].first = used;
        uint32_t low = edges[k], high = edges[k+1];
        if (k == 0) {
            used = append(used, 17, 73, -1);
            used = append(used, 73, 257, -1);
            used = append(used, 257, 1024, -1);
        } else if (sample >= 2) {
            uint32_t width = 32*sizes[k];
            for (int h = 0; h < 3; ++h) {
                uint32_t start = starts[k][h]*1024+(sample-2)*width;
                assert(start >= low && start+width <= high);
                used = append(used, start, start+width, sizes[k]);
            }
        } else if (low < high) {
            uint32_t mid = low;
            while ((uint64_t)mid*mid < (uint64_t)low*high) mid += 1024;
            uint32_t width = 32*sizes[k];
            assert(low+2*width <= mid && mid+2*width <= high-2*width);
            low += sample*width;
            mid += sample*width;
            high -= sample*width;
            used = append(used, low, low+width, sizes[k]);
            used = append(used, mid, mid+width, sizes[k]);
            used = append(used, high-width, high, sizes[k]);
        }
        bins[k].end = used;
    }
    if (limit > length) {
        uint32_t offsets[] = {0, length-1, length, 3*length, 3*length+1};
        for (int j = 0; j < 5; ++j) {
            Record *rec = &records[used-1-j];
            assert(offsets[j] < rec->p);
            rec->offset = offsets[j];
        }
    }
    for (int j = 0; j < used; ++j) origin[j] = records[j].offset;
    return used;
}

static void mark(Record *list, int n, unsigned char *flags, uint32_t length) {
    for (int j = 0; j < n; ++j) {
        uint32_t i = list[j].offset;
        for (; i < length; i += list[j].p) flags[i] = 1;
        list[j].offset = i-length;
    }
}

static void timed_mark(Bin *bin, int run, unsigned char *flags, uint32_t length) {
    if (bin->first == bin->end) return;
    uint64_t start = cpu_ns();
    mark(records+bin->first, bin->end-bin->first, flags, length);
    uint64_t elapsed = cpu_ns()-start;
    if (run < RUNS) bin->time[run] += elapsed;
}

static void small_tiles(Bin *bins, unsigned char *flags, uint64_t base,
                        uint32_t length, int run, Counts *counts) {
    int n = bins[SMALL_BINS-1].end;
    assert(records[n-1].p < (1u<<20) && records[n].p >= (1u<<20));
    for (uint32_t begin = 0; begin < length; begin += TILE) {
        uint32_t width = length-begin < TILE ? length-begin : TILE;
        for (int k = 0; k < SMALL_BINS; ++k)
            timed_mark(bins+k, run, flags+begin, width);
        if (begin+width == length) break;  /* The full-segment oracle checks this end. */
        uint64_t stop = base+begin+width;
        for (int j = 0; j < n; ++j) {
            uint32_t p = records[j].p;
            assert(records[j].offset == (origin[j]+p-stop%p)%p);
        }
        counts->visits += n;
    }
}

static uint64_t verify(const Bin *bin, uint64_t base, uint32_t length, uint32_t full,
                       unsigned char *packed, Counts *counts) {
    uint64_t total = 0;
    for (int j = bin->first; j < bin->end; ++j) {
        uint32_t p = records[j].p;
        uint64_t start = origin[j];
        if (base > start) start += ((base-start+p-1)/p)*p;
        assert(base <= start && start < base+p);
        uint64_t stop = base+length;
        uint64_t hits = start < stop ? 1+(stop-1-start)/p : 0;
        uint64_t next = start+hits*p-stop;
        assert(next < p && records[j].offset == next);
        if (!hits) {
            ++counts->skipped;
            counts->wrong += next != start-base;
        } else if (base && start+full < base+p) {
            /* The previous strike lay strictly before the preceding segment. */
            ++counts->reactivated;
        }
        for (uint64_t n = 0; n < hits; ++n) {
            uint32_t i = start+n*p-base;
            packed[i>>3] |= 1u<<(i&7);
        }
        total += hits;
    }
    counts->visits += bin->end-bin->first;
    counts->marks += total;
    return total;
}

static void check_flags(const unsigned char *flags, const unsigned char *packed,
                        uint32_t length) {
    uint32_t i = 0;
    for (; i+8 <= length; i += 8) {
        uint64_t got;
        memcpy(&got, flags+i, 8);
        assert(got == expanded[packed[i>>3]]);
    }
    for (; i < length; ++i) assert(flags[i] == ((packed[i>>3]>>(i&7))&1));
}

static void sort(double *items) {
    for (int j = 1; j < RUNS; ++j) {
        double tmp = items[j];
        int index = j;
        while (index && items[index-1] > tmp) {
            items[index] = items[index-1];
            --index;
        }
        items[index] = tmp;
    }
}

static void report(const char *name, const Bin *bin) {
    int n = bin->visits;
    if (!n) return;
    uint64_t marks = 0, time = 0;
    int misses = 0;
    double ratios[RUNS], mark_rate[RUNS];
    for (int j = 0; j < RUNS; ++j) {
        ratios[j] = bin->time[j]/(8.*n+1.5*bin->hits[j]);
        mark_rate[j] = ((double)bin->time[j]-8.*n)/bin->hits[j];
        misses += ratios[j] > 1;
        marks += bin->hits[j];
        time += bin->time[j];
    }
    sort(ratios);
    sort(mark_rate);
    printf("%-9s %7d %10" PRIu64 " %10" PRIu64 " %5.3f %5.3f %5.3f %d %6.3f\n",
           name, n, marks, time, ratios[0], ratios[2], ratios[4], misses, mark_rate[2]);
}

static void trial(uint32_t full, uint32_t limit, unsigned char *flags,
                  unsigned char *packed, int sample, int tiled) {
    const char *names[] = {"17-1K", "1K-64K", "64K-1M", "1M-8M", "8M-S", "S-D"};
    assert(full <= MAX_FLAGS && full%65536 == 0);
    Bin bins[BINS] = {0}, aggregate = {0};
    Counts counts = {0};
    int used = groups(bins, full, limit, sample);
    int first_whole = tiled ? SMALL_BINS : 0;
    for (int k = 0; k < BINS; ++k) {
        int times = k < first_whole ? (full+TILE-1)/TILE : 1;
        bins[k].visits = times*(bins[k].end-bins[k].first);
        aggregate.visits += bins[k].visits;
    }
    double clear_scan[RUNS];
    memset(flags, 0, full);
    for (int run = 0; run <= RUNS; ++run) {
        uint32_t length = run < RUNS ? full : 65533;
        uint64_t start = cpu_ns();
        memset(flags, 0, length);
        uint64_t clear = cpu_ns()-start;
        if (tiled) small_tiles(bins, flags, (uint64_t)run*full, length, run, &counts);
        for (int k = first_whole; k < BINS; ++k) timed_mark(bins+k, run, flags, length);
        start = cpu_ns();
        uint32_t distinct = 0;
        for (uint32_t i = 0; i < length; ++i) distinct += flags[i];
        uint64_t scan = cpu_ns()-start;
        if (run < RUNS) clear_scan[run] = (double)(clear+scan)/length;
        memset(packed, 0, (length+7)/8);
        uint64_t total = 0;
        for (int k = 0; k < BINS; ++k) {
            uint64_t hits = verify(bins+k, (uint64_t)run*full, length, full, packed, &counts);
            if (run < RUNS) {
                bins[k].hits[run] = hits;
                aggregate.time[run] += bins[k].time[run];
            }
            total += hits;
        }
        if (run < RUNS) aggregate.hits[run] = total;
        assert(total >= distinct);
        counts.duplicate += total-distinct;
        check_flags(flags, packed, length);
    }
    assert(counts.visits == (uint64_t)RUNS*aggregate.visits+used);
    assert(counts.duplicate > 0);
    if (limit > full) assert(counts.skipped && counts.reactivated && counts.wrong);
    if (sample < 2)
        printf("S=%d D=%d ", __builtin_ctz(full), __builtin_ctz(limit));
    else
        printf("sample=%d S_MiB=%u D_MiB=%u ", sample-2, full>>20, limit>>20);
    printf("records=%d checked=%" PRIu64 " marks=%" PRIu64
           " duplicate=%" PRIu64 " skips=%" PRIu64 " returns=%" PRIu64
           " stale=%" PRIu64 "\n", used, counts.visits, counts.marks,
           counts.duplicate, counts.skipped, counts.reactivated, counts.wrong);
    puts("bin        visits  marks(5)   time_ns(5)   min   med   max >1 mark_ns_after_8");
    for (int k = 0; k < BINS; ++k) report(names[k], bins+k);
    report("all", &aggregate);
    sort(clear_scan);
    printf("clear_scan_ns %.4f %.4f %.4f\n", clear_scan[0], clear_scan[2], clear_scan[4]);
}

int main(int argc, char **argv) {
    int second = argc == 2 && strcmp(argv[1], "--confirm") == 0;
    int boundary = argc == 2 && strcmp(argv[1], "--boundary") == 0;
    int tiled = argc == 2 && strcmp(argv[1], "--tiled") == 0;
    if (argc != 1 && !second && !boundary && !tiled) return 2;
    size_t capacity = boundary || tiled ? 22u<<20 : MAX_FLAGS;
    unsigned char *flags = malloc(capacity), *packed = malloc(capacity/8);
    assert(flags && packed);
    prepare();
    if (boundary || tiled) {
        const uint32_t sizes[] = {20, 22, 22, 20};
        if (tiled) seed ^= UINT64_C(0x6a09e667f3bcc909);
        for (int j = 0; j < 4; ++j) {
            seed += UINT64_C(0xd1342543de82ef95);
            uint32_t full = sizes[j]<<20;
            trial(full, 4*full, flags, packed, j+2, tiled);
        }
    } else {
        if (second) seed ^= UINT64_C(0xb5ad4eceda1ce2a9);
        for (int j = 0; j < 3; ++j) {
            int s = second ? 25-j : 23+j;
            trial(1u<<s, 1u<<(s == 23 ? s : s+2), flags, packed, second, 0);
        }
    }
    free(packed);
    free(flags);
    return 0;
}

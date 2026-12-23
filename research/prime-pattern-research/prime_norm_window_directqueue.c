/* Paired direct/queue pilot on common sampled strike progressions. */
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint32_t U32;
typedef uint64_t U64;
enum { MIB = 1<<20, SPAN = 120*MIB, OLD = 8*MIB, LARGE = 20*MIB,
       TILE = 4*MIB, SLICE = 1<<16, RING = 1<<18, START = RING-7,
       EVENTS = 84, BLOCKS = 52000, DIRECT = 200000, MAX_PRIMES = 2*MIB,
       CHUNK = 1<<17, PASSES = 3 };
static const U64 ROOT = UINT64_C(14446490412);
enum { BINS = 8, OLD_BINS = 4, LARGE_BINS = 6 };
static const U64 bounds[BINS] = {1024, SLICE, MIB, OLD, LARGE, 4*LARGE,
                               1u<<30, UINT64_C(14446490412)};
typedef struct { U64 primes; double harmonic; } Exposure;
static Exposure weights[BINS];
static const unsigned char residues[] = {1, 7, 11, 13, 17, 19, 23, 29};
static unsigned char index30[30], composite[CHUNK], scratch[CHUNK];
static U32 codes[MAX_PRIMES], count, upper_count;

typedef struct { unsigned char data[6]; } Event;
typedef struct { U32 next, used; Event items[EVENTS]; } Block;
typedef struct { U32 head, tail; } Bucket;
typedef struct { U32 prime, offset; } Record;
_Static_assert(sizeof(Event) == 6 && sizeof(Block) == 512, "event block layout");
_Static_assert(sizeof(Record) == 8, "direct record layout");
static Block pool[BLOCKS+1];
static Bucket buckets[RING];
static Record records[DIRECT];
static U32 free_head, allocated;
static unsigned char *flags, *packed, *reference;

typedef struct {
    U64 seed;
    U32 extent;
    int clipped;
    U64 direct_hits[2], total_hits, surviving;
    U32 last[BINS];
    U64 marks[BINS];
} Input;

typedef struct {
    U64 setup, direct, queue, scan, total;
    U64 visits, queued, wraps, recycled, dropped, skips;
    U64 bins[LARGE_BINS];
    U32 peak;
} Run;

static U64 clock_ns(void) {
    struct timespec now;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &now)) abort();
    return (U64)now.tv_sec*1000000000+now.tv_nsec;
}

static U64 decode(U32 code) {
    return (U64)(code>>3)*30+residues[code&7];
}

static void add_prime(U64 p) {
    U64 code = 8*(p/30)+index30[p%30];
    assert(code <= UINT32_MAX && decode((U32)code) == p);
    assert(count < MAX_PRIMES && (!count || codes[count-1] < code));
    codes[count++] = (U32)code;
    upper_count += p > (1u<<30);
}

static void seed_sieve(void) {
    for (U32 j = 0; j < 8; ++j) index30[residues[j]] = (unsigned char)j;
    for (U32 p = 2; p*p < CHUNK; ++p) {
        if (composite[p]) continue;
        for (U32 m = p*p; m < CHUNK; m += p) composite[m] = 1;
    }
}

/* Prime counts and reciprocal sums at the integer quotients of n. */
static Exposure quotients(U64 n) {
    U32 root = (U32)sqrt((double)n);
    assert((U64)root*root <= n && (U64)(root+1)*(root+1) > n && root < CHUNK);
    Exposure *low = calloc(root+1, sizeof(Exposure));
    Exposure *high = calloc(root+1, sizeof(Exposure));
    assert(low && high);
    for (U32 i = 1; i <= root; ++i) {
        low[i].primes = i-1;
        if (i > 1) low[i].harmonic = low[i-1].harmonic+1./i;
        U64 x = n/i;
        double z = 1./x;
        high[i].primes = x-1;
        high[i].harmonic = log((double)x)+.57721566490153286-1
                            +z/2-z*z/12+z*z*z*z/120;
    }
    for (U32 p = 2; p <= root; ++p) {
        if (composite[p]) continue;
        Exposure prior = low[p-1];
        U64 square = (U64)p*p;
        for (U32 i = 1; i <= root && i*square <= n; ++i) {
            U64 k = (U64)i*p;
            Exposure rhs = k <= root ? high[k] : low[n/k];
            high[i].primes -= rhs.primes-prior.primes;
            high[i].harmonic -= (rhs.harmonic-prior.harmonic)/p;
        }
        for (U32 x = root; x >= square; --x) {
            low[x].primes -= low[x/p].primes-prior.primes;
            low[x].harmonic -= (low[x/p].harmonic-prior.harmonic)/p;
        }
    }
    Exposure result = high[1];
    free(low);
    free(high);
    return result;
}

static void exposures(void) {
    Exposure prev = {0};
    for (int p = 2; p <= 13; ++p) {
        if (composite[p]) continue;
        ++prev.primes;
        prev.harmonic += 1./p;
    }
    for (int b = 0; b < BINS; ++b) {
        Exposure next = quotients(bounds[b]);
        weights[b] = (Exposure){next.primes-prev.primes, next.harmonic-prev.harmonic};
        if (b < 2) {
            Exposure exact = {0};
            for (U32 p = 2; p <= bounds[b]; ++p) {
                if (composite[p]) continue;
                ++exact.primes;
                exact.harmonic += 1./p;
            }
            assert(next.primes == exact.primes && fabs(next.harmonic-exact.harmonic) < 1e-10);
        }
        if (bounds[b] == MIB) assert(next.primes == 82025);
        if (bounds[b] == OLD) assert(next.primes == 564163);
        printf("weight %d %" PRIu64 " %.10f\n", b, weights[b].primes, weights[b].harmonic);
        prev = next;
    }
}

static void window(U64 low, U64 high) {
    assert(low >= SLICE && high <= ROOT+1);
    while (low < high) {
        U64 end = high-low > CHUNK ? low+CHUNK : high;
        memset(scratch, 0, end-low);
        for (U64 p = 2; p*p < end; ++p) {
            if (composite[p]) continue;
            U64 first = ((low+p-1)/p)*p;
            if (first < p*p) first = p*p;
            for (U64 k = first; k < end; k += p) scratch[k-low] = 1;
        }
        for (U64 p = low; p < end; ++p)
            if (!scratch[p-low]) add_prime(p);
        low = end;
    }
}

static void sample(int confirmation) {
    count = upper_count = 0;
    U32 ordinal = 0;
    for (U32 p = 17; p < SLICE; ++p) {
        if (composite[p]) continue;
        if (ordinal%32 == (confirmation ? 18u : 3u)) add_prime(p);
        ++ordinal;
    }
    for (U32 bits = 16; bits < 30; ++bits) {
        U32 slab = 1u<<(bits-3), width = slab/32;
        for (U32 j = 0; j < 8; ++j) {
            U32 low = (1u<<bits)+j*slab+(confirmation ? 24 : 7)*width;
            window(low, low+width);
        }
    }
    U64 ends[] = {UINT64_C(1)<<31, UINT64_C(1)<<32, UINT64_C(1)<<33, ROOT+1};
    for (U32 k = 0; k < 4; ++k) {
        U64 high = ends[k]-(confirmation ? 0 : SLICE);
        window(high-SLICE, high);
    }
    /* Low-prime targets span only the current extent plus 2^30.
       Each remaining event can introduce at most one extra tail. */
    U32 bound = (count+EVENTS-1)/EVENTS+(SPAN>>16)+(1<<14)+upper_count+2;
    assert(bound <= BLOCKS && ROOT/SLICE+1 < RING);
    printf("sample %d primes %u high %u pool_bound %u\n", confirmation, count, upper_count, bound);
}

static U64 origin(U64 p, const Input *in) {
    if (in->clipped && p > in->extent+1) {
        U64 edges[] = {0, 1, SLICE-1, SLICE, OLD-1, OLD, LARGE-1, LARGE,
                       in->extent-1, in->extent, in->extent+1, p-1};
        return edges[p%13-1];
    }
    U64 x = p+in->seed;
    x = (x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x = (x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return ((__uint128_t)(x^(x>>31))*p)>>64;
}

static void truth(Input *in) {
    memset(reference, 0, (in->extent+7)/8);
    int b = 0;
    for (U32 i = 0; i < count; ++i) {
        U64 p = decode(codes[i]), r = origin(p, in);
        while (p > bounds[b]) ++b;
        in->last[b] = i+1;
        if (r >= in->extent) continue;
        U64 hits = 1+(in->extent-1-r)/p;
        in->marks[b] += hits;
        in->total_hits += hits;
        if (p < OLD) in->direct_hits[0] += hits;
        if (p < 4*LARGE) in->direct_hits[1] += hits;
        for (U64 h = 0; h < hits; ++h) {
            U32 pos = (U32)(r+h*p);
            reference[pos>>3] |= 1u<<(pos&7);
        }
    }
    in->surviving = in->extent;
    for (U32 j = 0; j < (in->extent+7)/8; ++j)
        in->surviving -= __builtin_popcount(reference[j]);
}

static U32 new_block(Run *run) {
    U32 index;
    if (free_head) {
        index = free_head;
        free_head = pool[index].next;
        ++run->recycled;
    } else {
        index = ++allocated;
        assert(index <= BLOCKS);
    }
    pool[index].next = pool[index].used = 0;
    return index;
}

static void push(U32 tick, U32 code, U32 offset, Run *run) {
    Bucket *bucket = buckets+(tick&(RING-1));
    if (!bucket->tail || pool[bucket->tail].used == EVENTS) {
        U32 next = new_block(run);
        if (bucket->tail) pool[bucket->tail].next = next;
        else bucket->head = next;
        bucket->tail = next;
    }
    Block *block = pool+bucket->tail;
    Event *event = block->items+block->used++;
    uint16_t local = offset&(SLICE-1);
    memcpy(event->data, &local, sizeof(local));
    memcpy(event->data+2, &code, sizeof(code));
}

static U64 extract(const Event *event, U32 *code) {
    uint16_t local;
    memcpy(&local, event->data, sizeof(local));
    memcpy(code, event->data+2, sizeof(*code));
    return local;
}

static U32 initialize(U32 limit, const Input *in, Run *run) {
    U32 n = 0;
    allocated = free_head = 0;
    memset(buckets, 0, sizeof(buckets));
    for (U32 j = 0; j < count; ++j) {
        U64 p = decode(codes[j]), r = origin(p, in);
        if (p < limit) {
            assert(n < DIRECT);
            records[n++] = (Record){(U32)p, (U32)r};
        } else if (!in->clipped || r < in->extent) {
            U32 tick = START+(U32)(r>>16);
            run->wraps += tick >= RING;
            push(tick, codes[j], (U32)r, run);
        } else {
            ++run->dropped;
        }
    }
    return n;
}

static void direct(U32 first, U32 end, unsigned char *out, U32 length, Run *run) {
    run->visits += end-first;
    for (U32 j = first; j < end; ++j) {
        U32 pos = records[j].offset;
        run->skips += pos >= length;
        for (; pos < length; pos += records[j].prime) out[pos] = 1;
        records[j].offset = pos-length;
    }
}

static void drain(U32 base, U32 length, unsigned char *out, const Input *in, Run *run) {
    for (U32 slice = 0; slice < length; slice += SLICE) {
        U32 tick = START+((base+slice)>>16);
        Bucket *bucket = buckets+(tick&(RING-1));
        U32 index = bucket->head;
        bucket->head = bucket->tail = 0;
        while (index) {
            Block *block = pool+index;
            run->queued += block->used;
            for (U32 j = 0; j < block->used; ++j) {
                U32 code;
                U64 local = extract(block->items+j, &code);
                assert(slice+local < length);
                out[slice+local] = 1;
                U64 next = local+decode(code);
                if (in->clipped && base+slice+next >= in->extent) {
                    ++run->dropped;
                    continue;
                }
                U32 due = tick+(U32)(next>>16);
                assert(due > tick && due-tick < RING);
                run->wraps += due/RING != tick/RING;
                push(due, code, (U32)next, run);
            }
            U32 next_block = block->next;
            block->next = free_head;
            free_head = index;
            index = next_block;
        }
    }
}

static void compress(const unsigned char *src, U32 base, U32 length) {
    assert(!(base&7));
    U32 j = 0;
    for (; j+8 <= length; j += 8) {
        U64 bytes;
        memcpy(&bytes, src+j, 8);
        packed[(base+j)>>3] = (bytes*UINT64_C(0x0102040810204080))>>56;
    }
    if (j < length) {
        unsigned char bits = 0;
        for (U32 k = j; k < length; ++k) bits |= src[k]<<(k-j);
        packed[(base+j)>>3] = bits;
    }
}

static void validate(const Input *in, U32 n, int large, const Run *run) {
    assert(memcmp(reference, packed, (in->extent+7)/8) == 0);
    assert(run->queued == in->total_hits-in->direct_hits[large]);
    assert(run->wraps);
    if (!in->clipped) assert(run->recycled);
    if (large) assert(run->skips);
    for (U32 i = 0; i < n; ++i) {
        U32 p = records[i].prime;
        assert(p == decode(codes[i]));
        assert(records[i].offset == (origin(p, in)+p-in->extent%p)%p);
    }
    U64 live = 0, checksum = 0, expected = 0;
    U32 now = START+in->extent/SLICE;
    for (U32 ahead = 0; ahead < RING; ++ahead) {
        U32 slot = (now+ahead)&(RING-1);
        for (U32 i = buckets[slot].head; i; i = pool[i].next) {
            for (U32 j = 0; j < pool[i].used; ++j) {
                U32 code;
                U64 local = extract(pool[i].items+j, &code);
                U64 p = decode(code), relative = (U64)ahead*SLICE+local;
                assert(!in->clipped && relative == (origin(p, in)+p-in->extent%p)%p);
                checksum += (U64)code*code;
                ++live;
            }
        }
    }
    if (in->clipped) {
        assert(live == 0 && run->dropped == count-n);
    } else {
        for (U32 j = n; j < count; ++j) expected += (U64)codes[j]*codes[j];
        assert(live == count-n && expected == checksum);
    }
}

static void mark_bin(const Input *in, int b, unsigned char *out, U32 length, Run *run) {
    U32 first = b == 0 ? 0 : in->last[b-1];
    U64 time = clock_ns();
    direct(first, in->last[b], out, length, run);
    U64 spent = clock_ns()-time;
    run->bins[b] += spent;
    run->direct += spent;
}

static void matched(const Input *in, int large, int direction, U32 base,
                    U32 length, U32 width, Run *run) {
    int last = large ? LARGE_BINS : OLD_BINS;
    if (direction < 0)
        for (int b = last-1; b >= 3; --b) mark_bin(in, b, flags, length, run);
    for (U32 offset = 0; offset < length; offset += width) {
        for (int j = 0; j < 3; ++j)
            mark_bin(in, direction > 0 ? j : 2-j, flags+offset, width, run);
    }
    if (direction > 0)
        for (int b = 3; b < last; ++b) mark_bin(in, b, flags, length, run);
    U64 time = clock_ns();
    drain(base, length, flags, in, run);
    run->queue += clock_ns()-time;
    time = clock_ns();
    compress(flags, base, length);
    run->scan += clock_ns()-time;
}

static Run execute(const Input *in, int large, int direction) {
    Run run = {0};
    U32 segment = large ? LARGE : OLD, width = large ? TILE : OLD;
    U64 begin = clock_ns();
    U32 n = initialize(large ? 4*LARGE : OLD, in, &run);
    U32 small = n;
    if (large) {
        small = 0;
        while (small < n && records[small].prime < MIB) ++small;
    }
    run.setup = clock_ns()-begin;
    for (U32 base = 0; base < in->extent; base += segment) {
        U32 length = in->extent-base < segment ? in->extent-base : segment;
        U64 time = clock_ns();
        memset(flags, 0, length);
        run.scan += clock_ns()-time;
        if (direction) {
            assert(length == segment && length%width == 0);
            matched(in, large, direction, base, length, width, &run);
            continue;
        }
        time = clock_ns();
        direct(small, n, flags, length, &run);
        run.direct += clock_ns()-time;
        for (U32 offset = 0; offset < length; offset += width) {
            U32 piece = length-offset < width ? length-offset : width;
            time = clock_ns();
            direct(0, small, flags+offset, piece, &run);
            run.direct += clock_ns()-time;
            time = clock_ns();
            drain(base+offset, piece, flags+offset, in, &run);
            run.queue += clock_ns()-time;
            time = clock_ns();
            compress(flags+offset, base+offset, piece);
            run.scan += clock_ns()-time;
        }
    }
    run.total = clock_ns()-begin;
    run.peak = allocated;
    validate(in, n, large, &run);
    return run;
}

static void report(const Input *in, int large, int pass, Run run) {
    double direct_budget = 8.*run.visits+1.5*in->direct_hits[large];
    double queue_budget = 40.*run.queued;
    double slices = 10000.*((in->extent+SLICE-1)/SLICE);
    printf("pass %d MiB %u setup %.3f direct %.3f queue %.3f scan %.3f total %.3f "
           "ratios %.4f %.4f %.4f %.4f %.4f ns_queue %.3f\n",
           pass, large ? 20 : 8, run.setup/1e6, run.direct/1e6, run.queue/1e6,
           run.scan/1e6, run.total/1e6, run.setup/(1000.*count), run.direct/direct_budget,
           run.queue/(queue_budget+slices), run.queue/queue_budget, run.scan/(3.*in->extent),
           (double)run.queue/run.queued);
    if (!pass) {
        printf("visits %" PRIu64 " skips %" PRIu64 " direct_marks %" PRIu64
               " queue_marks %" PRIu64 " wraps %" PRIu64 " reuses %" PRIu64 " blocks %u\n",
               run.visits, run.skips, in->direct_hits[large], run.queued, run.wraps,
               run.recycled, run.peak);
    }
}

static double median(double a, double b, double c) {
    if (a > b) return median(b, a, c);
    return c < a ? a : c < b ? c : b;
}

#define MID(array, field) median((array)[0].field, (array)[1].field, (array)[2].field)

static void standardize(const Input *in, Run trials[2][PASSES]) {
    double score[2] = {0}, rate[2], mass[2] = {0};
    for (int large = 0; large < 2; ++large) {
        Run *row = trials[large];
        int last = large ? LARGE_BINS : OLD_BINS;
        U64 checked = 0;
        double ratio_max = 0;
        for (int b = 0; b < last; ++b) {
            U32 width = large ? (b < 3 ? TILE : LARGE) : OLD;
            U32 n = in->last[b]-(b ? in->last[b-1] : 0);
            U64 visits = n*(SPAN/width);
            double cost = MID(row, bins[b]);
            double ratio = cost/(8.*visits+1.5*in->marks[b]);
            double full = 8.*weights[b].primes/width+1.5*weights[b].harmonic;
            checked += visits;
            score[large] += ratio*full;
            if (ratio > ratio_max) ratio_max = ratio;
            printf("bin %d %d visits %" PRIu64 " marks %" PRIu64 " ns %.0f ratio %.5f full %.6f\n",
                   large, b, visits, in->marks[b], cost, ratio, ratio*full);
        }
        assert(checked == row[0].visits);
        for (int b = last; b < BINS; ++b) mass[large] += weights[b].harmonic;
        rate[large] = MID(row, queue)/row[0].queued;
        printf("plan %d med_setup %.3f direct %.3f queue %.3f scan %.3f total %.3f "
               "maxbin %.4f direct_ns %.6f scan_ns %.6f queue_rate %.6f queue_mass %.8f\n",
               large, MID(row, setup)/1e6, MID(row, direct)/1e6, MID(row, queue)/1e6,
               MID(row, scan)/1e6, MID(row, total)/1e6, ratio_max, score[large],
               MID(row, scan)/SPAN, rate[large], mass[large]);
        score[large] += MID(row, scan)/SPAN;
    }
    double extra = score[1]-score[0], saving = mass[0]-mass[1];
    double pooled = (MID(trials[0], queue)+MID(trials[1], queue))/
                    (trials[0][0].queued+trials[1][0].queued);
    printf("normalized break_even %.6f separate %.6f pooled_price %.6f pooled %.6f old40 %.6f\n",
           extra/saving, extra+rate[1]*mass[1]-rate[0]*mass[0], pooled,
           extra-pooled*saving, extra-40*saving);
}

int main(int argc, char **argv) {
    int control = argc == 2 && strcmp(argv[1], "--control") == 0;
    if (argc != 1 && !control) return 2;
    U64 begin = clock_ns();
    flags = calloc(LARGE, 1);
    packed = calloc(SPAN/8, 1);
    reference = calloc(SPAN/8, 1);
    assert(flags && packed && reference);
    seed_sieve();
    printf("allocation and seed ms %.3f\n", (clock_ns()-begin)/1e6);
    if (control) exposures();
    for (int second = 0; second < 2; ++second) {
        begin = clock_ns();
        sample(second);
        printf("prime generation ms %.3f\n", (clock_ns()-begin)/1e6);
        Input in = {.seed=second ? 412017 : 921041, .extent=SPAN};
        truth(&in);
        printf("full marks %" PRIu64 " survivors %" PRIu64 "\n", in.total_hits, in.surviving);
        if (control) {
            for (int b = 0; b < BINS; ++b)
                printf("stratum %d count %u marks %" PRIu64 "\n", b,
                       in.last[b]-(b ? in.last[b-1] : 0), in.marks[b]);
        }
        for (int k = 0; k <= control; ++k) {
            int direction = control ? (k ? -1 : 1) : 0;
            Run trials[2][PASSES];
            if (control) printf("direction %d\n", direction);
            for (int pass = 0; pass < PASSES; ++pass) {
                for (int order = 0; order < 2; ++order) {
                    int large = (pass+order+second)%2;
                    Run run = execute(&in, large, direction);
                    trials[large][pass] = run;
                    report(&in, large, pass, run);
                }
            }
            if (control) standardize(&in, trials);
        }
    }
    /* Reuse an evenly spaced small subset for clipped endpoint controls. */
    U32 subset = 0;
    for (U32 j = 0; j < count; j += 127) codes[subset++] = codes[j];
    count = subset;
    Input clipped = {.seed=902101, .extent=40*MIB+SLICE-3, .clipped=1};
    truth(&clipped);
    unsigned cases = 0;
    for (U32 j = 0; j < count; ++j) {
        U64 p = decode(codes[j]);
        if (p > 4*LARGE) cases |= 1u<<(p%13-1);
    }
    assert(cases == 4095 && (reference[0]&1));
    assert(reference[(clipped.extent-1)/8]&(1u<<((clipped.extent-1)%8)));
    for (int large = 0; large < 2; ++large) {
        Run run = execute(&clipped, large, 0);
        printf("clipped %u marks %" PRIu64 " drops %" PRIu64 " queue %" PRIu64 "\n",
               large ? 20 : 8, clipped.total_hits, run.dropped, run.queued);
    }
    free(reference);
    free(packed);
    free(flags);
    return 0;
}

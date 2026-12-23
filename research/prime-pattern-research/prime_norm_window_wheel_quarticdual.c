// Count both sign classes in the same short-period sieve.
#define QUARTICBATCH_LIBRARY
#define DENSE_PANEL
#define DENSE_RELEASES 1
#define DUAL_SIGNS
#include "prime_norm_window_wheel_quarticbatch.c"

static const int bases[] = {5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61};
enum { NUM_BASES = sizeof(bases)/sizeof(bases[0]) };
static int witness_count[NUM_BASES+1];
static unsigned char usable[NUM_BASES][60];

// N is 1 mod 4. Reciprocity reduces (b/N) to the character of N mod b.
// The signed exponent variable (-2)^a has period dividing b-1.
static void prepare_bases(int v, int s) {
    for (int k = 0; k < NUM_BASES; ++k) {
        int b = bases[k];
        int y = (int)power(b-2,FIRST,b);
        for (int j = 0; j < b-1; ++j) {
            int n = (y*y*(y*y+s*y+v)+1)%b;
            if (n < 0) n += b;
            usable[k][j] = power(n,b/2,b) == (unsigned)b-1;
            int x = (int)power(2,FIRST+j,b);
            int t = (j & 1) ? -s : s;
            int residue = (x*x*x*x+t*x*x*x+v*x*x+1)%b;
            int square = 0;
            for (int r = 0; r <= b/2; ++r) square |= (r*r-residue)%b == 0;
            assert(usable[k][j] == !square);
            y = ((b-2)*y)%b;
        }
    }
}

static int choose_base(int j) {
    for (int k = 0; k < NUM_BASES; ++k) {
        if (usable[k][j%(bases[k]-1)]) return k;
    }
    return NUM_BASES;
}

static void census(int row) {
    int v = multiplier[row], s = sign_row[row];
    int added = (v+s)%3 != 0;
    assert(!added || (v+s+1)%3 == 0);
    if (added) prepare_bases(v,s);
    printf("row %d %d",v,s);
    for (int first = 0; first < ends[0]; first += BIN) {
        int shallow = 0, deep = 0, eligible = 0, eligible_deep = 0;
        for (int j = first; j < first+BIN && j < width[row]; j += 64) {
            int word = j/64;
            uint64_t live = ~hit[0][row][word];
            if (width[row]-j < 64) live &= UINT64_MAX >> (64-width[row]+j);
            uint64_t next = live & ~hit[1][row][word] & ~hit[2][row][word];
            shallow += __builtin_popcountll(live);
            deep += __builtin_popcountll(next);
            if (added) {
                for (uint64_t bits = live; bits; bits &= bits-1) {
                    int i = __builtin_ctzll(bits);
                    int k = choose_base(j+i);
                    ++witness_count[k];
                    if (k == NUM_BASES) live &= ~(UINT64_C(1) << i);
                }
            }
            eligible += __builtin_popcountll(live);
            eligible_deep += __builtin_popcountll(live & next);
        }
        printf(" %d %d %d %d",shallow,deep,eligible,eligible_deep);
    }
    putchar('\n');
}

int main(void) {
    uint64_t start = now();
    init();
    sieve(UPPER);
    for (int row = 0; row < ROWS; ++row) census(row);
    printf("bases");
    for (int k = 0; k <= NUM_BASES; ++k) printf(" %d",witness_count[k]);
    printf("\nCensus seconds %.6f\n",(now()-start)/1.e9);
    return 0;
}

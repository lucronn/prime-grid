// Bit j of a 5,760-bit row corresponds to the j-th coprime column of width 30,030.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

using Word = std::uint64_t;
constexpr int words = 5760/64;

void write_hits(int step, int index, Word mask, Word centers, char kind) {
    while (mask) {
        int shift = __builtin_ctzll(mask);
        std::printf("%c %d %d %d\n", kind, step, 64*index+shift,
                    int((centers >> shift) & 1));
        mask &= mask-1;
    }
}

// Start with the six preceding primes. Check the six following primes
// without consulting the center bit until all twelve have passed.
void hidden(const std::vector<Word>& data, int step) {
    const int s = words*step;
    const int stop = int(data.size())-12*s;
    for (int i=0; i<stop; ++i) {
        auto p = data.data()+i;
        Word run = p[0] & p[s] & p[2*s] & p[3*s] & p[4*s] & p[5*s];
        if (!run) continue;
        run &= p[7*s] & p[8*s] & p[9*s] & p[10*s] & p[11*s] & p[12*s];
        if (run) write_hits(step, i, run, p[6*s], 'H');
    }
}

// Independent traversal from the last position. Test the five terms
// at multiples of three first, then the two interleaved progressions.
void complete(const std::vector<Word>& data, int step) {
    const int s = words*step;
    for (int last=int(data.size())-1; last>=12*s; --last) {
        auto p = data.data()+last;
        Word run = p[0] & p[-3*s] & p[-6*s] & p[-9*s] & p[-12*s];
        if (!run) continue;
        run &= p[-s] & p[-4*s] & p[-7*s] & p[-10*s];
        if (!run) continue;
        run &= p[-2*s] & p[-5*s] & p[-8*s] & p[-11*s];
        if (run) write_hits(step, last-12*s, run, run, 'C');
    }
}

int main() {
    std::uint32_t rows;
    assert(std::fread(&rows, sizeof(rows), 1, stdin) == 1);
    assert(rows >= 13 && rows <= 20000);
    std::vector<Word> data(words*rows);
    assert(std::fread(data.data(), sizeof(Word), data.size(), stdin) == data.size());
    assert(std::fgetc(stdin)==EOF);
    for (const auto scan : {hidden, complete}) {
        const auto start = std::clock();
        for (int step=1; 12*step<int(rows); ++step) scan(data, step);
        std::fprintf(stderr, "%s CPU seconds %.3f\n", scan==hidden ? "Hidden" : "Full",
                     double(std::clock()-start)/CLOCKS_PER_SEC);
    }
}

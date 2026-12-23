// Four equally spaced primes with equal rank increments. Read the packed grid.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

using Word = std::uint64_t;
constexpr int gap = 30030;
constexpr int columns = 5760;
constexpr int words = columns/64;

struct Row {
    std::array<Word, words> flags;
    std::array<int, words> before;
    int low = INT32_MAX;
    int high = INT32_MIN;

    int rank(int w, Word bit) const {
        return before[w] + __builtin_popcountll(flags[w] & (bit-1)) + 1;
    }
    bool contains(int w, Word bit, int expected) const {
        return (flags[w] & bit) && rank(w, bit) == expected;
    }
};

std::vector<int> offsets() {
    std::vector<int> x;
    for (int j=1; j<gap; ++j)
        if (std::gcd(j, gap) == 1) x.push_back(j);
    assert(x.size() == columns);
    return x;
}

std::vector<Row> read_grid(const std::vector<int>& x) {
    std::uint32_t n;
    assert(std::fread(&n, sizeof n, 1, stdin) == 1 && n == 17877);
    std::vector<Row> rows(n);
    int seen = 6;  // 2, 3, 5, 7, 11 and 13 precede every prime in this bitmap.
    for (Row& row : rows) {
        assert(std::fread(row.flags.data(), sizeof(Word), words, stdin) == words);
        for (int w=0; w<words; ++w) {
            row.before[w] = seen;
            for (Word mask=row.flags[w]; mask; mask &= mask-1) {
                int r = x[64*w+__builtin_ctzll(mask)];
                int residual = 20*(++seen)-r;
                row.low = std::min(row.low, residual);
                row.high = std::max(row.high, residual);
            }
        }
        assert(row.low <= row.high);
    }
    assert(std::fgetc(stdin) == EOF && seen == 28191098);
    return rows;
}

// For a fixed column, z = 20*rank - column must be an AP as well.
// Check the two interior points against linear interpolation of the endpoints.
bool excluded(const Row& a, const Row& b, const Row& c, const Row& d) {
    return 3*b.low > 2*a.high + d.high || 3*b.high < 2*a.low + d.low
        || 3*c.low > a.high + 2*d.high || 3*c.high < a.low + 2*d.low;
}

int main() {
    auto x = offsets();
    auto rows = read_grid(x);
    const int n = int(rows.size());
    long long examined=0, possible=0, quadruples=0, equal=0;
    int largest=0;
    for (int m=1; 3*m<n; ++m) {
        for (int i=0; i+3*m<n; ++i) {
            const Row& a = rows[i];
            const Row& b = rows[i+m];
            const Row& c = rows[i+2*m];
            const Row& d = rows[i+3*m];
            ++examined;
            if (excluded(a,b,c,d)) continue;
            ++possible;
            largest = m;
            for (int w=0; w<words; ++w) {
                Word mask = a.flags[w] & b.flags[w] & c.flags[w] & d.flags[w];
                for (; mask; mask &= mask-1) {
                    ++quadruples;
                    Word bit = mask & -mask;
                    int first = a.rank(w,bit);
                    int stride = b.rank(w,bit)-first;
                    if (c.rank(w,bit) != first+2*stride || d.rank(w,bit) != first+3*stride)
                        continue;
                    ++equal;
                    if (i>=m && rows[i-m].contains(w,bit,first-stride)) continue;
                    int len=4;
                    while (i+len*m<n && rows[i+len*m].contains(w,bit,first+len*stride))
                        ++len;
                    int start = i*gap+x[64*w+__builtin_ctzll(bit)];
                    std::printf("Q %d %d %d %d %d\n", start, m, len, first, stride);
                }
            }
        }
    }
    std::printf("S %lld %lld %d %lld %lld\n", examined, possible, largest, quadruples, equal);
}

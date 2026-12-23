// Independent check of all seven-pair starts. First sieve actual column
// positions on a circular strip, then sieve the row indices within each column.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Word = std::uint64_t;
constexpr int stride = 30030;
constexpr int period = 2 * 3 * 5 * 17 * 19 * 23 * 31;
constexpr int height = 7;
constexpr int bound = 719;
constexpr Word limit = 1000000000000ULL;

struct Cycle {
    int p;
    int inverse;
    std::vector<Word> words;
};

std::vector<int> primes() {
    std::vector<bool> live(bound + 1, true);
    std::vector<int> result;
    for (int i = 2; i <= bound; ++i) {
        if (!live[i]) continue;
        result.push_back(i);
        for (int j = i*i; j <= bound; j += i) live[j] = false;
    }
    return result;
}

std::vector<bool> columns() {
    std::vector<bool> coprime(period, true);
    for (int p : primes())
        if (period % p == 0)
            for (int n = 0; n < period; n += p) coprime[n] = false;
    auto runs = coprime;
    for (int i = 1; i < height; ++i)
        for (int n = 0; n < period; ++n)
            if (!coprime[(n + stride*i) % period]) runs[n] = false;
    return runs;
}

Cycle make_cycle(int p, int gap) {
    // At n = r + period*j, test j + r/period modulo p.
    int inverse = 1;
    while (std::int64_t(period) * inverse % p != 1) ++inverse;
    std::vector<bool> single(p);
    for (int i = 0; i < p; ++i) {
        auto n = std::int64_t(i) * period;
        single[i] = n % p != 0 && (n + gap) % p != 0;
    }
    std::vector<bool> run = single;
    for (int i = 1; i < height; ++i)
        for (int j = 0; j < p; ++j)
            if (!single[(j + stride*i*inverse) % p]) run[j] = false;
    Cycle cycle{p, inverse, std::vector<Word>(p)};
    for (int start = 0; start < p; ++start)
        for (int k = 0; k < 64; ++k)
            if (run[(start+k) % p]) cycle.words[start] |= Word(1) << k;
    return cycle;
}

struct Chunk {
    int offset;
    Word live;
};

int main(int argc, char** argv) {
    assert(argc == 2);
    const int gap = std::atoi(argv[1]);
    assert(gap >= 2 && gap <= 12 && gap % 2 == 0);
    auto columns_ok = columns();
    std::vector<Cycle> cycles;
    for (int p : primes())
        if (period % p) cycles.push_back(make_cycle(p, gap));

    std::vector<Chunk> chunks((limit / period) / 64 + 1);
    for (int r = 0; r < period; ++r) {
        if (!columns_ok[r] || !columns_ok[(r + gap) % period]) continue;
        int count = int(chunks.size());
        for (int j = 0; j < count; ++j) chunks[j] = {64*j, ~Word(0)};
        for (const auto& cycle : cycles) {
            if (count == 0) break;
            int phase = (r % cycle.p) * cycle.inverse;
            int kept = 0;
            for (int j = 0; j < count; ++j) {
                auto word = chunks[j];
                word.live &= cycle.words[(phase + word.offset) % cycle.p];
                if (word.live) chunks[kept++] = word;
            }
            count = kept;
        }
        for (int i = 0; i < count; ++i) {
            auto chunk = chunks[i];
            for (int bit = 0; bit < 64; ++bit) {
                if ((chunk.live >> bit) & 1) {
                    Word n = r + Word(chunk.offset + bit) * period;
                    if (n > bound && n <= limit)
                        if (std::fwrite(&n, sizeof(n), 1, stdout) != 1) return 1;
                }
            }
        }
    }
    return std::fflush(stdout) == 0 ? 0 : 1;
}

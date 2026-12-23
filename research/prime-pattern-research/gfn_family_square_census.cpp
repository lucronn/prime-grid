// The only inputs are the frozen square geometry, its 32-bit live masks,
// and the progression primes through 40 bits. Compare every axis key.
#include "../eff-prime-search/quartet_pairs.h"
#include <algorithm>
#include <iostream>
#include <vector>

namespace {
using namespace quartet_pairs;
constexpr int height = 2675;
constexpr int width = 3000;
constexpr int words = (width+63)/64;
constexpr Word step = 1UL<<23;
using Mask = std::array<Word, words>;

struct Pair {
    int a, b;
};

struct Row {
    Pair indices;
    Wide x;
    bool twice;
    Mask initial, live;
};

struct Column {
    Pair indices;
    Word y;
    bool twice;
};

struct Field {
    ScaledProduct multiply;
    Word one, square;

    explicit Field(Word r) : multiply(r) {
        one = (Wide(1)<<64)%r;
        square = Wide(one)*one%r;
    }

    Word raise(Word x, int iterations = 21) const {
        // x < 2^64 and square < r, so the initial product fits the
        // reduction bound even for a seed larger than the modulus.
        x = multiply(x, square);
        for (int i=0; i<iterations; ++i) x = multiply(x, x);
        return x;
    }
};

struct Axes {
    std::array<Word, height> x;
    std::array<Word, width> y;
};

struct Grid {
    int scale;
    std::vector<Word> primes, seeds, power;
    std::vector<Pair> products;
    std::vector<int> sign;
    std::vector<Row> rows = std::vector<Row>(height);
    std::array<Column, width> columns;
    Mask odd{};
    Axes shared, direct;
    double direct_seconds = 0, shared_seconds = 0;
    int scans = 0;

    Grid() {
        int leaves, nodes;
        std::cin >> leaves >> nodes >> scale;
        require(leaves == 363 && nodes == 883 && scale < leaves+nodes && scale >= leaves,
                "invalid product plan");
        primes.resize(leaves);
        seeds.resize(leaves);
        products.resize(nodes);
        power.resize(leaves+nodes);
        sign.resize(power.size());
        for (int i=0; i<leaves; ++i) {
            Word p;
            std::cin >> p;
            require(i == 0 ? p == 2 : p > 2 && p < (1UL<<31), "seed size");
            primes[i] = p;
            seeds[i] = p*p;
            if (i && i<305) {
                require(p<=2017, "small seed too large");
                seeds[i] *= seeds[i];
            }
        }
        auto pair = [](int end) {
            Pair x{};
            std::cin >> x.a >> x.b;
            require(x.a >= 0 && x.b >= 0 && x.a < end && x.b < end, "operand index");
            return x;
        };
        for (int i=0; i<nodes; ++i) products[i] = pair(leaves+i);
        for (Row& row : rows) {
            row.indices = pair(power.size());
            Word hi, lo;
            std::cin >> hi >> lo >> row.twice;
            row.x = (Wide(hi)<<64) | lo;
            for (Word& word : row.initial) std::cin >> word;
            require(!(row.initial.back() >> (width%64)), "nonzero padding");
            row.live = row.initial;
        }
        for (int j=0; j<width; ++j) {
            auto& column = columns[j];
            column.indices = pair(power.size());
            std::cin >> column.y >> column.twice;
            if (column.twice) odd[j/64] |= 1UL << (j%64);
        }
        require(bool(std::cin), "incomplete input");
    }

    void prepare(const Field& f, bool use_plan) {
        auto start = Clock::now();
        if (use_plan) {
            for (int i=0; i<int(seeds.size()); ++i)
                power[i] = f.raise(seeds[i], i<305 ? 20 : 21);
            auto product = [&](Pair pair) { return f.multiply(power[pair.a], power[pair.b]); };
            int next = int(seeds.size());
            for (Pair node : products) power[next++] = product(node);
            for (int i=0; i<height; ++i) shared.x[i] = product(rows[i].indices);
            for (int j=0; j<width; ++j) shared.y[j] = product(columns[j].indices);
        } else {
            for (int i=0; i<height; ++i) direct.x[i] = f.raise(rows[i].x % f.multiply.q);
            for (int j=0; j<width; ++j) direct.y[j] = f.raise(columns[j].y);
        }
        double seconds = std::chrono::duration<double>(Clock::now()-start).count();
        (use_plan ? shared_seconds : direct_seconds) += seconds;
    }

    void scan(Word r) {
        Field f(r);
        Word t = (r-1)/step;
        prepare(f, scans%2 == 0);
        prepare(f, scans%2 != 0);
        ++scans;
        require(power[scale] != 0, "scale must be a unit");
        for (int i=0; i<height; ++i)
            require(f.multiply(shared.x[i], direct.x[i]) == power[scale], "row power");
        for (int j=0; j<width; ++j)
            require(f.multiply(direct.y[j], power[scale]) == shared.y[j], "column power");

        // Raise the special 2^N seed to t. For every other seed p^(2N)
        // the corresponding sign is the ordinary quadratic character of p.
        Word quartic = f.one, w = power[0];
        for (Word k=t; k; k>>=1) {
            if (k&1) quartic = f.multiply(quartic, w);
            w = f.multiply(w, w);
        }
        require(quartic == f.one || quartic == r-f.one, "quartic sign");
        sign[0] = quartic != f.one;
        const mpz_class modulus(r);
        for (int i=1; i<int(primes.size()); ++i) {
            int s = mpz_ui_kronecker(primes[i], modulus.get_mpz_t());
            require(s != 0, "zero factor");
            sign[i] = s < 0;
        }
        auto negative = [&](Pair pair) { return sign[pair.a]^sign[pair.b]; };
        int next = int(primes.size());
        for (Pair node : products) sign[next++] = negative(node);

        std::array<Mask, 2> signs{};
        for (int j=0; j<width; ++j)
            signs[negative(columns[j].indices)][j/64] |= 1UL<<(j%64);
        std::array<int, buckets> heads;
        std::array<int, height> links;
        heads.fill(-1);
        int compatible[2]{};
        for (int i=0; i<height; ++i) {
            const Row& row = rows[i];
            const Mask& valid = signs[negative(row.indices)^(t&1)];
            int count_odd = 0, count_even = 0;
            for (int k=0; k<words; ++k) {
                Word cells = row.live[k] & valid[k];
                count_odd += __builtin_popcountll(cells & odd[k]);
                count_even += __builtin_popcountll(cells & ~odd[k]);
            }
            compatible[row.twice] += count_even;
            compatible[!row.twice] += count_odd;
            int& head = heads[bucket(shared.x[i])];
            links[i] = head;
            head = i;
        }

        int raw = 0, initial = 0, removed[2]{};
        for (int j=0; j<width; ++j) {
            Word target = r-shared.y[j];
            for (int i=heads[bucket(target)]; i>=0; i=links[i]) {
                if (shared.x[i] != target) continue;
                Row& row = rows[i];
                const auto& column = columns[j];
                require(f.multiply(direct.x[i], direct.y[j]) == r-f.one, "whole-base test");
                require((negative(row.indices)^negative(column.indices)) == int(t&1), "sign mismatch");
                ++raw;
                Word bit = 1UL<<(j%64);
                if (row.initial[j/64] & bit) ++initial;
                if (row.live[j/64] & bit) {
                    row.live[j/64] ^= bit;
                    ++removed[row.twice ^ column.twice];
                }
            }
        }
        std::cout << r << ' ' << raw << ' ' << initial << ' ' << compatible[0] << ' '
                  << compatible[1] << ' ' << removed[0] << ' ' << removed[1] << '\n';
    }

    void dump() const {
        constexpr char hex[] = "0123456789abcdef";
        for (const Row& row : rows) {
            for (int j=0; j<width/8; ++j) {
                unsigned byte = (row.live[j/8] >> (8*(j%8))) & 255;
                std::cout << hex[byte >> 4] << hex[byte & 15];
            }
            std::cout << '\n';
        }
    }
};
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Grid grid;
    Word previous = 1UL<<32, r;
    while (std::cin >> r) {
        require(previous < r && r < (1UL<<40) && r%step == 1, "progression order");
        if (previous < (1UL<<36) && r > (1UL<<36)) grid.dump();
        grid.scan(r);
        previous = r;
    }
    grid.dump();
    require(std::cin.eof() && std::cout, "incomplete stream");
    std::cerr << "Matched axes: primes, shared seconds, direct seconds, ratio "
              << grid.scans << ' ' << grid.shared_seconds << ' ' << grid.direct_seconds
              << ' ' << grid.direct_seconds/grid.shared_seconds << '\n';
}

// Product grid first strikes, with a separate lift per hit.
#include "gfn_theta_lift.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <iostream>
#include <string_view>
#include <vector>

// Only the bottom two base-q digits of the product can affect a lift.
Wide product_mod_square(Wide a, Wide b, Word q) {
    const Wide low = (a % q)*(b % q);
    const Wide high = low/q + (a/q % q)*(b % q) + (b/q % q)*(a % q);
    return low % q + q*(high % q);
}

template<int nx, int ny, int depth, Wide scale>
struct Census {
    std::array<Word, nx> xs;
    std::array<Word, ny> ys;
    std::vector<unsigned char> alive = std::vector<unsigned char>(nx*ny, 1);
    int columns = 0, hits = 0, square_hits = 0, corner = 0;

    void screen(Word q) {
        const ScaledProduct mul(q);
        const Lift minus_one(Wide(q)*q-1, q);
        const Word one = radix % q;
        const Word right_seed = Wide(one)*one % q;
        const Word left_seed = (scale % q)*right_seed % q;
        std::array<Word, nx> left;
        std::array<Word, ny> right;
        for (int i = 0; i < nx; ++i) left[i] = mul(xs[i], left_seed);
        for (int j = 0; j < ny; ++j) right[j] = mul(ys[j], right_seed);
        for (int step = 0; step < depth; ++step) {
            for (auto& x : left) x = mul(x, x);
            for (auto& y : right) y = mul(y, y);
        }

        std::array<int, quartet_pairs::buckets> heads;
        std::array<int, nx> links;
        heads.fill(-1);
        std::array<Word, ny+1> prefix;
        prefix[0] = one;
        for (int i = 0; i < nx; ++i) {
            const int bucket = quartet_pairs::bucket(left[i]);
            links[i] = heads[bucket];
            heads[bucket] = i;
        }
        for (int j = 0; j < ny; ++j)
            prefix[j+1] = right[j] ? mul(prefix[j], right[j]) : prefix[j];
        Word inverse = power(mul(prefix[ny], 1), q-2, q);
        inverse = mul(inverse, right_seed);
        for (int j = ny-1; j >= 0; --j) {
            if (!right[j]) continue;
            const Word key = q-mul(inverse, prefix[j]);
            inverse = mul(inverse, right[j]);
            for (int i = heads[quartet_pairs::bucket(key)]; i >= 0; i = links[i]) {
                if (left[i] != key) continue;
                const Wide product = Wide(xs[i])*ys[j];
                Lift test(product_mod_square(scale, product, q), q);
                for (int step = 0; step < depth; ++step) test.square(mul);
                assert(test.lo == minus_one.lo);
                square_hits += test.hi == minus_one.hi;
                ++hits;
                corner += i < 128 && j < 128;
                alive[i*ny+j] = 0;
            }
        }
        assert(inverse == one);
        ++columns;
    }

    template<size_t size>
    static void range(const std::array<int, size>& counts) {
        auto bounds = std::minmax_element(counts.begin(), counts.end());
        auto overflow = std::count_if(counts.begin(), counts.end(),
                                      [](int x) { return x > 2048; });
        std::fprintf(stderr, " [%d, %d] overflow %ld", *bounds.first, *bounds.second,
                     static_cast<long>(overflow));
    }

    void report(int bits) const {
        std::array<int, nx> rows{};
        std::array<int, ny> cols{};
        int total = 0;
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                int value = alive[i*ny+j];
                rows[i] += value;
                cols[j] += value;
                total += value;
            }
        }
        if (bits == 32 && depth == 22)
            assert(total == 6664809 && hits == 1050846 && columns == 44 && corner == 2251);
        std::fprintf(stderr, "%d bits, guards %d, hits %d, squares %d, live %d",
                     bits, columns, hits, square_hits, total);
        range(rows);
        range(cols);
        std::fputc('\n', stderr);
    }
};

template<int nx, int ny, int depth, Wide scale>
int run(int expected_columns) {
    constexpr Word exponent = Word(1) << depth;
    lift_control<depth>();
    Census<nx, ny, depth, scale> data;
    for (auto& x : data.xs) std::cin >> x;
    for (auto& y : data.ys) std::cin >> y;
    const int cuts[] = {32, 36, 38, 39, 40};
    int index = 0;
    Word q, last = 0;
    while (std::cin >> q) {
        assert(last < q && q < (Word(1) << 40) && q % (2*exponent) == 1);
        while (q >= (Word(1) << cuts[index])) data.report(cuts[index++]);
        data.screen(q);
        last = q;
    }
    assert(std::cin.eof() && index == 4 && data.columns == expected_columns);
    data.report(40);
    assert(!data.square_hits);
    return std::fwrite(data.alive.data(), 1, data.alive.size(), stdout) != data.alive.size();
}

int main(int argc, char** argv) {
    if (argc == 1) return run<2766, 2766, 22, Wide(1) << 44>(9748);
    assert(argc == 2 && std::string_view(argv[1]) == "--lattice");
    constexpr Word q = 167772161;
    const Word root = power(3, (q-1) >> 22, q);
    Census<3, 3, 21, 1> check;
    check.xs = {q, root, root+q};
    check.ys = {1, q, 1+q};
    check.screen(q);
    assert(check.hits == 4 && check.alive == std::vector<unsigned char>({1,1,1,0,1,0,0,1,0}));
    return run<2053, 2970, 21, Wide(5) << 80>(19588);
}

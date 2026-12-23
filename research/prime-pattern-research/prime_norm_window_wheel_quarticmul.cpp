// CPU experiment for two fixed primality-test rows. The Python driver
// supplies seeds and compares every word returned by each implementation.
#include "prime_norm_window_wheel_quarticcyclic.hpp"

#include <array>
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <random>
#include <string_view>

using namespace quartic;

struct Timer {
    using Clock = std::chrono::steady_clock;
    Clock::time_point start = Clock::now();
    std::clock_t start_cpu = std::clock();

    void report() const {
        const auto cpu = std::clock()-start_cpu;
        const double wall = std::chrono::duration<double>(Clock::now()-start).count();
        std::printf("%.9f %.9f\n", wall, double(cpu)/CLOCKS_PER_SEC);
    }
};

void check_product(Word a, Word b) {
    Word x = encode(a), y = encode(b);
    assert(x < p && y < p && decode(x) == a && decode(y) == b);
    Word result = mul(x, y);
    assert(result < p && decode(result) == Wide(a)*b % p);
    assert(mul(a, y) == Wide(a)*b % p);
    assert(add(halve(x), halve(x)) == x);
}

void generate(std::vector<Word>& input, Word seed) {
    std::mt19937_64 random(seed);
    for (auto& x : input) x = random()%p;
}

void check() {
    constexpr Word half = Word(1) << 63;
    constexpr Word limb = Word(1) << 32;
    constexpr std::array<Word, 17> points{
        0, 1, 2, limb-1, limb, limb+1, gap-1, gap, gap+1, p/2, p/2+1,
        half-1, half, half+1, p-gap, p-2, p-1
    };
    for (auto a : points)
        for (auto b : points)
            check_product(a, b);
    std::mt19937_64 random(20261220441ULL+holdout);
    for (int i = 0; i < 65536; ++i) {
        Word a = random()%p;
        Word b = random()%p;
        check_product(a, b);
    }
    int coefficients = 0;
    for (int depth = 0; depth <= 8; ++depth) {
        int n = 1 << depth;
        Plan negative(depth, true);
        CyclicPlan positive(depth);
        std::vector<Word> input(6*n), first(6*n), second(6*n);
        std::vector<Pair> work(3*n);
        generate(input, random());
        channel<true,false>(negative, input, first, work);
        channel<true,true>(negative, input, second, work);
        assert(first == second);
        cyclicChannel(positive, input, second, work);
        assert(first != second);
        for (int k = 0; k < 6*n; ++k) {
            assert(matches(negative, input, k, first[k]));
            assert(matches(positive, input, k, second[k], p-raw_root));
        }
        coefficients += 12*n;
#ifdef QUARTIC_MONTGOMERY
        for (auto& w : negative.output) w = encode(w);
        channel<true,false>(negative, input, second, work);
        assert(first != second);
#endif
    }
    std::printf("modulus %" PRIu64 ", products %zu, direct coefficients %d\n",
                p, 65536+points.size()*points.size(), coefficients);
}

void serve() {
    std::vector<Word> src(6*full), dst(6*full);
    std::vector<Pair> work(3*full);
    Timer start;
    Plan negative(18, true);
    CyclicPlan positive(18);
    start.report();
    std::fflush(stdout);

    Word seed;
    int kernel, probes;
    while (std::scanf("%d %" SCNu64 " %d", &kernel, &seed, &probes) == 3) {
        generate(src, seed);
        Timer timer;
        switch (kernel) {
            case 0: channel<true,false>(negative, src, dst, work); break;
            case 1: channel<true,true>(negative, src, dst, work); break;
            case 2: cyclicChannel(positive, src, dst, work); break;
            default: std::abort();
        }
        timer.report();
        if (probes) {
            Word x = kernel == 2 ? p-raw_root : raw_root;
            for (int k : {0, 1, full-1, full, 3*full-1, 3*full, 5*full+31, 6*full-1})
                assert(matches(negative, src, k, dst[k], x));
        }
        // Outside the timer. Each executable uses the same local word format.
        size_t written = std::fwrite(dst.data(), sizeof(Word), dst.size(), stdout);
        assert(written == dst.size());
        std::fflush(stdout);
    }
}

int main(int argc, char** argv) {
    if (argc == 1) check();
    else if (argc == 2 && std::string_view(argv[1]) == "--serve") serve();
    else return 1;
}

// Two implementations of the same weighted square, with independent GMP verification.
#include "prime_norm_window_wheel_quarticfull.hpp"
#include "prime_norm_window_wheel_quarticcarry.hpp"
#include "prime_norm_window_wheel_quarticgmp.hpp"

#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <random>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

using Digits = std::vector<int64_t>;
constexpr int n = 3 << 19;
constexpr int size = 4*n;
#ifdef QUARTIC_RESIDENT
constexpr bool chain = true;
#else
constexpr bool chain = false;
#endif

int width(int j, int64_t exponent) {
    return int(((j+1)*exponent+n-1)/n-(j*exponent+n-1)/n);
}

int recode(const Digits& input, const std::vector<uint8_t>& table, int top, int a, Digits& data) {
    int previous = 0;
    for (int j = 0; j < size; ++j) {
        int bits = width(j, a);
        int64_t base = int64_t(1) << bits;
        int64_t digit = input[j];
        assert(-base/2 <= digit && digit < base/2);
        int64_t count = (std::abs(digit)*64+base/2) >> bits;
        int carry = table[j] < count ? (digit < 0 ? -1 : 1) : 0;
        data[j] = digit-base*carry+previous;
        previous = carry;
    }
    return top+previous;
}

int step(const Digits& input, const std::vector<uint8_t>& table, int top, int a, int t,
         int v, int scale, bool positive, Digits& output) {
    Digits data(size);
    std::vector<uint64_t> first(size), second(size);
    StageTimes time;
    Stopwatch timer;
    int trit = recode(input, table, top, a, data);
    if (!chain) assert(trit == (scale == 1 ? 1 : -1));
    double entry = timer.lap();
    FieldSquare* p0 = positive ? positive0::apply : negative0::apply;
    FieldSquare* p1 = positive ? positive1::apply : negative1::apply;
    uint64_t prime0 = p0(data, first, time);
    uint64_t prime1 = p1(data, second, time);
    double fields = timer.lap();
    int result = finish_square(data, trit, first, second, prime0, prime1, a, t, v, scale, output);
    double lift = timer.lap();
    assert(-1 <= result && result <= 1);
    std::printf("%s scale %d trit %d to %d entry %.6f setup %.6f projection %.6f "
                "channels %.6f interpolation %.6f lift %.6f step %.6f with-setup %.6f\n",
                positive ? "positive" : "negative", scale, trit, result, entry, time.setup,
                time.project, time.transform, time.interpolate, lift,
                entry+fields+lift-time.setup, entry+fields+lift);
    std::fflush(stdout);
    return result;
}

int main(int argc, char** argv) {
    assert(argc == 4);
    const int a = std::atoi(argv[1]), t = std::atoi(argv[2]), v = std::atoi(argv[3]);
    if (chain) {
        assert((a == 84096739 && v == -5 && t == 1) || (a == 83072169 && v == -235 && t == -1));
    } else {
        assert((a == 83048220 && v == 1 && t == -1) || (a == 83050932 && v == 239 && t == 1));
    }
    std::mt19937_64 random(20261220447ULL+v);
    std::vector<uint8_t> table(size);
    for (auto& threshold : table) threshold = random() & 63;
    if (!chain) table.back() = 0;
    Digits input(size), first(size), second(size);
    int top = 0;
    const std::vector<int> scales = chain ? std::vector<int>{1, 1, 3, 3, 1} : std::vector<int>{1, 3};
    for (std::size_t index = 0; index < scales.size(); ++index) {
        int scale = scales[index];
        if (!chain || index == 0) {
            for (int j = 0; j < size; ++j) {
                int64_t base = int64_t(1) << width(j, a);
                input[j] = int64_t(random() & (base-1))-base/2;
            }
        }
        if (!chain) {
            int64_t half = int64_t(1) << (width(size-1, a)-1);
            input.back() = scale == 1 ? half-1 : -half;
        }
        bool lead = (v == 1 || v == -5) == (index%2 == 0);
        auto measure = [&](bool positive, Digits& output) {
            Stopwatch elapsed;
            auto start = std::clock();
            int trit = step(input, table, top, a, t, v, scale, positive, output);
            double cpu = double(std::clock()-start)/CLOCKS_PER_SEC;
            double wall = elapsed.lap();
            std::printf("call %zu v %d %s wall %.6f cpu %.6f\n", index, v,
                        positive ? "positive" : "negative", wall, cpu);
            return trit;
        };
        int h = measure(lead, first);
        int other = measure(!lead, second);
        assert(h == other && first == second);
        for (int j = 0; j < size; ++j) {
            int64_t limit = int64_t(1) << (width(j, a)-1);
            assert(-limit <= first[j] && first[j] < limit);
        }
        Stopwatch timer;
        assert(verify_square(input, top, first, h, a, t, v, scale));
        std::printf("GMP pass a %d v %d scale %d digits %d seconds %.6f\n",
                    a, v, scale, size, timer.lap());
        std::fflush(stdout);
        if (chain) {
            top = h;
            input.swap(first);
        }
    }
}

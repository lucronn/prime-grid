// Inverse transforms of degree-eight terminals for the two signed prime grids.
#include "gfn_dither_ntt.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#ifdef NDEBUG
#error This experiment requires assertions.
#endif

namespace {
using namespace dither_ntt::detail;
using Word = uint32_t;
using Words = std::vector<Word>;
using Timer = std::chrono::steady_clock;
constexpr Word width = 8;
constexpr Word target = 1 << 21;
enum Method { plain, immediate, deferred };

struct Plan {
    Word q, m, root;
    std::vector<Twiddle> normal, scaled;
    std::array<Twiddle, 4> factor;
    Twiddle normalization;

    Plan(Word q, Word n, int sign, int k) :
        q(q), m(n/width), root(root_of_order(2*m, q)), normal(m), scaled(m-4),
        normalization(Twiddle::make(q-(q-1)/m, q)) {
        assert(m >= 8 && !(m & (m-1)) && !(n % width) && (q-1) % (2*m) == 0);
        assert((sign == 1 || sign == -1) && (k == 1 || k == 2));
        const Word z = power(root, m/4, q);
        const Word radical = subtract(z, power(z, 3, q), q);
        assert(power(radical, 2, q) == 2);
        for (Word block = 0; block < 4; ++block) {
            const int orientation = block == 0 || block == 3 ? 1 : -1;
            const Word s = orientation == sign ? radical : q-radical;
            factor[block] = Twiddle::make(power(s-1, k, q), q);
        }
        normal[0] = Twiddle::make(1, q);
        for (Word groups = 1; groups < m; groups *= 2) {
            const Twiddle advance = Twiddle::make(power(root, m/(2*groups), q), q);
            for (Word j = 0; j < groups; ++j)
                normal[groups+j] = Twiddle::make(advance.multiply(normal[j].value, q), q);
        }
        for (Word groups = 4; groups < m; groups *= 2) {
            for (Word j = 0; j < groups; ++j) {
                const auto mirror = normal[2*groups-1-j];
                const auto scale = factor[4*j/groups];
                scaled[groups-4+j] = Twiddle::make(scale.multiply(mirror.value, q), q);
            }
        }
    }
};

inline void butterfly(Word *p, Word half, Word begin, Word end, Twiddle mirror, Word q) {
    for (Word i = begin; i < end; ++i) {
        const Word a = p[i], b = p[i+half];
        p[i] = add(a, b, q);
        p[i+half] = mirror.multiply(subtract(b, a, q), q);
    }
}

template<Method method>
Word inverse(const Plan& plan, Words& data) {
    const Word m = plan.m, q = plan.q;
    Word extra = 0;
    // All three arms use the same first stage. Hoist each of the four
    // scaling constants over its contiguous run of terminal pairs.
    for (Word block = 0; block < 4; ++block) {
        const auto scale = plan.factor[block];
        for (Word j = block*(m/8); j < (block+1)*(m/8); ++j) {
            Word *p = data.data()+2*width*j;
            const auto mirror = method == plain ? plan.normal[m-1-j] : plan.scaled[m/2-4+j];
            for (Word i = 0; i < width; ++i) {
                const Word a = p[i], b = p[i+width];
                const Word sum = add(a, b, q);
                if (method == immediate || (method == deferred && m == 8)) {
                    p[i] = scale.multiply(sum, q);
                    ++extra;
                } else {
                    p[i] = sum;
                }
                p[i+width] = mirror.multiply(subtract(b, a, q), q);
            }
        }
    }
    for (Word groups = m/4; groups; groups /= 2) {
        const Word half = width*m/(2*groups);
        for (Word j = 0; j < groups; ++j) {
            Word *p = data.data()+2*half*j;
            Word begin = 0;
            if (method == deferred && groups >= 4) {
                // Only the first degree-eight child still needs its factor.
                butterfly(p, half, 0, width, plan.scaled[groups-4+j], q);
                begin = width;
                if (groups == 4) {
                    const auto scale = plan.factor[j];
                    for (Word i = 0; i < width; ++i) p[i] = scale.multiply(p[i], q);
                    extra += width;
                }
            }
            butterfly(p, half, begin, half, plan.normal[2*groups-1-j], q);
        }
    }
    for (auto& value : data) value = plan.normalization.multiply(value, q);
    return extra;
}

Word apply(Method method, const Plan& plan, Words& data) {
    if (method == plain) return inverse<plain>(plan, data);
    if (method == immediate) return inverse<immediate>(plan, data);
    assert(method == deferred);
    return inverse<deferred>(plan, data);
}

void direct(const Plan& plan, const Words& input, const Words& output) {
    const Word q = plan.q, m = plan.m;
    // Check by evaluating the proposed inverse at every odd power of the root.
    for (Word t = 0; t < m; ++t) {
        Word reversed = 0;
        for (Word mask = 1; mask < m; mask *= 2)
            reversed = 2*reversed+bool(t & mask);
        const Word y = power(plan.root, 2*reversed+1, q);
        for (Word lane = 0; lane < width; ++lane) {
            Word value = 0;
            for (Word j = m; j-- > 0;)
                value = (uint64_t(value)*y+output[width*j+lane]) % q;
            assert(value == input[width*t+lane]);
        }
    }
}

Words rotated(const Words& plain_data, Word q, int sign, int k) {
    Words current = plain_data, next(current.size());
    const Word n = current.size(), j = n/4;
    for (int step = 0; step < k; ++step) {
        for (Word i = 0; i < n; ++i) {
            const Word left = i >= j ? current[i-j] : subtract(0, current[i+3*j], q);
            const Word right = i >= 3*j ? current[i-3*j] : subtract(0, current[i+j], q);
            const Word w = sign > 0 ? subtract(left, right, q) : subtract(right, left, q);
            next[i] = subtract(w, current[i], q);
        }
        current.swap(next);
    }
    return current;
}

void exercise(Word n, Word q, int sign, int k, bool timing) {
    Plan plan(q, n, sign, k);
    Words input(n);
    std::mt19937 rng(202612236u+n+q);
    for (auto& value : input) value = rng() % q;
    input[0] = 0;
    input[n-1] = q-1;
    Words original = input;
    const Word expected[] = {0, n/2, 4*width};
    assert(apply(plain, plan, original) == 0);
    if (n <= 512) direct(plan, input, original);
    Words weighted = rotated(original, q, sign, k);
    assert(weighted != original);
    Words test(n);
    for (auto method : {immediate, deferred}) {
        test = input;
        assert(apply(method, plan, test) == expected[method]);
        assert(test == weighted);
    }
    if (!timing) return;
    std::array<Method, 3> order = {plain, immediate, deferred};
    int trial = 0;
    do {
        for (auto method : order) {
            test = input;
            auto before = std::clock();
            auto begin = Timer::now();
            Word count = apply(method, plan, test);
            auto end = Timer::now();
            auto after = std::clock();
            assert(count == expected[method] && test == (method == plain ? original : weighted));
            auto wall = std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count();
            std::cout << "time " << q << " " << sign << " " << k << " " << trial
                      << " " << method << " " << after-before << " " << wall << '\n';
        }
        ++trial;
    } while (std::next_permutation(order.begin(), order.end()));
    assert(trial == 6);
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    std::array<Word, 11> fields;
    for (auto& q : fields) {
        std::cin >> q;
        assert(std::cin && q < (1u << 31) && (q-1) % (2*target/width) == 0);
    }
    uint64_t words = 0, cases = 0;
    for (Word n = 64; n <= target; n *= 2) {
        if (n > 16384 && (check || n != target)) continue;
        for (Word q : fields) {
            const bool measure = n == target && (q == fields.front() || q == fields.back());
            for (int sign : {1, -1}) {
                for (int k : {1, 2}) {
                    exercise(n, q, sign, k, measure);
                    ++cases;
                    words += 2*n;
                }
            }
        }
    }
    std::cout << "checked " << cases << " " << words << " " << CLOCKS_PER_SEC
              << " " << sizeof(Twiddle)*(target/width) << '\n';
}

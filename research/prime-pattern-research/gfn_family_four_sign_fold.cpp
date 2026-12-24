// Inverse transforms of degree-eight terminals for the two signed prime grids.
#include "gfn_family_four_sign_inverse.h"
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
using namespace sign_inverse;
using Timer = std::chrono::steady_clock;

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

// Verify the generated terminal arithmetic at all d17 selectors.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include <gfn_pair_transform.cuh>
#include "dot_arms.hpp"

#ifdef NDEBUG
#error Enable all checks for the arithmetic replay.
#endif

namespace {
namespace base = pair_transform::detail;
using oriented::I;
using oriented::S;
using oriented::U;
using Words = std::array<S, 16>;
constexpr I radix = I(1) << 32;
constexpr S bias = 1 << 29;

void check_finish(S q) {
    const I half = radix / 2;
    for (I high : {-400'000'000, -1, 0, 1, 400'000'000}) {
        for (I low : {I(0), I(1), half - 1, half, half + 1, radix - 1}) {
            const I dot = high * radix + low;
            const S finish = oriented::finish(dot, q);
            const S shifted = offset_fold::dot_finish(dot + bias * radix, q);
            assert(chain::dot_finish(dot, q) == finish);
            assert(shifted == finish + bias);
            assert((radix * finish - dot) % q == 0);
            assert(offset_fold::offset_center(shifted, q) == base::half_fold(finish, -q));
        }
    }
    for (S boundary : {-bias, bias}) {
        for (S dx : {-1, 0, 1}) {
            const S x = boundary + dx;
            const S reference = base::half_fold(x, -q);
            assert(offset_fold::offset_center(x + bias, q) == reference);
            // Drop either the initial high-word bias or its quotient correction.
            assert((I(offset_fold::offset_center(x, q)) - reference) % q != 0);
            assert((I(base::fold(x + bias, -q)) - reference) % q != 0);
        }
    }
    // Flipping the correction sign no longer cancels the low limb at v = 1.
    const I wrong = (1 + I(2 - q) * q) >> 32;
    assert((wrong * radix - 1) % q != 0);
}

void check_polynomial(const Words& x, const Words& output, S w, S q) {
    // x already gives the two centered child octets modulo X^8 = w and -w.
    for (int sign : {1, -1}) {
        const S* child = x.data() + (sign == 1 ? 0 : 8);
        std::array<I, 8> expected{};
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                const I term = I(child[i]) * child[j] % q;
                expected[(i+j) % 8] += term * (i+j >= 8 ? sign*w : 1) % q;
            }
        }
        for (int i = 0; i < 8; ++i) {
            const I recovered = (output[i] + I(sign*w) * output[i+8]) % q;
            assert((radix * recovered - 2 * expected[i]) % q == 0);
        }
    }
}

struct Counts {
    std::uint64_t rows = 0, aliases = 0, direct = 0;
};

void compare(const Words& input, S q, const pair_transform::Bank* bank,
             int position, bool direct, Counts& counts) {
    Words reference = input, same = input, whole = input, folded = input, shifted = input;
    base::terminal(reference.data(), q, bank, position);
    chain::terminal(same.data(), q, bank, position);
    independent::terminal(whole.data(), q, bank, position);
    explicit_fold::terminal(folded.data(), q, bank, position);
    offset_fold::terminal(shifted.data(), q, bank, position);
    assert(same == reference && whole == reference && shifted == folded);
    for (int i = 0; i < 16; ++i) {
        const I difference = I(shifted[i]) - reference[i];
        assert(difference % q == 0);
        counts.aliases += difference != 0;
    }
    ++counts.rows;
    if (direct) {
        const S root = oriented::rounded_high(bank->tail[position], q);
        check_polynomial(input, shifted, root, q);
        ++counts.direct;
    }
}
} // namespace

int main() {
    auto bank = std::make_unique<pair_transform::Bank>();
    std::mt19937 rng(20261223);
    Counts counts;
    int fields = 0;
    S q;
    while (std::cin >> q) {
        ++fields;
        check_finish(q);
        base::make_roots(bank.get(), q);
        const S h = q / 2;
        for (int i = 0; i < pair_transform::deep; ++i) {
            const int position = pair_transform::deep + i;
            Words x;
            for (auto& word : x) word = S(rng() % U(q)) - h;
            compare(x, q, bank.get(), position, i % 1024 == 0, counts);
            if (i < 16) {
                for (auto& word : x) word = (rng() & 1) ? h : -h;
                compare(x, q, bank.get(), position, true, counts);
                x.fill(0);
                x[i] = 1;
                compare(x, q, bank.get(), position, true, counts);
            }
        }
    }
    assert(fields == 64 && counts.rows == 64 * (pair_transform::deep + 32));
    assert(counts.direct == 64 * 160 && counts.aliases > 0);
    std::cout << "Fields " << fields << " rows " << counts.rows << " words " << counts.rows * 16
              << " aliases " << counts.aliases << " direct words " << counts.direct * 16 << '\n';
}

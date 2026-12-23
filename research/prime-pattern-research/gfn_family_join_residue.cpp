// Terminal arithmetic on the physical prime-test fields, with independent wide totals.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include "prior.cuh"
#include "trial.cuh"
#include "fields.hpp"

#ifdef NDEBUG
#error Arithmetic checks are required
#endif

namespace {
using oriented::S;
using oriented::U;
using oriented::I;
using Words = std::array<S, 16>;
constexpr I R = I(1) << 32;
constexpr I L = R / 2;

void check_pair(I p, I n, S q) {
    const auto reduced = trial::detail::reduce_join(p, p+n, q);
    assert(reduced.sum == oriented::finish(p+n, q));
    assert(reduced.difference == oriented::finish(p-n, q));
    assert((reduced.sum*R-(p+n)) % q == 0);
    assert((reduced.difference*R-(p-n)) % q == 0);
}

void edges(S q) {
    const I h = q/2;
    const I z = (q*L+h*h)/R;
    const I bound = h*(h+7*z);
    assert(U(q)*U(2-q) == 1u);
    assert(2*bound < INT64_MAX-q*L);
    assert((2*bound+q*L+R-1)/R < L);
    const I extremes[] = {-bound, -bound+1, -R, -L, -1, 0, 1, L-1, L, R, bound-1, bound};
    for (I p : extremes)
        for (I n : extremes)
            check_pair(p, n, q);
    // Force both signs and the two endpoints of the signed correction.
    for (I c : {-L, -L+1, I(-1), I(0), I(1), L-2, L-1}) {
        for (I k : {(-2*bound-c*q)/R, I(0), (2*bound-c*q)/R}) {
            const I value = c*q+k*R;
            assert(S(U(value)*U(2-q)) == c);
            const I p = value/2, other = value-p;
            assert(std::abs(p) <= bound && std::abs(other) <= bound);
            check_pair(p, other, q);
            check_pair(p, -other, q);
        }
    }
    // Lost top bit in the low limb of P. An unsigned correction instead
    // of the signed word can also change the result by exactly q.
    const auto carry = trial::detail::reduce_join(L, 0, q);
    assert(carry.difference == 1);
    const auto sign = trial::detail::reduce_join(0, q*L, q);
    assert(sign.difference == 0 && sign.sum == q);
    assert(-((q*L+q*L)/R) == sign.difference-q);
}

void polynomial(const Words& input, const Words& output, I w, I q) {
    for (int sign : {1, -1}) {
        const S* child = input.data() + (sign == 1 ? 0 : 8);
        std::array<I, 8> total{};
        for (int j=0; j<8; ++j)
            for (int k=0; k<8; ++k) {
                const I term = I(child[j])*child[k] % q;
                total[(j+k)%8] += term*(j+k<8 ? 1 : sign*w) % q;
            }
        for (int i=0; i<8; ++i) {
            const I got = (output[i] + sign*w*output[i+8]) % q;
            assert((got*R-2*total[i]) % q == 0);
        }
    }
}
} // namespace

int main() {
    auto reference = std::make_unique<prior::Bank>();
    auto changed = std::make_unique<trial::Bank>();
    std::mt19937 rng(2026122324u);
    I rows = 0, direct = 0;
    for (S q : fields) {
        edges(q);
        prior::detail::make_roots(reference.get(), q);
        trial::detail::make_roots(changed.get(), q);
        for (int i=0; i<prior::deep; ++i) {
            const int start = prior::deep+i;
            auto verify = [&](const Words& x, bool detailed) {
                Words old = x, updated = x;
                prior::detail::terminal(old.data(), q, reference.get(), start);
                trial::detail::terminal(updated.data(), q, changed.get(), start);
                assert(old == updated);
                if (detailed) {
                    polynomial(x, updated, oriented::rounded_high(reference->tail[start],q), q);
                    ++direct;
                }
                ++rows;
            };
            Words x;
            for (S& word : x) word = S(rng()%U(q))-q/2;
            verify(x, i%1024 == 0);
            if (i<16) {
                for (S& word : x) word = (rng()&1) ? q/2 : -q/2;
                verify(x, true);
                x.fill(0);
                x[i] = 1;
                verify(x, true);
            }
        }
    }
    assert(rows == 64*(prior::deep+32) && direct == 64*160);
    std::cout << "Terminal rows " << rows << ", identical signed words " << rows*16
              << ", polynomial words " << direct*16 << '\n';
}

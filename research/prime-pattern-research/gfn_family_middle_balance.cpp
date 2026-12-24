// Check the three corrected butterflies against signed floor division and B.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include "gfn_pair_transform.cuh"

#ifdef NDEBUG
#error Enable the arithmetic checks.
#endif

namespace {
using namespace pair_transform;
using I = std::int64_t;
constexpr I R = I(1) << 32;
constexpr S K = 1 << 30;

struct Counts {
    int roots = 0, pairs = 0, ties = 0, integral = 0, polarity = 0;
};

I floor_div(I x, I d) {
    return x/d - (x%d < 0);
}

void check(S a, S b, Root root, S q, Counts& count) {
    const I product = I(b)*root.quotient;
    const I x = a-q*floor_div(a, K);
    const I y = I(b)*root.value-q*floor_div(product, R);
    const I sum = x+y-q, delta = y-x;
    assert(-R/2 <= sum && sum < R/2 && -R/2 <= delta && delta < R/2);
    ++count.pairs;
    count.ties += U(product) == R/2;
    count.integral += U(product) == 0;

    const S c = q/2, offset = 1-c;
    const U w = U(root.value)*(2u-U(q));
    const U j = U((a>>30)+offset);
    const U h = U((product+offset*R)>>32);
    const U plain = U(a)-j*U(q);
    const U positive = U(b)*w-h;
    const U negative = U(b)*(0u-w)+h;
    const U first = positive*U(q)-plain;
    const U second = negative*U(-q)-plain;
    assert(first == U(delta) && second == U(delta));
    assert(2u*plain+1u+first == U(sum) && 2u*plain+1u+second == U(sum));

    const U flipped = U((a>>30)+c)*U(q)-U(a);
    const U pending = U(b)*w-U((product+c*R)>>32);
    const U weighted = pending*U(q);
    assert(weighted+flipped == U(delta) && weighted+(~flipped) == U(sum));
    assert(weighted-flipped != U(sum));

    // A wrong stored polarity is invisible precisely when twice the
    // original low product vanishes. Check both signs even on aliases.
    const bool visible = 2u*U(b)*U(root.value) != 0;
    assert((((U(b)*(0u-w)-h)*U(q)-plain) != U(delta)) == visible);
    assert((((U(b)*w+h)*U(-q)-plain) != U(delta)) == visible);
    count.polarity += visible;

    for (bool reversed : {false, true}) {
        S left = reversed ? b : a, right = reversed ? a : b;
        detail::split(left, right, root, q, -q, reversed, false);
        assert(left == (reversed ? delta : sum));
        assert(right == (reversed ? sum : delta));
    }
}

void sample(Root root, S q, std::mt19937& rng, Counts& count) {
    ++count.roots;
    const U t = U(root.quotient);
    assert(t != 0);
    const S tie = S(-(R/2)/(t & (0u-t)));
    assert(U(tie)*t == R/2);
    const S opposite = tie == INT32_MIN ? 0 : -tie;
    for (S a : {INT32_MIN, -K-1, -K, -K+1, -1, 0, 1, K-1, K, K+1, INT32_MAX})
        for (S b : {INT32_MIN, INT32_MAX, -q, -q/2, -1, 0, 1, q/2, q, tie, opposite})
            check(a, b, root, q, count);
    for (int i = 0; i < 4; ++i) {
        const S a = S(I(rng())-R/2);
        const S b = S(I(rng())-R/2);
        check(a, b, root, q, count);
    }
}

template<int Base>
void layers(const Bank& bank, S q, std::mt19937& rng, Counts& count) {
    for (int i : {0, Base/2-1, Base/2, Base-1}) {
        const int start = Base+i;
        const auto f0 = detail::layer_roots<false,Base,0>(&bank, start);
        const auto f2 = detail::layer_roots<false,Base,2>(&bank, start);
        const auto i1 = detail::layer_roots<true,Base,1>(&bank, start);
        const auto i3 = detail::layer_roots<true,Base,3>(&bank, start);
        sample(f0.group[0], q, rng, count);
        for (Root w : f2.group) sample(w, q, rng, count);
        for (Root w : i1.group) sample(w, q, rng, count);
        for (Root w : i3.group) sample(w, q, rng, count);
    }
}
} // namespace

int main() {
    auto bank = std::make_unique<pair_transform::Bank>();
    std::mt19937 rng(2026122401u);
    std::set<S> seen;
    Counts count;
    S q;
    while (std::cin >> q) {
        assert(810024961 <= q && q <= 1103626241 && q%(1<<19) == 1);
        assert(seen.insert(q).second && U(q)*(2u-U(q)) == 1u);
        detail::make_roots(bank.get(), q);
        layers<512>(*bank, q, rng, count);
        layers<8192>(*bank, q, rng, count);
    }
    assert(std::cin.eof() && seen.size() == 64);
    assert(count.roots == 64*2*4*15 && count.pairs == 125*count.roots);
    assert(count.ties >= count.roots && count.integral >= count.roots);
    assert(0 < count.polarity && count.polarity < count.pairs);
    std::cout << "Fields " << seen.size() << " root slots " << count.roots
              << " pairs " << count.pairs << " half ties " << count.ties
              << " integral " << count.integral << " polarity detections per sign "
              << count.polarity << " complement detections " << count.pairs << '\n';
}

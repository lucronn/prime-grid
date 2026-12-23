// Compare generated conversion and reduction paths to a direct sixteen-term square.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <memory>
#include <random>
#include "compressed.cuh"
#include "exact.cuh"
#include "joined.cuh"
#include "chained.cuh"

namespace {
using oriented::I;
using oriented::S;
using oriented::U;
using Vector = std::array<S,16>;
constexpr int deep = 1 << 17;
constexpr I radix = I(1)<<32;
constexpr S limit = 2147483647;
using Wide = __int128_t;

S mod(I v, S q) {
    const I r = v%q;
    return S(r < 0 ? r+q : r);
}

S center(I v, S q) {
    const S r = mod(v,q);
    return r>q/2 ? r-q : r;
}

int reverse17(int x) {
    int answer = 0;
    for (int k=0; k<17; ++k) {
        answer = 2*answer+(x&1);
        x >>= 1;
    }
    return answer;
}

Vector square(const Vector& input, S wrap, S q) {
    Vector result{};
    for (int i=0; i<16; ++i) {
        for (int j=0; j<16; ++j) {
            const int k = (i+j)%16;
            const I term = I(input[i])*input[j]%q;
            result[k] = mod(result[k]+term*(i+j>=16 ? wrap : 1),q);
        }
    }
    return result;
}

Vector sample(int test, S q, std::mt19937_64& rng) {
    const S edge[] = {limit,-limit,0,1,-1,q,-q,q/2,-q/2,1<<29,-(1<<29),1<<30,-(1<<30)};
    Vector x;
    for (int i=0; i<16; ++i) {
        if (test<13) x[i] = edge[(test+5*i)%13];
        else x[i] = std::uniform_int_distribution<S>(-limit,limit)(rng);
    }
    return x;
}

void check_row(const Vector& input, S w, S inv, int i, S q,
               const compressed::Bank* small, const exact::Bank* full,
               const joined::Bank* add, const chained::Bank* chain) {
    const int start = i+deep;
    Vector moved = input;
    if (i&2) std::rotate(moved.begin(),moved.begin()+8,moved.end());
    Vector a = moved, b = moved, c = moved, d = moved;
    compressed::detail::run<false,1,deep>(a.data(),q,small,start);
    exact::detail::run<false,1,deep>(b.data(),q,full,start);
    joined::detail::run<false,1,deep>(c.data(),q,add,start);
    chained::detail::run<false,1,deep>(d.data(),q,chain,start);
    assert(a==b && a==c && a==d);
    const I weight = (i&2) ? inv : w;
    for (int j=0; j<8; ++j) {
        assert(a[j]==center(moved[j]+weight*moved[j+8],q));
        assert(a[j+8]==center(moved[j]-weight*moved[j+8],q));
    }
    compressed::detail::terminal(a.data(),q,small,start);
    exact::detail::terminal(b.data(),q,full,start);
    joined::detail::terminal(c.data(),q,add,start);
    chained::detail::terminal(d.data(),q,chain,start);
    assert(a==b && c==d);
    const S wrap = mod(I(w)*w,q);
    const auto target = square(input,wrap,q);
    const auto wrong_sign = square(input,-wrap,q);
    bool reject_scale = false, reject_sign = false;
    for (int j=0; j<16; ++j) {
        assert(mod(I(a[j])-c[j],q)==0);
        const S raw = mod(radix*c[j],q);
        const S recovered = mod(I(raw)*((i&2) ? wrap : 1),q);
        assert(recovered==mod(2LL*target[j],q));
        reject_scale |= recovered!=target[j];
        reject_sign |= recovered!=mod(2LL*wrong_sign[j],q);
    }
    assert(reject_scale && reject_sign);
}
} // namespace

int main() {
    auto small = std::make_unique<compressed::Bank>();
    auto full = std::make_unique<exact::Bank>();
    auto add = std::make_unique<joined::Bank>();
    auto chain = std::make_unique<chained::Bank>();
    std::mt19937_64 rng(20261221994ULL);
    int fields = 0, selectors = 0, changed = 0, rows = 0, damaged_weights = 0;
    S q;
    while (std::cin >> q) {
        ++fields;
        compressed::detail::make_roots(small.get(),q);
        exact::detail::make_roots(full.get(),q);
        joined::detail::make_roots(add.get(),q);
        chained::detail::make_roots(chain.get(),q);
        const S root = dither_ntt::detail::root_of_order(4*deep,q);
        const auto unit = small->first[compressed::detail::unit_slot];
        I w = root;
        const I step = w*w%q;
        for (int j=0; j<deep; ++j, w=w*step%q) {
            const int i = reverse17(j);
            const I inv = oriented::rounded_high(full->back[i],q);
            assert(mod(w*inv,q)==1 && center(w,q)==oriented::rounded_high(full->tail[deep+i],q));
            const S high = (i&2) ? full->back[i] : full->tail[deep+i];
            assert(small->tail[i]==high);
            const I weight = center((i&2) ? inv : w,q);
            const Wide code = Wide(high)*radix+full->tail[i];
            const Wide error = code*q-Wide(weight)*radix*radix;
            assert(error>=-q/2 && error<=q/2);
            const auto alt = compressed::detail::expand_weight(high,-q,unit);
            assert(alt.value==high && std::abs(I(alt.quotient)-full->tail[i])<=1);
            changed += alt.quotient!=full->tail[i];
            ++selectors;
            if (j<4 || j>=deep-4 || (i<8) || i==73111) {
                for (int test=0; test<24; ++test) {
                    check_row(sample(test,q,rng),S(w),S(inv),i,q,
                              small.get(),full.get(),add.get(),chain.get());
                    ++rows;
                }
                Vector x{};
                x[8] = 1;
                auto y = x;
                exact::detail::run<false,1,deep>(x.data(),q,full.get(),deep+i);
                std::swap(full->back[i],full->tail[deep+i]);
                exact::detail::run<false,1,deep>(y.data(),q,full.get(),deep+i);
                std::swap(full->back[i],full->tail[deep+i]);
                assert(x!=y);
                ++damaged_weights;
            }
        }
    }
    assert(fields==64 && selectors==fields*deep && changed>0);
    std::cout << "Fields, deep selectors, differing limbs, local rows, matched words, "
                 "damaged weights, scale and sign controls each "
              << fields << " " << selectors << " " << changed << " " << rows << " "
              << 16*rows << " " << damaged_weights << " " << rows << "\n";
}

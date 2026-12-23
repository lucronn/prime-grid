// Test the generated terminal against direct ordered coefficients and all inverse roots.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include "skipped.cuh"
#include "both.cuh"
#include "quarter.cuh"
#include "oracle.hpp"

namespace {
using oriented::W;

void check_square(const Vector& source, int i, S q, S w, I unit_pad, I root_pad,
                  const skipped::Bank* control, const both::Bank* fused, const quarter::Bank* fixed) {
    const int start = i+deep;
    Vector a = source;
    if (i&2) std::rotate(a.begin(),a.begin()+8,a.end());
    Vector b = a, c = a;
    skipped::detail::run<false,1,deep>(a.data(),q,control,start);
    both::detail::run<false,1,deep>(b.data(),q,fused,start);
    quarter::detail::run<false,1,deep>(c.data(),q,fixed,start);
    assert(a==b && b==c);
    skipped::detail::terminal(a.data(),q,control,start);
    both::detail::terminal(b.data(),q,fused,start);
    quarter::detail::terminal(c.data(),q,fixed,start);
    const S wrap = mod(I(w)*w,q);
    const auto expected = square(source,wrap,q);
    const auto wrong = square(source,-wrap,q);
    bool reject_sign = false, reject_scale = false;
    for (int j=0; j<16; ++j) {
        const I pad = j<8 ? unit_pad : root_pad;
        for (S x : {b[j],c[j]}) assert(-pad<=x && x<=q+pad);
        assert(mod(I(b[j])-a[j],q)==0 && mod(I(c[j])-a[j],q)==0);
        const S raw = mod(radix*b[j],q);
        const S recovered = mod(I(raw)*((i&2) ? wrap : 1),q);
        assert(recovered==mod(2LL*expected[j],q));
        reject_sign |= recovered!=mod(2LL*wrong[j],q);
        reject_scale |= recovered!=expected[j];
    }
    assert(reject_sign && reject_scale);
}
} // namespace

int main() {
    auto control = std::make_unique<skipped::Bank>();
    auto fused = std::make_unique<both::Bank>();
    auto fixed = std::make_unique<quarter::Bank>();
    std::mt19937_64 rng(20261222591ULL);
    int fields = 0, selectors = 0, rows = 0, omitted = 0, wrong_sign = 0;
    S q;
    while (std::cin >> q) {
        ++fields;
        skipped::detail::make_roots(control.get(),q);
        both::detail::make_roots(fused.get(),q);
        quarter::detail::make_roots(fixed.get(),q);
        static_assert(sizeof(*control)==sizeof(*fused) && sizeof(*control)==sizeof(*fixed));
        assert(!std::memcmp(control.get(),fused.get(),sizeof(*control)));
        assert(!std::memcmp(control.get(),fixed.get(),sizeof(*control)));
        const S root = dither_ntt::detail::root_of_order(4*deep,q);
        I w = root;
        const I step = w*w%q;
        const I h = q/2;
        const I cap = 2*h*(h+7*((h*h+radix/2*q)/radix));
        const I high = (cap+radix-1)/radix;
        const I unit_pad = (high*std::abs(radix-4*I(q))+radix-1)/radix;
        const I root_pad = (high*h+std::max(radix/2*h+q,radix/4*q))/radix;
        const U unit = U((W(q-1)*U(q-1)) >> 32);
        assert(I(unit)*radix==I(q-1)*(q-1));
        for (int j=0; j<deep; ++j, w=w*step%q) {
            const int i = reverse17(j);
            const auto inv = both::detail::load<deep,true>(fused.get(),i+deep,q);
            assert(mod(w*inv.value,q)==1 && inv.value==center(inv.value,q));
            assert(std::abs(radix*inv.value-I(q)*inv.quotient)<=h);
            const U v = U(inv.value)*(U(q)-2u);
            const U e = U((W(v)*U(q)+(W(1)<<31)) >> 32);
            assert(I(e)*radix-I(q)*v==inv.value);
            const I dot = (high-2)*radix + U(rng() | (W(1)<<31));
            assert(dot>0 && dot<=cap);
            for (I value : {dot,-dot}) {
                const S a = both::detail::joined_unit(value,unit,q);
                const S b = both::detail::joined_root(value,inv,v,e,inv.quotient>>1,q);
                const S c = quarter::detail::joined_root(value,inv,v,e,inv.value<0 ? -(1<<30) : 1<<30,q);
                assert(-unit_pad<=a && a<=q+unit_pad && mod(value,q)==mod(radix*a,q));
                assert(mod(radix*b,q)==mod(I(inv.value)*mod(value,q),q));
                assert(mod(I(b)-c,q)==0);
                for (S x : {b,c}) assert(-root_pad<=x && x<=q+root_pad);
            }
            const S uncorrected = both::detail::joined_root(dot,inv,v,e,0,q);
            omitted += uncorrected < -root_pad || uncorrected > q+root_pad;
            // Sign-extend L in the quotient only. Preserve H and the original input.
            const I hi = dot>>32;
            const W bad = W(I(S(U(dot)))*v) + W(hi*inv.quotient) + W(I(inv.quotient>>1));
            const S signed_limb = S(U(hi)*U(inv.value)+U(dot)*e-U(q)*U(bad>>32));
            wrong_sign += mod(radix*signed_limb,q)!=mod(I(inv.value)*mod(dot,q),q);
            ++selectors;
            if (j%8192==j/8192) {
                for (int test=0; test<24; ++test) {
                    check_square(sample(test,q,rng),i,q,S(w),unit_pad,root_pad,
                                 control.get(),fused.get(),fixed.get());
                    ++rows;
                }
            }
        }
    }
    assert(fields==64 && selectors==fields*deep && rows==fields*16*24);
    assert(omitted>0 && wrong_sign==selectors);
    std::cout << "All selectors, direct rows, coefficients, out of bound with no bias, wrong limb "
              << selectors << ' ' << rows << ' ' << 16*rows << ' ' << omitted << ' ' << wrong_sign << '\n';
}

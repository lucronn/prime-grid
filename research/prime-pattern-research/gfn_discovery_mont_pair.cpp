// Replay both emitted paired layers with independently generated field roots.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <gfn_pair_transform.cuh>

namespace {
using namespace pair_transform;
using oriented::I;
constexpr I R = I(1)<<32;
constexpr I L = R/2;

struct Counts {
    int settings = 0, pairs = 0, reversals = 0, wrong_order = 0, wrong_sign = 0;
};

template<int Base, int Depth, int Group>
void check(const Bank* bank, S q, int start, Counts& counts) {
    constexpr int width = 1 << Depth;
    constexpr int n = Base*width;
    const int index = (start-Base)*width+Group;
    int reflected = 0;
    for (int bit=1; bit<n; bit*=2)
        reflected = 2*reflected+int(bool(index&bit));
    int exponent = 2*reflected+1;
    if (index&2) exponent = (Depth<2 ? 4*n : 2*n)-exponent;
    using namespace dither_ntt::detail;
    const U root = power(root_of_order(4*n,q),exponent,q);
    const I w = root>U(q/2) ? I(root)-q : I(root);
    const auto slots = detail::layer_roots<false,Base,Depth>(bank,start);
    const auto slot = slots.group[Group];
    assert(slot.value==w && U(slot.quotient)*U(q)==0u-U(w));
    ++counts.settings;

    constexpr bool reverse = Depth>=2 && (Group&2);
    const std::array<S,9> edges = {INT32_MIN+1,-q,-(q/2),-1,0,1,q/2,q,INT32_MAX};
    for (S x : edges) {
        for (int j=-1; j<int(edges.size()); ++j) {
            const S y = j<0 ? INT32_MIN : edges[j];
            S a = reverse ? y : x;
            S b = reverse ? x : y;
            detail::column_pair<false,Base,Depth,Group>(a,b,q,bank,slot);
            const I first = reverse ? y*w-x : y*w+x;
            const I second = reverse ? y*w+x : y*w-x;
            assert((I(a)*R-first)%q==0 && (I(b)*R-second)%q==0);
            const I cap = (q*L+std::abs(y*w)+std::abs(I(x)))/R;
            assert(std::abs(I(a))<=cap && std::abs(I(b))<=cap && cap<L);
            counts.wrong_order += (I(b)*R-first)%q!=0;
            counts.wrong_sign += (I(a)*R+first)%q!=0;
            counts.reversals += reverse;
            ++counts.pairs;
        }
    }
}
} // namespace

int main() {
    std::vector<Bank> bank(1);
    Counts counts;
    S q;
    while (std::cin>>q) {
        detail::make_roots(bank.data(),q);
        for (int i=2; i<4; ++i) {
            check<2,2,0>(bank.data(),q,i,counts);
            check<2,2,1>(bank.data(),q,i,counts);
            check<2,2,2>(bank.data(),q,i,counts);
            check<2,2,3>(bank.data(),q,i,counts);
        }
        for (int i=32; i<64; ++i) {
            check<32,1,0>(bank.data(),q,i,counts);
            check<32,1,1>(bank.data(),q,i,counts);
        }
    }
    assert(counts.settings==64*72 && counts.pairs==counts.settings*90);
    assert(counts.reversals==64*4*90 && counts.wrong_order && counts.wrong_sign);
    std::cout << "Settings, pairs, reversed, wrong order, wrong sign "
              << counts.settings << " " << counts.pairs << " " << counts.reversals
              << " " << counts.wrong_order << " " << counts.wrong_sign << "\n";
}

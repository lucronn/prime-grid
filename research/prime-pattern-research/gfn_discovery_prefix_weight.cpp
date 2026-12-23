// Verify preweighted paired rows against the ordinary Montgomery dots and bank.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
#include <gfn_discovery_direct_carry.cuh>
#include <gfn_pair_transform.cuh>

namespace {
using namespace direct;
constexpr S limits[] = {
#include "limits.inc"
};
constexpr S max_h = 10800829;
constexpr S max_level = 13;
constexpr int corners = 1 << 9;
constexpr int samples = corners + 256;

S draw(std::mt19937_64& gen, S cap, int index, int position) {
    if (index < corners) return (index >> position) & 1 ? cap : -cap;
    return S(I(gen() % (2*cap+1))-cap);
}

I scalar(const Projection& y, S previous, const Row& row, int field) {
    if (field >= 5)
        return I(row.weight[0])*y.h + I(row.weight[1])*previous
            + I(row.weight[2])*y.terms[field-5];
    I total = I(previous)*row.weight[7];
    for (int j=0; j<7; ++j) total += I(y.terms[j])*row.weight[j];
    return total;
}

template<int A>
void verify(const std::vector<pair_transform::Bank>& bank, std::mt19937_64& gen) {
    constexpr auto plain = parameters<A>();
    constexpr auto upper = twisted<A>();
    int wrong_root = 0, omitted_previous = 0, changed = 0;
    for (int n=0; n<samples; ++n) {
        Projection y{};
        for (int j=0; j<6; ++j) y.terms[j] = draw(gen,limits[j],n,j);
        for (int j=0; j<6; j+=2) y.common += W(I(y.terms[j])*y.terms[j+1]);
        y.terms[6] = draw(gen,max_level,n,6);
        y.terms[7] = n&1;
        y.h = draw(gen,max_h,n,7);
        const S previous = draw(gen,max_h,n,8);
        auto z = y;
        U first[11], second[11];
        const auto bit = emit<A>(y,previous,first,1);
        const auto weighted_bit = emit<A,true>(z,previous,second,1);
        assert(bit == weighted_bit && bit == ((n^previous)&1));
        for (int j=0; j<11; ++j) {
            const S q = plain.q[j];
            const auto w = bank[j].first[1];
            const I root = w.value;
            const S a = S(first[j]), b = S(second[j]);
            assert((root*root+1)%q == 0);
            assert(std::abs(I(a)) < q && std::abs(I(b)) < q);
            const I raw = scalar(y,previous,plain.output[j],j);
            const I twisted_raw = scalar(y,previous,upper.output[j],j);
            assert(reduce(W(raw),q) == a && reduce(W(twisted_raw),q) == b);
            assert((I(a)*root-b)%q == 0);
            const S old = oriented::times(a,w,q);
            changed += old != b;
            wrong_root += (I(a)*root+b)%q != 0;
            const int prev = j<5 ? 7 : 1;
            const I damage = I(previous)*(I(plain.output[j].weight[prev])-upper.output[j].weight[prev]);
            omitted_previous += damage%q != 0;
            S left = a, right = b;
            pair_transform::detail::prefix_pair(left,right);
            assert(I(left) == I(a)+b && I(right) == I(a)-b);
            assert((I(left)-a-old)%q == 0 && (I(right)-a+old)%q == 0);
        }
    }
    assert(changed && wrong_root == 11*samples && omitted_previous == 11*samples);
    std::cout << "Multiplier, pair checks, changed representatives, root and coefficient faults "
              << A << " " << 11*samples << " " << changed << " " << wrong_root
              << " " << omitted_previous << std::endl;
}
}

int main() {
    const auto banks = pair_transform::roots();
    std::mt19937_64 gen(20261222711ULL);
    verify<1>(banks,gen);
    verify<3>(banks,gen);
}

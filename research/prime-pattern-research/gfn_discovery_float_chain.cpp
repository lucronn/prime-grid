// Full-length host replay of the packed work image and both carry streams.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include "octet_host.hpp"
#include "gfn_discovery_float_pack.h"
#include "gfn_discovery_parity_oracle.h"
#include <gfn_discovery_direct_carry.cuh>
#include "stream_order.hpp"

void packed_square(float_pack::Split data, int field, int q);

namespace {
namespace ref = parity_oracle;
using direct::U;
using direct::S;
using float_pack::rows;
using float_pack::span;
constexpr int n = ref::n, pitch = 4096, fields = 12;
static_assert(n==pitch*rows && std::size(order)==256 && std::size(ref::prime)==fields);

struct Image {
    std::vector<S> large = std::vector<S>(8*n);
    std::vector<uint16_t> low = std::vector<uint16_t>(4*n);
    std::vector<int8_t> high = std::vector<int8_t>(4*n);
    float_pack::Split small{low.data(),high.data()};

    static int address(int j, int i) {
        const int col = i%pitch, row = i/pitch;
        if (j<8) return (col/32*8+j)*rows*32+row*32+col%32;
        return (col/16*4+j-8)*span+float_pack::position<false>(row,col%16);
    }

    S get(int j, int i) const {
        const int at = address(j,i);
        return j<8 ? large[at] : small.load(at);
    }

    void put(int j, int i, S value) {
        const int at = address(j,i);
        if (j<8) large[at] = value;
        else {
            assert(std::abs(value)<(1<<23));
            small.store(at,value);
        }
    }
};

void square(Image& data) {
    std::vector<pair_transform::Bank> bank(1);
    std::vector<U> big(n);
    for (int j=0; j<fields; ++j) {
        const int q = int(ref::prime[j]);
        if (j<8) {
            pair_transform::detail::make_roots(bank.data(),q);
            for (int i=0; i<n; ++i) big[i] = U(data.get(j,i));
            transform::replay(big.data(),bank.data());
            for (int i=0; i<n; ++i) data.put(j,i,S(big[i]));
        } else {
            packed_square(data.small,j-8,q);
        }
    }
}

template<int A, bool Inverse>
void check(const Image& data) {
    for (int i=0; i<n; ++i) {
        ref::Wide value;
        if constexpr (A==1) value = Inverse ? ref::first_shape(i) : ref::first_digit(i);
        else value = Inverse ? ref::second_coefficient(i) : ref::second_digit(i);
        for (int j=0; j<fields; ++j) {
            const auto q = ref::prime[j];
            const auto gain = Inverse ? (A==1 ? ref::initial_square[j] : ref::normalization[j])
                                      : ref::scale[j];
            const int64_t x = data.get(j,i);
            assert(std::abs(x)<q && (int64_t(value%q)*gain-x)%q==0);
            if constexpr (Inverse) assert(std::abs(x)<=ref::limit[j]);
        }
    }
    std::cout << "Multiplier, inverse, verified words " << A << " " << Inverse
              << " " << n*fields << std::endl;
}

struct Edge {
    direct::First first;
    S slope;
};

template<int A>
void carry(Image& data) {
    auto load = [&](int i) {
        U words[fields];
        for (int j=0; j<fields; ++j) words[j] = U(data.get(j,i));
        return direct::recover<A>(words,1);
    };
    auto draw = [](int i){return i%2 ? 65532u : 4u;};
    std::array<Edge,2*rows> edges{};
    int wrap_faults = 0, seam_faults = 0, unit_faults = 0, equivalent = 0;
    for (int half : order) {
        const int arc = half/128;
        for (int row=0; row<rows; ++row) {
            Edge& prev = edges[arc*rows+row];
            const int first = row*pitch+16*half;
            if (half%128==0) {
                const int last = (first+n-1)%n;
                const auto earlier = load(last-1);
                prev.first = load(last);
                prev.slope = direct::project<A>(prev.first,earlier.sent,draw(last)).h;
                if (first==0) {
                    for (auto& x : prev.first.sent) x = -x;
                    prev.slope = -prev.slope;
                }
            }
            for (int i=first; i<first+16; ++i) {
                auto current = load(i);
                auto projected = direct::project<A>(current,prev.first.sent,draw(i));
                U out[fields];
                direct::emit<A>(projected,prev.slope,out,1);
                if (i==0 || (arc && i==first && half==128)) {
                    auto damaged = prev;
                    for (auto& x : damaged.first.sent) x = -x;
                    auto bad = direct::project<A>(current,damaged.first.sent,draw(i));
                    U wrong[fields];
                    direct::emit<A>(bad,-damaged.slope,wrong,1);
                    bool differs = false;
                    for (int j=0; j<fields; ++j)
                        differs |= (int64_t(S(wrong[j]))-S(out[j]))%ref::prime[j]!=0;
                    equivalent += !differs && !std::equal(out,out+fields,wrong);
                    if (i==0) wrap_faults += differs;
                    else seam_faults += differs;
                    // A one-unit slope fault must change the emitted digit
                    // by exactly one, even if both sign errors cancel.
                    direct::emit<A>(projected,prev.slope+1,wrong,1);
                    for (int j=0; j<fields; ++j) {
                        const int64_t delta = int64_t(S(wrong[j]))-S(out[j]);
                        assert((delta-ref::scale[j])%ref::prime[j]==0 && delta!=0);
                    }
                    ++unit_faults;
                }
                for (int j=0; j<fields; ++j) data.put(j,i,S(out[j]));
                prev = {current,projected.h};
            }
        }
    }
    std::cout << "Sign faults changing wrap, second stream, representatives only, unit faults "
              << wrap_faults << " " << seam_faults << " " << equivalent
              << " " << unit_faults << std::endl;
    assert(unit_faults==rows+1);
    if constexpr (A==1) assert(wrap_faults==1 && seam_faults==rows);
    // For this dense second input r = raw+mS, hence b = -m and h = 3m.
    // Changing both predecessor signs leaves 3b+h equal to zero.
    else assert(wrap_faults==0 && seam_faults==0);
}
} // namespace

int main() {
    Image data;
    for (int j=0; j<fields; ++j) {
        assert(ref::prime[j]==direct::parameters<1>().q[j]);
        for (int i=0; i<n; ++i) {
            auto v = ref::initial[j][i>=ref::r];
            if (v>ref::prime[j]/2) v -= ref::prime[j];
            data.put(j,i,S(v));
        }
    }
    square(data);
    check<1,true>(data);
    carry<1>(data);
    check<1,false>(data);
    square(data);
    check<3,true>(data);
    carry<3>(data);
    check<3,false>(data);
}

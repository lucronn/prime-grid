// Compare the parity pipeline with full-pitch signed carries on a single host thread.
#include <gfn_dither_carry.cuh>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>

namespace {
using namespace dither_carry;
constexpr U pitch = 4096;
constexpr U width = 32;
constexpr U rows = size/pitch;
constexpr U tiles = pitch/width;
constexpr U plane = rows*width;

template<int A>
void check() {
    constexpr Plan plan = parameters<A>();
    std::mt19937 random(2026122201u + A);
    std::vector<U> input(fields*size), output(fields*size), narrow(fields*plane);
    std::vector<uint8_t> parity(size), next(size,2), expected(size,2);
    std::vector<uint16_t> draws(size);
    for (U i=0; i<size; ++i) {
        parity[i] = random()&1;
        draws[i] = uint16_t(random());
        for (int j=0; j<fields; ++j) {
            const U q = plan.q[j];
            input[j*size+i] = random()%(2*q+1)-q;
        }
    }
    U errors_if_local = 0, errors_if_stale = 0;
    for (U first=0; first<rows; first+=16) {
        std::array<Quotient,16> previous{};
        std::array<Slope,16> slopes{};
        std::array<U,32> edges{};
        for (U warp=0; warp<16; ++warp) {
            const U i = ((first+warp)*pitch-1)&(size-1);
            Lift x;
            const Slope prior = lift<true,A>(input.data(),parity.data(),size,i-1,x);
            slopes[warp] = lift<true,A>(input.data(),parity.data(),size,i,x);
            previous[warp] = quotient<true,A>(x,prior,i,draws[i]);
            edges[16+warp] = previous[warp].parity;
        }
        for (U tile=0; tile<tiles; ++tile) {
            for (U warp=0; warp<16; ++warp) {
                const U row = first+warp;
                const U base = row*pitch+tile*width;
                const U local = row*width;
                const U edge = (tile&1)*16+warp;
                const bool held = tile==tiles-1;
                if (!held) {
                    for (int j=0; j<fields; ++j)
                        std::copy_n(input.data()+j*size+base,width,narrow.data()+j*plane+local);
                }
                std::array<Lift,width> weights{};
                std::array<Quotient,width> z{};
                for (U col=0; col<width; ++col) {
                    const U i = base+col;
                    Lift reference;
                    const auto s = lift<true,A>(input.data(),parity.data(),size,i,reference);
                    const auto t = lift_at<true,A>(held ? input.data() : narrow.data(),parity.data(),
                                                  held ? size : plane,held ? i : local+col,weights[col],i);
                    assert(s.hi==t.hi && s.lo==t.lo);
                    assert(reference.diagonal==weights[col].diagonal);
                    for (int k=0; k<12; ++k) assert(reference.t[k]==weights[col].t[k]);
                    if (!held && !(col&1)) {
                        const U k = (local+col)/2;
                        errors_if_local += (parity[k]^parity[k+plane/2]) != reference.diagonal;
                    }
                    z[col] = quotient<true,A>(weights[col],slopes[warp],i,draws[i]);
                    slopes[warp] = s;
                }
                edges[edge] = z.back().parity;
                errors_if_stale += edges[edge]!=edges[edge^16];
                for (U col=0; col<width; ++col) {
                    const U i = base+col;
                    Quotient prior = previous[warp];
                    prior.parity = col ? z[col-1].parity : edges[edge^16];
                    assert(prior.parity==previous[warp].parity);
                    emit<A>(weights[col],z[col],previous[warp],output.data(),expected.data(),size,i);
                    emit_at<A>(weights[col],z[col],prior,narrow.data(),next.data(),plane,i,local+col);
                    assert(next[i]==expected[i] && next[i]<=1);
                    for (int j=0; j<fields; ++j)
                        assert(narrow[j*plane+local+col]==output[j*size+i]);
                    previous[warp] = z[col];
                }
            }
        }
    }
    assert(errors_if_local && errors_if_stale);
    std::printf("Multiplier %d matched %u words, %u parity bits, wrong index %u, wrong edge %u\n",
                A,fields*size,size,errors_if_local,errors_if_stale);
}
} // namespace

int main() {
    check<1>();
    check<3>();
}

// Exercise the staged ring bodies at their original pitch and warp boundaries.
#include <warp.h>

namespace {
using namespace ring;
namespace dc = dither_carry;

enum class Fault { clean, projection, parity, correction };

template<int A>
void check() {
    std::unique_ptr<U[]> work(new U[fields*length]), expected(new U[fields*length]);
    std::vector<U> current(fields*plane);
    std::vector<uint8_t> parity(length), next(length), reference(length);
    std::vector<uint16_t> draws(length);
    std::mt19937 random(2026122233u+A);
    for (auto& bit : parity) bit = random()&1;
    constexpr auto plan = dc::parameters<A>();
    int checked = 0, controls = 0;
    for (int first=0; first<rows; first+=warps) {
        Residues prev{};
        S last = 0;
        for (int k=-2; k<warps*pitch; ++k) {
            const int i = (first*pitch+k+length)%length;
            draws[i] = uint16_t((random()&65532u)|2u);
            for (int j=0; j<fields; ++j) {
                const U bound = 3u*plan.q[j]/4;
                work[j*length+i] = U(random()%(2*bound+1))-bound;
            }
            Lift x;
            dc::lift_at<false,A>(work.get(),parity.data(),length,i,x,i);
            if (k>=-1) {
                const S h = dc::correction<false,A>(x,prev,i,draws[i]);
                if (k>=0)
                    dc::emit_at<false,A>(x,h,last,expected.get(),reference.data(),length,i,i);
                last = h;
            }
            prev = x.current;
        }

        CarryStorage storage{};
        std::array<Lane,threads> startup;
        for (int i=0; i<threads; ++i) {
            threadIdx.x = i;
            startup[i] = initialize<A>(work.get(),draws.data(),storage,first,parity.data());
        }
        for (int i=0; i<width; ++i) startup[i].frame.resume();
        for (auto lane : startup) lane.finish();
        std::array<S,threads> edge{};
        for (int i=0; i<threads; ++i) edge[i] = storage.edge[i/width];

        for (int tile=0; tile<tiles; ++tile) {
            for (int ordinal=0; ordinal<warps; ++ordinal) {
                const int warp = tile%2 ? ordinal : warps-1-ordinal;
                const int row = first+warp;
                const int base = row*pitch+tile*width;
                const int local = row*width;
                const auto simulate = [&](CarryStorage& shared, auto& cache, Fault fault) {
                    std::array<Lane,width> lanes;
                    for (int col=0; col<width; ++col) {
                        next[base+col] = 255;
                        for (int j=0; j<fields; ++j)
                            current[j*plane+local+col] = tile==tiles-1 ? 0u : work[j*length+base+col];
                        threadIdx.x = warp*width+col;
                        lanes[col] = advance<A>(work.get(),current.data(),draws.data(),shared,
                                               first,tile,parity.data(),next.data(),cache[threadIdx.x]);
                    }
                    const int incoming = 33*warp+(tile%2)*32;
                    if (fault==Fault::projection) shared.words[tile%5][incoming] ^= 1;
                    if (fault==Fault::parity) shared.bits[incoming] ^= 1;
                    for (int col=0; col<width; ++col) {
                        threadIdx.x = warp*width+col;
                        lanes[col].frame.resume();
                    }
                    if (fault==Fault::correction) Shuffle::sent[31] ^= 2;
                    for (int col=width-1; col>=0; --col) lanes[col].finish();
                    int bad_words = 0, bad_bits = 0;
                    for (int col=0; col<width; ++col) {
                        bad_bits += next[base+col]!=reference[base+col];
                        for (int j=0; j<fields; ++j)
                            bad_words += current[j*plane+local+col]!=expected[j*length+base+col];
                    }
                    if (fault==Fault::clean) {
                        assert(bad_words==0 && bad_bits==0);
                        checked += width;
                    } else {
                        assert(bad_words>0);
                        if (fault==Fault::correction) assert(bad_words==fields && bad_bits==0);
                        if (fault==Fault::parity) assert(bad_bits>=1);
                        ++controls;
                    }
                };
                if ((warp==0 || warp==warps-1) && (tile<2 || tile>=tiles-2)) {
                    for (Fault fault : {Fault::projection,Fault::parity,Fault::correction}) {
                        auto damaged = storage;
                        auto cache = edge;
                        simulate(damaged,cache,fault);
                    }
                }
                simulate(storage,edge,Fault::clean);
            }
        }
    }
    assert(checked==length && controls==24*(rows/warps));
    // The guarded range no longer applies after a scratch fault. Exercise the
    // actual signed-word operations under UBSan, including the negative wrap.
    for (U fault : {0x80000000u, 0x7fffffffu, 0xffffffffu, 0u}) {
        for (int j=0; j<fields; ++j) work[j*length] = fault ? fault : random();
        Lift x;
        dc::lift_at<true,A>(work.get(),parity.data(),length,0,x,0);
        const S h = dc::correction<true,A>(x,x.current,0,draws[0]);
        dc::emit_at<true,A>(x,h,S(fault),current.data(),next.data(),plane,0,0);
        assert(next[0]<=1);
    }
    std::printf("Multiplier %d matched %d words and %d parities, detected %d faults\n",
                A,fields*checked,checked,controls);
}
}

int main() {
    check<1>();
    check<3>();
}

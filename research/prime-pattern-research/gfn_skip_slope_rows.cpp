// One host thread advances each lane to the next collective before
// resuming any of its peers. The generated bodies own all storage indices.
#include <gfn_dither_carry.cuh>
#include <array>
#include <cassert>
#include <coroutine>
#include <cstdio>
#include <exception>
#include <memory>
#include <random>
#include <vector>

namespace pair_transform {
struct Bank {};
constexpr int fields = dither_carry::fields;
constexpr int size = dither_carry::size;
}

struct Lane {
    struct promise_type {
        Lane get_return_object() {
            return {std::coroutine_handle<promise_type>::from_promise(*this)};
        }
        std::suspend_never initial_suspend() noexcept { return {}; }
        std::suspend_always final_suspend() noexcept { return {}; }
        void return_void() {}
        void unhandled_exception() { std::terminate(); }
    };
    std::coroutine_handle<> frame;
    void finish() {
        assert(!frame.done());
        frame.resume();
        assert(frame.done());
        frame.destroy();
    }
};

struct { int x; } threadIdx;
struct Shuffle : std::suspend_always {
    inline static int32_t sent[32];
    int source;
    Shuffle(uint32_t mask, int32_t value, int lane) : source(lane) {
        assert(mask==0xffffffffu && lane>=0 && lane<32);
        sent[threadIdx.x%32] = value;
    }
    int32_t await_resume() const noexcept { return sent[source]; }
};

#include <row_lanes.h>

namespace {
using namespace ring;
namespace dc = dither_carry;

enum class Fault { clean, slope, residue, parity };

template<int A>
void check() {
    // Touch only the selected blocks of the two physical-pitch images.
    std::unique_ptr<U[]> work(new U[fields*length]), expected(new U[fields*length]);
    std::vector<U> current(fields*plane);
    std::vector<uint8_t> parity(length), next(length), reference(length);
    std::vector<uint16_t> draws(length);
    std::mt19937 random(2026122261u + A);
    for (auto& bit : parity) bit = random()&1;
    constexpr auto plan = dc::parameters<A>();
    int checked = 0, controls = 0;
    for (int first : {0,240,rows-warps}) {
        for (int k=-2; k<warps*pitch; ++k) {
            const int i = (first*pitch+k+length)%length;
            draws[i] = uint16_t((random()&65532u)|2u);
            for (int j=0; j<fields; ++j) {
                const U q = plan.q[j];
                work[j*length+i] = random()%(2*q+1)-q;
            }
        }
        // Dense, full-pitch arithmetic in logical order. Each output uses
        // the actual preceding quotient and each quotient the preceding lift.
        Slope previous{};
        Quotient last{};
        for (int k=-2; k<warps*pitch; ++k) {
            const int i = (first*pitch+k+length)%length;
            Lift x;
            const auto s = dc::lift<false,A>(work.get(),parity.data(),length,i,x);
            if (k>=-1) {
                const auto z = dc::quotient<false,A>(x,previous,i,draws[i]);
                if (k>=0) dc::emit<A>(x,z,last,expected.get(),reference.data(),length,i);
                last = z;
            }
            previous = s;
        }

        CarryStorage storage{};
        std::array<Lane,threads> startup;
        for (int i=0; i<threads; ++i) {
            threadIdx.x = i;
            startup[i] = initialize<A>(work.get(),draws.data(),storage,first,parity.data());
        }
        // Only the first warp encounters the bootstrap warp barrier.
        for (int i=0; i<width; ++i) startup[i].frame.resume();
        for (auto lane : startup) lane.finish();
        std::array<S,threads> edge{};
        for (int i=0; i<threads; ++i) edge[i] = storage.hi[width+i/width];

        for (int t=0; t<tiles; ++t) {
            // Alternate warp order to exercise independence between rows.
            for (int ordinal=0; ordinal<warps; ++ordinal) {
                const int warp = t%2 ? ordinal : warps-1-ordinal;
                const int row = first+warp;
                const int base = row*pitch+t*width;
                const int local = row*width;
                const auto simulate = [&](CarryStorage& shared, auto& slopes, Fault fault) {
                    std::array<Lane,width> lanes;
                    for (int col=0; col<width; ++col) {
                        next[base+col] = 255;
                        for (int j=0; j<fields; ++j)
                            current[j*plane+local+col] = t==tiles-1 ? 0u : work[j*length+base+col];
                        threadIdx.x = warp*width+col;
                        lanes[col] = advance<A>(work.get(),current.data(),draws.data(),shared,
                                                first,t,parity.data(),next.data(),slopes[threadIdx.x]);
                    }
                    // The shuffle precedes writing all 32 quotient slots.
                    if (fault==Fault::slope) Shuffle::sent[31] ^= 1<<29;
                    for (auto lane : lanes) lane.frame.resume();
                    // The warp barrier separates those stores from the reads.
                    const int incoming = 33*warp+(t%2)*32;
                    if (fault==Fault::residue) shared.words[0][incoming] ^= 1;
                    if (fault==Fault::parity) shared.bits[incoming] ^= 1;
                    for (int col=width-1; col>=0; --col) lanes[col].finish();

                    int bad_words = 0, bad_bits = 0;
                    for (int col=0; col<width; ++col) {
                        bad_bits += next[base+col]!=reference[base+col];
                        for (int j=0; j<fields; ++j)
                            bad_words += current[j*plane+local+col]!=expected[j*length+base+col];
                    }
                    switch (fault) {
                    case Fault::clean:
                        assert(bad_bits==0 && bad_words==0);
                        checked += width;
                        break;
                    case Fault::slope:
                        assert(bad_words>0);
                        break;
                    case Fault::residue:
                        assert(bad_words==1 && bad_bits==0);
                        break;
                    case Fault::parity:
                        assert(bad_words==0 && bad_bits==1);
                        break;
                    }
                };
                if ((warp==0 || warp==warps-1) && (t<2 || t>=tiles-2)) {
                    for (Fault fault : {Fault::slope,Fault::residue,Fault::parity}) {
                        auto damaged = storage;
                        auto cache = edge;
                        simulate(damaged,cache,fault);
                        ++controls;
                    }
                }
                simulate(storage,edge,Fault::clean);
            }
        }
    }
    assert(checked==3*warps*pitch && controls==72);
    std::printf("Multiplier %d matched %d words, %d parity bits, %d damaged seams detected\n",
                A,fields*checked,checked,controls);
}
} // namespace

int main() {
    check<1>();
    check<3>();
}

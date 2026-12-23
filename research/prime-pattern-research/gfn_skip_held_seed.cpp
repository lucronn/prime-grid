// Physical-width host replay of the scaled paired worker, with no CUDA calls.
#include <exit_lanes.h>
#include <gfn_skip_transform.cuh>
#include "gfn_skip_scale_bridge.h"
#include <algorithm>
#include <cstring>

void pair_replay_square(uint32_t* data);
bool verify_scaled_equivalent(const uint32_t*, const uint32_t*, const uint8_t*);

namespace {
using namespace skip_carry;
namespace ex = skip_export;
namespace refresh = skip_refresh;
constexpr size_t bytes = fields*size*sizeof(U);
static_assert(size == refresh::size && fields == refresh::fields && fields == skip_transform::fields);
static_assert(ex::threads == refresh::threads && ex::stride == refresh::stride);

// Use the worker's exact initialization body with ordinary host memory.
constexpr int cudaMemcpyHostToDevice = 1;
void* cudaMemset(void* p, int value, size_t count) {
    return std::memset(p, value, count);
}
void* cudaMemcpy(void* p, const void* src, size_t count, int direction) {
    assert(direction == cudaMemcpyHostToDevice);
    return std::memcpy(p, src, count);
}
void check(void* p) { assert(p); }
#include <seed.h>

// Reuse the inactive image for the independent six-field reference.
struct Image {
    std::vector<U> words = std::vector<U>(12*size, 0xdeadbeef);
    std::vector<uint8_t> bits = std::vector<uint8_t>(2*size, 255);
};

void seed_check(const Image& image) {
    using scale_bridge::Big;
    Big limb, scale = 1, actual = 0;
    scale_bridge::assign(limb, ex::C);
    for (int j=0; j<fields; ++j) {
        if (j<6) scale *= ex::narrow[j];
        const U* src = image.words.data()+j*size;
        assert(std::all_of(src+2, src+size, [](U x) { return x == 0; }));
    }
    for (int i=1; i>=0; --i) {
        const auto digits = ex::unpack<size>(image.words.data()+i);
        Big lo, hi;
        scale_bridge::assign(lo, digits.low);
        scale_bridge::assign(hi, digits.high+ex::C*digits.outgoing);
        actual = (actual*limb+hi)*limb+lo;
    }
    assert(actual == 3*scale);
}

void audit(Image& image, Image& reference, U ordinary) {
    std::vector<U> wide(12*size);
    std::vector<int8_t> witness(size, 2);
    int shared[ex::threads];
    for (U block=0; block*ex::stride<size; ++block)
        for (U lane=0; lane<ex::threads; ++lane)
            ex::convert_lane<size>(image.words.data(),wide.data(),witness.data(),block,lane,shared);
    const auto valid = [&](U i) {
        return ex::verify<size>(image.words.data(),image.bits.data(),wide.data(),witness.data(),i);
    };
    for (U i=0; i<size; ++i) assert(valid(i));
    std::fill(reference.words.begin(), reference.words.end(), 0);
    std::fill(reference.bits.begin(), reference.bits.end(), 0);
    for (int j=0; j<6; ++j) reference.words[2*j*size] = ordinary;
    reference.bits[0] = ordinary&1;
    const auto equivalent = [&] {
        return verify_scaled_equivalent(wide.data(),reference.words.data(),reference.bits.data());
    };
    assert(equivalent());
    // Challenge both parity images, the seam witness and every signed plane.
    reference.bits[0] ^= 1;
    assert(!equivalent());
    reference.bits[0] ^= 1;
    image.bits[1] ^= 1;
    assert(!valid(1));
    image.bits[1] ^= 1;
    const auto saved = witness.back();
    witness.back() = 2;
    assert(!valid(0));
    witness.back() = saved;
    for (int j=0; j<fields; ++j) {
        U& word = image.words[(j+1)*size-1];
        word ^= 1;
        assert(!valid(size-1));
        word ^= 1;
    }
    assert(valid(0) && valid(1) && valid(size-1));
    std::printf("Shift %d signed exit %uS, %u parity positions, 14 faults rejected\n",
                GFN_BASE_SHIFT, ordinary, 3*size);
}

void redraw(const Image& src, Image& dst, std::vector<uint16_t>& draws) {
    // The first deterministic midpoint forces the seed's low digit to carry.
    std::mt19937 rng(4);
    for (auto& draw : draws) draw = uint16_t(rng()>>16);
#include <quantize.h>
    for (auto draw : draws) assert((draw&3) == 2);
    std::fill(dst.bits.begin(), dst.bits.end(), 255);
    int shared[refresh::threads];
    for (U block=0; block*refresh::stride<size; ++block)
        for (U lane=0; lane<refresh::threads; ++lane)
            refresh::refresh_lane<size>(src.words.data(),src.bits.data(),draws.data(),
                                        dst.words.data(),dst.bits.data(),block,lane,shared);
    assert(src.bits[1] != dst.bits[1] && dst.bits[1] <= 1);
}

template<int A>
void step(Image& current, Image& work, const std::vector<uint16_t>& draws) {
    std::copy_n(current.words.begin(), size*fields, work.words.begin());
    pair_replay_square(work.words.data());
    std::fill(work.bits.begin(), work.bits.end(), 255);
    std::array<Lane,threads> block;
    for (blockIdx.x=0; blockIdx.x*payload<size; ++blockIdx.x) {
        for (int lane=0; lane<threads; ++lane) {
            threadIdx.x = lane;
            block[lane] = carry<true,A>(work.words.data(),current.bits.data(),draws.data(),
                                        current.words.data(),work.bits.data());
        }
        for (auto lane : block) lane.frame.resume();
        for (auto lane : block) lane.finish();
    }
    current.bits.swap(work.bits);
}
}

int main(int argc, char**) {
    Image initial, refreshed;
    seed(initial.words.data(),initial.bits.data());
    seed_check(initial);
    audit(initial,refreshed,3);
    std::vector<uint16_t> draws(skip_carry::size);
    redraw(initial,refreshed,draws);
    audit(refreshed,initial,3);
    step<3>(refreshed,initial,draws);
    audit(refreshed,initial,27);
    if (argc == 1) {
        step<1>(refreshed,initial,draws);
        audit(refreshed,initial,729);
    }
}

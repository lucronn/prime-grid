// Whole field-major transform, paired carry and independent GMP oracle.
#include <exit_lanes.h>
#include "gfn_skip_scale_oracle.h"
#include <cassert>
#include <vector>

void pair_replay_square(uint32_t* data);

namespace {
using namespace dither_carry;
constexpr int shift = GFN_BASE_SHIFT;

template<int A>
void check(std::vector<U>& images, const std::vector<uint8_t>& parity,
           std::vector<uint16_t>& draws) {
    std::vector<U> output(fields*size);
    std::vector<uint8_t> next(size,255);
    std::array<Lane,threads> block;
    constexpr U blocks = (size+payload-1)/payload;
    for (blockIdx.x=0; blockIdx.x<blocks; ++blockIdx.x) {
        for (int i=0; i<threads; ++i) {
            threadIdx.x = i;
            block[i] = carry<true,A>(images.data(),parity.data(),draws.data(),output.data(),next.data());
        }
        for (auto lane : block) lane.frame.resume();
        for (auto lane : block) lane.finish();
    }
    const auto verify = [&]() {
        scale_oracle::verify(shift,A,images.data(),output.data(),next.data(),draws.data());
    };
    verify();
    int faults = 0;
    const auto damage = [&](auto& word) {
        word ^= 1;
        try {
            verify();
            throw std::logic_error("missed split square fault");
        } catch (const std::runtime_error&) {
            ++faults;
        }
        word ^= 1;
    };
    for (int i : {0, payload-1, payload, payload+1}) {
        for (int j=0; j<fields; ++j) {
            damage(images[j*size+i]);
            damage(output[j*size+i]);
        }
        damage(next[i]);
        damage(draws[i]);
    }
    // The last two input positions supply the negative wrap at block zero.
    for (int j=0; j<fields; ++j) damage(images[j*size+size-1]);
    damage(images[size-2]);
    assert(faults==108);
    std::cout << "Rejected " << faults << " word, parity and midpoint faults\n";
}
}

int main() {
    using namespace dither_carry;
    std::vector<U> images(fields*size);
    std::vector<uint8_t> parity(size);
    std::vector<uint16_t> draws(size);
    scale_oracle::prepare(shift,images.data(),parity.data(),draws.data());
    pair_replay_square(images.data());
    check<1>(images,parity,draws);
    check<3>(images,parity,draws);
}

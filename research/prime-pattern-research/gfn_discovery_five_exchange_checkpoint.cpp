// Cold and fresh images must agree, including the signed predecessor at zero.
#ifdef NDEBUG
#error Enable checkpoint assertions
#endif
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <gmpxx.h>
#include "gfn_discovery_rotated_checkpoint.cuh"
#include "gfn_discovery_ordinary_constants.h"

namespace {
namespace cp = rotated_checkpoint;
namespace ref = ordinary_constants;
using Big = mpz_class;
using U = unsigned;
using Image = std::vector<U>;
using Bits = std::vector<uint8_t>;
using Draws = std::vector<uint16_t>;
constexpr auto& p = boundary::scaled;
static_assert(ref::length==(1<<21) && p.d==1 && ref::multiplier==0);
const Big radix(ref::radix);
#include "exchange_helpers.hpp"

void check_restart(int ties, int count, Image& input, const Bits& bits, const Image& wide,
                   const Image& cold, const Bits& restored, const Draws& draws,
                   const std::vector<Big>& digits, const std::vector<int>& carry,
                   const Image& fresh, const Bits& next) {
    assert(draws.front()==4 && draws[ties-1]==65532);
    // Truncation toward zero can put either adjacent integer on a boundary.
    // The outside neighbors of each triple must always straddle one change.
    for (int i=0; i<ties; i+=3) assert(carry[i+2]==carry[i]+1);
    Image repeated(12*count), replay(11*count);
    Bits tags(count);
    for (int i=0; i<count; ++i) {
        cp::publish(p,cold.data(),repeated.data(),count,i);
        assert(cp::redraw(p,cold.data(),restored.data(),draws.data(),replay.data(),
                          tags.data(),count,i));
    }
    assert(repeated==wide && replay==fresh && tags==next);
    for (int i=0; i<count; ++i) {
        const int incoming = i ? carry[i-1] : -carry.back();
        const Big target = digits[i]+incoming-radix*carry[i];
        cp::publish(p,fresh.data(),repeated.data(),count,i);
        assert(cp::valid(p,fresh.data(),next.data(),repeated.data(),count,i));
        for (int j=0; j<12; ++j)
            assert(repeated[j*count+i]==residue(target,ref::primes[j]));
        cp::restore(p,repeated.data(),replay.data(),tags.data(),count,i);
    }
    assert(replay==fresh && tags==next);

    // The old stored lane-one power would multiply the first five residues
    // by B again. Inject that exact stale representation on a digit of one.
    const int index = count-5;
    assert(index%8==1 && digits[index]==1);
    U saved[5];
    for (int j=0; j<5; ++j) {
        auto& slot = input[j*count+index];
        saved[j] = slot;
        slot = residue(radix,ref::fields[j]);
    }
    assert(!cp::valid(p,input.data(),bits.data(),wide.data(),count,index));
    for (int j=0; j<5; ++j) input[j*count+index] = saved[j];
    assert(cp::valid(p,input.data(),bits.data(),wide.data(),count,index));
}

#include "exchange_controls.hpp"

void witness() {
    Big seed = 3;
    for (int j=0; j<5; ++j) seed *= ref::fields[j];
    constexpr int n = 8;
    // h is zero on the smallest draw and one on the largest. Putting
    // the scaled witness on the last lane forces incoming = -1 at zero.
    for (int draw : {4,65532}) {
        Image input(11*n), wide(12*n), cold(11*n), fresh(11*n);
        Bits parity(n), restored(n), next(n);
        Draws draws(n,uint16_t(draw));
        parity.back() = 1;
        encode(seed,input.data()+n-1,n,false);
        for (int j=0; j<11; ++j) assert((input[j*n+n-1]==0)==(j<5));
        for (int i=0; i<n; ++i) {
            cp::publish(p,input.data(),wide.data(),n,i);
            assert(cp::valid(p,input.data(),parity.data(),wide.data(),n,i));
            cp::restore(p,wide.data(),cold.data(),restored.data(),n,i);
            assert(cp::valid(p,cold.data(),restored.data(),wide.data(),n,i));
            for (int j=0; j<12; ++j)
                assert(wide[j*n+i]==(i==n-1 ? residue(seed,ref::primes[j]) : 0u));
        }
        for (int i=0; i<n; ++i) {
            assert(cp::redraw(p,cold.data(),restored.data(),draws.data(),fresh.data(),next.data(),n,i));
            Big target = 0;
            if (i==n-1) target = seed;
            if (draw==65532 && i==n-1) target -= radix;
            if (draw==65532 && i==0) target = -1;
            ordinary(target,wide.data()+i,n);
            assert(cp::valid(p,fresh.data(),next.data(),wide.data(),n,i));
        }
    }
    std::cout << "Cold and fresh republishes, stale lane rejection, 3S at both draws passed\n";
}
} // namespace

int main() {
    controls();
    witness();
}

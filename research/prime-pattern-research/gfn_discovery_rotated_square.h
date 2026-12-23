// Full-length CPU replay with the generated transforms and exit-block helpers.
#pragma once
#include <algorithm>
#include <cassert>
#include <replay.hpp>
#include <gfn_discovery_direct_exit.cuh>

namespace rotated_square {
using namespace pair_transform;
namespace ex = direct_exit;
using Map = ex::Layout<>;
static_assert(size==ex::size && fields==ex::fields);

struct State {
    std::vector<U> digits = std::vector<U>(words);
    std::vector<uint8_t> bits = std::vector<uint8_t>(size);
};

template<int A>
void square(State& state, std::vector<U>& work, Bank* bank,
            const std::vector<uint16_t>& draws, bool trace) {
    assert(draws.size()==size && work.size()>=words);
    // Inverse columns write pitched words. The exit maps them back to
    // contiguous field planes, ready for the next standalone forward pass.
    for (int j=0; j<fields; ++j) {
        auto plane = state.digits.data()+j*size;
        detail::make_roots(bank,primes[j]);
        replay(plane,bank);
        for (int i=0; i<size; ++i) work[Map::source(i)+j*Map::plane] = plane[i];
    }
    std::vector<uint8_t> bits(size);

    std::array<direct::First,ex::threads> first;
    std::array<direct::Projection,ex::threads> projected;
    ex::Shared shared;
    int records = 0;
    U finished = 0;
    for (U block=0; block<ex::blocks; ++block) {
        const U start = block*ex::payload-2;
        for (U lane=0; lane<ex::threads; ++lane) {
            const U i = (start+lane)&(size-1);
            first[lane] = Map::load<A>(work.data(),state.bits.data(),i,shared,lane);
        }
        for (U lane=1; lane<ex::threads; ++lane) {
            const U i = (start+lane)&(size-1);
            projected[lane] = Map::project<A>(first[lane],draws.data(),i,shared,lane);
        }
        for (U lane=2; lane<ex::threads && start+lane<size; ++lane) {
            const U i = start+lane;
            assert(i==finished);
            ++finished;
            Map::finish<A>(projected[lane],state.digits.data(),bits.data(),i,shared,lane);
            if (!trace) continue;
            const S h = projected[lane].h;
            // Preserve every nonzero inverse, carry, parity and output word.
            U active = U(h) | bits[i];
            for (int j=0; j<fields; ++j)
                active |= work[Map::source(i)+j*Map::plane] | state.digits[j*size+i];
            if (!active) continue;
            ++records;
            assert(records<10000);
            std::cout << A << ' ' << i << ' ' << h << ' ' << int(bits[i]);
            for (int j=0; j<fields; ++j) std::cout << ' ' << S(work[Map::source(i)+j*Map::plane]);
            for (int j=0; j<fields; ++j) std::cout << ' ' << S(state.digits[j*size+i]);
            std::cout << '\n';
        }
    }
    assert((!trace || records>0) && finished==size);
    state.bits.swap(bits);
}
} // namespace rotated_square

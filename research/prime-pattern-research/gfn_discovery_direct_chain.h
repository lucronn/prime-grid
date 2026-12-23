#pragma once

// The generated headers contain the actual host octet and carry replays.
#include <vector>
#include "octet_host.hpp"
#include "cooperative_host.hpp"
#include <gfn_discovery_direct_exit.cuh>

namespace {
using Grid = direct_exit::Layout<>;
static_assert(length==pair_transform::size && length==direct_exit::size);
static_assert(plane==Grid::plane && fields==direct_exit::fields);

void square(Image& data) {
    constexpr direct::Plan plan = direct::parameters<1>();
    std::vector<pair_transform::Bank> bank(1);
    std::vector<U> work(length);
    for (int j=0; j<fields; ++j) {
        pair_transform::detail::make_roots(bank.data(),plan.q[j]);
        for (int i=0; i<length; ++i)
            work[i] = data[Grid::source(i)+j*plane];
        transform::replay(work.data(),bank.data());
        for (int i=0; i<length; ++i)
            data[Grid::source(i)+j*plane] = work[i];
    }
}

template<int A=3>
void standalone(const Image& data, const Draws& draws, Image& out) {
    namespace d = direct_exit;
    for (U block=0; block<d::blocks; ++block) {
        const U start = block*d::payload;
        d::Shared state;
        direct::First inputs[d::threads];
        direct::Projection outputs[d::threads];
        for (U lane=0; lane<d::threads; ++lane)
            inputs[lane] = Grid::load<A>(data.data(),(start+lane-2)%length,state,lane);
        for (U lane=1; lane<d::threads; ++lane)
            outputs[lane] = Grid::project<A>(inputs[lane],draws.data(),(start+lane-2)%length,state,lane);
        for (U lane=2; lane<d::threads && start+lane-2<length; ++lane)
            Grid::finish<A>(outputs[lane],out.data(),start+lane-2,state,lane);
    }
}

void fill(Draws& draws, U seed) {
    std::mt19937 rng(seed);
    for (auto& draw : draws) draw = uint16_t((rng()&8191u)*8+4);
}
} // namespace

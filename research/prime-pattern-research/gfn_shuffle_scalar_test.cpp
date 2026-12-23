// Host replay of the flat register schedule against the array-based shuffle.
#include "gfn_shuffle_scalar.cuh"
#include "gfn_columns_scalar.cuh"
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
namespace scalar = gfn_shuffle_scalar;
using dither_transform::U;
using dither_transform::uint2;
using scalar::threads;
using scalar::width;
using Lanes = std::array<scalar::Words,threads>;

void exchange(Lanes& lanes) {
    std::array<scalar::Half,threads> send;
    for (int t=0; t<threads; ++t) send[t] = scalar::outgoing(lanes[t],t);
    for (int t=0; t<threads; ++t) lanes[t] = scalar::receive(lanes[t],t,send[t^width]);
}

template<bool Wide, bool Inverse, bool Lazy>
void replay(U* data, const uint2* w) {
    const U q = w[0].x;
    Lanes lanes;
    U scratch[dither_shuffle::tile];
    for (int col=0; col<dither_shuffle::pitch; col+=width) {
        for (int t=0; t<threads; ++t) {
            const auto x = scalar::load<false,false>(data+col,t);
            if constexpr (Inverse) lanes[t] = scalar::four<Wide,true,32>(x,q,w,32+t/width);
            else lanes[t] = scalar::four<Wide,false,1>(x,q,w,1);
        }
        if constexpr (Inverse) {
            exchange(lanes);
            for (int t=0; t<threads; ++t)
                lanes[t] = scalar::fifth<Wide,true>(lanes[t],q,w,t);
        }
        // All stores must finish before the first load from the transpose.
        for (int t=0; t<threads; ++t) scalar::store<true,Inverse>(scratch,t,lanes[t],q);
        for (int t=0; t<threads; ++t) lanes[t] = scalar::load<true,!Inverse>(scratch,t);
        if constexpr (!Inverse) {
            for (int t=0; t<threads; ++t)
                lanes[t] = scalar::fifth<Wide,false>(lanes[t],q,w,t);
            exchange(lanes);
        }
        for (int t=0; t<threads; ++t) {
            auto x = lanes[t];
            if constexpr (Inverse) x = scalar::four<Wide,true,1>(x,q,w,1);
            else x = scalar::four<Wide,false,32>(x,q,w,32+t/width);
            scalar::store<false,false,Inverse && (Wide || !Lazy)>(data+col,t,x,q);
        }
    }
}

template<bool Wide, bool Inverse, bool Lazy=false>
std::vector<U> compare(const std::vector<U>& input, const uint2* w) {
    auto expected = input;
    auto actual = input;
    dither_shuffle::replay<Wide,Inverse,Lazy>(expected.data(),w);
    replay<Wide,Inverse,Lazy>(actual.data(),w);
    if (expected!=actual) throw std::runtime_error("register schedule mismatch");
    if constexpr (!Inverse || Wide || Lazy) {
        auto columns = input;
        gfn_columns_scalar::replay<Wide,Inverse>(columns.data(),w);
        if (columns!=expected) throw std::runtime_error("32-word register schedule mismatch");
    }
    return actual;
}

template<bool Wide>
void check(const uint2* w, std::mt19937& random) {
    const U q = w[0].x;
    std::vector<U> data(dither_transform::size);
    for (U& x : data) x = random()%q;
    for (int i=0; i<dither_transform::size; i+=32) {
        data[i] = 0;
        data[i+1] = q-1;
    }
    auto forward = compare<Wide,false>(data,w);
    // Normalize before the inverse, which accepts inputs below 2q.
    for (U& x : forward) x %= q;
    replay<Wide,true,false>(forward.data(),w);
    for (int i=0; i<dither_transform::size; ++i)
        if (forward[i]!=512ull*data[i]%q) throw std::runtime_error("wrong inverse scale");

    for (U& x : data) x = random()%(2*q);
    for (int i=0; i<dither_transform::size; i+=32) {
        data[i] = 0;
        data[i+1] = q-1;
        data[i+2] = q;
        data[i+3] = 2*q-1;
    }
    const auto canonical = compare<Wide,true>(data,w);
    if constexpr (!Wide) {
        const auto lazy = compare<false,true,true>(data,w);
        int high = 0;
        for (int i=0; i<dither_transform::size; ++i) {
            if (lazy[i]>=2*q || lazy[i]%q!=canonical[i])
                throw std::runtime_error("invalid lazy representative");
            high += lazy[i]>=q;
        }
        if (high==0 || high==dither_transform::size)
            throw std::runtime_error("missing lazy range coverage");
    }
}
} // namespace

int main() {
    const auto table = dither_transform::roots();
    std::mt19937 random(20261221);
    for (int field=0; field<dither_transform::fields; ++field) {
        const auto* w = table.data()+field*dither_transform::length;
        if (field<2) check<true>(w,random);
        else check<false>(w,random);
    }
    std::cout << dither_transform::words << " forward, canonical inverse and round-trip words each, "
              << (dither_transform::fields-2)*dither_transform::size << " lazy inverse words passed\n";
}

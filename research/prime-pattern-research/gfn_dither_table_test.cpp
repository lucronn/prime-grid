// Check every raw output of the shortened cyclic tree against direct evaluation.
#include "gfn_dither_table.cuh"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdio>
#include <random>

namespace {
using namespace dither_table;
using dither_transform::W;

template<int Step>
void levels(U* x, const uint2* table, U block) {
    for (U lane=0; lane<lanes; ++lane) stage<Step>(x,table,block,lane);
    if constexpr (Step<7) levels<Step+1>(x,table,block);
}

U reverse(U i) {
    U result = 0;
    for (int k=0; k<21; ++k) {
        result = 2*result+(i&1);
        i >>= 1;
    }
    return result;
}

void replay() {
    const auto roots = dither_transform::roots();
    std::mt19937 engine(2026122137u);
    U draws[proposals], coefficients[count];
    for (U i=0; i<proposals; ++i) draws[i] = i<36 ? 2*q : 2*(i-36);
    draws[proposals-1] = 2*q-1;
    assert(select(draws,coefficients));
    assert(coefficients[0]==0 && coefficients[count-1]==q-1);
    draws[36] = ~U(0);
    assert(!select(draws,coefficients));
    assert(coefficients[0]==0 && coefficients[count-1]==q-1);
    for (U& draw : draws) draw = engine();
    assert(select(draws,coefficients));
    std::vector<U> raw(n);
    std::vector<uint16_t> out(n);
    const auto start = std::chrono::steady_clock::now();
    for (U block=0; block<n/count; ++block) {
        U* x = raw.data()+count*block;
        std::copy_n(coefficients,count,x);
        levels<0>(x,roots.data(),block);
        for (U i=0; i<count; ++i) out[block*count+i] = bucket(x[i]);
    }
    const double elapsed = std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-start).count();

    // Generate consecutive powers independently of the packed root table.
    constexpr U omega = 1213133211;
    W point = 1;
    for (U i=0; i<n; ++i) {
        if (i==n/2) assert(point==q-1);
        W expected = 0;
        for (U j=count; j; --j) expected = (point*expected+coefficients[j-1])%q;
        const U index = reverse(i);
        assert(raw[index] < 2*q && raw[index]%q == expected);
        assert(out[index] == expected*65536/q);
        point = point*omega%q;
    }
    assert(point == 1);
    for (U k=0; k<65536; ++k) {
        const U first = k ? k*bin+1 : 0;
        const U last = (k+1)*bin;
        assert(bucket(first)==k && bucket(last)==k);
        assert(bucket(q+first)==k && bucket(q+last)==k);
    }
    std::printf("Field %u, outputs %u, host expansion ms %.5f\n",q,n,elapsed);
}
} // namespace

int main() {
    replay();
}

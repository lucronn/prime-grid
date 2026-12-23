// Host replay of the two halo kernels with nullable parity arguments.
#include <gfn_dither_export.cuh>
#include <cassert>
#include <cstdio>

namespace ex = dither_export;
namespace rf = dither_refresh;
using U = uint32_t;
constexpr U n = 256;
U input[11*n], refreshed[11*n], wide[12*n];
uint16_t draws[n];
int32_t outgoing[n];
int8_t witness[n];

bool valid(const U* src, U i) {
    return ex::verify<n>(src, nullptr, wide, witness, i);
}

bool stage(const U* src) {
    int shared[ex::threads];
    for (U b=0; b*ex::stride<n; ++b)
        for (U lane=0; lane<ex::threads; ++lane)
            ex::convert_lane<n>(src,wide,witness,b,lane,shared);
    for (U i=0; i<n; ++i)
        if (!valid(src,i)) return false;
    return true;
}

void corrupt() {
    for (U j=0; j<12; ++j) {
        const U i = j*(n-1)/11;
        U& word = wide[2*n*(j/2)+2*i+(j&1)];
        word ^= 1;
        assert(!valid(input,i));
        word ^= 1;
    }
    const int8_t last = witness[n-1];
    witness[n-1] = last == 1 ? -1 : 1;
    assert(!valid(input,n-1) && !valid(input,0));
    witness[n-1] = 2;
    assert(!valid(input,n-1));
    witness[n-1] = last;
}

void refresh() {
    rf::S shared[rf::threads];
    for (U b=0; b*rf::stride<n; ++b) {
        for (U lane=0; lane<rf::threads; ++lane) {
            rf::refresh_lane<n>(input,nullptr,draws,refreshed,nullptr,b,lane,shared);
            const U i = b*rf::stride+lane-rf::halo;
            if (lane>=rf::halo && i<n) outgoing[i] = shared[lane];
        }
    }
}

int main() {
    while (std::fread(input,sizeof(input),1,stdin)==1) {
        assert(std::fread(draws,sizeof(draws),1,stdin)==1);
        if (!stage(input)) {
            std::putchar(0);
            continue;
        }
        std::putchar(1);
        corrupt();
        assert(std::fwrite(wide,sizeof(wide),1,stdout)==1);
        refresh();
        assert(stage(refreshed));
        assert(std::fwrite(outgoing,sizeof(outgoing),1,stdout)==1);
        assert(std::fwrite(refreshed,sizeof(refreshed),1,stdout)==1);
        assert(std::fwrite(wide,sizeof(wide),1,stdout)==1);
    }
    return std::ferror(stdin) || std::ferror(stdout);
}

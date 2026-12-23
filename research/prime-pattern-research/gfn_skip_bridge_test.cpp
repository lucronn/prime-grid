// Exercise the signed input bridge under UBSan and return every plane to the integer oracle.
#include <gfn_pair_refresh.cuh>
#include <gfn_skip_bridge.cuh>
#include <cassert>
#include <cstdio>

namespace {
using U = uint32_t;
constexpr U n = 4096;
U source[11*n], target[11*n], scratch[11*n];
uint8_t parity[n], trial[n];

bool same(U i) {
    if (trial[i] != parity[i]) return false;
    for (int j = 0; j < 11; ++j)
        if (scratch[j*n+i] != target[j*n+i]) return false;
    return true;
}

void controls() {
    // Validation of all eleven original fields occurs before conversion.
    // A bit change in any one of the six selected planes must affect the result.
    for (U j = 5; j < 11; ++j) {
        const U i = (j-5)*(n-1)/5;
        U& word = source[j*n+i];
        const U saved = word;
        word ^= 1;
        skip_bridge::convert_lane<n>(source,scratch,trial,i);
        assert(!same(i));
        // Exercise signed arithmetic on damaged words without assuming recovery.
        word = U(INT32_MIN);
        skip_bridge::convert_lane<n>(source,scratch,trial,i);
        word = U(INT32_MAX);
        skip_bridge::convert_lane<n>(source,scratch,trial,i);
        word = saved;
        skip_bridge::convert_lane<n>(source,scratch,trial,i);
        assert(same(i));
        trial[i] ^= 1;
        assert(!same(i));
    }
}
} // namespace

int main() {
    assert(std::fread(source,sizeof(source),1,stdin)==1);
    for (U i = 0; i < n; ++i) skip_bridge::convert_lane<n>(source,target,parity,i);
    controls();
    assert(std::fwrite(target,sizeof(target),1,stdout)==1);
    assert(std::fwrite(parity,sizeof(parity),1,stdout)==1);
}

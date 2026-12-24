// Exact scalar evaluations of the thirteen signed carry columns.
#include <cassert>
#include <cstdint>

extern "C" void probe_dots(int n, uint64_t p, uint64_t z,
                           const int32_t* data, uint64_t* result) {
    assert(0 < n && n <= (1 << 21) && z < p);
    __int128 sums[13] = {};
    uint64_t power = 1;
    for (int i = 0; i < n; ++i) {
        for (int col = 0; col < 13; ++col) {
            // Worst-case absolute column sum is below 2^116.
            sums[col] += __int128(data[13*i+col])*power;
        }
        power = (__uint128_t(power)*z)%p;
    }
    assert(power == p-1);
    for (int col = 0; col < 13; ++col) {
        __int128 residue = sums[col] % __int128(p);
        if (residue < 0)
            residue += p;
        result[col] = uint64_t(residue);
    }
}

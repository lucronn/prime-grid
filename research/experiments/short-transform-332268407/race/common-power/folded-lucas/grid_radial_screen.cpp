// For each scale, use one bit per row. A strike at residue a mod p
// removes every row that makes 1+2qka divisible by this p.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

using std::uint16_t;
using std::uint32_t;
using std::uint64_t;

int main() {
    uint32_t header[3];
    if (std::fread(header,sizeof(uint32_t),3,stdin) != 3) return 1;
    const auto [width, rows, count] = header;
    if (rows == 0 || rows >= 64 || width == 0) return 2;
    std::vector<uint64_t> scales(width), alive(width,(uint64_t(1)<<rows)-1);
    if (std::fread(scales.data(),sizeof(uint64_t),width,stdin) != width) return 3;

    std::vector<uint16_t> strikes(rows+1);
    std::vector<uint64_t> masks;
    for (uint32_t j=0; j<count; ++j) {
        if (std::fread(strikes.data(),sizeof(uint16_t),rows+1,stdin) != rows+1) return 4;
        const uint64_t p = strikes[0];
        if (p < 3 || p % 2 == 0) return 5;
        masks.assign(p,~uint64_t(0));
        for (uint32_t row=0; row<rows; ++row) {
            const auto hit = strikes[row+1];
            if (hit >= p) return 6;
            if (hit) masks[hit] &= ~(uint64_t(1)<<row);
        }
        // The reciprocal rounds down. The quotient is exact or one too small.
        // Every p is odd, so floor((2^64-1)/p) equals floor(2^64/p).
        const uint64_t reciprocal = std::numeric_limits<uint64_t>::max()/p;
        for (uint32_t i=0; i<width; ++i) {
            const uint64_t a = scales[i];
            const uint64_t quotient = (__uint128_t(a)*reciprocal)>>64;
            const uint64_t rem = a-quotient*p;
            alive[i] &= masks[rem >= p ? rem-p : rem];
        }
        if (p == 67 || p == 4093 || j+1 == count) {
            if (std::fwrite(alive.data(),sizeof(uint64_t),width,stdout) != width) return 7;
        }
    }
    return 0;
}

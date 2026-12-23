#pragma once
#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#define PACK_INLINE __host__ __device__ __forceinline__
#else
#define PACK_INLINE inline
#endif

namespace float_pack {
constexpr int rows = 512, width = 16, span = rows*width;

// A column job owns one whole half-tile. On its outside a warp pairs
// rows r and r xor 16. On its inside it pairs r and r xor 1.
template<bool Inside>
PACK_INLINE int position(int row, int col) {
    if constexpr (!Inside)
        row = (row&~17) | ((row&1)<<4) | ((row&16)>>4);
    return row*width+col;
}

struct Split {
    uint16_t* low;
    int8_t* high;

    PACK_INLINE int load(int i) const {
        return int(high[i])*65536+low[i];
    }

    PACK_INLINE void store(int i, int x) const {
        low[i] = uint16_t(x);
        high[i] = int8_t(x>>16);
    }
};

// Two 4096-word middle rows share a block. Logical indices have
// three nibbles (h,m,l). Adjacent h values share an aligned pair.
PACK_INLINE int slot(int row_bit, int h, int m, int l) {
    return row_bit*4096+(h/2)*512+m*32+(l^m)*2+(h&1);
}
} // namespace float_pack
#undef PACK_INLINE

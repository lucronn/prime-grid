#include <metal_stdlib>
using namespace metal;

constant uint Q [[function_constant(0)]];
constant uint pass [[function_constant(1)]];

struct Tables {
    uint root[256];
    uint twist[256];
    uint lo[4096];
    uint hi[8192];
};

// Q < 2^31, so both the sum and a nonnegative difference plus Q fit.
inline uint plusQ(uint a, uint b) {
    uint s = a + b;
    return min(s, s - Q);
}

inline uint minusQ(uint a, uint b) {
    uint d = a - b;
    return min(d, d + Q);
}

// Q = 1 mod 2^25, hence Q^(-1) = 2-Q mod R for R=2^32.
// The two products have equal low words. Subtracting the high words
// divides their difference by R, and each high word is less than Q.
inline uint productQ(uint a, uint b) {
    uint m = a * b * (2u - Q);
    return minusQ(mulhi(a, b), mulhi(m, Q));
}

inline uint phaseQ(constant Tables& table, uint e) {
    return productQ(table.lo[e & 4095], table.hi[e >> 12]);
}

inline void fft4(thread uint& a, thread uint& b, thread uint& c, thread uint& d,
                 uint root4) {
    uint even = plusQ(a, c), odd = plusQ(b, d);
    uint x = minusQ(a, c), y = productQ(minusQ(b, d), root4);
    a = plusQ(even, odd);
    b = plusQ(x, y);
    c = minusQ(even, odd);
    d = minusQ(x, y);
}

inline void fft8(thread uint* x, constant Tables& table) {
    uint a = x[0], b = x[2], c = x[4], d = x[6];
    uint e = x[1], f = x[3], g = x[5], h = x[7];
    fft4(a, b, c, d, table.root[64]);
    fft4(e, f, g, h, table.root[64]);
    f = productQ(f, table.root[32]);
    g = productQ(g, table.root[64]);
    h = productQ(h, table.root[96]);
    x[0] = plusQ(a, e); x[4] = minusQ(a, e);
    x[1] = plusQ(b, f); x[5] = minusQ(b, f);
    x[2] = plusQ(c, g); x[6] = minusQ(c, g);
    x[3] = plusQ(d, h); x[7] = minusQ(d, h);
}

// Eight 256-point transforms per group, radix 8,8,4. Each thread owns
// row+32*j on entry and exit. In the inner pass a SIMD group owns one
// contiguous transform. In the column passes it spans all eight columns.
// The XOR permutations distribute both exchange patterns across the tile.
template<bool inner>
inline void fft256(thread uint* x, constant Tables& table, threadgroup uint* tile,
                   uint row, uint col) {
    const uint base = inner ? 256*col : col;
    const uint stride = inner ? 1 : 8;
    fft8(x, table);
    #pragma unroll
    for (uint f = 0; f < 8; ++f) {
        uint slot = inner ? (row ^ (4*f)) : row;
        tile[base + stride*(32*f + slot)] = f ? productQ(x[f], table.root[row*f]) : x[f];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    const uint f = row >> 2, rem = row & 3;
    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint slot = inner ? (row ^ (4*j)) : rem + 4*j;
        x[j] = tile[base + stride*(32*f + slot)];
    }
    fft8(x, table);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    #pragma unroll
    for (uint g = 0; g < 8; ++g) {
        uint slot = row ^ ((inner ? g : f) & 3);
        tile[base + stride*(32*g + slot)] = g ? productQ(x[g], table.root[8*rem*g]) : x[g];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    #pragma unroll
    for (uint i = 0; i < 2; ++i) {
        uint k = row + 32*i;
        uint pos = 4*k + ((inner ? (k >> 3) : k) & 3);
        uint a = tile[base + stride*pos];
        uint b = tile[base + stride*(pos ^ 1)];
        uint c = tile[base + stride*(pos ^ 2)];
        uint d = tile[base + stride*(pos ^ 3)];
        fft4(a, b, c, d, table.root[64]);
        x[i] = a; x[i+2] = b; x[i+4] = c; x[i+6] = d;
    }
}

// For j=h+65536*k split the negacyclic twist psi^j between twist[k]
// and the phase after the first transform. The input twist includes R^2.
// The final inverse twist includes 1/L and removes the Montgomery scale.
kernel void columns(device const uint* src [[buffer(0)]],
                    device uint* dst [[buffer(1)]],
                    constant Tables& table [[buffer(2)]],
                    uint group [[threadgroup_position_in_grid]],
                    uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint tile[2048];
    const bool middle = pass == 1 || pass == 3;
    const bool inverse = pass >= 3;
    const uint height = 65536;
    uint col = tid & 7, row = tid >> 3, h = group*8 + col;
    uint base = middle ? (h/256)*height + h%256 : h;
    uint stride = middle ? 256 : height;
    uint step = middle ? 512*(h%256) : 2*h;
    uint bias = middle ? 0 : h;
    uint x[8];
    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint k = row + 32*j;
        uint index = base + k*stride;
        if (inverse) {
            x[j] = productQ(src[h + k*height], phaseQ(table, step*k + bias));
        } else if (middle) {
            x[j] = src[index];
        } else {
            uint digit = src[index];
            if (as_type<int>(digit) < 0) digit += Q;
            x[j] = productQ(digit, table.twist[k]);
        }
    }
    fft256<false>(x, table, tile, row, col);
    #pragma unroll
    for (uint j = 0; j < 8; ++j) {
        uint k = row + 32*j;
        if (inverse) {
            dst[base + k*stride] = middle ? x[j] : productQ(x[j], table.twist[k]);
        } else {
            dst[h + k*height] = productQ(x[j], phaseQ(table, step*k + bias));
        }
    }
}

kernel void innerSquare(device uint* data [[buffer(0)]],
                        constant Tables& forward [[buffer(1)]],
                        constant Tables& backward [[buffer(2)]],
                        uint group [[threadgroup_position_in_grid]],
                        uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint tile[2048];
    uint row = tid & 31, col = tid >> 5;
    uint base = 256*(8*group + col) + row;
    uint x[8];
    #pragma unroll
    for (uint j = 0; j < 8; ++j) x[j] = data[base + 32*j];
    fft256<true>(x, forward, tile, row, col);
    #pragma unroll
    for (uint j = 0; j < 8; ++j) x[j] = productQ(x[j], x[j]);
    // Every forward read must finish before the inverse overwrites the tile.
    threadgroup_barrier(mem_flags::mem_threadgroup);
    fft256<true>(x, backward, tile, row, col);
    #pragma unroll
    for (uint j = 0; j < 8; ++j) data[base + 32*j] = x[j];
}

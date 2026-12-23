#include <metal_stdlib>
using namespace metal;

constant uint Q [[function_constant(0)]];
constant uint pass [[function_constant(1)]];

// All roots are scaled by R=2^32. The weighted data is unscaled until
// the pointwise square. Each direction uses 58 KiB per field.
struct Tables {
    uint2 root256[256];
    uint2 low[2048];
    uint2 high[2048];
    uint weights[6144];
};

inline uint2 plusQ(uint2 x, uint2 y) {
    uint2 s = x + y;
    return min(s, s - Q);
}

inline uint2 minusQ(uint2 x, uint2 y) {
    uint2 d = x - y;
    return min(d, d + Q);
}

inline uint negQ(uint x) {
    return min(0u - x, Q - x);
}

inline uint2 conjQ(uint2 x) { return uint2(x.x, negQ(x.y)); }
inline uint2 timesI(uint2 x) { return uint2(negQ(x.y), x.x); }

// Q=-1 mod 2^23, so Q^{-1}=-Q-2 mod R. Both arguments must be < RQ.
inline uint2 reduceQ(ulong re, ulong im) {
    uint2 lo = uint2(uint(re), uint(im));
    uint2 hi = uint2(uint(re >> 32), uint(im >> 32));
    uint2 d = hi - mulhi(lo * (0u - Q - 2u), uint2(Q));
    return min(d, d + Q);
}

inline uint2 productQ(uint2 x, uint2 y) {
    return reduceQ(ulong(x.x)*y.x + ulong(x.y)*(Q-y.y),
                   ulong(x.x)*y.y + ulong(x.y)*y.x);
}

inline uint2 squareQ(uint2 x) {
    // Reduce the difference FIRST. (a+b)*(a+Q-b) can exceed RQ.
    uint d = x.x - x.y;
    return reduceQ(ulong(x.x+x.y)*min(d,d+Q), ulong(2*x.x)*x.y);
}

inline uint2 root(constant Tables& table, uint power) {
    return productQ(table.low[power & 2047], table.high[power >> 11]);
}

inline uint2 scaleQ(uint2 x, uint2 y) {
    return reduceQ(ulong(x.x)*y.x, ulong(x.y)*y.y);
}

inline uint2 weights(constant Tables& table, uint index) {
    uint r = 0u - index * 332268407u;
    uint s = r - 332268407u;
    constant uint* w = table.weights;
    return scaleQ(uint2(w[r & 2047], w[s & 2047]),
                  uint2(w[2048+((r >> 11) & 4095)], w[2048+((s >> 11) & 4095)]));
}

inline void fft4(thread uint2& a, thread uint2& b, thread uint2& c, thread uint2& d) {
    uint2 even = plusQ(a,c), odd = plusQ(b,d);
    uint2 x = minusQ(a,c), y = timesI(minusQ(b,d));
    a = plusQ(even,odd);
    b = plusQ(x,y);
    c = minusQ(even,odd);
    d = minusQ(x,y);
}

inline void fft8(thread uint2* x, uint2 omega) {
    uint2 a = x[0], b = x[2], c = x[4], d = x[6];
    uint2 e = x[1], f = x[3], g = x[5], h = x[7];
    fft4(a,b,c,d);
    fft4(e,f,g,h);
    f = productQ(f,omega);
    g = timesI(g);
    h = timesI(productQ(h,omega));
    x[0] = plusQ(a,e); x[4] = minusQ(a,e);
    x[1] = plusQ(b,f); x[5] = minusQ(b,f);
    x[2] = plusQ(c,g); x[6] = minusQ(c,g);
    x[3] = plusQ(d,h); x[7] = minusQ(d,h);
}


// Positive, unnormalized DFT. Each 256-thread subset owns a distinct 2048-entry
// tile and keeps indices row + 256*j on entry and exit. All subsets must call
// together because barriers cover the whole threadgroup. The caller must
// synchronize before reusing a tile after the final reads.
inline void fft2048(thread uint2* x, constant Tables& table, threadgroup uint2* tile, uint row) {
    const uint2 omega8 = table.root256[32];
    fft8(x, omega8);
    #pragma unroll
    for (uint f = 0; f < 8; ++f) {
        tile[256*f + row] = f ? productQ(x[f], table.high[row*f]) : x[f];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // Hold the first frequency digit f fixed, then transform stride 32.
    const uint f = row >> 5;
    const uint rem32 = row & 31;
    #pragma unroll
    for (uint j = 0; j < 8; ++j)
        x[j] = tile[256*f + rem32 + 32*j];
    fft8(x, omega8);
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // XOR f into the stride-4 digit. Both writes and the following reads
    // spread a SIMD group's 32 lanes across all 32 low address patterns.
    const uint swizzled = row ^ (f << 2);
    #pragma unroll
    for (uint g = 0; g < 8; ++g) {
        tile[256*g + swizzled] = g ? productQ(x[g], table.high[8*rem32*g]) : x[g];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // row = 4*(f + 8*g) + rem4. The middle stage stored g, f, j XOR f, rem4.
    const uint rem4 = row & 3;
    const uint middle = 32*(row >> 2) + (row & 31);
    #pragma unroll
    for (uint j = 0; j < 8; ++j)
        x[j] = tile[middle ^ (4*j)];
    fft8(x, omega8);
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // Spread the final stride-4 loads across the low two address bits.
    const uint last = row ^ ((row >> 5) & 3);
    #pragma unroll
    for (uint h = 0; h < 8; ++h) {
        tile[256*h + last] = h ? productQ(x[h], table.high[64*rem4*h]) : x[h];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    #pragma unroll
    for (uint i = 0; i < 2; ++i) {
        const uint k = row + 256*i;  // f + 8*g + 64*h
        const uint base = (4*k) ^ ((k >> 3) & 3);
        uint2 a = tile[base], b = tile[base ^ 1], c = tile[base ^ 2], d = tile[base ^ 3];
        fft4(a, b, c, d);
        x[i] = a;
        x[i+2] = b;
        x[i+4] = c;
        x[i+6] = d;
    }
}

// K=2048. Physical transpose of K-by-K matrix in strips of eight.
// Both the outgoing digit pair and the prior parity lookup use this map.
inline uint pairLocation(uint d) {
    return ((d & 2040)<<11) | ((d>>11)<<3) | (d&7);
}

// Each 32x32 block of the intermediate matrix occupies 8192 bytes.
// Preserve eight adjacent values for the inner transform.
inline uint slot(uint l, uint h) {
    return ((l>>5)<<16) | ((h>>5)<<10) | ((h&24)<<5) | ((l&31)<<3) | (h&7);
}

// One transform along a for each h. The second dimension is handled in
// the square kernel, so there is only one full-size intermediate array.
kernel void columns(device const uint2* src [[buffer(0)]],
                    device uint2* dst [[buffer(1)]],
                    constant Tables& table [[buffer(2)]],
                    uint h [[threadgroup_position_in_grid]],
                    uint row [[thread_index_in_threadgroup]]) {
    threadgroup uint2 tile[2048];
    uint2 x[8];
    #pragma unroll
    for (uint i=0;i<8;++i) {
        uint a = row + 256*i, d = a*2048+h;
        if (pass==0) {
            long2 pair = reinterpret_cast<device const long2*>(src)[pairLocation(d)] + (long(Q)<<10);
            x[i] = scaleQ(reduceQ(ulong(pair.x),ulong(pair.y)),weights(table,2*d));
        } else {
            x[i] = productQ(conjQ(src[slot(a,h)]),root(table,a*h));
        }
    }
    fft2048(x,table,tile,row);
    #pragma unroll
    for (uint i=0;i<8;++i) {
        uint a = row+256*i;
        if (pass==0) {
            dst[slot(a,h)] = productQ(x[i],root(table,a*h));
        } else {
            uint d = a*2048+h;
            dst[pairLocation(d)] = scaleQ(conjQ(x[i]),weights(table,2*d));
        }
    }
}

// Each group owns two complete rows. In group zero these are the two
// self-paired rows, l=0 and l=1024. No other group touches either one.
kernel void innerSquare(device uint2* data [[buffer(0)]],
                        constant Tables& table [[buffer(1)]],
                        uint group [[threadgroup_position_in_grid]],
                        uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint2 tile[4096];
    uint side = tid>>8, row = tid&255;
    uint l = side ? (group ? 2048-group : 1024) : group;
    uint2 x[8];
    #pragma unroll
    for (uint i=0;i<8;++i)
        x[i] = data[slot(l,row+256*i)];
    fft2048(x,table,tile+2048*side,row);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    #pragma unroll
    for (uint i=0;i<8;++i)
        tile[side*2048+row+256*i] = x[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);

    uint partner = (group==0 ? side : 1-side)*2048;
    uint2 one = table.root256[0];
    #pragma unroll
    for (uint i=0;i<8;++i) {
        uint j = row+256*i;
        uint mirror = (0u-j-uint(l!=0))&2047;
        uint2 difference = minusQ(x[i],conjQ(tile[partner+mirror]));
        uint2 z = productQ(table.low[l],table.high[j]);
        uint2 correction = productQ(squareQ(difference),plusQ(one,z));
        uint2 y = squareQ(x[i]);
        y = plusQ(y,y);
        // Fold the leading conjugation of the inverse into the square.
        x[i] = conjQ(minusQ(plusQ(y,y),correction));
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    fft2048(x,table,tile+2048*side,row);
    #pragma unroll
    for (uint i=0;i<8;++i)
        data[slot(l,row+256*i)] = conjQ(x[i]);
}

// Exercise cases that put the old unreduced real product above RQ.
kernel void squareCases(device uint2* values [[buffer(0)]], uint i [[thread_position_in_grid]]) {
    values[i] = squareQ(values[i]);
}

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

// Eight 256-point columns per workgroup. DIF radix 8,8,4, with the
// two intermediate exchanges entirely in threadgroup memory.
inline void fft256(thread uint2* x, constant Tables& table, threadgroup uint2* tile,
                   uint row, uint col) {
    fft8(x,table.root256[32]);
    #pragma unroll
    for (uint f=0; f<8; ++f) {
        uint2 y = f ? productQ(x[f],table.root256[row*f]) : x[f];
        tile[(f*32+row)*8+col] = y;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint f = row >> 2, rem = row & 3;
    #pragma unroll
    for (uint j=0; j<8; ++j)
        x[j] = tile[(f*32+rem+4*j)*8+col];
    fft8(x,table.root256[32]);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    #pragma unroll
    for (uint g=0; g<8; ++g) {
        uint2 y = g ? productQ(x[g],table.root256[8*rem*g]) : x[g];
        tile[(g*32+row)*8+col] = y;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    #pragma unroll
    for (uint i=0; i<2; ++i) {
        uint k = row + 32*i;
        uint pos = ((k>>3)*32 + (k&7)*4)*8 + col;
        uint2 a=tile[pos], b=tile[pos+8], c=tile[pos+16], d=tile[pos+24];
        fft4(a,b,c,d);
        x[i] = a; x[i+2] = b; x[i+4] = c; x[i+6] = d;
    }
}

// Packed index = c + 64*b + 16384*a. After the two forward passes,
// the row with frequency l=kA+256*kB occupies 64 consecutive positions.
kernel void columns(device const uint2* src [[buffer(0)]],
                    device uint2* dst [[buffer(1)]],
                    constant Tables& table [[buffer(2)]],
                    uint group [[threadgroup_position_in_grid]],
                    uint tid [[thread_index_in_threadgroup]]) {
    threadgroup uint2 tile[2048];
    bool middle = pass==1 || pass==3;
    bool inverse = pass>=3;
    uint col = tid&7, row = tid>>3, h = group*8+col;
    uint base = middle ? ((h>>6)*16384+(h&63)) : h;
    uint stride = middle ? 64 : 16384;
    uint phase = middle ? ((h&63)<<8) : h;
    uint2 x[8];
    #pragma unroll
    for (uint j=0; j<8; ++j) {
        uint k = row+32*j;
        uint index = base+k*stride;
        if (inverse) {
            x[j] = productQ(conjQ(src[h+k*16384]),root(table,phase*k));
        } else if (middle) {
            x[j] = src[index];
        } else {
            long2 pair = reinterpret_cast<device const long2*>(src)[index] + (long(Q)<<10);
            x[j] = scaleQ(reduceQ(ulong(pair.x),ulong(pair.y)),weights(table,2*index));
        }
    }
    fft256(x,table,tile,row,col);
    #pragma unroll
    for (uint j=0; j<8; ++j) {
        uint k = row+32*j;
        uint index = base+k*stride;
        if (!inverse) {
            dst[h+k*16384] = productQ(x[j],root(table,phase*k));
        } else {
            uint2 v = conjQ(x[j]);
            dst[index] = middle ? v : scaleQ(v,weights(table,2*index));
        }
    }
}

// A lane owns two positions of one 64-point transform. The exchange is
// its own inverse, so the inverse DIT consumes DIF output in place.
inline void exchangeQ(thread uint2& a, thread uint2& b, uint bit, uint lane) {
    bool upper = (lane & bit) != 0;
    uint2 other = simd_shuffle_xor(upper ? a : b, ushort(bit));
    if (upper) a = other;
    else b = other;
}

inline void forward64(thread uint2& a, thread uint2& b, constant Tables& table, uint lane) {
    #pragma unroll
    for (uint stage=0; stage<6; ++stage) {
        uint2 d = minusQ(a,b);
        a = plusQ(a,b);
        b = stage==5 ? d : productQ(d,table.root256[4*((lane << stage)&31)]);
        if (stage<5) exchangeQ(a,b,16>>stage,lane);
    }
}

inline void inverse64(thread uint2& a, thread uint2& b, constant Tables& table, uint lane) {
    #pragma unroll
    for (int stage=5; stage>=0; --stage) {
        if (stage<5) exchangeQ(a,b,16>>stage,lane);
        uint2 d = stage==5 ? b : productQ(b,conjQ(table.root256[4*((lane << stage)&31)]));
        b = minusQ(a,d);
        a = plusQ(a,d);
    }
}

// Match k=l+65536*j with -k. For l>0 the opposite row has j'=63-j.
// Row zero is exceptional, with j'=-j mod 64 and two fixed points.
inline void reflectQ(thread uint2& a, thread uint2& b, uint l, uint lane, uint j) {
    ushort from = ushort(l==0 ? reverse_bits(0u-j)>>27 : 31-lane);
    uint2 x = simd_shuffle(a,from);
    uint2 y = simd_shuffle(b,from);
    bool fixed = l==0 && j==0;
    a = fixed ? x : y;
    b = fixed ? y : x;
}

inline void squarePair(thread uint2& a, thread uint2& b, uint2 w) {
    // C = E+iO. Return 4*(E^2+z^k O^2+2iEO)/R at each packed frequency.
    uint2 t = productQ(squareQ(minusQ(a,conjQ(b))),w);
    uint2 x = squareQ(a), y = squareQ(b);
    x = plusQ(x,x);
    y = plusQ(y,y);
    a = minusQ(plusQ(x,x),t);
    b = minusQ(plusQ(y,y),conjQ(t));
}

kernel void innerSquare(device uint2* data [[buffer(0)]],
                        constant Tables& table [[buffer(1)]],
                        uint index [[thread_position_in_grid]]) {
    uint lane = index&31, l = index>>5;
    if (l>32768) return;
    uint other = (0u-l)&65535;
    uint pos = 64*l+lane, mirror = 64*other+lane;
    uint2 a = data[pos], b = data[pos+32], c = data[mirror], d = data[mirror+32];
    forward64(a,b,table,lane);
    forward64(c,d,table,lane);
    uint j = reverse_bits(lane)>>27;
    reflectQ(c,d,l,lane,j);
    uint2 z = root(table,l+(j<<16));
    uint2 one = table.root256[0];
    squarePair(a,c,plusQ(one,z));
    squarePair(b,d,minusQ(one,z));
    reflectQ(c,d,l,lane,j);
    inverse64(a,b,table,lane);
    inverse64(c,d,table,lane);
    data[pos] = a;
    data[pos+32] = b;
    if (other != l) {
        data[mirror] = c;
        data[mirror+32] = d;
    }
}

// Exercise cases that put the old unreduced real product above RQ.
kernel void squareCases(device uint2* values [[buffer(0)]], uint i [[thread_position_in_grid]]) {
    values[i] = squareQ(values[i]);
}

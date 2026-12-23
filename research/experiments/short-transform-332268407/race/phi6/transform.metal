constant uint pass [[function_constant(1)]];
struct Tables {
    int2 root256[256], root72[72], inTwist[256], outTwist[256];
    int2 w, unmix;
};

// 6L = 28,311,552. Split theta^e at bit 12 into a pair of table reads.
inline int2 phaseQ(device const int2* roots, uint e) {
    return productQ(roots[e&4095],roots[4096+(e>>12)]);
}

inline void fft4(thread int2& a, thread int2& b, thread int2& c, thread int2& d) {
    int2 even = plusQ(a,c), odd = plusQ(b,d);
    int2 x = minusQ(a,c), y = timesI(minusQ(b,d));
    a = plusQ(even,odd);
    b = plusQ(x,y);
    c = minusQ(even,odd);
    d = minusQ(x,y);
}

inline void fft8(thread int2* x, int2 omega) {
    int2 a = x[0], b = x[2], c = x[4], d = x[6];
    int2 e = x[1], f = x[3], g = x[5], h = x[7];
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
inline void fft256(thread int2* x, constant Tables& table, threadgroup int2* tile,
                   uint row, uint col) {
    fft8(x,table.root256[32]);
    #pragma unroll
    for (uint f=0; f<8; ++f) {
        int2 y = f ? productQ(x[f],table.root256[row*f]) : x[f];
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
        int2 y = g ? productQ(x[g],table.root256[8*rem*g]) : x[g];
        tile[(g*32+row)*8+col] = y;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    #pragma unroll
    for (uint i=0; i<2; ++i) {
        uint k = row + 32*i;
        uint pos = ((k>>3)*32 + (k&7)*4)*8 + col;
        int2 a=tile[pos], b=tile[pos+8], c=tile[pos+16], d=tile[pos+24];
        fft4(a,b,c,d);
        x[i] = a; x[i+2] = b; x[i+4] = c; x[i+6] = d;
    }
}

// Our packed digit x+yW has W^2=W-1 and W=B^L. The transform
// evaluates at theta^(6k+1), where theta^L=W. The factor theta^h
// combines with the usual transform phase after the outer columns.
kernel void columns(device const int2* src [[buffer(0)]],
                    device int2* dst [[buffer(1)]],
                    constant Tables& table [[buffer(2)]],
                    device const int2* roots [[buffer(3)]],
                    uint group [[threadgroup_position_in_grid]],
                    uint tid [[thread_index_in_threadgroup]]) {
    threadgroup int2 tile[2048];
    bool middle = pass==1 || pass==3;
    bool inverse = pass>=3;
    const uint height = 72*256;
    uint col = tid&7, row = tid>>3, h = group*8+col;
    uint base = middle ? ((h/72)*height + h%72) : h;
    uint stride = middle ? 72 : height;
    uint step = middle ? (h%72)*1536 : 6*h;
    uint bias = middle ? 0 : h;
    int2 x[8];
    #pragma unroll
    for (uint j=0;j<8;++j) {
        uint k = row+32*j;
        uint index = base+k*stride;
        if (inverse) {
            x[j] = productQ(conjQ(src[h+k*height]),phaseQ(roots,step*k+bias));
        } else if (middle) {
            x[j] = src[index];
        } else {
            long2 pair = reinterpret_cast<device const long2*>(src)[index];
            int2 raw = reduceQ(pair.x,pair.y);
            int2 packed = plusQ(int2(raw.x,0),productQ(int2(raw.y,0),table.w));
            x[j] = productQ(packed,table.inTwist[k]);
        }
    }
    fft256(x,table,tile,row,col);
    #pragma unroll
    for (uint j=0;j<8;++j) {
        uint k = row+32*j;
        uint index = base+k*stride;
        if (!inverse) {
            dst[h+k*height] = productQ(x[j],phaseQ(roots,step*k+bias));
        } else if (middle) {
            dst[index] = conjQ(x[j]);
        } else {
            int2 v = productQ(conjQ(x[j]),table.outTwist[k]);
            int2 pair = plusQ(int2(v.x,0),scaleQ(int2(v.y),table.unmix));
            reinterpret_cast<device uint2*>(dst)[index] = canonicalQ(pair);
        }
    }
}

// The primitive cube root h obeys h^2=-1-h, giving both side bins
// from a single multiplication by h.
inline void fft3(thread int2& a, thread int2& b, thread int2& c, int2 h) {
    int2 d = productQ(minusQ(b,c),h);
    int2 sum = plusQ(a,plusQ(b,c));
    int2 left = plusQ(minusQ(a,c),d);
    int2 right = minusQ(minusQ(a,b),d);
    a = sum;
    b = left;
    c = right;
}

inline void fft9(thread int2* x, constant Tables& table) {
    int2 h = table.root72[24];
    #pragma unroll
    for (uint i=0;i<3;++i) fft3(x[i],x[i+3],x[i+6],h);
    x[4] = productQ(x[4],table.root72[8]);
    x[5] = productQ(x[5],table.root72[16]);
    x[7] = productQ(x[7],table.root72[16]);
    x[8] = productQ(x[8],table.root72[32]);
    #pragma unroll
    for (uint i=0;i<3;++i) fft3(x[3*i],x[3*i+1],x[3*i+2],h);
    int2 t = x[1]; x[1] = x[3]; x[3] = t;
    t = x[2]; x[2] = x[6]; x[6] = t;
    t = x[5]; x[5] = x[7]; x[7] = t;
}

// 32 independent rows of length 72. Each field element represents
// an entire coefficient in the quadratic ring. No opposite-frequency
// partner is required to square it.
kernel void innerSquare(device int2* data [[buffer(0)]],
                        constant Tables& table [[buffer(1)]],
                        uint group [[threadgroup_position_in_grid]],
                        uint tid [[thread_index_in_threadgroup]]) {
    threadgroup int2 tile[32*72];
    uint r = tid&7, row = tid>>3;
    uint index = (group*32+row)*72+r;
    if (tid<256) {
        int2 x[9];
        #pragma unroll
        for (uint i=0;i<9;++i) x[i] = data[index+8*i];
        fft9(x,table);
        #pragma unroll
        for (uint f=0;f<9;++f)
            tile[(row*9+f)*8+r] = f ? productQ(x[f],table.root72[r*f]) : x[f];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    int2 y[8];
    #pragma unroll
    for (uint i=0;i<8;++i) y[i] = tile[8*tid+i];
    fft8(y,table.root256[32]);
    #pragma unroll
    for (uint i=0;i<8;++i) y[i] = conjQ(squareQ(y[i]));
    fft8(y,table.root256[32]);
    // Each thread writes only the eight values it read.
    #pragma unroll
    for (uint i=0;i<8;++i) tile[8*tid+i] = y[i];
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (tid<256) {
        int2 x[9];
        #pragma unroll
        for (uint f=0;f<9;++f) {
            int2 v = tile[(row*9+f)*8+r];
            x[f] = f ? productQ(v,table.root72[r*f]) : v;
        }
        fft9(x,table);
        #pragma unroll
        for (uint i=0;i<9;++i) data[index+8*i] = conjQ(x[i]);
    }
}

kernel void fieldChecks(device const int2* input [[buffer(0)]],
                        device int2* out [[buffer(1)]],
                        uint i [[thread_position_in_grid]]) {
    int2 x = input[2*i], y = input[2*i+1];
    out[4*i] = plusQ(x,y);
    out[4*i+1] = minusQ(x,y);
    out[4*i+2] = productQ(x,y);
    out[4*i+3] = squareQ(x);
}

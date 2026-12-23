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

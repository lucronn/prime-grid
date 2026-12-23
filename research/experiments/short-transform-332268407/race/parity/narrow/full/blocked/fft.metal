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

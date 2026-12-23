// Only the M61 channel changes at the boundary. The two consecutive
// physical lines in a width block map to neighboring packed height slots.
#if defined(ORBIT_CARRY)
#if !METAL_BACKEND || WMUL != 2 || WIDTH != 2048 || G_W != 256 || SHUFL_BYTES_W != 8 || LDSPAD_W
#error Unexpected packed carry configuration
#endif

u32 orbitBase(u32 line) {
    const u32 mask = (1u << ORBIT_SHIFT) - 1;
    const u32 y = line % SMALL_HEIGHT;
    const u32 j = (line / SMALL_HEIGHT + 3*(y & ~1u)) % 5;
    return (j*SMALL_HEIGHT + (y & ~mask))*WIDTH + (y & mask);
}

void readOrbit(CP(GF61) src, GF61 *u, local GF61 *tile, u32 line, u32 me) {
    const u32 base = orbitBase(line & ~1u) + (me & 1);
    const u32 x = me / 2;
    // 512 threads move four complex values each per 32 KiB exchange.
    #pragma unroll
    for (u32 halfIndex = 0; halfIndex < 2; ++halfIndex) {
        barFence();
        for (u32 k = 0; k < 4; ++k) {
            const u32 col = x + G_W*(4*halfIndex + k);
            tile[512*k + (me & 1)*256 + x] = FFTLOAD(&src[base + (col << ORBIT_SHIFT)]);
        }
        barFence();
        for (u32 k = 0; k < 4; ++k) u[4*halfIndex+k] = tile[512*k + me];
    }
    barFence();
}

void writeOrbit(P(GF61) dst, GF61 *u, local GF61 *tile, u32 line, u32 me) {
    const u32 base = orbitBase(line & ~1u) + (me & 1);
    const u32 x = me / 2;
    #pragma unroll
    for (u32 halfIndex = 0; halfIndex < 2; ++halfIndex) {
        barFence();
        for (u32 k = 0; k < 4; ++k) tile[512*k + me] = u[4*halfIndex+k];
        barFence();
        for (u32 k = 0; k < 4; ++k) {
            const u32 col = x + G_W*(4*halfIndex + k);
            GF61 value = tile[512*k + (me & 1)*256 + x];
            FFTSTORE(&dst[base + (col << ORBIT_SHIFT)], value);
        }
    }
}
#endif

// One block per pair of width frequencies. The five sets of 64 threads
// each own one radix-five output during the two height transforms.
#if defined(ORBIT_TEST)
#include "fft-middle.cl"
#if WIDTH != 2048 || SMALL_HEIGHT != 512 || MIDDLE != 5 || G_H != 64 || NH != 8
#error Unsupported orbit geometry
#endif
#if INPLACE || PAD_SIZE || SHUFL_BYTES_H != 8 || LDSMUL_H != 1 || TAIL_TRIGS61 || !SINGLE_WIDE || !SINGLE_KERNEL
#error Unexpected orbit data layout
#endif
#if !METAL_BACKEND
#error The synchronized five-group experiment currently uses Metal
#endif

// Store both members of each adjacent pair of physical lines together.
// Odd y is one position further in the 5-cycle, or +3 in steps of 512.
#ifndef ORBIT_SHIFT
#define ORBIT_SHIFT 5
#endif
u32 orbitAddress(u32 x, u32 y, u32 j) {
    const u32 mask = (1u << ORBIT_SHIFT) - 1;
    return (j*SMALL_HEIGHT + (y & ~mask))*WIDTH + (x << ORBIT_SHIFT) + (y & mask);
}

void orbitRead(GF61 *a, CP(GF61) src, u32 x, u32 y, TrigGF61 roots, bool packed) {
    if (packed) {
        GF61 raw[5];
        for (u32 j = 0; j < 5; ++j) raw[j] = FFTLOAD(&src[orbitAddress(x,y,j)]);
        for (u32 j = 0; j < 5; ++j) a[j] = (y & 1) ? raw[(j+2)%5] : raw[j];
    } else {
        readMiddleInLine(a, src, y, x);
    }
    pfaMiddleIn(a, x, y, roots);
}

void orbitWrite(GF61 *a, P(GF61) dst, u32 x, u32 y, TrigGF61 roots, bool packed) {
    pfaMiddleOut(a, x, y, roots, !packed);
    if (packed) {
        for (u32 j = 0; j < 5; ++j) {
            GF61 value = (y & 1) ? a[(j+3)%5] : a[j];
            FFTSTORE(&dst[orbitAddress(x,y,j)], value);
        }
    } else {
        const u32 rows = OUT_WG / OUT_SIZEX;
        const u32 me = y % OUT_SIZEX * rows + x % rows;
        writeMiddleOutLine(dst + me, a, x / rows, y / OUT_SIZEX);
    }
}

// A 5 by 5 transpose of 64-element vectors takes 25 KiB. The remaining
// three vectors fit in a second epoch. Every thread executes every fence.
void orbitForward(GF61 *u, local GF61 *tile, CP(GF61) src, u32 x, TrigGF61 roots, bool packed) {
    const u32 me = get_local_id(0);
    const u32 row = me / G_H;
    const u32 lane = me % G_H;
    GF61 a[5];
    orbitRead(a, src, x, me, roots, packed);
    barFence();
    for (u32 j = 0; j < 5; ++j) tile[me + j*320] = a[j];
    barFence();
    for (u32 k = 0; k < 5; ++k) u[k] = tile[row*320 + k*64 + lane];
    barFence();
    if (row < 3) {
        orbitRead(a, src, x, me + 320, roots, packed);
        for (u32 j = 0; j < 5; ++j) tile[me + j*320] = a[j];
    }
    barFence();
    for (u32 k = 0; k < 3; ++k) u[k+5] = tile[row*320 + k*64 + lane];
}

void orbitInverse(GF61 *u, local GF61 *tile, P(GF61) dst, u32 x, TrigGF61 roots, bool packed) {
    const u32 me = get_local_id(0);
    const u32 row = me / G_H;
    const u32 lane = me % G_H;
    GF61 a[5];
    barFence();
    for (u32 k = 0; k < 5; ++k) tile[row*320 + k*64 + lane] = u[k];
    barFence();
    for (u32 j = 0; j < 5; ++j) a[j] = tile[me + j*320];
    orbitWrite(a, dst, x, me, roots, packed);
    barFence();
    for (u32 k = 0; k < 3; ++k) tile[row*320 + k*64 + lane] = u[k+5];
    barFence();
    if (row < 3) {
        for (u32 j = 0; j < 5; ++j) a[j] = tile[me + j*320];
        orbitWrite(a, dst, x, me + 320, roots, packed);
    }
}

KERNEL_CAP(320) orbitSquareGF61(PA_TS(T2) out, CPA_TS(T2) in, u32 layout, Trig smallTrig, Trig middleTrig) {
    local GF61 tile[1600];
    const u32 me = get_local_id(0);
    const u32 lane = me % G_H;
    const u32 row = me / G_H;
    const u32 x = get_group_id(0);
    const u32 mirror = x ? WIDTH - x : WIDTH/2;
    const bool packedInput = layout & 1;
    const bool packedOutput = layout & 2;
    CP(GF61) src = (CP(GF61)) (in + DISTGF61);
    P(GF61) dst = (P(GF61)) (out + DISTGF61);
    TrigGF61 roots = (TrigGF61) (middleTrig + DISTMTRIGGF61);
    TrigGF61 heights = (TrigGF61) (smallTrig + DISTHTRIGGF61);
    GF61 u[NH], v[NH];
    orbitForward(u, tile, src, x, roots, packedInput);
    orbitForward(v, tile, src, mirror, roots, packedInput);
    barFence();

    // fft_common uses the group index internally. Reversal instead needs
    // an explicit pointer to the individual group's part of shared memory.
    LDSinit(tile, 5);
    fft_HEIGHT1(tile, u, heights, 5, lane);
    fft_HEIGHT1(tile, v, heights, 5, lane);
    local GF61 *scratch = tile + row * (LDS_SHUFL_BYTES(5) / sizeof(GF61));
    const u32 line = row*WIDTH + x;
    GF61 trig = TOLOAD(&heights[2*SMALL_HEIGHT + TAIL_TRIG_LINE(line)*G_H + lane]);
    if (x == 0) {
        reverse(scratch, u + NH/2, true);
        pairSq(NH/2, u, u + NH/2, trig, true);
        reverse(scratch, u + NH/2, true);
        GF61 shifted = cmul(trig, TAILTGF61);
        reverse(scratch, v + NH/2, false);
        pairSq(NH/2, v, v + NH/2, shifted, false);
        reverse(scratch, v + NH/2, false);
    } else {
        reverseLine(scratch, v);
        pairSq(NH, u, v, trig, false);
        reverseLine(scratch, v);
    }
    fft_HEIGHT2(tile, v, heights, 5, lane);
    fft_HEIGHT2(tile, u, heights, 5, lane);
    orbitInverse(u, tile, dst, x, roots, packedOutput);
    orbitInverse(v, tile, dst, mirror, roots, packedOutput);
}
#endif

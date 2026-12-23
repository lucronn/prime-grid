// Append to sixteen.metal with UNIT_STAGED defined. The input arrays
// contain complete natural-order inverses, including the checked zero
// at 4m-1. The final shift is balanced, so the outgoing integer K is
// subtracted at the low end and uK at the midpoint.
kernel void streamSeams(device const uint *p [[buffer(0)]],
                        device const uint *q [[buffer(1)]],
                        device const uint *r [[buffer(2)]],
                        device const uint *table [[buffer(3)]],
                        device long *result [[buffer(4)]],
                        constant Args& a [[buffer(6)]],
                        constant long *u [[buffer(7)]],
                        device long4 *edge [[buffer(8)]],
                        uint lane [[thread_index_in_threadgroup]]) {
    (void)table;
    (void)result;
    threadgroup Window<13> w;
    threadgroup long2 seam[13];
    threadgroup Pieces last[15];
    threadgroup long outgoing[12];
    readWindow(w, p, q, r, a.m, int(a.m)-3, lane, 128);
    if (lane < tail) {
        long4 pair = foldPair(w, lane, u, a.factor);
        seam[lane] = pair.xz;
        last[lane] = balanced(pair.y, pair.w);
    } else if (lane < tail+2) {
        last[lane] = {0, 0, 0};
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 12) {
        long k = diagonal(last, lane+3);
        if (!lane) k += (diagonal(last, 2)+H) >> 40;
        outgoing[lane] = k;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane < 23) {
        long4 delta(0);
        if (lane < tail) delta.yw = seam[lane];
        if (lane >= 3) {
            uint i = lane-3;
            if (i < 12) delta.x = -outgoing[i];
            Product sum = {long2(0), long2(0), long2(0)};
            for (uint j = 0; j < taps; ++j)
                if (i-j < 12) accumulate(sum, long2(outgoing[i-j], 0l), u[j]);
            delta.yw -= productValue(sum).xz;
        }
        edge[lane] = delta;
    }
}

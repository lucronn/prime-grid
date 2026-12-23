// Appended to the fixed-shift reduction and scalar CRT kernels.
// One group owns an interval of both digit rows. Reconstruct each
// needed coefficient once per group, including the overlap on the left.
struct StreamWindow {
    Word first[lanes+radius+2], last[lanes+radius+2];
    Word second[lanes+2], third[lanes+2];
    long2 outer[lanes+radius];
};

inline Word streamWord(device const uint *p, device const uint *q, device const uint *r,
                       device const long *digits, uint m, uint row, int offset) {
    if (uint(offset) >= m) return {0, 0, 0};
    uint i = row*m+uint(offset);
    if (i == 4*m-1) return {0, 0, 0};
    return scalarCoefficient(p[i], q[i], r[i], digits, i);
}

// Fixed zero shift. The preceding two coefficients supply the middle
// and signed high limbs. No access to a following word is necessary.
inline long streamShort(threadgroup const Word *v, uint j) {
    long low = long(v[j+2].lo) | (long(v[j+2].mid & 15u) << 32);
    long mid = long(v[j+1].mid >> 4) | (long(v[j+1].hi & 255u) << 28);
    return low+mid+(as_type<int>(v[j].hi) >> 8);
}

inline void readWindow(threadgroup StreamWindow& w, device const uint *p,
                       device const uint *q, device const uint *r, device const long *digits,
                       constant Args& a, int first, uint size, uint lane, uint stride) {
    for (uint j = lane; j < size+2; j += stride) {
        int i = first+int(j)-2;
        w.second[j] = streamWord(p, q, r, digits, a.m, 1, i);
        w.third[j] = streamWord(p, q, r, digits, a.m, 2, i);
    }
    // Keep the same center index as foldPair, skipping the unused prefix.
    uint skip = radius+1-a.count;
    for (uint j = skip+lane; j < size+radius+2; j += stride) {
        int i = first+int(j)-int(radius)-2;
        w.first[j] = streamWord(p, q, r, digits, a.m, 0, i);
        w.last[j] = streamWord(p, q, r, digits, a.m, 3, i);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint j = skip+lane; j < size+radius; j += stride)
        w.outer[j] = long2(streamShort(w.first, j), streamShort(w.last, j));
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

inline long4 streamPair(threadgroup const StreamWindow& w, constant Args& a,
                        constant long *u, uint lane) {
    long2 inner(streamShort(w.second, lane), streamShort(w.third, lane));
    return foldPair(inner, a, u, w.outer, lane);
}

kernel void streamSeams(device const uint *p [[buffer(0)]],
                        device const uint *q [[buffer(1)]],
                        device const uint *r [[buffer(2)]],
                        device const long *digits [[buffer(3)]],
                        constant Args& a [[buffer(6)]],
                        constant long *u [[buffer(7)]],
                        device long4 *edge [[buffer(8)]],
                        uint lane [[thread_index_in_threadgroup]]) {
    threadgroup StreamWindow w;
    threadgroup long2 seam[tail];
    threadgroup Pieces last[tail+2];
    threadgroup long outgoing[spill+2];
    readWindow(w, p, q, r, digits, a, int(a.m)-3, tail, lane, 128);
    long4 y(0);
    if (lane < tail) y = streamPair(w, a, u, lane);
    writeEdges(y, a, u, edge, seam, last, outgoing, lane);
}

kernel void streamTiles(device const uint *p [[buffer(0)]],
                        device const uint *q [[buffer(1)]],
                        device const uint *r [[buffer(2)]],
                        device const long *digits [[buffer(3)]],
                        device long *result [[buffer(4)]],
                        constant Args& a [[buffer(6)]],
                        constant long *u [[buffer(7)]],
                        device const long4 *edge [[buffer(8)]],
                        uint lane [[thread_index_in_threadgroup]],
                        uint group [[threadgroup_position_in_grid]]) {
    threadgroup StreamWindow w;
    threadgroup Pieces lower[lanes], upper[lanes];
    int first = int(group*tile)-3;
    readWindow(w, p, q, r, digits, a, first, lanes, lane, lanes);
    int i = first+int(lane);
    long4 y(0);
    if (uint(i) < a.m) y = streamPair(w, a, u, lane);
    if (i < int(corrections)) y += edge[i+3];
    lower[lane] = balanced(y.x, y.z);
    upper[lane] = balanced(y.y, y.w);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (lane >= 3 && uint(i) < a.m) {
        result[i] = emit(lower, lane);
        result[a.m+i] = emit(upper, lane);
    }
}

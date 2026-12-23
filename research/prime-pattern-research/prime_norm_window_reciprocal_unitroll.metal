// Append to the 40-bit streamed primitives. Here L=B^m and the
// final threshold is fixed at H, so the top digit is exactly zero.
struct Roll {
    ulong shortenState[4];
    ulong carry[2];
    uint low[16];
    uint high[5];
};

// After consuming raw j retain mid[j]+hi[j-1] and hi[j]. The signed
// high is a 16-bit quantity. Bias the pending value into 41 bits,
// keeping an all-zero initial state equivalent to two leading zeros.
inline long rollShort(thread ulong& state, Word raw) {
    long pending = long((state & ((2ul << 40)-1)) ^ 32768ul)-32768l;
    long prior = long(((state >> 41) & 65535ul) ^ 32768ul)-32768l;
    long low = long(raw.lo) | (long(raw.mid & 255u) << 32);
    long mid = long(raw.mid >> 8) | (long(raw.hi & 65535u) << 24);
    state = (ulong(mid+prior+32768l) ^ 32768ul) | (ulong(raw.hi >> 16) << 41);
    return low+pending;
}

// Shortened coefficients lie in [-32768,2B+32765]. A ten-bit
// extension suffices: high code 1023 denotes -1, all others 0..512.
inline long rollDecode(uint low, uint code) {
    long high = code == 1023u ? -1l : long(code);
    return long(low)+high*4294967296l;
}

inline long4 rollTerms(thread Roll& state, long4 terms, constant long *u, uint factor, bool needed) {
    long w = terms.x, b = terms.y, c = terms.z, v = terms.w;
    long4 pair(0);
    if (needed) {
        Product sum = {long2(0), long2(0), long2(0)};
        accumulate(sum, long2(w, v), u[0]);
        #pragma unroll
        for (uint j = 0; j < 8; ++j) {
            uint word = (20*j)/32, shift = (20*j)%32;
            uint packed = state.high[word] >> shift;
            if (shift > 12) packed |= state.high[word+1] << (32-shift);
            long prevW = rollDecode(state.low[2*j], packed & 1023u);
            long prevV = rollDecode(state.low[2*j+1], (packed >> 10) & 1023u);
            accumulate(sum, long2(prevW, prevV), u[j+1]);
        }
        pair = long(factor)*(long4(long2(b-v, c-w), 0l, 0l)-productValue(sum));
    }

    #pragma unroll
    for (int j = 15; j >= 2; --j) state.low[j] = state.low[j-2];
    #pragma unroll
    for (int j = 4; j >= 1; --j) state.high[j] = (state.high[j] << 20) | (state.high[j-1] >> 12);
    state.low[0] = uint(w);
    state.low[1] = uint(v);
    state.high[0] = (state.high[0] << 20) | (uint(w >> 32) & 1023u) | ((uint(v >> 32) & 1023u) << 10);
    return pair;
}

inline long4 rollPair(thread Roll& state, Word x0, Word x1, Word x2, Word x3,
                      constant long *u, uint factor, bool needed) {
    long4 terms = long4(rollShort(state.shortenState[0], x0), rollShort(state.shortenState[1], x1),
                        rollShort(state.shortenState[2], x2), rollShort(state.shortenState[3], x3));
    return rollTerms(state, terms, u, factor, needed);
}

// Pack the incoming diagonal, its delayed high and the previous shift
// into 41, 12 and 2 bits. The tail needs the diagonal before recoding.
inline long rollPrevious(ulong state) {
    return long(((state >> 53) & 3ul) ^ 2ul)-2l;
}

inline long rollDiagonal(thread ulong& state, long lo, long hi, long offset) {
    Pieces x = balanced(lo, hi);
    long pending = long((state & ((2ul << 40)-1)) ^ ulong(B))-B;
    long prior = long(((state >> 41) & 4095ul) ^ 2048ul)-2048l;
    long t = x.low+pending;
    long shift = (t+offset) >> 40;
    state = (ulong(x.mid+prior) & ((2ul << 40)-1))
          | ((ulong(x.high) & 4095ul) << 41) | ((ulong(shift) & 3ul) << 53);
    return t;
}

inline long rollDigit(thread ulong& state, long lo, long hi, long offset) {
    long previous = rollPrevious(state);
    long t = rollDiagonal(state, lo, hi, offset);
    return t-B*rollPrevious(state)+previous;
}

// The first lane of the first strip wraps to the final 13 columns
// of the last row. Its lower carry seeds the midpoint. The same lane
// writes and consumes all 20 corrections. The 12 temporary words
// can use released inverse scratch between column batches.
inline void rollSeam(thread Roll& state, constant long *u, uint factor,
                     threadgroup long *outgoing, device long4 *edge) {
    ulong middle = state.carry[0];
    long previous = rollPrevious(state.carry[1]);
    Word zero = {0, 0, 0};
    for (uint i = 0; i < 12; ++i) {
        long4 pair(0);
        if (i < 10) pair = rollPair(state, zero, zero, zero, zero, u, factor, true);
        outgoing[i] = rollDiagonal(state.carry[1], pair.y, pair.w, H);
        if (i < 10) edge[i] = long4(0l, pair.x, 0l, pair.z);
    }
    outgoing[0] += previous;
    for (uint i = 0; i < 20; ++i) {
        long4 delta = i < 10 ? edge[i] : long4(0);
        if (i < 12) delta.x -= outgoing[i];
        Product sum = {long2(0), long2(0), long2(0)};
        for (uint j = 0; j < 9; ++j)
            if (i-j < 12) accumulate(sum, long2(outgoing[i-j], 0l), u[j]);
        delta.yw -= productValue(sum).xz;
        edge[i] = delta;
    }
    state = Roll{};
    state.carry[1] = middle;
}

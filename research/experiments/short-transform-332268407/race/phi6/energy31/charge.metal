// The loader accepts |x|,|y| <= 2^35+2^24. Quantize absolute
// values UP in units of 2^32. The global sum fits one uint.
inline uint squareUpper(long x) {
    uint units = uint(-(min(x,-x) >> 32));
    return units*units;
}

inline uint charge(long2 d) {
    return squareUpper(d.x) + squareUpper(d.y) + squareUpper(d.x+d.y);
}

// The input is signed. Add 32Q before unsigned Montgomery reduction
// to make both coordinates nonnegative without changing their residues.
inline uint2 loadPair(long2 d) {
    return reduceQ(32L*Q+d.x,32L*Q+d.y);
}

// Field q=2^32-17. The high limb of a 64-bit product is worth 17.
// After two folds a single subtraction is sufficient.
u32 checkReduce(u64 value) {
    const u64 q = 4294967279ul;
    u64 a = (u32)value + 17ul*(value>>32);
    u64 b = (u32)a + 17ul*(a>>32);
    return (u32)(b>=q ? b-q : b);
}

u32 checkDigit(i64 digit) {
    // The sign bit contributes -2^64 for a negative two's complement word.
    u64 x = (u32)digit + 17ul*(u32)(digit>>32);
    return checkReduce(x + 4294967279ul - (digit<0 ? 289ul : 0ul));
}

u32 checkCoefficient(i96 c) {
    u64 x = (u64)i96_lo32(c) + 17ul*i96_mid32(c) + 289ul*i96_hi32(c);
    return checkReduce(x + 4294967279ul - ((i32)i96_hi32(c)<0 ? 4913ul : 0ul));
}

u64 checkPair(u32 a, u32 b, uint2 weights) {
    return (u64)checkReduce((u64)a*weights.x) + checkReduce((u64)b*weights.y);
}

// One thread contributes 16 reduced terms. Each of the two partial
// sums fits in a uint across a 32-lane Apple GPU SIMD group.
u32 checkSubgroup(u64 s) {
    u32 lower = simd_sum((u32)s & 65535u);
    u32 upper = simd_sum((u32)(s>>16));
    return checkReduce((u64)lower + ((u64)upper<<16));
}

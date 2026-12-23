INLINE uint64 reduce(const uint64 lo, const uint64 hi)
{
    // B = 2^32. Since B^2 = B-1 and B^3 = -1 in the field,
    // bias the high term by B-1 so it lies in [0,p) for every hi.
    const uint h = (uint)hi;
    const ulong biased = upsample(h, ~(uint)(hi >> 32)) - h;
    const ulong r = lo + biased;
    // On wrap the bias already subtracts p. Otherwise remove it,
    // accounting for the one possible borrow without a second subtraction.
    const ulong debit = r < MOD_MP64 ? 0x1fffffffeul : MOD_MP64;
    return r - (r < biased ? 0ul : debit);
}

INLINE uint64 mod_add(const uint64 lhs, const uint64 rhs)
{
    const ulong s = lhs + rhs;
    // For rhs < p the upper-limb increment including carry is < B.
    // Consequently a wrap always decreases the upper limb.
    const uint wrapped = (uint)(s >> 32) < (uint)(lhs >> 32);
    return s + ((wrapped | (s >= MOD_P)) ? MOD_MP64 : 0u);
}

INLINE uint64 mod_sub(const uint64 lhs, const uint64 rhs)
{
    return lhs - rhs - (lhs < rhs ? MOD_MP64 : 0u);
}

INLINE uint64 mod_mul(const uint64 lhs, const uint64 rhs)
{
    // Use single-limb products throughout, including mul_hi. The cross
    // products plus one incoming limb each fit in 64 bits.
    const uint a = (uint)lhs, b = (uint)(lhs >> 32);
    const uint c = (uint)rhs, d = (uint)(rhs >> 32);
    const ulong ad = upsample(mul_hi(a, d), a * d) + mul_hi(a, c);
    const ulong bc = upsample(mul_hi(b, c), b * c) + (uint)ad;
    const ulong hi = upsample(mul_hi(b, d), b * d) + (ad >> 32) + (bc >> 32);
    return reduce(upsample((uint)bc, a * c), hi);
}

INLINE uint64 mod_sqr(const uint64 lhs)
{
    return mod_mul(lhs, lhs);
}

INLINE uint64 mod_muli(const uint64 lhs)
{
    return reduce(lhs << 48, lhs >> 16);
}

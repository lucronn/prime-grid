// PRPLL Metal or CUDA, FFT3161 with a ten-million-word transform. The signed
// high limb and the unsigned low limb give x = high*2^32 + low.
#if FFT_TYPE == FFT3161
#if NWORDS != (10u << 20) || NW != 8 || CARRY_LEN != 8 || G_W % 32
#error The weighted checksum requires the 10M eight-pair layout and full 32-lane groups.
#endif

// All lanes participate. Only lane zero consumes the reduced value.
u32 guardSum(u32 value) {
#if CUDA_BACKEND
  // Shuffle reduction also works on pre-Ampere devices such as the T4.
  #pragma unroll
  for (int offset = 16; offset; offset >>= 1)
    value += __shfl_down_sync(0xffffffffu, value, offset);
  return value;
#elif METAL_BACKEND
  return simd_sum(value);
#else
#error The weighted checksum requires a CUDA or Metal backend.
#endif
}

#include "checksum.cl"

u32 guardSigned(i64 x) {
  u32 lo = (u32)x;
  i32 hi = (i32)(x >> 32);
  // 2^32 = 64 mod 8191. Bias avoids a negative result for |x| <= 2^60.
  return (lo & 8191u) + (lo >> 13) + (u32)(257*8191 + 64*((hi & 8191) + (hi >> 13)));
}

u32 guardTerm(u32 value, u32 frac) {
  // frac is the fractional word boundary, truncated and biased down
  // by a few ulps. Recover F_j = (-p*j) mod N exactly. N = -1 mod 13.
  u32 gap = mul_hi(~frac, (u32)NWORDS);
  u32 shift = 13u - gap % 13u;
  return ((value << shift) & 8191u) + (value >> (13u-shift));
}

u32 guardPair(u32 even, u32 odd, u32 oddFrac) {
  return guardTerm(even, oddFrac - FRAC_BPW_HI) + guardTerm(odd, oddFrac);
}

u32 guardDigits(Word2 d, u32 oddFrac) {
  return guardPair(guardSigned(d.x), guardSigned(d.y), oddFrac);
}

void guardStore(P(u32) slots, u32 index, u32 sum, u64 wideSum, u32 lane, u32 nearLimit) {
  // Each SIMD group writes a residue and a count. The host rejects
  // missing groups even for an input whose correct residue is zero.
  u32 groupSum = guardSum(sum % 8191u);
  u32 wide = checkSubgroup(wideSum);
  // The low half counts groups. The high half counts groups whose
  // reconstruction came close to a wrapping boundary. Each is <= 20480.
#if CUDA_BACKEND
  u32 anyNearLimit = (u32)(__any_sync(0xffffffffu, nearLimit != 0) != 0);
#else
  u32 anyNearLimit = simd_max(nearLimit);
#endif
  u32 counts = 1u + (anyNearLimit << 16);
  if ((lane & 31u) == 0) {
    atomic_add(slots + 4*index, groupSum % 8191u);
    atomic_add(slots + 4*index + 1, counts);
    // The two 16-bit subtotals each fit 20480 * 65535 in a uint.
    atomic_add(slots + 4*index + 2, wide & 65535u);
    atomic_add(slots + 4*index + 3, wide >> 16);
  }
}
#endif

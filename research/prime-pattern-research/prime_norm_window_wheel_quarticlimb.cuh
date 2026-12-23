#pragma once

// Keep the two 32-bit inputs visible to PTX even after inlining.
// The portable path uses the identical unsigned product and sum.
BOTH U limb_mad(unsigned a, unsigned b, U c = 0) {
#ifdef __CUDA_ARCH__
    U result;
    asm("mad.wide.u32 %0, %1, %2, %3;" : "=l"(result) : "r"(a), "r"(b), "l"(c));
    return result;
#else
    return U(a)*b+c;
#endif
}

// Included inside qgpu. Write B = 2^32 and P = K*B-1. One radix-B
// Montgomery step replaces T by hi(T) + K*lo(T), where hi(T) = T/B
// rounded down. Two steps preserve the existing radix-B^2 scaling.
template<auto P> BOTH U limb_mul(U a, U b) {
    static_assert(sizeof(unsigned) == 4 && sizeof(U) == 8);
    static_assert(unsigned(P) == ~0u && P != ~U(0));
    constexpr unsigned K = unsigned((P+1) >> 32);
    const unsigned a0 = unsigned(a), a1 = unsigned(a >> 32);
    const unsigned b0 = unsigned(b), b1 = unsigned(b >> 32);

    // The first-step sum S = hi(x) + K*lo(x) + a1*b0 + a0*b1 can
    // exceed a word. Peel off the high parts of y and z as we go.
    // Then S = (hi(y) + hi(z))*B + t and t <= (B-1)^2 + 2B-3.
    const U x = limb_mad(a0,b0);
    const U y = limb_mad(a1,b0);
    const U z = limb_mad(a0,b1,unsigned(y));
    const U t = limb_mad(K,unsigned(x),x >> 32) + unsigned(z);

    // Both summands fit individually since a1,b1 <= K-1 <= B-2.
    // Their sum is (a*b + (lo(x) + B*lo(t))*P)/B^2 < 2P, so
    // the same carry-aware single correction works even if l >= P.
    const U h = limb_mad(a1,b1,y >> 32) + (z >> 32);
    const U l = limb_mad(K,unsigned(t),t >> 32);
    return add<P>(h,l);
}

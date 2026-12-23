#pragma once

#include "mersenne_lane_field.cuh"

#if defined(__CUDACC__) || defined(__CUDA__)
#define ROW_INLINE __host__ __device__ __forceinline__
#else
#define ROW_INLINE inline
#endif

namespace stage {

// Five products stay below 10 P^2 in each component. Two folds suffice.
struct Dot {
    unsigned long long a = 5ull*P*P, b = 0;

    ROW_INLINE void term(Pair x, Pair y, unsigned scale = 1) {
        a += (1ull*x.a*y.a-1ull*x.b*y.b)*scale;
        b += (1ull*x.a*y.b+1ull*x.b*y.a)*scale;
    }
    ROW_INLINE Pair result() const {
        return {reduceProduct(a), reduceProduct(b)};
    }
};

ROW_INLINE Pair cyclicSquare(const Pair* x, unsigned r) {
    const unsigned d = 3*r % 5;
    Dot acc;
    acc.term(x[d],x[d]);
    acc.term(x[(d+1)%5],x[(d+4)%5],2);
    acc.term(x[(d+2)%5],x[(d+3)%5],2);
    return acc.result();
}

ROW_INLINE Pair cyclicProduct(const Pair* x, const Pair* y, unsigned r) {
    Dot acc;
    #pragma unroll
    for (unsigned j = 0; j < 5; ++j)
        acc.term(x[j],y[(r+5-j)%5]);
    return acc.result();
}

struct Rows {
    Pair even[5], odd[5];

    template<bool Packed>
    ROW_INLINE void read(Plane<Packed> plane, unsigned k, unsigned partner) {
        #pragma unroll
        for (unsigned r = 0; r < 5; ++r) {
            const Pair x = plane.read(r*L+k);
            const Pair reflected = conj(plane.read(r*L+partner));
            even[r] = half(add(x,reflected));
            odd[r] = rotI(half(sub(reflected,x)));
        }
    }
};

// One owner handles both members of a conjugate pair across all five rows.
// Each odd-odd term advances one pair in the binary and the odd dimension.
template<bool Product, bool Packed>
ROW_INLINE void combineRows(Plane<Packed> left, Plane<Packed> right,
                            const Pair* powers, unsigned k) {
    if (k > L/2) return;
    const unsigned partner = (L-k) % L;
    Rows x, y;
    x.read(left,k,partner);
    if constexpr (Product) y.read(right,k,partner);
    const Pair power = powers[k];
    #pragma unroll
    for (unsigned r = 0; r < 5; ++r) {
        Pair aa, bb, cross;
        if constexpr (Product) {
            aa = cyclicProduct(x.even,y.even,r);
            bb = cyclicProduct(x.odd,y.odd,(r+4)%5);
            cross = add(cyclicProduct(x.even,y.odd,r),cyclicProduct(x.odd,y.even,r));
        } else {
            aa = cyclicSquare(x.even,r);
            bb = cyclicSquare(x.odd,(r+4)%5);
            const Pair ab = cyclicProduct(x.even,x.odd,r);
            cross = add(ab,ab);
        }
        const Pair real = add(aa,mul(power,bb));
        const Pair imag = rotI(cross);
        left.write(r*L+k,add(real,imag));
        if (partner != k) left.write(r*L+partner,conj(sub(real,imag)));
    }
}

}  // namespace stage
#undef ROW_INLINE

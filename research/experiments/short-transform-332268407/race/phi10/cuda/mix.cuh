// Work modulo Phi_10(W), W=R^m, m=2^20. For each nontrivial fifth root
// z^s, map R to z^s Z where Z^m=-1. Then W maps to -z^s since m=1 mod 5.
// The s-th component at r is the fifth-root DFT of a rotated signed row.
struct Coefficients {
    uint2 cross, plus, minus, delta;
};

Coefficients constants(U q, U z) {
    const W a = W(z)*z%q, b = a*z%q, c = b*z%q;
    if (c*z%q != 1 || z == 1) throw std::runtime_error("fifth root order");
    const W d = (z+q-c)%q;
    const W e = (a+q-b)%q;
    return {Shoup::encode(2*e%q,q), Shoup::encode(2*(d+q-e)%q,q),
            Shoup::encode(2*(d+e)%q,q), Shoup::encode((z+c+2*W(q)-a-b)%q,q)};
}

struct Mix : Shoup {
    Coefficients weights;

    __device__ explicit Mix(U p, Coefficients w) : Shoup(p), weights(w) {}
    // Both input and output are in [0,2q).
    __device__ __forceinline__ U add(U a, U b) const { return reduce(a+b); }
    __device__ __forceinline__ U sub(U a, U b) const { return reduce(a+2*q-b); }
    __device__ __forceinline__ U four(U x) const {
        U twice = add(x,x);
        return add(twice,twice);
    }

    template<int Shift>
    static __device__ __forceinline__ void turn(U* a, bool active) {
        U tmp[5];
        #pragma unroll
        for (int k=0; k<5; ++k) tmp[k] = active ? a[(k+5-Shift)%5] : a[k];
        #pragma unroll
        for (int k=0; k<5; ++k) a[k] = tmp[k];
    }

    static __device__ __forceinline__ void rotate(U* a, U offset) {
        turn<1>(a,offset&1);
        turn<2>(a,offset&2);
        turn<4>(a,offset&4);
    }

    // The four nonconstant Fourier components, scaled by 4. Inverse
    // evaluation uses the same multipliers with reversed output order.
    template<bool Inverse>
    __device__ __forceinline__ void apply(U* x, U rotation) const {
        U a[5];
        if constexpr (Inverse) {
            a[0]=0;
            #pragma unroll
            for (int j=0;j<4;++j) a[j+1]=x[4*j];
        } else {
            #pragma unroll
            for (int j=0;j<4;++j) a[j]=(j&1) ? sub(0,x[4*j]) : x[4*j];
            a[4]=0;
            rotate(a,rotation);
        }

        U p=add(a[1],a[4]), t=add(a[2],a[3]);
        U u=sub(a[1],a[4]), v=sub(a[2],a[3]);
        U h=times(add(u,v),weights.cross);
        U left=add(h,times(u,weights.plus));
        U right=sub(h,times(v,weights.minus));
        U mid=sub(four(a[0]),add(p,t));
        U delta=times(sub(p,t),weights.delta);
        U d1=add(mid,delta), d2=sub(mid,delta);
        if constexpr (Inverse) {
            U out[5]={four(add(p,t)),sub(d1,left),sub(d2,right),add(d2,right),add(d1,left)};
            rotate(out,5-rotation);
            // Set the fifth representative to zero by subtracting the constant row.
            #pragma unroll
            for (int j=0;j<4;++j)
                x[4*j]=canonical((j&1) ? sub(out[4],out[j]) : sub(out[j],out[4]));
        } else {
            x[0]=add(d1,left);
            x[4]=add(d2,right);
            x[8]=sub(d2,right);
            x[12]=sub(d1,left);
        }
    }
};

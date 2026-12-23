// For a nonzero root z mod q, store k=floor(z*2^32/q) only. Since q is
// odd and smaller than 2^32, z-1 < k*q/2^32 < z. This recovers the full
// root exactly, including on the inverse path with a complementary index.
struct Compressed : Shoup {
    using Root = U;
    explicit __device__ Compressed(U p) : Shoup(p) {}

    static U encode(U z, U p) {
        U k = Shoup::encode(z,p).y;
        if (z == 0 || z >= p || U((W(k)*p)>>32)+1 != z)
            throw std::runtime_error("root reconstruction mismatch");
        return k;
    }

    __device__ __forceinline__ uint2 recover(U k) const {
        return make_uint2(__umulhi(k,q)+1,k);
    }

    template<bool Inverse>
    __device__ __forceinline__ void apply(U& a, U& b, U k) const {
        Shoup::apply<Inverse>(a,b,recover(k));
    }

    __device__ __forceinline__ void square(U& a, U& b, U k, bool negative) const {
        Shoup::square(a,b,recover(k),negative);
    }
};

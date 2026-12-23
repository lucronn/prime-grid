// Included inside four_wave, before the archived Plan declaration.
struct SeedTerm {
    U prime_offset, reciprocal, low, high;

    __device__ __forceinline__ W contribution(W t, const unsigned short* digits) const {
        const U prime = prime_offset & 65535;
        const U lo = Position::reduce(U(t),prime,reciprocal);
        const U hi = Position::reduce(U(t>>32),prime,reciprocal);
        const U radix = 0u-reciprocal*prime;
        const U index = Position::reduce(lo+hi*radix,prime,reciprocal);
        const W cofactor = (W(high)<<32) | low;
        return cofactor*digits[(prime_offset>>16)+index];
    }
};

struct OddGroup {
    U low, high, a, b, c;

    __device__ __forceinline__ Digits start(W sum, Big q) const {
        const W product = (W(high)<<32) | low;
        // At most six terms, each smaller than the group product.
        if (sum >= 4*product) sum -= 4*product;
        if (sum >= 2*product) sum -= 2*product;
        if (sum >= product) sum -= product;
        const Big inverse = (Big(c)<<64) | (W(b)<<32) | a;
        // The exact quotient (R+sum*q)/product is below R = 2^87.
        // Unsigned wrap preserves the low 87 bits of the product.
        return Digits((q*sum*inverse) & ((Big(1)<<87)-1));
    }
};

template<U Entries>
struct RootPlan {
    SeedTerm terms[78];
    OddGroup groups[13];
    U moves[200];
    unsigned short digits[Entries];

    __device__ __forceinline__ Digits start(const Position& p, W t, U group) const {
        W sum = 0;
        #pragma unroll
        for (U row=0; row<6; ++row)
            if (group<12 || row<4) sum += terms[13*row+group].contribution(t,digits);
        return groups[group].start(sum,p.q);
    }

    __device__ __forceinline__ void recover(const Position& p, Digits* cache,
                                             U lane, U stride) const {
        U first = 0;
        #pragma unroll
        for (U level=0; level<3; ++level) {
            const U last = level==0 ? 50 : (level==1 ? 124 : 200);
            for (U j=first+lane; j<last; j+=stride) {
                const U op = moves[j];
                cache[op>>20] = p.multiply(cache[op&1023],cache[(op>>10)&1023]);
            }
            __syncthreads();
            first = last;
        }
    }
};

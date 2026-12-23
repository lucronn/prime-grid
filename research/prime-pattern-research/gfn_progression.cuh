#pragma once
#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#define PROG_FN __host__ __device__ __forceinline__
#else
#define PROG_FN inline
#endif

namespace progression {
using U = uint32_t;
using W = uint64_t;
using Big = unsigned __int128;
constexpr U bits = 29;
constexpr U mask = (1u << bits)-1;

struct Digits {
    U a, b, c;

    Digits() = default;
    PROG_FN explicit Digits(Big x) : a(U(x)&mask), b(U(x >> bits)&mask), c(U(x >> (2*bits))) {}

    PROG_FN Big value() const {
        return (Big(c) << (2*bits)) | (W(b) << bits) | a;
    }
};

// q = 1 + 2^24 k with 2^40 < q < 2^86. R = 2^87.
struct Position {
    Big q;
    Digits modulus, one, scale;

    // Estimate floor(2^29 x/q) to within one, then correct with integers.
    // For x < q both the product and the correction fit in 116 bits.
    PROG_FN Big shift(Big x, double factor) const {
        const double approx = double(W(x >> 32))*0x1p32+U(x);
        const U quotient = U(approx*factor);
        Big z = (x << bits)-Big(quotient)*q;
        if (z >> 127) z += q;
        return z >= q ? z-q : z;
    }

    PROG_FN explicit Position(W k) : q((Big(k) << 24)+1), modulus(q) {
        const double factor = 0x1p29/(double(k)*0x1p24+1.0);
        Big x = q < (Big(1) << 58) ? shift(Big(1) << 29,factor) : Big(1) << 58;
        x = shift(x,factor);
        one = Digits(x);
        for (int i=0; i<3; ++i) x = shift(x,factor);
        scale = Digits(x);
    }

    // The inverse multiplier is q-2 modulo 2^29. Inputs are canonical,
    // hence the unreduced result is below q+q^2/R < 1.5q.
    PROG_FN Digits multiply(Digits x, Digits y) const {
        const U limbs[3] = {x.a, x.b, x.c};
        Digits result(0);
        #pragma unroll
        for (U u : limbs) {
            const W low = result.a+W(u)*y.a;
            const U m = (U(low)*(modulus.a-2u)) & mask;
            const W middle = result.b+W(u)*y.b+W(m)*modulus.b+((low+W(m)*modulus.a) >> bits);
            const W top = result.c+W(u)*y.c+W(m)*modulus.c+(middle >> bits);
            result.a = U(middle)&mask;
            result.b = U(top)&mask;
            result.c = U(top >> bits);
        }
        const Big z = result.value();
        return Digits(z >= q ? z-q : z);
    }

    PROG_FN Digits power(Big x) const {
        Digits z = multiply(Digits(x),scale);
        #pragma unroll 1
        for (int i=0; i<23; ++i) z = multiply(z,z);
        return z;
    }

    // Seed p is prime and <=2017. The mask excludes multiples of p.
    // Find t = -1/q (mod p), then divide 1+tq exactly by p, low word first.
    PROG_FN Big reciprocal(W k, U p) const {
        if (p == 2) return (q+1) >> 1;
        const U residue = U(((k%p)*(1u << 24)+1)%p);
        const U reciprocal32 = UINT32_MAX/p;
        U factor = p-residue;
        U t = 1;
        for (U e=p-2; e; e >>= 1) {
            if (e&1) t = reduce(t*factor,p,reciprocal32);
            factor = reduce(factor*factor,p,reciprocal32);
        }
        U inverse = p;  // p^2 is 1 modulo 8.
        for (int i=0; i<4; ++i) inverse *= 2-p*inverse;
        Big numerator = q*t+1;
        const U low = U(numerator)*inverse;
        numerator = (numerator-W(low)*p) >> 32;
        const U middle = U(numerator)*inverse;
        numerator = (numerator-W(middle)*p) >> 32;
        return (Big(U(numerator)*inverse) << 64) | (W(middle) << 32) | low;
    }

    PROG_FN static U reduce(U x, U p, U reciprocal32) {
        const U r = x-U((W(x)*reciprocal32) >> 32)*p;
        return r >= p ? r-p : r;
    }

    PROG_FN Digits seed(W k, U code, bool reverse) const {
        if (!reverse) return power(code);
        Big z = reciprocal(k,code & 65535);
        if (code >> 31) {
            // One designated factor of each right key carries the 16.
            z = (z+q*((0u-U(z))&15)) >> 4;
        }
        return power(z);
    }

    PROG_FN Digits assemble(U code, const Digits* cache) const {
        Digits z = multiply(cache[code&1023],cache[(code >> 10)&1023]);
        if (code >> 20) z = multiply(z,cache[code >> 20]);
        return z;
    }
};

constexpr U axes = 2400;
struct Axis {
    U seeds, ends[5], code[1024], output[axes], value[axes];
};

// Three 21-bit chunks distinguish every k through the 86-bit band.
struct Index {
    static constexpr U field = (1u << 31)-1;
    U coeff[4];

    PROG_FN static U mod(W x) {
        const U r = U(x&field)+U(x >> 31);
        return r >= field ? r-field : r;
    }

    PROG_FN Index(W k, const U* random) {
        constexpr W part = (1u << 21)-1;
        for (int i=0; i<4; ++i) {
            coeff[i] = mod(random[0]+(k&part)*random[1]+((k>>21)&part)*random[2]
                           +(k>>42)*random[3]);
            random += 4;
        }
    }

    PROG_FN U tag(Digits d) const {
        return mod(W(coeff[0])*d.a+W(coeff[1])*d.b+W(coeff[2])*d.c+coeff[3]);
    }
};
} // namespace progression
#undef PROG_FN

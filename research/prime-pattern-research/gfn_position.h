#pragma once

// Host specialization for the 73-82 bit GFN progression and both rectangular lists.
#include <cassert>
#include <cstdint>

using U = uint32_t;
using W = uint64_t;
using Big = unsigned __int128;
constexpr U bits = 29;
constexpr U mask = (1u << bits)-1;
constexpr Big radix = Big(1) << (3*bits);

struct Digits {
    U a, b, c;

    explicit Digits(Big x = 0) : a(U(x)&mask), b(U(x >> bits)&mask), c(U(x >> (2*bits))) {}

    Big value() const {
        return (Big(c) << (2*bits)) | (W(b) << bits) | a;
    }
};

struct Position {
    Big q;
    Digits modulus, one, scale;

    explicit Position(W k) : q((Big(k) << 23)+1), modulus(q), one(radix % q) {
        assert((Big(1) << 72) < q && q < (Big(1) << 82));
        // Form R squared in two shifts, never exceeding 127 bits.
        scale = Digits((((one.value() << 44) % q) << 43) % q);
    }

    // Three radix-2^29 Montgomery steps, generalized from gfn_screen.cuh.
    // Both operands can be redundant in [0,2q). The output is canonical.
    Digits multiply(Digits x, Digits y) const {
        const U limbs[3] = {x.a, x.b, x.c};
        Digits result;
        for (U u : limbs) {
            const W low = result.a+W(u)*y.a;
            const W m = (U(low)*(modulus.a-2u)) & mask;
            const W middle = result.b+W(u)*y.b+m*modulus.b+((low+m*modulus.a) >> bits);
            const W top = result.c+W(u)*y.c+m*modulus.c+(middle >> bits);
            result.a = U(middle)&mask;
            result.b = U(top)&mask;
            result.c = U(top >> bits);
        }
        const Big z = result.value();
        assert(8*z < 9*q);
        return Digits(z >= q ? z-q : z);
    }

    Digits power(Digits input, Digits factor) const {
        Digits x = multiply(input, factor);
        for (int j = 0; j < 22; ++j) x = multiply(x, x);
        return x;
    }

    Digits shifted_scale(U shift) const {
        assert(shift == 44 || shift == 48);
        const Big t = (scale.value() << 24) % q;
        return Digits((t << (shift-24)) % q);
    }
};

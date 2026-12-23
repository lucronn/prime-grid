"""Check both scaled encoders and the archived unscaled carry on one CPU."""

from math import prod
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "eff-prime-search"
RADICES = {
    48: (2_468_413_385, 2_679_704_201, 2_911_999_925),
    53: (77_137_917, 82_162_053, 90_999_999),
}


PROGRAM = r"""
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include "gfn_scaled_digit.cuh"

using U = uint32_t;
using S = int32_t;
using W = uint64_t;
using I = int64_t;
using Z = __int128;
constexpr W R = W(1) << 32;

// Compile a second copy using the device branch and an exact signed high multiply.
#define __device__
#define __forceinline__ inline
inline U __umulhi(U a, U b) { return U(W(a)*b >> 32); }
inline S __mulhi(S a, S b) { return S(I(a)*b >> 32); }
#define __CUDA_ARCH__ 750
DEVICE_FUNCTIONS
#undef __CUDA_ARCH__
OLD_WEIGHT
OLD_RESIDUE

W state = 0xd3a1d8f12ac090bdULL;
W random_word() {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

int encoded = 0, packed = 0, negative = 0, widened = 0;
int coefficients = 0, lifts = 0, rejected_scale = 0;

template<U q>
U canonical(Z x) {
    return U((x%q+q)%q);
}

template<U q, int shift, U old_scale, U new_scale, U inverse_2048, U crt_factor>
void check(U odd) {
    static_assert(gfn_scaled_digit::scale<q,old_scale>() == new_scale);
    static_assert(device_path::scale<q,old_scale>() == new_scale);
    constexpr I unit = I(1) << shift;
    constexpr I extra = (I(1) << 24)+1;
    const I half = odd/2;

    auto encode = [&](I low, S high, bool check_packing) {
        const U out = gfn_scaled_digit::encode<q,shift>(low,high);
        assert((out == device_path::encode<q,shift>(low,high)));
        const Z value = Z(high)*unit+low;
        const U exact = canonical<q>(value);
        assert(0 < out && out < 2*q && R*out%q == exact);
        assert((U(low)&1) == (U(value)&1));
        negative += value < 0;
        ++encoded;
        // The first forward butterfly can omit the archived min(a,a-2*q).
        assert((out < out-2*q ? out : out-2*q) == out);
        if (check_packing) {
            // An externally visible checkpoint must still use canonical residues.
            const I h = I(high)+(low >> shift);
            const U lo = U(low);
            const U mask = (1u << (shift-32))-1;
            const U mid = (U(low >> 32)&mask) | (U(h) << (shift-32));
            const S hi = S(h >> (64-shift));
            assert(-65536 <= hi && hi < 65536);
            assert(residue<q>(lo,mid,hi) == exact);
            ++packed;
        }
        return out;
    };

    // Exercise the encoder's wider contract even outside the lazy digit range.
    for (I low : {-(I(1)<<54)+1,-unit-extra,-unit,-unit+1,-I(R),-I(R/2),I(-1),I(0),
                  I(1),I(R/2),I(R),unit-1,unit,unit+extra,(I(1)<<54)-1}) {
        for (S high : {INT32_MIN,S(-half-1),S(-half),-1,0,1,S(half),S(half+1),INT32_MAX})
            encode(low,high,false);
    }

    // The shift-48 sum needs signed 64 bits before subtracting the radix.
    for (I high : {-2*half,-half-1,-half,-half+1,I(0),half-1,half,half+1,2*half}) {
        for (I low : {-unit,-unit/2-1,-unit/2,-unit/2+1,I(-1),I(0),I(1),unit/2-1,unit/2,unit-2}) {
            const I rounded = high+((low+unit/2) >> shift);
            const int correction = int(rounded > half)-int(rounded < -half);
            const I reduced = high-I(correction)*odd;
            assert(-half-1 <= reduced && reduced <= half+1);
            widened += high < INT32_MIN || high > INT32_MAX;
            for (I delta : {-extra,I(-1),I(0),I(1),extra}) encode(low+delta,S(reduced),true);
        }
    }

    // Compare exact eight-digit negacyclic squares, including the inverse's /2048.
    for (int trial=0; trial<1024; ++trial) {
        U raw[8], scaled[8];
        for (int i=0; i<8; ++i) {
            const I low = I(random_word()%(2*(unit+extra)+1))-(unit+extra);
            const S high = S(I(random_word()%(2*half+3))-half-1);
            scaled[i] = encode(low,high,true);
            raw[i] = canonical<q>(Z(high)*unit+low);
        }
        for (int k=0; k<8; ++k) {
            Z ordinary = 0, transformed = 0;
            for (int i=0; i<8; ++i) {
                const int j = (k-i+8)&7;
                const int sign = i <= k ? 1 : -1;
                ordinary += sign*Z(raw[i])*raw[j];
                transformed += sign*Z(scaled[i])*scaled[j];
            }
            const U x = canonical<q>(ordinary*inverse_2048);
            const U y = canonical<q>(transformed*inverse_2048);
            const U expected = canonical<q>(ordinary*crt_factor);
            assert((weight<q,old_scale>(x) == expected));
            for (U lift=0; lift<4; ++lift) {
                assert((weight<q,new_scale>(y+lift*q) == expected));
                ++lifts;
            }
            rejected_scale += weight<q,old_scale>(y) != expected;
            ++coefficients;
        }
    }
}

int main() {
    FIELD_CHECKS
    assert(widened > 0 && rejected_scale > 0 && negative > 0);
    std::printf("Encodings %d, canonical packings %d, negative digits %d, widened sums %d\n",
                encoded,packed,negative,widened);
    std::printf("Square coefficients %d, CRT lifts %d, stale scales rejected %d\n",
                coefficients,lifts,rejected_scale);
}
"""


def program():
    source = (ARCHIVE / "quartet_lazy_carry.cuh").read_text()
    weight = source[source.index("template<U q, U scale>"):source.index("struct Weights")]
    start = source.index("template<U q>\n__device__ __forceinline__ U residue")
    residue = source[start:source.index("template<U a>\n__global__ void carry", start)]
    second = (HERE / "gfn_scaled_digit.cuh").read_text().replace("#pragma once", "")
    second = second.replace("gfn_scaled_digit", "device_path")
    fields = re.findall(r"weight<(\d+),\s*(\d+)>", source)
    if len(fields) != 6:
        raise ValueError("expected six lazy fields")
    modulus = prod(int(q) for q, _ in fields)
    calls = []
    for prime, scale in fields:
        q = int(prime)
        factor = pow(modulus//q, -1, q)
        expected = (2048*factor << 32) % q
        if expected != int(scale):
            raise ValueError(f"unexpected archived CRT scale for {q}")
        scaled = (2048*factor << 96) % q
        for shift, odds in RADICES.items():
            inputs = ", ".join(f"{odd}u" for odd in odds)
            calls.append(f"for (U d : {{{inputs}}}) "
                         f"check<{q},{shift},{expected},{scaled},{pow(2048,-1,q)},{factor}>(d);")
    code = PROGRAM.replace("DEVICE_FUNCTIONS", second)
    code = code.replace("OLD_WEIGHT", weight).replace("OLD_RESIDUE", residue)
    return code.replace("FIELD_CHECKS", "\n    ".join(calls))


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        binary = Path(folder) / "scaled"
        subprocess.run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
                        "-fsanitize=undefined", "-fno-sanitize-recover=undefined", "-I", str(HERE),
                        "-x", "c++", "-", "-o", str(binary)],
                       input=program(), text=True, check=True, timeout=20)
        subprocess.run([binary], check=True, timeout=20)

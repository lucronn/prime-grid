"""Check the unreduced last inverse column against the archived GFN transform."""

from math import prod
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from gfn_compact_host import ARCHIVE
from gfn_tail_host import FIELDS


PROGRAM = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <random>

#define __device__
#define __forceinline__ inline
#include "gfn_deferred.cuh"

using U = uint32_t;
using W = uint64_t;
using std::min;
struct uint2 { U x, y; };
inline uint2 make_uint2(U x, U y) { return {x,y}; }
inline U __umulhi(U x, U y) { return W(x)*y >> 32; }
namespace lazy {
SHOUP_SOURCE
RUN_SOURCE
}
WEIGHT_SOURCE

using Column = std::array<U,16>;
using Roots = std::array<uint2,4>;
constexpr U seed = 17908;
std::mt19937 rng(seed);
std::size_t cases = 0, rejected = 0, bands[4] = {};

template<U q, U scale>
void check_field(U root1, U root2, U root3, U factor) {
    const lazy::Shoup f(q);
    const Roots w = {f.encode(1,q), f.encode(root1,q), f.encode(root2,q), f.encode(root3,q)};
    bool hit_limit = false;
    auto check = [&](const Column& input) {
        Column reference = input, actual = input;
        lazy::run<2,true,1>(reference.data(),f,w.data(),1);
        gfn_deferred::final_pairs(actual.data(),f,w.data());
        for (U j=0; j<16; ++j) {
            const U expected = f.canonical(reference[j]);
            const U x = actual[j];
            assert(expected < q && x%q == expected);
            assert(x < (j < 8 ? 4*q : 2*q));
            assert(x == reference[j] || (j < 8 && x == reference[j]+2*q));
            const U converted = weight<q,scale>(x);
            assert((converted == weight<q,scale>(expected)));
            assert(converted == W(expected)*factor%q);
            ++bands[x/q];
            hit_limit |= x == 4*q-2;
        }
        ++cases;
    };

    // Each output depends on one quartet of positions j, j+4, j+8, j+12.
    // Each quartet visits the complete 8^4 edge grid, in a different order.
    const U edge[] = {0,1,q/2,q-1,q,q+1,2*q-2,2*q-1};
    Column input;
    for (U pattern=0; pattern<4096; ++pattern) {
        for (U j=0; j<16; ++j) {
            const U choice = pattern >> (3*(j/4));
            input[j] = edge[(choice+j%4)%8];
        }
        check(input);
    }
    assert(hit_limit);

    // Hold the residues fixed and independently add q on every subset of lanes.
    Column residues;
    for (U& x : residues) x = rng()%q;
    for (U mask=0; mask<(1u<<16); ++mask) {
        for (U j=0; j<16; ++j) input[j] = residues[j]+((mask>>j)&1)*q;
        check(input);
    }
    for (U trial=0; trial<4096; ++trial) {
        for (U& x : input) x = rng()%(2*q);
        check(input);
    }

    // Reject wrong transforms by field values alone, even if their ranges pass.
    Roots swapped = w, opposite = w;
    std::swap(swapped[2],swapped[3]);
    opposite[1] = f.encode(q-root1,q);
    for (U j=0; j<16; ++j) {
        Column basis{};
        basis[j] = 1;
        Column reference = basis, forward = basis;
        lazy::run<2,true,1>(reference.data(),f,w.data(),1);
        lazy::run<2,false,1>(forward.data(),f,w.data(),1);
        auto reject = [&](const Column& wrong) {
            for (U i=0; i<16; ++i) {
                if (wrong[i]%q != f.canonical(reference[i])) {
                    ++rejected;
                    return;
                }
            }
            assert(false && "wrong inverse operator accepted");
        };
        reject(forward);
        for (const Roots& bad : {swapped,opposite}) {
            Column wrong = basis;
            gfn_deferred::final_pairs(wrong.data(),f,bad.data());
            reject(wrong);
        }
    }
}

int main() {
    FIELD_CALLS
    assert(cases == 6*(4096+65536+4096) && rejected == 6*16*3);
    std::printf("Seed %u, columns %zu, output and CRT checks %zu, rejected %zu\n",
                seed,cases,16*cases,rejected);
    std::printf("Counts by floor(output/q) %zu %zu %zu %zu\n",bands[0],bands[1],bands[2],bands[3]);
}
"""


def program():
    lazy = (ARCHIVE/"quartet_lazy.cuh").read_text()
    carry = (ARCHIVE/"quartet_lazy_carry.cuh").read_text()
    for i, name in enumerate(("primes", "roots")):
        values = lazy.split(name+"[] = {")[1].split("}")[0]
        assert list(map(int, values.split(","))) == [row[i] for row in FIELDS]
    shoup = lazy[lazy.index("struct Shoup {"):lazy.index("template<class Field>\nvoid prepare")]
    start = lazy.index("template<int Levels, bool Inverse, int Base")
    run = lazy[start:lazy.index("// Save the final doubling", start)]
    weight = carry[carry.index("template<U q, U scale>"):carry.index("struct Weights")]
    scales = re.findall(r"weight<(\d+),\s*(\d+)>", carry)
    modulus = prod(q for q, _ in FIELDS)
    calls = []
    for (q, psi), (field, scale) in zip(FIELDS, scales, strict=True):
        assert q == int(field) and q < 1 << 30 and pow(psi, 1 << 21, q) == q-1
        # prepare() uses bit-reversed powers. pack() moves only indices >= 2048.
        roots = [pow(psi, i << 19, q) for i in (2, 1, 3)]
        factor = 2048*pow(modulus//q, -1, q) % q
        assert int(scale) == (factor << 32) % q
        args = ", ".join(map(str, [*roots, factor]))
        calls.append(f"check_field<{q},{scale}>({args});")
    code = PROGRAM.replace("SHOUP_SOURCE", shoup).replace("RUN_SOURCE", run)
    return code.replace("WEIGHT_SOURCE", weight).replace("FIELD_CALLS", "\n    ".join(calls))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"deferred"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-I", str(Path(__file__).resolve().parent), "-x", "c++", "-", "-o", executable],
                       input=program(), text=True, check=True, timeout=20)
        subprocess.run([executable], check=True, timeout=30)

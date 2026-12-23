"""Replay every compact GFN root and the inverse-to-carry boundary on one CPU."""

from math import prod
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from gfn_tail_host import FIELDS


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent/"eff-prime-search"

PROGRAM = r"""
#include <cassert>
#include <cstdio>
#include <random>
#include "gfn_compact.cuh"
using compact::Field;
using compact::U;
using compact::W;
constexpr W radix = W(1) << 32;
constexpr U length = 1u << 21;
constexpr U seed = 17907;
std::mt19937 rng(seed);

// Compile the exact carry conversion with a host high multiply.
#define __device__
#define __forceinline__ inline
inline U __umulhi(U x, U y) { return W(x)*y >> 32; }
WEIGHT_SOURCE

std::size_t roots = 0, forward = 0, inverse = 0, folds = 0;
std::size_t wrapped = 0, noncanonical = 0;

void check_product(Field f, U x, U k, U w) {
    const U y = f.multiply(x,k);
    const int64_t z = y < (1u << 31) ? int64_t(y) : int64_t(y)-int64_t(radix);
    assert(-int64_t(f.q) < z && z < f.q);
    assert(U(z+f.q)%f.q == W(x)*w%f.q);
    wrapped += z < 0;
}

void check_forward(Field f, U w, U k, U a, U b) {
    const U q = f.q;
    check_product(f,b,k,w);
    U x = a, y = b;
    f.apply<false>(x,y,k);
    const U product = W(b)*w%q;
    assert(x < 4*q && x%q == (W(a)+product)%q);
    assert(y < 4*q && y%q == (W(a)+q-product)%q);
    ++forward;
}

template<U q, U scale>
void check_inverse(Field f, U w, U k, U a, U b, U factor) {
    check_product(f,b+2*q-a,k,w);
    U x = a, y = b;
    f.apply<true>(x,y,k);
    assert(x < 2*q && x%q == (a+b)%q);
    assert(y < 2*q && y%q == W(b+2*q-a)*w%q);
    for (U value : {x,y}) {
        const U input = f.canonical(value);
        assert(input == value);
        const U expected = W(value)*factor%q;
        assert((weight<q,scale>(input) == expected));
        assert((weight<q,scale>(value%q) == expected));
        assert((weight<q,scale>(input+1) != expected));
        noncanonical += input >= q;
    }
    ++inverse;
}

void check_fold(Field f, U w, U k, U a, U b) {
    const U q = f.q;
    for (bool negative : {false,true}) {
        U x[] = {a,b};
        gfn_tail::square<2>(x,q,f.root(k),k-1,negative);
        const W term = (W(b)*b%q)*(negative ? q-w : w)%q;
        assert(x[0] < 2*q && x[0]*radix%q == (W(a)*a%q+term)%q);
        assert(x[1] < 2*q && x[1]*radix%q == 2*(W(a)*b%q)%q);
        ++folds;
    }
}

template<U q, U scale>
void check_field(U psi, U factor) {
    const Field f(q);
    const U large[] = {0,1,q/2,q-1,q,q+1,2*q-1,2*q,2*q+1,(1u<<31)-1,
                       1u<<31,(1u<<31)+1,3*q-1,3*q,3*q+1,4*q-2,4*q-1};
    const U small[] = {0,1,q/2,q-1,q,q+1,2*q-2,2*q-1};
    // The packed table permutes the first length powers of psi.
    // Include psi^length = -1 as an extra boundary root.
    U w = 1;
    for (U i=0; i<=length; ++i) {
        const U k = Field::encode(w,q);
        assert(k == (W(w)*radix+q-1)/q && f.root(k) == w);
        assert(k-1 == W(w)*radix/q && f.root(k-1) != w);
        if (i < length) {
            const U a = rng()%(4*q), b = rng()%(4*q);
            const U c = rng()%(2*q), d = rng()%(2*q);
            check_forward(f,w,k,a,b);
            check_inverse<q,scale>(f,w,k,c,d,factor);
            ++roots;
        }
        if (i%32768 == 0 || i == 1) {
            for (U a : large) for (U b : large) {
                check_forward(f,w,k,a,b);
                check_fold(f,w,k,a,b);
            }
            for (U c : small) for (U d : small)
                check_inverse<q,scale>(f,w,k,c,d,factor);
        }
        if (i == length) assert(w == q-1);
        w = W(w)*psi%q;
    }
}

int main() {
    FIELD_CALLS
    assert(roots == 6*length && wrapped && noncanonical);
    std::printf("Seed %u, table roots %zu, forward %zu, inverse %zu, folds %zu\n",
                seed,roots,forward,inverse,folds);
    std::printf("Wrapped products %zu, noncanonical outputs %zu, CRT pairs %zu\n",
                wrapped,noncanonical,2*inverse);
    std::printf("Rejected floor decodes %zu, rejected CRT mutations %zu\n",
                roots+6,2*inverse);
}
"""


def program():
    lazy = (ARCHIVE/"quartet_lazy.cuh").read_text()
    carry = (ARCHIVE/"quartet_lazy_carry.cuh").read_text()
    for i, name in enumerate(("primes", "roots")):
        values = lazy.split(name+"[] = {")[1].split("}")[0]
        assert list(map(int, values.split(","))) == [row[i] for row in FIELDS]
    start = carry.index("template<U q, U scale>")
    weight = carry[start:carry.index("struct Weights", start)]
    scales = re.findall(r"weight<(\d+),\s*(\d+)>", carry)
    modulus = prod(q for q, _ in FIELDS)
    calls = []
    for (q, psi), (field, scale) in zip(FIELDS, scales, strict=True):
        assert q == int(field) and q < 1 << 30 and pow(psi, 1 << 21, q) == q-1
        factor = 2048*pow(modulus//q, -1, q) % q
        assert int(scale) == (factor << 32) % q
        calls.append(f"check_field<{q},{scale}>({psi},{factor});")
    return PROGRAM.replace("WEIGHT_SOURCE", weight).replace("FIELD_CALLS", "\n    ".join(calls))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"compact"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-I", str(HERE), "-x", "c++", "-", "-o", executable],
                       input=program(), text=True, check=True, timeout=20)
        subprocess.run([executable], check=True, timeout=30)

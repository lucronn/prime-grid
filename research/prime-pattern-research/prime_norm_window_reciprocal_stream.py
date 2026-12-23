"""Replay the fixed-shift Metal recovery and fold against exact integer arithmetic."""

from pathlib import Path
from random import Random
import re
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz_poly

from prime_norm_window_reciprocal_crt import FIELDS, PAD
from prime_norm_window_reciprocal_local import B, H, local_fold
from prime_norm_window_reciprocal_phase import value


# The shared arrays have one writer per cell and one lifetime each.
# Replay lane prefixes up to one additional barrier on every pass.
# The last pass sees complete data from preceding stages.
HEADER = r"""
#include <assert.h>
#include <setjmp.h>
#include <stdio.h>
#include <stdint.h>
#define kernel
#define constant const
#define device
#define thread
#define threadgroup
using uint = unsigned;
using ulong = unsigned long;
typedef int int2 __attribute__((ext_vector_type(2)));
typedef long long2 __attribute__((ext_vector_type(2)));
typedef long long4 __attribute__((ext_vector_type(4)));
inline long2 make2(int2 v) { return __builtin_convertvector(v, long2); }
inline long2 make2(long x) { return {x,x}; }
inline long2 make2(long x, long y) { return {x,y}; }
inline long4 make4(long2 x, long2 y) { return {x.x,x.y,y.x,y.y}; }
inline long4 make4(long2 x, long a, long b) { return {x.x,x.y,a,b}; }
inline uint mulhi(uint a, uint b) { return (ulong(a)*b) >> 32; }
template<class T> T as_type(uint x) { return __builtin_bit_cast(T,x); }
#define int2(v) __builtin_convertvector(v, int2)
#define long2(...) make2(__VA_ARGS__)
#define long4(...) make4(__VA_ARGS__)
static jmp_buf stop;
static unsigned reached, allowed;
#define threadgroup_barrier(x) do { if (++reached > allowed) longjmp(stop, 1); } while (0)

template<class Fn>
void group(unsigned size, unsigned barriers, Fn lane) {
    for (allowed = 0; allowed <= barriers; ++allowed) {
        for (unsigned j = 0; j < size; ++j) {
            reached = 0;
            unsigned index = allowed%2 ? j : size-1-j;
            if (setjmp(stop) == 0) {
                lane(index);
                assert(allowed == barriers && reached == barriers);
            } else {
                assert(allowed < barriers && reached == allowed+1);
            }
        }
    }
}
"""

DRIVER = r"""
int main() {
    constexpr uint cap = 1024;
    static_assert(4*cap-1 < scalarLiveCount);
    long taps[58], digits[2*cap], result[2*cap];
    uint p[4*cap], q[4*cap], r[4*cap];
    long4 edge[121];
    uint m, count, factor;
    while (scanf("%u%u%u", &m, &count, &factor) == 3) {
        assert(m >= 121 && m <= cap && count >= 1 && count <= 58);
        Args a{m,count,factor,0,(m+tile-1)/tile};
        for (uint i = 0; i < count; ++i) assert(scanf("%ld", taps+i) == 1);
        for (uint i = 0; i < 2*m; ++i) {
            assert(scanf("%ld", digits+i) == 1);
            result[i] = INT64_MAX;
        }
        for (uint i = 0; i < 4*m-1; ++i)
            assert(scanf("%u%u%u", p+i, q+i, r+i) == 3);
        p[4*m-1] = q[4*m-1] = r[4*m-1] = 123456;
        group(128, 4, [&](uint j) { streamSeams(p,q,r,digits,a,taps,edge,j); });
        for (uint k = a.groups; k-- > 0; )
            group(256, 3, [&](uint j) { streamTiles(p,q,r,digits,result,a,taps,edge,j,k); });
        for (uint i = 0; i < 2*m; ++i) printf("%ld%c", result[i], i+1 == 2*m ? '\n' : ' ');
    }
}
"""


def source():
    def read(name):
        return Path(__file__).with_name(f"prime_norm_window_reciprocal_{name}.metal").read_text()

    base = read("metal").split("kernel void boundaries")[0].split("using namespace metal;")[1]
    lift = read("crt").split("kernel void scalarLift")[0]
    code = base+lift+read("stream")
    code = code.replace("long2 inner(", "long2 inner = make2(")
    code = re.sub(r"\s*\[\[.*?\]\]", "", code)
    code = re.sub(r"^    threadgroup (.*;)$", r"    static \1", code, flags=re.MULTILINE)
    return HEADER+code+DRIVER


def fixtures():
    rng = Random(180031055)
    for m in (121, 252, 253, 254, 505, 506, 507, 811):
        for count in (10, 58):
            taps = [rng.randrange(B) for _ in range(count)]
            taps[-1] = rng.randrange(B//2, B) if count == 10 else rng.randrange(512, 1024)
            taps[0] = (3-4*sum(taps[1:])) % 6 + 6*rng.randrange(1, B//6-1)
            u = value(taps)
            assert u % 6 == 3 and u < 2**2078
            row = [rng.randrange(-H-1, H+1) for _ in range(2*m)]
            row[0], row[-1] = -H-1, H
            for factor in (1, 3, 6):
                if factor == 3:
                    row = [-H-1]*(2*m)
                elif factor == 6:
                    row = [1-H, H-1]*m
                raw = list(map(int, (fmpz_poly(row)**2).coeffs()))
                assert len(raw) == 4*m-1
                expected, _ = local_fold(raw+[0, 0], m, u, factor, 0, tile=253)
                length = B**m
                modulus = length**2+u*length+1
                assert (value(expected)*length-factor*value(row)**2) % modulus == 0
                yield (m, count, factor), taps, row, raw, expected
            if m in (121, 254, 507):
                # Stress the signed lift immediately below the safe outer
                # bound. Here the input is a coefficient vector, so test
                # reduction against its actual integer value.
                p, q, r = FIELDS
                edge = p*q*(r//2)-1
                raw = [rng.choice((edge, -edge, rng.randint(-edge, edge))) for _ in range(4*m-1)]
                expected, _ = local_fold(raw+[0, 0], m, u, 6, 0, tile=253)
                assert (value(expected)*length-6*value(raw)) % modulus == 0
                yield (m, count, 6), taps, row, raw, expected


def check():
    records = []
    expected = []
    for header, taps, row, raw, answer in fixtures():
        records.extend((*header, *taps, *row))
        records.extend(x*PAD*2**32 % p for x in raw for p in FIELDS)
        expected.append(answer)
    packet = " ".join(map(str, records))
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"stream"
        run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-xc++", "-", "-o", binary],
            input=source(), text=True, check=True)
        output = run([binary], text=True, input=packet, capture_output=True)
        if output.returncode:
            raise RuntimeError(output.stderr)
    for line, answer in zip(output.stdout.splitlines(), expected, strict=True):
        assert list(map(int, line.split())) == answer
    print("streamed cases, checked digits", len(expected), sum(map(len, expected)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()

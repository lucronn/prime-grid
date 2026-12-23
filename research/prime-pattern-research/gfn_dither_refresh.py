"""Generate and replay the six-field refresh of a verified signed dither image."""

from array import array
from fractions import Fraction
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither import AXES, FIELDS, HIGH, LOW, TABLE, nearest


RADIX = 1 << 32
SCALE = 1 << 52
NARROW = FIELDS[2:8]
PRODUCT = prod(NARROW)
COFACTORS = tuple(PRODUCT//q for q in NARROW)
LENGTH = 4096


def bounds():
    """All D in the doubled grid, including the signed carry tolerance."""
    base = (HIGH << 8)**4
    limit = base+(base >> 19)+46001
    assert all(q < 1 << 30 and (q-1) % (1 << 16) == 0 for q in NARROW)
    assert max(FIELDS) < 1 << 31
    mass = sum(q//2 for q in NARROW)
    error = sum(Fraction((1 << 30)-q, 1 << 31) for q in NARROW)
    assert error+Fraction(limit, PRODUCT) < Fraction(235, 1000)
    assert mass < 3*(1 << 30)
    projection_error = Fraction(mass+3, 2*SCALE)
    smallest = (LOW << 8)**4
    # The old digit is used as X, omitting the previous X/B² term.
    assert projection_error+Fraction(limit, smallest**2) < Fraction(1, 1 << 19)
    assert Fraction(1, 1 << 19)+Fraction(46001, smallest)+projection_error < Fraction(1, TABLE)


def header(d, *, shift=8):
    """Contents of gfn_refresh_plan.h for -DPACKED_D=d."""
    if type(d) is not int or shift not in (1, 4, 7, 8) or not LOW << 8 <= d << shift <= HIGH << 8:
        raise ValueError("expected D in the doubled grid")
    bounds()
    b = (d << shift)**4
    factors = [(RADIX**3)*pow(m, -1, q) % q for m, q in zip(COFACTORS, NARROW, strict=True)]
    projection = [nearest(m*SCALE, b) for m in COFACTORS]
    product = nearest(PRODUCT*SCALE, b) % (1 << 64)
    inverse = [pow(RADIX**2, -1, q) for q in FIELDS]

    def row(values, suffix="u"):
        return "{" + ",".join(f"{x}{suffix}" for x in values) + "}"

    adjustments = []
    for h in range(-2, 2):
        for incoming in range(-2, 3):
            values = [(incoming-b*h)*v % q for v, q in zip(inverse, FIELDS, strict=True)]
            adjustments.append("    "+row(values))
    table = ",\n".join(adjustments)
    return f"""#pragma once
static_assert(PACKED_D == {d}u, "refresh constants for a different D");
DITHER_REFRESH_DATA U primes[11] = {row(FIELDS)};
DITHER_REFRESH_DATA U factors[6] = {row(factors)};
DITHER_REFRESH_DATA W projection[6] = {row(projection, "ULL")};
DITHER_REFRESH_DATA W product_projection = {product}ULL;
DITHER_REFRESH_DATA U adjustment[20][11] = {{
{table}
}};
"""


HOST = r"""
#include <cassert>
#include <cstdio>
#include "gfn_dither_refresh.cuh"
using namespace dither_refresh;
constexpr U n = 4096;
U input[fields*n], output[fields*n];
uint8_t parity[n], next_bit[n];
uint16_t draws[n];
S outgoing_words[n];

int main() {
    assert(std::fread(input, sizeof(input), 1, stdin) == 1);
    assert(std::fread(parity, sizeof(parity), 1, stdin) == 1);
    assert(std::fread(draws, sizeof(draws), 1, stdin) == 1);
    U count = 0;
    for (U block = 0; block*stride < n; ++block) {
        S shared[threads];
        for (U lane = 0; lane < threads; ++lane) {
            refresh_lane<n>(input, parity, draws, output, next_bit, block, lane, shared);
            const U i = block*stride+lane-halo;
            if (lane >= halo && i < n) {
                assert(i == count);
                outgoing_words[count++] = shared[lane];
            }
        }
    }
    assert(count == n);
    assert(std::fwrite(outgoing_words, sizeof(outgoing_words), 1, stdout) == 1);
    assert(std::fwrite(output, sizeof(output), 1, stdout) == 1);
    assert(std::fwrite(next_bit, sizeof(next_bit), 1, stdout) == 1);
}
"""


def image(values):
    words = array("I")
    for q in FIELDS:
        inverse = pow(RADIX**2, -1, q)
        words.extend((x*inverse) % q for x in values)
    return words.tobytes()+bytes(x & 1 for x in values)


def controls(binary, d):
    rng = Random(20261221184)
    b = (d << 8)**4
    limit = b+(b >> 19)+46000
    # All four possible h values, including the negative wrap giving +2.
    extremes = (-limit, -b//2, 0, limit)
    slots = set()
    ties = 0
    for first in extremes:
        values = [rng.randrange(-limit, limit+1) for _ in range(LENGTH)]
        draws = [rng.randrange(TABLE) for _ in range(LENGTH)]
        values[0], values[-1] = first, -limit
        draws[0] = draws[-1] = 0
        for j in range(1, 33, 2):
            prior, current = divmod((j-1)//2, 4)
            values[j:j+2] = extremes[prior], extremes[current]
            draws[j:j+2] = 0, 0
        # Exercise both sides of exact d/B+draw/65536 integer boundaries.
        for j in range(33, LENGTH-1, 3):
            values[j] = -draws[j]*(b//TABLE)+rng.choice((-1, 0, 1))
        raw = image(values)+array("H", draws).tobytes()
        reply = run([binary], input=raw, capture_output=True, check=True, timeout=10).stdout
        h = array("i", reply[:4*LENGTH])
        expected = []
        for i, (x, draw, outgoing) in enumerate(zip(values, draws, h, strict=True)):
            exact = x+draw*(b//TABLE)
            assert -(b >> 19) < exact-outgoing*b < b+(b >> 19)
            ties += outgoing != exact//b
            incoming = h[i-1] if i else -h[-1]
            slots.add((outgoing, incoming))
            expected.append(x-b*outgoing+incoming)
        assert max(map(abs, expected)) <= limit
        assert reply[4*LENGTH:] == image(expected)
    assert len(slots) == 20 and ties
    print("D, refreshed digits, field words, slots, floor differences",
          d, 4*LENGTH, 4*LENGTH*len(FIELDS), len(slots), ties)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"refresh"
        for d in AXES:
            (Path(tmp)/"gfn_refresh_plan.h").write_text(header(d))
            run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                 "-fsanitize=undefined", "-fno-sanitize-recover=undefined",
                 "-I", str(Path(__file__).parent), "-I", tmp, f"-DPACKED_D={d}u",
                 "-x", "c++", "-", "-o", binary], input=HOST, text=True, check=True, timeout=20)
            controls(binary, d)

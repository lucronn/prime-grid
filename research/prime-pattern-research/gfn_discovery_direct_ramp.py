"""Verify a dense shifted-square trajectory with a piecewise cubic integer oracle."""

from fractions import Fraction
from math import comb
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_direct_chain import ROOT, kernel, prepare
from gfn_discovery_direct_gain import BLOCK, FIXED, GUARD, HIGH, N, R, T, TABLE, shift, square
from gfn_discovery_direct_short import word_limit
from gfn_dither_device import initializer

FOURTH = [comb(4, j)*32**(4-j)*65**j for j in range(5)]


def product(coefficients, digits):
    out = [0]*len(digits)
    for c in coefficients:
        out = [x+c*y for x, y in zip(out, digits, strict=True)]
        digits = shift(digits)
    return out


def triangle(m, d):
    return (m+1)*d*(m+d)+(m+1)*m*(m-1)//6


def controls(b):
    for n in (8, 16, 32, 64, 128):
        L = [i+1-n//2 for i in range(n)]
        x = [b//32-1]+[b//32+3]*(n-1)
        c = square(x)
        y = product([1024, 64*65, 65**2], L)
        t = product([b+64, 129], L)
        assert [512*u-v for u, v in zip(c, y, strict=True)] == [
            b*a-z for a, z in zip(t, shift(t), strict=True)]
        curved = [triangle(i, 1-n//2)-triangle(n-2-i, -n//2) for i in range(n)]
        assert square(L) == curved
        assert square(y) == product(FOURTH, curved)
    print("Small lengths 8 through 128, two exact convolutions passed")


def bounds(p):
    b, s = p.radix, p.s
    assert b == 512*s and sum(p.factors[:5]) == 9
    y = 97**2*N//2
    z = 1536*N*y**2
    assert z < 2**98 and N*(N-1)*(N-2) < 2**63
    assert 18*N//2 < s and N*y**2 < s
    first = Fraction(N*(b//32+3)**2, s*T)
    second = Fraction(N*y**2, s*T)
    assert max(first, second) < GUARD
    # Specialize the full raw signed projection bound to the largest multiplier.
    error = Fraction(9*R, 16*BLOCK**2)+Fraction(31, 2*BLOCK)+Fraction(3*T, b*(b-1))
    distances = Fraction(y+N//2+9, b), Fraction(z+27, b)
    assert TABLE*max(error, *distances) < 1
    print("Guard ratios, rounding deviations, projection error",
          float(first), float(second), *map(float, distances), float(error))


def constants(p):
    fields = kernel.CASES[HIGH][0]+FIXED
    scale = [p.scale[p.primes.index(q)] for q in fields]
    gains = [(N//8)*z*z*pow(R, -1, q) % q for z, q in zip(scale, fields, strict=True)]
    first, inverse = [], []
    a = p.radix//32+1
    for q, z, gain in zip(fields, scale, gains, strict=True):
        first.append(initializer([(a-2)*z % q, (a+2)*z % q]))
        inverse.append(initializer([2*gain*x % q for x in (a*a, 4*a, 4)]))
    return f"""
constexpr I prime[] = {initializer(fields)};
constexpr I limit[] = {initializer(map(word_limit, fields))};
constexpr I scale[] = {initializer(scale)};
constexpr I normalization[] = {initializer(gains)};
constexpr I initial[][2] = {initializer(first)};
constexpr I initial_square[][3] = {initializer(inverse)};
constexpr I fourth[] = {initializer(FOURTH)};
"""


def replay(folder):
    p, other = prepare(folder, HIGH)
    assert p.scale == other.scale and p.factors == other.factors
    controls(p.radix)
    bounds(p)
    (folder/"ramp_constants.hpp").write_text(constants(p))
    binary = folder/"ramp"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
    run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))

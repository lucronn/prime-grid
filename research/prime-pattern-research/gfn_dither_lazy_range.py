"""Certify signed carry ranges for all doubled-grid D and build corrected plans."""

from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_dither_device as device
import gfn_dither_lazy as lazy
from gfn_dither import (AXES, COFACTORS, DELTA, FIELDS, GUARD, HIGH, LOW, N, Plan,
                        Q, SCALE, SPLIT, UNIT, center, dot, proof)
from gfn_five_sources import _replace


R = 1 << 32
H = R//2
CONTROL_D = 65_681*52_505
CONTROL_WORDS = (2_119_397_799, 1_994_665_443)


def integer_image(lo, hi, q):
    """Range of (value - signed_low*q)/R using exact rational endpoints."""
    return ceil(Fraction(lo-(H-1)*q, R)), floor(Fraction(hi+H*q, R))


def inverse_bounds():
    bounds = []
    for j, (q, m) in enumerate(zip(FIELDS, COFACTORS, strict=True)):
        last = (q if j < 2 else 2*q)-1
        w = center(pow(R, 6, q)*pow((N//2)*m, -1, q), q)
        assert 0 <= last < H and q*(2-q) % R == 1
        lo, hi = integer_image(min(0, last*w), max(0, last*w), q)
        if j < 2:
            assert w > 0 and lo == -(q//2) and q//2 <= hi < q
        bounds.append((lo, hi))
    return (*bounds, (-7, 7))


BOUNDS = inverse_bounds()
MAG = tuple(max(-lo, hi) for lo, hi in BOUNDS)
MASS = sum(MAG)
RATIO = sum(Fraction(x, q) for x, q in zip(MAG[:-1], FIELDS, strict=True))
SLOPE = 45_700*UNIT
TOP = ceil(RATIO*SLOPE)+MASS
HIGH_PART = MASS*(UNIT//2+1)+TOP+7*SLOPE+UNIT
SMALL = (HIGH_PART+MASS)//UNIT+1


def certify():
    """Check inequalities independent of the individual matrix entries."""
    assert BOUNDS == tuple(lazy.weights()[0])
    assert 7864*(LOW*256)**8 < Q and 7864*(HIGH*256)**8 < Q < 15232*(LOW*256)**8
    assert 3*15232*UNIT+1 < SLOPE
    assert Fraction(SLOPE, min(FIELDS))+1 < UNIT//2048
    assert TOP+SPLIT < 7*SLOPE < 1 << 55
    assert (1 << 56)//(7864*UNIT)+1 < H
    error = Fraction(MASS+SPLIT, 7864*UNIT)+Fraction(7*SLOPE, 1 << 57)
    assert RATIO+error+1 < 8 and error < 1-GUARD
    assert Fraction(MASS, SCALE) < DELTA
    assert HIGH_PART+MASS < 1 << 63 and MASS*SPLIT < 1 << 63
    # All pairings other than the two wide inputs in the two wide rows.
    largest = max(FIELDS)//2
    assert max(MAG)+max(UNIT//2+1, max(FIELDS[2:])//2) < H
    assert max(MAG[2:])+largest < H
    assert 2*largest < H and 6*largest**2 < 1 << 63
    assert sum(MAG[j]*MAG[j+1] for j in range(0, 12, 2)) < 1 << 63
    for j, q in enumerate(FIELDS):
        numerator = MASS*(q//2)+SMALL
        assert numerator < 1 << 63
        z = (numerator+H*q)//R
        assert 2*z < 3*q
        assert j < 2 or z < H
        # Allow any signed predecessor except INT_MIN, including at the wrap.
        assert max(MAG)*(q//2)+(H-1)*(q//2+1) < H*q


def corrections(d, multiplier):
    """Return zero-based wide input and quotient rows requiring correction."""
    if type(d) is not int or not LOW <= d <= HIGH or multiplier not in (1, 3):
        raise ValueError("expected a doubled-grid D and multiplier 1 or 3")
    plan = Plan((d << 8)**4, multiplier)
    bounds = list(BOUNDS)
    inputs = []
    for j in (0, 1):
        if any(bounds[j][1]+row[j ^ 1] >= H for row in plan.matrix[:2]):
            inputs.append(j)
            bounds[j] = (-(FIELDS[j]//2), FIELDS[j]//2)
    quotients = []
    for j, (q, row) in enumerate(zip(FIELDS, plan.matrix, strict=True)):
        lo = -SMALL
        hi = SMALL
        for k, ((a, b), weight) in enumerate(zip(bounds, row, strict=True)):
            assert -H <= a+row[k ^ 1] <= b+row[k ^ 1] < H
            lo += min(a*weight, b*weight)
            hi += max(a*weight, b*weight)
        left, right = integer_image(lo, hi, q)
        if left <= -H or right >= H:
            assert j < 2 and 2*max(-left, right) < 3*q
            quotients.append(j)
    return tuple(inputs), tuple(quotients)


def sources(d):
    """Generate the same two carry payload entries throughout the closed interval."""
    if not __debug__:
        raise RuntimeError("enable the carry bounds")
    certify()
    masks = []
    blocks = []
    for multiplier in (1, 3):
        inputs, quotients = corrections(d, multiplier)
        masks.append(sum(1 << j for j in inputs))
        block = device.specialization(d, multiplier)
        original, = (line.strip() for line in block.splitlines()
                     if line.strip().startswith(("{true,", "{false,")))
        updated = device.initializer(["true" if j in quotients else "false"
                                      for j in range(len(FIELDS))])
        blocks.append(_replace(block, original, updated+","))
    guard = f'static_assert(PACKED_D == {d}u, "wrong dither carry plan");\n'
    carry = lazy.sources(min(AXES))["gfn_dither_carry.cuh"]
    if any(masks):
        carry = _replace(carry, "odd ^= U(x.t[j]);", f"""constexpr U mask = Multiplier == 1 ? {masks[0]}u : {masks[1]}u;
        if (((mask >> j)&1u) && x.t[j] > p.q[j]/2) x.t[j] -= p.q[j];
        odd ^= U(x.t[j]);""")
    return {"gfn_dither_carry.cuh": carry, "gfn_dither_plan.h": guard+"".join(blocks)}


def overflow_example():
    """Force both wide additions over the signed limit on the same row."""
    t = [lazy.raw_weight(CONTROL_WORDS[j], lazy.WEIGHTS[j], FIELDS[j]) for j in (0, 1)]
    c = dot(t, COFACTORS[:2])-Q
    assert 0 < c < GUARD*Q
    for j, q in enumerate(FIELDS):
        expected = CONTROL_WORDS[j] if j < 2 else 0
        assert c*(N//2)*pow(R, -5, q) % q == expected
    row = Plan((CONTROL_D << 8)**4, 1).matrix[0]
    assert all(t[j]+row[j ^ 1] >= H for j in (0, 1))
    assert corrections(CONTROL_D, 1)[0] == (0, 1)
    print("Uncorrected paired factors", t[0]+row[1], t[1]+row[0])
    return c


def check():
    proof()
    certify()
    print("Covered D, mass, top and small bounds", HIGH-LOW+1, MASS, TOP, SMALL)
    for d in AXES:
        assert sources(d) == lazy.sources(d)
    rng = Random(2026122206)
    counts = [[0]*3 for _ in range(3)]
    for d in rng.sample(range(LOW, HIGH+1), 1024):
        for multiplier in (1, 3):
            inputs, rows = corrections(d, multiplier)
            counts[len(inputs)][len(rows)] += 1
    print("Sample by count of input corrections and quotient rows", counts)
    c = overflow_example()
    body = _replace(lazy.host_test(), "if (i==6) c =",
                    f'if (i==8) c = Z("{c}");\n        if (i==6) c =')
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        test = directory/"range.cpp"
        test.write_text(body)
        binary = directory/"range"
        for d in (LOW, CONTROL_D, HIGH):
            for name, text in sources(d).items():
                (directory/name).write_text(text)
            print("D, input and quotient rows, multipliers 1 and 3", d,
                  corrections(d, 1), corrections(d, 3))
            run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                 "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}",
                 "-I", lazy.ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
                 test, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=35)
            run([binary], check=True, timeout=30)


if __name__ == "__main__":
    check()

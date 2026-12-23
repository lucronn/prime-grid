"""Prove weighted output bounds for the uncentered five-factor carry."""

from collections import Counter
from fractions import Fraction as Q
from random import Random

from gfn_aligned_octet_axes import POOL, grid
from gfn_discovery_direct_gain import (
    BLOCK, FIXED, GUARD, HIGH, LOW, Plan, R, T, bounds, center, nearest, square, value,
)
from gfn_discovery_scale_bridge import trials


def output_bounds(v, h):
    left, right = grid(1, 3350, 5300, 117*10**25)
    variable = {POOL[j] for axis in (left, right) for row in axis for j in row[1]}
    assert len(variable) == 115
    coarse = 6*v+4+2*h
    assert coarse > R and v+2*h < R
    assert 6*v//2+BLOCK > R//2
    assert 6*v*(BLOCK//2)+65532*(1 << 32) < 1 << 63
    print("Old unweighted bound and R, possible low-dot quotient limit",
          coarse, R, 3*v+BLOCK)
    for multiplier in (1, 3):
        cases = {}
        for q in variable:
            coeff = [multiplier*(T//p) for p in FIXED]+[multiplier*T, 1]
            weights = [abs(center(k*pow(R, -1, q), q)) for k in coeff]
            numerator = v*sum(weights[:6])+4*weights[6]+h*weights[7]
            assert 2*numerator < R*q
            cases[q] = Q(2*numerator, R*q)
        worst = max(cases, key=cases.get)
        print("Multiplier, fields, worst prime and used fraction", multiplier,
              len(cases), worst, float(cases[worst]))
    return left[454][0]*right[310][0]


def stress(plan, limit, counts):
    for sign in (1, -1):
        words = [sign*nearest(3*q, 5) for q in FIXED]
        d = sum(x*m for x, m in zip(words, plan.cofactors, strict=True))-sign*4*T
        assert max(map(abs, words)) <= limit and abs(d)*1000 < 495*T
        _, level, _ = plan.project(words, 4, d, counts)
        assert level == -4*sign
        counts["synthetic fourth lift"] += 1

    # Exercise a single changed representative at a midpoint threshold.
    for draw in range(4, 8*128, 8):
        d = nearest(plan.radix*(65536-draw), 65536*plan.a)
        words = [center(d*pow(m, -1, q), q)
                 for m, q in zip(plan.cofactors, FIXED, strict=True)]
        h = plan.project(words, draw, d, counts)[2]
        for j, q in enumerate(FIXED):
            trial = words.copy()
            trial[j] += -q if words[j] > 0 else q
            if abs(trial[j]) > limit:
                continue
            other = plan.project(trial, draw, d, counts)[2]
            for digit in (h, other):
                assert abs(plan.a*d-plan.radix*digit)+10_034_809 <= plan.radix
            counts["box changes"] += 1
            if h != other:
                if not counts["different floors"]:
                    print("First mismatch S, a, draw, index, v, alternative, floors",
                          plan.s, plan.a, draw, j, words[j], trial[j], h, other)
                assert abs(h-other) == 1
                counts["different floors"] += 1


def compare(plan, reference, coeff, draws, rng, counts):
    before = rng.getstate()
    result = plan.step(coeff, draws, rng, counts)
    after = rng.getstate()
    rng.setstate(before)
    original = reference.step(coeff, draws, rng, Counter())
    assert rng.getstate() == after
    assert value(original, plan.radix) == value(result, plan.radix)
    counts["different digits"] += sum(x != y for x, y in zip(result, original, strict=True))
    return result


def replay(s, limit, rng, arithmetic, synthetic):
    plans = {a: (Plan(s, a, raw=True), Plan(s, a)) for a in (1, 3)}
    guard = int(GUARD*s*T)
    radix = 512*s
    for raw, reference in plans.values():
        stress(raw, limit, synthetic)
        for _ in range(4):
            coeff = [guard, -guard, 0, 1, -1]+[rng.randint(-guard, guard) for _ in range(27)]
            compare(raw, reference, coeff, [4, 65532]*16, rng, arithmetic)
    for n in (8, 32):
        modulus = radix**n+1
        for digits in ([0]*(n-1)+[s], [0]*(n-1)+[-3*s],
                       [rng.randint(-radix, radix) for _ in range(n)]):
            expected = 512*value(digits, radix) % modulus
            for a in (1, 3)*4:
                draws = [8*rng.randrange(8192)+4 for _ in digits]
                digits = compare(*plans[a], square(digits), draws, rng, arithmetic)
                expected = a*expected**2 % modulus
                assert 512*value(digits, radix) % modulus == expected
                arithmetic["connected"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the range and arithmetic checks")
    v_max, h_max = bounds(raw=True)
    overlap = output_bounds(v_max, h_max)
    tests, box, restarts = Counter(), Counter(), Counter()
    generator = Random(20261221359)
    restart_generator = Random(20261221358)
    for factor in (LOW, HIGH, overlap):
        replay(factor, v_max, generator, tests, box)
        trials(factor, restart_generator, restarts, raw=True)
    assert tests["connected"] == 144 and tests["outside center"] > 0
    assert box["synthetic fourth lift"] == 12 and box["different floors"] > 0
    assert restarts["restarted squares"] == 72 and restarts["rejected"] == 168
    print("Comparison", dict(tests))
    print("Synthetic", dict(box))
    print("Raw restarts", dict(restarts))

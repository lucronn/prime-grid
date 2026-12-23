"""Exact high-word transforms and parity-preserving projection weights."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_discovery_ordinary as ordinary
import gfn_discovery_parity_chain as chain
import gfn_discovery_parity_check as check
import gfn_discovery_parity_extremes as sweep
import gfn_discovery_parity_kernel as parity
from gfn_discovery_parity_check import BLOCK, LIMIT, R, nearest
from gfn_dither import dot
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import row
from gfn_five_sources import _replace


def quotient_tests(rng):
    values = {-LIMIT, LIMIT-1, 0}
    for i in range(-2, 2):
        tie = (2*i+1) << 29
        values.update((tie-1, tie, tie+1))
    values.update(rng.randrange(-LIMIT, LIMIT) for _ in range(4096))
    for x in values:
        reference = (4*x + LIMIT) >> 32
        assert ((x >> 29)+1) >> 1 == reference == (x+(1 << 29)) >> 30
    print("Signed half-fold quotient inputs", len(values))


def limits():
    """Recheck the field bounds when the low weight can reach a full unit."""
    variables, fixed, words = check.field_bounds()
    factors = {q: check.nonsquare(q) for q in variables+fixed}
    largest = max(words[q] for q in variables)
    maxima = []
    for q in fixed:
        first = (5*largest*(q//2)+LIMIT*q)//R
        sent = max(first+words[q], q)
        maxima.append((first*(q//2)+sent+LIMIT*q)//R)
    mass = sum(maxima)
    t = prod(fixed)
    radius = sum(sorted(F(factors[q]*words[q], q) for q in variables)[-5:])
    lift = check.GUARD + radius*F(check.HIGH+1, t)
    mu_max, mu_min = F(3*t, check.LOW), 344*check.RATIO
    y = sum(F(factors[q]*v, q) for q, v in zip(fixed, maxima, strict=True))
    error = 1 + F(mass, BLOCK) + F(mass, 2*BLOCK**2)
    top = mu_max*y + error
    bound = lift + error/mu_min + top/(2*BLOCK**2)
    assert bound < 1 and int(y+lift) == 13
    assert top < LIMIT and top*(F(BLOCK**2, mu_min)+1) < 1 << 63
    assert max(maxima) + max(BLOCK, mu_max*13*BLOCK/min(fixed)+2) < LIMIT
    assert (mass+BLOCK)*BLOCK < 1 << 63
    assert top*BLOCK + mass + BLOCK + 13*(BLOCK//2) < 1 << 63
    print("Lift with odd high coefficients", float(bound), "six absolute maxima", *maxima)
    return maxima, lift


def split_weights(plan, factor, odd):
    weights = [nearest(factor*x*BLOCK**2, plan.radix) for x in plan.cofactors]
    if odd:
        high = [2*(w//(2*BLOCK))+1 for w in weights]
    else:
        high = [nearest(w, BLOCK) for w in weights]
    low = [w-BLOCK*h for w, h in zip(weights, high, strict=True)]
    assert all(abs(w) <= (BLOCK if odd else BLOCK//2) for w in low)
    return high, low


def projection_tests(plan, factor, maxima, lift, rng):
    ordinary_weights = split_weights(plan, factor, False)
    high, low = split_weights(plan, factor, True)
    assert all(x & 1 for x in high)
    reciprocal = nearest(BLOCK**2*plan.radix, factor*plan.t)
    whole = nearest(factor*plan.t, plan.radix)
    fraction = nearest((factor*plan.t-whole*plan.radix)*BLOCK, plan.radix)
    stats = Counter()
    samples = list(product(*[(-m, m) for m in maxima]))
    samples.extend(product((-1, 0, 1), repeat=6))
    samples.extend(tuple(rng.randint(-v, v) for v in maxima) for _ in range(4096))
    # Exact cancellation under the original high weights puts the old
    # quotient on a boundary. Test both signs to force a change in z.
    old_high = ordinary_weights[0]
    for i in range(1, 6):
        for sign in (-1, 1):
            v = [0]*6
            v[0], v[i] = sign*old_high[i], -sign*old_high[0]
            assert dot(v, old_high) == 0
            samples.append(v)
    for v in samples:
        assert all(abs(x) <= m for x, m in zip(v, maxima, strict=True))
        t0, l0 = (dot(v, w) for w in ordinary_weights)
        t1, l1 = dot(v, high), dot(v, low)
        assert t1*BLOCK+l1 == t0*BLOCK+l0 and (sum(v)^t1)&1 == 0
        z0 = ((t0 >> 24)*reciprocal) >> 48
        z1 = ((t1 >> 24)*reciprocal) >> 48
        stats["different quotients"] += z0 != z1
        raw = dot(v, plan.cofactors)
        for flip in (0, 1):
            level = -z0-flip
            exact = raw+level*plan.t
            if abs(exact) > lift*plan.t:
                stats["outside guard"] += 1
                continue
            bit = exact & 1
            assert -z0-((z0^bit^sum(v))&1) == level == -z1-((z1^bit^t1)&1)
            stats["guarded levels"] += 1
            damaged = t1-v[0]
            stats["even-weight faults"] += -z1-((z1^bit^damaged)&1) != level
            # Test both midpoint extremes and the closest two draws to a boundary.
            amount = t0*BLOCK+l0+level*fraction*BLOCK
            target = ((-amount) % BLOCK**2) >> 32
            near = ((target-4)//8)*8+4
            for draw in (4, 65532, near % 65536, (near+8) % 65536):
                expected = level*whole+((amount+(draw << 32)) >> 48)
                actual = level*whole+((t1+((l1+(draw << 32)) >> 24)+level*fraction) >> 24)
                assert expected == actual and abs(actual) <= 10_800_829
                stats["draws"] += 1
    assert stats["even-weight faults"] > 0 and stats["guarded levels"] >= len(samples)
    if high != old_high:
        assert stats["different quotients"]
    print("Projection", plan.d, factor, dict(stats))


def variant(base, plan, mode):
    data = base.copy()
    layout = parity.rounded.LAYOUT
    if "H" in mode:
        data[layout] = _replace(data[layout], "(x+(1<<29))>>30", "oriented::rounded_high(x,4)")
    if "L" in mode:
        data[layout] = _replace(data[layout], "((sum>>29)+1)>>1", "oriented::rounded_high(sum,4)")
    if "P" in mode:
        header = parity.kernel.PLAN
        carry = parity.kernel.CARRY
        for a in (1, 3):
            prior = split_weights(plan, a, False)
            revised = split_weights(plan, a, True)
            for old, new in zip(prior, revised, strict=True):
                if old != new:
                    data[header] = _replace(data[header], row(old, 6), row(new, 6))
        data[carry] = _replace(data[carry], "z^previous[0]^v[0]^v[1]^v[2]^v[3]^v[4]^v[5]",
                               "z^previous[0]^S(U(top))")
    return data


def compile_variant(folder, data):
    sweep.setup(folder, data)
    kernels = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        role = sweep.role(name)
        flow, memory, sequence = sweep.signatures(body, ops)
        kernels[role] = (flow, memory, Counter(sequence))
    assert len(kernels) == 7
    return kernels


def compare(folder, plan):
    base = parity.sources(plan)
    original = compile_variant(folder, base)
    print("Reference", plan.d, {k: sum(v[2].values()) for k, v in original.items()})
    passed = set()
    for mode in ("H", "L", "P", "HLP"):
        test = compile_variant(folder, variant(base, plan, mode))
        assert test.keys() == original.keys()
        costs = {}
        for role, (flow, memory, ops) in test.items():
            before = original[role]
            if (flow, memory) != before[:2]:
                print("Changed control or memory", plan.d, mode, role)
                break
            costs[role] = sum(ops.values()) - sum(before[2].values())
        else:
            print("Site differences", plan.d, mode, {k: v for k, v in costs.items() if v})
            if min(costs.values()) < 0 and max(costs.values()) <= 0:
                passed.add(mode)
    return passed


def main():
    if not __debug__:
        raise RuntimeError("enable validation")
    rng = Random(20261221974)
    quotient_tests(rng)
    maxima, lift = limits()
    plans = (parity.plan(), ordinary.plan())
    for plan in plans:
        for a in (1, 3):
            projection_tests(plan, a, maxima, lift, rng)
    with TemporaryDirectory() as tmp:
        passed = set.intersection(*(compare(Path(tmp), p) for p in plans))
    print("Smaller in both builds without a larger role", sorted(passed))
    with TemporaryDirectory() as tmp:
        chain.replay(Path(tmp), variant(parity.sources(plans[0]), plans[0], "HLP"))


if __name__ == "__main__":
    main()

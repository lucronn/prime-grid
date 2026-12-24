"""Sharp box thresholds for one retained quarter of a fixed projection field."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import floor
from random import Random
from tempfile import TemporaryDirectory

from gfn_discovery_interval_repair import GUARD, norm_one, roots
from gfn_discovery_quarter_mask import (
    PRIMES, branch_factor, evaluate, first, multiply, norm_adjoint, second,
)
from gfn_discovery_real_lift import ROUND, T, native, real_square
from gfn_dither import center, dot, shift, square, value


FIXED = PRIMES[:6]
MASK = 2**32 - 1
WINNER = 1_102_053_377
SEED = 20261223079


def independent_check(q, rho, m):
    """Direct two-pair test for a vanishing polynomial with height below m."""
    digits = range(1-m, m)
    pairs = {(a + rho*b) % q for a in digits for b in digits}
    square_root = pow(rho, 2, q)
    for a, b in product(digits, repeat=2):
        if a or b:
            pair = (a + rho*b) % q
            assert pair and (-pair*square_root) % q not in pairs


def minimum(q, rho, f, g):
    """Each possible improvement w=Fz satisfies z=Gw/q."""
    cap = max(map(abs, f)) * norm_one(g) // q
    moves = (multiply(f, z) for z in product(range(-cap, cap+1), repeat=4) if any(z))
    m, witness = min((max(map(abs, v)), v) for v in moves)
    assert m and evaluate(witness, rho, q) == 0
    independent_check(q, rho, m)
    return m, witness


class Box:
    """Four small bit tables and one correction table for the chosen field root."""

    def __init__(self, q, rho):
        self.q, self.rho = q, rho
        self.f = branch_factor(q, rho)
        norm, self.g = norm_adjoint(self.f)
        assert norm == q and evaluate(self.f, rho, q) == 0
        self.m, self.witness = minimum(q, rho, self.f, self.g)
        self.lo, self.hi = -(self.m//2), (self.m-1)//2
        assert self.hi - self.lo + 1 == self.m
        assert -self.lo*norm_one(self.g) < q
        self.corrections = [multiply(self.f, bits) for bits in product((0, 1), repeat=4)]
        self.low = [min(row) for row in zip(*self.corrections)]
        self.tables = []
        for row in zip(*self.corrections):
            assert max(row) - min(row) == norm_one(self.f)
            self.tables.append([
                sum(1 << j for j, v in enumerate(row) if self.lo <= x-v <= self.hi)
                for x in range(min(row), max(row)+1)
            ])
        inv = (2-q) & MASK
        assert (q*inv) & MASK == 1
        self.weights = tuple((x*inv) & MASK for x in self.f)

    def decode(self, target):
        """Recover the unique four small digits, or report an empty intersection."""
        a = tuple(x*target % self.q for x in self.g)
        base = tuple(center(x & MASK, 1 << 32) for x in multiply(self.weights, a))
        assert multiply(self.f, a) == tuple(x*self.q for x in base)
        bits = 0xffff
        for x, low, table in zip(base, self.low, self.tables):
            assert 0 <= x-low < len(table)
            bits &= table[x-low]
        if not bits:
            return None
        assert bits.bit_count() == 1
        delta = self.corrections[bits.bit_length()-1]
        result = tuple(x-y for x, y in zip(base, delta))
        assert all(self.lo <= x <= self.hi for x in result)
        assert evaluate(result, self.rho, self.q) == target
        return result


def box_checks(box, rng, stats):
    for digits in product((box.lo, box.hi), repeat=4):
        target = evaluate(digits, box.rho, box.q)
        assert box.decode(target) == digits
        stats["corners"] += 1
        if max(map(abs, multiply(box.g, digits))) > box.q//2:
            stats["simple misses"] += 1
    for _ in range(128):
        digits = tuple(rng.randint(box.lo, box.hi) for _ in range(4))
        target = evaluate(digits, box.rho, box.q)
        assert box.decode(target) == digits
        damaged = box.decode((target+1) % box.q)
        assert damaged != digits
        stats["accepted wrong target"] += damaged is not None
        stats["random and damaged"] += 1


def endpoints(plan, box):
    """At equality the opposite lifts share parity, ten fields and the last root."""
    intact = plan.s * (T//box.q)
    left = tuple(intact*x for x in box.witness)
    right = tuple(-x for x in left)
    assert left != right and max(map(abs, left)) == box.m * intact
    assert box.m*intact < GUARD * plan.s * T
    for q, *_ in plan.fields:
        if q != box.q:
            assert all((a-b) % (2*q) == 0 for a, b in zip(left, right))
    assert evaluate(left, box.rho, box.q) == evaluate(right, box.rho, box.q)
    modulus = plan.radix**32 + 1
    difference = value([a-b for a, b in zip(left, right)], plan.radix**8)
    assert all(factor*plan.d*difference % modulus for factor in (1, 3))


def intact_fields(plan, q, raw):
    """Model the ten intact residues and the diagonal parity, without the last q."""
    u = T//q
    parts = plan.parts
    s_fields = [field[0] for field in plan.fields[:5]]
    rows = [[center(x*pow(p, -1, t), t) for x in raw] for p, t in zip(parts, s_fields)]
    r = [dot(words, parts) for words in zip(*rows)]
    coeffs = [float(F(plan.d*p, u)) for p in parts]
    w = [0]*len(raw)
    for t, cofactor in zip(plan.fixed, plan.cofactors):
        if t == q:
            continue
        weight = cofactor//q
        assert cofactor == q*weight
        residues = [((x % t - y)*pow(plan.s, -1, t)) % t for x, y in zip(raw, r)]
        inverse = pow(weight, -1, t)
        words = [center((plan.d*x+prev)*inverse, t) for x, prev in zip(r, shift(residues))]
        rows.append(words)
        coeffs.append(float(F(-weight, u)))
        for i, word in enumerate(words):
            w[i] += word*weight
    bits = shift([(x-y) & 1 for x, y in zip(raw, r)])
    return r, w, [(x-y) & 1 for x, y in zip(bits, w)], rows, coeffs


def recover(lib, plan, box, raw, predictions, stats):
    """Recover the level using five intact T fields and one folded evaluation."""
    q, rho, m = box.q, box.rho, box.m
    u = T // q
    r, w, bits, rows, coeffs = intact_fields(plan, q, raw)
    width = len(raw)//4
    folded = [evaluate(raw[j::width], rho, q) for j in range(width)]
    rr = [evaluate(r[j::width], rho, q) for j in range(width)]
    ww = [evaluate(w[j::width], rho, q) for j in range(width)]
    projected = [(x-y)*pow(plan.s, -1, q) % q for x, y in zip(folded, rr)]
    # The shift at the first offset multiplies the preceding folded word by rho.
    previous = [rho*projected[-1]] + projected[:-1]
    observations = [((plan.d*x+y-z)*pow(u, -1, q)) % q
                    for x, y, z in zip(rr, previous, ww)]
    guesses = []
    for x, words in zip(shift(predictions), zip(*rows)):
        y = float(x)*float(F(plan.d*plan.radix, u))
        for word, coeff in zip(words, coeffs, strict=True):
            y = lib.fused(word, coeff, y)
        guesses.append(F(y))
    levels = [0]*len(raw)
    for j, obs in enumerate(observations):
        offsets = [bit+2*(floor((guess-bit-m)/2)+1-box.lo)
                   for bit, guess in zip(bits[j::width], guesses[j::width])]
        target = (obs-evaluate(offsets, rho, q))*pow(2, -1, q) % q
        digits = box.decode(target)
        assert digits is not None
        levels[j::width] = [x+2*y for x, y in zip(offsets, digits)]
        stats["decoded blocks"] += 1
    exact = [(x-y)//plan.s for x, y in zip(raw, r)]
    direct = [plan.d*x+y for x, y in zip(r, shift(exact))]
    recovered = [x+u*y for x, y in zip(w, levels)]
    assert recovered == direct
    assert all(abs(y-x) < m for x, y in zip(levels, guesses))
    for x, y, ref, guess in zip(shift(predictions), shift(raw), levels, guesses):
        propagated = (plan.radix**2*x-y)/(plan.s*u)
        assert abs(guess-ref-propagated) < F(2, 10**6)
    for factor in (1, 3):
        carries = [(factor*x+plan.radix//2)//plan.radix for x in recovered]
        output = [factor*x-plan.radix*h+prev for x, h, prev in zip(recovered, carries, shift(carries))]
        assert (value(output, plan.radix) - factor*plan.d*value(raw, plan.radix)) % (plan.radix**len(raw)+1) == 0
        stats["integer evaluations"] += 1


def fixture(lib, plan, box, rng, stats):
    endpoints(plan, box)
    limit = int(GUARD*plan.s*T)
    raw = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
    raw.extend(rng.randint(-limit, limit) for _ in range(32-len(raw)))
    digits = [rng.randrange(-plan.radix//2, plan.radix//2) for _ in range(32)]
    dense = square(digits)
    assert max(map(abs, dense)) <= limit
    predicted = real_square(lib, [x/plan.radix for x in digits], single=True)
    predictions = [F(float(y)) for y in predicted]
    error = max(abs(y-F(x, plan.radix**2)) for x, y in zip(dense, predictions))
    stats["peak short FP32"] = max(stats["peak short FP32"], float(error))
    recover(lib, plan, box, dense, predictions, stats)
    near = (box.m - F(1, 4096))*plan.s*(T//box.q)/plan.radix**2
    measured = F(855, 10**6)
    for panel in (raw, dense):
        errors = [near, -near, 0]
        if box.q == WINNER:
            errors.extend((measured, -measured))
        for error in errors:
            predictions = [F(float(F(x, plan.radix**2) + error)) for x in panel]
            recover(lib, plan, box, panel, predictions, stats)


def main(lib):
    rng = Random(SEED)
    plans = first(), second()
    stats = Counter()
    best = {}
    print("q, m, adjoint minimum, uniform sharp, d=484, d=538")
    for q in sorted(FIXED):
        tests = [Box(q, rho) for rho in roots(q)]
        assert len({box.m for box in tests}) == 1
        m = tests[0].m
        best[q] = F(5450*m, q)
        radii = [F(m*plan.s*(T//q), plan.radix**2) for plan in plans]
        print(q, m, min(5450/norm_one(box.g) for box in tests),
              float(best[q]), *map(float, radii))
        assert F(q, 5450*344) < 600
        assert ((1+ROUND)**12-1)*(q+40_000) + F(65, T//q) < F(2, 10**6)
        for box in tests:
            box_checks(box, rng, stats)
            for plan in plans:
                fixture(lib, plan, box, rng, stats)
    assert max(best, key=best.get) == WINNER
    assert best[WINNER] - F(2*5450, 10**6*WINNER) > F(8951018, 10**10)
    assert stats["simple misses"] > 0
    print("Checks", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact arithmetic checks")
    with TemporaryDirectory() as scratch:
        main(native(scratch))

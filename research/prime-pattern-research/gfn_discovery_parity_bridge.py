"""Checkpoint and redraw oracle for a variable even multiplier and parity plane."""

from collections import Counter
from fractions import Fraction
from random import Random

from gfn_aligned_octet_boundary import LIMB, SCALE
from gfn_discovery_parity_check import Plan
from gfn_discovery_parity_grid import HIGH, LOW, PRIMES, VARIABLE, axis, select
from gfn_discovery_scale_bridge import (
    COFACTORS, INPUT, MODULUS, ORDINARY, REPLAY, center, dot, inverse_shift, nearest,
    rounded, shift, value,
)


def ranges():
    # AM-GM gives a lower bound on the sum of all five variable primes.
    width = 1 << 30
    largest = max(VARIABLE)
    minimum = 945_000_000
    assert 638*minimum**5 < LOW and largest >= width
    error = Fraction(5*(width-minimum)+10*(largest-width)+10, 2*width)
    assert error+Fraction(638, LOW) < Fraction(1, 2)
    assert 5*(largest//4+1)+(1 << 28) < 1 << 31
    ordinary = sum(p//2 for p in ORDINARY)
    assert (ordinary+3)*1276 < 1 << 63
    assert (ordinary+3+638)*(max(PRIMES)//2) < 1 << 63
    assert 2*(HIGH+2**24) < MODULUS
    assert (2*638+6)*SCALE < 1 << 63
    assert (16384*5*(largest//2)+40961)*(LIMB+1) < 1 << 127
    print("Half-shift projection error bound", float(error))


class Bridge:
    def __init__(self, plan):
        self.d, self.s, self.base = plan.d, plan.s, plan.radix
        self.fields = [(q, scale) for q, _, _, scale in plan.fields]
        self.parts = [self.s//q for q, _ in self.fields[:5]]
        self.projection = [nearest(SCALE, q) for q, _ in self.fields[:5]]
        self.error = (sum(q//2 for q, _ in self.fields[:5])+1)//2
        self.low = [w % (2*self.d) for w in [*COFACTORS, MODULUS]]
        self.weights = []
        for q, scale in self.fields:
            factor = scale*pow(self.d, -1, q)
            self.weights.append([center(w*factor, q)
                                 for w in [*COFACTORS, MODULUS, -1, self.base]])

    def encode(self, e):
        return [center(e*z, q) for q, z in self.fields]

    def lift(self, words):
        terms = [center(w*pow(z*part, -1, q), q) for w, (q, z), part in
                 zip(words[:5], self.fields[:5], self.parts, strict=True)]
        q, scale = self.fields[5]
        correction = center((words[5]*pow(scale, -1, q)-dot(terms, self.parts))
                            * pow(self.s, -1, q), q)
        assert abs(correction) <= self.d+2
        return terms, correction

    def outgoing(self, terms, k, draw, stats):
        """Evaluate floor(e/C + draw/65536), including near a discontinuity."""
        assert draw % 8 == 4 and 4 <= draw <= 65532
        unit = self.d*SCALE
        estimate = k*SCALE+dot(terms, self.projection)+draw*(unit//65536)
        nearest_level = nearest(estimate, unit)
        if abs(estimate-nearest_level*unit) > self.error:
            return estimate//unit
        m = 16384*(k-self.d*nearest_level)+self.d*(draw//4)
        assert abs(m) <= 40961
        weights = [*self.parts, self.s]
        coefficients = [16384*t for t in terms]+[m]
        upper = dot(coefficients, [w//LIMB for w in weights])
        upper += dot(coefficients, [w % LIMB for w in weights])//LIMB
        stats["exact redraw"] += 1
        stats["changed redraw"] += (nearest_level-int(upper < 0) != estimate//unit)
        return nearest_level-int(upper < 0)

    def export(self, digits):
        lifted = [self.lift(self.encode(e)) for e in digits]
        carries = [k+rounded(terms) for terms, k in lifted]
        assert max(map(abs, carries)) <= self.d
        plain = [self.d*(e-self.s*c)+v for e, c, v in
                 zip(digits, carries, shift(carries), strict=True)]
        assert max(map(abs, plain)) < self.base
        return plain

    def restore(self, plain, stats):
        residues = []
        lifted = []
        misses = 0
        for x in plain:
            row = [x % p for p in REPLAY]
            terms = [center(w*a, p) for w, a, p in zip(row[:6], INPUT, ORDINARY, strict=True)]
            terms.append(-rounded(terms))
            assert dot(terms, [*COFACTORS, MODULUS]) == x
            low = dot(terms, self.low) % (2*self.d)
            v = center(low, self.d)
            assert v == center(x, self.d)
            misses += center(sum(terms), 512) != v
            residues.append(v)
            lifted.append((terms, (low-v)//self.d))
        assert bool(misses) == (self.d != 512)
        stats["old mask misses"] += misses
        output = []
        for x, (terms, quotient), v, following in zip(
                plain, lifted, residues, inverse_shift(residues), strict=True):
            e = (x-v)//self.d+self.s*following
            assert abs(e) < self.base and (quotient ^ following) & 1 == e & 1
            stats["missing quotient bit"] += quotient & 1
            image = [center(dot([*terms, v, following], row), q)
                     for row, (q, _) in zip(self.weights, self.fields, strict=True)]
            assert image == self.encode(e)
            output.append(e)
        if residues[0]:
            wrong = output.copy()
            wrong[-1] += 2*self.s*residues[0]
            assert value(wrong, self.base) != value(output, self.base)
            stats["bad wrap"] += 1
        return output

    def check(self, rng, stats):
        c = self.base
        digits = [1, -1, 0, c, -c, c-1, 1-c, self.s, -self.s]
        draws = [4, 65532, 32764]*3
        for draw in (4, 32764, 32772, 65532):
            edge = -(c*draw//65536)
            digits.extend([edge-1, edge, edge+1])
            draws.extend([draw]*3)
        for _ in range(11):
            digits.append(rng.randint(-c, c))
            draws.append(8*rng.randrange(8192)+4)
        plain = self.export(digits)
        restored = self.restore(plain, stats)
        assert value(restored, c) == value(digits, c)
        assert value(plain, c) == self.d*value(digits, c) % (c**len(digits)+1)
        edges = [-self.d//2, self.d//2, c+2**24, -c-2**24]
        imported = self.restore(edges, stats)
        assert value(edges, c) == self.d*value(imported, c) % (c**len(edges)+1)
        for source in (digits, restored):
            carries = []
            for e, draw in zip(source, draws, strict=True):
                terms, k = self.lift(self.encode(e))
                h = self.outgoing(terms, k, draw, stats)
                assert h == (65536*e+draw*c)//(65536*c) and abs(h) <= 1
                carries.append(h)
            fresh = [e-c*h+v for e, h, v in zip(source, carries, shift(carries), strict=True)]
            assert value(fresh, c) == value(source, c) and max(map(abs, fresh)) <= c
            assert all((e ^ v ^ after) & 1 == 0 for e, v, after in
                       zip(source, shift(carries), fresh, strict=True))
            stats["redraws"] += len(source)
        stats["imports"] += len(plain)+len(edges)


def run():
    ranges()
    columns = axis()
    seen = set()
    stats = Counter()
    rng = Random(20261221934)
    for row in select(columns):
        if row.d in seen:
            continue
        seen.add(row.d)
        index = (row.unique & -row.unique).bit_length()-1
        group = [VARIABLE[i] for i in columns[index][1]+row.pair]
        plan = Plan(group, list(PRIMES[:6]), row.d, stats)
        Bridge(plan).check(rng, stats)
    controls = ("bad wrap", "missing quotient bit", "old mask misses", "changed redraw")
    assert len(seen) == 61 and all(stats[name] for name in controls)
    print("Multipliers and checkpoint controls", len(seen), dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checkpoint checks")
    run()

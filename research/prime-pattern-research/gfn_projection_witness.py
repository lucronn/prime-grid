"""Exact integer controls for the two octet carries on sparse, genuine squares."""

from functools import lru_cache
from itertools import product
from math import isqrt, prod
from typing import NamedTuple

N = 1 << 21
L = 1 << 16
R = 1 << 32
B = (1 << 60)-411*R
SCALE = 1 << 54
FIELDS = tuple(1+k*N for k in (584, 581, 579, 578, 575, 554, 549, 543, 528, 521, 483))
Q = prod(FIELDS)
PARTS = tuple(Q//q for q in FIELDS)
RADICES = {4: (55826137939 << 4)**4, 1: (425666959249 << 1)**4}
P = prod(FIELDS[5:])
REFRESH_PARTS = tuple(P//q for q in FIELDS[5:])
LENGTH = 32


def nearest(x, y):
    return (2*x+y)//(2*y)


def centered(x, q):
    return (x+q//2) % q-q//2


def dot(values, columns):
    return sum(t*w for t, w in zip(values, columns, strict=True))


def redraw(c, digit, draw):
    weights = [centered(digit*pow(m, -1, q), q) for q, m in zip(FIELDS[5:], REFRESH_PARTS, strict=True)]
    weights.append(-nearest(sum(weights), 1 << 30))
    assert dot(weights, (*REFRESH_PARTS, P)) == digit
    fixed = [nearest(m << 52, c) for m in (*REFRESH_PARTS, P)]
    return (dot(weights, fixed)+(draw << 36)) >> 52


@lru_cache(maxsize=256)
def inverse_lifts(x):
    """Collapse signed representatives only after independent Montgomery recovery."""
    assert 200*abs(x) < 99*Q
    options = []
    for q, m in zip(FIELDS, PARTS, strict=True):
        scale = (N//8)*pow(R, -5, q) % q
        weight = centered(R**6*pow(m*(N//8), -1, q), q)
        residue = x*scale % q
        results = set()
        for word in (residue-q, residue, residue+q):
            if abs(word) > q:
                continue
            numerator = word*weight
            correction = centered(numerator*pow(q, -1, R), R)
            t, remainder = divmod(numerator-correction*q, R)
            assert remainder == 0 and (t*m-x) % q == 0
            results.add(t)
        options.append(sorted(results))
    vectors = []
    for t in product(*options):
        h = nearest(dot(t, PARTS), Q)
        assert abs(h) <= 7 and dot(t, PARTS)-h*Q == x
        vectors.append((*t, -h))
    return vectors


class Record(NamedTuple):
    current: int
    full: int
    short: int


@lru_cache(maxsize=256)
def records(c, a, x):
    columns = (*PARTS, Q)
    full = [nearest(a*m*SCALE, c*c) for m in columns]
    high = [nearest(z, 1 << 24) for z in full]
    compact = [nearest(B, q) for q in FIELDS]
    factor = nearest(a*Q << 76, B*c*c)
    results = []
    for t in inverse_lifts(x):
        head = dot(t[:-1], high[:-1])+high[-1]//2
        original_h = ((head >> 24)*nearest(1 << 56, high[-1])) >> 32
        total = dot(t[:-1], compact)
        compact_h = (total+(1 << 59)) >> 60
        assert original_h == compact_h == -t[-1]
        # Combine the exact integer dot and the 54-bit fractional dot before summing.
        current = dot(t, [nearest(a*m*SCALE, c) for m in columns])
        projected = (((total-B*compact_h)*factor) >> 46) << 24
        results.append(Record(current, dot(t, full), projected))
    return results


def value(digits, c):
    number = 0
    for limb in reversed(digits):
        number = number*c+limb
    return number % (c**len(digits)+1)


def require_padding(digits):
    assert len(digits) == LENGTH and not any(digits[-2:])


def transition(c, a, draws, digits, short):
    """Overcover all realizations by allowing independent choices of adjacent lifts."""
    require_padding(digits)
    nonzero = [(i, d) for i, d in enumerate(digits) if d]
    raw = [0]*LENGTH
    for (i, x), (j, y) in product(nonzero, repeat=2):
        assert i+j < LENGTH-2
        raw[i+j] += x*y
    rows = [records(c, a, x) for x in raw]
    choices = []
    for i, group in enumerate(rows):
        # A zero wrap predecessor has exactly zero slope under either rule.
        assert i or rows[-1] == [Record(0, 0, 0)]
        possible = set()
        for current, previous in product(group, rows[i-1]):
            slope = previous.short if short else previous.full
            z = (current.current+slope+draws[i]*(SCALE//L))//SCALE
            target = a*(raw[i]*c+raw[i-1])*L+(draws[i]-z*L)*c*c
            width = (2 if Q <= 11200*c*c else 4) if short else 1
            denom = L if short else 1 << 19
            assert -width*c*c*L < denom*target < (denom+width)*c*c*L
            possible.add(z)
        choices.append(possible)
    assert choices[-1] == {0}
    expected = a*value(digits, c)**2 % (c**LENGTH+1)
    outputs = set()
    for z in product(*choices):
        out = tuple(a*x-c*z[i]+z[i-1] for i, x in enumerate(raw))
        require_padding(out)
        assert value(out, c) == expected
        if not short:
            assert max(map(abs, out)) <= c+(c >> 19)+64002
        outputs.add(out)
    return choices[1], outputs


def carry_witness(c, before, after):
    delta = [y-x for x, y in zip(before, after, strict=True)]
    k = [nearest(x, c) for x in delta]
    assert set(k) <= {-1, 0, 1}
    assert delta == [c*z-(k[i-1] if i else -k[-1]) for i, z in enumerate(k)]


def panel(shift, a, offset, delta):
    c = RADICES[shift]
    if delta:
        v = int(a == 1)
        u = isqrt(v*v*c*c+(((1 << 30)+delta)*c*c//(a << 30)))-v*c+offset
        draw = 0
    else:
        u = offset*c//256
        v = 0
        draw = (-a*offset*offset) % L
    draws = [0, draw]+[0]*(LENGTH-2)
    digits = [u, v]+[0]*(LENGTH-2)
    assert all(redraw(c, x, r) == 0 for x, r in zip(digits, draws, strict=True))
    old_z, old = transition(c, a, draws, digits, False)
    short_z, short = transition(c, a, draws, digits, True)
    assert (old_z, short_z) == (({1}, {0}) if delta else ({0}, {1}))
    for before, after in product(old, short):
        carry_witness(c, before, after)
    if delta:
        assert all(d[1] > c+(c >> 19)+64002 for d in short)
        assert {redraw(c, d[1], L-1) for d in short} == {2 if delta == 16400 else 1}
    if delta == 16400:
        assert len(records(c, a, u*u)) == 1
        witness = records(c, a, u*u)[0]
        print("Extreme u, C, old/2^54 numerator, short/2^30 numerator",
              u, c, witness.full, witness.short >> 24)
        print("Extreme compact digit one", {d[1] for d in short})
    final = []
    disjoint = []
    for b in (1, 3):
        arms = []
        for start in (old, short):
            options = set()
            for previous in start:
                _, outputs = transition(c, b, draws, previous, False)
                options.update(outputs)
            arms.append(options)
        for before, after in product(*arms):
            carry_witness(c, before, after)
        end = arms[0] | arms[1]
        assert len({value(d, c) for d in end}) == 1
        assert all(-2 <= redraw(c, x, L-1) <= 1 for d in end for x in d)
        final.append(len(end))
        if arms[0].isdisjoint(arms[1]):
            disjoint.append(b)
    print("Shift, a, offset, delta, draw1, image counts old / short / exits, disjoint b",
          shift, a, offset, delta, draw, len(old), len(short), *final, disjoint)
    return disjoint


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    distinct = set()
    for s, t in ((4, 6), (1, 2)):
        for multiplier in (1, 3):
            for b in panel(s, multiplier, t, 0):
                distinct.add((s, multiplier, t, b))
    for s, multiplier, j in ((4, 1, 129), (4, 3, 8), (1, 1, 36), (1, 3, 1)):
        for b in panel(s, multiplier, j, 3080):
            distinct.add((s, multiplier, j, b))
    assert not panel(1, 3, 161, 16400)
    assert distinct == {(1, 1, 2, 1), (1, 1, 2, 3), (1, 3, 2, 1), (1, 3, 2, 3),
                        (4, 1, 129, 1), (1, 1, 36, 3)}

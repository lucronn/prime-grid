"""Finite dyadic gap lift for an integral unit fitted by a quadratic norm twist."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from random import Random

from dyadic import N_BITS
from literal_check import eliminate
from pell_sparse import minor


def gap(terms, bits):
    mass = terms << bits
    d = 1 << 192
    return (mass**4*(2+d+2**29*(2**28+1)*(1+d))).bit_length()


def thresholds():
    for terms in (8, 9):
        width = gap(terms, 128)
        motion = (terms-1)*4**(terms-2)*(width-1)
        forced = terms*4**(terms-1)*(width-1)
        loss = 2*motion+(terms-1)*(width-1)+1+128+(terms-1).bit_length()
        assert (max(forced, 2*loss+197) < N_BITS) == (terms == 8)
        print("terms, gap, movement, zero-exponent bound, growth threshold",
              terms, width, motion, forced, 2*loss+197)
    width = gap(2**24, 128)
    assert width < 1024 and N_BITS > 2*(128+24+1)+197
    print("dense gap, minimum base shift", width, 2048)


def rows_for(shifts, exponent, width):
    """Link close quartic slots and raw terms. Fix the first raw slope to zero."""
    size = len(shifts)
    rows = set()
    for order in (1, 4):
        slots = []
        for indices in combinations_with_replacement(range(size), order):
            vector = tuple(indices.count(i) for i in range(1, size))
            power = sum(shifts[i] for i in indices)
            for flag in range(2 if order == 4 else 1):
                slots.append((power+flag*exponent, vector+(flag,)))
        slots.sort()
        for (x, a), (y, b) in zip(slots, slots[1:]):
            if y-x < width:
                rows.add(tuple(v-u for u, v in zip(a, b)))
    return sorted(rows)


def lift(shifts, exponent, width, counts):
    rows = rows_for(shifts, exponent, width)
    actual = tuple(shifts[1:])+(exponent,)
    assert shifts[0] == 0
    basis, pivots = [], []
    for row in rows:
        _, cols, dep = eliminate(basis+[row])
        if not dep:
            basis.append(row)
            pivots = cols
    counts["systems"] += 1
    if not basis:
        return tuple(Q(v) for v in shifts)
    rank = len(basis)
    det = minor(basis, pivots)
    assert det
    errors = [sum(a*x for a, x in zip(row, actual)) for row in basis]
    assert max(map(abs, errors)) < width
    if len(shifts)-1 in pivots:
        assert abs(det)*exponent <= rank*4**(rank-1)*(width-1)
        counts["forced"] += 1
        return None
    slopes = list(map(Q, actual))
    for j, col in enumerate(pivots):
        other = pivots[:j]+pivots[j+1:]
        cofactors = [(-1)**(i+j)*minor(basis[:i]+basis[i+1:], other) for i in range(rank)]
        assert max(map(abs, cofactors)) <= 4**(rank-1)
        delta = Q(sum(c*e for c, e in zip(cofactors, errors)), det)
        assert abs(delta) <= rank*4**(rank-1)*(width-1)
        slopes[col] -= delta
        counts["moved"] += delta != 0
    for row in rows:
        assert sum(a*s for a, s in zip(row, slopes)) == 0
        counts["row checks"] += 1
    return (Q(0), *slopes[:-1])


def degree_check(shifts, slopes, values, width):
    by_slope = Counter()
    for a, b, v in zip(shifts, slopes, values):
        by_slope[b] += v << a
    actual = sum(by_slope.values())
    nonzero = [b for b, v in by_slope.items() if v]
    assert bool(actual) == bool(nonzero)
    if not actual:
        return
    bits = abs(actual).bit_length()
    delta = max(abs(a-b) for a, b in zip(shifts, slopes))
    mass = sum(map(abs, values))
    assert bits-1-delta-mass.bit_length() <= max(nonzero)
    assert max(nonzero) <= bits+delta+(len(shifts)-1)*(width-1)+1


def controls():
    counts = Counter()
    rng = Random(20261216)
    for size in range(2, 6):
        for exponent in (11, 43, 101, 337):
            for _ in range(12):
                shifts = (0, *sorted(rng.sample(range(1, 2*exponent), size-1)))
                slopes = lift(shifts, exponent, 7, counts)
                if slopes is None:
                    continue
                for _ in range(6):
                    values = [rng.randint(-4, 4) for _ in shifts]
                    degree_check(shifts, slopes, values, 7)
                    counts["degrees"] += 1
    # Planted U,V with c=1, d=17 and Norm(5+sqrt(17))=8.
    for m in (601, 911, 1025):
        # The small perturbations of the shifts are absorbed by integer coefficients.
        shifts = (0, m-1, 2*m-2)
        n = 2*m+1
        slopes = lift(shifts, n, gap(3, 4), counts)
        assert slopes == (0, Q(n, 2), n)
        for value in (1, 2, 3):
            # Substitute Z=value^2 to clear the half-integral slopes.
            x = (2 << shifts[1])*value**int(2*slopes[1])
            candidate = (1 << n)*value**(2*n)-1
            unit_x = (16 << shifts[2])*value**int(2*slopes[2])-1
            assert unit_x == 2*candidate+1
            assert unit_x**2-1 == candidate*((5*x)**2-17*x*x)
            assert unit_x**2-1 == 2*candidate*(2*x)**2
            counts["specializations"] += 1
    assert 55**2-1 == 3*(2**3-1)*12**2
    assert 55**2-1 != 3*(2**4-1)*12**2
    print("sparse controls", dict(counts))


if __name__ == "__main__":
    thresholds()
    controls()

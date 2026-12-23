"""Collision deformations and exact checks of the two-carry exceptions."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import gcd, isqrt
from random import Random

from character import jacobi
from cubic_short import BITS, X
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI
from root_mixed import BinomialField
from root_mixed_check import reference_mul
from root_mixed_price import M


def deform(slots, i, j, m):
    """Recover (h_j-h_i)/s at s=1 over Q, or return None when s is forced zero."""
    t = len(slots)
    # The first slot has formal weight zero. Last three columns are h_i, h_j, s.
    terms = defaultdict(list)
    for a, b in combinations_with_replacement(range(t), 2):
        row = [0]*(t+2)
        for index in (a, b):
            if index:
                row[index-1] += 1
        terms[(slots[a]+slots[b]) % m].append(row)
    for index, h in ((i, t-1), (j, t)):
        for step in (0, 1):
            row = [0]*(t+2)
            row[h], row[-1] = 1, step
            terms[(index-1+step) % m].append(row)
    pivots = {}
    actual = [x-slots[0] for x in slots[1:]]+[i-1-2*slots[0], j-1-2*slots[0], 1]
    for group in terms.values():
        for other in group[1:]:
            row = [a-b for a, b in zip(other, group[0])]
            assert sum(a*b for a, b in zip(actual, row)) % m == 0
            for col in range(t+1):
                if not row[col]:
                    continue
                if col not in pivots:
                    pivots[col] = [Q(x, row[col]) for x in row]
                    break
                row = [x-row[col]*v for x, v in zip(row, pivots[col])]
            else:
                if row[-1]:
                    assert m <= 2**t
                    return None
    solution = [Q(0)]*(t+1)+[Q(1)]
    for col in sorted(pivots, reverse=True):
        solution[col] = -sum(a*b for a, b in zip(pivots[col], solution))
    return solution[t]-solution[t-1]


def characteristic_check(slope, ratio, r, m, c, p):
    """The two binomials can have different inseparable multiplicities."""
    a, b = slope.numerator, slope.denominator
    for v in (abs(a), b):
        assert v
        while v % p == 0:
            v //= p
        assert v == 1
    wrap, rem = divmod(r*b-a, m)
    assert not rem and (pow(ratio, b, p)*pow(c, -wrap, p)+1) % p == 0


def check():
    rng = Random(20261216)
    counts = Counter()
    for m in (8, 16, 32, 64):
        for p, gap, k in ((5, 4, 1), (5, 5, 1), (13, 7, 2), (17, 9, 3), (97, 49, 1)):
            n = gap*m+1
            while jacobi(k << n, p) != -1:
                k += 1
            field = BinomialField(p, m, pow(k << n, -1, p), Counter())
            pairs = {(i, j) for i in (1, m-3, m-1) for j in (0, 2, m-4, m-2)}
            pairs.update((rng.randrange(1, m, 2), rng.randrange(0, m, 2)) for _ in range(12))
            for i, j in sorted(pairs):
                for sign in (1, -1):
                    si, sj = n*i//m, n*j//m
                    ratio = sign*pow(2, sj-si-1, p) % p
                    poly = [0]*m
                    for slot, coeff in ((i-1, 1), (i, -1), (j-1, ratio), (j, -ratio)):
                        wrap, index = divmod(slot, m)
                        poly[index] = (poly[index]+coeff*pow(field.constant, wrap, p)) % p
                    root = field.square_root(tuple(poly))
                    counts["cases"] += 1
                    successor = (j == i+1 and (ratio+1) % p == 0)
                    seam = i == m-1 and j == 0 and (ratio*(k << n)+1) % p == 0
                    predecessor = j == i-1 and (ratio+1) % p == 0
                    if predecessor:
                        counts["inverse"] += 1
                        assert root is None
                    if root is None:
                        assert not (seam or successor)
                        continue
                    counts["field roots"] += 1
                    assert reference_mul(root, root, p, field.constant) == tuple(poly)
                    slots = [t for t, value in enumerate(root) if value]
                    if seam or successor:
                        counts["seam" if seam else "successor"] += 1
                        assert len(slots) == 2 and slots[1]-slots[0] in (1, m-1)
                    if len(slots) <= 8:
                        slope = deform(slots, i, j, m)
                        if slope is None:
                            counts["forced zero"] += 1
                        else:
                            counts["lifted"] += 1
                            characteristic_check(slope, ratio, j-i, m, k << n, p)
                            counts["inseparable"] += abs(slope) != 1
                            assert (slope == 1) == (seam or successor)
                    if 2**len(slots) < m and 6*2**len(slots) < p:
                        counts["small"] += 1
                        assert successor or seam
    assert min(counts[k] for k in ("small", "inverse", "seam", "successor", "forced zero")) > 0
    print("collision and field checks", dict(counts))


def auxiliary_checks():
    counts = Counter()
    for m in (16, 32, 64):
        for e in range(3, m-3, 2):
            n = 12*m+e
            for k in range(1, 32, 3):
                c = k << n
                for i in range(1, m, 2):
                    gap = n*(i+1)//m-n*i//m
                    seam = i == m-1
                    weight = (k if seam else 1) << (gap-1)
                    aux = (2**e-k**(m-1) if seam else (k << (n-m*(gap-1)))-1)
                    assert c-weight**m == aux*2**(m*(gap-1))*(k if seam else 1)
                    odd = abs(aux)//(abs(aux) & -abs(aux))
                    assert gcd(odd, 2*k) == 1 and isqrt(odd)**2 != odd and abs(aux) < c-1
                    for pos in ((i-1)//2, (i-1+m)//2):
                        ratio = Q(weight, 2**(n*(pos+1)//m-n*pos//m))
                        if pos == m-1:
                            ratio /= k
                        assert max(ratio.numerator, ratio.denominator) <= max(k, 4)
                        counts["seam" if seam else "ordinary"] += 1
    print("coefficient and norm checks", dict(counts))


def target():
    assert M == 2**20 and divmod(N_BITS, M) == (316, 842791)
    assert 2**19 < M == 2**20
    assert 3 <= N_BITS % M <= M-4 and 28*M < N_BITS
    # Four shared ordinary integers and two additional seam integers per multiplier.
    assert (BOUND << 316)+1 < 2**(159*3)
    assert (1 << 316)+1 < 2**(159*2)
    exceptions = 4+4*SUPPLY
    risk = 1024*exceptions*Q(314, 100)*BITS*HI/X
    print("exceptional prime cap, weighted union over whole bank", exceptions, float(risk))


if __name__ == "__main__":
    check()
    auxiliary_checks()
    target()

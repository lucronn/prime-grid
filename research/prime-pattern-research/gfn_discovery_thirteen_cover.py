"""Residue cover of the exponent strip and shared key assembly without inversion."""

from bisect import bisect_left
from itertools import product
from math import prod

import numpy as np
from flint import arb, ctx, fmpz

from gfn_discovery_thirteen_grid import (
    L, LOWER, ODD, P3, P5, P7, UPPER, populations, report,
)
from gfn_discovery_smooth_twist import HEIGHT, LOW


D = 3205
N = (5080, 7442, 8998)
BOX = (22, 15, 10)


def dot(x):
    return sum(a*b for a, b in zip(N, x, strict=True))


def representatives():
    best = {}
    for x in product(*(range(n) for n in BOX)):
        a, b, c = x
        value = P3[a]*P5[b]*P7[c]
        residue = dot(x) % D
        if residue not in best or best[residue][0] > value:
            best[residue] = value, x
    assert len(best) == D
    with ctx.workprec(128):
        log2 = arb(2).log()
        for p, w in zip(ODD, N):
            exact = arb(p).log()/log2
            assert exact < arb(w)/D < exact*20001/20000
        assert arb(HEIGHT)/L < 636 and arb(HEIGHT-LOW)/L+arb(636)/20000 < 2
        lower = arb(LOW)/L-arb(105).log()/log2
        fine = []
        for r, (odd, x) in best.items():
            t = int((lower-arb(r)/D).ceil().unique_fmpz())
            shift = t-dot(x)//D
            fine.append((105*odd << shift, (shift, *(v+1 for v in x))))
    return sorted(fine)


def coarse_points():
    # For any candidate x>=0 and its representative y, c=x-y has n.c=0 mod D.
    # Each coordinate is below the strip's individual prime-power limit.
    inverse = pow(N[2], -1, D)
    for a in range(1-BOX[0], len(P3)):
        for b in range(1-BOX[1], len(P5)):
            c = (-(a*N[0]+b*N[1])*inverse+BOX[2]-1) % D-BOX[2]+1
            if c >= len(P7):
                continue
            t = dot((a, b, c))
            if t >= 636*D:
                continue
            assert t % D == 0
            yield a, b, c, t//D


def cover():
    fine = representatives()
    nums = [x for x, _ in fine]
    components = np.asarray([row for _, row in fine], dtype=np.int16).T
    denominator = (P3[21]*P5[14]*P7[9]) << 636
    coarse = []
    valid = 0
    for a, b, c, power in coarse_points():
        base = 3**(a+21)*5**(b+14)*7**(c+9)
        for j in (0, 1):
            shift = j-power
            value = base << (636+shift)
            lo, hi = (bisect_left(nums, -(-(bound*denominator)//value)) for bound in (LOWER, UPPER))
            offsets = (shift, a, b, c)
            coordinates = np.asarray(offsets, dtype=np.int16)[:, None]+components[:, lo:hi]
            count = np.count_nonzero(np.all(coordinates > 0, axis=0))
            if count:
                valid += count
                coarse.append((value, offsets))
    points = len({row[1:] for _, row in coarse})
    assert valid == 7_719_724
    print("Coarse points, shifted coarse, fine, total, cells", points, len(coarse), len(fine),
          len(coarse)+len(fine), valid)
    return coarse, fine, denominator


def assembly(coarse, fine, denominator):
    # Shift both sides of A^L = -B^(-L) by the same monomial.
    left = [e for _, e in coarse]
    right = [tuple(-v for v in e) for _, e in fine]
    all_rows = left+right
    offsets = [-min(column) for column in zip(*all_rows)]
    rows = [tuple(u+v for u, v in zip(row, offsets)) for row in all_rows]
    q = (25 << 78)+1
    assert fmpz(q).is_prime()
    atoms = {}
    for i, (p, exponents) in enumerate(zip((2, *ODD), zip(*rows))):
        value = pow(p, L, q)
        atoms[i, 1] = value
        for e in range(2, max(exponents)+1):
            atoms[i, e] = atoms[i, e-1]*value % q
    charge = 4*19+len(atoms)-4
    print("Ladder and consecutive powers", charge)
    plans = []
    for axes in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        table = {}
        counts = charge
        values = []
        for row in rows:
            factors = []
            for i, j in (axes[:2], axes[2:]):
                if row[i] and row[j]:
                    pair = (i, row[i], j, row[j])
                    if pair not in table:
                        table[pair] = atoms[i, row[i]]*atoms[j, row[j]] % q
                        counts += 1
                    factors.append(table[pair])
                elif row[i] or row[j]:
                    active = i if row[i] else j
                    factors.append(atoms[active, row[active]])
            counts += max(0, len(factors)-1)
            values.append(prod(factors) % q)
        common = prod(pow(p, e*L, q) for p, e in zip((2, *ODD), offsets)) % q
        assert all(v == common*pow(num*pow(denominator, -1, q), L, q) % q
                   for v, (num, _) in zip(values[:len(coarse)], coarse, strict=True))
        assert all(v == common*pow(num, -L, q) % q
                   for v, (num, _) in zip(values[len(coarse):], fine, strict=True))
        plans.append((counts, axes))
    print("Pair assembly prices", plans)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable geometry checks")
    coarse, fine, denominator = cover()
    # Here the common denominator sits on the coarse side. The routines
    # below use only the product of the two numerators divided by it.
    assembly(coarse, fine, denominator)
    witnesses, primitive = populations(coarse, fine, denominator)
    report(witnesses, primitive)

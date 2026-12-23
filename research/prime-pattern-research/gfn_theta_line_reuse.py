"""Reuse the short-row basis and the separate inverse permutations on a panel."""

from collections import Counter
from math import gcd

from gfn_theta_line_rays import clip_row, row_basis


def points(row):
    if row is None:
        return []
    x, y, u, v, length = row
    return [(x+i*u, y+i*v) for i in range(length)]


def counts(j, V, width, height):
    C = 1 << j
    J = C*V
    cv, vc = pow(C, -1, V), pow(V, -1, C)
    odds = [(r, pow(r, -1, V)) for r in range(1, V) if gcd(r, V) == 1]
    reverse = [s for r, s in reversed(odds)]
    bases = {}
    use = Counter()
    stats = Counter()
    witness = None
    for D in range(1, C, 2):
        E = pow(D, -1, C)
        carry = (D*E-1)//C
        a = -E*E % C
        if a not in bases:
            bases[a] = row_basis(a, C, width, height)
        basis = bases[a]
        left = Counter()
        broken = Counter()
        for (r, s), wrong_s in zip(odds, reverse):
            z = (r-D)*cv % V
            t = (s-E)*cv % V
            d, e = D+C*z, E+C*t
            b = (-E*carry+a*z-t)*vc % C
            inv = pow(d, -1, J*C)
            assert inv == e+J*b
            use[a] += 1
            got = points(clip_row(b, width, height, basis))
            direct = [(x, pow(d+J*x, -1, J*C)//J) for x in range(1, width+1)]
            assert got == [(x, y) for x, y in direct if 1 <= y <= height]
            stats["hits"] += len(got)
            for x, y in got:
                left[x] += 1
            for label, err in (("no carry", E*carry), ("no first", -a*z), ("no second", t)):
                if points(clip_row((b+vc*err) % C, width, height, basis)) != got:
                    stats[label] += 1
            wrong = (wrong_s-E)*cv % V
            wrong_b = (b+vc*(t-wrong)) % C
            for x, y in points(clip_row(wrong_b, width, height, basis)):
                broken[x] += 1
        for h in range(1, width+1):
            true = sum(left[i] for i in range(1, h+1))
            false = sum(broken[i] for i in range(1, h+1))
            stats["prefix tests"] += 1
            if (true-false) % 2:
                stats["parity changes"] += 1
                if witness is None:
                    witness = D, h, true, false
    assert len(bases) == C//8 and set(use.values()) == {4*len(odds)}
    assert sum(use.values()) == len(odds)*C//2
    assert witness and all(stats[label] for label in ("no carry", "no first", "no second"))
    print("C, V, bases, groups, witness, controls", C, V, len(bases), sum(use.values()),
          witness, stats)


if __name__ == "__main__":
    counts(8, 7, 3, 16)
    counts(9, 35, 4, 21)
    counts(10, 11, 7, 31)

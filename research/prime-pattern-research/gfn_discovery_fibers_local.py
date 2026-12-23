"""Plane-section controls and bounds on complete-period prime selection."""

from collections import Counter
from decimal import Decimal, localcontext
from itertools import product
from math import isqrt

from flint import arb, ctx, fmpz_mat, nmod_mat

from gfn_discovery_headroom42 import BASE, WINDOWS, blocks
from gfn_discovery_pencil import differential


DEGREE = 1 << 21
CUTOFF = 1 << 82
EXCLUSIONS = 2048*2049//2


def reduced(poly, level):
    """Restrict the earlier differential to pairs with zero radial top term."""
    d = max(a+b for a, b in poly)
    basis = [(i, j) for i in range(d) for j in range(d-i)]
    full = differential(poly, level)
    low = [i for i, (a, b) in enumerate(basis) if a+b < d-1]
    take = low+[i+len(basis) for i in low]
    pairs = [(basis.index((i, d-1-i)), len(basis)+basis.index((i+1, d-2-i)))
             for i in range(d-1)]
    result = [[row[i] for i in take]+[row[i]-row[j] for i, j in pairs] for row in full]
    assert len(result[0]) == d*d-1
    return result


def rank_controls():
    # The last term forces the declared degree even on a degenerate section.
    cases = [
        ({(2, 0): 1, (0, 2): 1}, (0,)),
        ({(1, 1): 1, (0, 0): 1}, (1,)),
        ({(2, 1): 1, (0, 1): -1, (1, 0): 3}, (-3, 3)),
        ({(2, 0): 1}, None),
        ({(2, 0): 0, (1, 0): 1}, None),
        ({(2, 0): 0}, None),
        ({(2, 2): 1, (1, 1): 1}, None),
    ]
    count = 0
    for poly, bad in cases:
        for t in range(-5, 6):
            matrix = reduced(poly, t)
            expected = bad is not None and t not in bad
            assert (fmpz_mat(matrix).rank() == len(matrix[0])) == expected
            for q in (97, 193, 257):
                assert (nmod_mat(matrix, q).rank() == len(matrix[0])) == expected
            count += 4
    print("Characteristic zero and finite rank comparisons", count)


def conic_controls(exponents):
    stats = Counter()
    for q in range(5, 258, 4):
        if any(q % a == 0 for a in range(2, isqrt(q)+1)):
            continue
        chars = [0 if v == 0 else 1 if pow(v, (q-1)//2, q) == 1 else -1 for v in range(q)]
        eta = chars.index(-1)
        for n in exponents:
            if (q-1) % (2*n):
                continue
            roots = {x for x in range(q) if pow(x, n, q) == q-1}
            assert len(roots) == n
            t = min(roots)
            assert all(chars[r] == (-1)**((q-1)//(2*n)) for r in roots)
            # A nonintegral geometric generic fiber can omit every root.
            scalar = eta if chars[t] == 1 else 1
            assert all(scalar*x*x % q not in roots for x in range(q))
            stats["bad generic omissions"] += n

            for a in (1, eta):
                hist = Counter()
                retained = 0
                for x, y in product(range(q), repeat=2):
                    v = (x*x+a*y*y+t) % q
                    hist[v] += 1
                    if x and y and x != y:
                        retained += v in roots
                sign = chars[-a]
                assert hist[t] == q+(q-1)*sign
                assert all(hist[v] == q-sign for v in range(q) if v != t)
                hits = sum(hist[r] for r in roots)
                assert hits == n*q+sign*(q-n)
                assert retained >= (n-1)*(q-1-6)
                stats["improves" if hits < n*q else "worsens"] += 1
                stats["pairs"] += q*q

            # Direct distribution of three squares and an independent character sum.
            singles = Counter(x*x % q for x in range(q))
            pairs = Counter((x*x+y*y) % q for x, y in product(range(q), repeat=2))
            hits = sum(m*k for u, m in pairs.items() for v, k in singles.items()
                       if pow(u+v, n, q) == q-1)
            assert hits == n*q*q+q*chars[-1]*sum(chars[r] for r in roots)
            stats["triples"] += q**3
            stats["panels"] += 1
    assert stats["improves"] == stats["worsens"] == stats["panels"] > 0
    print("Exact local controls", exponents, dict(stats))


def log_ceiling(d, adaptive):
    log2 = arb(2).log()
    start = 60*log2
    genus = (d-1)*(d-2)
    constant = d**2-1
    if adaptive:
        end = (170_000_000-22)*log2
        reciprocal = 2*((end/start).log()+1/end)/DEGREE
        exceptional = (d//2)*reciprocal
    else:
        rank = d**2-1
        assert d*(d-1)//2 < DEGREE
        height = (arb(d)*(3**d*2**159+1)).log()/log2
        exceptional = DEGREE*rank*height/(82*CUTOFF)
        constant += rank*d+d*EXCLUSIONS
    ordinary = (6*genus/arb(CUTOFF).sqrt()+4*arb(constant)/CUTOFF)/start
    return (exceptional+ordinary)*CUTOFF/(CUTOFF-DEGREE)


def pricing():
    with ctx.workprec(192), localcontext() as dc:
        dc.prec = 60
        target, grants = blocks.delivery(BASE, Decimal(1), WINDOWS)
        p = arb(str(blocks.depth.GRID.PROBABILITY*blocks.depth.depth(WINDOWS)))
        assert BASE == 1_591_069 and grants == 3_169_437
        print("Current jobs, nominal odds, score", BASE, 1/p, round(target, 15))
        for adaptive, d in ((False, 159), (False, 2048), (True, 159)):
            log_gain = log_ceiling(d, adaptive)
            gain = log_gain.exp()
            saved = BASE*(1-(1-p).log()/(1-p*gain).log())
            assert saved < (1780 if adaptive else 1)
            assert saved <= BASE*log_gain/(1-p*gain)
            print("Adaptive, degree, log gain, gain fraction, continuous jobs",
                  adaptive, d, *(v.str(15) for v in (log_gain, gain-1, saved)))
            if d == 2048:
                high = Decimal(int((gain*10**15).ceil().unique_fmpz()))/10**15
                prior, _ = blocks.delivery(BASE-1, high, WINDOWS)
                assert prior < target
                print("Optimistic relative rate, one fewer job", high, round(prior, 15))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable plane and rate checks")
    rank_controls()
    conic_controls((2, 4, 8))
    conic_controls((16, 32))
    pricing()

"""Test early Jacobi signs on disjoint groups of reduced signed norm inputs."""

from collections import Counter
from fractions import Fraction
from math import gcd, prod
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import fmpz

from gfn_family_four_dual_norm import CURVES, candidate, ladder
from gfn_family_four_sign_recount import census
from gfn_family_four_sign_support import power
from gfn_family_four_sign_transfer import groups


MISSING = 256
DRAWS = 9999
SEED = 2026122391
SCREEN = [n for n in range(2, 4096) if fmpz(n).is_prime()]


def geometries():
    """Keep split assignments identical to the earlier full grid study."""
    a, b, norm, _, index, scale = census()
    eligible = np.zeros(int(scale.max())+1, dtype=bool)
    for s in range(7, len(eligible), 8):
        eligible[s] = fmpz(s).is_prime()
    use = eligible[scale] & (2*norm[index].astype(np.uint64) < scale.astype(np.uint64)**2)
    rows = index[use]
    interior = np.zeros(len(index), dtype=bool)
    interior[6:-6] = index[12:] == index[:-12]
    assert len(rows) == 38_567 and np.all(a[rows] % 2 == 0)
    blocks = groups(norm)[rows]
    return list(zip(blocks.tolist(), scale[use].tolist(), a[rows].tolist(),
                    b[rows].tolist(), interior[use].tolist(), strict=True))


def verify(p, curve, start, s, f):
    """An abscissa of order f in one of the two Frobenius sign groups."""
    a, b = curve
    if gcd(2*b*(a*a-4*b)*int(start), int(p)) != 1:
        return False
    u, v = ladder(f, start, curve, p)
    if v:
        return False
    _, z = ladder(f//s, start, curve, p)
    return gcd(int(u*z), int(p)) == 1


def extract(p, curve, real, s, m):
    """Project a rational point onto the inert s-primary group at a prime."""
    order = int(p)+1-2*real
    valuation = 0
    while order % s == 0:
        order //= s
        valuation += 1
    if valuation < 2*m or valuation % 2:
        return None
    scalar = order*s**(valuation//2-m)
    a, b = curve
    for x in range(1, 65):
        if gmp.jacobi(x*(x*x+a*x+b), p) != 1:
            continue
        u, v = ladder(scalar, gmp.mpz(x), curve, p)
        if gmp.gcd(v, p) != 1:
            continue
        start = u*gmp.invert(v, p) % p
        if verify(p, curve, start, s, s**m):
            return start
    return None


def classify(p, reals, s, m, euler, stats):
    if euler != p-1:
        stats["Euler failures"] += 1
        return False
    f = s**m
    if f**8 > 256*p:
        for curve, real in zip(CURVES, reals, strict=True):
            start = extract(p, curve, real, s, m)
            if start is None:
                break
            if stats["certificates"] % 97 == 0:
                assert not verify(p, curve, gmp.mpz(0), s, f)
                u, v = ladder(s, start, curve, p)
                assert gmp.gcd(v, p) == 1
                reduced = u*gmp.invert(v, p) % p
                assert not verify(p, curve, reduced, s, f)
                stats["damage rejected"] += 2
        else:
            if stats["certificates"] % 97 == 0:
                assert fmpz(int(p)).is_prime()
                stats["FLINT confirms"] += 1
            stats["certificates"] += 1
            return True
    stats["fallback"] += 1
    return bool(fmpz(int(p)).is_prime())


def jacobi(a, n):
    """Independent integer reference for the GMP symbols."""
    a %= n
    result = 1
    while a:
        while not a & 1:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        if a % 4 == n % 4 == 3:
            result = -result
        a, n = n % a, a
    return result if n == 1 else 0


def features(p, reals, x, prefix, check):
    k = reals[0]-reals[1]
    h = k-reals[0]+1
    if gcd(h*x*reals[1], int(p)) != 1:
        return MISSING
    i = reals[0]*gmp.invert(h, p) % p
    j = reals[1]*gmp.invert(x, p) % p
    w = (i-1)*gmp.invert(j, p) % p
    assert i*i % p == p-1 and j*j % p == p-2 and w*w % p == i
    z = -gmp.powmod(3, 1 << prefix, p) % p
    signs = []
    root = 1
    for _ in range(8):
        signs.append(gmp.jacobi(z-root, p))
        root = root*w % p
    if check:
        n = int(p)
        base = (reals[0]-h)*x*pow(h*reals[1], -1, n) % n
        ref = -pow(3, 2**prefix, n) % n
        assert ref == z and base == w
        assert signs == [jacobi(ref-pow(base, b, n), n) for b in range(8)]
    if 0 in signs:
        return MISSING
    return sum(1 << b for b, sign in enumerate(signs) if sign < 0)


def panel(data, m, first, seen):
    # Count by block and sign word. The last column always continues.
    table = np.zeros((24, MISSING+1, 4), dtype=np.int64)
    stats = Counter()
    screen = prod(q for q in SCREEN if q % (8*m) == 1)
    start = process_time()
    early = proof = 0.0
    centers = []
    for block, s, a, b, interior in data:
        if not first <= block < first+24:
            continue
        x, y = power(s*a, s*b, m)
        for sign in (-1, 1):
            n, reals, common = candidate(s, a, b, m, sign)
            assert reals[0] == 1+2*sign*y and common % (s**m) == 0
            assert n % 3 == 2 and n not in seen
            seen.add(n)
            stats["entered"] += 1
            if s**(8*m) <= 256*n:
                stats["size exceptions"] += 1
            passed = gcd(n, screen) == 1
            if stats["entered"] % 97 == 1:
                assert passed == all(n % q for q in SCREEN)
                stats["screen checks"] += 1
            if not passed:
                continue
            p = gmp.mpz(n)
            prefix = gmp.bit_scan1(p-1)-1
            full = ((n-1)//2).bit_length()-1
            check = stats["survived"] % 97 == 0
            stats["survived"] += 1
            before = process_time()
            word = features(p, reals, x, prefix, check)
            early += process_time()-before
            before = process_time()
            euler = gmp.powmod(3, (p-1)//2, p)
            if check:
                assert pow(3, (n-1)//2, n) == euler
                stats["power checks"] += 1
            prime = classify(p, reals, s, m, euler, stats)
            proof += process_time()-before
            table[block-first, word] += 1, int(prime), prefix, full
            if interior:
                centers.append((block-first, s, a, b, sign, prime))
    assert np.all(table[:, :, 0].sum(axis=1) > 0)
    assert stats["survived"] == stats["Euler failures"]+stats["certificates"]+stats["fallback"]
    print("m, counters", m, dict(stats))
    print("CPU seconds features, labels, panel", *(round(v, 4) for v in
          (early, proof, process_time()-start)))
    return table, centers


def coverage(table):
    entrants, hits, _, _ = table.sum(axis=0).T
    basis = {}
    for word in np.flatnonzero(hits[:MISSING]):
        row = int(word) | 256
        while row and row.bit_length() in basis:
            row ^= basis[row.bit_length()]
        if row:
            basis[row.bit_length()] = row
    both = (hits > 0) & (entrants > hits)
    print("Missing inputs/primes, prime words, shared with composites, affine row rank",
          entrants[-1], hits[-1], np.count_nonzero(hits[:-1]), both[:-1].sum(), len(basis))
    print("Composites in prime-free words excluding missing",
          entrants[:-1][hits[:-1] == 0].sum())


def keep(mask, orientation):
    return [w for w in range(256) if (-1)**((w & mask).bit_count()) == orientation]+[MISSING]


def fit(table):
    """Compare rational scores exactly. Iteration order resolves ties."""
    entrants, hits, _, _ = table.sum(axis=0).T
    best = -1
    total = int(entrants.sum())
    for mask in range(1, 256):
        for orientation in (1, -1):
            ids = keep(mask, orientation)
            score = Fraction(int(hits[ids].sum()), 158*int(entrants[ids].sum())+total)
            if score > best:
                rule, best = (mask, orientation), score
    return rule


def evaluate(table, rule, uncertainty=False):
    selected = table[:, keep(*rule)].sum(axis=1)
    n, h, prefix, full = table.sum(axis=1).T
    a, t, paid, cost = selected.T
    q, recall = a.sum()/n.sum(), t.sum()/h.sum()
    print("Mask, orientation, entries, primes, continued, retained", *rule,
          n.sum(), h.sum(), a.sum(), t.sum())
    print("Continued, recall, enrichment, reduced prefix %", *(round(100*v, 6)
          for v in (q, recall, recall/q-1, prefix.sum()/full.sum())))
    print("Savings % restart, free continuation, actual reduced restart, reduced continuation",
          *(round(100*(1-price/recall), 6) for price in (
              q+1/158, q+(1-q)/158, (prefix.sum()+cost.sum())/full.sum(),
              (prefix.sum()+cost.sum()-paid.sum())/full.sum())))
    if uncertainty:
        rng = np.random.default_rng(SEED)
        indices = rng.integers(len(n), size=(DRAWS, len(n)))
        size, hits, count, retained = (values[indices].sum(axis=1) for values in (n, h, a, t))
        assert retained.min() > 0
        saving = 1-(count/size+1/158)*hits/retained
        low, high = np.quantile(100*saving, [.025, .975])
        null = rng.hypergeometric(h, n-h, a, size=(DRAWS, len(n))).sum(axis=1)
        tail = (1+int(np.count_nonzero(null >= t.sum())))/(DRAWS+1)
        print("Expected hits uniform, within blocks, interval %, shuffled p",
              *(round(v, 6) for v in (q*h.sum(), (a*h/n).sum(), low, high, tail)))


def main():
    data = geometries()
    seen = set()
    training, first = panel(data, 4, 0, seen)
    coverage(training)
    rule = fit(training)
    print("Frozen before transfer", rule)
    evaluate(training, rule)
    transfer, second = panel(data, 8, 24, seen)
    coverage(transfer)
    evaluate(transfer, rule, uncertainty=True)
    print("Hindsight only")
    evaluate(transfer, fit(transfer))
    print("Distinct numbers", len(seen))
    return first, second


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable certificate and data checks")
    main()

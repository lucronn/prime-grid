"""Compare physical row inventories with a shared Gaussian prime-image model."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from random import Random
from struct import pack
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime

from gfn_gaussian_check import HIGH, LOW, M
from gfn_gaussian_conjugate import root
from gfn_gaussian_linear import inert_count, polytope_cost
from gfn_gaussian_norm import direct
from gfn_gaussian_pivots import JOBS, generators, product_prices
from gfn_gaussian_sweep import LIMIT, bases, largest, positions, sweep


def harmonic():
    rng = Random(20261221587)
    trials = 1 << 19
    hits = 0
    digest = sha256()
    for _ in range(trials):
        b = rng.randrange(12, 60)
        k = rng.randrange(1 << b, 2 << b)
        if k >= 5 << 57 or rng.randrange(k) >= 1 << b:
            continue
        q = 1+4*M*k
        if is_prime(q):
            assert fmpz(q).is_prime()
            hits += 1
            digest.update(pack("<Q", k))
    p = arb(1)/30
    r = arb(hits)/trials
    score = hits*(r/p).log()+(trials-hits)*((1-r)/(1-p)).log()
    print("Proposals, hits, harmonic estimate, log tail, clears",
          trials, hits, float(48*r), float(-score), r > p and score > arb(10**4).log())
    print("Harmonic hash", digest.hexdigest())
    assert (-arb(4)/5).exp() < arb(45)/100
    return r > p and score > arb(10**4).log()


def gaussian_factors(x, y):
    """Trial divide a small point by each possible odd Gaussian generator."""
    result = Counter()
    g = x*x+y*y
    for p, e in fmpz(g).factor():
        p = int(p)
        if p == 2:
            result[2, 0] = int(e)
        elif p % 4 == 3:
            assert e % 2 == 0
            result[p, 0] = int(e)//2
        else:
            a = next(a for a in range(1, isqrt(p)+1) if isqrt(p-a*a)**2 == p-a*a)
            for sign in (-1, 1):
                b = sign*isqrt(p-a*a)
                u, v = x, y
                while (u*a+v*b) % p == 0 and (v*a-u*b) % p == 0:
                    u, v = (u*a+v*b)//p, (v*a-u*b)//p
                    result[p, sign] += 1
            assert result[p, -1]+result[p, 1] == e
    return result


def clique():
    shell = []
    keys = set()
    for x in range(1, 22):
        for y in range(22):
            r = x*x+y*y
            if (x % 3 or y % 3) and LOW <= 457*r*r <= HIGH:
                a, b = x*x-y*y, 2*x*y
                u, v = 4*a-21*b, 4*b+21*a
                assert u*v and abs(u) != abs(v) and largest(r) < 450
                keys.add(min((u,v),(-v,u),(-u,-v),(v,-u)))
                shell.append((r, gaussian_factors(x, y)))
    diffs = Counter()
    for (_, a), (_, b) in combinations(shell, 2):
        odd = [a[p]-b[p] for p in a.keys() | b.keys() if p != (2, 0)]
        g = gcd(*odd)
        assert g > 0
        shift = a[2, 0]-b[2, 0]
        assert shift % g == 0
        diffs[g, bool(shift)] += 1
    assert len(keys) == len(shell) == 24
    print("Clique, norms, difference gcd and ramified shift",
          len(keys), sorted({r for r, _ in shell}), dict(diffs))
    split = [(q, root(q), pow(2, 53*M//2, q)) for q in positions()]
    inert = [(2*M*k-1, k) for k in range(1, 8193) if fmpz(2*M*k-1).is_prime()]
    assert len(inert) == 669
    for sign in (1, -1):
        split_hits = inert_hits = 0
        for a, b in sorted(keys):
            for q, i, f in split:
                if any((f*pow(a+t*b*i, M, q)+t*sign*i) % q == 0 for t in (1, -1)):
                    assert direct(a, b, sign, q)
                    split_hits += 1
                    break
            else:
                for q, k in inert:
                    if ((1 << 53)*(a*a+b*b)-(-1)**k) % q == 0 and direct(a, b, sign, q):
                        inert_hits += 1
                        break
        print("Sign, split and further inert strikes, live clique",
              sign, split_hits, inert_hits, len(keys)-split_hits-inert_hits)


def controls():
    cases = 0
    for u in (4, 8, 12, 16, 20):
        mean = Fraction((u-1)**2, u*u)
        for dx, dy in product((0, 1), repeat=2):
            joint = sum(x and y and x != dx and y != dy for x, y in product(range(u), repeat=2))
            value = Fraction(joint, u*u)
            assert value == Fraction((u-1-dx)*(u-1-dy), u*u)
            assert (value < mean**2) == (dx == dy == 1)
            cases += 1
        for diff in range(1, 8):
            coincidences = sum((diff*x) % u == 0 for x in range(u))
            assert coincidences == gcd(u, diff)
            assert sum((2*x) % u == 0 for x in range(u)) == 2
        assert (1-Fraction(2,u))**2+4*(1-Fraction(2,u))/u**2 > mean**2
    print("Small ordered target controls", cases)
    # Two partner counts may be perfectly correlated inside a block.
    trials = 0
    for a, b, t in product(range(1, 5), range(1, 5), range(5)):
        outcomes = list(product(range(a+1), range(b+1)))
        for first, second in product(outcomes, repeat=2):
            x, y = first
            v, w = second
            z = max(x-t, 0)+max(y-t, 0)
            zz = max(v-t, 0)+max(w-t, 0)
            assert (z-zz)**2 <= 2*(a*a+b*b)
            assert a*max(x-t, 0) <= x*max(a-t, 0)
            assert max(x, b) <= max(v, b)+max(x-v, 0)
            trials += 1
    print("Partner, threshold and hidden-label controls", trials)


def symmetry(marks, primes):
    offset, _ = bases()
    rays = []
    for a in range(1, isqrt(HIGH)+1):
        for b in (0, a):
            if a%3 and LOW <= a*a+b*b <= HIGH and largest(a*a+b*b) <= LIMIT:
                rays.append(int(marks[offset[a]+b]))
    print("Explicit axis and diagonal entries, hits 32 and 36",
          len(rays), sum(bool(j) and primes[j-1] < 2**32 for j in rays), sum(bool(j) for j in rays))


def ceil_root(n):
    return 0 if not n else 1+isqrt(n-1)


def bounds(panel, marginal):
    norms = np.array([p for p in generators(LIMIT) if p > 449], dtype=np.int64)
    inert = np.array([isqrt(int(p))**2 == p for p in norms])
    assert len(norms) == len(panel)
    # Descending thresholds 53 ... 1. Each cell count includes both
    # ordered appearances, once at either endpoint, excluding the diagonal.
    tails = np.cumsum(panel[:, :2:-1], axis=1, dtype=np.int32)
    largest_cell = np.count_nonzero(tails, axis=1)
    bad = np.searchsorted(norms[inert], HIGH//norms, side="right")+(~inert)
    bad_tails = np.minimum(tails, bad[:, None])
    n = panel[:, 0].astype(np.int64)
    scores = 2*(np.maximum(np.where(inert, 100, marginal)*n, 100*largest_cell)+100*panel[:, 1])
    total = tails.sum(axis=1)
    exceptional = bad_tails.sum(axis=1)
    partner = marginal*total+(100-marginal)*exceptional
    x = n[~inert]
    var_x = Fraction(int(x.sum()), 4)+Fraction(int(x @ (x-1))*23*marginal**2, 10**9)
    var_y = Fraction(int(panel[:, 3:].sum(axis=0) @ (np.arange(1, 54)**2)), 8)
    # Round the two L2 norms up to 1/200 of a label.
    def rounded(v):
        return ceil_root((40000*v.numerator+v.denominator-1)//v.denominator)

    noise = (rounded(var_x)+rounded(var_y))**2
    prefix = np.cumsum(np.sort(np.maximum(scores+partner, 200*53))[::-1])
    print("Marginal %, variance bounds and L2 ceiling", marginal, float(var_x),
          float(var_y), isqrt(noise)/200)

    def quote(d, threshold=False):
        if threshold:
            amount = partner.copy()
            current = amount.copy()
            for t in range(1, 54):
                current += 100*(d-1)-marginal*tails[:, -t]-(100-marginal)*bad_tails[:, -t]
                amount = np.minimum(amount, current)
            values = np.maximum(scores+amount, 200*53)
            price = int(np.partition(values, -d)[-d:].sum())
            assert price <= prefix[d-1]
        else:
            price = int(prefix[d-1])
        baseline = 200*263001+price
        gap = 200*JOBS-baseline
        risk = min(Fraction(1), Fraction(d*noise, gap**2)) if gap > 0 else Fraction(1)
        return baseline, risk

    return quote


def test(data):
    assert sha256(data).hexdigest() == "40b5518ee36bb7d73a92ee0df269e82223bd254e604bea873adfe827e7b352f0"
    inert = inert_count()
    assert (arb(15)/(16*4095)).exp()-1 < arb(23)/100000
    for marginal in (45, 50, 55):
        quote = bounds(data[:, 2], marginal)
        for d in (972, 1083):
            for threshold in (False, True):
                central, risk = quote(d, threshold)
                print("d, threshold, baseline, upper probability", d, threshold, central/200, float(risk))
        for inverse in (2, 10):
            lo, hi = 1, 2495
            while hi-lo > 1:
                mid = (lo+hi)//2
                if inverse*quote(mid)[1] < 1:
                    lo = mid
                else:
                    hi = mid
            assert inverse*quote(lo)[1] < 1 <= inverse*quote(hi)[1]
            print("Risk gate, floor, adjacent upper", 1/inverse, hi,
                  float(quote(lo)[1]), float(quote(hi)[1]))
            product_prices(polytope_cost(hi, inert))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable model checks")
    controls()
    clique()
    with ctx.workprec(128):
        assert harmonic()
        with TemporaryDirectory() as tmp:
            primes = positions()
            data, marks = sweep(Path(tmp), primes)
            symmetry(marks, primes)
            test(data)

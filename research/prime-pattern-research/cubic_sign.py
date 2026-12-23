"""Quadratic signs in a cyclic cubic, with scalar and factor-assisted controls."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

from binary_rank import timed
from character import jacobi
from cubic_lift import cubic, fields, pool, projector, roots, verify_projector
from cubic_pivot import conj, generator, sample, symbol
from cubic_pivot_check import screen as torus_screen
from cubic_resolvent import norm, product_eis, split_root
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


ONE = (1, 0, 0)


def mul(a, b, v, m, x):
    # U^3 = 3m U + mx
    r, s, t = a
    c, d, e = b
    high = s*e+t*d
    top = t*e
    return ((r*c+m*x*high) % v, (r*d+s*c+3*m*high+m*x*top) % v,
            (r*e+s*d+t*c+3*m*top) % v)


def signs(a, v, m, x):
    base = (-a % v, 1, 0)
    value = base
    for bit in bin((v-1)//2)[3:]:
        value = mul(value, value, v, m, x)
        if bit == "1":
            value = mul(value, base, v, m, x)
    return value


def extract(e, v, m, x):
    if mul(e, e, v, m, x) != ONE:
        return "involution failed", None
    trace = (3*e[0]+6*m*e[2]) % v
    if trace not in (1, v-1):
        if e == ONE or e == (v-1, 0, 0):
            return "constant", None
        return "incompatible signs", None
    minority = tuple((one-trace*c)*((v+1)//2) % v for one, c in zip(ONE, e))
    u = (6*m*minority[1]+3*m*x*minority[2]) % v
    if cubic(u, 1, m, x) % v != 0:
        return "root failed", None
    return "mixed", u


def query(v, m, x, counts, attempts=8):
    counts["requests"] += 1
    for a in range(attempts):
        common = gcd(cubic(a, 1, m, x), v)
        if common == v:
            counts["direct"] += 1
            return a % v
        if common > 1:
            counts["factor"] += 1
            return None
        e = signs(a, v, m, x)
        counts["powers"] += 1
        status, u = extract(e, v, m, x)
        counts[status] += 1
        if status != "constant":
            return u
    counts["exhausted"] += 1
    return None


def scalar_check(us, a, p, m, x, e):
    direct = [jacobi(u-a, p) for u in us]
    assert prod(direct) == jacobi(-cubic(a, 1, m, x), p)
    assert [(e[0]+u*e[1]+u*u*e[2]) % p for u in us] == [s % p for s in direct]
    if 0 in direct:
        return "direct"
    status, root = extract(e, p, m, x)
    if len(set(direct)) == 1:
        assert status == "constant"
        return status
    assert status == "mixed" and us[direct.index(-sum(direct))] == root
    assert verify_projector(projector(root, p, m), p, m, x)
    return status


def grid():
    counts = Counter()
    runs = Counter()
    for m, x, y, labels in fields():
        for p in primes_through(127)[2:]:
            if m*x*y % p == 0:
                continue
            us = roots(p, m, x)
            assert len(us) == (0 if labels[p % m] else 3)
            if not us:
                for a in range(p):
                    e = signs(a, p, m, x)
                    assert extract(e, p, m, x) == ("involution failed", None)
                    counts["nonsplit shifts"] += 1
                continue
            counts["split fields"] += 1
            states = []
            for a in range(p):
                e = signs(a, p, m, x)
                status = scalar_check(us, a, p, m, x, e)
                counts[status] += 1
                states.append(status == "constant")
            assert all(sum(jacobi((u-a)*(v-a), p) for a in range(p)) == -1
                       for u, v in combinations(us, 2))
            corrections = sum(jacobi(3*(u*u-m), p) for u in us)
            assert 4*sum(states) == p-6-corrections
            counts["eight fixed miss"] += all(states[j % p] for j in range(8))
            for length in (1, 2, 4, 8):
                overlap = len({(u-j) % p for u in us for j in range(length)}) < 3*length
                misses = sum(all(states[(a+j) % p] for j in range(length)) for a in range(p))
                runs[length, overlap, "miss"] += misses
                runs[length, overlap, "total"] += p
                if not overlap:
                    # Positive majorant. Each selected shift contributes two roots.
                    assert (4**length*misses-p)**2 <= ((4**length-1)*(2*length-1))**2*p or 4**length*misses <= p
    print("grid", dict(counts))
    for length in (1, 2, 4, 8):
        print("run, disjoint (miss, total), overlap (miss, total)", length,
              *[(runs[length, flag, "miss"], runs[length, flag, "total"])
                for flag in (False, True)])


def tiny(cases, primes):
    factors = {v: factor(v, primes_through(isqrt(v))) for v in cases}
    stats = Counter()
    for m, x, y, labels in fields():
        for v in cases:
            if labels[v % m]:
                continue
            eligible = all(roots(p, m, x) for p, _ in factors[v])
            for limit in (1, 8):
                counts = Counter()
                u = query(v, m, x, counts, limit)
                tag = "prime" if v in primes else "composite"
                stats[limit, tag, "eligible"] += bool(eligible)
                stats[limit, tag, "hits"] += u is not None
                for key, count in counts.items():
                    stats[limit, tag, key] += count
                if u is not None:
                    assert eligible and cubic(u, 1, m, x) % v == 0
    print("TF64 small fields", dict(stats))


def sign_screen(v, bank, fixed, counts, attempts, exhaustive=False, solver=query):
    for ell, w, anchor in fixed:
        code = symbol(v, ell, w)
        counts["pivot lookups"] += 1
        if code:
            break
    else:
        raise AssertionError("no pivot")
    passed = True
    for ell, w, d in bank:
        label = symbol(v, ell, w)
        counts["labels"] += 1
        if label is None:
            return False
        if label:
            d = product_eis(d, anchor if label != code else conj(anchor))
        m, x, y = norm(d), 2*d[0]-d[1], d[1]
        common = gcd(v, 3*m*x*y)
        if common != 1:
            counts["singular"] += 1
            if common != v:
                return False
            # At a small prime a zero x gives the direct root U=0.
            if x % v == 0:
                counts["singular direct"] += 1
                continue
            if y % v == 0:
                # x^2=4m, so U=x is a simple root.
                assert cubic(x, 1, m, x) % v == 0
                counts["singular direct"] += 1
                continue
            return False
        if solver(v, m, x, counts, attempts) is None:
            passed = False
            if not exhaustive:
                break
    return passed


def benchmark():
    costs = Counter()
    with timed(costs, "pool"):
        cases = pool()
    primes = {v for v in cases if factor(v, primes_through(isqrt(v))) == [(v, 1)]}
    tiny(cases, primes)
    with timed(costs, "bank"):
        bank = sample()[:20]
        fixed = [(ell, split_root(ell), generator(ell, split_root(ell)))
                 for ell in primes_through(163) if ell % 3 == 1]
    extra = primes_through(997)
    for name in ("uniform", "TF997", "torus", "one", "eight"):
        counts = Counter()
        with timed(costs, name):
            if name == "uniform":
                kept = list(cases)
            elif name == "TF997":
                kept = [v for v in cases if all(v == p or v % p for p in extra)]
            elif name == "torus":
                kept = [v for v in cases if torus_screen(v, bank, counts, True, fixed=fixed)]
            else:
                limit = 1 if name == "one" else 8
                kept = [v for v in cases if sign_screen(v, bank, fixed, counts, limit)]
            hits = {v for v in kept if prove(*cases[v])}
            assert hits == primes.intersection(kept)
            assert all(replay(*cases[v]) for v in hits)
        print(name, "kept, hits, missing, ms before setup", len(kept), len(hits),
              sorted(primes-hits), 1000*(costs[name]+costs["pool"]), dict(counts))
        if name in ("one", "eight"):
            full = Counter()
            for v in primes:
                sign_screen(v, bank, fixed, full, limit, True)
            print("prime-only exhaustive", name, dict(full))
    print("shared fixed and bank setup ms", 1000*costs["bank"])


if __name__ == "__main__":
    grid()
    benchmark()

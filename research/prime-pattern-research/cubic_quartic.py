"""Quartic power sums for minority signs, with direct and normalized controls."""

from collections import Counter
from math import comb, gcd, isqrt

from binary_rank import timed
from character import jacobi
from cubic_lift import cubic, fields, pool, roots
from cubic_pivot import generator, sample
from cubic_pivot_check import screen as torus_screen
from cubic_resolvent import split_root
from cubic_sign import extract, query as sign_query, sign_screen, signs
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def parameters(a, m, x):
    d = -cubic(a, 1, m, x)
    return 3*(a*a-m), -3*a*d, d


def elementary(a, b, d, modulus):
    return (0, -2*a % modulus, 8*d % modulus, (a*a-4*b) % modulus)


def double(row, modulus):
    s, b, c, d = row
    return ((s*s-2*b) % modulus, (b*b-2*s*c+2*d) % modulus,
            (c*c-2*b*d) % modulus, d*d % modulus)


def direct(row, index, modulus):
    """Compute z^index in the quotient, then take its multiplication trace."""
    s, b, c, d = row
    reduction = (-d, c, -b, s)
    value = [1, 0, 0, 0]
    for bit in bin(index)[2:]:
        out = [0]*8
        for i, u in enumerate(value):
            for j, v in enumerate(value):
                out[i+j+int(bit)] += u*v
        for i in range(7, 3, -1):
            for j, coefficient in enumerate(reduction):
                out[i-4+j] += out[i]*coefficient
        value = [u % modulus for u in out[:4]]
    traces = (4, s, s*s-2*b, s**3-3*s*b+3*c)
    return sum(a*b for a, b in zip(value, traces)) % modulus


def trace(row, index, modulus):
    """Remove powers of two, then take the small odd-index trace."""
    while index % 2 == 0:
        row = double(row, modulus)
        index //= 2
    if index > 64:
        return direct(row, index, modulus)
    s, b, c, d = row
    values = [4, s, (s*s-2*b) % modulus, (s**3-3*s*b+3*c) % modulus]
    for j in range(4, index+1):
        values.append((s*values[-1]-b*values[-2]+c*values[-3]-d*values[-4]) % modulus)
    return values[index] % modulus


def normalized(c, index, p):
    row = (4, 6, (4+c) % p, 1)
    while index % 2 == 0:
        u, v, w, _ = row
        row = ((u*u-2*v) % p, (v*v-2*u*w+2) % p, (w*w-2*v) % p, 1)
        index //= 2
    return trace(row, index, p)


def solve(v, a, m, x, counts):
    coeff, second, d = parameters(a, m, x)
    common = gcd(d, v)
    if common == v:
        return "direct", a % v
    if common > 1:
        return "factor", None
    total = trace(elementary(coeff, second, d, v), v+1, v)
    counts["traces"] += 1
    if (total-4*coeff) % v == 0:
        if cubic(-2*a, 1, m, x) % v == 0:
            return "ambiguous root", -2*a % v
        return "constant", None
    denominator = (total+4*coeff) % v
    if gcd(denominator, v) != 1:
        return "bad denominator", None
    u = (a+8*d*pow(denominator, -1, v)) % v
    if cubic(u, 1, m, x) % v:
        return "failed substitution", None
    return "mixed", u


def query(v, m, x, counts, attempts=8):
    counts["requests"] += 1
    for a in range(attempts):
        status, u = solve(v, a, m, x, counts)
        counts[status] += 1
        if status != "constant":
            return u
    counts["exhausted"] += 1
    return None


def prime_checks():
    counts = Counter()
    for m, x, y, labels in fields():
        for p in primes_through(127)[2:]:
            if m*x*y % p == 0:
                continue
            us = roots(p, m, x)
            assert bool(us) == (labels[p % m] == 0)
            for a in range(p):
                coeff, second, d = parameters(a, m, x)
                row = elementary(coeff, second, d, p)
                total = trace(row, p+1, p)
                assert total == direct(row, p+1, p)
                status, found = solve(p, a, m, x, counts)
                if not us:
                    assert found is None
                    counts["nonsplit", status] += 1
                    continue
                if d % p == 0:
                    assert found == a
                    counts["direct"] += 1
                    continue
                expected, minority = extract(signs(a, p, m, x), p, m, x)
                if expected == "constant":
                    assert total == 4*coeff % p
                    assert found is None or found in us
                    counts["equal", status] += 1
                else:
                    assert expected == "mixed" and found == minority
                    beta = d*pow(minority-a, -1, p) % p
                    assert total == (8*beta-4*coeff) % p
                    assert (status == "ambiguous root") == ((minority+2*a) % p == 0)
                    counts["different", status] += 1
                if a == 0:
                    c = 64*d*d*pow(coeff, -3, p) % p
                    reduced = normalized(c, (p+1)//2, p)
                    assert total == coeff*jacobi(coeff, p)*reduced % p
                    if found is not None:
                        assert (total-4*m)*pow(8*m, -1, p) % p == (found**2*pow(m, -1, p)-2) % p
                    counts["normalized zero"] += 1
    print("quartic shifts", dict(counts))


def normalized_grid():
    counts = Counter()
    for p in primes_through(127)[2:]:
        index = (p+1)//2
        terms = [4]+[index*comb(index+r-1, 4*r-1)*pow(r, -1, p) % p
                     for r in range(1, index//3+1)]
        assert all(terms)
        for c in range(p):
            row = (4, 6, (4+c) % p, 1)
            expected = sum(v*pow(c, r, p) for r, v in enumerate(terms)) % p
            assert direct(row, index, p) == normalized(c, index, p) == expected
            counts["parameters"] += 1
        counts["nonzero coefficients"] += len(terms)
    print("normalized grid", dict(counts))


def comparisons():
    costs = Counter()
    with timed(costs, "pool"):
        cases = pool()
    primes = {v for v in cases if factor(v, primes_through(isqrt(v))) == [(v, 1)]}
    for tag, sample_cases in (("prime", primes), ("composite", set(cases)-primes)):
        counts = Counter()
        for m, x, y, labels in fields():
            for v in sample_cases:
                if labels[v % m]:
                    continue
                u = query(v, m, x, counts)
                if u is not None:
                    assert cubic(u, 1, m, x) % v == 0
                    counts["hits"] += 1
                if tag == "prime":
                    assert u is not None
        print("TF64", tag, dict(counts))
    with timed(costs, "setup"):
        bank = sample()[:20]
        fixed = [(p, split_root(p), generator(p, split_root(p)))
                 for p in primes_through(163) if p % 3 == 1]
    small = primes_through(997)
    print("shared bank and pivots ms", 1000*costs["setup"])
    for name in ("uniform", "TF997", "torus", "signs", "quartic"):
        counts = Counter()
        with timed(costs, name):
            if name == "uniform":
                kept = list(cases)
            elif name == "TF997":
                kept = [v for v in cases if all(v == p or v % p for p in small)]
            elif name == "torus":
                kept = [v for v in cases if torus_screen(v, bank, counts, True, fixed=fixed)]
            else:
                method = query if name == "quartic" else sign_query
                kept = [v for v in cases if sign_screen(v, bank, fixed, counts, 8, solver=method)]
            hits = {v for v in kept if prove(*cases[v])}
            assert hits == primes and all(replay(*cases[v]) for v in hits)
        print(name, len(kept), len(hits), "ms before setup", 1000*(costs["pool"]+costs[name]), dict(counts))


if __name__ == "__main__":
    prime_checks()
    normalized_grid()
    comparisons()

"""Exact signed quotient images, joint witnesses and paired TF64 controls."""

from collections import Counter
from fractions import Fraction
from math import gcd, lcm, prod
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_lift import pool
from signed_root import SEED, factors, phi_power, run_controls
from structure import primes_through


PAIRS = ((4, 6), (6, 9), (12, 18), (15, 21), (5, 7))
MENU = (2, 3, 5, 6, 64)


def index(orders, m, a):
    """Number of equally sized cosets after allowing either sign."""
    image = prod(gcd(a, h)//gcd(a, h, m) for h in orders)
    signs = 1 if a % 2 else 2
    assert image % signs == 0
    return image//signs


def check_pair(n, a, c, v, w, r, sign):
    length = lcm(a, c)
    e = (n+1)//2
    ba, bc, end = e % a, e % c, e % length
    x, y = length//a, length//c
    u = pow(x, -1, y)
    z = (1-u*x)//y
    assert u*x+z*y == 1
    delta, rem = divmod(u*x*ba+z*y*bc-end, length)
    assert not rem
    joint = pow(v, u, n)*pow(w, z, n)*pow(r, delta, n) % n
    assert (pow(joint, length, n)*pow(r, end, n)-sign*r) % n == 0
    for part, b in ((a, ba), (c, bc)):
        root = pow(joint, length//part, n)*pow(r, (end-b)//part, n) % n
        assert (pow(root, part, n)*pow(r, b, n)-sign*r) % n == 0


def prime_degree(n, m, a, witnesses, counts):
    q, b = divmod(m+1, a)
    period = m//gcd(a, m)
    residue = q % period
    centered = residue if 2*residue < period else residue-period
    degree = abs(centered)
    expected = 0 if b == 1 else q-1 if a == 2 else q
    assert degree == expected
    for r in witnesses:
        value = pow(r, centered, n)
        signed = pow(value, a, n)*pow(r, b-1, n) % n
        assert signed in (1, n-1)
        if b == 1:
            value = jacobi(r, n)
        assert pow(value, a, n)*pow(r, b-1, n) % n == jacobi(r, n) % n
        counts["prime representatives"] += 1


def grid():
    counts = Counter()
    for n in (*range(7, 256, 24), 343, 847, 1519):
        m = (n-1)//2
        fs = factors(n)
        local = [(p**e, phi_power(p, e)) for p, e in fs]
        orders = [h for _, h in local]
        symbols = {r: jacobi(r, n) for r in range(1, n) if gcd(n, r) == 1}
        phi = len(symbols)
        assert phi == prod(orders)
        exact = {r for r, sign in symbols.items() if pow(r, m, n) == sign % n}
        assert exact == {r for r in symbols if pow(r, m, n) in (1, n-1)}
        assert len(exact) == 2*prod(gcd(m, h) for h in orders)
        prefix = set(symbols)
        length = 1
        first = None
        stored = {}
        for a in range(2, 65):
            q, b = divmod(m+1, a)
            image = {pow(v, a, n): v for v in symbols}
            local_tests = [(mod, h//gcd(h, a)) for mod, h in local]
            witnesses = {}
            plus = minus = 0
            for r, sign in symbols.items():
                sought = pow(r, 1-b, n)
                pos, neg = sought in image, -sought % n in image
                plus += pos
                minus += neg
                conditions = [(pow(r, m*power, mod), power % 2, mod)
                              for mod, power in local_tests]
                assert pos == all(x == 1 for x, _, _ in conditions)
                assert neg == all(x == (mod-1 if odd else 1) for x, odd, mod in conditions)
                assert (pos == neg) if a % 2 else not (pos and neg)
                assert (pos or neg) == (sign*sought % n in image)
                if pos or neg:
                    witnesses[r] = image[sign*sought % n]
                literal = pow(pow(r, q, n), a, n)*pow(r, b, n) % n
                assert (literal == sign*r % n) == (r in exact)
                if b == 1:
                    assert pow(sign, a, n)*r % n == sign*r % n
                counts["unit challenges"] += 1
            divisor = index(orders, m, a)
            assert plus == minus and plus*divisor*(1 if a % 2 else 2) == phi
            assert len(witnesses)*divisor == phi
            counts["modulus challenges"] += 1
            counts["automatic"] += divisor == 1
            counts["constant sign"] += b == 1
            counts["exact image"] += witnesses.keys() == exact
            if len(fs) == 1 and fs[0][1] == 1:
                assert len(witnesses) == phi
                prime_degree(n, m, a, witnesses, counts)
            if any(a == start for start, _ in PAIRS):
                stored[a] = witnesses
            for start, end in PAIRS:
                if end == a:
                    for r in stored[start].keys() & witnesses.keys():
                        check_pair(n, start, end, stored[start][r], witnesses[r], r, symbols[r])
                        counts["pair conversions"] += 1
            length = lcm(length, a)
            prefix.intersection_update(witnesses)
            assert len(prefix)*index(orders, m, length) == phi and exact <= prefix
            if prefix == exact and first is None:
                first = a
        print("N, units, Euler, combined, first exact prefix", n, phi, len(exact), len(prefix), first)
    print("grid", dict(counts))


def probe(n, a, words, counts, immediate=False):
    q, b = divmod((n+1)//2, a)
    for word in words:
        r = word % n
        sign = jacobi(r, n)
        counts["draws"] += 1
        if not sign:
            counts["nonunit"] += 1
            return False
        if immediate:
            assert b == 1
            v = sign
        else:
            v = pow(r, q, n)
        if pow(v, a, n)*pow(r, b, n) % n != sign*r % n:
            counts["failed"] += 1
            return False
    return True


def controls():
    costs = Counter()
    with timed(costs, "pool"):
        cases = pool()
    with timed(costs, "setup"):
        rng = Random(SEED)
        words = [rng.getrandbits(164) for _ in range(32)]
    with timed(costs, "sieve"):
        extra = primes_through(997)
    run_controls(cases, "uniform", lambda n, counts: True, costs["pool"])
    run_controls(cases, "TF997", lambda n, counts: all(n == p or n % p for p in extra),
                 costs["pool"]+costs["sieve"])
    for a in MENU:
        run_controls(cases, f"power a={a}", lambda n, c: probe(n, a, words, c), costs["pool"])
    run_controls(cases, "immediate a=3", lambda n, c: probe(n, 3, words, c, True), costs["pool"])
    print("word setup ms", 1000*costs["setup"])
    for n in cases:
        fs = factors(n)
        if fs == [(n, 1)]:
            continue
        orders = [phi_power(p, e) for p, e in fs]
        m = (n-1)//2
        exact = Fraction(2*prod(gcd(m, h) for h in orders), prod(orders))
        denominators = [index(orders, m, a) for a in (*MENU, lcm(*MENU), lcm(*range(2, 65)))]
        print("composite, factors, indices for menu, joint, full, Euler fraction",
              n, fs, denominators, str(exact))


if __name__ == "__main__":
    grid()
    controls()

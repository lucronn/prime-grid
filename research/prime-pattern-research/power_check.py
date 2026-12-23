"""Independent small power-image signs, multiplicities and coefficient counts."""

from collections import Counter
from itertools import combinations
from math import comb, gcd, log2, prod

from binary_rank import label, timed
from character import jacobi
from cycle_bit import DEEPER, WITNESSES
from overlap_check import factor
from structure import primes_through
from swan import sign_on


def root_count(parts, exponent):
    if any((p-1) % (2*exponent) for p, _ in parts):
        return 0
    return exponent**len(parts)


def image_sign(parts, exponent, g):
    sign = 1
    for p, e in parts:
        shells = (e+exponent-1)//exponent
        if (p-1) % (2*exponent) == 0:
            sign *= jacobi(g, p)**shells
        elif shells % 2:
            return 1
    return sign


def sign_controls():
    primes = primes_through(21)
    counts = Counter()
    for n in (*range(3, 256, 2), 405):
        parts = factor(n, primes)
        units = [g for g in range(2, 10) if gcd(g, n) == 1]
        for g in units:
            folded = sign_on(range(n//2+1), lambda x: min(g*x % n, -g*x % n))
            assert folded == (jacobi(g, n) if n % 4 == 1 else 1)
            counts["folded"] += 1
        for s in range(2, 6):
            exponent = 2**(s-1)
            fibers = Counter(pow(x, exponent, n) for x in range(n))
            roots = root_count(parts, exponent)
            assert fibers[n-1] == roots
            counts["coefficients"] += 1
            if n % 3:
                for y in range(n):
                    assert fibers[y]**2 % 3 == int(y in fibers)
                    counts["projectors"] += 1
            for g in units:
                b = pow(g, exponent, n)
                sign = sign_on(fibers, lambda y: b*y % n)
                assert sign == image_sign(parts, exponent, g)
                counts["signs"] += 1
                if sign < 0 and not roots:
                    assert any(e > exponent for _, e in parts)
                    counts["exceptional signs"] += 1
                if jacobi(g, n) == -1 and all(e == 1 for _, e in parts):
                    assert (sign == -1) == (len(fibers) % 2 == 1) == bool(roots)
                    counts["squarefree negative Jacobi"] += 1
    assert image_sign([(3, 4), (5, 1)], 2, 2) == -1
    assert jacobi(2, 405) == -1 and root_count([(3, 4), (5, 1)], 2) == 0
    print("power image controls", dict(counts))


def check_weight(n, m, parts):
    primes = [p for p, _ in parts]
    r = len(primes)
    assert prod(primes) <= n < 2**(2*m)
    for j in range(1, r+1):
        products = [prod(row) for row in combinations(primes, j)]
        assert prod(products) == prod(primes)**comb(r-1, j-1)
        weight = sum(max(0, .9999-log2(d)/m) for d in products)
        assert weight >= comb(r, j)*(.9999-2*j/r)-1e-12
    return 2**r-1


def count_literal(n, exponent):
    # The residues occur in equal pairs x and -x. Zero cannot be a root.
    return 2*sum(pow(x, exponent, n) == n-1 for x in range(1, n//2+1))


def census():
    costs, totals = Counter(), Counter()
    for m in (5, 6, 7, 9):
        d = 2**m
        with timed(costs, "common"):
            raw = [1+k*d for k in range(d//2+1, d, 2)]
            pool = [n for n in raw if all(n % p for p in WITNESSES)]
        totals["raw"] += len(raw)
        trial = primes_through(d)
        parts = {n: factor(n, trial) for n in raw}
        truth = {n for n in raw if parts[n] == [(n, 1)]}
        for n in set(raw)-truth:
            totals["weighted subsets"] += check_weight(n, m, parts[n])
        totals["primes"] += len(truth)
        with timed(costs, "deep"):
            deep = [n for n in pool if all(n % p for p in DEEPER)]
        # Each characteristic is priced as a separate run, sharing this exact count.
        with timed(costs, "squares"):
            squares = {n: count_literal(n, 2) for n in pool}
        with timed(costs, "powers"):
            powers = {n: count_literal(n, 32) for n in pool} if m >= 6 else {}
        for n in pool:
            assert squares[n] == root_count(parts[n], 2)
            if m >= 6:
                assert powers[n] == root_count(parts[n], 32)
        totals["square evaluations"] += sum(n//2 for n in pool)
        totals["power evaluations"] += sum(n//2 for n in powers)
        for name, counts, exponent, field in (
                ("uniform", None, 0, 0), ("TF97", None, 0, 0),
                ("square3", squares, 2, 3), ("square37", squares, 2, 37),
                ("power13", powers, 32, 13)):
            with timed(costs, name):
                if counts:
                    selected = [n for n, value in counts.items() if (value-exponent) % field == 0]
                else:
                    selected = deep if name == "TF97" else pool
                evidence = label(selected, 1, m, Counter())
            assert {n for n, w in zip(selected, evidence) if w < 0} == truth
            totals[name] += len(selected)
    print("literal census", dict(totals))
    for name, extra in (("uniform", ""), ("TF97", "deep"), ("square3", "squares"),
                        ("square37", "squares"), ("power13", "powers")):
        print(name, "precision, lift, seconds through replay",
              totals["primes"]/totals[name], totals["uniform"]/totals[name],
              costs["common"]+costs[extra]+costs[name])


if __name__ == "__main__":
    sign_controls()
    census()

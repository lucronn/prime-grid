"""CM factorial prediction, exact binomial ratios and carry obstructions at -232."""

from collections import Counter
from math import gcd, lcm, prod
from random import Random
from time import process_time

from flint import ctx, fmpz


M = 232


def chi(a):
    return int(fmpz(-58).jacobi(a)) if a % 2 else 0


H = [a for a in range(1, M) if chi(a) == 1]
TOP = [(a, 116-a) for a in range(1, 58) if chi(a) == 1]
BOTTOM = [(a, 116-a) for a in range(1, 58) if chi(a) == -1]
NEW_TOP = [(1, 119), (9, 121), *TOP[2:]]
NEW_BOTTOM = [(3, 117), (5, 125), *BOTTOM[2:]]
THREE = [(1, 39), (2, 76), (3, 36)]


def carry(x, pair, m=M):
    a, b = pair
    return (x*a % m)+(x*b % m) > m


def check_coverage():
    assert len(H) == 56 and sum(H) == 27*M
    assert all(sum(a % 8 == r for a in H) == 14 for r in (1, 3, 5, 7))
    assert len(TOP) == 15 and len(BOTTOM) == 13
    masks = set()
    for a in range(1, M//2):
        for b in range(a, M-a):
            mask = sum(1 << j for j, h in enumerate(H) if carry(h, (a, b)))
            assert mask.bit_count() == 28-chi(a)-chi(b)+chi(a+b)
            masks.add(mask)
    print("Distinct carry sets by size", len(masks), sorted(Counter(
        x.bit_count() for x in masks).items()))
    # Each column contains all mask indices covering one split residue.
    columns = [0]*len(H)
    for index, mask in enumerate(masks):
        for j in range(1, len(H)):
            if mask >> j & 1:
                columns[j] |= 1 << index
    for mask in masks:
        possible = (1 << len(masks))-1
        for j in range(1, len(H)):
            if not (mask >> j & 1):
                possible &= columns[j]
        assert not possible
    assert all(any(carry(h, pair) for pair in THREE) for h in H[1:])
    for upper, lower in ((TOP, BOTTOM), (NEW_TOP, NEW_BOTTOM)):
        loads = {}
        for h in H:
            top = sum(carry(h, pair) for pair in upper)
            bottom = sum(carry(h, pair) for pair in lower)
            assert top == bottom
            loads[h] = top
        print("Simultaneous carries, holes", sorted(Counter(loads.values()).items()),
              [h for h in H if not loads[h]])
    assert all(loads[h] >= 2 for h in H[1:])


def scaled_bias(m, a):
    common = gcd(m, a)
    reduced = m//common
    if reduced % M:
        return 0, 1
    phi = reduced
    sign = chi(a//common)
    for p, _ in fmpz(reduced).factor():
        p = int(p)
        phi = phi//p*(p-1)
        sign *= 1-chi(p)
    return -2*sign, phi


def check_denominators():
    rng = Random(2026121903)
    cases = 0
    for m in (4, 8, 29, 58, 116, 232, 464, 696, 928, 1160, 1624, 2088, 2784):
        common = lcm(m, M)
        subgroup = [h for h in range(1, common) if gcd(m, h) == 1 and chi(h) == 1]
        for _ in range(48):
            a = rng.randrange(1, m-1)
            b = rng.randrange(1, m-a)
            hits = sum(carry(h, (a, b), m) for h in subgroup)
            assert 13*len(subgroup) <= 28*hits <= 15*len(subgroup)
            for d in (a, b, a+b):
                num, den = scaled_bias(m, d)
                actual = sum(h*d % m for h in subgroup)
                assert 2*den*actual == len(subgroup)*m*(den+2*num)
            cases += 1
    print("General denominator checks", cases)


def primitive(p):
    factors = [int(q) for q, _ in fmpz(p-1).factor()]
    return next(g for g in range(2, p)
                if all(pow(g, (p-1)//q, p) != 1 for q in factors))


def jacobi_sums():
    # A second split characteristic checks the quadratic trace without
    # requiring identification of the chosen square root of -58.
    ell = next(1+k*M for k in range(5000, 6000) if fmpz(1+k*M).is_prime())
    root = pow(primitive(ell), (ell-1)//M, ell)
    powers = [pow(root, j, ell) for j in range(M)]
    count = 0
    for p in (233, 929, 2089, 5801):
        assert fmpz(p).is_prime()
        t = (p-1)//M
        g = primitive(p)
        logs = [0]*p
        x = 1
        for k in range(p-1):
            logs[x] = k % M
            x = x*g % p
        local = [pow(g, t*j, p) for j in range(M)]
        pairs = [(logs[x], logs[1-x]) for x in range(2, p)]
        values = {}
        for a, b in sorted(set(TOP+BOTTOM+NEW_TOP+NEW_BOTTOM)):
            indices = [(-a*x-b*y) % M for x, y in pairs]
            residue = sum(local[j] for j in indices) % p
            assert residue == -int(fmpz.bin_uiui((a+b)*t, a*t)) % p
            exact = sum(powers[j] for j in indices) % ell
            conjugate = sum(powers[-j] for j in indices) % ell
            assert exact*conjugate % ell == p % ell
            values[a, b] = exact
            count += 1
        ratios = []
        for upper, lower in ((TOP, BOTTOM), (NEW_TOP, NEW_BOTTOM)):
            x = prod(values[pair] for pair in upper)
            y = prod(values[pair] for pair in lower)
            z = x*pow(y, -1, ell) % ell
            assert (z*z-(4-2*p)*z+p*p) % ell == 0
            ratios.append(z)
        assert ratios[0] == ratios[1]
    print("Jacobi sums, second characteristic", count, ell)


def exact_small():
    primes = composites = 0
    for s in [*range(2, 34, 2), 64]:
        n = 1+58*s*s
        t = (n-1)//M
        prime = int(fmpz(n).is_prime())
        primes += prime
        composites += 1-prime
        current = value = 1
        prev = 0
        for a in H:
            for k in range(prev+1, a*t+1):
                current = current*k % n
            prev = a*t
            value = value*current % n
        assert -4*value % n == prime
        vals = {(a, b): int(fmpz.bin_uiui((a+b)*t, a*t) % n)
                for a, b in set(TOP+BOTTOM+NEW_TOP+NEW_BOTTOM+THREE)}
        for upper, lower in ((TOP, BOTTOM), (NEW_TOP, NEW_BOTTOM)):
            x = prod(vals[pair] for pair in upper) % n
            y = prod(vals[pair] for pair in lower) % n
            if prime:
                assert y and (x-4*y) % n == 0
            else:
                assert x == y == 0
        assert (gcd(n, prod(vals[pair] for pair in THREE)) == 1) == bool(prime)
        if s == 64:
            assert n == 353*673
            print("Semiprime, numerator, denominator, triple gcd",
                  n, x, y, gcd(n, prod(vals[pair] for pair in THREE)))
    print("Direct factorial and exact-binomial labels, primes, composites",
          primes+composites, primes, composites)


def valuation(n, p):
    total = 0
    while n:
        n //= p
        total += n
    return total


def passing_composite():
    # Both factors are 1 modulo 232 and close enough to avoid higher carries.
    s = 673_927
    i = (s-3073)//6
    assert s == 3073+6*i and 0 <= i < 2**26
    n = 1+58*(8*s)**2
    p, q = 37_748_257, 44_661_857
    assert n == p*q and fmpz(p).is_prime() and fmpz(q).is_prime()
    assert 2**24 < p < q and p % M == q % M == 1 and 130*q < M*p
    t = (n-1)//M
    for r in (p, q):
        factorials = [valuation(j*t, r) for j in range(131)]
        for a in range(1, 130):
            for b in range(1, 131-a):
                assert factorials[a+b] == factorials[a]+factorials[b]
    print("Composite with unit binomials, index and n", i, n)


def prime_powers():
    checked = 0
    for s in range(2, 1200, 2):
        n = 1+58*s*s
        t = (n-1)//M
        for q, e in fmpz(n).factor():
            q = int(q)
            assert chi(q) == 1
            if q % M == 1:
                continue
            for side in (NEW_TOP, NEW_BOTTOM):
                true = sum(valuation((a+b)*t, q)-valuation(a*t, q)-valuation(b*t, q)
                           for a, b in side)
                predicted = sum(carry(pow(q, -j, M), pair)
                                for j in range(1, e+1) for pair in side)
                assert true >= predicted >= e
            checked += 1
    print("Prime-power comparisons at nonidentity factors", checked)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_coverage()
    check_denominators()
    jacobi_sums()
    exact_small()
    prime_powers()
    passing_composite()
    print("Total CPU seconds", round(process_time()-start, 6))

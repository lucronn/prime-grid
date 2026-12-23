"""Dyadic power symbols for generalized Fermat labels with a short even base."""
from collections import Counter
from math import gcd, prod

import gmpy2 as g
from flint import fmpz

from grid_heritage_adaptive import W, complements, primary_parts, verify


def phase(base, r):
    """Exponent of B in the base-three comparison, modulo m = 2^r."""
    if base % 3 == 0:
        return 0
    m = 1 << r
    c = (pow(3, m//4, m*m)-1)//m
    return ((m//2 if base % 3 == 1 else 0) - c) % m


def short_test(base, r, seed):
    """Exact proof from 2 or 3 on the stated parameter range."""
    if r < 4 or r % 2 or base < 8 or base % 8 or seed not in (2, 3):
        return False
    h = (base & -base).bit_length()-1
    if r > 4*h-2:
        return False
    m = 1 << r
    degree = m//2
    n = 1 + g.mpz(base)**degree
    shift = r + int(seed == 2)
    exponent = g.mpz(base)**(degree-2) >> shift
    y = g.powmod(seed, exponent, n)
    target = phase(base, r) if seed == 3 else 0
    if g.powmod(y, base**2, n) != g.powmod(base, target, n):
        return False
    factors = primary_parts(base)
    powers = [a*a for a in factors]
    marked = 1
    differences = g.mpz(1)
    for a, x in zip(factors, complements(n, y, powers)):
        index = target*pow(a*a, -1, m) % m if a % 2 else 0
        diff = (x - g.powmod(base, index, n)) % n
        if diff:
            marked *= a
            differences = differences*diff % n
    if g.gcd(differences, n) != 1 or marked*marked < 2*base:
        return False
    if degree-2 >= 2*shift + (base*base-1).bit_length():
        return True
    return bool(g.mpz(marked)**(2*(degree-2)) >= ((n-1) << (2*shift)))


def order_bits(h, r, index):
    multiple = index & -index
    return max(0, r+2-h*multiple)


def local_symbols(base, r):
    m = 1 << r
    degree = m//2
    h = (base & -base).bit_length()-1
    n = base**degree + 1
    if n == 2**96+1:
        factors = [(641, 1), (6700417, 1), (18446744069414584321, 1)]
    else:
        assert n.bit_length() < 64
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
    assert prod(q**e for q, e in factors) == n
    tables = []
    for q, e in factors:
        assert fmpz(q).is_prime() and q % m == 1
        table = {pow(base, i, q): i for i in range(m)}
        assert len(table) == m
        tables.append((q, e, table))
    counts = Counter()
    seeds = [(3, phase(base, r), None)]
    seeds += [(int(p), 0, None) for p, _ in fmpz(base).factor()]
    seeds += [(1-pow(base, j, n), None, j) for j in range(1, m)]
    composite = not fmpz(n).is_prime()
    for x, expected, j in seeds:
        symbols = [e*table[pow(x, (q-1)//m, q)] for q, e, table in tables]
        combined = sum(symbols) % m
        if j is None:
            assert combined == expected
        else:
            assert m//gcd(m, combined) == 1 << order_bits(h, r, j)
        counts["symbols"] += 1
        counts["nontrivial"] += int(combined != 0)
        counts["composite"] += int(composite)
        counts["different"] += int(pow(x, (n-1)//m, n) != pow(base, combined, n))
    return counts


def controls():
    local = Counter()
    for b in range(8, 129, 8):
        local.update(local_symbols(b, 4))
    local.update(local_symbols(8, 6))
    print("local sums", dict(local))
    counts = Counter()
    for r, h in ((4, 3), (4, 4), (4, 7), (6, 3), (6, 5), (6, 7), (8, 3), (8, 7)):
        m = 1 << r
        for odd in range(1, 256, 2):
            b = odd << h
            n = g.mpz(b)**(m//2) + 1
            prime = bool(fmpz(int(n)).is_prime())
            counts["labels"] += 1
            counts["primes"] += prime
            for seed in (2, 3):
                short = short_test(b, r, seed)
                original = verify(b, m//2, seed)
                assert prime or (not short and not original)
                counts["short"+str(seed)] += short
                counts["direct"+str(seed)] += original
            if not prime:
                continue
            e = (n-1)//m
            assert g.powmod(3, e, n) == g.powmod(b, phase(b, r), n)
            assert g.powmod(2, e//2, n) == 1
            counts["two_sharp"] += int(g.powmod(2, e//4, n) != 1)
            for p, _ in fmpz(b).factor():
                assert g.powmod(int(p), e, n) == 1
                counts["rational"] += 1
            for j in range(1, m):
                x = 1 - g.powmod(b, j, n)
                y = g.powmod(x, e, n)
                bits = order_bits(h, r, j)
                assert g.powmod(y, 1 << bits, n) == 1
                if bits:
                    assert g.powmod(y, 1 << (bits-1), n) == n-1
                counts["binomials"] += 1
    print("power checks", dict(counts))


def scale():
    r = 22
    m = 1 << r
    c = (pow(3, m//4, m*m)-1)//m
    assert c == 309821 and W % 3 == 1
    assert W % 128 == 0 and W % 256 != 0
    assert phase(W, r) == 1787331
    assert (m//2)-2 >= 2*(r+1)+318
    print("c, target at 3 not dividing t", c, phase(W, r))


if __name__ == "__main__":
    scale()
    controls()

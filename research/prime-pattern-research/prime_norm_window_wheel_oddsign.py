"""Coprime sampling, isolated sign jumps and selected odd-order midpoint controls."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd, log
from functools import cache

from character import jacobi
from prime_norm_window_wheel_quarterroot import R, primes_to


TRIAL = primes_to(50000)


def prime(n):
    assert 1 < n < 50000**2
    return all(n % p for p in TRIAL if p*p <= n)


def constants():
    assert R+2 < 2**28
    assert 1/2+29*log(2)/2 < 10.56
    loss = Fraction(1056, 100)**48/factorial(48)
    assert loss < Fraction(1, 2**34)
    assert 2**1346*(Fraction(1, 2**28)-loss) > 2**1316
    assert 3**16 < 2**26 and 2+1346+57+26-1460 < -28
    assert (R+2)*(R+1) < 2**57
    print("Bonferroni error; scaled sum exponent", float(loss), 2+1346+57+26-1460)
    print("squares, percent, days at 1926362 trials", 1460, 100*1460/(2*R-1),
          1460*.0066899224*1_926_362/86400)


@cache
def jump_data(a, j):
    top = a*j
    lower = sorted(set(range(1, j+1)) | {a*i for i in range(1, j)})
    numerators = [i for i in range(1, top) if gcd(i, top) == 1]
    nearest = []
    for q in lower:
        row = []
        for i in numerators:
            k = (i*q+top//2)//top
            delta = abs(i*q-k*top)
            assert delta == min(i*q % top, -i*q % top) > 0
            row.append(delta)
        nearest.append(row)
    return lower, numerators, nearest


def jumps():
    counts = Counter()
    for m in range(5, 400, 2):
        if m % 3 == 0:
            continue
        for a in (3, 5):
            if gcd(m, a) != 1:
                counts["invalid multiplier"] += 1
                assert len({a*j % m for j in range(m)}) < m
                continue
            for j in range(1, 17):
                top = a*j
                if top >= m:
                    continue
                lower, numerators, nearest = jump_data(a, j)
                for gap in (1, 2, 4):
                    excluded = set()
                    for q, row in zip(lower, nearest):
                        bad = [i for i, delta in zip(numerators, row) if m*delta <= gap*top*q]
                        assert len(bad)*m <= 2*gap*top*q
                        excluded.update(bad)
                        counts["distances"] += len(row)
                    if gap*top >= m:
                        continue
                    if 2*gap*top*sum(lower) < m*len(numerators):
                        assert len(excluded) < len(numerators)
                        counts["guaranteed"] += 1
                    for i in numerators:
                        if i in excluded:
                            continue
                        left = (i*m-1)//top
                        right = i*m//top+1
                        while gcd(left, 2*m) > 1:
                            left -= 1
                        while gcd(right, 2*m) > 1:
                            right += 1
                        if max(i*m-top*left, top*right-i*m) >= gap*top:
                            continue
                        # The ordered pair of sign patterns differs in its top coordinate only.
                        for q in lower:
                            assert (left*q)//m == (right*q)//m
                        assert (right*top)//m == (left*top)//m+1
                        before = sum((k*left)//m+(k*a*left)//m for k in range(1, j+1))
                        after = sum((k*right)//m+(k*a*right)//m for k in range(1, j+1))
                        assert (after-before) % 2
                        counts["isolated"] += 1
                        break
    print("jump checks", dict(counts))


def divisors(m):
    return [p for p in TRIAL if p <= m and m % p == 0]


def insert(basis, bits):
    while bits:
        first = (bits & -bits).bit_length()-1
        if first not in basis:
            basis[first] = bits
            return
        bits ^= basis[first]


def dependence(basis):
    masks = [k for k in range(1, 1 << 12)
             if all((bits & k).bit_count() % 2 == 0 for bits in basis.values())]
    return min(masks, key=lambda k: (k.bit_count(), k), default=0)


def auxiliary():
    stats = Counter()
    for j in range(5, 10):
        for u in (3, 9, 15, 21):
            m = (1 << j)+u
            primes = divisors(m)
            basis = {}
            count = 0
            for k in range(1, 8192, 2):
                p = 1+(m*k << j)
                if p % 24 != 17 or not prime(p):
                    continue
                x = -pow(3, (p-1)//(2*m), p) % p
                assert pow(x, m, p) == 1 and x*x % p == pow(3, (p-1)//m, p)
                if any(pow(x, m//q, p) == 1 for q in primes):
                    stats["nonprimitive"] += 1
                    continue
                signs = []
                for exponent in range(1, 13):
                    value = 1-pow(x, exponent, p)
                    symbol = jacobi(value, p)
                    assert symbol and pow(value, (p-1)//2, p) == symbol % p
                    signs.append(symbol)
                    stats["minus"] += 1
                for exponent in range(1, 7):
                    plus = jacobi(1+pow(x, exponent, p), p)
                    assert plus == signs[2*exponent-1]*signs[exponent-1]
                    stats["plus"] += 1
                insert(basis, sum((bit < 0) << i for i, bit in enumerate(signs)))
                count += 1
                if count == 56:
                    break
            mask = dependence(basis) if len(basis) < 12 else 0
            print("m, rows, rank, first minimum support", m, count, len(basis),
                  [i+1 for i in range(12) if (mask >> i) & 1])
            stats["full rank"] += len(basis) == 12
    print("auxiliary checks", dict(stats))


def direct():
    stats = Counter()
    improper = []
    weak = []
    for r in range(5, 15):
        l = 1 << r
        for u in range(3, 28, 6):
            m = l+u
            n = 1+l*m
            label = prime(n)
            x = -pow(3, l//2, n) % n
            assert pow(x, m, n) == -pow(3, (n-1)//2, n) % n
            assert (pow(x, m, n) == 1) == label
            stats["direct"] += 1
            stats["prime"] += label
            if label and any(pow(x, m//q, n) == 1 for q in divisors(m)):
                improper.append((r, u, m, n, x))
            if not label and not weak:
                for alternative in range(2, min(1000, n)):
                    if pow(alternative, m, n) == 1:
                        weak.append((r, u, n, m, alternative))
                        break
    print("direct", dict(stats), "nonprimitive prime roots", improper)
    print("arbitrary M-th root on composite", weak)


def weak_control():
    for r in range(5, 15):
        for u in range(3, 28, 6):
            m = (1 << r)+u
            n = (m << r)+1
            for p in TRIAL:
                if p*p > n:
                    break
                if n % p or n % (p*p) == 0:
                    continue
                d = gcd(m, p-1)
                if d == 1:
                    continue
                root = next(z for z in range(2, p) if pow(z, d, p) == 1)
                q = n//p
                x = 1+q*((root-1)*pow(q, -1, p) % p)
                assert x % p == root and x % q == 1 and pow(x, m, n) == 1
                assert pow(-pow(3, 1 << (r-1), n), m, n) != 1
                print("weaker endpoint r, u, n, m, p, d, x", r, u, n, m, p, d, x)
                return
    print("no applicable trial factor")


if __name__ == "__main__":
    constants()
    jumps()
    auxiliary()
    direct()
    weak_control()

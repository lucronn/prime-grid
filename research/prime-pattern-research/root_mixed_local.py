"""Independent short auxiliary roots, local norm obstructions and explicit witnesses."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from bank_parameter import BANK
from character import jacobi
from cubic_lift import pool
from overlap_check import factor
from root_mixed import arguments
from signed_root import factors
from structure import primes_through


def aux(n, k, m, i, j):
    g = gcd(m, j-i)
    degree, h = m//g, (j-i)//g
    w = j*n//m-i*n//m-1
    e = n*h-degree*w
    assert e % 2 and 0 < e < 2*degree
    return (k**h << e)-1


def positions(m):
    for i in range(1, m, 2):
        for j in range(i+1, m, 2):
            yield i, j


def examples():
    assert 76**2+89*5**2 == 127*7*3**2
    assert pow(17, 4, 89) == 128 % 89
    for ratio in (2, -2):
        value = 2*(17-1)*(17+ratio)
        assert jacobi(value, 89) == -1
    assert 430**2+29*87**2 == 5119*79
    assert aux(9, 10, 6, 3, 4) == 79
    assert (23**3-5120) % 29 == 0 and (13**3-80) % 29 == 0
    assert jacobi(23**2+23+1, 29) == -1 and jacobi(13**2+13+1, 29) == 1
    assert factors(5119) == [(5119, 1)] and factors(79) == [(79, 1)]
    for d, candidate, s, x, y in ((-89, 127, 7, 76, 5), (-29, 5119, 79, 430, 87)):
        assert jacobi(abs(d), candidate) == -1
        for modulus in (candidate, s):
            assert pow(x*pow(y, -1, modulus), 2, modulus) == d % modulus
    print("two rational witnesses and both orientations checked")


def audit():
    cases = pool()
    values = {aux(n, k, m, i, j) for n, k in cases.values()
              for m in (4, 8) for i, j in positions(m)}
    trial = primes_through(isqrt(max(values)))

    @cache
    def decomposition(s):
        data = factor(s, trial)
        assert prod(p**e for p, e in data) == s
        return data

    for filtered in (False, True):
        counts = Counter()
        example = None
        for candidate, (n, k) in cases.items():
            fs = factors(candidate)
            prime = fs == [(candidate, 1)]
            primes = [p for p in primes_through(509) if p >= 17]
            source = arguments(candidate, primes, counts) if filtered else iter(BANK)
            for _ in range(5):
                ell = next(source)
                d = ell*jacobi(ell, candidate)
                for m in (4, 8):
                    roots = [a for a in range(1, ell) if pow(a, m, ell) == (candidate+1) % ell]
                    for i, j in positions(m):
                        s = aux(n, k, m, i, j)
                        counts["pairs"] += 1
                        if (k*s) % ell == 0:
                            counts["ramified"] += 1
                            continue
                        sf = decomposition(s)
                        counts["repeated S"] += any(e > 1 for _, e in sf)
                        counts["common"] += gcd(s, candidate) != 1
                        unit = all(jacobi(d, p) == 1 for p, _ in sf)
                        counts["unit at S"] += unit
                        # Away from 2, ell and the support of N*S the symbols are trivial.
                        odd = all(e % 2 == 0 or jacobi(d, p) == 1 for p, e in factors_merged(fs, sf))
                        rational = odd and jacobi(candidate*s, ell) == 1
                        counts["rational"] += rational
                        if not prime or not unit:
                            continue
                        assert rational
                        counts["prime and S"] += 1
                        si, sj = n*i//m, n*j//m
                        parity = (k % 2 or sj % 2 == 0) and (
                            k % 2 == 0 or 2*(n*i % m)-(n*j % m) < m)
                        counts["parity available"] += bool(parity)
                        for sign in (1, -1):
                            counts["orientations"] += 1
                            fail = False
                            for a in roots:
                                term = (2 << si)*pow(a, -i, ell)+sign*(1 << sj)*pow(a, -j, ell)
                                value = (a-1)*term*pow(2*k, -1, ell)
                                fail |= jacobi(value, ell) == -1
                                counts["linear places"] += 1
                            counts["linear obstruction"] += fail
                            if (fail and example is None and parity and gcd(s, candidate) == 1
                                    and m <= n and gcd(*(e for _, e in factors(candidate+1))) == 1):
                                example = (candidate, n, k, m, i, j, s, d, sign, roots)
        print("filtered", filtered, dict(counts), "linear example", example)


def factors_merged(left, right):
    powers = Counter(dict(left))
    powers.update(dict(right))
    return powers.items()


def coupled():
    counts = Counter()
    for candidate, (n, k) in pool().items():
        if factors(candidate) != [(candidate, 1)]:
            continue
        c = candidate+1
        for ell, a in product(BANK, (3, 5, 7)):
            m = 2*a
            for i, j in positions(m):
                counts["pairs"] += 1
                if gcd(m, j-i) > 1 or k % ell == 0 or (ell-1) % a == 0:
                    continue
                s = aux(n, k, m, i, j)
                if s % ell == 0 or jacobi(candidate*s, ell) != 1:
                    continue
                counts["rational sign"] += 1
                u = pow(c, pow(a, -1, ell-1), ell)
                v = pow(s+1, pow(a, -1, ell-1), ell)
                assert [x for x in range(ell) if pow(x, a, ell) == c % ell] == [u]
                assert [x for x in range(ell) if pow(x, a, ell) == (s+1) % ell] == [v]
                w = j*n//m-i*n//m-1
                assert v == pow(u, j-i, ell)*pow(2, -2*w, ell) % ell
                symbol = jacobi(sum(u**t for t in range(a))*sum(v**t for t in range(a)), ell)
                for sign in (1, -1):
                    # Multiply the two conjugate right sides directly in F_ell[X]/(X^2-u).
                    pair = [0, 0]
                    for index, carry in ((i, 2), (j, sign)):
                        for exponent, multiplier in ((1-index, 1), (-index, -1)):
                            q, r = divmod(exponent, 2)
                            pair[r] += multiplier*carry*(1 << (n*index//m))*pow(u, q, ell)
                    assert jacobi(pair[0]**2-u*pair[1]**2, ell) == symbol
                    counts["quadratic checks"] += 1
                counts["coupled failures"] += symbol == -1
    print("coupled", dict(counts))


if __name__ == "__main__":
    examples()
    audit()
    coupled()

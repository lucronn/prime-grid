"""Finite bounds for prime powers supported on 6BC in the two-base norm family."""
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_affine_word_search import FIRST, LAST, T, small_primes


UNITS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))


def norm(x, y):
    return x*x-x*y+y*y


def valuation(value, p):
    assert value != 0
    count = 0
    while value % p == 0:
        count += 1
        value //= p
    return count


def local_bound(p, limit):
    """Maximum v_p(U^r-1) on 2 <= U <= limit for r the 2-part times gcd(3,p-1)."""
    order = ((p-1) & -(p-1))*gcd(3, p-1)
    k, modulus = 1, p
    while modulus <= limit:
        k += 1
        modulus *= p
    base = 2
    while pow(base, (p-1)//2, p) != p-1 or (order % 3 == 0 and pow(base, (p-1)//3, p) == 1):
        base += 1
    generator = pow(base, (modulus-modulus//p)//order, modulus)
    assert pow(generator, order//2, modulus) == modulus-1
    assert order % 3 or pow(generator, order//3, modulus) != 1
    # p^(k-1)-1 attains k-1 since the exponent is even and prime to p.
    maximum = k-1
    root = 1
    extra = 0
    for _ in range(order):
        root = root*generator % modulus
        if 2 <= root <= limit:
            extra += 1
            power = modulus
            exponent = k
            while pow(root, order, power*p) == 1:
                power *= p
                exponent += 1
            maximum = max(maximum, exponent)
    assert root == 1
    return order, extra, maximum


def support(limit):
    total = exceptional = 0
    caps = {}
    for p in small_primes(limit):
        if p > 3:
            order, extra, maximum = local_bound(p, limit)
            caps[p] = maximum
            total += order
            exceptional += extra
    print("Base limit, roots visited, small extra residues", limit, total, exceptional)
    return caps


def direct_v(b, c, p):
    modulus = p**(64 if p == 2 else 32)
    return valuation((norm(pow(b, T, modulus), pow(c, T, modulus))-1) % modulus, p)


def dyadic_maximum():
    qualifying = 0
    best = (0, 0, 0)
    threshold = 1 << 27
    assert LAST < threshold and T == 1 << 23
    for b in range(FIRST | 1, LAST+1, 2):
        inverse = pow(b, -1, threshold)
        for c in (inverse, threshold-inverse):
            if 1 < c < b and gcd(b, c) == 1:
                qualifying += 1
                v = direct_v(b, c, 2)
                assert v >= 50
                best = max(best, (v, b, c))
    assert best == (63, 1_048_577, 1_048_575)
    print("Dyadic candidates, maximum with witness", qualifying, best)
    return best[0]


def powers(values, exponent, modulus):
    """Unsigned or signed array whose word fits every product before reduction."""
    assert modulus**2 < 1 << (64 if values.dtype == np.uint64 else 63)
    product = np.ones_like(values)
    while exponent:
        if exponent & 1:
            product = product*values % modulus
        exponent >>= 1
        if exponent:
            values = values*values % modulus
    return product


def ternary_maximum():
    modulus = 3**13
    assert LAST < modulus
    b = np.arange(FIRST, LAST+1, dtype=np.int64)
    b = b[b % 3 != 0]
    x = powers(b, T, modulus)
    root = powers((4-3*x*x) % modulus, (modulus//3+1)//2, modulus)
    y = (x+root)*((modulus+1)//2) % modulus
    c = powers(y, pow(T, -1, modulus//3), modulus)
    assert np.all(c % 3 == 1) and np.all(powers(c, T, modulus) == y)
    assert np.all((norm(x, y)-1) % modulus == 0)
    qualifying = 0
    best = (0, 0, 0)
    larger = 3**20
    for candidate in (c, modulus-c):
        mask = (candidate < b) & (candidate > 1) & (np.gcd(b, candidate) == 1)
        qualifying += int(mask.sum())
        first = b[mask].astype(np.uint64)
        second = candidate[mask].astype(np.uint64)
        a = powers(first, T, larger)
        d = powers(second, T, larger)
        # Reduce the products separately so each intermediate fits one word.
        keep = (a*a % larger+larger-a*d % larger+d*d % larger-1) % larger == 0
        for b0, c0 in zip(first[keep], second[keep], strict=True):
            v = direct_v(int(b0), int(c0), 3)
            assert v >= 20
            best = max(best, (v, int(b0), int(c0)))
    assert best == (25, 1_178_759, 861_638)
    print("Ternary candidates, maximum with witness", qualifying, best)
    return best[0]


def reduced():
    limit = 80
    t = 128
    caps = support(limit)
    labels = checks = 0
    for p, cap in caps.items():
        order = ((p-1) & -(p-1))*gcd(3, p-1)
        assert max(valuation(u**order-1, p) for u in range(2, limit+1)) == cap
    for b in range(8, limit+1):
        for c in range(2, b):
            if gcd(b, c) != 1:
                continue
            labels += 1
            x, y = b**t, c**t
            n = norm(x, y)
            assert n % (6*t) == 1
            assert gcd(n+1, (6*b*c)**2) == 2
            for p, cap in caps.items():
                if b*c % p:
                    continue
                u = c if b % p == 0 else b
                assert valuation(n-1, p) == valuation(u**(2*t)-1, p) <= cap
                for i, j in UNITS:
                    assert valuation(norm(x-i, y-j), p) <= 2*cap
                    checks += 1
    print("Reduced coprime labels, CM local checks", labels, checks)


def bounds():
    assert 2 < FIRST < LAST < 2**21 < T
    assert (2*T*arb(FIRST).log()+arb("0.75").log()) > 100_000_000*arb(10).log()
    two = dyadic_maximum()
    three = ternary_maximum()
    caps = support(LAST)
    exceptions = {p: v for p, v in caps.items() if v > 4}
    assert exceptions == {5: 9, 7: 7, 11: 5, 13: 6, 17: 6, 19: 5}
    assert 2*max(caps.values()) < T
    factor = prod(p**(v-4) for p, v in exceptions.items())
    stable = LAST**8*factor
    minus = stable*(1 << two)*3**three
    cm = stable**2*(1 << 86)*3**25
    assert (stable.bit_length(), minus.bit_length(), cm.bit_length()) == (205, 308, 536)
    print("Exceptions and correction", exceptions, factor)
    print("Bit ceilings for p>=5 product, full n-1 part, and each CM order",
          stable.bit_length(), minus.bit_length(), cm.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    reduced()
    bounds()
    print("CPU seconds", round(process_time()-start, 3))

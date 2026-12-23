"""Reduced Gaussian-binomial seeds for 1 + (2^h v (2^s-1))^2."""
from collections import Counter

import gmpy2 as g
from flint import arb, ctx, fmpz


def shift(h):
    assert h >= 4
    return 2*h - 5 - ((h & -h).bit_length()-1)


def check(n, i, s, y):
    """Return the chosen fourth root of unity, or None on a failed check."""
    a = g.powmod(y, 1 << s, n)
    b = g.powmod(a, 1 << s, n)
    left, right = b*y % n, a*a % n
    for unit, inverse in ((1, 1), (-1, -1), (i, -i), (-i, i)):
        if left == unit*right % n and right*(a-inverse*y) % n:
            return unit
    return None


def repunit_square(n, x, r):
    """Raise x to (2^r-1)^2 via a length chain for 2^(r-1)-1."""
    assert r >= 2
    length = 1
    value = x
    for bit in bin(r-1)[3:]:
        value = g.powmod(value, 1 << length, n)*value % n
        length *= 2
        if bit == "1":
            value = (value*value % n)*x % n
            length += 1
    assert length == r-1
    return g.powmod(value, 1 << (r+1), n)*x % n


def inspect(s, h, v, sparse=None):
    p = (g.mpz(1) << s) - 1
    assert v % 2 and 0 < v << h < p
    base = p*v
    i = base << h
    n = i*i + 1
    assert n < p**4
    if sparse is None:
        start = g.powmod(base, v*v, n)
    else:
        a, r = sparse
        assert v == a*((1 << r)-1)
        start = repunit_square(n, g.powmod(base, a*a, n), r)
        assert start == g.powmod(base, v*v, n)
    y = g.powmod(start, 1 << shift(h), n)
    unit = check(n, i, s, y)
    direct = g.powmod(y, p*p, n)
    assert (unit is not None) == (direct in (1, n-1, i, n-i)
                                  and g.powmod(y, 4*p, n) != 1)
    assert check(n, i, s, 0) is None
    result = Counter(labels=1)
    if not fmpz(int(n)).is_prime():
        assert unit is None
        return result

    result["primes"] = 1
    bound = (n-1)//8
    assert g.powmod(1+i, (n-1)//4, n) == 1
    assert g.powmod(2, bound, n) == 1
    assert direct in (1, n-1, i, n-i)
    saturated = g.powmod(2, bound//2, n) == n-1
    assert saturated == (direct in (i, n-i))
    result["saturated"] = int(saturated)
    primes = [p] + [int(q) for q, _ in fmpz(v).factor()]
    full = saturated and all(g.powmod(2, bound//q, n) != 1 for q in primes)
    result["full"] = int(full)
    assert (unit is not None) == (g.powmod(2, bound//p, n) != 1)
    if unit is not None:
        z = y*g.invert(unit, n) % n
        assert g.powmod(z, p*p, n) == 1
        assert g.gcd(g.powmod(z, p, n)-1, n) == 1
        assert check(n, i, s, g.powmod(y, p, n)) is None
        result["certified"] = 1
    if full and h & (h-1) == 0:
        exponent = (v*v) << shift(h)
        assert (bound//(4*p*p)) == h*exponent
        result["tight"] = 1
        if v == 1:
            print("exact example", s, h, v, shift(h), int(n))
    return result


def controls():
    exponents = (5, 7, 13, 17, 19, 31, 61, 89, 107, 127)
    for s in exponents:
        assert fmpz((1 << s)-1).is_prime()
    total = Counter()
    for h in (4, 5, 6, 8, 12, 16, 24, 32, 64):
        group = Counter()
        for s in exponents:
            for v in range(1, 256, 2):
                if v << h < (1 << s)-1:
                    group.update(inspect(s, h, v))
        print("ordinary", h, dict(group))
        total.update(group)
    print("all ordinary", dict(total))
    short = Counter()
    for s, h, r in ((31, 4, 7), (61, 8, 13), (89, 16, 23), (107, 32, 27)):
        for a in range(1, 512, 2):
            short.update(inspect(s, h, a*((1 << r)-1), (a, r)))
    print("sparse", dict(short))


def scale():
    ctx.prec = 128
    s, h, r = 136279841, 1 << 24, 13039323
    low = 2*(s+h+r+26)-1
    high = 2*(s+h+r+27)
    assert high < 4*(s-1)
    decimal = arb(2).log()/arb(10).log()
    assert low*decimal > 100_000_000 and high*decimal < 100_000_002
    squares = 53 + 2*r - 1 + shift(h)
    products = 53 + (r-1).bit_length() + (r-1).bit_count() - 1
    print("bits", low, high, "producer", squares, products,
          "saved", 2*h-shift(h), "verification", 2*s)


if __name__ == "__main__":
    controls()
    scale()
